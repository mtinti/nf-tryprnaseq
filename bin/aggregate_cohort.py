#!/usr/bin/env python3
"""Aggregate per-sample array outputs into cohort count/TPM/RPKM matrices and MultiQC.

Reuses `merge_counts_tpm.py` verbatim so split Slurm-array runs produce matrices
byte-identical to a single combined Nextflow run, validates per-sample published
deliverables + fingerprinted `.verified_ok` markers via `cohort_utils.py` and
`verify_run_completeness.py`, stages per-sample QC logs into separate read-type
MultiQC reports (`paired`, `single`, `nanopore`) verified with `check_multiqc_sources.py`,
and optionally audits exact count parity against an existing `myRna-seq` results tree.
"""

from __future__ import annotations

import argparse
import csv
import shlex
import shutil
import subprocess
import sys
from collections import OrderedDict
from pathlib import Path

from check_multiqc_sources import check_sources_file
from cohort_utils import (
    compute_sample_rows_sha256,
    infer_flags_from_inventory,
    load_verified_marker,
    parse_and_validate_samplesheet,
    verify_sample_outputs,
)


def compress_indices(indices: list[int]) -> str:
    if not indices:
        return ""
    sorted_idx = sorted(set(indices))
    ranges: list[str] = []
    start = prev = sorted_idx[0]
    for cur in sorted_idx[1:]:
        if cur == prev + 1:
            prev = cur
        else:
            ranges.append(f"{start}" if start == prev else f"{start}-{prev}")
            start = prev = cur
    ranges.append(f"{start}" if start == prev else f"{start}-{prev}")
    return ",".join(ranges)


def read_assigned_sum(count_file: Path) -> int:
    total = 0.0
    with count_file.open("r", encoding="utf-8") as fh:
        rows = csv.reader((l for l in fh if not l.startswith("#")), delimiter="\t")
        next(rows, None)
        for r in rows:
            if len(r) >= 7:
                total += float(r[6])
    return int(round(total))


def check_cram_ok(sample_dir: Path, sample: str) -> str:
    cram_f = sample_dir / "cram" / f"{sample}.cram"
    chk = sample_dir / "cram" / f"{sample}.cram_check.tsv"
    if not chk.is_file() or not cram_f.is_file() or cram_f.stat().st_size == 0:
        return "none"
    txt = chk.read_text(encoding="utf-8")
    required = ("file_end", "index", "read_count", "read_content", "reference", "alignments")
    return "pass" if all(f"{name}\tpass\t" in txt for name in required) else "fail"


def write_filtered_qc_table(src_qc: Path, dest_qc: Path, allowed_samples: set[str]) -> None:
    lines = src_qc.read_text(encoding="utf-8").splitlines()
    out_lines: list[str] = []
    seen_header = False
    for line in lines:
        if line.startswith("#") or not line.strip():
            out_lines.append(line)
            continue
        if not seen_header:
            out_lines.append(line)
            seen_header = True
            continue
        sample = line.split("\t", 1)[0].strip()
        if sample in allowed_samples:
            out_lines.append(line)
    dest_qc.write_text("\n".join(out_lines) + "\n", encoding="utf-8")


def stage_multiqc_inputs(
    per_sample_dir: Path,
    subset_samples: list[str],
    groups: OrderedDict[str, list[dict[str, str]]],
    counts_dir: Path,
    stage_dir: Path,
    manifest_out: Path,
) -> Path:
    if stage_dir.exists():
        shutil.rmtree(stage_dir)
    stage_dir.mkdir(parents=True, exist_ok=True)

    globs_and_spec = [
        ("qc/fastp/*.fastp.json", "fastp", "all_sections", "1"),
        ("qc/bowtie2/*.bowtie2.log", "Bowtie 2 / HiSAT2", "all_sections", "0"),
        ("qc/star/*.Log.final.out", "STAR", "SummaryLog", "0"),
        ("qc/nanoplot/*_NanoStats.txt", "NanoStat", "all_sections", "1"),
        ("qc/markduplicates/*.picard_md.metrics.txt", "Picard", "DuplicationMetrics", "0"),
        ("qc/markduplicates/*.samtools_md.json", "Samtools", "markdup", "0"),
        ("qc/samtools/flagstat/*.flagstat", "Samtools", "flagstat", "1"),
        ("qc/samtools/idxstats/*.idxstats", "Samtools", "idxstats", "1"),
        ("qc/samtools/stats/*.stats", "Samtools", "stats", "1"),
        ("qc/featurecounts/all/*_all.featureCounts.tsv.summary", "featureCounts", "all_sections", "1"),
    ]

    suffix_map = {
        ("fastp", "all_sections"): ".fastp.json",
        ("Bowtie 2 / HiSAT2", "all_sections"): ".bowtie2.log",
        ("STAR", "SummaryLog"): ".Log.final.out",
        ("NanoStat", "all_sections"): "_NanoStats.txt",
        ("Picard", "DuplicationMetrics"): ".picard_md.metrics.txt",
        ("Samtools", "markdup"): ".samtools_md.json",
        ("Samtools", "flagstat"): ".flagstat",
        ("Samtools", "idxstats"): ".idxstats",
        ("Samtools", "stats"): ".stats",
        ("featureCounts", "all_sections"): "_all.featureCounts.tsv.summary",
    }

    manifest_rows: list[str] = []
    seen_dest: set[str] = set()
    missing_qc: list[str] = []

    for sample in subset_samples:
        sdir = per_sample_dir / sample
        rt = groups[sample][0]["read_type"]
        n_lanes = len(groups[sample])

        # Verify expected core per-sample QC files are actually present on disk
        required_files = [
            sdir / "qc/samtools/flagstat" / f"{sample}.flagstat",
            sdir / "qc/samtools/idxstats" / f"{sample}.idxstats",
            sdir / "qc/samtools/stats" / f"{sample}.stats",
            sdir / "qc/featurecounts/all" / f"{sample}_all.featureCounts.tsv.summary",
        ]
        if rt != "nanopore":
            if n_lanes == 1:
                required_files.append(sdir / "qc/fastp" / f"{sample}.fastp.json")
            else:
                for i in range(1, n_lanes + 1):
                    required_files.append(sdir / "qc/fastp" / f"{sample}_T{i}.fastp.json")
        for rf in required_files:
            if not rf.is_file() or rf.stat().st_size == 0:
                missing_qc.append(f"{sample}: missing {rf.relative_to(sdir)}")

        for pattern, mod, sec, req in globs_and_spec:
            for src in sorted(sdir.glob(pattern)):
                if not src.is_file() or src.stat().st_size == 0:
                    continue
                if src.name in seen_dest:
                    raise SystemExit(
                        f"ERROR: Duplicate MultiQC staged filename '{src.name}' encountered for sample '{sample}'"
                    )
                seen_dest.add(src.name)
                shutil.copy2(src, stage_dir / src.name)
                suf = suffix_map[(mod, sec)]
                lbl = src.name[: -len(suf)] if src.name.endswith(suf) else sample
                manifest_rows.append(f"{mod}\t{sec}\t{lbl}\t{src.name}\t{req}")

    if missing_qc:
        raise SystemExit(
            "ERROR: Missing required per-sample QC file(s) before MultiQC staging:\n  "
            + "\n  ".join(missing_qc[:20])
        )

    allowed_set = set(subset_samples)
    for qc_name in ("all_assignment_qc_mqc.tsv", "unique_assignment_qc_mqc.tsv"):
        qc_path = counts_dir / qc_name
        if qc_path.is_file() and qc_path.stat().st_size > 0:
            write_filtered_qc_table(qc_path, stage_dir / qc_name, allowed_set)

    manifest_out.parent.mkdir(parents=True, exist_ok=True)
    manifest_out.write_text(
        "\n".join(["module\tsection\tlabel\tsource\trequired"] + sorted(manifest_rows)) + "\n",
        encoding="utf-8",
    )
    return manifest_out


def load_strict_featurecounts(path: Path) -> tuple[dict[str, tuple[str, ...]], dict[str, int]]:
    with path.open("r", encoding="utf-8") as fh:
        rows = csv.reader((l for l in fh if not l.startswith("#")), delimiter="\t")
        hdr = next(rows, None)
        if not hdr or len(hdr) != 7:
            raise ValueError(f"Expected 7 columns in {path}, got {hdr}")
        meta: dict[str, tuple[str, ...]] = {}
        cnt: dict[str, int] = {}
        for r in rows:
            meta[r[0]] = tuple(r[:6])
            cnt[r[0]] = int(float(r[6]))
        return meta, cnt


def compare_against_myrnaseq(
    completed: list[str],
    groups: OrderedDict[str, list[dict[str, str]]],
    per_sample_dir: Path,
    myrnaseq_results: Path,
    out_tsv: Path,
) -> int:
    failures = 0
    rows_out: list[list[object]] = []
    for sample in completed:
        rt = groups[sample][0]["read_type"]
        old_kind = "paired" if rt == "paired" else "single"
        for branch in ("all", "unique"):
            old_p = myrnaseq_results / sample / f"{sample}_counts_{old_kind}_{branch}.txt"
            new_p = per_sample_dir / sample / "counts/per_sample" / branch / f"{sample}_{branch}.featureCounts.tsv"
            if not old_p.is_file():
                rows_out.append([sample, rt, branch, "MISSING_OLD", 0, 0, 0, -1, -1])
                failures += 1
                continue
            om, oc = load_strict_featurecounts(old_p)
            nm, nc = load_strict_featurecounts(new_p)
            if om != nm:
                rows_out.append([sample, rt, branch, "META_MISMATCH", len(oc), sum(oc.values()), sum(nc.values()), -1, -1])
                failures += 1
                continue
            diffs = [abs(nc[g] - oc[g]) for g in oc]
            n_diff = sum(1 for d in diffs if d > 0)
            max_diff = max(diffs) if diffs else 0
            status = "EXACT_MATCH" if n_diff == 0 else "DIFFERS"
            if n_diff > 0:
                failures += 1
            rows_out.append([sample, rt, branch, status, len(oc), sum(oc.values()), sum(nc.values()), n_diff, max_diff])

    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "read_type", "branch", "status", "n_genes", "old_sum", "new_sum", "n_diff", "max_diff"])
        w.writerows(rows_out)

    print(
        f"Parity vs myRna-seq ({len(rows_out)} count tables across {len(completed)} sample(s)): "
        f"{len(rows_out) - failures}/{len(rows_out)} exact matches -> {out_tsv}",
        file=sys.stderr,
    )
    return failures


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samplesheet", required=True, type=Path, help="Full cohort samplesheet.csv")
    p.add_argument("--per-sample-dir", required=True, type=Path, help="Directory holding <sample>/ per-task outputs")
    p.add_argument("--outdir", required=True, type=Path, help="Output directory for merged cohort tables and MultiQC")
    p.add_argument(
        "--allow-partial",
        action="store_true",
        help="Aggregate completed samples even when some samplesheet entries are missing",
    )
    p.add_argument(
        "--no-verified-marker",
        action="store_true",
        help="Do not require <sample>/.verified_ok (checks count+summary and inventory presence only)",
    )
    p.add_argument("--min-assigned-fraction", type=float, default=0.05, help="Threshold forwarded to merge_counts_tpm.py")
    p.add_argument("--fail-on-zero", action="store_true", help="Fail if any aggregated sample has 0 assigned reads")
    p.add_argument("--run-multiqc", action="store_true", help="Run cohort MultiQC and verify multiqc_sources.txt")
    p.add_argument(
        "--multiqc-mode",
        default="split",
        choices=("split", "combined", "both"),
        help="MultiQC report layout: 'split' (default: separate paired/single/nanopore reports), 'combined', or 'both'",
    )
    p.add_argument(
        "--multiqc-cmd",
        default="multiqc",
        help="Command prefix to run multiqc (e.g. 'multiqc' or 'apptainer exec --cleanenv multiqc.img multiqc')",
    )
    p.add_argument("--multiqc-config", type=Path, default=None, help="Path to multiqc_config.yml")
    p.add_argument(
        "--compare-myrnaseq",
        type=Path,
        default=None,
        help="Optional myRna-seq results dir for automated exact count parity audit across all completed samples",
    )
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    # Normalize all paths immediately so child subprocesses with custom cwd never break on relative paths
    samplesheet_path = args.samplesheet.resolve()
    per_sample_dir = args.per_sample_dir.resolve()
    outdir = args.outdir.resolve()
    compare_dir = args.compare_myrnaseq.resolve() if args.compare_myrnaseq is not None else None

    bin_dir = Path(__file__).resolve().parent
    repo_dir = bin_dir.parent
    merge_script = bin_dir / "merge_counts_tpm.py"
    mqc_config = (args.multiqc_config.resolve() if args.multiqc_config else (repo_dir / "assets/multiqc_config.yml").resolve())

    _fieldnames, groups = parse_and_validate_samplesheet(samplesheet_path)
    ordered_samples = list(groups.keys())

    completed: list[str] = []
    missing_samples: list[str] = []
    missing_indices: list[int] = []
    mismatch_errors: list[str] = []
    observed_config_sigs: dict[str, set[str]] = {}

    for task_idx, sample in enumerate(ordered_samples, start=1):
        sdir = per_sample_dir / sample
        marker = load_verified_marker(sdir / ".verified_ok")
        all_cnt = sdir / "counts/per_sample/all" / f"{sample}_all.featureCounts.tsv"
        all_sum = sdir / "qc/featurecounts/all" / f"{sample}_all.featureCounts.tsv.summary"
        uniq_cnt = sdir / "counts/per_sample/unique" / f"{sample}_unique.featureCounts.tsv"
        uniq_sum = sdir / "qc/featurecounts/unique" / f"{sample}_unique.featureCounts.tsv.summary"

        has_marker = True if args.no_verified_marker else (marker is not None)
        has_files = all(p.is_file() and p.stat().st_size > 0 for p in (all_cnt, all_sum, uniq_cnt, uniq_sum))
        if not (has_marker and has_files):
            missing_samples.append(sample)
            missing_indices.append(task_idx)
            continue

        # Validate v2 fingerprint against current samplesheet rows + verify published inventory/CRAM integrity
        if marker is not None and marker.get("schema_version") == 2:
            cur_rows_sha = compute_sample_rows_sha256(groups[sample])
            if marker.get("sample_rows_sha256") != cur_rows_sha:
                mismatch_errors.append(
                    f"Sample '{sample}' (task {task_idx}): samplesheet rows changed since verification "
                    f"(recorded lanes={marker.get('n_lanes')}, current lanes={len(groups[sample])})"
                )
                continue
            flags = marker.get("flags", {})
            inv_ok, inv_msg = verify_sample_outputs(
                sample_dir=sdir,
                sample=sample,
                save_bam=bool(flags.get("save_bam", False)),
                write_cram=bool(flags.get("write_cram", False)),
                skip_coverage=bool(flags.get("skip_coverage", False)),
                skip_multiqc=bool(flags.get("skip_multiqc", True)),
            )
            if not inv_ok:
                print(f"WARNING: Published outputs damaged for '{sample}': {inv_msg}", file=sys.stderr)
                missing_samples.append(sample)
                missing_indices.append(task_idx)
                continue
            observed_config_sigs.setdefault("profiles", set()).add(str(marker.get("profiles", "")))
            observed_config_sigs.setdefault("pipeline_rev", set()).add(str(marker.get("pipeline_rev", "")))
        elif (sdir / "pipeline_info" / "run_inventory.tsv").is_file():
            # Legacy v1 marker or --no-verified-marker: infer expected categories from run_inventory.tsv
            # (not file presence on disk) so deleting cram/bam/coverage still triggers integrity failure.
            has_bam, has_cram, has_cov = infer_flags_from_inventory(sdir)
            inv_ok, inv_msg = verify_sample_outputs(
                sample_dir=sdir,
                sample=sample,
                save_bam=has_bam,
                write_cram=has_cram,
                skip_coverage=not has_cov,
                skip_multiqc=True,
            )
            if not inv_ok:
                print(f"WARNING: Published outputs damaged for '{sample}': {inv_msg}", file=sys.stderr)
                missing_samples.append(sample)
                missing_indices.append(task_idx)
                continue

        completed.append(sample)

    if mismatch_errors:
        print("ERROR: Stale/mismatched per-sample results detected:\n  " + "\n  ".join(mismatch_errors), file=sys.stderr)
        return 1

    if len(observed_config_sigs.get("profiles", set())) > 1:
        print(
            f"ERROR: Samples were run with mixed profiles across the cohort: {sorted(observed_config_sigs['profiles'])}",
            file=sys.stderr,
        )
        return 1

    if missing_samples:
        array_spec = compress_indices(missing_indices)
        msg = (
            f"{len(missing_samples)}/{len(ordered_samples)} sample(s) missing or damaged: "
            f"{missing_samples[:10]}{'...' if len(missing_samples) > 10 else ''}\n"
            f"Resubmit missing Slurm array tasks with: --array={array_spec}"
        )
        if not args.allow_partial:
            print(f"ERROR: {msg}", file=sys.stderr)
            return 1
        print(f"WARNING (--allow-partial): {msg}", file=sys.stderr)

    if not completed:
        print("ERROR: Zero completed samples available to aggregate.", file=sys.stderr)
        return 1

    outdir.mkdir(parents=True, exist_ok=True)
    counts_out = outdir / "counts"
    counts_out.mkdir(parents=True, exist_ok=True)

    # Merge all and unique count/TPM/RPKM matrices using merge_counts_tpm.py verbatim
    for branch in ("all", "unique"):
        manifest_path = (counts_out / f"{branch}_manifest.tsv").resolve()
        with manifest_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["sample_id", "count_file", "summary_file"])
            for sample in sorted(completed):
                sdir = per_sample_dir / sample
                cpath = (sdir / "counts/per_sample" / branch / f"{sample}_{branch}.featureCounts.tsv").resolve()
                spath = (sdir / "qc/featurecounts" / branch / f"{sample}_{branch}.featureCounts.tsv.summary").resolve()
                w.writerow([sample, str(cpath), str(spath)])

        cmd = [
            sys.executable,
            str(merge_script),
            "--prefix",
            branch,
            "--manifest",
            str(manifest_path),
            "--expected-samples",
            ",".join(sorted(completed)),
            "--min-assigned-fraction",
            str(args.min_assigned_fraction),
        ]
        if args.fail_on_zero:
            cmd.append("--fail-on-zero")
        subprocess.run(cmd, cwd=counts_out, check=True)

    # Write cohort_manifest.tsv summarizing every completed sample
    manifest_out = outdir / "cohort_manifest.tsv"
    with manifest_out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            ["sample", "read_type", "n_lanes", "verified_ok", "cram_status", "bw_all", "bw_unique", "assigned_all", "assigned_unique"]
        )
        for sample in completed:
            sdir = per_sample_dir / sample
            bw_all = (sdir / "coverage/all" / f"{sample}_all.bigWig").is_file()
            bw_uniq = (sdir / "coverage/unique" / f"{sample}_unique.bigWig").is_file()
            a_sum = read_assigned_sum(sdir / "counts/per_sample/all" / f"{sample}_all.featureCounts.tsv")
            u_sum = read_assigned_sum(sdir / "counts/per_sample/unique" / f"{sample}_unique.featureCounts.tsv")
            w.writerow(
                [
                    sample,
                    groups[sample][0]["read_type"],
                    len(groups[sample]),
                    "yes" if (sdir / ".verified_ok").is_file() else "no",
                    check_cram_ok(sdir, sample),
                    "yes" if bw_all else "no",
                    "yes" if bw_uniq else "no",
                    a_sum,
                    u_sum,
                ]
            )

    if args.run_multiqc:
        if not mqc_config.is_file():
            raise SystemExit(f"ERROR: MultiQC config not found: {mqc_config}")

        mqc_groups: list[tuple[str, list[str], str]] = []
        if args.multiqc_mode in ("split", "both"):
            for rt in ("paired", "single", "nanopore"):
                rt_samples = [s for s in completed if groups[s][0]["read_type"] == rt]
                if rt_samples:
                    mqc_groups.append((rt, rt_samples, f"mtinti/nf-tryprnaseq cohort QC — {rt} (N={len(rt_samples)})"))
        if args.multiqc_mode in ("combined", "both"):
            mqc_groups.append(("combined", completed, f"mtinti/nf-tryprnaseq cohort QC — all samples (N={len(completed)})"))

        for group_name, group_samples, title in mqc_groups:
            stage_dir = outdir / "multiqc_inputs" / group_name
            mqc_out = outdir / "multiqc" / group_name
            mqc_out.mkdir(parents=True, exist_ok=True)
            exp_manifest = stage_multiqc_inputs(
                per_sample_dir,
                group_samples,
                groups,
                counts_out,
                stage_dir,
                mqc_out / "expected_multiqc_sources.tsv",
            )

            cmd = shlex.split(args.multiqc_cmd) + [
                "--force",
                "--title",
                title,
                "--filename",
                "multiqc_report.html",
                "--config",
                str(mqc_config),
                "--outdir",
                str(mqc_out),
                str(stage_dir),
            ]
            subprocess.run(cmd, check=True)

            sources_file = mqc_out / "multiqc_data" / "multiqc_sources.txt"
            if not sources_file.is_file():
                sources_file = mqc_out / "multiqc_report_data" / "multiqc_sources.txt"
            checked, errors = check_sources_file(sources_file, expected_manifest=exp_manifest)
            if errors:
                for e in errors:
                    print(f"ERROR [{group_name}]: {e}", file=sys.stderr)
                return 1
            print(
                f"OK [{group_name}]: MultiQC verified ({checked} source mappings, 0 collisions) -> {mqc_out / 'multiqc_report.html'}",
                file=sys.stderr,
            )

    parity_failures = 0
    if compare_dir is not None:
        parity_failures = compare_against_myrnaseq(
            completed,
            groups,
            per_sample_dir,
            compare_dir,
            outdir / "parity_vs_myrnaseq.tsv",
        )

    print(
        f"OK: Aggregated {len(completed)}/{len(ordered_samples)} sample(s) -> {outdir}",
        file=sys.stderr,
    )
    return 1 if parity_failures > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
