#!/usr/bin/env python3
"""Aggregate per-sample array outputs into cohort count/TPM/RPKM matrices and MultiQC.

Reuses `merge_counts_tpm.py` verbatim so split Slurm-array runs produce matrices
byte-identical to a single combined Nextflow run, stages per-sample QC logs for
cohort-wide MultiQC with `check_multiqc_sources.py` collision verification, and
optionally audits exact count parity against an existing `myRna-seq` results tree.
"""

from __future__ import annotations

import argparse
import csv
import os
import shlex
import shutil
import subprocess
import sys
from collections import OrderedDict
from pathlib import Path

from check_multiqc_sources import check_sources_file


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


def parse_samplesheet(path: Path) -> OrderedDict[str, dict[str, object]]:
    if not path.is_file():
        raise SystemExit(f"ERROR: Samplesheet not found: {path}")
    samples: OrderedDict[str, dict[str, object]] = OrderedDict()
    with path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or "sample" not in reader.fieldnames or "read_type" not in reader.fieldnames:
            raise SystemExit(f"ERROR: Samplesheet must include 'sample' and 'read_type' columns: {path}")
        for row in reader:
            sid = (row["sample"] or "").strip()
            rt = (row["read_type"] or "").strip().lower()
            if not sid:
                continue
            entry = samples.setdefault(sid, {"read_type": rt, "n_lanes": 0})
            entry["n_lanes"] = int(entry["n_lanes"]) + 1
    if not samples:
        raise SystemExit(f"ERROR: Zero samples in samplesheet: {path}")
    return samples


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
    chk = sample_dir / "cram" / f"{sample}.cram_check.tsv"
    if not chk.is_file():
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
    counts_dir: Path,
    stage_dir: Path,
    manifest_out: Path,
) -> Path:
    if stage_dir.exists():
        shutil.rmtree(stage_dir)
    stage_dir.mkdir(parents=True, exist_ok=True)

    globs_and_spec = [
        ("qc/fastp/*.fastp.json", "fastp", "all_sections", "_fastp", "1"),
        ("qc/bowtie2/*.bowtie2.log", "Bowtie 2 / HiSAT2", "all_sections", "", "0"),
        ("qc/nanoplot/*_NanoStats.txt", "NanoStat", "all_sections", "", "1"),
        ("qc/markduplicates/*.picard_md.metrics.txt", "Picard", "DuplicationMetrics", "", "0"),
        ("qc/samtools/flagstat/*.flagstat", "Samtools", "flagstat", "", "1"),
        ("qc/samtools/idxstats/*.idxstats", "Samtools", "idxstats", "", "1"),
        ("qc/samtools/stats/*.stats", "Samtools", "stats", "", "1"),
        ("qc/featurecounts/all/*_all.featureCounts.tsv.summary", "featureCounts", "all_sections", "", "1"),
    ]

    suffix_map = {
        ("fastp", "all_sections"): ".fastp.json",
        ("Bowtie 2 / HiSAT2", "all_sections"): ".bowtie2.log",
        ("NanoStat", "all_sections"): "_NanoStats.txt",
        ("Picard", "DuplicationMetrics"): ".picard_md.metrics.txt",
        ("Samtools", "flagstat"): ".flagstat",
        ("Samtools", "idxstats"): ".idxstats",
        ("Samtools", "stats"): ".stats",
        ("featureCounts", "all_sections"): "_all.featureCounts.tsv.summary",
    }

    manifest_rows: list[str] = []
    seen_dest: set[str] = set()
    for sample in subset_samples:
        sdir = per_sample_dir / sample
        for pattern, mod, sec, _tag, req in globs_and_spec:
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

    # Stage assignment QC tables filtered to this MultiQC subset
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
    samples_meta: OrderedDict[str, dict[str, object]],
    per_sample_dir: Path,
    myrnaseq_results: Path,
    out_tsv: Path,
) -> int:
    failures = 0
    rows_out: list[list[object]] = []
    for sample in completed:
        rt = str(samples_meta[sample]["read_type"])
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
        help="Do not require <sample>/.verified_ok (checks count+summary presence only)",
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
    bin_dir = Path(__file__).resolve().parent
    repo_dir = bin_dir.parent
    merge_script = bin_dir / "merge_counts_tpm.py"
    mqc_config = args.multiqc_config or (repo_dir / "assets/multiqc_config.yml")

    samples_meta = parse_samplesheet(args.samplesheet)
    ordered_samples = list(samples_meta.keys())

    completed: list[str] = []
    missing_samples: list[str] = []
    missing_indices: list[int] = []

    for task_idx, sample in enumerate(ordered_samples, start=1):
        sdir = args.per_sample_dir / sample
        ok_marker = sdir / ".verified_ok"
        all_cnt = sdir / "counts/per_sample/all" / f"{sample}_all.featureCounts.tsv"
        all_sum = sdir / "qc/featurecounts/all" / f"{sample}_all.featureCounts.tsv.summary"
        uniq_cnt = sdir / "counts/per_sample/unique" / f"{sample}_unique.featureCounts.tsv"
        uniq_sum = sdir / "qc/featurecounts/unique" / f"{sample}_unique.featureCounts.tsv.summary"

        has_marker = True if args.no_verified_marker else ok_marker.is_file()
        has_files = all(p.is_file() and p.stat().st_size > 0 for p in (all_cnt, all_sum, uniq_cnt, uniq_sum))
        if has_marker and has_files:
            completed.append(sample)
        else:
            missing_samples.append(sample)
            missing_indices.append(task_idx)

    if missing_samples:
        array_spec = compress_indices(missing_indices)
        msg = (
            f"{len(missing_samples)}/{len(ordered_samples)} sample(s) missing or unverified: "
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

    args.outdir.mkdir(parents=True, exist_ok=True)
    counts_out = args.outdir / "counts"
    counts_out.mkdir(parents=True, exist_ok=True)

    # Merge all and unique count/TPM/RPKM matrices using merge_counts_tpm.py verbatim
    for branch in ("all", "unique"):
        manifest_path = counts_out / f"{branch}_manifest.tsv"
        with manifest_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["sample_id", "count_file", "summary_file"])
            for sample in sorted(completed):
                sdir = args.per_sample_dir / sample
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
    manifest_out = args.outdir / "cohort_manifest.tsv"
    with manifest_out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            ["sample", "read_type", "n_lanes", "verified_ok", "cram_status", "bw_all", "bw_unique", "assigned_all", "assigned_unique"]
        )
        for sample in completed:
            sdir = args.per_sample_dir / sample
            bw_all = (sdir / "coverage/all" / f"{sample}_all.bigWig").is_file()
            bw_uniq = (sdir / "coverage/unique" / f"{sample}_unique.bigWig").is_file()
            a_sum = read_assigned_sum(sdir / "counts/per_sample/all" / f"{sample}_all.featureCounts.tsv")
            u_sum = read_assigned_sum(sdir / "counts/per_sample/unique" / f"{sample}_unique.featureCounts.tsv")
            w.writerow(
                [
                    sample,
                    samples_meta[sample]["read_type"],
                    samples_meta[sample]["n_lanes"],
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
                rt_samples = [s for s in completed if str(samples_meta[s]["read_type"]) == rt]
                if rt_samples:
                    mqc_groups.append((rt, rt_samples, f"mtinti/nf-tryprnaseq cohort QC — {rt} (N={len(rt_samples)})"))
        if args.multiqc_mode in ("combined", "both"):
            mqc_groups.append(("combined", completed, f"mtinti/nf-tryprnaseq cohort QC — all samples (N={len(completed)})"))

        for group_name, group_samples, title in mqc_groups:
            stage_dir = args.outdir / "multiqc_inputs" / group_name
            mqc_out = args.outdir / "multiqc" / group_name
            mqc_out.mkdir(parents=True, exist_ok=True)
            exp_manifest = stage_multiqc_inputs(
                args.per_sample_dir,
                group_samples,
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
                str(mqc_config.resolve()),
                "--outdir",
                str(mqc_out.resolve()),
                str(stage_dir.resolve()),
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
    if args.compare_myrnaseq is not None:
        parity_failures = compare_against_myrnaseq(
            completed,
            samples_meta,
            args.per_sample_dir,
            args.compare_myrnaseq,
            args.outdir / "parity_vs_myrnaseq.tsv",
        )

    print(
        f"OK: Aggregated {len(completed)}/{len(ordered_samples)} sample(s) -> {args.outdir}",
        file=sys.stderr,
    )
    return 1 if parity_failures > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
