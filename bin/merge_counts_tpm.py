#!/usr/bin/env python3
"""Merge per-sample featureCounts tables into cohort counts, TPM, RPKM, and assignment QC.

Manifest-driven (never infers sample identity from filenames and never silently
drops dotfiles or missing summaries). Reusable both inside COUNTS_MERGE_TPM and
for downstream cross-run cohort aggregation.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

META_COLS = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix", required=True, help="Output prefix (e.g. 'all' or 'unique')")
    p.add_argument("--manifest", required=True, help="TSV with columns: sample_id, count_file, summary_file")
    p.add_argument("--counts-dir", default="counts", help="Directory containing staged count files")
    p.add_argument("--summaries-dir", default="summaries", help="Directory containing staged summary files")
    p.add_argument(
        "--expected-samples",
        default="",
        help="Optional comma-separated list of expected sample IDs (exact set match enforced when set)",
    )
    p.add_argument("--fail-on-zero", action="store_true", help="Exit non-zero if any sample has 0 assigned reads")
    p.add_argument(
        "--min-assigned-fraction",
        type=float,
        default=0.05,
        help="Minimum featureCounts Assigned/Total fraction before flagging LOW_ASSIGNMENT",
    )
    return p.parse_args()


def load_summary(spath: Path) -> tuple[float, float]:
    if not spath.is_file() or spath.stat().st_size == 0:
        raise SystemExit(f"ERROR: Missing or empty featureCounts summary file: '{spath}'")
    assigned = None
    total = 0.0
    with spath.open("r", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        if not header or len(header) != 2:
            raise SystemExit(
                f"ERROR: Expected exactly 2 columns (Status + 1 sample) in summary '{spath.name}', "
                f"got {len(header) if header else 0}"
            )
        for row in reader:
            if not row:
                continue
            if len(row) != 2:
                raise SystemExit(f"ERROR: Malformed row in summary '{spath.name}': {row}")
            val = float(row[1])
            total += val
            if row[0] == "Assigned":
                assigned = val
    if assigned is None:
        raise SystemExit(f"ERROR: Summary file '{spath.name}' has no 'Assigned' row")
    return assigned, total


def load_counts(fpath: Path) -> tuple[list[str], dict[str, dict[str, str]], dict[str, float]]:
    if not fpath.is_file() or fpath.stat().st_size == 0:
        raise SystemExit(f"ERROR: Missing or empty featureCounts table: '{fpath}'")
    with fpath.open("r", encoding="utf-8") as fh:
        lines = [line for line in fh if not line.startswith("#")]

    reader = csv.DictReader(lines, delimiter="\t")
    if reader.fieldnames is None or len(reader.fieldnames) != 7:
        raise SystemExit(
            f"ERROR: Expected exactly 7 columns (6 metadata + 1 count column) in '{fpath.name}', "
            f"found {len(reader.fieldnames) if reader.fieldnames else 0}: {reader.fieldnames}"
        )
    if list(reader.fieldnames[:6]) != META_COLS:
        raise SystemExit(
            f"ERROR: Unexpected featureCounts metadata header in '{fpath.name}': {reader.fieldnames[:6]}"
        )
    count_col = reader.fieldnames[6]

    order: list[str] = []
    meta: dict[str, dict[str, str]] = {}
    counts: dict[str, float] = {}
    for row in reader:
        gid = row["Geneid"]
        if gid in counts:
            raise SystemExit(f"ERROR: Duplicate Geneid '{gid}' found in '{fpath.name}'")
        order.append(gid)
        meta[gid] = {c: row[c] for c in META_COLS}
        counts[gid] = float(row[count_col])

    if not order:
        raise SystemExit(f"ERROR: Zero feature rows in '{fpath.name}'")
    return order, meta, counts


def write_matrix(
    out_path: str,
    gene_order: list[str],
    gene_meta: dict[str, dict[str, str]],
    samples: list[str],
    data: dict[str, dict[str, float]],
    is_int_like: bool = False,
) -> None:
    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(META_COLS + samples)
        for gid in gene_order:
            row = [gene_meta[gid][c] for c in META_COLS]
            for s in samples:
                val = data[s][gid]
                if is_int_like and float(val).is_integer():
                    row.append(str(int(val)))
                else:
                    row.append(f"{val:.6f}")
            writer.writerow(row)


def main() -> None:
    args = parse_args()
    counts_dir = Path(args.counts_dir)
    summaries_dir = Path(args.summaries_dir)
    manifest_path = Path(args.manifest)

    if not manifest_path.is_file() or manifest_path.stat().st_size == 0:
        raise SystemExit(f"ERROR: Missing or empty manifest: '{manifest_path}'")

    entries: list[tuple[str, Path, Path]] = []
    seen_samples: set[str] = set()
    with manifest_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        expected_cols = ["sample_id", "count_file", "summary_file"]
        if reader.fieldnames != expected_cols:
            raise SystemExit(
                f"ERROR: Manifest '{manifest_path}' must have header {expected_cols}, got {reader.fieldnames}"
            )
        for row in reader:
            sid = (row["sample_id"] or "").strip()
            cfile = (row["count_file"] or "").strip()
            sfile = (row["summary_file"] or "").strip()
            if not sid or not cfile or not sfile:
                raise SystemExit(f"ERROR: Incomplete manifest row: {row}")
            if sid in seen_samples:
                raise SystemExit(f"ERROR: Duplicate sample_id '{sid}' in manifest '{manifest_path}'")
            seen_samples.add(sid)

            cpath = Path(cfile) if Path(cfile).is_file() else counts_dir / Path(cfile).name
            spath = Path(sfile) if Path(sfile).is_file() else summaries_dir / Path(sfile).name
            entries.append((sid, cpath, spath))

    if not entries:
        raise SystemExit(f"ERROR: Zero sample rows in manifest '{manifest_path}'")

    if args.expected_samples.strip():
        expected_list = [s.strip() for s in args.expected_samples.split(",") if s.strip()]
        if len(expected_list) != len(set(expected_list)):
            raise SystemExit(f"ERROR: Duplicate IDs in --expected-samples: {expected_list}")
        expected_set = set(expected_list)
        if seen_samples != expected_set:
            missing = sorted(expected_set - seen_samples)
            extra = sorted(seen_samples - expected_set)
            raise SystemExit(
                f"ERROR: [{args.prefix}] Sample completeness mismatch! "
                f"missing={missing}, extra={extra}"
            )

    ref_gene_order: list[str] | None = None
    ref_gene_meta: dict[str, dict[str, str]] | None = None
    ref_file: str | None = None
    sample_counts: dict[str, dict[str, float]] = {}
    summary_stats: dict[str, tuple[float, float]] = {}

    for sid, cpath, spath in sorted(entries, key=lambda x: x[0]):
        s_assigned, s_total = load_summary(spath)
        summary_stats[sid] = (s_assigned, s_total)

        cur_order, cur_meta, counts_for_sample = load_counts(cpath)
        if ref_gene_order is None:
            ref_gene_order = cur_order
            ref_gene_meta = cur_meta
            ref_file = cpath.name
        else:
            assert ref_gene_meta is not None
            ref_set = set(ref_gene_order)
            cur_set = set(cur_order)
            if ref_set != cur_set:
                missing = sorted(ref_set - cur_set)[:5]
                extra = sorted(cur_set - ref_set)[:5]
                raise SystemExit(
                    f"ERROR: Gene set mismatch between '{ref_file}' and '{cpath.name}' "
                    f"(missing={missing}, extra={extra})"
                )
            for gid in ref_gene_order:
                if cur_meta[gid] != ref_gene_meta[gid]:
                    raise SystemExit(
                        f"ERROR: Feature metadata mismatch for Geneid '{gid}' between "
                        f"'{ref_file}' ({ref_gene_meta[gid]}) and '{cpath.name}' ({cur_meta[gid]})"
                    )
        sample_counts[sid] = counts_for_sample

    assert ref_gene_order is not None and ref_gene_meta is not None
    samples = sorted(sample_counts.keys())
    gene_order = ref_gene_order
    gene_meta = ref_gene_meta

    sample_tpm: dict[str, dict[str, float]] = {}
    sample_rpkm: dict[str, dict[str, float]] = {}
    for s in samples:
        raw = sample_counts[s]
        rpk: dict[str, float] = {}
        total_counts = 0.0
        total_rpk = 0.0
        for gid in gene_order:
            c = raw[gid]
            length_bp = float(gene_meta[gid]["Length"])
            total_counts += c
            val_rpk = (c / (length_bp / 1000.0)) if length_bp > 0 else 0.0
            rpk[gid] = val_rpk
            total_rpk += val_rpk

        sample_tpm[s] = {
            gid: (1e6 * rpk[gid] / total_rpk) if total_rpk > 0 else 0.0
            for gid in gene_order
        }
        sample_rpkm[s] = {
            gid: (1e9 * raw[gid] / (total_counts * float(gene_meta[gid]["Length"])))
            if (total_counts > 0 and float(gene_meta[gid]["Length"]) > 0)
            else 0.0
            for gid in gene_order
        }

    # Always write cohort matrices first so one empty library never drops good samples
    write_matrix(f"{args.prefix}_counts_matrix.tsv", gene_order, gene_meta, samples, sample_counts, is_int_like=True)
    write_matrix(f"{args.prefix}_tpm_matrix.tsv", gene_order, gene_meta, samples, sample_tpm, is_int_like=False)
    write_matrix(f"{args.prefix}_rpkm_matrix.tsv", gene_order, gene_meta, samples, sample_rpkm, is_int_like=False)

    zero_samples: list[str] = []
    qc_path = f"{args.prefix}_assignment_qc_mqc.tsv"
    with open(qc_path, "w", encoding="utf-8", newline="") as fh:
        fh.write(f"# id: 'tryprnaseq_assignment_qc_{args.prefix}'\n")
        fh.write(f"# section_name: 'Feature Assignment QC ({args.prefix})'\n")
        fh.write(
            f"# description: 'Per-sample featureCounts assignment totals and low-assignment flags "
            f"(min_assigned_fraction = {args.min_assigned_fraction:.2f}).'\n"
        )
        fh.write("# plot_type: 'table'\n")
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["Sample", "Assigned_Counts", "Summary_Assigned", "Summary_Total", "Assigned_Pct", "QC_Status"])
        for s in samples:
            count_sum = sum(sample_counts[s].values())
            s_assigned, s_total = summary_stats[s]
            frac = (s_assigned / s_total) if s_total > 0 else 0.0
            pct = 100.0 * frac
            if count_sum <= 0 or s_assigned <= 0:
                status = "ZERO_COUNTS"
                zero_samples.append(s)
                print(
                    f"WARNING: [{args.prefix}] Sample '{s}' has 0 assigned reads "
                    f"(summary total={int(s_total)}). Check strandedness, reference genome, MAPQ, or swapped mates.",
                    file=sys.stderr,
                )
            elif frac < args.min_assigned_fraction:
                status = "LOW_ASSIGNMENT"
                print(
                    f"WARNING: [{args.prefix}] Sample '{s}' has low feature assignment: "
                    f"{int(s_assigned)}/{int(s_total)} ({pct:.2f}% < {100.0 * args.min_assigned_fraction:.2f}% threshold).",
                    file=sys.stderr,
                )
            else:
                status = "PASS"
            writer.writerow([
                s,
                int(count_sum) if float(count_sum).is_integer() else f"{count_sum:.2f}",
                int(s_assigned) if float(s_assigned).is_integer() else f"{s_assigned:.2f}",
                int(s_total) if float(s_total).is_integer() else f"{s_total:.2f}",
                f"{pct:.2f}",
                status,
            ])

    if args.fail_on_zero and zero_samples:
        raise SystemExit(
            f"ERROR: [{args.prefix}] --fail_on_zero_counts is enabled and {len(zero_samples)} sample(s) "
            f"had 0 assigned reads: {', '.join(zero_samples)}"
        )


if __name__ == "__main__":
    main()
