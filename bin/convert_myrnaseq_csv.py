#!/usr/bin/env python3
"""Convert a myRna-seq CSV sample sheet into a mtinti/nf-tryprnaseq samplesheet.csv.

Preserves multi-lane run_tag grouping, per-row RG library names (`<sample_name>_lib`),
SRA accessions (`source_type=sra_paired`), Nanopore read_type, and rewrites ENA
ftp://ftp.sra.ebi.ac.uk/ URLs to https:// by default for HPC compute nodes.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import OrderedDict
from pathlib import Path

ENA_FTP_PREFIX = "ftp://ftp.sra.ebi.ac.uk/"
ENA_HTTPS_PREFIX = "https://ftp.sra.ebi.ac.uk/"


def parse_index_spec(spec: str) -> set[int]:
    indices: set[int] = set()
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            lo_s, hi_s = part.split("-", 1)
            lo, hi = int(lo_s), int(hi_s)
            if lo < 1 or hi < lo:
                raise SystemExit(f"ERROR: Invalid index range '{part}'")
            indices.update(range(lo, hi + 1))
        else:
            val = int(part)
            if val < 1:
                raise SystemExit(f"ERROR: Index must be >= 1, got '{part}'")
            indices.add(val)
    return indices


def normalize_path(val: str, source_type: str, base_dir: Path | None, keep_ftp: bool) -> str:
    val = val.strip()
    if not val:
        return ""
    if source_type == "ftp" or val.startswith(("http://", "https://", "ftp://")):
        if not keep_ftp and val.startswith(ENA_FTP_PREFIX):
            return ENA_HTTPS_PREFIX + val[len(ENA_FTP_PREFIX) :]
        return val
    if source_type == "sra_paired":
        return val
    p = Path(val)
    if base_dir is not None and not p.is_absolute():
        return str((base_dir / p).resolve())
    return val


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", "--input", required=True, type=Path, help="Input myRna-seq CSV file")
    p.add_argument("-o", "--output", required=True, type=Path, help="Output tryprnaseq samplesheet.csv")
    p.add_argument(
        "--strandedness",
        default="unstranded",
        choices=("unstranded", "forward", "reverse"),
        help="Default strandedness when input CSV has no strandedness column (default: unstranded)",
    )
    p.add_argument(
        "--base-dir",
        type=Path,
        default=None,
        help="Optional base directory to resolve relative local FASTQ paths against",
    )
    p.add_argument("--keep-ftp", action="store_true", help="Do not rewrite ENA ftp:// URLs to https://")
    p.add_argument(
        "--samples",
        default="",
        help="Optional comma-separated list of target sample IDs (after run_tag grouping) to include",
    )
    p.add_argument(
        "--indices",
        default="",
        help="Optional 1-indexed unique-sample indices/ranges (e.g. '1-5,223,380-385') to include",
    )
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if not args.input.is_file():
        raise SystemExit(f"ERROR: Input CSV not found: {args.input}")

    with args.input.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        required = {"sample_name", "read_type", "source_type", "file_path_1"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise SystemExit(
                f"ERROR: Input CSV must contain columns {sorted(required)}, got {reader.fieldnames}"
            )
        raw_rows = list(reader)

    if not raw_rows:
        raise SystemExit(f"ERROR: Input CSV has zero data rows: {args.input}")

    grouped: OrderedDict[str, list[dict[str, str]]] = OrderedDict()
    for idx, row in enumerate(raw_rows, start=2):
        sname = (row.get("sample_name") or "").strip()
        run_tag = (row.get("run_tag") or "").strip()
        sample_id = run_tag or sname
        read_type = (row.get("read_type") or "").strip().lower()
        source_type = (row.get("source_type") or "").strip().lower()
        fp1 = (row.get("file_path_1") or "").strip()
        fp2 = (row.get("file_path_2") or "").strip()
        md5_1 = (row.get("checksum_1") or "").strip().lower()
        md5_2 = (row.get("checksum_2") or "").strip().lower()
        strand = (row.get("strandedness") or "").strip().lower() or args.strandedness

        if not sample_id or not sname:
            raise SystemExit(f"ERROR: Row {idx} has empty sample_name")
        if read_type not in ("paired", "single", "nanopore"):
            raise SystemExit(f"ERROR: Row {idx} ({sname}) has unsupported read_type '{read_type}'")
        if source_type not in ("local", "ftp", "sra_paired"):
            raise SystemExit(f"ERROR: Row {idx} ({sname}) has unsupported source_type '{source_type}'")
        if not fp1:
            raise SystemExit(f"ERROR: Row {idx} ({sname}) has empty file_path_1")

        if source_type == "sra_paired":
            out_fq1 = fp1
            out_fq2 = ""
            out_m1 = ""
            out_m2 = ""
        else:
            out_fq1 = normalize_path(fp1, source_type, args.base_dir, args.keep_ftp)
            out_fq2 = normalize_path(fp2, source_type, args.base_dir, args.keep_ftp) if read_type == "paired" else ""
            out_m1 = md5_1
            out_m2 = md5_2 if read_type == "paired" else ""

        grouped.setdefault(sample_id, []).append(
            {
                "sample": sample_id,
                "fastq_1": out_fq1,
                "fastq_2": out_fq2,
                "read_type": read_type,
                "strandedness": strand,
                "md5_1": out_m1,
                "md5_2": out_m2,
                "library": f"{sname}_lib",
            }
        )

    ordered_samples = list(grouped.keys())
    selected_set: set[str] | None = None
    if args.samples.strip():
        wanted = [s.strip() for s in args.samples.split(",") if s.strip()]
        unknown = [s for s in wanted if s not in grouped]
        if unknown:
            raise SystemExit(f"ERROR: Unknown sample ID(s) in --samples: {unknown}")
        selected_set = set(wanted)

    if args.indices.strip():
        idx_set = parse_index_spec(args.indices)
        out_of_bounds = sorted(i for i in idx_set if i > len(ordered_samples))
        if out_of_bounds:
            raise SystemExit(
                f"ERROR: Index/indices out of range (1..{len(ordered_samples)}): {out_of_bounds}"
            )
        by_idx = {ordered_samples[i - 1] for i in idx_set}
        selected_set = by_idx if selected_set is None else (selected_set & by_idx)

    out_rows: list[dict[str, str]] = []
    n_samples = 0
    for sid in ordered_samples:
        if selected_set is not None and sid not in selected_set:
            continue
        n_samples += 1
        out_rows.extend(grouped[sid])

    if not out_rows:
        raise SystemExit("ERROR: Filter matched zero samples.")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["sample", "fastq_1", "fastq_2", "read_type", "strandedness", "md5_1", "md5_2", "library"]
    with args.output.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    print(
        f"OK: Converted {len(out_rows)} row(s) across {n_samples} unique sample(s) -> {args.output}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
