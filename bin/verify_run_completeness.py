#!/usr/bin/env python3
"""Verify expected pipeline deliverables and emit/check pipeline_info/run_inventory.tsv.

Two modes:
1. Task mode (default, invoked by VERIFY_RUN_COMPLETENESS inside Nextflow):
   Verifies staged task outputs for every expected sample and requested output
   category (missing, empty, or unexpected extra files all fail) and writes a
   deterministic `run_inventory.tsv` recording exact relative publication paths
   (`category`, `sample`, `relpath`, `bytes`).
2. Publication-check mode (`--verify-outdir <OUTDIR> --inventory <TSV>`):
   Invoked by a cluster launcher *after* Nextflow exits 0 to confirm every
   inventory entry was actually published under `<OUTDIR>` with matching byte
   size, plus any post-inventory files (e.g. `multiqc/multiqc_report.html`).
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    # Task mode options
    p.add_argument("--expected-samples", default="", help="Comma-separated expected sample IDs")
    p.add_argument("--expect-bam", action="store_true", help="Require bam/<sample>.bam + .bai")
    p.add_argument("--expect-cram", action="store_true", help="Require all 5 cram/<sample>.* archive files")
    p.add_argument("--expect-coverage", action="store_true", help="Require all + unique bigWig tracks")
    p.add_argument("--all-mat-dir", default="all_mat", help="Staged all-reads matrix directory")
    p.add_argument("--uniq-mat-dir", default="uniq_mat", help="Staged unique-reads matrix directory")
    p.add_argument("--bam-dir", default="bam", help="Staged BAM+BAI directory")
    p.add_argument("--cram-dir", default="cram", help="Staged CRAM archive directory")
    p.add_argument("--bw-all-dir", default="bw_all", help="Staged all-reads bigWig directory")
    p.add_argument("--bw-uniq-dir", default="bw_uniq", help="Staged unique-reads bigWig directory")
    p.add_argument("--output", default="run_inventory.tsv", help="Output inventory TSV path")

    # Post-run publication verification mode
    p.add_argument("--verify-outdir", default="", help="Verify published files under this --outdir against --inventory")
    p.add_argument("--inventory", default="", help="Path to run_inventory.tsv for --verify-outdir mode")
    p.add_argument(
        "--require-file",
        action="append",
        default=[],
        help="Additional relative path under --verify-outdir that must exist and be non-empty (repeatable)",
    )
    return p.parse_args(argv)


def staged_map(dirname: str) -> dict[str, Path]:
    d = Path(dirname)
    if not d.is_dir():
        return {}
    return {p.name: p for p in d.iterdir() if p.is_file()}


def verify_staged_category(
    category: str,
    staged_dir: str,
    expected_items: list[tuple[str, str, str]],
    errors: list[str],
    inventory: list[tuple[str, str, str, int]],
) -> None:
    """Verify exact non-empty file set for one category.

    expected_items: list of (sample, staged_filename, published_relpath)
    """
    files = staged_map(staged_dir)
    expected_names: set[str] = set()
    for sample, name, relpath in expected_items:
        expected_names.add(name)
        p = files.get(name)
        if p is None or not p.is_file() or p.stat().st_size == 0:
            errors.append(f"Missing or empty {category} deliverable: {relpath}")
        else:
            inventory.append((category, sample, relpath, p.stat().st_size))

    extra = sorted(set(files.keys()) - expected_names)
    if extra:
        errors.append(f"Unexpected extra file(s) in {category}: {extra}")


def run_task_mode(args: argparse.Namespace) -> int:
    raw_samples = [s.strip() for s in args.expected_samples.split(",") if s.strip()]
    if not raw_samples:
        print("ERROR: --expected-samples must list at least one sample ID.", file=sys.stderr)
        return 1
    if len(raw_samples) != len(set(raw_samples)):
        print(f"ERROR: Duplicate IDs in --expected-samples: {raw_samples}", file=sys.stderr)
        return 1
    expected = sorted(raw_samples)

    errors: list[str] = []
    inventory: list[tuple[str, str, str, int]] = []

    # 1. Cohort matrices + assignment QC tables (always required)
    verify_staged_category(
        "counts_all",
        args.all_mat_dir,
        [
            ("COHORT", name, f"counts/{name}")
            for name in (
                "all_counts_matrix.tsv",
                "all_tpm_matrix.tsv",
                "all_rpkm_matrix.tsv",
                "all_assignment_qc_mqc.tsv",
            )
        ],
        errors,
        inventory,
    )
    verify_staged_category(
        "counts_unique",
        args.uniq_mat_dir,
        [
            ("COHORT", name, f"counts/{name}")
            for name in (
                "unique_counts_matrix.tsv",
                "unique_tpm_matrix.tsv",
                "unique_rpkm_matrix.tsv",
                "unique_assignment_qc_mqc.tsv",
            )
        ],
        errors,
        inventory,
    )

    # 2. Optional BAM+BAI export (--save_bam)
    if args.expect_bam:
        verify_staged_category(
            "bam",
            args.bam_dir,
            [
                (s, f"{s}.{ext}", f"bam/{s}.{ext}")
                for s in expected
                for ext in ("bam", "bam.bai")
            ],
            errors,
            inventory,
        )

    # 3. Optional verified CRAM archives (--write_cram)
    if args.expect_cram:
        verify_staged_category(
            "cram",
            args.cram_dir,
            [
                (s, f"{s}{suf}", f"cram/{s}{suf}")
                for s in expected
                for suf in (".cram", ".cram.crai", ".cram.md5", ".cram_check.tsv", ".cram_reference.tsv")
            ],
            errors,
            inventory,
        )

    # 4. Coverage bigWigs (required unless --skip_coverage)
    if args.expect_coverage:
        verify_staged_category(
            "coverage_all",
            args.bw_all_dir,
            [(s, f"{s}_all.bigWig", f"coverage/all/{s}_all.bigWig") for s in expected],
            errors,
            inventory,
        )
        verify_staged_category(
            "coverage_unique",
            args.bw_uniq_dir,
            [(s, f"{s}_unique.bigWig", f"coverage/unique/{s}_unique.bigWig") for s in expected],
            errors,
            inventory,
        )

    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        print(f"Run completeness verification failed with {len(errors)} error(s).", file=sys.stderr)
        return 1

    with open(args.output, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["category", "sample", "relpath", "bytes"])
        for row in sorted(inventory):
            writer.writerow(row)
    return 0


def run_verify_outdir_mode(args: argparse.Namespace) -> int:
    outdir = Path(args.verify_outdir)
    inv_path = Path(args.inventory) if args.inventory else outdir / "pipeline_info" / "run_inventory.tsv"

    if not outdir.is_dir():
        print(f"ERROR: --verify-outdir does not exist: {outdir}", file=sys.stderr)
        return 1
    if not inv_path.is_file() or inv_path.stat().st_size == 0:
        print(f"ERROR: Missing or empty inventory file: {inv_path}", file=sys.stderr)
        return 1

    errors: list[str] = []
    checked = 0
    with inv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames != ["category", "sample", "relpath", "bytes"]:
            print(f"ERROR: Unexpected inventory header in {inv_path}: {reader.fieldnames}", file=sys.stderr)
            return 1
        for row in reader:
            relpath = (row["relpath"] or "").strip()
            exp_bytes = int(row["bytes"])
            target = outdir / relpath
            checked += 1
            if not target.is_file():
                errors.append(f"Published file missing: {relpath}")
            else:
                actual_bytes = target.stat().st_size
                if actual_bytes == 0 or actual_bytes != exp_bytes:
                    errors.append(
                        f"Published file size mismatch for {relpath}: expected {exp_bytes} bytes, found {actual_bytes}"
                    )

    if checked == 0:
        errors.append(f"Inventory file contains zero entries: {inv_path}")

    for extra_rel in args.require_file:
        target = outdir / extra_rel
        if not target.is_file() or target.stat().st_size == 0:
            errors.append(f"Required post-run file missing or empty: {extra_rel}")

    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        print(f"Published output verification failed with {len(errors)} error(s).", file=sys.stderr)
        return 1

    print(f"OK: Verified {checked} inventory file(s) and {len(args.require_file)} extra file(s) in {outdir}")
    return 0


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.verify_outdir:
        return run_verify_outdir_mode(args)
    return run_task_mode(args)


if __name__ == "__main__":
    raise SystemExit(main())
