#!/usr/bin/env python3
"""Verify expected pipeline deliverables and emit/check pipeline_info/run_inventory.tsv.

Two modes:
1. Task mode (default, invoked by VERIFY_RUN_COMPLETENESS inside Nextflow):
   Verifies staged task outputs for every expected sample and requested output
   category (missing, empty, or unexpected extra files all fail) and writes a
   deterministic `run_inventory.tsv` recording exact relative publication paths
   (`category`, `sample`, `relpath`, `bytes`).
2. Publication-check mode (`--verify-outdir <OUTDIR> [--inventory <TSV>]`):
   Invoked by a cluster launcher *after* Nextflow exits 0 to confirm every
   inventory entry was actually published under `<OUTDIR>` with matching byte
   size, no duplicate rows, complete CRAM archive evidence (all 5 files,
   CRAM/CRAI MD5 digests, and 6-check pass status), MultiQC source mapping
   integrity when MultiQC is required, and (when `--expected-samples` is
   provided) exact match against both the reconstructed deliverable set and
   all 6 published count/TPM/RPKM matrix headers + 2 assignment QC tables.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from collections import Counter
from pathlib import Path

from check_multiqc_sources import check_sources_file

CRAM_CHECKS = ("file_end", "index", "read_count", "read_content", "reference", "alignments")
CRAM_SUFFIXES = (".cram", ".cram.crai", ".cram.md5", ".cram_check.tsv", ".cram_reference.tsv")
MATRIX_RELPATHS = (
    "counts/all_counts_matrix.tsv",
    "counts/all_tpm_matrix.tsv",
    "counts/all_rpkm_matrix.tsv",
    "counts/unique_counts_matrix.tsv",
    "counts/unique_tpm_matrix.tsv",
    "counts/unique_rpkm_matrix.tsv",
)
QC_TABLE_RELPATHS = (
    "counts/all_assignment_qc_mqc.tsv",
    "counts/unique_assignment_qc_mqc.tsv",
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    # Shared expectation options (required in task mode; independent cross-check in --verify-outdir mode)
    p.add_argument("--expected-samples", default="", help="Comma-separated expected sample IDs")
    p.add_argument("--expect-bam", action="store_true", help="Require bam/<sample>.bam + .bai")
    p.add_argument("--expect-cram", action="store_true", help="Require all 5 cram/<sample>.* archive files")
    p.add_argument("--expect-coverage", action="store_true", help="Require all + unique bigWig tracks")

    # Task mode staged directory paths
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
    p.add_argument(
        "--custom-multiqc-config",
        action="store_true",
        help="Relax literal MultiQC sample-label suffix check when run used a custom --multiqc_config",
    )
    return p.parse_args(argv)


def parse_expected_samples(raw: str) -> list[str]:
    items = [s.strip() for s in raw.split(",") if s.strip()]
    if not items:
        raise ValueError("--expected-samples must list at least one sample ID.")
    if len(items) != len(set(items)):
        raise ValueError(f"Duplicate IDs in --expected-samples: {items}")
    return sorted(items)


def expected_deliverables(
    samples: list[str],
    expect_bam: bool,
    expect_cram: bool,
    expect_coverage: bool,
) -> list[tuple[str, str, str, str]]:
    """Return expected (category, sample, staged_filename, published_relpath) tuples."""
    rows: list[tuple[str, str, str, str]] = []
    for name in (
        "all_counts_matrix.tsv",
        "all_tpm_matrix.tsv",
        "all_rpkm_matrix.tsv",
        "all_assignment_qc_mqc.tsv",
    ):
        rows.append(("counts_all", "COHORT", name, f"counts/{name}"))
    for name in (
        "unique_counts_matrix.tsv",
        "unique_tpm_matrix.tsv",
        "unique_rpkm_matrix.tsv",
        "unique_assignment_qc_mqc.tsv",
    ):
        rows.append(("counts_unique", "COHORT", name, f"counts/{name}"))
    if expect_bam:
        for s in samples:
            for ext in ("bam", "bam.bai"):
                rows.append(("bam", s, f"{s}.{ext}", f"bam/{s}.{ext}"))
    if expect_cram:
        for s in samples:
            for suf in CRAM_SUFFIXES:
                rows.append(("cram", s, f"{s}{suf}", f"cram/{s}{suf}"))
    if expect_coverage:
        for s in samples:
            rows.append(("coverage_all", s, f"{s}_all.bigWig", f"coverage/all/{s}_all.bigWig"))
            rows.append(("coverage_unique", s, f"{s}_unique.bigWig", f"coverage/unique/{s}_unique.bigWig"))
    return rows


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
    try:
        expected = parse_expected_samples(args.expected_samples)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    dir_by_cat = {
        "counts_all": args.all_mat_dir,
        "counts_unique": args.uniq_mat_dir,
        "bam": args.bam_dir,
        "cram": args.cram_dir,
        "coverage_all": args.bw_all_dir,
        "coverage_unique": args.bw_uniq_dir,
    }
    by_cat: dict[str, list[tuple[str, str, str]]] = {}
    for cat, sample, fname, relpath in expected_deliverables(
        expected, args.expect_bam, args.expect_cram, args.expect_coverage
    ):
        by_cat.setdefault(cat, []).append((sample, fname, relpath))

    errors: list[str] = []
    inventory: list[tuple[str, str, str, int]] = []
    for cat, items in by_cat.items():
        verify_staged_category(cat, dir_by_cat[cat], items, errors, inventory)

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


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_cram_integrity(
    outdir: Path,
    sample: str,
    seen_relpaths: set[str],
    errors: list[str],
) -> None:
    cram_dir = outdir / "cram"

    # Every observed CRAM sample must have all 5 archive deliverables in inventory AND on disk.
    for suf in CRAM_SUFFIXES:
        rel = f"cram/{sample}{suf}"
        if rel not in seen_relpaths:
            errors.append(f"Incomplete CRAM inventory for '{sample}': missing {rel}")
        target = outdir / rel
        if not target.is_file() or target.stat().st_size == 0:
            errors.append(f"Missing or empty CRAM archive file on disk: {rel}")

    chk_path = cram_dir / f"{sample}.cram_check.tsv"
    if chk_path.is_file() and chk_path.stat().st_size > 0:
        with chk_path.open("r", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            observed = Counter((row.get("check", ""), row.get("result", "")) for row in reader)
        expected = Counter((c, "pass") for c in CRAM_CHECKS)
        if observed != expected:
            errors.append(f"CRAM check failure or unexpected rows in cram/{sample}.cram_check.tsv")

    md5_path = cram_dir / f"{sample}.cram.md5"
    if md5_path.is_file() and md5_path.stat().st_size > 0:
        recorded: dict[str, str] = {}
        for line in md5_path.read_text(encoding="utf-8").splitlines():
            parts = line.strip().split()
            if not parts:
                continue
            if len(parts) != 2:
                errors.append(f"Malformed MD5 line in cram/{sample}.cram.md5: {line!r}")
                continue
            digest, fname = parts[0].lower(), Path(parts[1]).name
            if fname in recorded:
                errors.append(f"Duplicate entry '{fname}' in cram/{sample}.cram.md5")
            recorded[fname] = digest

        required_targets = {f"{sample}.cram", f"{sample}.cram.crai"}
        missing_targets = sorted(required_targets - set(recorded.keys()))
        if missing_targets:
            errors.append(f"cram/{sample}.cram.md5 missing checksum entries for: {missing_targets}")

        for fname, exp_digest in sorted(recorded.items()):
            target = cram_dir / fname
            if not target.is_file():
                errors.append(f"Checksum target missing for cram/{sample}.cram.md5: cram/{fname}")
                continue
            act_digest = md5_file(target)
            if act_digest != exp_digest:
                errors.append(
                    f"MD5 mismatch for cram/{fname}: expected {exp_digest}, actual {act_digest}"
                )


def verify_cohort_tables(outdir: Path, expected_samples: list[str], errors: list[str]) -> None:
    for rel in MATRIX_RELPATHS:
        path = outdir / rel
        if not path.is_file() or path.stat().st_size == 0:
            errors.append(f"Published matrix missing or empty: {rel}")
            continue
        with path.open("r", encoding="utf-8") as fh:
            header = next(csv.reader(fh, delimiter="\t"), [])
        observed_samples = header[6:]
        if observed_samples != expected_samples:
            errors.append(
                f"Matrix sample header mismatch in {rel}: expected {expected_samples}, found {observed_samples}"
            )

    for rel in QC_TABLE_RELPATHS:
        path = outdir / rel
        if not path.is_file() or path.stat().st_size == 0:
            errors.append(f"Published assignment QC table missing or empty: {rel}")
            continue
        lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip() and not line.startswith("#")]
        if len(lines) < 2:
            errors.append(f"Published assignment QC table has no sample rows: {rel}")
            continue
        rows = list(csv.reader(lines[1:], delimiter="\t"))
        observed_samples = sorted(row[0] for row in rows if row)
        if observed_samples != expected_samples:
            errors.append(
                f"Assignment QC sample mismatch in {rel}: expected {expected_samples}, found {observed_samples}"
            )


def run_verify_outdir_mode(args: argparse.Namespace) -> int:
    outdir = Path(args.verify_outdir)
    inv_path = Path(args.inventory) if args.inventory else outdir / "pipeline_info" / "run_inventory.tsv"

    if not outdir.is_dir():
        print(f"ERROR: --verify-outdir does not exist: {outdir}", file=sys.stderr)
        return 1
    if not inv_path.is_file() or inv_path.stat().st_size == 0:
        print(f"ERROR: Missing or empty inventory file: {inv_path}", file=sys.stderr)
        return 1
    if (args.expect_bam or args.expect_cram or args.expect_coverage) and not args.expected_samples.strip():
        print(
            "ERROR: --expect-bam/--expect-cram/--expect-coverage in --verify-outdir mode require --expected-samples.",
            file=sys.stderr,
        )
        return 1

    errors: list[str] = []
    seen_relpaths: set[str] = set()
    observed_keys: Counter[tuple[str, str, str]] = Counter()
    cram_samples: set[str] = set()
    checked = 0

    with inv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames != ["category", "sample", "relpath", "bytes"]:
            print(f"ERROR: Unexpected inventory header in {inv_path}: {reader.fieldnames}", file=sys.stderr)
            return 1
        for row in reader:
            cat = (row["category"] or "").strip()
            sample = (row["sample"] or "").strip()
            relpath = (row["relpath"] or "").strip()
            exp_bytes = int(row["bytes"])
            checked += 1

            if relpath in seen_relpaths:
                errors.append(f"Duplicate relpath in inventory: {relpath}")
            seen_relpaths.add(relpath)
            observed_keys[(cat, sample, relpath)] += 1

            if cat == "cram" and sample:
                cram_samples.add(sample)

            target = outdir / relpath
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

    # Independently verify expected deliverables + cohort matrix/QC headers when --expected-samples is supplied
    if args.expected_samples.strip():
        try:
            expected_samples = parse_expected_samples(args.expected_samples)
        except ValueError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1
        expected_keys = Counter(
            (cat, sample, relpath)
            for cat, sample, _fname, relpath in expected_deliverables(
                expected_samples, args.expect_bam, args.expect_cram, args.expect_coverage
            )
        )
        missing_rows = sorted((expected_keys - observed_keys).elements())
        extra_rows = sorted((observed_keys - expected_keys).elements())
        if missing_rows:
            errors.append(f"Inventory missing expected deliverable(s): {[r[2] for r in missing_rows]}")
        if extra_rows:
            errors.append(f"Inventory has unexpected or duplicate deliverable(s): {[r[2] for r in extra_rows]}")
        verify_cohort_tables(outdir, expected_samples, errors)

    # Verify complete 5-file CRAM archive + MD5 digests + 6-check status for every observed archive
    for sample in sorted(cram_samples):
        verify_cram_integrity(outdir, sample, seen_relpaths, errors)

    for extra_rel in args.require_file:
        target = outdir / extra_rel
        if not target.is_file() or target.stat().st_size == 0:
            errors.append(f"Required post-run file missing or empty: {extra_rel}")
        elif extra_rel == "multiqc/multiqc_report.html":
            mqc_sources = outdir / "multiqc" / "multiqc_data" / "multiqc_sources.txt"
            exp_mqc = outdir / "pipeline_info" / "expected_multiqc_sources.tsv"
            _n, mqc_errors = check_sources_file(
                mqc_sources,
                expected_manifest=exp_mqc,
                custom_config=args.custom_multiqc_config,
            )
            errors.extend(mqc_errors)

    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        print(f"Published output verification failed with {len(errors)} error(s).", file=sys.stderr)
        return 1

    print(
        f"OK: Verified {checked} inventory file(s), {len(cram_samples)} CRAM archive digest(s), "
        f"and {len(args.require_file)} extra file(s) in {outdir}"
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.verify_outdir:
        return run_verify_outdir_mode(args)
    return run_task_mode(args)


if __name__ == "__main__":
    raise SystemExit(main())
