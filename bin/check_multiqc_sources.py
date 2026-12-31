#!/usr/bin/env python3
"""Verify MultiQC multiqc_sources.txt preserves literal sample/lane IDs with zero collisions."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

EXPECTED_SUFFIXES: dict[tuple[str, str], str] = {
    ("NanoStat", "all_sections"): "_NanoStats.txt",
    ("Samtools", "idxstats"): ".idxstats",
    ("Samtools", "flagstat"): ".flagstat",
    ("Samtools", "stats"): ".stats",
    ("fastp", "all_sections"): ".fastp.json",
    ("Bowtie 2", "all_sections"): ".bowtie2.log",
    ("Picard", "DuplicationMetrics"): ".picard_md.metrics.txt",
    ("featureCounts", "all_sections"): "_all.featureCounts.tsv.summary",
}


def check_sources_file(sources_path: Path) -> tuple[int, list[str]]:
    if not sources_path.is_file() or sources_path.stat().st_size == 0:
        return 0, [f"Missing or empty MultiQC sources file: {sources_path}"]

    errors: list[str] = []
    seen: Counter[tuple[str, str, str]] = Counter()
    sources_by_key: dict[tuple[str, str, str], list[str]] = {}
    checked = 0

    with sources_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        expected_cols = ["Module", "Section", "Sample Name", "Source"]
        if reader.fieldnames != expected_cols:
            return 0, [f"Unexpected header in {sources_path}: {reader.fieldnames}"]

        for row in reader:
            mod = (row["Module"] or "").strip()
            sec = (row["Section"] or "").strip()
            label = (row["Sample Name"] or "").strip()
            src_name = Path((row["Source"] or "").strip()).name
            checked += 1

            key = (mod, sec, label)
            seen[key] += 1
            sources_by_key.setdefault(key, []).append(src_name)

            suffix = EXPECTED_SUFFIXES.get((mod, sec))
            if suffix is not None:
                if not src_name.endswith(suffix):
                    errors.append(
                        f"Unexpected source filename for ({mod}, {sec}): '{src_name}' (expected '*{suffix}')"
                    )
                else:
                    expected_label = src_name[: -len(suffix)]
                    if label != expected_label:
                        errors.append(
                            f"MultiQC label mismatch for ({mod}, {sec}): source '{src_name}' "
                            f"was attributed to '{label}' instead of '{expected_label}'"
                        )

    for key, count in sorted(seen.items()):
        if count > 1:
            errors.append(
                f"MultiQC sample collision for {key}: {count} sources merged ({sources_by_key[key]})"
            )

    return checked, errors


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("multiqc_data", type=Path, help="Path to multiqc_data directory or multiqc_sources.txt")
    args = p.parse_args(argv)

    sources_path = args.multiqc_data / "multiqc_sources.txt" if args.multiqc_data.is_dir() else args.multiqc_data
    checked, errors = check_sources_file(sources_path)
    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        print(f"MultiQC source verification failed with {len(errors)} error(s).", file=sys.stderr)
        return 1

    print(f"OK: Verified {checked} MultiQC source mapping(s) with 0 collisions in {sources_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
