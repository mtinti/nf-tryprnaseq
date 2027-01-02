#!/usr/bin/env python3
"""Verify MultiQC multiqc_sources.txt against expected inputs with zero collisions."""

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
    ("Bowtie 2 / HiSAT2", "all_sections"): ".bowtie2.log",
    ("STAR", "SummaryLog"): ".Log.final.out",
    ("Picard", "DuplicationMetrics"): ".picard_md.metrics.txt",
    ("Samtools", "markdup"): ".samtools_md.json",
    ("featureCounts", "all_sections"): "_all.featureCounts.tsv.summary",
}


def load_expected_manifest(manifest_path: Path) -> list[tuple[str, str, str, str, bool]]:
    if not manifest_path.is_file() or manifest_path.stat().st_size == 0:
        raise ValueError(f"Missing or empty expected MultiQC manifest: {manifest_path}")
    rows: list[tuple[str, str, str, str, bool]] = []
    with manifest_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames != ["module", "section", "label", "source", "required"]:
            raise ValueError(f"Unexpected header in {manifest_path}: {reader.fieldnames}")
        for row in reader:
            req_raw = (row["required"] or "").strip()
            if req_raw not in ("0", "1"):
                raise ValueError(f"Invalid required flag '{req_raw}' in {manifest_path} (must be '0' or '1')")
            rows.append(
                (
                    (row["module"] or "").strip(),
                    (row["section"] or "").strip(),
                    (row["label"] or "").strip(),
                    (row["source"] or "").strip(),
                    req_raw == "1",
                )
            )
    if not rows:
        raise ValueError(f"Expected MultiQC manifest has zero entries: {manifest_path}")
    return rows


def check_sources_file(
    sources_path: Path,
    expected_manifest: Path | None = None,
    custom_config: bool = False,
) -> tuple[int, list[str]]:
    if not sources_path.is_file() or sources_path.stat().st_size == 0:
        return 0, [f"Missing or empty MultiQC sources file: {sources_path}"]

    errors: list[str] = []
    seen_labels: Counter[tuple[str, str, str]] = Counter()
    sources_by_key: dict[tuple[str, str, str], list[str]] = {}
    observed_full: Counter[tuple[str, str, str, str]] = Counter()
    observed_by_src: Counter[tuple[str, str, str]] = Counter()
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
            seen_labels[key] += 1
            sources_by_key.setdefault(key, []).append(src_name)

            if (mod, sec) in EXPECTED_SUFFIXES:
                observed_full[(mod, sec, label, src_name)] += 1
                observed_by_src[(mod, sec, src_name)] += 1

            suffix = EXPECTED_SUFFIXES.get((mod, sec))
            if suffix is not None and not custom_config:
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

    if checked == 0:
        errors.append(f"MultiQC sources file contains zero data rows (header-only): {sources_path}")

    for key, count in sorted(seen_labels.items()):
        if count > 1 and not custom_config:
            errors.append(
                f"MultiQC sample collision for {key}: {count} sources merged ({sources_by_key[key]})"
            )

    if expected_manifest is not None:
        try:
            exp_rows = load_expected_manifest(expected_manifest)
        except ValueError as exc:
            errors.append(str(exc))
            return checked, errors

        if custom_config:
            # Custom --multiqc_config may legitimately exclude modules or merge lane suffixes;
            # only reject unexpected/unknown sources outside the run's allowed manifest.
            allowed_src = Counter((m, s, src) for m, s, _lbl, src, _req in exp_rows)
            unexpected = sorted((observed_by_src - allowed_src).elements())
            if unexpected:
                errors.append(f"Unexpected MultiQC source(s): {unexpected}")
        else:
            allowed_full = Counter((m, s, lbl, src) for m, s, lbl, src, _req in exp_rows)
            required_full = Counter((m, s, lbl, src) for m, s, lbl, src, req in exp_rows if req)
            missing = sorted((required_full - observed_full).elements())
            unexpected = sorted((observed_full - allowed_full).elements())
            if missing:
                errors.append(f"Missing expected MultiQC source mapping(s): {missing}")
            if unexpected:
                errors.append(f"Unexpected MultiQC source mapping(s): {unexpected}")

    return checked, errors


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("multiqc_data", type=Path, help="Path to multiqc_data directory or multiqc_sources.txt")
    p.add_argument("--expected-manifest", type=Path, default=None, help="TSV of expected (module, section, label, source, required)")
    p.add_argument("--custom-config", action="store_true", help="Relax literal label matching when user supplied --multiqc_config")
    args = p.parse_args(argv)

    sources_path = args.multiqc_data / "multiqc_sources.txt" if args.multiqc_data.is_dir() else args.multiqc_data
    checked, errors = check_sources_file(
        sources_path,
        expected_manifest=args.expected_manifest,
        custom_config=args.custom_config,
    )
    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        print(f"MultiQC source verification failed with {len(errors)} error(s).", file=sys.stderr)
        return 1

    print(f"OK: Verified {checked} MultiQC source mapping(s) with 0 collisions in {sources_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
