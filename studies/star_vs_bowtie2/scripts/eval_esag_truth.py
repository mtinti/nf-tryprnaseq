#!/usr/bin/env python3
"""Evaluate read-by-read ESAG placement accuracy against a fixed input-derived truth set.

Reads EVERY simulated fragment header directly from `--input-fastq` so the ground-truth
denominator (`true_bes_frags` and per-gene `true_frags`) is strictly invariant across
aligners and filter settings, regardless of whether an aligner drops unmapped records.
Missing fragments are explicitly tallied (`missing_frags`) and counted as misses;
duplicate fragment records in featureCounts CORE output are tallied (`dup_frags`) and
deduplicated so no fragment is counted twice.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import os
from collections import Counter


def parse_name(name: str) -> tuple[str, int, int, str, int]:
    origin, start, end, strand, copy = name.rsplit(":", 4)
    return origin, int(start), int(end), strand, int(copy)


class OriginTruth:
    def __init__(self, features_path: str) -> None:
        self.features: dict[str, list[tuple[int, int, str]]] = {}
        with open(features_path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                self.features.setdefault(row["origin"], []).append(
                    (int(row["start"]), int(row["end"]), row["gene"])
                )
        for rows in self.features.values():
            rows.sort()
        self.starts = {o: [r[0] for r in rows] for o, rows in self.features.items()}
        self.longest = {o: max(r[1] - r[0] + 1 for r in rows) for o, rows in self.features.items()}

    def genes_in(self, origin: str, start: int, end: int) -> set[str]:
        rows = self.features.get(origin)
        if not rows:
            return set()
        found: set[str] = set()
        idx = bisect.bisect_left(self.starts[origin], start - self.longest[origin])
        while idx < len(rows) and rows[idx][0] <= end:
            if rows[idx][1] >= start:
                found.add(rows[idx][2])
            idx += 1
        return found

    def true_genes(self, origin: str, start: int, end: int, read_len: int, paired: bool) -> tuple[str, ...]:
        if not paired:
            return tuple(sorted(self.genes_in(origin, start, end)))
        size = min(read_len, end - start + 1)
        return tuple(
            sorted(
                self.genes_in(origin, start, start + size - 1)
                | self.genes_in(origin, end - size + 1, end)
            )
        )


def open_text(path: str):
    return gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz") else open(path, "r", encoding="utf-8")


def load_input_read_names(fq_path: str) -> set[str]:
    names: set[str] = set()
    with open_text(fq_path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                raw = line[1:].strip().split()[0]
                if raw.endswith("/1") or raw.endswith("/2"):
                    raw = raw[:-2]
                names.add(raw)
    return names


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--core", required=True, help="featureCounts -R CORE assignment file")
    p.add_argument("--input-fastq", required=True, help="Input R1/SE FASTQ (.gz or plain) defining the fixed truth population")
    p.add_argument("--features", required=True, help="Path to origin_features.tsv")
    p.add_argument("--origins", required=True, help="Path to origins.tsv")
    p.add_argument("--out-summary", required=True, help="Summary TSV path (appended)")
    p.add_argument("--out-genes", required=True, help="Per-gene TSV path (appended)")
    p.add_argument("--kind", required=True, help="Library layout label (e.g. se50, se100, pe75, pe100, pe150)")
    p.add_argument("--error", required=True, help="Error model label (e.g. e0, e3)")
    p.add_argument("--setting", required=True, help="Aligner/filter setting label")
    args = p.parse_args()

    paired = args.kind.startswith("pe")
    read_len = int(args.kind[2:])

    truth = OriginTruth(args.features)
    origin_group: dict[str, str] = {}
    with open(args.origins, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            origin_group[r["origin"]] = r["group"]

    bes_genes: dict[str, str] = {}
    with open(args.features, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if origin_group.get(r["origin"]) == "bes":
                bes_genes[r["gene"]] = r["origin"]

    # Build fixed input-derived truth denominator over ALL simulated input fragments
    input_names = load_input_read_names(args.input_fastq)
    true_bes_total = 0
    g_true_tot: Counter[str] = Counter()
    for rname in input_names:
        origin, start, end, _strand, _copy = parse_name(rname)
        tgenes = truth.true_genes(origin, start, end, read_len, paired)
        tbes = [g for g in tgenes if g in bes_genes]
        if tbes:
            true_bes_total += 1
            for g in tbes:
                g_true_tot[g] += 1

    # Read CORE assignments, tracking duplicates and missing input fragments
    seen_core: set[str] = set()
    dup_frags = 0
    extra_frags = 0
    true_bes_correct = 0
    bes_count_total = 0
    bes_count_correct = 0
    bes_wrong_same_bes = 0
    bes_wrong_other_bes = 0
    bes_wrong_from_bes1 = 0
    bes_wrong_from_second = 0
    bes_wrong_near_other = 0

    g_true_hit: Counter[str] = Counter()
    g_cnt_tot: Counter[str] = Counter()
    g_cnt_wrong: Counter[str] = Counter()
    g_cnt_xbes: Counter[str] = Counter()
    g_cnt_sec: Counter[str] = Counter()

    with open(args.core, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            rname, status = parts[0], parts[1]
            if rname.endswith("/1") or rname.endswith("/2"):
                rname = rname[:-2]
            if rname in seen_core:
                dup_frags += 1
                continue
            seen_core.add(rname)
            if rname not in input_names:
                extra_frags += 1
                continue

            if status != "Assigned":
                continue

            assigned_str = parts[3] if len(parts) > 3 else ""
            assigned = [g for g in assigned_str.split(",") if g]
            if not assigned:
                continue

            origin, start, end, _strand, _copy = parse_name(rname)
            tgenes = truth.true_genes(origin, start, end, read_len, paired)
            tset = set(tgenes)
            ogroup = origin_group.get(origin, "other")
            aset = set(assigned)

            true_bes = [g for g in tgenes if g in bes_genes]
            if true_bes:
                hits = aset & set(true_bes)
                if hits:
                    true_bes_correct += 1
                    for g in hits:
                        g_true_hit[g] += 1

            for g in aset:
                if g not in bes_genes:
                    continue
                bes_count_total += 1
                g_cnt_tot[g] += 1
                if g in tset:
                    bes_count_correct += 1
                else:
                    g_cnt_wrong[g] += 1
                    target_bes = bes_genes[g]
                    if ogroup == "bes":
                        if origin == target_bes:
                            if tset:
                                bes_wrong_same_bes += 1
                            else:
                                bes_wrong_near_other += 1
                        else:
                            bes_wrong_other_bes += 1
                            g_cnt_xbes[g] += 1
                            if origin == "BES1":
                                bes_wrong_from_bes1 += 1
                    elif ogroup == "second_source" or origin.startswith("S2_"):
                        bes_wrong_from_second += 1
                        g_cnt_sec[g] += 1
                    else:
                        bes_wrong_near_other += 1

    missing_frags = len(input_names - seen_core)
    if extra_frags:
        raise ValueError(f"Found {extra_frags} unexpected read IDs in {args.core} absent from {args.input_fastq}")

    sens_list = sorted(g_true_hit[g] / g_true_tot[g] for g in bes_genes if g_true_tot[g] > 0)
    med_sens = sens_list[len(sens_list) // 2] if sens_list else 0.0
    ge20_sens = sum(1 for x in sens_list if x >= 0.20)

    hdr = [
        "kind", "error", "setting", "n_bes_genes",
        "input_frags_total", "missing_frags", "dup_frags",
        "true_bes_frags", "true_bes_recovered_frags",
        "sens_overall_pct", "sens_median_gene_pct", "n_genes_sens_ge20",
        "bes_counts_total", "bes_counts_correct", "bes_wrong_other_bes",
        "bes_wrong_from_BES1", "bes_wrong_from_SECOND", "bes_wrong_same_bes", "bes_wrong_near_other",
        "cross_bes_err_pct", "second_src_err_pct", "total_foreign_err_pct",
    ]
    cross_pct = 100.0 * bes_wrong_other_bes / max(bes_count_total, 1)
    sec_pct = 100.0 * bes_wrong_from_second / max(bes_count_total, 1)
    tot_for_pct = 100.0 * (bes_wrong_other_bes + bes_wrong_from_second + bes_wrong_same_bes) / max(bes_count_total, 1)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_summary)), exist_ok=True)
    write_hdr = not os.path.exists(args.out_summary)
    with open(args.out_summary, "a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        if write_hdr:
            w.writerow(hdr)
        w.writerow([
            args.kind, args.error, args.setting, len(sens_list),
            len(input_names), missing_frags, dup_frags,
            true_bes_total, true_bes_correct,
            f"{100.0 * true_bes_correct / max(true_bes_total, 1):.2f}",
            f"{100.0 * med_sens:.2f}",
            ge20_sens,
            bes_count_total, bes_count_correct, bes_wrong_other_bes,
            bes_wrong_from_bes1, bes_wrong_from_second, bes_wrong_same_bes, bes_wrong_near_other,
            f"{cross_pct:.4f}", f"{sec_pct:.4f}", f"{tot_for_pct:.4f}",
        ])

    write_ghdr = not os.path.exists(args.out_genes)
    with open(args.out_genes, "a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        if write_ghdr:
            w.writerow([
                "kind", "error", "setting", "gene", "bes", "true_frags", "true_hit",
                "sens_pct", "counted_tot", "counted_wrong", "from_other_bes", "from_second",
            ])
        for g in sorted(bes_genes):
            if g_true_tot[g] == 0 and g_cnt_tot[g] == 0:
                continue
            w.writerow([
                args.kind, args.error, args.setting, g, bes_genes[g],
                g_true_tot[g], g_true_hit[g],
                f"{100.0 * g_true_hit[g] / max(g_true_tot[g], 1):.2f}",
                g_cnt_tot[g], g_cnt_wrong[g], g_cnt_xbes[g], g_cnt_sec[g],
            ])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
