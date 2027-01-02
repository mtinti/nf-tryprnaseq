#!/usr/bin/env python3
"""Reproduce all summary tables in studies/star_vs_bowtie2/README.md from tables/*.tsv."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--tables-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "tables",
        help="Directory containing the study TSV tables",
    )
    args = p.parse_args()
    tdir = args.tables_dir

    # 1. Ground-truth ESAG placement table (e3 = 0.3% substitution error)
    want_settings = [
        "bt2_e2e_q10",
        "star_e2e_sr1_deep",
        "star_e2e_sr2_deep",
        "star_e2e_sr1_mm04",
        "star_e2e_sr2_mm04",
        "star_e2e_sr2_mm03",
        "star_e2e_sr2_mm02",
    ]
    rows: list[dict[str, str]] = []
    for name in ("esag_truth_summary.tsv", "esag_truth_mmfix_summary.tsv"):
        fp = tdir / name
        if fp.is_file():
            for r in load_tsv(fp):
                if r["error"] == "e3" and r["setting"] in want_settings:
                    rows.append(r)

    k_ord = {"se50": 0, "se100": 1, "pe75": 2, "pe100": 3, "pe150": 4}
    s_ord = {s: i for i, s in enumerate(want_settings)}
    rows.sort(key=lambda r: (k_ord.get(r["kind"], 9), s_ord.get(r["setting"], 99)))

    print("## 1. Ground-Truth ESAG Placement (e3 = 0.3% error, tb927_plus_427_v1.0)\n")
    print("| Layout | Setting | Overall sens (%) | Median gene sens (%) | Genes >=20% | Cross-BES err (%) | From BES1 | SECOND-src err (%) |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for r in rows:
        print(
            f"| {r['kind']} | `{r['setting']}` | {r['sens_overall_pct']} | {r['sens_median_gene_pct']} | "
            f"{r['n_genes_sens_ge20']} | {r['cross_bes_err_pct']} | {r['bes_wrong_from_BES1']} | {r['second_src_err_pct']} |"
        )

    # 2. VEX2 real-sample ESAG log2FC sweep
    vex_p = tdir / "vex2_esag_log2fc.tsv"
    if vex_p.is_file():
        print("\n## 2. VEX2 RNAi vs Control (ERR3447780 / ERR3447771) BES ESAG log2FC (n=132)\n")
        print("| Config | Pearson r | Spearman rho | Med |dLog2FC| | Max |dLog2FC| | Med BT2 LFC | Med STAR LFC |")
        print("| --- | ---: | ---: | ---: | ---: | ---: | ---: |")
        for r in load_tsv(vex_p):
            if r["config"] in (
                "Local_sr1_mapq255",
                "EndToEnd_sr1_mapq255",
                "EndToEnd_sr2_mapq255",
                "EndToEnd_sr3_mapq255",
                "EndToEnd_sr4_mapq255",
                "EndToEnd_sr6_mapq255",
            ):
                print(
                    f"| `{r['config']}` | {r['lfc_pearson']} | {r['lfc_spearman']} | "
                    f"{r['lfc_med_abs_err']} | {r['lfc_max_abs_err']} | {r['med_bt2_lfc']} | {r['med_star_lfc']} |"
                )

    # 3. Diploid Tb427v12 speedups & exon count correlation
    tim_p = tdir / "diploid427_star_timings.tsv"
    if tim_p.is_file():
        bt2_ref_s = {
            "ERR3447774": (372.0, 985.2),
            "SRR35196879": (4104.0, 11890.7),
        }
        print("\n## 3. Diploid-Core Tb427v12 (75.1 Mb) 32-Core Speed Benchmark\n")
        print("| Sample | STAR Mode | STAR (s) | samtools markdup (s) | vs 1.2.0 BT2 32c | vs myRna-seq BT2 8t | Unique % | Multimap % | Unmapped % |")
        print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for r in load_tsv(tim_p):
            s = r["sample"]
            star_s = float(r["star_sec"])
            bt2_32, bt2_8 = bt2_ref_s[s]
            print(
                f"| `{s}` | `{r['mode']}` | {int(star_s)} | {r['samtools_md_sec']} | "
                f"{bt2_32 / star_s:.2f}x | {bt2_8 / star_s:.2f}x | "
                f"{r['unique_pct']} | {r['multimap_pct']} | {r['unmapped_pct']} |"
            )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
