#!/usr/bin/env python3
"""Reproduce and audit all summary tables in studies/star_vs_bowtie2/README.md from tables/*."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_nf_duration(text: str) -> float:
    """Parse Nextflow trace durations such as '1h 8m 23s', '3m 12s', '39.8s', '793ms'."""
    total = 0.0
    for val, unit in re.findall(r"(\d+(?:\.\d+)?)(ms|h|m|s)", text.strip()):
        v = float(val)
        if unit == "h":
            total += v * 3600.0
        elif unit == "m":
            total += v * 60.0
        elif unit == "s":
            total += v
        elif unit == "ms":
            total += v / 1000.0
    return total


def parse_v12_trace(trace_path: Path) -> dict[str, float]:
    """Extract Bowtie2 align, markdup, and featureCounts realtimes from a Nextflow trace file."""
    wanted = {
        "BOWTIE2_ALIGN": "align_sec",
        "SAMTOOLS_MARKDUP": "markdup_sec",
        "FEATURECOUNTS_ALL": "fc_all_sec",
        "FEATURECOUNTS_UNIQUE": "fc_uniq_sec",
    }
    out: dict[str, float] = {}
    for row in load_tsv(trace_path):
        name = row.get("name", "")
        for token, key in wanted.items():
            if f":{token} " in name or name.endswith(f":{token}"):
                out[key] = parse_nf_duration(row["realtime"])
    missing = [k for k in wanted.values() if k not in out]
    if missing:
        raise ValueError(f"Missing expected processes in {trace_path}: {missing}")
    out["total_sec"] = sum(out[k] for k in wanted.values())
    return out


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--tables-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "tables",
        help="Directory containing the study TSV tables and trace files",
    )
    args = p.parse_args()
    tdir = args.tables_dir

    # 1. Fixed-denominator ground-truth ESAG placement table (e3 = 0.3% substitution error)
    truth_p = tdir / "esag_truth_summary.tsv"
    if truth_p.is_file():
        all_truth = load_tsv(truth_p)
        denoms: dict[tuple[str, str], set[int]] = defaultdict(set)
        bad_missing = 0
        bad_dup = 0
        for r in all_truth:
            denoms[(r["kind"], r["error"])].add(int(r["true_bes_frags"]))
            if int(r["missing_frags"]) != 0:
                bad_missing += 1
            if int(r["dup_frags"]) != 0:
                bad_dup += 1
        changing = sum(1 for v in denoms.values() if len(v) > 1)
        if changing or bad_missing or bad_dup:
            raise ValueError(
                f"Truth invariant failed: changing_denoms={changing}, "
                f"bad_missing={bad_missing}, bad_dup={bad_dup}"
            )

        want_settings = [
            "bt2_e2e_q10",
            "bt2_e2e_q2",
            "bt2_loc_q2",
            "star_e2e_sr1_mm03",
            "star_e2e_sr2_deep",
            "star_e2e_sr2_mm03",
            "star_e2e_sr2_mm02",
        ]
        rows = [r for r in all_truth if r["error"] == "e3" and r["setting"] in want_settings]
        k_ord = {"se50": 0, "se100": 1, "pe75": 2, "pe100": 3, "pe150": 4}
        s_ord = {s: i for i, s in enumerate(want_settings)}
        rows.sort(key=lambda r: (k_ord.get(r["kind"], 9), s_ord.get(r["setting"], 99)))

        print(
            f"## 1. Fixed-Denominator Ground-Truth ESAG Placement (e3 = 0.3% error; "
            f"{len(all_truth)} rows checked, {changing}/{len(denoms)} changing denominators, "
            f"0 missing, 0 dup)\n"
        )
        print(
            "| Layout | Setting | True BES frags | Recovered | Overall sens (%) | Median gene sens (%) | "
            "Genes >=20% | Cross-BES err (%) | From BES1 | SECOND-src err (%) |"
        )
        print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for r in rows:
            print(
                f"| `{r['kind']}` | `{r['setting']}` | {r['true_bes_frags']} | {r['true_bes_recovered_frags']} | "
                f"{r['sens_overall_pct']} | {r['sens_median_gene_pct']} | {r['n_genes_sens_ge20']} | "
                f"{r['cross_bes_err_pct']} | {r['bes_wrong_from_BES1']} | {r['second_src_err_pct']} |"
            )

    # 2. BES40.4 and BES40.6 per-gene truth + ERR3447780 BES40.6 per-read trace
    pg_p = tdir / "esag_truth_per_gene_bes1.tsv"
    if pg_p.is_file():
        want_pg = ["bt2_e2e_q10", "bt2_e2e_q2", "star_e2e_sr1_mm03", "star_e2e_sr2_mm03"]
        pg_rows = [
            r
            for r in load_tsv(pg_p)
            if r["gene"] in ("gene-Tb427.BES40.4", "gene-Tb427.BES40.6")
            and r["kind"] in ("pe75", "pe100", "pe150")
            and r["setting"] in want_pg
        ]
        k_ord = {"pe75": 0, "pe100": 1, "pe150": 2}
        s_ord = {s: i for i, s in enumerate(want_pg)}
        pg_rows.sort(key=lambda r: (r["gene"], k_ord[r["kind"]], s_ord[r["setting"]]))
        print("\n## 2a. Per-Gene Simulated Ground Truth for BES40.4 and BES40.6 (e3)\n")
        print("| Gene | Layout | Setting | True frags | True hit | Sens (%) | Wrong total | From other BES | From SECOND |")
        print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
        for r in pg_rows:
            print(
                f"| `{r['gene']}` | `{r['kind']}` | `{r['setting']}` | {r['true_frags']} | {r['true_hit']} | "
                f"{r['sens_pct']} | {r['counted_wrong']} | {r['from_other_bes']} | {r['from_second']} |"
            )

    b40_p = tdir / "bes40_6_star_diag_reads.tsv"
    if b40_p.is_file():
        b40 = load_tsv(b40_p)
        nh_c = Counter(int(r["nh"]) for r in b40)
        das_c = Counter(int(r["delta_as"]) for r in b40)
        nm_c = Counter((int(r["best_nm"]), int(r["second_nm"])) for r in b40)
        print(f"\n## 2b. ERR3447780 BES40.6 Per-Read STAR Multi-Mapping Trace (n={len(b40)} pairs)\n")
        print(f"- `NH` distribution: {dict(sorted(nh_c.items()))}")
        print(f"- `delta_AS` (best - runner-up) distribution: {dict(sorted(das_c.items()))}")
        print(f"- `(best_nM, second_nM)` distribution: {dict(sorted(nm_c.items()))}")

    # 3. VEX2 real-sample ESAG log2FC sweep (pre-mm03 score-range sweep)
    vex_p = tdir / "vex2_esag_log2fc.tsv"
    if vex_p.is_file():
        print("\n## 3. VEX2 RNAi vs Control (ERR3447780 / ERR3447771) BES ESAG log2FC Concordance (n=132, pre-mm03 sweep)\n")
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

    # 4. Diploid Tb427v12 32-core compressed .fastq.gz timings (zero hard-coded Bowtie2 constants)
    tim_p = tdir / "diploid427_timings.tsv"
    trace_p = tdir / "v1.2_32c_samtools_SRR35196879_trace.txt"
    if tim_p.is_file():
        tim_rows = load_tsv(tim_p)
        bt2_base: dict[str, tuple[str, float, float]] = {}
        for r in tim_rows:
            if r["aligner"] == "bowtie2":
                bt2_base[r["sample"]] = ("same-script", float(r["align_sec"]), float(r["total_sec"]))
        if trace_p.is_file() and "SRR35196879" not in bt2_base:
            tr = parse_v12_trace(trace_p)
            bt2_base["SRR35196879"] = ("v1.2 trace", tr["align_sec"], tr["total_sec"])

        print("\n## 4. Diploid-Core Tb427v12 (75.1 Mb) 32-Core Compressed .fastq.gz Benchmark\n")
        print(
            "| Sample | Aligner | Mode | Index (s) | Align (s) | Markdup (s) | FC all (s) | FC uniq (s) | "
            "Align->FC total (s) | Align speedup | Total speedup | Baseline | Uniq % | Multi % | Unmap % |"
        )
        print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |")
        for r in tim_rows:
            samp = r["sample"]
            al_s = float(r["align_sec"])
            tot_s = float(r["total_sec"])
            if r["aligner"] == "bowtie2":
                al_sp, tot_sp, bsrc = "1.00x", "1.00x", "same-script"
            elif samp in bt2_base:
                bsrc, b_al, b_tot = bt2_base[samp]
                al_sp = f"{b_al / al_s:.2f}x"
                tot_sp = f"{b_tot / tot_s:.2f}x"
            else:
                al_sp, tot_sp, bsrc = "n/a", "n/a", "none"
            print(
                f"| `{samp}` | `{r['aligner']}` | `{r['mode']}` | {r['index_sec']} | {r['align_sec']} | "
                f"{r['markdup_sec']} | {r['fc_all_sec']} | {r['fc_uniq_sec']} | {r['total_sec']} | "
                f"{al_sp} | {tot_sp} | {bsrc} | {r['unique_pct']} | {r['multimap_pct']} | {r['unmapped_pct']} |"
            )
        if trace_p.is_file():
            tr = parse_v12_trace(trace_p)
            print(
                f"\n*Bundled `v1.2_32c_samtools_SRR35196879_trace.txt` Bowtie2 32c baseline (realtime): "
                f"align={tr['align_sec']:.1f}s, markdup={tr['markdup_sec']:.1f}s, "
                f"fc_all={tr['fc_all_sec']:.1f}s, fc_uniq={tr['fc_uniq_sec']:.1f}s, "
                f"align->FC total={tr['total_sec']:.1f}s.*"
            )

    # 5. Diploid Tb427v12 count parity vs Bowtie2 Local (Q>=2)
    par_p = tdir / "diploid427_count_parity.tsv"
    if par_p.is_file():
        print("\n## 5. Diploid-Core Tb427v12 Exon Count Parity vs Bowtie2 Local Q>=2 (n=26,547 genes; expressed >=10 in either)\n")
        print("| Sample | STAR Mode | Branch | Expressed (>=10) | r_log2 | Med |dLog2| | <=10% | <=25% | STAR/BT2 sum |")
        print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
        for r in load_tsv(par_p):
            print(
                f"| `{r['sample']}` | `{r['mode']}` | `{r['branch']}` | {r['n_expressed_ge10']} | "
                f"{float(r['r_log2']):.4f} | {r['med_abs_dlog2']} | {r['pct_within_10']}% | "
                f"{r['pct_within_25']}% | {r['star_sum_over_bt2']} |"
            )

    # 6. Diploid hapA/hapB balance and multi-threaded repeat-run determinism
    hap_p = tdir / "diploid427_haplotype_balance.tsv"
    if hap_p.is_file():
        print("\n## 6. Diploid-Core Tb427v12 Haplotype Primary-Alignment Balance & Repeat-Run Determinism (32 threads)\n")
        print("| Sample | STAR Mode | Rep | hapA primary | hapB primary | hapA frac | Unique diffs vs rep1 | All diffs vs rep1 | All >10% (expr >=20) |")
        print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for r in load_tsv(hap_p):
            print(
                f"| `{r['sample']}` | `{r['mode']}` | {r['rep']} | {r['hapA_primary']} | {r['hapB_primary']} | "
                f"{float(r['hapA_frac']):.4f} | {r['unique_diffs_vs_rep1']} | {r['all_diffs_vs_rep1']} | {r['all_gt10pct_ge20']} |"
            )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
