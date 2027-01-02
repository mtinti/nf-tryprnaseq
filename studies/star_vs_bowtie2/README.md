# STAR vs Bowtie2 Evaluation for Kinetoplastid ESAG Specificity and Diploid-Core Throughput

This study evaluates adding an optional, experimental intronless **STAR** aligner (`--aligner star`) to `mtinti/nf-tryprnaseq` alongside the default **Bowtie2** aligner (`--aligner bowtie2`). **Bowtie2 remains the default** (and is pinned in `-profile myrnaseq_compat`); do not mix Bowtie2 and STAR alignments within the same cohort comparison.

Two questions drove the design:

1. **ESAG specificity (`tb927_plus_427_v1.0`)**: How does intronless STAR compare with Bowtie2 (`EndToEnd Q>=10`, `EndToEnd Q>=2`, and pipeline-default `Local Q>=2`) on multi-copy bloodstream expression site genes (ESAGs) in terms of sensitivity, cross-BES bleed-through, and non-BES (`SECOND`-source) contamination?
2. **Diploid-core throughput, parity, and reproducibility (`Tb427v12`, 75.1 Mb)**: At identical 32-core resources and compressed `.fastq.gz` inputs (matching `fastp --compression 1`), how fast is STAR compared with Bowtie2 across alignment and downstream stages (`samtools markdup` + `featureCounts`), how closely do exon counts agree, and what is the trade-off between `--outMultimapperOrder Random` and `Old_2.4`?

---

## Key Findings

1. **ESAG specificity requires *both* `--outFilterMultimapScoreRange 2` and `--outFilterMismatchNoverReadLmax 0.03` — and the sensitivity trade-off depends on the Bowtie2 cutoff**:
   - **Sensitivity depends on the cutoff, not just the aligner**: Across all five simulated layouts (`se50`–`pe150`, `e3` = 0.3% substitution error, fixed input-derived denominators with `0` missing and `0` duplicate fragments), `bt2_e2e_q2` and `star_e2e_sr1_mm03` have nearly identical sensitivity (`27.06%` vs `26.87%` on `se50`; `43.62%` vs `43.55%` on `se100`; `51.07%` vs `50.96%` on `pe75`; `57.57%` vs `57.41%` on `pe100`; `65.63%` vs `65.37%` on `pe150`) and similar cross-BES error (`0.0277%`–`0.1379%`, `16–25` reads from `BES1`).
   - **Shipped STAR default (`star_e2e_sr2_mm03`) as a high-specificity operating point**: Setting `--outFilterMultimapScoreRange 2` (`sr2`, requiring >= 2 differing bases over the runner-up copy for `NH=1` / `MAPQ=255`) reduces cross-BES error to **`0.0000%`–`0.0034%`** (`0–1` wrong placements from `BES1` across all five layouts).
   - **Relative to Bowtie2 `MAPQ >= 10` (not `MAPQ >= 2`)**: On `pe100` and `pe150`, `star_e2e_sr2_mm03` sits between `bt2_e2e_q10` and `bt2_e2e_q2`, recovering **+7 (`118` vs `111`)** and **+15 (`131` vs `116`)** more measurable ESAGs (`>= 20%` sensitivity; overall sensitivity `46.83%` vs `42.08%` on `pe100` and `56.16%` vs `47.40%` on `pe150`; median gene sensitivity `54.28%` vs `45.42%` and `64.21%` vs `53.47%`) while maintaining `0.0000%`–`0.0004%` cross-BES error. Because only discrete `pe75`, `pe100`, and `pe150` layouts were tested, the simulation shows that STAR `sr2` trails `bt2_e2e_q10` at `pe75` and exceeds it at `pe100`–`pe150`, without pinpointing an exact intermediate read-length crossover.
   - **3% mismatch cap (`--outFilterMismatchNmax 999 --outFilterMismatchNoverReadLmax 0.03`)**: Without this cap, STAR's default `--outFilterMismatchNmax 10` inflates `SECOND`-source contamination to `21.30%` on `se50` and `11.05%` on `se100`. Adding the 3% cap brings `SECOND`-source rates to levels **similar to Bowtie2 `MAPQ >= 10`** (lower on `se100` [`4.55%` vs `4.99%`, `-0.44` pp] and `pe75` [`3.58%` vs `3.86%`, `-0.27` pp]; slightly higher on `se50` [`7.57%` vs `7.47%`, `+0.10` pp], `pe100` [`3.47%` vs `3.42%`, `+0.05` pp], and `pe150` [`3.29%` vs `3.05%`, `+0.24` pp]) and consistently below `bt2_e2e_q2` (`4.53%`–`9.89%`) and `bt2_loc_q2` (`17.89%`–`23.54%`). On `se50` `e3`, tightening the mismatch cap is **not** lossless: it trades **770 fewer recovered true fragments** (`76,523 -> 75,753`, `16.23% -> 16.06%`) for a `-13.73` pp drop in `SECOND`-source contamination (compared with `28` fewer fragments on `se100`, `36` on `pe75`, `4` on `pe100`, and `0` on `pe150`).
   - **Short single-end limitation & selection caveat**: On `se50`, `sr2` drops overall ESAG sensitivity (`26.17% -> 16.06%`, `84 -> 50` genes `>= 20%`) because 50 bp reads rarely span 2 SNPs; keep `--aligner bowtie2` for short single-end cohorts. Note also that this same simulated dataset was used to select `sr2` and `0.03` as well as to report accuracy; independent prospective benchmarking has not yet been performed.

2. **Like-for-like 32-core diploid `Tb427v12` throughput depends strongly on library size and multi-mapping rate**:
   - Using compressed level-1 `.fastq.gz` inputs (matching `fastp --compression 1`) and 32 threads on the 75.1 Mb diploid-core assembly (`65.1%`–`97.2%` STAR multi-mapping, `86.6%`–`99.0%` Bowtie2 multi-mapping; one-time STAR index build `21–23 s`):
     - **`SRR7653086` (small SE, same-script head-to-head)**: Bowtie2 `28 s` align (`40 s` align→counts) vs STAR `30–31 s` align (`41–42 s` align→counts) — **`0.90–0.93x` align / `0.95–0.98x` align→counts** (no speedup on small SE libraries).
     - **`ERR3447774` (65.6M PE, same-script head-to-head)**: Bowtie2 `362 s` align (`504 s` align→counts) vs STAR `88–91 s` align (`196–208 s` align→counts) — **`3.98–4.11x` align / `2.42–2.57x` align→counts**.
     - **`ERR13925136` (35.8M PE, 99.0% BT2 multi-map, same-script head-to-head)**: Bowtie2 `424 s` align (`484 s` align→counts) vs STAR `46–47 s` align (`99–104 s` align→counts) — **`9.02–9.22x` align / `4.65–4.89x` align→counts**.
     - **`SRR35196879` (123.6M PE, cross-run vs bundled `v1.2.0` 32c trace)**: `v1.2.0` Bowtie2 trace `4,103 s` align (`4,377 s` align+markdup+featureCounts) vs STAR `254–281 s` align (`623–625 s` align→counts) — **`14.60–16.15x` align / `7.00–7.03x` align→counts** (excludes download, `fastp`, coverage, CRAM archival, and `21 s` one-time index build).

3. **Diploid count parity and the `--outMultimapperOrder Random` vs `Old_2.4` reproducibility trade-off**:
   - **Parity vs Bowtie2 `Local Q>=2` (`26,547` exon genes, expressed filter `>= 10` in either aligner)**: STAR `Local_sr1_deep` matches Bowtie2 closely on both `all` (`r_log2 = 0.9807–0.9950`) and `unique` (`r_log2 = 0.9904–0.9976`, `86.75%–92.66%` within 10%). By contrast, the shipped ESAG-safe `EndToEnd_sr2_mm03` matches `all` (`r_log2 = 0.9812–0.9944`, `star_sum/bt2 = 0.9097–0.9822`) but drops substantially on `unique` (`r_log2 = 0.8704–0.9663`, `star_sum/bt2 = 0.2720–0.7068`, `1.84%–10.08%` unmapped) because `EndToEnd` + `sr2` + `<= 3%` mismatches deliberately requires `>= 2` SNPs between haplotypes and disallows soft-clipping.
   - **Haplotype balance vs multi-threaded `all`-reads determinism**: Under multi-threaded `--outMultimapperOrder Random` (shipped default, 32 threads), repeat runs produce **`0 / 26,547` `unique` gene count differences** across all four diploid samples and preserve balanced diploid haplotype splits (`hapA_frac = 0.4304–0.5119`), whereas `all` counts vary across repeat runs (`17,287–19,688` genes differ; `736–5,414` expressed `>= 20` genes change by `> 10%`). Switching to `--outMultimapperOrder Old_2.4` makes `all` counts repeatable, but introduces strong haplotype skew on multi-mapping libraries (`ERR13925136` `hapA_frac` shifts `0.5119 -> 0.3609`; `SRR35196879` shifts `0.4959 -> 0.5796`) and degrades `all`-count parity against Bowtie2 (`r_log2` drops from `0.9812–0.9944` to `0.8394–0.8996`, `med |dLog2|` increases from `0.0656–0.1553` to `0.5368–0.8024`).

4. **Why `--min_mapping_quality_star 255` is separate from `--min_mapping_quality 2`**:
   - STAR assigns `MAPQ = 255` to `NH = 1` (unique) alignments and `MAPQ = 3` to `NH = 2` (2-locus multi-mappers). Because `FEATURECOUNTS_UNIQUE` omits `-M`, `featureCounts` already rejects `NH > 1` alignments regardless of `-Q` (reclassifying them between `Unassigned_MultiMapping` and `Unassigned_MappingQuality`). However, **`unique` coverage generation (`MOSDEPTH_COVERAGE` / `BAMCOVERAGE_UNIQUE`) filters solely by MAPQ**: leaving `-Q 2` active on a STAR BAM would silently include all `NH = 2` alignments (`MAPQ = 3`) in `unique` BigWig tracks. A dedicated `--min_mapping_quality_star` (default `255`) prevents that coverage leakage while keeping `featureCounts`'s `-Q` cutoff consistent.

---

## Summary Tables

Every table below is reproduced verbatim from `tables/*` by running `python3 studies/star_vs_bowtie2/scripts/summarize_results.py`.

### 1. Fixed-Denominator Ground-Truth ESAG Placement (`tb927_plus_427_v1.0`, `e3` = 0.3% substitution error, 167 BES genes)

Reproduced from `tables/esag_truth_summary.tsv` (`100` rows across `e0` and `e3`; `0/10` layout/error groups have changing denominators; `missing_frags = 0` and `dup_frags = 0` on all rows; `star_e2e_sr2_mm03` uses the exact shipped `--star_args` without `--seedMultimapNmax`):

| Layout | Setting | True BES frags | Recovered | Overall sens (%) | Median gene sens (%) | Genes >=20% | Cross-BES err (%) | From BES1 | SECOND-src err (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `se50` | `bt2_e2e_q10` | 471618 | 123411 | 26.17 | 20.10 | 84 | 0.1288 | 15 | 7.4749 |
| `se50` | `bt2_e2e_q2` | 471618 | 127617 | 27.06 | 21.31 | 88 | 0.1332 | 16 | 9.8872 |
| `se50` | `bt2_loc_q2` | 471618 | 128640 | 27.28 | 21.67 | 88 | 0.1468 | 22 | 17.8925 |
| `se50` | `star_e2e_sr1_mm03` | 471618 | 126717 | 26.87 | 21.25 | 88 | 0.1379 | 16 | 6.3951 |
| `se50` | `star_e2e_sr2_deep` | 471618 | 76523 | 16.23 | 6.00 | 50 | 0.0143 | 0 | 21.3017 |
| `se50` | `star_e2e_sr2_mm03` | 471618 | 75753 | 16.06 | 5.96 | 50 | **0.0000** | **0** | **7.5710** |
| `se50` | `star_e2e_sr2_mm02` | 471618 | 75753 | 16.06 | 5.96 | 50 | 0.0000 | 0 | 7.5710 |
| `se100` | `bt2_e2e_q10` | 488318 | 148433 | 30.40 | 24.48 | 95 | 0.0064 | 3 | 4.9896 |
| `se100` | `bt2_e2e_q2` | 488318 | 213016 | 43.62 | 48.66 | 121 | 0.0795 | 18 | 7.8273 |
| `se100` | `bt2_loc_q2` | 488318 | 214454 | 43.92 | 48.66 | 121 | 0.0906 | 22 | 22.0328 |
| `se100` | `star_e2e_sr1_mm03` | 488318 | 212649 | 43.55 | 48.66 | 121 | 0.0817 | 18 | 4.4454 |
| `se100` | `star_e2e_sr2_deep` | 488318 | 144253 | 29.54 | 23.71 | 92 | 0.0000 | 0 | 11.0513 |
| `se100` | `star_e2e_sr2_mm03` | 488318 | 144225 | 29.54 | 23.71 | 92 | **0.0000** | **0** | **4.5467** |
| `se100` | `star_e2e_sr2_mm02` | 488318 | 143758 | 29.44 | 23.66 | 92 | 0.0000 | 0 | 4.1134 |
| `pe75` | `bt2_e2e_q10` | 506079 | 208648 | 41.23 | 43.05 | 112 | 0.0115 | 1 | 3.8551 |
| `pe75` | `bt2_e2e_q2` | 506079 | 258443 | 51.07 | 60.47 | 126 | 0.0470 | 21 | 5.6949 |
| `pe75` | `bt2_loc_q2` | 506079 | 259844 | 51.34 | 60.58 | 126 | 0.0665 | 32 | 18.6665 |
| `pe75` | `star_e2e_sr1_mm03` | 506079 | 257896 | 50.96 | 60.47 | 126 | 0.0495 | 21 | 3.8899 |
| `pe75` | `star_e2e_sr2_deep` | 506079 | 201097 | 39.74 | 41.75 | 109 | 0.0038 | 1 | 5.5800 |
| `pe75` | `star_e2e_sr2_mm03` | 506079 | 201061 | 39.73 | 41.75 | 109 | **0.0034** | **1** | **3.5821** |
| `pe75` | `star_e2e_sr2_mm02` | 506079 | 200796 | 39.68 | 41.75 | 109 | 0.0029 | 1 | 3.3567 |
| `pe100` | `bt2_e2e_q10` | 517144 | 217635 | 42.08 | 45.42 | 111 | 0.0022 | 2 | 3.4227 |
| `pe100` | `bt2_e2e_q2` | 517144 | 297705 | 57.57 | 70.95 | 140 | 0.0390 | 23 | 5.3498 |
| `pe100` | `bt2_loc_q2` | 517144 | 299742 | 57.96 | 71.00 | 140 | 0.0502 | 30 | 21.3469 |
| `pe100` | `star_e2e_sr1_mm03` | 517144 | 296872 | 57.41 | 69.48 | 140 | 0.0397 | 24 | 3.8778 |
| `pe100` | `star_e2e_sr2_deep` | 517144 | 242182 | 46.83 | 54.28 | 118 | 0.0004 | 1 | 3.9602 |
| `pe100` | `star_e2e_sr2_mm03` | 517144 | 242178 | **46.83** | **54.28** | **118** | **0.0004** | **1** | **3.4734** |
| `pe100` | `star_e2e_sr2_mm02` | 517144 | 242065 | 46.81 | 54.28 | 118 | 0.0004 | 1 | 3.2219 |
| `pe150` | `bt2_e2e_q10` | 538568 | 255284 | 47.40 | 53.47 | 116 | 0.0000 | 0 | 3.0527 |
| `pe150` | `bt2_e2e_q2` | 538568 | 353454 | 65.63 | 72.04 | 152 | 0.0277 | 25 | 4.5326 |
| `pe150` | `bt2_loc_q2` | 538568 | 357030 | 66.29 | 78.62 | 152 | 0.0306 | 32 | 23.5374 |
| `pe150` | `star_e2e_sr1_mm03` | 538568 | 352036 | 65.37 | 72.04 | 152 | 0.0278 | 25 | 3.6810 |
| `pe150` | `star_e2e_sr2_deep` | 538568 | 302437 | 56.16 | 64.21 | 131 | 0.0000 | 0 | 3.3436 |
| `pe150` | `star_e2e_sr2_mm03` | 538568 | 302437 | **56.16** | **64.21** | **131** | **0.0000** | **0** | **3.2916** |
| `pe150` | `star_e2e_sr2_mm02` | 538568 | 302429 | 56.15 | 64.21 | 131 | 0.0000 | 0 | 3.1209 |

### 2. Per-Gene BES1 Mechanism (`BES40.4`, `BES40.6`) and VEX2 Real-Sample Concordance

#### 2a. Simulated per-gene truth for `BES40.4` and `BES40.6` (`tables/esag_truth_per_gene_bes1.tsv`, `e3`)

Simulation explains how paired-end scoring separates `bt2_e2e_q10`, `bt2_e2e_q2`, and `star_e2e_sr2_mm03` on two tandemly duplicated BES1 genes (note that simulation illustrates the scoring mechanism and does not by itself prove ground truth on real reads):

| Gene | Layout | Setting | True frags | True hit | Sens (%) | Wrong total | From other BES | From SECOND |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `gene-Tb427.BES40.4` | `pe75` | `bt2_e2e_q10` | 3187 | 105 | 3.29 | 9 | 0 | 9 |
| `gene-Tb427.BES40.4` | `pe75` | `bt2_e2e_q2` | 3187 | 606 | 19.01 | 115 | 0 | 115 |
| `gene-Tb427.BES40.4` | `pe75` | `star_e2e_sr1_mm03` | 3187 | 606 | 19.01 | 115 | 0 | 115 |
| `gene-Tb427.BES40.4` | `pe75` | `star_e2e_sr2_mm03` | 3187 | 258 | 8.10 | 0 | 0 | 0 |
| `gene-Tb427.BES40.4` | `pe100` | `bt2_e2e_q10` | 3241 | 142 | 4.38 | 9 | 0 | 9 |
| `gene-Tb427.BES40.4` | `pe100` | `bt2_e2e_q2` | 3241 | 829 | 25.58 | 192 | 0 | 192 |
| `gene-Tb427.BES40.4` | `pe100` | `star_e2e_sr1_mm03` | 3241 | 829 | 25.58 | 192 | 0 | 192 |
| `gene-Tb427.BES40.4` | `pe100` | `star_e2e_sr2_mm03` | 3241 | 361 | 11.14 | 1 | 0 | 1 |
| `gene-Tb427.BES40.4` | `pe150` | `bt2_e2e_q10` | 3385 | 37 | 1.09 | 0 | 0 | 0 |
| `gene-Tb427.BES40.4` | `pe150` | `bt2_e2e_q2` | 3385 | 1306 | 38.58 | 303 | 1 | 302 |
| `gene-Tb427.BES40.4` | `pe150` | `star_e2e_sr1_mm03` | 3385 | 1306 | 38.58 | 303 | 1 | 302 |
| `gene-Tb427.BES40.4` | `pe150` | `star_e2e_sr2_mm03` | 3385 | 617 | 18.23 | 15 | 0 | 15 |
| `gene-Tb427.BES40.6` | `pe75` | `bt2_e2e_q10` | 1061 | 56 | 5.28 | 0 | 0 | 0 |
| `gene-Tb427.BES40.6` | `pe75` | `bt2_e2e_q2` | 1061 | 192 | 18.10 | 0 | 0 | 0 |
| `gene-Tb427.BES40.6` | `pe75` | `star_e2e_sr1_mm03` | 1061 | 192 | 18.10 | 0 | 0 | 0 |
| `gene-Tb427.BES40.6` | `pe75` | `star_e2e_sr2_mm03` | 1061 | 0 | 0.00 | 0 | 0 | 0 |
| `gene-Tb427.BES40.6` | `pe100` | `bt2_e2e_q10` | 1132 | 33 | 2.92 | 0 | 0 | 0 |
| `gene-Tb427.BES40.6` | `pe100` | `bt2_e2e_q2` | 1132 | 301 | 26.59 | 1 | 0 | 0 |
| `gene-Tb427.BES40.6` | `pe100` | `star_e2e_sr1_mm03` | 1132 | 301 | 26.59 | 1 | 0 | 0 |
| `gene-Tb427.BES40.6` | `pe100` | `star_e2e_sr2_mm03` | 1132 | 15 | 1.33 | 0 | 0 | 0 |
| `gene-Tb427.BES40.6` | `pe150` | `bt2_e2e_q10` | 1264 | 11 | 0.87 | 0 | 0 | 0 |
| `gene-Tb427.BES40.6` | `pe150` | `bt2_e2e_q2` | 1264 | 553 | 43.75 | 2 | 1 | 0 |
| `gene-Tb427.BES40.6` | `pe150` | `star_e2e_sr1_mm03` | 1264 | 553 | 43.75 | 2 | 1 | 0 |
| `gene-Tb427.BES40.6` | `pe150` | `star_e2e_sr2_mm03` | 1264 | 58 | 4.59 | 0 | 0 | 0 |

#### 2b. Per-read STAR trace on `ERR3447780` `BES40.6` (`tables/bes40_6_star_diag.log`, `tables/bes40_6_star_diag_reads.tsv`)

Re-aligning all **464** properly paired Bowtie2 `MAPQ >= 10` pairs (`-q 10 -f 2 -F 2308`) overlapping `gene-Tb427.BES40.6` (`FM162566.1`) with STAR `EndToEnd` `sr2` + `mm <= 0.03` (`--outSAMmultNmax 10`) maps **464/464 (100.00%)** as multi-mappers (`0` unique):

- **`NH` distribution**: `NH=2: 66`, `NH=3: 188`, `NH=4: 185`, `NH=5: 14`, `NH=6: 8`, `NH=7: 3`.
- **Score margin (`delta_AS = best_AS - second_AS`)**: **`delta_AS = 2` on 464/464 pairs (100%)**, with `(best_nM, second_nM)` of `(0, 1)` on `407` pairs, `(1, 2)` on `37`, `(2, 3)` on `18`, and `(3, 4)` on `2`. Every pair is separated from its runner-up copy (predominantly tandem repeats on `FM162566.1`, plus copies on `FM162580.1`, `FM162572.1`, `FM162567.1`, `FM162573.1`, `FM162569.1`, and `FM162581.1`) by **exactly 1 mismatch**, so `sr2` classifies all 464 as ambiguous.

#### 2c. VEX2 RNAi vs Control (`ERR3447780` / `ERR3447771`) BES ESAG `log2FC` concordance (`tables/vex2_esag_log2fc.tsv`)

Across 132 BES ESAGs from the initial pre-`mm03` score-range sweep (concordance against Bowtie2 `MAPQ >= 10`, not independent ground truth):

| Config | Pearson r | Spearman rho | Med |dLog2FC| | Max |dLog2FC| | Med BT2 LFC | Med STAR LFC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `EndToEnd_sr1_mapq255` | 0.91068 | 0.91382 | 0.254 | 7.6728 | 7.968 | 7.585 |
| `Local_sr1_mapq255` | 0.89909 | 0.86197 | 0.3563 | 4.3185 | 7.968 | 7.137 |
| `EndToEnd_sr2_mapq255` | 0.94132 | 0.96429 | 0.0899 | 7.6715 | 7.968 | 7.534 |
| `EndToEnd_sr3_mapq255` | 0.94132 | 0.96429 | 0.0901 | 7.6715 | 7.968 | 7.533 |
| `EndToEnd_sr4_mapq255` | 0.88957 | 0.93515 | 0.3437 | 7.6721 | 7.968 | 7.463 |
| `EndToEnd_sr6_mapq255` | 0.87828 | 0.93037 | 0.4608 | 7.6721 | 7.968 | 7.298 |

`EndToEnd_sr2_mapq255` and `EndToEnd_sr3_mapq255` tie for highest Spearman rank correlation (`0.96429`), with `sr2` yielding the lowest median `|dLog2FC|` (`0.0899`). Additional five-sample pre-`mm03` class summaries (including 50 bp SE `ERR1328280`, where `sr2` drops `BES_ESAG` unique sum from `10,950` to `4,793`) are bundled in `tables/star_vs_bt2_mapq10.tsv`.

---

### 3. Diploid-Core `Tb427v12` (75.1 Mb, 26,547 Exon Genes) 32-Core Compressed `.fastq.gz` Benchmark

#### 3a. Stage-by-stage timing (`tables/diploid427_timings.tsv` + `tables/v1.2_32c_samtools_SRR35196879_trace.txt`)

All runs used 32 threads on compressed level-1 `.fastq.gz` inputs (`--readFilesCommand zcat` for STAR; native gzip for Bowtie2). `SRR7653086`, `ERR13925136`, and `ERR3447774` ran Bowtie2 and STAR head-to-head in the same job (`same-script`). `SRR35196879` compares the same-script STAR stages against the verbatim Nextflow `v1.2.0` 32-core Bowtie2 trace bundled in `tables/v1.2_32c_samtools_SRR35196879_trace.txt` (`BOWTIE2_ALIGN` `4,103.0 s`, `SAMTOOLS_MARKDUP` `192.0 s`, `FEATURECOUNTS_ALL` `39.8 s`, `FEATURECOUNTS_UNIQUE` `41.9 s`; align→FC sum `4,376.7 s`). One-time `STAR_GENOMEGENERATE` (`21–23 s`) is listed separately and excluded from per-sample totals.

| Sample | Aligner | Mode | Index (s) | Align (s) | Markdup (s) | FC all (s) | FC uniq (s) | Align->FC total (s) | Align speedup | Total speedup | Baseline | Uniq % | Multi % | Unmap % |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| `SRR7653086` | `bowtie2` | `Local_q2` | 0 | 28 | 9 | 2 | 1 | 40 | 1.00x | 1.00x | same-script | 4.18 | 94.62 | 1.19 |
| `SRR7653086` | `star` | `Local_sr1_deep` | 23 | 30 | 8 | 2 | 1 | 41 | 0.93x | 0.98x | same-script | 14.90 | 82.76 | 2.29 |
| `SRR7653086` | `star` | `EndToEnd_sr2_mm03` | 23 | 31 | 8 | 1 | 2 | 42 | 0.90x | 0.95x | same-script | 8.30 | 86.52 | 5.07 |
| `SRR7653086` | `star` | `EndToEnd_sr2_mm03_Old24` | 23 | 31 | 9 | 2 | 1 | 43 | 0.90x | 0.93x | same-script | 8.30 | 86.52 | 5.07 |
| `ERR13925136` | `bowtie2` | `Local_q2` | 0 | 424 | 44 | 8 | 8 | 484 | 1.00x | 1.00x | same-script | 0.20 | 99.04 | 0.75 |
| `ERR13925136` | `star` | `Local_sr1_deep` | 23 | 46 | 43 | 7 | 8 | 104 | **9.22x** | **4.65x** | same-script | 2.87 | 96.46 | 0.67 |
| `ERR13925136` | `star` | `EndToEnd_sr2_mm03` | 23 | 47 | 39 | 7 | 6 | 99 | **9.02x** | **4.89x** | same-script | 1.01 | 97.15 | 1.84 |
| `ERR13925136` | `star` | `EndToEnd_sr2_mm03_Old24` | 23 | 47 | 35 | 20 | 18 | 120 | 9.02x | 4.03x | same-script | 1.01 | 97.15 | 1.84 |
| `ERR3447774` | `bowtie2` | `Local_q2` | 0 | 362 | 80 | 33 | 29 | 504 | 1.00x | 1.00x | same-script | 13.15 | 86.55 | 0.30 |
| `ERR3447774` | `star` | `Local_sr1_deep` | 23 | 88 | 59 | 31 | 30 | 208 | **4.11x** | **2.42x** | same-script | 34.10 | 65.07 | 0.83 |
| `ERR3447774` | `star` | `EndToEnd_sr2_mm03` | 23 | 91 | 56 | 24 | 25 | 196 | **3.98x** | **2.57x** | same-script | 24.51 | 68.45 | 7.02 |
| `ERR3447774` | `star` | `EndToEnd_sr2_mm03_Old24` | 23 | 92 | 53 | 26 | 26 | 197 | 3.93x | 2.56x | same-script | 24.51 | 68.45 | 7.02 |
| `SRR35196879` | `star` | `Local_sr1_deep` | 21 | 254 | 164 | 108 | 99 | 625 | **16.15x** | **7.00x** | v1.2 trace | 31.01 | 66.44 | 2.55 |
| `SRR35196879` | `star` | `EndToEnd_sr2_mm03` | 21 | 281 | 173 | 85 | 84 | 623 | **14.60x** | **7.03x** | v1.2 trace | 20.25 | 69.66 | 10.08 |
| `SRR35196879` | `star` | `EndToEnd_sr2_mm03_Old24` | 21 | 297 | 164 | 140 | 128 | 729 | 13.81x | 6.00x | v1.2 trace | 20.25 | 69.66 | 10.08 |

#### 3b. Exon count parity vs Bowtie2 `Local Q>=2` (`tables/diploid427_count_parity.tsv`)

Evaluated across all `26,547` exon genes (`r_log2` over all genes; `Med |dLog2|`, `<=10%`, and `<=25%` over expressed genes with count `>= 10` in either aligner):

| Sample | STAR Mode | Branch | Expressed (>=10) | r_log2 | Med |dLog2| | <=10% | <=25% | STAR/BT2 sum |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `SRR7653086` | `Local_sr1_deep` | `all` | 19188 | 0.9950 | 0.0529 | 82.11% | 94.07% | 0.9724 |
| `SRR7653086` | `Local_sr1_deep` | `unique` | 11702 | 0.9976 | 0.0525 | 86.93% | 97.56% | 0.9651 |
| `SRR7653086` | `EndToEnd_sr2_mm03` | `all` | 19178 | 0.9915 | 0.0656 | 80.16% | 93.33% | 0.9461 |
| `SRR7653086` | `EndToEnd_sr2_mm03` | `unique` | 11695 | 0.8794 | 1.9475 | 1.76% | 5.48% | 0.5351 |
| `SRR7653086` | `EndToEnd_sr2_mm03_Old24` | `all` | 19257 | 0.8573 | 0.8024 | 9.93% | 24.22% | 0.9409 |
| `SRR7653086` | `EndToEnd_sr2_mm03_Old24` | `unique` | 11695 | 0.8794 | 1.9475 | 1.76% | 5.48% | 0.5351 |
| `ERR13925136` | `Local_sr1_deep` | `all` | 17013 | 0.9807 | 0.1402 | 50.40% | 83.75% | 0.9933 |
| `ERR13925136` | `Local_sr1_deep` | `unique` | 6340 | 0.9926 | 0.0000 | 86.75% | 96.20% | 0.9624 |
| `ERR13925136` | `EndToEnd_sr2_mm03` | `all` | 16991 | 0.9812 | 0.1553 | 47.44% | 83.17% | 0.9822 |
| `ERR13925136` | `EndToEnd_sr2_mm03` | `unique` | 6324 | 0.8704 | 1.2224 | 3.95% | 10.96% | 0.2720 |
| `ERR13925136` | `EndToEnd_sr2_mm03_Old24` | `all` | 17102 | 0.8394 | 0.6699 | 12.62% | 29.14% | 0.8794 |
| `ERR13925136` | `EndToEnd_sr2_mm03_Old24` | `unique` | 6324 | 0.8704 | 1.2224 | 3.95% | 10.96% | 0.2720 |
| `ERR3447774` | `Local_sr1_deep` | `all` | 19430 | 0.9947 | 0.0344 | 87.55% | 95.47% | 0.9979 |
| `ERR3447774` | `Local_sr1_deep` | `unique` | 13512 | 0.9965 | 0.0288 | 92.66% | 97.65% | 0.9817 |
| `ERR3447774` | `EndToEnd_sr2_mm03` | `all` | 19412 | 0.9944 | 0.0979 | 70.95% | 94.07% | 0.9355 |
| `ERR3447774` | `EndToEnd_sr2_mm03` | `unique` | 13505 | 0.9663 | 1.2226 | 2.97% | 10.43% | 0.7068 |
| `ERR3447774` | `EndToEnd_sr2_mm03_Old24` | `all` | 19480 | 0.8845 | 0.6507 | 13.59% | 30.50% | 0.9330 |
| `ERR3447774` | `EndToEnd_sr2_mm03_Old24` | `unique` | 13505 | 0.9663 | 1.2226 | 2.97% | 10.43% | 0.7068 |
| `SRR35196879` | `Local_sr1_deep` | `all` | 19657 | 0.9921 | 0.0266 | 88.12% | 94.97% | 0.9849 |
| `SRR35196879` | `Local_sr1_deep` | `unique` | 15221 | 0.9904 | 0.0206 | 89.75% | 94.99% | 0.9620 |
| `SRR35196879` | `EndToEnd_sr2_mm03` | `all` | 19635 | 0.9916 | 0.1258 | 60.13% | 92.45% | 0.9097 |
| `SRR35196879` | `EndToEnd_sr2_mm03` | `unique` | 15175 | 0.9651 | 0.8355 | 7.10% | 22.33% | 0.6173 |
| `SRR35196879` | `EndToEnd_sr2_mm03_Old24` | `all` | 19698 | 0.8996 | 0.5368 | 17.67% | 38.12% | 1.0306 |
| `SRR35196879` | `EndToEnd_sr2_mm03_Old24` | `unique` | 15175 | 0.9651 | 0.8355 | 7.10% | 22.33% | 0.6173 |

#### 3c. Diploid haplotype primary-alignment balance & repeat-run determinism (`tables/diploid427_haplotype_balance.tsv`)

Measured on 32 threads via `samtools idxstats` (`_hapA_` vs `_hapB_` contigs) and gene-by-gene comparison of `EndToEnd_sr2_mm03` repeat 2 vs repeat 1:

| Sample | STAR Mode | Rep | hapA primary | hapB primary | hapA frac | Unique diffs vs rep1 | All diffs vs rep1 | All >10% (expr >=20) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `SRR7653086` | `Local_sr1_deep` | 1 | 6763343 | 7421019 | 0.4768 | 0 | 0 | 0 |
| `SRR7653086` | `EndToEnd_sr2_mm03` | 1 | 6564786 | 7215062 | 0.4764 | 0 | 0 | 0 |
| `SRR7653086` | `EndToEnd_sr2_mm03` | 2 | 6565551 | 7214363 | 0.4765 | **0** | 18237 | 1630 |
| `SRR7653086` | `EndToEnd_sr2_mm03_Old24` | 1 | 6528845 | 7332753 | 0.4710 | 0 | 0 | 0 |
| `ERR13925136` | `Local_sr1_deep` | 1 | 8863298 | 8458414 | 0.5117 | 0 | 0 | 0 |
| `ERR13925136` | `EndToEnd_sr2_mm03` | 1 | 8754718 | 8346738 | 0.5119 | 0 | 0 | 0 |
| `ERR13925136` | `EndToEnd_sr2_mm03` | 2 | 8750900 | 8351938 | 0.5117 | **0** | 17287 | 5414 |
| `ERR13925136` | `EndToEnd_sr2_mm03_Old24` | 1 | 8164560 | 14460934 | **0.3609** | 0 | 0 | 0 |
| `ERR3447774` | `Local_sr1_deep` | 1 | 27335162 | 35874742 | 0.4325 | 0 | 0 | 0 |
| `ERR3447774` | `EndToEnd_sr2_mm03` | 1 | 25498136 | 33742702 | 0.4304 | 0 | 0 | 0 |
| `ERR3447774` | `EndToEnd_sr2_mm03` | 2 | 25495702 | 33745962 | 0.4304 | **0** | 19688 | 1118 |
| `ERR3447774` | `EndToEnd_sr2_mm03_Old24` | 1 | 25573418 | 33780046 | 0.4309 | 0 | 0 | 0 |
| `SRR35196879` | `Local_sr1_deep` | 1 | 50330140 | 51509452 | 0.4942 | 0 | 0 | 0 |
| `SRR35196879` | `EndToEnd_sr2_mm03` | 1 | 46141174 | 46899408 | 0.4959 | 0 | 0 | 0 |
| `SRR35196879` | `EndToEnd_sr2_mm03` | 2 | 46144546 | 46898994 | 0.4959 | **0** | 19173 | 736 |
| `SRR35196879` | `EndToEnd_sr2_mm03_Old24` | 1 | 59453918 | 43121312 | **0.5796** | 0 | 0 | 0 |

---

## Tool Versions & Table Provenance

All re-run benchmarks used the pipeline's pinned Seqera Wave / Biocontainers images:

| Tool | Pinned container image |
| --- | --- |
| STAR (`2.7.11b`) | `community.wave.seqera.io/library/htslib_samtools_star_gawk:ae438e9a604351a4` |
| Bowtie2 + samtools | `community.wave.seqera.io/library/bowtie2_htslib_samtools_pigz:e1c7af09e1513a6c` |
| samtools (`1.25` markdup/collate/fastq) | `community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4` |
| featureCounts (`subread 2.1.1`) | `community.wave.seqera.io/library/subread:2.1.1--c888fa34748dca4c` |

Bundled tables in `tables/`:

- `esag_truth_summary.tsv`, `esag_truth_per_gene_bes1.tsv`, `bes40_6_star_diag.log`, `bes40_6_star_diag_reads.tsv` — generated by `scripts/run_esag_truth_sweep.sbatch` + `scripts/eval_esag_truth.py`.
- `diploid427_timings.tsv`, `diploid427_count_parity.tsv`, `diploid427_haplotype_balance.tsv` — generated by `scripts/run_diploid427_benchmark.sbatch` (merged across the 3-sample `RUN_BT2=1` job and the `SRR35196879` `RUN_BT2=0` job).
- `v1.2_32c_samtools_SRR35196879_trace.txt` — verbatim Nextflow execution trace from the `nf-tryprnaseq v1.2.0` 32-core Bowtie2 + `samtools markdup` run on `SRR35196879`.
- `vex2_esag_log2fc.tsv`, `star_vs_bt2_mapq10.tsv` — archived outputs from the initial pre-`mm03` real-sample score-range sweep on `tb927_plus_427_v1.0`.

---

## How to Reproduce

### 1. Re-print and audit all tables locally from bundled files (< 1 s)

```bash
python3 studies/star_vs_bowtie2/scripts/summarize_results.py
```

### 2. Re-run the fixed-denominator ESAG ground-truth sweep + `BES40.6` trace on Slurm

```bash
EVAL_SCRIPT=$PWD/studies/star_vs_bowtie2/scripts/eval_esag_truth.py \
REF_FASTA=/path/to/tb927_plus_427_v1.0.fa \
REF_GTF=/path/to/tb927_plus_427_v1.0.gtf \
BT2_INDEX_DIR=/path/to/bowtie2_index_dir \
SIM_DIR=/path/to/vsg_esag_sim_2026_12 \
ERR3447780_CRAM=/path/to/ERR3447780.cram \
SIF_CACHE=/path/to/sif_cache \
OUTDIR=$PWD/repro_esag_truth \
sbatch --account=dducc --partition=dducc --qos=normal \
  studies/star_vs_bowtie2/scripts/run_esag_truth_sweep.sbatch
```

*(Optionally set `POOLS="pe150:e0 pe150:e3"` to shard layouts across parallel Slurm jobs.)*

### 3. Re-run the 32-core compressed `.fastq.gz` diploid-core `Tb427v12` benchmark

```bash
FASTA_427=/path/to/tb427v12.fa \
GTF_427=/path/to/tb427v12.gtf \
BT2_INDEX_427=/path/to/bowtie2_427_index_dir \
CRAM_DIR=/path/to/v1.2_results_dir \
SAMPLES="SRR7653086 ERR13925136 ERR3447774" \
RUN_BT2=1 \
SIF_CACHE=/path/to/sif_cache \
OUTDIR=$PWD/repro_diploid427 \
sbatch --account=dducc --partition=dducc --qos=normal \
  studies/star_vs_bowtie2/scripts/run_diploid427_benchmark.sbatch
```

### 4. Run `mtinti/nf-tryprnaseq` with `--aligner star`

```bash
# ESAG-safe kinetoplastid defaults (EndToEnd, sr2, <=3% mismatches, MAPQ=255 unique)
nextflow run . -profile docker \
  --aligner star \
  --input samplesheet.csv \
  --fasta reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.fa.gz \
  --gtf reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.gtf.gz \
  --write_cram true \
  --outdir results_star

# Diploid-core Tb427v12 Local mode (matching Bowtie2 Local unique counts; ~4x-16x faster PE alignment / ~2.4x-7.0x align->counts at 32c)
nextflow run . -profile dundee_slurm \
  --aligner star \
  --star_args '--alignIntronMax 1 --alignMatesGapMax 1000 --alignEndsType Local --outFilterMultimapScoreRange 1 --winAnchorMultimapNmax 1000 --outFilterMultimapNmax 200 --outSAMmultNmax 1 --outSAMprimaryFlag OneBestScore --outMultimapperOrder Random' \
  --feature_type exon --attribute_type gene_id \
  --coverage_ignore_duplicates true --write_cram true \
  --input samplesheet.csv --fasta tb427v12.fa --gtf tb427v12.gtf \
  --outdir results_427_star
```
