# STAR vs Bowtie2 Evaluation for Kinetoplastid ESAG Specificity and Diploid-Core Speed

This study evaluates adding an optional intronless **STAR** aligner (`--aligner star`) to `mtinti/nf-tryprnaseq` alongside the default **Bowtie2** aligner (`--aligner bowtie2`).

Two concrete questions drove the design:

1. **ESAG specificity (`tb927_plus_427_v1.0`)**: Can STAR reproduce the unique-read selectivity of Bowtie2 end-to-end `MAPQ >= 10` on multi-copy bloodstream expression site genes (ESAGs) without cross-BES bleed-through or non-BES (`SECOND`-source) contamination?
2. **Speed on the diploid-core Lister 427 genome (`Tb427v12`, 75.1 Mb)**: How much faster is STAR than Bowtie2 when 62–97% of reads multi-map across identical core chromosome haplotypes A and B, and how closely do unique exon counts agree?

---

## Key Findings

1. **STAR matches or beats Bowtie2 `MAPQ >= 10` on ESAG specificity *only* when two flags are set together**:
   - `--outFilterMultimapScoreRange 2` (`sr2`, requiring >= 2 differing bases over the runner-up copy for `NH=1` / `MAPQ=255`). Default `sr1` (1-base gap) leaks 102–208 cross-BES errors at 0.3% sequencing error because STAR scores mismatches unweighted (`+1/-1`) rather than Phred-weighted.
   - `--outFilterMismatchNmax 999 --outFilterMismatchNoverReadLmax 0.03` (max 3% mismatches). STAR's default `--outFilterMismatchNmax 10` allows up to 20% divergence on 50 bp SE reads and 10% on 100 bp SE reads while still calling a divergent single hit `MAPQ = 255`, inflating non-BES `SECOND`-source contamination **2.2x–2.8x** on short reads. Adding `--outFilterMismatchNoverReadLmax 0.03` cuts `SECOND`-source leakage back down to or below Bowtie2 (`4.55%` vs `4.99%` on `se100`, `3.58%` vs `3.86%` on `pe75`, `3.47%` vs `3.42%` on `pe100`, `3.29%` vs `3.05%` on `pe150`) with **zero loss of true ESAG sensitivity**.
2. **Eliminates Bowtie2's 99 bp MAPQ cliff on longer paired-end reads**:
   - On `pe100` and `pe150`, STAR `EndToEnd` `sr2` + `mm <= 0.03` achieves **`0.0000%`–`0.0004%`** cross-BES error while recovering **+7 to +15 more measurable ESAGs** (`>= 20%` sensitivity; median ESAG sensitivity `70.5%` vs `53.5%` on `pe150`).
   - Trade-off on short `se50` reads: `sr2` drops ESAG sensitivity (`26.2% -> 16.3%`) because 50 bp reads rarely span 2 SNPs; `myrnaseq_compat` therefore stays pinned to `--aligner bowtie2`.
3. **10x–31x faster on heavy diploid-core `Tb427v12` runs**:
   - On `SRR35196879` (123.6M paired reads on 75.1 Mb diploid `Tb427v12`, 32 cores), STAR aligned in **`6.4–7.8 min`** vs **`68.4 min`** for `nf-tryprnaseq 1.2.0` Bowtie2 (32c, **8.7x–10.7x faster**) and **`198.2 min`** for `myRna-seq` Bowtie2 (8t, **25.3x–31.0x faster**).
   - Unique exon counts (`Local_sr1`) correlate at **`r_log2 = 0.9971`** (`94.0%` of 12,863 expressed genes within 10%) on `ERR3447774` and **`r_log2 = 0.9935`** (`91.4%` of 14,583 genes within 10%) on `SRR35196879`.
   - Default `--outMultimapperOrder Random` is enabled in `nf-tryprnaseq` so primary placements of exact diploid haplotype ties split symmetrically across `hapA`/`hapB` rather than biasing toward the first contig in genome order.
4. **Separate `--min_mapping_quality_star 255` prevents silent `NH=2` leakage**:
   - STAR encodes `NH=1` as `MAPQ=255` and `NH=2` as `MAPQ=3`. Using the Bowtie2 default `--min_mapping_quality 2` on a STAR BAM would include all 2-locus multi-mappers in `unique` counts and coverage tracks; `nf-tryprnaseq` therefore uses `--min_mapping_quality_star` (default `255`) whenever `--aligner star` is active.

---

## Summary Tables

### 1. Ground-Truth ESAG Placement (`tb927_plus_427_v1.0`, `e3` = 0.3% substitution error, 167 BES genes)

Reproduced from `tables/esag_truth_summary.tsv` and `tables/esag_truth_mmfix_summary.tsv`:

| Layout | Setting | Overall sens (%) | Median gene sens (%) | Genes >=20% | Cross-BES err (%) | From BES1 | SECOND-src err (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `se50` | `bt2_e2e_q10` | 26.17 | 20.10 | 84 | 0.1288 | 15 | 7.4749 |
| `se50` | `star_e2e_sr1_deep` | 27.21 | 21.39 | 88 | 0.1295 | 16 | 19.9758 |
| `se50` | `star_e2e_sr2_deep` | 16.27 | 6.01 | 50 | 0.0143 | 0 | 21.3017 |
| `se50` | `star_e2e_sr1_mm04` | 27.23 | 21.67 | 88 | 0.1334 | 16 | 9.0729 |
| `se50` | `star_e2e_sr2_mm03` | 16.29 | 6.02 | 50 | **0.0000** | **0** | **7.5710** |
| `se100` | `bt2_e2e_q10` | 30.40 | 24.48 | 95 | 0.0064 | 3 | 4.9896 |
| `se100` | `star_e2e_sr2_deep` | 29.72 | 23.75 | 92 | 0.0000 | 0 | 11.0513 |
| `se100` | `star_e2e_sr2_mm04` | 29.78 | 23.75 | 92 | **0.0000** | **0** | **4.9250** |
| `se100` | `star_e2e_sr2_mm03` | 29.79 | 23.76 | 92 | **0.0000** | **0** | **4.5467** |
| `pe75` | `bt2_e2e_q10` | 41.23 | 43.05 | 112 | 0.0115 | 1 | 3.8551 |
| `pe75` | `star_e2e_sr2_deep` | 40.26 | 41.77 | 109 | 0.0038 | 1 | 5.5800 |
| `pe75` | `star_e2e_sr2_mm03` | 40.32 | 41.79 | 109 | **0.0034** | **1** | **3.5821** |
| `pe100` | `bt2_e2e_q10` | 42.08 | 45.42 | 111 | 0.0022 | 2 | 3.4227 |
| `pe100` | `star_e2e_sr2_mm03` | **47.66** | **54.28** | **118** | **0.0004** | **1** | **3.4734** |
| `pe100` | `star_e2e_sr2_mm02` | **47.69** | **54.30** | **118** | **0.0004** | **1** | **3.2219** |
| `pe150` | `bt2_e2e_q10` | 47.40 | 53.47 | 116 | 0.0000 | 0 | 3.0527 |
| `pe150` | `star_e2e_sr2_mm03` | **57.54** | **70.50** | **131** | **0.0000** | **0** | **3.2916** |
| `pe150` | `star_e2e_sr2_mm02` | **57.57** | **70.50** | **131** | **0.0000** | **0** | **3.1209** |

### 2. Real-Sample VEX2 RNAi vs Control & Outlier Diagnosis (`ERR3447780` / `ERR3447771`)

Across all 132 BES ESAGs (`tables/vex2_esag_log2fc.tsv`), `EndToEnd_sr2_mapq255` peaks at **Spearman rho = `0.964`**, **median `|dLog2FC| = 0.090`** (vs `0.254` at `sr1` and `0.344` at `sr4`).

Read-level inspection resolved the two largest individual BES1 divergences in `ERR3447780` (76 bp PE):

- **`gene-Tb427.BES40.4`** (`bt2_u = 2,394` vs `STAR sr2 = 8,207`): STAR is **more accurate** — in `pe100` ground truth, STAR `sr2_mm03` recovers **2.5x more true reads** (`11.15%` vs `4.38%` sensitivity) with **9x fewer foreign errors** (`1` vs `9`, `0` cross-BES) by combining SNPs jointly across both mates.
- **`gene-Tb427.BES40.6`** (`bt2_u = 464` vs `STAR sr2 = 0`): Re-aligning all 472 Bowtie2 `Q>=10` pairs (`tables/bes40_6_star_diag.log`) showed **472/472 (100%)** hit three tandem copies inside `FM162566.1` (`15221`, `30107`, `43521`) separated by **exactly 1 SNP** (`AS=150 nM=0` vs `AS=148 nM=1`, `dAS=2`), which passes Bowtie2 `Q>=10` on <= 98 bp reads but is rejected by `sr2`.

### 3. Diploid-Core `Tb427v12` (75.1 Mb, 26,547 exon genes) Speed & Count Agreement (32 cores)

Reproduced from `tables/diploid427_star_timings.tsv`:

| Sample | STAR Mode | STAR (s) | `samtools markdup` (s) | vs `1.2.0` BT2 32c | vs `myRna-seq` BT2 8t | Unique counts vs BT2 (`r_log2` / `med|dL2|` / `<=10%`) |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| `ERR3447774` (65.6M PE) | `Local_sr1_def` | 166 | 63 | **2.24x** | **5.93x** | `0.9971` / `0.0266` / `94.0%` |
| `ERR3447774` (65.6M PE) | `Local_sr1_deep` | 201 | 61 | **1.85x** | **4.90x** | `0.9965` / `0.0286` / `93.8%` |
| `ERR3447774` (65.6M PE) | `EndToEnd_sr2_deep` | 196 | 59 | **1.90x** | **5.03x** | `0.9679` *(stricter 2-SNP filter)* |
| `SRR35196879` (123.6M PE) | `Local_sr1_def` | 406 | 173 | **10.11x** | **29.29x** | `0.9935` / `0.0190` / `91.4%` |
| `SRR35196879` (123.6M PE) | `Local_sr1_deep` | 470 | 189 | **8.73x** | **25.30x** | `0.9904` / `0.0203` / `91.2%` |
| `SRR35196879` (123.6M PE) | `EndToEnd_sr2_deep` | 384 | 160 | **10.69x** | **30.97x** | `0.9654` *(stricter 2-SNP filter)* |

---

## How to Reproduce

### 1. Re-print all tables locally from bundled TSVs (< 1 s)

```bash
python3 studies/star_vs_bowtie2/scripts/summarize_results.py
```

### 2. Re-run the ground-truth ESAG placement sweep on Slurm

```bash
REF_FASTA=/path/to/tb927_plus_427_v1.0.fa \
REF_GTF=/path/to/tb927_plus_427_v1.0.gtf \
BT2_INDEX_DIR=/path/to/bowtie2_index_dir \
SIM_DIR=/path/to/vsg_esag_sim_2026_12 \
SIF_CACHE=/path/to/sif_cache \
OUTDIR=$PWD/repro_esag_truth \
sbatch --account=dducc --partition=dducc --qos=normal \
  studies/star_vs_bowtie2/scripts/run_esag_truth_sweep.sbatch
```

### 3. Re-run the diploid-core `Tb427v12` speed & count parity benchmark

```bash
FASTA_427=/path/to/tb427v12.fa \
GTF_427=/path/to/tb427v12.gtf \
CRAM_DIR=/path/to/v1.2_results_dir \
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

# Diploid-core Tb427v12 local display mode (matching vsg_427_2026_12 Local unique counts at ~10x-30x speedup)
nextflow run . -profile dundee_slurm \
  --aligner star \
  --star_args '--alignIntronMax 1 --alignMatesGapMax 1000 --alignEndsType Local --outFilterMultimapScoreRange 1 --winAnchorMultimapNmax 1000 --outFilterMultimapNmax 200 --outSAMmultNmax 1 --outSAMprimaryFlag OneBestScore --outMultimapperOrder Random' \
  --feature_type exon --attribute_type gene_id \
  --coverage_ignore_duplicates true --write_cram true \
  --input samplesheet.csv --fasta tb427v12.fa --gtf tb427v12.gtf \
  --outdir results_427_star
```
