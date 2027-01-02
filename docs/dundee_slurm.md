# Running `mtinti/nf-tryprnaseq` on the University of Dundee Slurm Cluster

The Dundee compute nodes provide fast **node-local `/tmp` scratch** (~380 GB on `hpc-ddu-gpu-[001-008]`, 2.2 TB on `gpu-25` / `gpu-26`) and persistent shared `/cluster` storage, with **no shared scratch filesystem**. Accordingly, `mtinti/nf-tryprnaseq` runs with `executor = 'local'` inside each Slurm job or Slurm array task (`-profile dundee_slurm`) using node-local `$TMPDIR` for Nextflow's `-work-dir`, while sharing a pre-populated read-only Singularity cache and prebuilt Bowtie2 index on `/cluster`.

---

## 1. One-time setup (on `login5` / `login6`)

```bash
cd /cluster/majf_lab/$USER/my_project
mkdir -p logs/slurm sif_cache

# 1) Pre-pull all 17 pinned Singularity images (~3.4 GB total)
bash /path/to/nf-tryprnaseq/scripts/pull_containers.sh "$PWD/sif_cache"

# 2) Pre-cache Nextflow plugins into a shared NXF_HOME (avoids concurrent plugin downloads)
export NXF_HOME="$PWD/.nextflow_home"
/homes/mtinti/miniconda3/envs/env_nf2/bin/nextflow plugin install nf-schema@2.4.2

# 3) Optional: convert an existing myRna-seq CSV to tryprnaseq samplesheet.csv
python3 /path/to/nf-tryprnaseq/bin/convert_myrnaseq_csv.py \
  --input /path/to/myRna-seq/samples.csv \
  --output samplesheet.csv
```

---

## 2. Mode A — Single Slurm job (1–15 local samples)

Runs the full cohort inside one Slurm allocation and emits merged `counts/`, `coverage/`, `cram/`, and `multiqc/multiqc_report.html` directly. When a samplesheet contains more than one sample (`SLURM_CPUS_PER_TASK >= 10`), `submit_nextflow_slurm.sh` automatically reserves 2 CPUs (`TRYPRNASEQ_RESERVE_IO_CPUS=2`) so `DOWNLOAD_FASTQ`/`FASTP` for queued samples overlap cleanly with `BOWTIE2_ALIGN` (up to 48 threads on `hpc-ddu-gpu-[001-008]`, which have 48 physical cores / 96 SMT hardware threads):

```bash
PIPELINE_DIR=/path/to/nf-tryprnaseq \
SIF_CACHE=$PWD/sif_cache \
NXF_HOME_DIR=$PWD/.nextflow_home \
INPUT=$PWD/samplesheet.csv \
FASTA=/path/to/tb927_plus_427_v1.0.fa \
GTF=/path/to/tb927_plus_427_v1.0.gtf \
BOWTIE2_INDEX=/path/to/tb927_plus_427_v1.0 \
OUTDIR=$PWD/results_experiment \
PROFILES=myrnaseq_compat,dundee_slurm \
sbatch --account=dducc --partition=dducc --qos=normal \
       --cpus-per-task=32 --mem=96G --time=1-00:00:00 \
       --exclude=gpu-25,gpu-26,gpu-28,gpu-30 \
       /path/to/nf-tryprnaseq/scripts/submit_nextflow_slurm.sh
```

---

## 3. Mode B — Tiered Slurm job arrays + cohort aggregation (30–400+ runs)

Each array task processes **one unique `sample` ID** (all technical lanes sharing that `sample` ID merge inside the task). Illumina PE, SE, Nanopore, ENA HTTPS, and NCBI SRA all use the **same** samplesheet and profile.

```bash
# Inspect 1-indexed array task assignments
bash /path/to/nf-tryprnaseq/scripts/submit_nextflow_slurm_array.sh --list-tasks samplesheet.csv

# Submit Tier A (<= 5 GB FASTQs, max 12 concurrent to stay within /tmp & ENA politeness)
PIPELINE_DIR=/path/to/nf-tryprnaseq \
SIF_CACHE=$PWD/sif_cache \
NXF_HOME_DIR=$PWD/.nextflow_home \
INPUT=$PWD/samplesheet.csv \
FASTA=/path/to/tb927_plus_427_v1.0.fa \
GTF=/path/to/tb927_plus_427_v1.0.gtf \
BOWTIE2_INDEX=/path/to/tb927_plus_427_v1.0 \
OUTROOT=$PWD/results_cohort \
PROFILES=myrnaseq_compat,dundee_slurm \
sbatch --account=dducc --partition=dducc --qos=normal \
       --array=1-248%12 --cpus-per-task=16 --mem=64G --time=1-00:00:00 \
       --exclude=gpu-25,gpu-26,gpu-28,gpu-30 \
       /path/to/nf-tryprnaseq/scripts/submit_nextflow_slurm_array.sh
```

### Dundee `/tmp` sizing tiers (rule of thumb: ~10× compressed FASTQ size in `/tmp`)
| Tier | Compressed FASTQ size | Slurm flags |
|---|---|---|
| **A (short & ONT)** | ≤ 5 GB | `--cpus-per-task=16 --mem=64G --exclude=gpu-25,gpu-26,gpu-28,gpu-30 --time=1-00:00:00` |
| **B** | 5–10 GB | `--cpus-per-task=32 --mem=64G --exclude=gpu-25,gpu-26,gpu-28,gpu-30 --time=1-00:00:00` |
| **C** | 10–15 GB | `--cpus-per-task=48 --mem=64G --exclude=gpu-25,gpu-26,gpu-28,gpu-30 --time=1-12:00:00` |
| **D (>15 GB)** | > 15 GB | `--cpus-per-task=16 --mem=80G --exclude=gpu-28,gpu-30,hpc-ddu-gpu-[001-008] --time=2-00:00:00` |
| **SRA** | NCBI `SRR` accessions | Throttle concurrency (`%3`) to avoid NCBI rate limits |

### Re-running failed tasks & aggregating the finished cohort
Completed tasks write `per_sample/<SAMPLE>/.verified_ok` only after `verify_run_completeness.py` confirms all count matrices, BigWigs, CRAM MD5 digests, and 6-check CRAM status. Resubmitting an array skips verified samples in <1 s.

Once all tasks finish, merge cohort matrices and build separate MultiQC reports per read type (`multiqc/paired/`, `multiqc/single/`, `multiqc/nanopore/` — or pass `--multiqc-mode both` to also emit a combined report):

```bash
MQC_IMG=$(ls "$PWD"/sif_cache/*multiqc*.img | head -n 1)
python3 /path/to/nf-tryprnaseq/bin/aggregate_cohort.py \
  --samplesheet "$PWD/samplesheet.csv" \
  --per-sample-dir "$PWD/results_cohort/per_sample" \
  --outdir "$PWD/results_cohort/cohort" \
  --run-multiqc \
  --multiqc-cmd "apptainer exec --cleanenv --bind $PWD:$PWD,/path/to/nf-tryprnaseq:/path/to/nf-tryprnaseq:ro $MQC_IMG multiqc"
```

If any tasks are missing or failed, `aggregate_cohort.py` exits non-zero and prints the exact `--array=` index list to resubmit.
