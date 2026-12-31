#!/bin/bash
# Run mtinti/tryprnaseq as ONE Slurm job on a single compute node using fast
# node-local $TMPDIR scratch (for Dundee cluster without shared scratch).
# Ideal for small/medium experiments (1-15 samples) producing cohort matrices + MultiQC directly.
#
# Usage:
#   mkdir -p logs/slurm
#   PIPELINE_DIR=/path/to/nf-tryprnaseq \
#   SIF_CACHE=/path/to/sif_cache \
#   INPUT=samplesheet.csv FASTA=genome.fa GTF=annotation.gtf OUTDIR=results_exp \
#   sbatch --account=dducc --partition=dducc --qos=normal \
#          --cpus-per-task=32 --mem=96G --time=1-00:00:00 \
#          --exclude=gpu-25,gpu-26,gpu-28,gpu-30 \
#          scripts/submit_nextflow_slurm.sh
#
#SBATCH --job-name=tryprnaseq
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --signal=B:TERM@120

set -euo pipefail

fail() { echo "ERROR: $*" >&2; exit 1; }

[[ -n "${SLURM_JOB_ID:-}" ]] || fail "Submit this script with sbatch"

PIPELINE_DIR="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:?}}"
INPUT="${INPUT:?Set INPUT=/path/to/samplesheet.csv}"
FASTA="${FASTA:?Set FASTA=/path/to/genome.fa}"
GTF="${GTF:-}"
GFF="${GFF:-}"
BOWTIE2_INDEX="${BOWTIE2_INDEX:-}"
OUTDIR="${OUTDIR:?Set OUTDIR=/path/to/results_dir}"
PROFILES="${PROFILES:-dundee_slurm}"
SIF_CACHE="${SIF_CACHE:-${NXF_SINGULARITY_CACHEDIR:-$PIPELINE_DIR/singularity_cache}}"
NXF_HOME_DIR="${NXF_HOME_DIR:-${NXF_HOME:-$PIPELINE_DIR/.nextflow_home}}"
NEXTFLOW_BIN="${NEXTFLOW_BIN:-$(command -v nextflow || echo /homes/mtinti/miniconda3/envs/env_nf2/bin/nextflow)}"
SCRATCH="${SCRATCH:-${TMPDIR:-/tmp}}"
SAVE_BAM="${SAVE_BAM:-false}"
WRITE_CRAM="${WRITE_CRAM:-true}"
SKIP_COVERAGE="${SKIP_COVERAGE:-false}"
SKIP_MULTIQC="${SKIP_MULTIQC:-false}"
EXTRA_ARGS="${EXTRA_ARGS:-}"
LOG_DIR="${LOG_DIR:-${SLURM_SUBMIT_DIR}/logs/slurm}"

[[ -s "$PIPELINE_DIR/main.nf" ]] || fail "main.nf not found in PIPELINE_DIR=$PIPELINE_DIR"
[[ -s "$INPUT" ]] || fail "INPUT samplesheet not found: $INPUT"
[[ -s "$FASTA" ]] || fail "FASTA not found: $FASTA"
[[ -n "$GTF" || -n "$GFF" ]] || fail "Set either GTF or GFF"
[[ -x "$NEXTFLOW_BIN" ]] || fail "Nextflow executable not found: $NEXTFLOW_BIN"
[[ -d "$SIF_CACHE" ]] || fail "SIF_CACHE directory not found: $SIF_CACHE (run scripts/pull_containers.sh first)"

# Clear inherited login-shell conda vars while keeping Nextflow and cluster proxy on PATH/env
unset CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_EXE CONDA_PYTHON_EXE CONDA_SHLVL CONDA_PROMPT_MODIFIER PYTHONPATH || true
if [[ -z "${https_proxy:-}" ]]; then
    for f in /etc/profile.d/*proxy*.sh; do
        # shellcheck disable=SC1090
        [[ -r "$f" ]] && source "$f"
    done
fi
export PATH="$(dirname "$NEXTFLOW_BIN"):$PATH"
export NXF_HOME="$NXF_HOME_DIR"
export NXF_SINGULARITY_CACHEDIR="$SIF_CACHE"
export NXF_ANSI_LOG=false

JOBTMP="$(realpath "$SCRATCH")/tryprnaseq_${SLURM_JOB_ID}"
mkdir -p "$JOBTMP"/{work,launch,sing_tmp,tmp} "$LOG_DIR"
export TMPDIR="$JOBTMP/tmp"
if [[ -d "$NXF_HOME_DIR" ]]; then
    cp -a "$NXF_HOME_DIR" "$JOBTMP/nxf_home"
    export NXF_HOME="$JOBTMP/nxf_home"
    export NXF_OFFLINE=true
else
    mkdir -p "$JOBTMP/nxf_home"
    export NXF_HOME="$JOBTMP/nxf_home"
fi
export SINGULARITY_TMPDIR="$JOBTMP/sing_tmp"
export APPTAINER_TMPDIR="$JOBTMP/sing_tmp"

STATE="FAILED"
cleanup() {
    if [[ "$STATE" != "OK" && -f "$JOBTMP/launch/.nextflow.log" ]]; then
        cp "$JOBTMP/launch/.nextflow.log" "$LOG_DIR/failed_${SLURM_JOB_ID}.nextflow.log" || true
    fi
    rm -rf "$JOBTMP"
}
trap cleanup EXIT
trap 'echo "Received SIGTERM; cleaning up..." >&2; exit 143' TERM INT

echo "job=$SLURM_JOB_ID node=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-16} mem=${SLURM_MEM_PER_NODE:-?}MB start=$(date -Is)"
echo "pipeline=$PIPELINE_DIR profiles=$PROFILES outdir=$OUTDIR"
echo "scratch=$JOBTMP free_gb=$(( $(df -Pk "$SCRATCH" | awk 'NR==2 {print $4}') / 1024 / 1024 ))"

NF_ARGS=(
    "$PIPELINE_DIR/main.nf"
    -profile "$PROFILES"
    -work-dir "$JOBTMP/work"
    --input "$(realpath "$INPUT")"
    --fasta "$(realpath "$FASTA")"
    --outdir "$OUTDIR"
    --save_bam "$SAVE_BAM"
    --write_cram "$WRITE_CRAM"
    --skip_coverage "$SKIP_COVERAGE"
    --skip_multiqc "$SKIP_MULTIQC"
)
[[ -n "$GTF" ]] && NF_ARGS+=(--gtf "$(realpath "$GTF")")
[[ -n "$GFF" ]] && NF_ARGS+=(--gff "$(realpath "$GFF")")
[[ -n "$BOWTIE2_INDEX" ]] && NF_ARGS+=(--bowtie2_index "$(realpath "$BOWTIE2_INDEX")")
if [[ -n "$EXTRA_ARGS" ]]; then
    # shellcheck disable=SC2206
    EXTRA_ARR=($EXTRA_ARGS)
    NF_ARGS+=("${EXTRA_ARR[@]}")
fi

cd "$JOBTMP/launch"
"$NEXTFLOW_BIN" run "${NF_ARGS[@]}"

EXPECTED_SAMPLES=$(python3 - "$(realpath "$INPUT")" <<'PY'
import csv, sys
with open(sys.argv[1], encoding="utf-8") as fh:
    seen = sorted({(r["sample"] or "").strip() for r in csv.DictReader(fh) if (r["sample"] or "").strip()})
print(",".join(seen))
PY
)

VERIFY_ARGS=(
    --verify-outdir "$OUTDIR"
    --expected-samples "$EXPECTED_SAMPLES"
)
[[ "$SAVE_BAM" == "true" ]] && VERIFY_ARGS+=(--expect-bam)
[[ "$WRITE_CRAM" == "true" ]] && VERIFY_ARGS+=(--expect-cram)
[[ "$SKIP_COVERAGE" != "true" ]] && VERIFY_ARGS+=(--expect-coverage)
[[ "$SKIP_MULTIQC" != "true" ]] && VERIFY_ARGS+=(--require-file multiqc/multiqc_report.html)

python3 "$PIPELINE_DIR/bin/verify_run_completeness.py" "${VERIFY_ARGS[@]}"

STATE="OK"
echo "COMPLETED job=$SLURM_JOB_ID samples=$EXPECTED_SAMPLES end=$(date -Is)"
