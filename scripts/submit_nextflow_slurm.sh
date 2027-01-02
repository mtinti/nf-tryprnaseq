#!/bin/bash
# Run mtinti/nf-tryprnaseq as ONE Slurm job on a single compute node using fast
# node-local $TMPDIR scratch (for Dundee cluster without shared scratch).
# Ideal for small/medium experiments (1-15 samples) producing cohort matrices + MultiQC directly.
#
# Usage:
#   mkdir -p logs/slurm
#   PIPELINE_DIR=/path/to/nf-tryprnaseq \
#   SIF_CACHE=/path/to/sif_cache \
#   INPUT="$PWD/samplesheet.csv" FASTA=/path/to/genome.fa GTF=/path/to/annotation.gtf \
#   OUTDIR="$PWD/results_exp" \
#   sbatch --account=dducc --partition=dducc --qos=normal \
#          --cpus-per-task=32 --mem=96G --time=1-00:00:00 \
#          --exclude=gpu-25,gpu-26,gpu-28,gpu-30 \
#          /path/to/nf-tryprnaseq/scripts/submit_nextflow_slurm.sh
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

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$SUBMIT_DIR"

abs_path() {
    python3 -c 'import os, sys; print(os.path.realpath(os.path.abspath(sys.argv[1])))' "$1"
}
norm_bool() {
    case "$(printf '%s' "$1" | tr '[:upper:]' '[:lower:]')" in
        1|true|yes)  echo "true" ;;
        0|false|no|"") echo "false" ;;
        *) fail "Invalid boolean value: $1" ;;
    esac
}
iso_now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

PIPELINE_DIR="$(abs_path "${PIPELINE_DIR:-$SUBMIT_DIR}")"
INPUT="$(abs_path "${INPUT:?Set INPUT=/path/to/samplesheet.csv}")"
FASTA="$(abs_path "${FASTA:?Set FASTA=/path/to/genome.fa}")"
GTF="${GTF:+$(abs_path "$GTF")}"
GFF="${GFF:+$(abs_path "$GFF")}"
BOWTIE2_INDEX="${BOWTIE2_INDEX:+$(abs_path "$BOWTIE2_INDEX")}"
STAR_INDEX="${STAR_INDEX:+$(abs_path "$STAR_INDEX")}"
OUTDIR="$(abs_path "${OUTDIR:?Set OUTDIR=/path/to/results_dir}")"
PROFILES="${PROFILES:-dundee_slurm}"
SIF_CACHE="$(abs_path "${SIF_CACHE:-${NXF_SINGULARITY_CACHEDIR:-$PIPELINE_DIR/singularity_cache}}")"
NXF_HOME_DIR="$(abs_path "${NXF_HOME_DIR:-${NXF_HOME:-$PIPELINE_DIR/.nextflow_home}}")"
NEXTFLOW_BIN="${NEXTFLOW_BIN:-$(command -v nextflow || echo /homes/mtinti/miniconda3/envs/env_nf2/bin/nextflow)}"
SCRATCH="$(abs_path "${SCRATCH:-${TMPDIR:-/tmp}}")"
SAVE_BAM="$(norm_bool "${SAVE_BAM:-false}")"
WRITE_CRAM="$(norm_bool "${WRITE_CRAM:-true}")"
SKIP_COVERAGE="$(norm_bool "${SKIP_COVERAGE:-false}")"
SKIP_MULTIQC="$(norm_bool "${SKIP_MULTIQC:-false}")"
EXTRA_ARGS="${EXTRA_ARGS:-}"
LOG_DIR="$(abs_path "${LOG_DIR:-$SUBMIT_DIR/logs/slurm}")"

[[ -s "$PIPELINE_DIR/main.nf" ]] || fail "main.nf not found in PIPELINE_DIR=$PIPELINE_DIR"
[[ -s "$INPUT" ]] || fail "INPUT samplesheet not found: $INPUT"
[[ -s "$FASTA" ]] || fail "FASTA not found: $FASTA"
[[ -n "$GTF" || -n "$GFF" ]] || fail "Set either GTF or GFF"
[[ -x "$NEXTFLOW_BIN" ]] || fail "Nextflow executable not found: $NEXTFLOW_BIN"
if [[ "$PROFILES" == *singularity* || "$PROFILES" == *dundee_slurm* ]]; then
    [[ -d "$SIF_CACHE" ]] || fail "SIF_CACHE directory not found: $SIF_CACHE (run scripts/pull_containers.sh first)"
fi

# Clear inherited login-shell conda vars while keeping Nextflow and cluster proxy on PATH/env
unset CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_EXE CONDA_PYTHON_EXE CONDA_SHLVL CONDA_PROMPT_MODIFIER PYTHONPATH || true
if [[ -z "${https_proxy:-}" ]]; then
    for f in /etc/profile.d/*proxy*.sh; do
        # shellcheck disable=SC1090
        [[ -r "$f" ]] && source "$f"
    done
fi
export PATH="$(dirname "$NEXTFLOW_BIN"):$PATH"
export NXF_SINGULARITY_CACHEDIR="$SIF_CACHE"
export NXF_ANSI_LOG=false

JOBTMP="${SCRATCH}/tryprnaseq_${SLURM_JOB_ID}"
case "$OUTDIR/" in
    "$JOBTMP/"*|"$SCRATCH/tryprnaseq_${SLURM_JOB_ID}/"*)
        fail "OUTDIR ($OUTDIR) must be on persistent storage, not inside job scratch ($JOBTMP)"
        ;;
esac

mkdir -p "$JOBTMP"/{work,launch,sing_tmp,tmp} "$LOG_DIR" "$OUTDIR"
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
NXF_PID=""
cleanup() {
    if [[ "$STATE" != "OK" && -f "$JOBTMP/launch/.nextflow.log" ]]; then
        cp "$JOBTMP/launch/.nextflow.log" "$LOG_DIR/failed_${SLURM_JOB_ID}.nextflow.log" || true
    fi
    rm -rf "$JOBTMP"
}
on_signal() {
    echo "Received SIGTERM/SIGINT; forwarding to Nextflow and cleaning up..." >&2
    if [[ -n "$NXF_PID" ]]; then
        kill -TERM "$NXF_PID" 2>/dev/null || true
        wait "$NXF_PID" 2>/dev/null || true
    fi
    exit 143
}
trap cleanup EXIT
trap on_signal TERM INT

# Validate samplesheet up front and build typed params.json (compatible with Nextflow 25.04 and 26.04+)
EXPECTED_SAMPLES="$(python3 "$PIPELINE_DIR/bin/cohort_utils.py" expected-samples --samplesheet "$INPUT")"

# In multi-sample single-node jobs, reserve 2 CPUs for overlapping DOWNLOAD_FASTQ
# so alignment does not monopolize every local executor slot while other samples fetch reads.
N_SAMPLES="$(printf '%s' "$EXPECTED_SAMPLES" | awk -F',' '{print NF}')"
ALLOC_CPUS="${SLURM_CPUS_PER_TASK:-16}"
if [[ -z "${TRYPRNASEQ_RESERVE_IO_CPUS+x}" ]] && (( N_SAMPLES > 1 && ALLOC_CPUS >= 10 )); then
    export TRYPRNASEQ_RESERVE_IO_CPUS=2
fi

PARAMS_JSON="$JOBTMP/params.json"
python3 "$PIPELINE_DIR/bin/cohort_utils.py" write-params-json \
    --out "$PARAMS_JSON" \
    --input "$INPUT" \
    --fasta "$FASTA" \
    --gtf "$GTF" \
    --gff "$GFF" \
    --bowtie2-index "$BOWTIE2_INDEX" \
    --star-index "$STAR_INDEX" \
    --outdir "$OUTDIR" \
    --save-bam "$SAVE_BAM" \
    --write-cram "$WRITE_CRAM" \
    --skip-coverage "$SKIP_COVERAGE" \
    --skip-multiqc "$SKIP_MULTIQC"

echo "job=$SLURM_JOB_ID node=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-16} mem=${SLURM_MEM_PER_NODE:-?}MB start=$(iso_now)"
echo "pipeline=$PIPELINE_DIR profiles=$PROFILES outdir=$OUTDIR"
echo "scratch=$JOBTMP free_gb=$(( $(df -Pk "$SCRATCH" | awk 'NR==2 {print $4}') / 1024 / 1024 ))"

NF_ARGS=(
    "$PIPELINE_DIR/main.nf"
    -profile "$PROFILES"
    -work-dir "$JOBTMP/work"
    -params-file "$PARAMS_JSON"
)
if [[ -n "$EXTRA_ARGS" ]]; then
    # shellcheck disable=SC2206
    EXTRA_ARR=($EXTRA_ARGS)
    NF_ARGS+=("${EXTRA_ARR[@]}")
fi

cd "$JOBTMP/launch"
"$NEXTFLOW_BIN" run "${NF_ARGS[@]}" &
NXF_PID=$!
wait "$NXF_PID"
NXF_PID=""

VERIFY_ARGS=(
    --verify-outdir "$OUTDIR"
    --expected-samples "$EXPECTED_SAMPLES"
)
[[ "$SAVE_BAM" == "true" ]] && VERIFY_ARGS+=(--expect-bam)
[[ "$WRITE_CRAM" == "true" ]] && VERIFY_ARGS+=(--expect-cram)
[[ "$SKIP_COVERAGE" != "true" ]] && VERIFY_ARGS+=(--expect-coverage)
[[ "$SKIP_MULTIQC" != "true" ]] && VERIFY_ARGS+=(--require-file multiqc/multiqc_report.html)
[[ "$EXTRA_ARGS" == *--multiqc_config* ]] && VERIFY_ARGS+=(--custom-multiqc-config)

python3 "$PIPELINE_DIR/bin/verify_run_completeness.py" "${VERIFY_ARGS[@]}"

STATE="OK"
echo "COMPLETED job=$SLURM_JOB_ID samples=$EXPECTED_SAMPLES outdir=$OUTDIR end=$(iso_now)"
