#!/bin/bash
# Run mtinti/nf-tryprnaseq as a Slurm JOB ARRAY: one unique `sample` ID per array task
# (keeping all technical lanes of a sample together so lanes merge inside that task).
# Uses fast node-local $TMPDIR scratch, per-sample locking, staged atomic publication,
# fingerprinted `.verified_ok` skip/mismatch checks, typed `-params-file`, and post-run
# deliverable verification.
#
# List 1-indexed array tasks on a login node before submitting:
#   bash scripts/submit_nextflow_slurm_array.sh --list-tasks samplesheet.csv
#
# Submit tiered array jobs (e.g. Tier A <= 5 GB FASTQs, max 12 concurrent):
#   PIPELINE_DIR=/path/to/nf-tryprnaseq \
#   SIF_CACHE=/path/to/sif_cache \
#   INPUT="$PWD/samplesheet.csv" FASTA=/path/to/genome.fa GTF=/path/to/annotation.gtf \
#   BOWTIE2_INDEX=/path/to/ref_dir OUTROOT="$PWD/results_cohort" \
#   PROFILES=myrnaseq_compat,dundee_slurm \
#   sbatch --account=dducc --partition=dducc --qos=normal \
#          --array=1-248%12 --cpus-per-task=16 --mem=64G --time=1-00:00:00 \
#          --exclude=gpu-25,gpu-26,gpu-28,gpu-30 \
#          /path/to/nf-tryprnaseq/scripts/submit_nextflow_slurm_array.sh
#
#SBATCH --job-name=tryprna_arr
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/slurm/%x_%A_%a.out
#SBATCH --signal=B:TERM@120

set -euo pipefail

fail() { echo "ERROR: $*" >&2; exit 1; }

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ "${1:-}" == "--list-tasks" ]]; then
    SHEET="${2:?Usage: $0 --list-tasks <samplesheet.csv>}"
    exec python3 "${SCRIPT_DIR}/../bin/cohort_utils.py" list-tasks --samplesheet "$SHEET"
fi

[[ -n "${SLURM_JOB_ID:-}" && -n "${SLURM_ARRAY_TASK_ID:-}" ]] || fail "Submit this script as a Slurm array (sbatch --array=...)"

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
OUTROOT="$(abs_path "${OUTROOT:?Set OUTROOT=/path/to/cohort_root}")"
PROFILES="${PROFILES:-dundee_slurm}"
SIF_CACHE="$(abs_path "${SIF_CACHE:-${NXF_SINGULARITY_CACHEDIR:-$PIPELINE_DIR/singularity_cache}}")"
NXF_HOME_DIR="$(abs_path "${NXF_HOME_DIR:-${NXF_HOME:-$PIPELINE_DIR/.nextflow_home}}")"
NEXTFLOW_BIN="${NEXTFLOW_BIN:-$(command -v nextflow || echo /homes/mtinti/miniconda3/envs/env_nf2/bin/nextflow)}"
SCRATCH="$(abs_path "${SCRATCH:-${TMPDIR:-/tmp}}")"
SAVE_BAM="$(norm_bool "${SAVE_BAM:-false}")"
WRITE_CRAM="$(norm_bool "${WRITE_CRAM:-true}")"
SKIP_COVERAGE="$(norm_bool "${SKIP_COVERAGE:-false}")"
SKIP_MULTIQC="$(norm_bool "${SKIP_MULTIQC:-true}")"
FORCE_RERUN="${FORCE_RERUN:-0}"
EXTRA_ARGS="${EXTRA_ARGS:-}"
LOG_DIR="$(abs_path "${LOG_DIR:-${OUTROOT}/logs/failed}")"
PER_SAMPLE_DIR="${OUTROOT}/per_sample"
LOCKS_DIR="${OUTROOT}/.locks"
STAGING_ROOT="${PER_SAMPLE_DIR}/.staging"

[[ -s "$PIPELINE_DIR/main.nf" ]] || fail "main.nf not found in PIPELINE_DIR=$PIPELINE_DIR"
[[ -s "$INPUT" ]] || fail "INPUT samplesheet not found: $INPUT"
[[ -s "$FASTA" ]] || fail "FASTA not found: $FASTA"
[[ -n "$GTF" || -n "$GFF" ]] || fail "Set either GTF or GFF"
[[ -x "$NEXTFLOW_BIN" ]] || fail "Nextflow executable not found: $NEXTFLOW_BIN"
if [[ "$PROFILES" == *singularity* || "$PROFILES" == *dundee_slurm* ]]; then
    [[ -d "$SIF_CACHE" ]] || fail "SIF_CACHE directory not found: $SIF_CACHE (run scripts/pull_containers.sh first)"
fi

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

ARRAY_JOB="${SLURM_ARRAY_JOB_ID:-$SLURM_JOB_ID}"
JOBTMP="${SCRATCH}/tryprna_${ARRAY_JOB}_${SLURM_ARRAY_TASK_ID}"
case "$OUTROOT/" in
    "$JOBTMP/"*)
        fail "OUTROOT ($OUTROOT) must be on persistent storage, not inside job scratch ($JOBTMP)"
        ;;
esac

mkdir -p "$JOBTMP"/{work,launch,sing_tmp,tmp} "$PER_SAMPLE_DIR" "$LOG_DIR" "$LOCKS_DIR" "$STAGING_ROOT"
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
SAMPLE=""
STAGE_OUT=""
LOCK_DIR_HELD=""
cleanup() {
    if [[ "$STATE" != "OK" && -f "$JOBTMP/launch/.nextflow.log" ]]; then
        cp "$JOBTMP/launch/.nextflow.log" "$LOG_DIR/${SAMPLE:-task_${SLURM_ARRAY_TASK_ID}}_${ARRAY_JOB}_${SLURM_ARRAY_TASK_ID}.nextflow.log" || true
    fi
    if [[ -n "$STAGE_OUT" && -d "$STAGE_OUT" ]]; then
        rm -rf "$STAGE_OUT" || true
    fi
    if [[ -n "$LOCK_DIR_HELD" && -d "$LOCK_DIR_HELD" ]]; then
        rm -rf "$LOCK_DIR_HELD" || true
    fi
    rm -rf "$JOBTMP"
}
on_signal() {
    echo "Received SIGTERM/SIGINT for sample=${SAMPLE}; forwarding to Nextflow and cleaning up..." >&2
    if [[ -n "$NXF_PID" ]]; then
        kill -TERM "$NXF_PID" 2>/dev/null || true
        wait "$NXF_PID" 2>/dev/null || true
    fi
    exit 143
}
trap cleanup EXIT
trap on_signal TERM INT

# Validate full samplesheet and extract SLURM_ARRAY_TASK_ID-th unique sample (with all its lanes)
SAMPLE="$(python3 "$PIPELINE_DIR/bin/cohort_utils.py" extract-task \
    --samplesheet "$INPUT" \
    --task-id "$SLURM_ARRAY_TASK_ID" \
    --out-csv "$JOBTMP/sample.csv")"

SAMPLE_OUT="${PER_SAMPLE_DIR}/${SAMPLE}"
STAGE_OUT="${STAGING_ROOT}/${SAMPLE}.${ARRAY_JOB}_${SLURM_ARRAY_TASK_ID}"
FP_JSON="$JOBTMP/fingerprint.json"

# Compute deterministic fingerprint over sample rows + references + profiles + flags + revision
python3 "$PIPELINE_DIR/bin/cohort_utils.py" fingerprint \
    --samplesheet "$JOBTMP/sample.csv" \
    --sample "$SAMPLE" \
    --fasta "$FASTA" \
    --gtf "$GTF" \
    --gff "$GFF" \
    --bowtie2-index "$BOWTIE2_INDEX" \
    --star-index "$STAR_INDEX" \
    --profiles "$PROFILES" \
    --save-bam "$SAVE_BAM" \
    --write-cram "$WRITE_CRAM" \
    --skip-coverage "$SKIP_COVERAGE" \
    --skip-multiqc "$SKIP_MULTIQC" \
    --extra-args "$EXTRA_ARGS" \
    --pipeline-dir "$PIPELINE_DIR" \
    --out "$FP_JSON"

# Acquire atomic per-sample lock (POSIX mkdir works identically on macOS, Linux, and GPFS).
# Never auto-steal an existing lock: if a prior job was hard-killed (SIGKILL) or a node
# crashed, print owner forensics so an operator can confirm the job is gone and remove it.
LOCK_TARGET="${LOCKS_DIR}/${SAMPLE}.lock"
CUR_USER="${USER:-$(id -un)}"
if ! mkdir "$LOCK_TARGET" 2>/dev/null; then
    owner_info="unknown"
    if [[ ! -s "$LOCK_TARGET/owner" ]]; then
        sleep 1
    fi
    if [[ -s "$LOCK_TARGET/owner" ]]; then
        owner_info="$(head -n 1 "$LOCK_TARGET/owner" 2>/dev/null || echo unknown)"
    fi
    echo "ERROR: Another active job holds lock for sample '${SAMPLE}' (${LOCK_TARGET}); refusing concurrent overwrite." >&2
    echo "  Lock owner: ${owner_info}" >&2
    echo "  If that job was hard-killed (SIGKILL) or its node crashed, confirm it is absent from squeue, then run:" >&2
    echo "    rm -rf '${LOCK_TARGET}'" >&2
    exit 1
fi
LOCK_DIR_HELD="$LOCK_TARGET"
printf 'job=%s task=%s slurm_job_id=%s user=%s node=%s start=%s\n' \
    "$ARRAY_JOB" "$SLURM_ARRAY_TASK_ID" "$SLURM_JOB_ID" "$CUR_USER" "$(hostname)" "$(iso_now)" > "$LOCK_TARGET/.owner.tmp"
mv -f "$LOCK_TARGET/.owner.tmp" "$LOCK_TARGET/owner"

# Check existing marker & published integrity under lock
if [[ "$FORCE_RERUN" != "1" ]]; then
    set +e
    python3 "$PIPELINE_DIR/bin/cohort_utils.py" check-marker \
        --sample-dir "$SAMPLE_OUT" \
        --fingerprint-json "$FP_JSON" \
        --sample "$SAMPLE"
    chk_rc=$?
    set -e
    if [[ "$chk_rc" -eq 0 ]]; then
        echo "SKIP task=${SLURM_ARRAY_TASK_ID} sample=${SAMPLE}: verified and fingerprint matches (${SAMPLE_OUT}/.verified_ok)"
        STATE="OK"
        exit 0
    elif [[ "$chk_rc" -eq 20 ]]; then
        exit 1
    fi
fi

echo "task=${SLURM_ARRAY_TASK_ID} job=${ARRAY_JOB} sample=${SAMPLE} node=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-16} mem=${SLURM_MEM_PER_NODE:-?}MB start=$(iso_now)"
echo "scratch=${JOBTMP} free_gb=$(( $(df -Pk "$SCRATCH" | awk 'NR==2 {print $4}') / 1024 / 1024 ))"

# Write into isolated staging folder so a failed rerun never deletes a previous good SAMPLE_OUT
rm -rf "$STAGE_OUT"
mkdir -p "$STAGE_OUT"

PARAMS_JSON="$JOBTMP/params.json"
python3 "$PIPELINE_DIR/bin/cohort_utils.py" write-params-json \
    --out "$PARAMS_JSON" \
    --input "$JOBTMP/sample.csv" \
    --fasta "$FASTA" \
    --gtf "$GTF" \
    --gff "$GFF" \
    --bowtie2-index "$BOWTIE2_INDEX" \
    --star-index "$STAR_INDEX" \
    --outdir "$STAGE_OUT" \
    --save-bam "$SAVE_BAM" \
    --write-cram "$WRITE_CRAM" \
    --skip-coverage "$SKIP_COVERAGE" \
    --skip-multiqc "$SKIP_MULTIQC"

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
T_START=$(python3 -c 'import time; print(time.monotonic())')
"$NEXTFLOW_BIN" run "${NF_ARGS[@]}" &
NXF_PID=$!
wait "$NXF_PID"
NXF_PID=""
T_END=$(python3 -c 'import time; print(time.monotonic())')
WALL=$(python3 -c "print(f'{${T_END} - ${T_START}:.1f}')")

VERIFY_ARGS=(
    --verify-outdir "$STAGE_OUT"
    --expected-samples "$SAMPLE"
)
[[ "$SAVE_BAM" == "true" ]] && VERIFY_ARGS+=(--expect-bam)
[[ "$WRITE_CRAM" == "true" ]] && VERIFY_ARGS+=(--expect-cram)
[[ "$SKIP_COVERAGE" != "true" ]] && VERIFY_ARGS+=(--expect-coverage)
[[ "$SKIP_MULTIQC" != "true" ]] && VERIFY_ARGS+=(--require-file multiqc/multiqc_report.html)
[[ "$EXTRA_ARGS" == *--multiqc_config* ]] && VERIFY_ARGS+=(--custom-multiqc-config)

python3 "$PIPELINE_DIR/bin/verify_run_completeness.py" "${VERIFY_ARGS[@]}"

python3 "$PIPELINE_DIR/bin/cohort_utils.py" write-marker \
    --fingerprint-json "$FP_JSON" \
    --out "${STAGE_OUT}/.verified_ok" \
    --job-id "$ARRAY_JOB" \
    --task-id "$SLURM_ARRAY_TASK_ID" \
    --node "$(hostname)" \
    --cpus "${SLURM_CPUS_PER_TASK:-16}" \
    --wall-seconds "$WALL" \
    --completed-at "$(iso_now)"

# Atomic publish into $SAMPLE_OUT under lock (preserving previous good copy until replacement is ready)
BACKUP_OUT="${STAGING_ROOT}/${SAMPLE}.prev.${ARRAY_JOB}_${SLURM_ARRAY_TASK_ID}"
if [[ -e "$SAMPLE_OUT" ]]; then
    mv "$SAMPLE_OUT" "$BACKUP_OUT"
fi
mv "$STAGE_OUT" "$SAMPLE_OUT"
STAGE_OUT=""
rm -rf "$BACKUP_OUT"

STATE="OK"
echo "COMPLETED task=${SLURM_ARRAY_TASK_ID} sample=${SAMPLE} wall_seconds=${WALL} out=${SAMPLE_OUT} end=$(iso_now)"
