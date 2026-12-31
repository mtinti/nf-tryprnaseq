#!/bin/bash
# Run mtinti/tryprnaseq as a Slurm JOB ARRAY: one unique `sample` ID per array task
# (keeping all technical lanes of a sample together so lanes merge inside that task).
# Uses fast node-local $TMPDIR scratch, skips samples with `.verified_ok`, verifies
# deliverables post-run, and writes `.verified_ok` only when every check passes.
#
# List 1-indexed array tasks on a login node before submitting:
#   bash scripts/submit_nextflow_slurm_array.sh --list-tasks samplesheet.csv
#
# Submit tiered array jobs (e.g. Tier A <= 5 GB FASTQs, max 12 concurrent):
#   PIPELINE_DIR=/path/to/nf-tryprnaseq \
#   SIF_CACHE=/path/to/sif_cache \
#   INPUT=samplesheet.csv FASTA=genome.fa GTF=annotation.gtf BOWTIE2_INDEX=ref_dir \
#   OUTROOT=results_cohort PROFILES=myrnaseq_compat,dundee_slurm \
#   sbatch --account=dducc --partition=dducc --qos=normal \
#          --array=1-248%12 --cpus-per-task=16 --mem=64G --time=1-00:00:00 \
#          --exclude=gpu-25,gpu-26,gpu-28,gpu-30 \
#          scripts/submit_nextflow_slurm_array.sh
#
#SBATCH --job-name=tryprna_arr
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/slurm/%x_%A_%a.out
#SBATCH --signal=B:TERM@120

set -euo pipefail

fail() { echo "ERROR: $*" >&2; exit 1; }

if [[ "${1:-}" == "--list-tasks" ]]; then
    SHEET="${2:?Usage: $0 --list-tasks <samplesheet.csv>}"
    python3 - "$SHEET" <<'PY'
import csv, sys
from collections import OrderedDict
groups = OrderedDict()
with open(sys.argv[1], encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        s = (r["sample"] or "").strip()
        if not s:
            continue
        groups.setdefault(s, []).append(r)
print(f"{'task_id':>7}\t{'sample':<24}\t{'read_type':<10}\t{'lanes':>5}\tsource")
for i, (s, rows) in enumerate(groups.items(), start=1):
    fq1 = (rows[0].get("fastq_1") or "").strip()
    src = "url" if fq1.startswith(("http://", "https://", "ftp://")) else ("sra" if fq1[:3] in ("SRR", "ERR", "DRR") and "/" not in fq1 else "local")
    print(f"{i:>7}\t{s:<24}\t{rows[0]['read_type']:<10}\t{len(rows):>5}\t{src}")
PY
    exit 0
fi

[[ -n "${SLURM_JOB_ID:-}" && -n "${SLURM_ARRAY_TASK_ID:-}" ]] || fail "Submit this script as a Slurm array (sbatch --array=...)"

PIPELINE_DIR="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:?}}"
INPUT="${INPUT:?Set INPUT=/path/to/samplesheet.csv}"
FASTA="${FASTA:?Set FASTA=/path/to/genome.fa}"
GTF="${GTF:-}"
GFF="${GFF:-}"
BOWTIE2_INDEX="${BOWTIE2_INDEX:-}"
OUTROOT="${OUTROOT:?Set OUTROOT=/path/to/cohort_root}"
PROFILES="${PROFILES:-dundee_slurm}"
SIF_CACHE="${SIF_CACHE:-${NXF_SINGULARITY_CACHEDIR:-$PIPELINE_DIR/singularity_cache}}"
NXF_HOME_DIR="${NXF_HOME_DIR:-${NXF_HOME:-$PIPELINE_DIR/.nextflow_home}}"
NEXTFLOW_BIN="${NEXTFLOW_BIN:-$(command -v nextflow || echo /homes/mtinti/miniconda3/envs/env_nf2/bin/nextflow)}"
SCRATCH="${SCRATCH:-${TMPDIR:-/tmp}}"
SAVE_BAM="${SAVE_BAM:-false}"
WRITE_CRAM="${WRITE_CRAM:-true}"
SKIP_COVERAGE="${SKIP_COVERAGE:-false}"
SKIP_MULTIQC="${SKIP_MULTIQC:-true}"
FORCE_RERUN="${FORCE_RERUN:-0}"
EXTRA_ARGS="${EXTRA_ARGS:-}"
LOG_DIR="${LOG_DIR:-${OUTROOT}/logs/failed}"
PER_SAMPLE_DIR="${OUTROOT}/per_sample"

[[ -s "$PIPELINE_DIR/main.nf" ]] || fail "main.nf not found in PIPELINE_DIR=$PIPELINE_DIR"
[[ -s "$INPUT" ]] || fail "INPUT samplesheet not found: $INPUT"
[[ -s "$FASTA" ]] || fail "FASTA not found: $FASTA"
[[ -n "$GTF" || -n "$GFF" ]] || fail "Set either GTF or GFF"
[[ -x "$NEXTFLOW_BIN" ]] || fail "Nextflow executable not found: $NEXTFLOW_BIN"
[[ -d "$SIF_CACHE" ]] || fail "SIF_CACHE directory not found: $SIF_CACHE (run scripts/pull_containers.sh first)"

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

JOBTMP="$(realpath "$SCRATCH")/tryprna_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$JOBTMP"/{work,launch,sing_tmp,tmp} "$PER_SAMPLE_DIR" "$LOG_DIR"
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

# Extract the SLURM_ARRAY_TASK_ID-th unique sample (and all of its lanes) into $JOBTMP/sample.csv
SAMPLE=$(python3 - "$(realpath "$INPUT")" "$SLURM_ARRAY_TASK_ID" "$JOBTMP/sample.csv" <<'PY'
import csv, sys
from collections import OrderedDict

in_csv, task_id, out_csv = sys.argv[1], int(sys.argv[2]), sys.argv[3]
groups = OrderedDict()
with open(in_csv, encoding="utf-8") as fh:
    reader = csv.DictReader(fh)
    fieldnames = reader.fieldnames
    for r in reader:
        s = (r["sample"] or "").strip()
        if not s:
            continue
        groups.setdefault(s, []).append(r)

keys = list(groups.keys())
if task_id < 1 or task_id > len(keys):
    raise SystemExit(f"ERROR: SLURM_ARRAY_TASK_ID={task_id} out of range 1..{len(keys)}")

sample = keys[task_id - 1]
with open(out_csv, "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
    w.writeheader()
    w.writerows(groups[sample])
print(sample)
PY
)

SAMPLE_OUT="${PER_SAMPLE_DIR}/${SAMPLE}"
MARKER="${SAMPLE_OUT}/.verified_ok"

STATE="FAILED"
cleanup() {
    if [[ "$STATE" != "OK" && -f "$JOBTMP/launch/.nextflow.log" ]]; then
        cp "$JOBTMP/launch/.nextflow.log" "$LOG_DIR/${SAMPLE}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.nextflow.log" || true
    fi
    rm -rf "$JOBTMP"
}
trap cleanup EXIT
trap 'echo "Received SIGTERM for sample=${SAMPLE}; cleaning up..." >&2; exit 143' TERM INT

if [[ -f "$MARKER" && "$FORCE_RERUN" != "1" ]]; then
    echo "SKIP task=${SLURM_ARRAY_TASK_ID} sample=${SAMPLE}: already verified ($MARKER)"
    STATE="OK"
    exit 0
fi

echo "task=${SLURM_ARRAY_TASK_ID} job=${SLURM_ARRAY_JOB_ID} sample=${SAMPLE} node=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-16} mem=${SLURM_MEM_PER_NODE:-?}MB start=$(date -Is)"
echo "scratch=${JOBTMP} free_gb=$(( $(df -Pk "$SCRATCH" | awk 'NR==2 {print $4}') / 1024 / 1024 ))"

# Fresh per-sample output directory so stale files from an interrupted attempt cannot leak
rm -rf "$SAMPLE_OUT"
mkdir -p "$SAMPLE_OUT"

NF_ARGS=(
    "$PIPELINE_DIR/main.nf"
    -profile "$PROFILES"
    -work-dir "$JOBTMP/work"
    --input "$JOBTMP/sample.csv"
    --fasta "$(realpath "$FASTA")"
    --outdir "$SAMPLE_OUT"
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
T_START=$(python3 -c 'import time; print(time.monotonic())')
"$NEXTFLOW_BIN" run "${NF_ARGS[@]}"
T_END=$(python3 -c 'import time; print(time.monotonic())')
WALL=$(python3 -c "print(f'{${T_END} - ${T_START}:.1f}')")

VERIFY_ARGS=(
    --verify-outdir "$SAMPLE_OUT"
    --expected-samples "$SAMPLE"
)
[[ "$SAVE_BAM" == "true" ]] && VERIFY_ARGS+=(--expect-bam)
[[ "$WRITE_CRAM" == "true" ]] && VERIFY_ARGS+=(--expect-cram)
[[ "$SKIP_COVERAGE" != "true" ]] && VERIFY_ARGS+=(--expect-coverage)
[[ "$SKIP_MULTIQC" != "true" ]] && VERIFY_ARGS+=(--require-file multiqc/multiqc_report.html)

python3 "$PIPELINE_DIR/bin/verify_run_completeness.py" "${VERIFY_ARGS[@]}"

cat > "${MARKER}.tmp" <<EOF
sample=${SAMPLE}
task_id=${SLURM_ARRAY_TASK_ID}
job_id=${SLURM_ARRAY_JOB_ID}
node=$(hostname)
cpus=${SLURM_CPUS_PER_TASK:-16}
wall_seconds=${WALL}
completed_at=$(date -Is)
EOF
mv "${MARKER}.tmp" "$MARKER"

STATE="OK"
echo "COMPLETED task=${SLURM_ARRAY_TASK_ID} sample=${SAMPLE} wall_seconds=${WALL} end=$(date -Is)"
