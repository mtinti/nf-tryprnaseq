#!/usr/bin/env bash
# Reproduce the ground-truth ESAG placement sweep comparing Bowtie2 end-to-end (MAPQ >= 10)
# against STAR EndToEnd (--alignIntronMax 1, -Q 255) across score ranges (sr1-sr4),
# anchor caps (50 vs 1000), and mismatch-rate caps (default vs 0.04/0.03/0.02).
#
# Required environment variables:
#   REF_FASTA      Uncompressed tb927_plus_427_v1.0.fa
#   REF_GTF        Uncompressed tb927_plus_427_v1.0.gtf
#   BT2_INDEX_DIR  Directory containing pre-built tb927_plus_427_v1.0.*.bt2 index
#   SIM_DIR        Directory containing simulated truth reads/{se50,se100,pe75,pe100,pe150}/
#                  and truth/tables/{origin_features.tsv,origins.tsv}
#   OUTDIR         Output directory for generated TSV tables
#
# Optional environment variables:
#   SIF_CACHE      Singularity cache directory populated by scripts/pull_containers.sh
#   THREADS        Threads per aligner invocation (default: SLURM_CPUS_PER_TASK or 16)
#
#SBATCH --job-name=star_esag_truth
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=02:00:00
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REF_FASTA="$(readlink -f "${REF_FASTA:?Set REF_FASTA=/path/to/tb927_plus_427_v1.0.fa}")"
REF_GTF="$(readlink -f "${REF_GTF:?Set REF_GTF=/path/to/tb927_plus_427_v1.0.gtf}")"
BT2_INDEX_DIR="$(readlink -f "${BT2_INDEX_DIR:?Set BT2_INDEX_DIR=/path/to/bowtie2_dir}")"
SIM_DIR="$(readlink -f "${SIM_DIR:?Set SIM_DIR=/path/to/vsg_esag_sim_2026_12}")"
OUTDIR="$(readlink -f "${OUTDIR:?Set OUTDIR=/path/to/output_dir}")"
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-16}}"
SIF_CACHE="${SIF_CACHE:-}"

mkdir -p "$OUTDIR"
WORK="$(readlink -f "${TMPDIR:-/tmp}")/star_esag_truth_${SLURM_JOB_ID:-$$}"
mkdir -p "$WORK"/{idx,fq,bam,fc}
trap 'rm -rf "$WORK"' EXIT

BT2_PFX="$BT2_INDEX_DIR/$(basename "$(ls "$BT2_INDEX_DIR"/*.1.bt2 | head -n 1)" .1.bt2)"
FEATURES="$SIM_DIR/truth/tables/origin_features.tsv"
ORIGINS="$SIM_DIR/truth/tables/origins.tsv"

# Tool wrappers: use pinned Singularity images when SIF_CACHE is set, else local PATH binaries
run_star() { "$@"; }
run_bt2()  { bash -c "$1"; }
run_fc()   { "$@"; }

if [[ -n "$SIF_CACHE" ]]; then
    REAL_CACHE="$(readlink -f "$SIF_CACHE")"
    STAR_IMG=""; BT2_IMG=""; FC_IMG=""
    for img in "$REAL_CACHE"/*.img; do
        [[ -z "$STAR_IMG" ]] && apptainer exec --cleanenv "$img" STAR --version >/dev/null 2>&1 && STAR_IMG="$img" || true
        [[ -z "$BT2_IMG" ]]  && apptainer exec --cleanenv "$img" bowtie2 --version >/dev/null 2>&1 && BT2_IMG="$img" || true
        [[ -z "$FC_IMG" ]]   && apptainer exec --cleanenv "$img" featureCounts -v >/dev/null 2>&1 && FC_IMG="$img" || true
    done
    [[ -n "$STAR_IMG" && -n "$BT2_IMG" && -n "$FC_IMG" ]] || { echo "ERROR: Missing STAR/Bowtie2/featureCounts images in $SIF_CACHE" >&2; exit 1; }
    BIND="$(dirname "$REF_FASTA"):$(dirname "$REF_FASTA"):ro,$BT2_INDEX_DIR:$BT2_INDEX_DIR:ro,$SIM_DIR:$SIM_DIR:ro,$OUTDIR:$OUTDIR,$WORK:$WORK"
    run_star() { apptainer exec --cleanenv --bind "$BIND" "$STAR_IMG" "$@"; }
    run_bt2()  { apptainer exec --cleanenv --bind "$BIND" "$BT2_IMG" bash -c "$1"; }
    run_fc()   { apptainer exec --cleanenv --bind "$BIND" "$FC_IMG" "$@"; }
fi

# Build genome-only STAR index on tb927_plus_427_v1.0
run_star STAR --runMode genomeGenerate --runThreadN "$THREADS" \
    --genomeDir "$WORK/idx" --genomeFastaFiles "$REF_FASTA" --genomeSAindexNbases 11 > /dev/null 2>&1

SUMMARY="$OUTDIR/esag_truth_summary.tsv"
GENES="$OUTDIR/esag_truth_by_gene.tsv"
rm -f "$SUMMARY" "$GENES"

eval_bam() {
    local bam=$1 kind=$2 err=$3 setting=$4 q=$5
    local fcdir="$WORK/fc/${kind}_${err}_${setting}"
    mkdir -p "$fcdir"
    local fc_opts=(-t CDS -g gene_id -C -O -Q "$q" -T "$THREADS" -a "$REF_GTF" -R CORE --tmpDir "$fcdir")
    [[ "$kind" == pe* ]] && fc_opts+=(-p -B --countReadPairs)
    run_fc featureCounts "${fc_opts[@]}" -o "$fcdir/counts.txt" "$bam" > /dev/null 2>&1
    python3 "$SCRIPT_DIR/eval_esag_truth.py" \
        --core "$fcdir/$(basename "$bam").featureCounts" \
        --features "$FEATURES" --origins "$ORIGINS" \
        --out-summary "$SUMMARY" --out-genes "$GENES" \
        --kind "$kind" --error "$err" --setting "$setting"
    rm -rf "$fcdir"
}

for kind in se50 se100 pe75 pe100 pe150; do
    for err in e0 e3; do
        echo "=== Pool: $kind $err ($(date -Is)) ==="
        if [[ "$kind" == pe* ]]; then
            cat "$SIM_DIR/reads/$kind"/*_${kind}_${err}_R1.fastq.gz > "$WORK/fq/${kind}_${err}_R1.fq.gz"
            cat "$SIM_DIR/reads/$kind"/*_${kind}_${err}_R2.fastq.gz > "$WORK/fq/${kind}_${err}_R2.fq.gz"
            run_bt2 "bowtie2 --very-sensitive --no-discordant --phred33 -p $THREADS -x $BT2_PFX -1 $WORK/fq/${kind}_${err}_R1.fq.gz -2 $WORK/fq/${kind}_${err}_R2.fq.gz 2>/dev/null | samtools view -@ 8 -b -o $WORK/bam/bt2.bam -"
            eval_bam "$WORK/bam/bt2.bam" "$kind" "$err" "bt2_e2e_q10" 10
            rm -f "$WORK/bam/bt2.bam"
            STAR_IN=(--readFilesIn "$WORK/fq/${kind}_${err}_R1.fq.gz" "$WORK/fq/${kind}_${err}_R2.fq.gz" --readFilesCommand zcat)
        else
            cat "$SIM_DIR/reads/$kind"/*_${kind}_${err}_R1.fastq.gz > "$WORK/fq/${kind}_${err}.fq.gz"
            run_bt2 "bowtie2 --very-sensitive --phred33 -p $THREADS -x $BT2_PFX -U $WORK/fq/${kind}_${err}.fq.gz 2>/dev/null | samtools view -@ 8 -b -o $WORK/bam/bt2.bam -"
            eval_bam "$WORK/bam/bt2.bam" "$kind" "$err" "bt2_e2e_q10" 10
            rm -f "$WORK/bam/bt2.bam"
            STAR_IN=(--readFilesIn "$WORK/fq/${kind}_${err}.fq.gz" --readFilesCommand zcat)
        fi

        # Score-range, anchor-cap, and mismatch-rate sweep
        # format: name:scoreRange:winAnchor:seedMax:multimapMax:mismatchNmax:mismatchRate
        for spec in \
            "star_e2e_sr1_def:1:50:1000:50:10:0.3" \
            "star_e2e_sr1_deep:1:1000:10000:200:10:0.3" \
            "star_e2e_sr2_def:2:50:1000:50:10:0.3" \
            "star_e2e_sr2_deep:2:1000:10000:200:10:0.3" \
            "star_e2e_sr3_deep:3:1000:10000:200:10:0.3" \
            "star_e2e_sr4_deep:4:1000:10000:200:10:0.3" \
            "star_e2e_sr1_mm04:1:1000:10000:200:999:0.04" \
            "star_e2e_sr2_mm04:2:1000:10000:200:999:0.04" \
            "star_e2e_sr2_mm03:2:1000:10000:200:999:0.03" \
            "star_e2e_sr2_mm02:2:1000:10000:200:999:0.02"; do
            IFS=: read -r sname sr win seed mmax mmn mmr <<< "$spec"
            pref="$WORK/bam/${sname}."
            run_star STAR --runThreadN "$THREADS" --genomeDir "$WORK/idx" "${STAR_IN[@]}" \
                --alignIntronMax 1 --alignMatesGapMax 1000 --alignEndsType EndToEnd \
                --outFilterMultimapScoreRange "$sr" \
                --outFilterMismatchNmax "$mmn" --outFilterMismatchNoverReadLmax "$mmr" \
                --winAnchorMultimapNmax "$win" --seedMultimapNmax "$seed" \
                --outFilterMultimapNmax "$mmax" --outSAMmultNmax 1 \
                --outSAMprimaryFlag OneBestScore --outMultimapperOrder Random \
                --outSAMtype BAM Unsorted --outFileNamePrefix "$pref" > /dev/null 2>&1
            eval_bam "${pref}Aligned.out.bam" "$kind" "$err" "$sname" 255
            rm -f "${pref}"*
        done
        rm -f "$WORK/fq/${kind}_${err}"*.fq.gz
    done
done
echo "DONE: wrote $SUMMARY and $GENES"
