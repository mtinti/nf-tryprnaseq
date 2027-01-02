#!/usr/bin/env bash
# Reproduce the 32-core STAR vs Bowtie2 alignment speed and exon count parity benchmark
# on the 75.1 Mb diploid-core Lister 427 assembly (Tb427v12_diploid_scaffolded).
#
# Required environment variables:
#   FASTA_427   Path to tb427v12.fa
#   GTF_427     Path to tb427v12.gtf
#   CRAM_DIR    Directory containing <SAMPLE>/cram/<SAMPLE>.cram (or pass CRAM_MAP)
#   OUTDIR      Output directory for timings and featureCounts tables
#
# Optional environment variables:
#   SAMPLES     Space-separated sample list (default: "ERR3447774 SRR35196879")
#   SIF_CACHE   Singularity cache directory populated by scripts/pull_containers.sh
#   THREADS     Threads per alignment (default: SLURM_CPUS_PER_TASK or 32)
#
#SBATCH --job-name=star_427_bench
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=02:00:00
set -euo pipefail

FASTA_SRC="$(readlink -f "${FASTA_427:?Set FASTA_427=/path/to/tb427v12.fa}")"
GTF_427="$(readlink -f "${GTF_427:?Set GTF_427=/path/to/tb427v12.gtf}")"
CRAM_DIR="$(readlink -f "${CRAM_DIR:?Set CRAM_DIR=/path/to/per_sample_results}")"
OUTDIR="$(readlink -f "${OUTDIR:?Set OUTDIR=/path/to/output_dir}")"
SAMPLES="${SAMPLES:-ERR3447774 SRR35196879}"
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-32}}"
SIF_CACHE="${SIF_CACHE:-}"

mkdir -p "$OUTDIR"
WORK="$(readlink -f "${TMPDIR:-/tmp}")/star_427_bench_${SLURM_JOB_ID:-$$}"
mkdir -p "$WORK"/{idx,fq,bam,ref}
trap 'rm -rf "$WORK"' EXIT

cp "$FASTA_SRC" "$WORK/ref/tb427v12.fa"
FASTA="$WORK/ref/tb427v12.fa"

run_star() { "$@"; }
run_sam()  { bash -c "$1"; }
run_fc()   { "$@"; }

if [[ -n "$SIF_CACHE" ]]; then
    REAL_CACHE="$(readlink -f "$SIF_CACHE")"
    STAR_IMG=""; SAM_IMG=""; FC_IMG=""
    for img in "$REAL_CACHE"/*.img; do
        [[ -z "$STAR_IMG" ]] && apptainer exec --cleanenv "$img" STAR --version >/dev/null 2>&1 && STAR_IMG="$img" || true
        [[ -z "$SAM_IMG" ]]  && apptainer exec --cleanenv "$img" samtools --version 2>/dev/null | head -n 1 | grep -q "1.25" && SAM_IMG="$img" || true
        [[ -z "$FC_IMG" ]]   && apptainer exec --cleanenv "$img" featureCounts -v >/dev/null 2>&1 && FC_IMG="$img" || true
    done
    [[ -n "$STAR_IMG" && -n "$SAM_IMG" && -n "$FC_IMG" ]] || { echo "ERROR: Missing STAR/samtools/featureCounts images in $SIF_CACHE" >&2; exit 1; }
    BIND="$(dirname "$GTF_427"):$(dirname "$GTF_427"):ro,$CRAM_DIR:$CRAM_DIR:ro,$OUTDIR:$OUTDIR,$WORK:$WORK"
    run_star() { apptainer exec --cleanenv --bind "$BIND" "$STAR_IMG" "$@"; }
    run_sam()  { apptainer exec --cleanenv --bind "$BIND" "$SAM_IMG" bash -c "$1"; }
    run_fc()   { apptainer exec --cleanenv --bind "$BIND" "$FC_IMG" "$@"; }
fi

run_sam "samtools faidx $FASTA"

t0=$(date +%s)
run_star STAR --runMode genomeGenerate --runThreadN "$THREADS" \
    --genomeDir "$WORK/idx" --genomeFastaFiles "$FASTA" --genomeSAindexNbases 12 > /dev/null 2>&1
t1=$(date +%s)
echo "Tb427v12 STAR index build: $((t1 - t0))s"

TIMING="$OUTDIR/diploid427_star_timings.tsv"
printf "sample\tmode\tthreads\tstar_sec\tsamtools_md_sec\tunique_pct\tmultimap_pct\tunmapped_pct\n" > "$TIMING"

for samp in $SAMPLES; do
    cram=""
    for cand in "$CRAM_DIR/$samp/cram/${samp}.cram" "$CRAM_DIR/v1.2_32c_samtools_${samp}/cram/${samp}.cram" "$CRAM_DIR/$samp/${samp}.cram"; do
        [[ -s "$cand" ]] && { cram="$(readlink -f "$cand")"; break; }
    done
    [[ -n "$cram" ]] || { echo "ERROR: Could not locate CRAM for $samp under $CRAM_DIR" >&2; exit 1; }

    echo "=== Extracting fastp-trimmed FASTQ from $cram ==="
    run_sam "samtools collate -@ 16 -u -O --reference $FASTA $cram $WORK/fq/${samp}_col | samtools fastq -@ 16 -n -1 $WORK/fq/${samp}_R1.fq -2 $WORK/fq/${samp}_R2.fq -0 /dev/null -s /dev/null -"

    for spec in \
        "Local_sr1_def:Local:1:50:1000:50:10:0.3" \
        "Local_sr1_deep:Local:1:1000:10000:200:10:0.3" \
        "EndToEnd_sr2_mm03:EndToEnd:2:1000:10000:200:999:0.03"; do
        IFS=: read -r mode ends sr win seed mmax mmn mmr <<< "$spec"
        pref="$WORK/bam/${samp}_${mode}."
        ta=$(date +%s)
        run_star STAR --runThreadN "$THREADS" --genomeDir "$WORK/idx" \
            --readFilesIn "$WORK/fq/${samp}_R1.fq" "$WORK/fq/${samp}_R2.fq" \
            --alignIntronMax 1 --alignMatesGapMax 1000 --alignEndsType "$ends" \
            --outFilterMultimapScoreRange "$sr" \
            --outFilterMismatchNmax "$mmn" --outFilterMismatchNoverReadLmax "$mmr" \
            --winAnchorMultimapNmax "$win" --seedMultimapNmax "$seed" \
            --outFilterMultimapNmax "$mmax" --outSAMmultNmax 1 \
            --outSAMprimaryFlag OneBestScore --outMultimapperOrder Random \
            --outSAMunmapped Within KeepPairs \
            --outSAMtype BAM Unsorted --outFileNamePrefix "$pref" > /dev/null 2>&1
        tb=$(date +%s)
        star_s=$((tb - ta))

        tc=$(date +%s)
        run_sam "samtools fixmate -@ 8 -m -u ${pref}Aligned.out.bam - | samtools sort -@ 16 -m 2G -u -T $WORK/bam/stmp - | samtools markdup -@ 16 --json -s -f $WORK/bam/md.json --write-index - ${pref}md.bam##idx##${pref}md.bam.bai"
        td=$(date +%s)
        md_s=$((td - tc))

        logf="${pref}Log.final.out"
        u_pct=$(awk -F'|' '/Uniquely mapped reads %/ {gsub(/[ % \t]/,"",$2); print $2}' "$logf")
        m_pct=$(awk -F'|' '/% of reads mapped to multiple loci/ {gsub(/[ % \t]/,"",$2); print $2}' "$logf")
        um_pct=$(awk -F'|' '/% of reads unmapped:/ {gsub(/[ % \t]/,"",$2); s+=$2} END {printf "%.2f", s}' "$logf")
        printf "%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\n" "$samp" "$mode" "$THREADS" "$star_s" "$md_s" "$u_pct" "$m_pct" "$um_pct" >> "$TIMING"

        run_fc featureCounts -t exon -g gene_id -C -O -M --primary -p -B --countReadPairs -Q 0 -T 16 \
            -a "$GTF_427" -o "$OUTDIR/427_${samp}_${mode}_all.txt" "${pref}md.bam" > /dev/null 2>&1
        run_fc featureCounts -t exon -g gene_id -C -O -p -B --countReadPairs -Q 255 -T 16 \
            -a "$GTF_427" -o "$OUTDIR/427_${samp}_${mode}_unique.txt" "${pref}md.bam" > /dev/null 2>&1
        rm -f "${pref}"*
    done
    rm -f "$WORK/fq/${samp}_R1.fq" "$WORK/fq/${samp}_R2.fq"
done
echo "DONE: wrote $TIMING"
