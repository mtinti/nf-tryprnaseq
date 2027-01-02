#!/usr/bin/env bash
# Reproduce the like-for-like 32-core Bowtie2 vs STAR benchmark on the 75.1 Mb
# diploid-core Lister 427 assembly (Tb427v12) using compressed .fastq.gz inputs
# (matching the pipeline's fastp --compression 1 output), timing every stage:
#   align -> samtools fixmate/sort/markdup -> featureCounts (all + unique).
#
# Also measures:
#   - Exact exon count parity (r_log2, median |dLog2|, % within 10%) vs Bowtie2
#   - Diploid hapA vs hapB primary-alignment balance and multi-threaded repeat-run
#     determinism (`--outMultimapperOrder Random` rep1 vs rep2 vs `Old_2.4`).
#
# Required environment variables:
#   FASTA_427      Path to tb427v12.fa
#   GTF_427        Path to tb427v12.gtf
#   BT2_INDEX_427  Directory containing pre-built tb427v12.*.bt2 index
#   CRAM_DIR       Directory containing <SAMPLE>/cram/<SAMPLE>.cram
#   OUTDIR         Output directory for timings, parity, and haplotype-balance TSVs
#
# Optional environment variables:
#   SAMPLES        Space-separated sample list (default: "SRR7653086 ERR13925136 ERR3447774")
#   RUN_BT2        1 to time Bowtie2 inside this job (default: 1); 0 to use existing BT2 counts
#   SIF_CACHE      Singularity cache directory populated by scripts/pull_containers.sh
#   STAR_BIN       Optional host STAR binary fallback when STAR image is not in SIF_CACHE
#   THREADS        Threads per aligner invocation (default: SLURM_CPUS_PER_TASK or 32)
#
#SBATCH --job-name=star_427_bench
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=02:00:00
set -euo pipefail

FASTA_SRC="$(readlink -f "${FASTA_427:?Set FASTA_427=/path/to/tb427v12.fa}")"
GTF_427="$(readlink -f "${GTF_427:?Set GTF_427=/path/to/tb427v12.gtf}")"
BT2_INDEX_427="$(readlink -f "${BT2_INDEX_427:?Set BT2_INDEX_427=/path/to/bowtie2_427_dir}")"
CRAM_DIR="$(readlink -f "${CRAM_DIR:?Set CRAM_DIR=/path/to/per_sample_results}")"
OUTDIR="$(readlink -f "${OUTDIR:?Set OUTDIR=/path/to/output_dir}")"
SAMPLES="${SAMPLES:-SRR7653086 ERR13925136 ERR3447774}"
RUN_BT2="${RUN_BT2:-1}"
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-32}}"
SIF_CACHE="${SIF_CACHE:-}"
STAR_BIN="${STAR_BIN:-}"

mkdir -p "$OUTDIR/counts"
WORK="$(readlink -f "${TMPDIR:-/tmp}")/star_427_bench_${SLURM_JOB_ID:-$$}"
mkdir -p "$WORK"/{idx,fq,bam,ref}
trap 'rm -rf "$WORK"' EXIT

cp "$FASTA_SRC" "$WORK/ref/tb427v12.fa"
FASTA="$WORK/ref/tb427v12.fa"
BT2_PFX="$BT2_INDEX_427/$(basename "$(ls "$BT2_INDEX_427"/*.1.bt2 | head -n 1)" .1.bt2)"

run_star() { "${STAR_BIN:-STAR}" "$@"; }
run_bt2()  { bash -c "$1"; }
run_sam()  { bash -c "$1"; }
run_fc()   { "$@"; }

if [[ -n "$SIF_CACHE" ]]; then
    REAL_CACHE="$(readlink -f "$SIF_CACHE")"
    STAR_IMG=""; BT2_IMG=""; SAM_IMG=""; FC_IMG=""
    for img in "$REAL_CACHE"/*.img; do
        [[ -z "$STAR_IMG" ]] && apptainer exec --cleanenv "$img" STAR --version >/dev/null 2>&1 && STAR_IMG="$img" || true
        [[ -z "$BT2_IMG" ]]  && apptainer exec --cleanenv "$img" bowtie2 --version >/dev/null 2>&1 && BT2_IMG="$img" || true
        [[ -z "$SAM_IMG" ]]  && apptainer exec --cleanenv "$img" samtools --version 2>/dev/null | head -n 1 | grep -q "samtools 1.2" && SAM_IMG="$img" || true
        [[ -z "$FC_IMG" ]]   && apptainer exec --cleanenv "$img" featureCounts -v >/dev/null 2>&1 && FC_IMG="$img" || true
    done
    [[ -n "$BT2_IMG" && -n "$SAM_IMG" && -n "$FC_IMG" ]] || { echo "ERROR: Missing Bowtie2/samtools/featureCounts images in $SIF_CACHE" >&2; exit 1; }
    BIND="$(dirname "$GTF_427"):$(dirname "$GTF_427"):ro,$BT2_INDEX_427:$BT2_INDEX_427:ro,$CRAM_DIR:$CRAM_DIR:ro,$OUTDIR:$OUTDIR,$WORK:$WORK"
    if [[ -n "$STAR_IMG" ]]; then
        run_star() { apptainer exec --cleanenv --bind "$BIND" "$STAR_IMG" "$@"; }
    elif [[ -n "$STAR_BIN" ]]; then
        run_star() { "$STAR_BIN" "$@"; }
    else
        echo "ERROR: No STAR container in $SIF_CACHE and STAR_BIN not set" >&2; exit 1
    fi
    run_bt2()  { apptainer exec --cleanenv --bind "$BIND" "$BT2_IMG" bash -c "$1"; }
    run_sam()  { apptainer exec --cleanenv --bind "$BIND" "$SAM_IMG" bash -c "$1"; }
    run_fc()   { apptainer exec --cleanenv --bind "$BIND" "$FC_IMG" "$@"; }
fi

run_sam "samtools faidx $FASTA"

t0=$(date +%s)
run_star STAR --runMode genomeGenerate --runThreadN "$THREADS" \
    --genomeDir "$WORK/idx" --genomeFastaFiles "$FASTA" --genomeSAindexNbases 12 > /dev/null 2>&1
t1=$(date +%s)
STAR_IDX_S=$((t1 - t0))
echo "Tb427v12 STAR index build (${THREADS}c): ${STAR_IDX_S}s"

TIMING="$OUTDIR/diploid427_timings.tsv"
PARITY="$OUTDIR/diploid427_count_parity.tsv"
HAPBAL="$OUTDIR/diploid427_haplotype_balance.tsv"
printf "sample\taligner\tmode\tinput_format\tthreads\tindex_sec\talign_sec\tmarkdup_sec\tfc_all_sec\tfc_uniq_sec\ttotal_sec\tunique_pct\tmultimap_pct\tunmapped_pct\n" > "$TIMING"
printf "sample\tmode\tbranch\tn_genes_total\tn_expressed_ge10\tr_log2\tr_linear\tmed_abs_dlog2\tpct_within_10\tpct_within_25\tstar_sum_over_bt2\n" > "$PARITY"
printf "sample\tmode\trep\thapA_primary\thapB_primary\thapA_frac\tunique_diffs_vs_rep1\tall_diffs_vs_rep1\tall_gt10pct_ge20\n" > "$HAPBAL"

for samp in $SAMPLES; do
    cram=""
    bt2_res=""
    for cand in "$CRAM_DIR/$samp/cram/${samp}.cram" "$CRAM_DIR/v1.2_32c_samtools_${samp}/cram/${samp}.cram"; do
        if [[ -s "$cand" ]]; then
            cram="$(readlink -f "$cand")"
            bt2_res="$(dirname "$(dirname "$cram")")"
            break
        fi
    done
    [[ -n "$cram" ]] || { echo "ERROR: Could not locate CRAM for $samp under $CRAM_DIR" >&2; exit 1; }

    # Auto-detect paired vs single-end from the first 1000 CRAM records
    IS_PE=$(run_sam "samtools view -T $FASTA $cram | head -n 1000 | awk 'and(\$2,1){p=1; exit} END{print p+0}'")
    echo "=== [$samp] Layout=$( [[ "$IS_PE" == "1" ]] && echo paired || echo single ) | Extracting compressed .fastq.gz (level 1, matching fastp --compression 1) ==="
    if [[ "$IS_PE" == "1" ]]; then
        run_sam "samtools collate -@ 16 -u -O --reference $FASTA $cram $WORK/fq/${samp}_col | samtools fastq -@ 16 -n -c 1 -1 $WORK/fq/${samp}_R1.fq.gz -2 $WORK/fq/${samp}_R2.fq.gz -0 /dev/null -s /dev/null -"
        FQ1="$WORK/fq/${samp}_R1.fq.gz"
        FQ2="$WORK/fq/${samp}_R2.fq.gz"
        BT2_IN="-1 $FQ1 -2 $FQ2 --no-discordant"
        STAR_IN=(--readFilesIn "$FQ1" "$FQ2" --readFilesCommand zcat)
        STAR_UNM=(--outSAMunmapped Within KeepPairs)
        FC_PE_OPTS=(-p -B --countReadPairs)
    else
        run_sam "samtools fastq -@ 16 -n -c 1 -0 $WORK/fq/${samp}.fq.gz --reference $FASTA $cram"
        FQ1="$WORK/fq/${samp}.fq.gz"
        FQ2=""
        BT2_IN="-U $FQ1"
        STAR_IN=(--readFilesIn "$FQ1" --readFilesCommand zcat)
        STAR_UNM=(--outSAMunmapped Within)
        FC_PE_OPTS=()
    fi

    # Reference Bowtie2 Local (32c) from identical compressed .fastq.gz
    BT2_ALL_FILE="$OUTDIR/counts/427_${samp}_bt2_Local_all.txt"
    BT2_UNIQ_FILE="$OUTDIR/counts/427_${samp}_bt2_Local_unique.txt"
    if [[ "$RUN_BT2" == "1" ]]; then
        ta=$(date +%s)
        run_bt2 "bowtie2 --very-sensitive-local --phred33 -p $THREADS -x $BT2_PFX $BT2_IN 2> $WORK/bam/bt2.log | samtools view -@ 4 --output-fmt-option level=1 -b -o $WORK/bam/bt2.bam -"
        tb=$(date +%s)
        bt_s=$((tb - ta))

        tc=$(date +%s)
        if [[ "$IS_PE" == "1" ]]; then
            run_sam "samtools fixmate -@ 4 -m -u $WORK/bam/bt2.bam - | samtools sort -@ 8 -m 2G -u -T $WORK/bam/stmp - | samtools markdup -@ 16 --json -s -f $WORK/bam/bt2_md.json --write-index - $WORK/bam/bt2_md.bam##idx##$WORK/bam/bt2_md.bam.bai"
        else
            run_sam "samtools sort -@ 8 -m 2G -u -T $WORK/bam/stmp $WORK/bam/bt2.bam | samtools markdup -@ 16 --json -s -f $WORK/bam/bt2_md.json --write-index - $WORK/bam/bt2_md.bam##idx##$WORK/bam/bt2_md.bam.bai"
        fi
        td=$(date +%s)
        md_s=$((td - tc))

        tfa=$(date +%s)
        run_fc featureCounts -t exon -g gene_id -C -O -M --primary "${FC_PE_OPTS[@]}" -Q 0 -T 16 \
            -a "$GTF_427" -o "$BT2_ALL_FILE" "$WORK/bam/bt2_md.bam" > /dev/null 2>&1
        tfb=$(date +%s)
        run_fc featureCounts -t exon -g gene_id -C -O "${FC_PE_OPTS[@]}" -Q 2 -T 16 \
            -a "$GTF_427" -o "$BT2_UNIQ_FILE" "$WORK/bam/bt2_md.bam" > /dev/null 2>&1
        tfc=$(date +%s)

        fca_s=$((tfb - tfa)); fcu_s=$((tfc - tfb)); tot_s=$((bt_s + md_s + fca_s + fcu_s))
        bt_stats=$(python3 - "$WORK/bam/bt2.log" "$IS_PE" <<'PY'
import re, sys
txt = open(sys.argv[1]).read()
is_pe = sys.argv[2] == "1"
tot = int(re.search(r"(\d+) reads; of these:", txt).group(1))
if is_pe:
    c1 = int(re.search(r"(\d+) \([^)]+\) aligned concordantly exactly 1 time", txt).group(1))
    cm = int(re.search(r"(\d+) \([^)]+\) aligned concordantly >1 times", txt).group(1))
    c0 = int(re.search(r"(\d+) \([^)]+\) aligned concordantly 0 times", txt).group(1))
else:
    c1 = int(re.search(r"(\d+) \([^)]+\) aligned exactly 1 time", txt).group(1))
    cm = int(re.search(r"(\d+) \([^)]+\) aligned >1 times", txt).group(1))
    c0 = int(re.search(r"(\d+) \([^)]+\) aligned 0 times", txt).group(1))
print(f"{100*c1/tot:.2f}\t{100*cm/tot:.2f}\t{100*c0/tot:.2f}")
PY
)
        printf "%s\tbowtie2\tLocal_q2\tfastq.gz\t%d\t0\t%d\t%d\t%d\t%d\t%d\t%s\n" \
            "$samp" "$THREADS" "$bt_s" "$md_s" "$fca_s" "$fcu_s" "$tot_s" "$bt_stats" >> "$TIMING"
        rm -f "$WORK/bam/bt2"*
    else
        cp "$bt2_res/counts/per_sample/all/${samp}_all.featureCounts.tsv" "$BT2_ALL_FILE"
        cp "$bt2_res/counts/per_sample/unique/${samp}_unique.featureCounts.tsv" "$BT2_UNIQ_FILE"
    fi

    # Run STAR modes from identical compressed .fastq.gz (--readFilesCommand zcat):
    for spec in \
        "Local_sr1_deep:Local:1:10:0.3:Random:1" \
        "EndToEnd_sr2_mm03:EndToEnd:2:999:0.03:Random:1" \
        "EndToEnd_sr2_mm03:EndToEnd:2:999:0.03:Random:2" \
        "EndToEnd_sr2_mm03_Old24:EndToEnd:2:999:0.03:Old_2.4:1"; do
        IFS=: read -r mode ends sr mmn mmr morder rep <<< "$spec"
        tag="${mode}_r${rep}"
        pref="$WORK/bam/${samp}_${tag}."

        ta=$(date +%s)
        run_star STAR --runThreadN "$THREADS" --genomeDir "$WORK/idx" \
            "${STAR_IN[@]}" \
            --alignIntronMax 1 --alignMatesGapMax 1000 --alignEndsType "$ends" \
            --outFilterMultimapScoreRange "$sr" \
            --outFilterMismatchNmax "$mmn" --outFilterMismatchNoverReadLmax "$mmr" \
            --winAnchorMultimapNmax 1000 --outFilterMultimapNmax 200 \
            --outSAMmultNmax 1 --outSAMprimaryFlag OneBestScore \
            --outMultimapperOrder "$morder" \
            "${STAR_UNM[@]}" \
            --outSAMtype BAM Unsorted --outBAMcompression 1 \
            --outFileNamePrefix "$pref" > /dev/null 2>&1
        tb=$(date +%s)
        star_s=$((tb - ta))

        tc=$(date +%s)
        if [[ "$IS_PE" == "1" ]]; then
            run_sam "samtools fixmate -@ 4 -m -u ${pref}Aligned.out.bam - | samtools sort -@ 8 -m 2G -u -T $WORK/bam/stmp - | samtools markdup -@ 16 --json -s -f $WORK/bam/md.json --write-index - ${pref}md.bam##idx##${pref}md.bam.bai"
        else
            run_sam "samtools sort -@ 8 -m 2G -u -T $WORK/bam/stmp ${pref}Aligned.out.bam | samtools markdup -@ 16 --json -s -f $WORK/bam/md.json --write-index - ${pref}md.bam##idx##${pref}md.bam.bai"
        fi
        td=$(date +%s)
        md_s=$((td - tc))

        all_out="$OUTDIR/counts/427_${samp}_${tag}_all.txt"
        uniq_out="$OUTDIR/counts/427_${samp}_${tag}_unique.txt"
        tfa=$(date +%s)
        run_fc featureCounts -t exon -g gene_id -C -O -M --primary "${FC_PE_OPTS[@]}" -Q 0 -T 16 \
            -a "$GTF_427" -o "$all_out" "${pref}md.bam" > /dev/null 2>&1
        tfb=$(date +%s)
        run_fc featureCounts -t exon -g gene_id -C -O "${FC_PE_OPTS[@]}" -Q 255 -T 16 \
            -a "$GTF_427" -o "$uniq_out" "${pref}md.bam" > /dev/null 2>&1
        tfc=$(date +%s)

        fca_s=$((tfb - tfa)); fcu_s=$((tfc - tfb)); tot_s=$((star_s + md_s + fca_s + fcu_s))

        if [[ "$rep" == "1" ]]; then
            logf="${pref}Log.final.out"
            u_pct=$(awk -F'|' '/Uniquely mapped reads %/ {gsub(/[ % \t]/,"",$2); print $2}' "$logf")
            m_pct=$(awk -F'|' '/% of reads mapped to multiple loci/ {gsub(/[ % \t]/,"",$2); print $2}' "$logf")
            um_pct=$(awk -F'|' '/% of reads unmapped:/ {gsub(/[ % \t]/,"",$2); s+=$2} END {printf "%.2f", s}' "$logf")
            printf "%s\tstar\t%s\tfastq.gz\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\n" \
                "$samp" "$mode" "$THREADS" "$STAR_IDX_S" "$star_s" "$md_s" "$fca_s" "$fcu_s" "$tot_s" "$u_pct" "$m_pct" "$um_pct" >> "$TIMING"

            # Compute exact count parity vs Bowtie2 Local (Q>=2)
            python3 - "$samp" "$mode" "$BT2_ALL_FILE" "$all_out" "$BT2_UNIQ_FILE" "$uniq_out" "$PARITY" <<'PY'
import csv, math, statistics, sys

samp, mode, bt_all, st_all, bt_uni, st_uni, out_tsv = sys.argv[1:8]

def load_fc(p):
    out = {}
    with open(p, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            cols = line.rstrip("\n").split("\t")
            out[cols[0]] = int(float(cols[-1]))
    return out

def pearson(xs, ys):
    mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
    num = sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    dx = math.sqrt(sum((x-mx)**2 for x in xs))
    dy = math.sqrt(sum((y-my)**2 for y in ys))
    return num / (dx * dy) if dx > 0 and dy > 0 else 0.0

with open(out_tsv, "a", newline="", encoding="utf-8") as fo:
    w = csv.writer(fo, delimiter="\t")
    for branch, b_path, s_path in [("all", bt_all, st_all), ("unique", bt_uni, st_uni)]:
        b, s = load_fc(b_path), load_fc(s_path)
        genes = sorted(b.keys())
        bx = [b[g] for g in genes]
        sx = [s[g] for g in genes]
        lb = [math.log2(v + 1.0) for v in bx]
        ls = [math.log2(v + 1.0) for v in sx]
        exp_g = [g for g in genes if b[g] >= 10 or s[g] >= 10]
        dlog2 = [abs(math.log2((s[g]+1.0)/(b[g]+1.0))) for g in exp_g]
        w10 = sum(1 for g in exp_g if abs(s[g]-b[g]) / max(b[g], 1) <= 0.10)
        w25 = sum(1 for g in exp_g if abs(s[g]-b[g]) / max(b[g], 1) <= 0.25)
        w.writerow([
            samp, mode, branch, len(genes), len(exp_g),
            f"{pearson(lb, ls):.6f}", f"{pearson(bx, sx):.6f}",
            f"{statistics.median(dlog2):.4f}" if dlog2 else "0.0000",
            f"{100.0*w10/max(len(exp_g),1):.2f}",
            f"{100.0*w25/max(len(exp_g),1):.2f}",
            f"{sum(sx)/max(sum(bx),1):.4f}",
        ])
PY
        fi

        # Measure hapA vs hapB primary mapped alignments via idxstats, plus repeat-run count diffs
        hap_counts=$(run_sam "samtools idxstats ${pref}md.bam" | awk -F'\t' '
            /_hapA_/ { a += $3 }
            /_hapB_/ { b += $3 }
            END { printf "%d\t%d\t%.6f\n", a+0, b+0, (a+b>0 ? a/(a+b) : 0.0) }
        ')
        rep_diffs=$'0\t0\t0'
        if [[ "$rep" == "2" ]]; then
            rep_diffs=$(python3 - "$OUTDIR/counts/427_${samp}_${mode}_r1_unique.txt" "$uniq_out" "$OUTDIR/counts/427_${samp}_${mode}_r1_all.txt" "$all_out" <<'PY'
import sys
def load_fc(p):
    out = {}
    with open(p, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"): continue
            c = line.rstrip("\n").split("\t")
            out[c[0]] = int(float(c[-1]))
    return out
u1, u2 = load_fc(sys.argv[1]), load_fc(sys.argv[2])
a1, a2 = load_fc(sys.argv[3]), load_fc(sys.argv[4])
ud = sum(1 for g in u1 if u1[g] != u2[g])
ad = sum(1 for g in a1 if a1[g] != a2[g])
a10 = sum(1 for g in a1 if max(a1[g], a2[g]) >= 20 and abs(a1[g]-a2[g])/max(a1[g],1) > 0.10)
print(f"{ud}\t{ad}\t{a10}")
PY
)
        fi
        printf "%s\t%s\t%s\t%s\t%s\n" "$samp" "$mode" "$rep" "$hap_counts" "$rep_diffs" >> "$HAPBAL"
        rm -f "${pref}"*
    done
    rm -f "$FQ1" ${FQ2:+"$FQ2"}
done
echo "DONE: wrote $TIMING, $PARITY, $HAPBAL"
