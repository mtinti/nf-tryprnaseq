#!/usr/bin/env bash
# Reproduce the fixed-denominator ground-truth ESAG placement sweep comparing:
#   - Bowtie2 end-to-end (MAPQ >= 10 and MAPQ >= 2)
#   - Bowtie2 local (MAPQ >= 2, pipeline default)
#   - STAR EndToEnd (--alignIntronMax 1, --outSAMunmapped Within [KeepPairs], -Q 255)
#     across score ranges (sr1, sr2), mismatch-rate caps (default vs 0.04/0.03/0.02),
#     including the exact shipped pipeline default (`star_e2e_sr2_mm03`, no --seedMultimapNmax).
#
# Every method in a (layout, error) pool is evaluated against the EXACT SAME input-derived
# fragment truth set (`--input-fastq`), counting any missing fragments as misses.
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
#   POOLS          Space-separated "kind:err" pools (default: all 10 se50..pe150 x e0/e3)
#   SIF_CACHE      Singularity cache directory populated by scripts/pull_containers.sh
#   STAR_BIN       Optional host STAR binary fallback when STAR image is not in SIF_CACHE
#   ERR3447780_CRAM Optional path to ERR3447780.cram to regenerate bes40_6_star_diag_reads.tsv
#   THREADS        Threads per aligner invocation (default: SLURM_CPUS_PER_TASK or 32)
#
#SBATCH --job-name=star_esag_truth
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=02:00:00
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EVAL_SCRIPT="${EVAL_SCRIPT:-$SCRIPT_DIR/eval_esag_truth.py}"
[[ -f "$EVAL_SCRIPT" ]] || { echo "ERROR: eval_esag_truth.py not found at $EVAL_SCRIPT (set EVAL_SCRIPT=... when submitting via sbatch)" >&2; exit 1; }
REF_FASTA="$(readlink -f "${REF_FASTA:?Set REF_FASTA=/path/to/tb927_plus_427_v1.0.fa}")"
REF_GTF="$(readlink -f "${REF_GTF:?Set REF_GTF=/path/to/tb927_plus_427_v1.0.gtf}")"
BT2_INDEX_DIR="$(readlink -f "${BT2_INDEX_DIR:?Set BT2_INDEX_DIR=/path/to/bowtie2_dir}")"
SIM_DIR="$(readlink -f "${SIM_DIR:?Set SIM_DIR=/path/to/vsg_esag_sim_2026_12}")"
OUTDIR="$(readlink -f "${OUTDIR:?Set OUTDIR=/path/to/output_dir}")"
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-32}}"
POOLS="${POOLS:-se50:e0 se50:e3 se100:e0 se100:e3 pe75:e0 pe75:e3 pe100:e0 pe100:e3 pe150:e0 pe150:e3}"
SIF_CACHE="${SIF_CACHE:-}"
STAR_BIN="${STAR_BIN:-}"
ERR3447780_CRAM="${ERR3447780_CRAM:-}"

mkdir -p "$OUTDIR"
WORK="$(readlink -f "${TMPDIR:-/tmp}")/star_esag_truth_${SLURM_JOB_ID:-$$}"
mkdir -p "$WORK"/{idx,fq,bam,fc}
trap 'rm -rf "$WORK"' EXIT

BT2_PFX="$BT2_INDEX_DIR/$(basename "$(ls "$BT2_INDEX_DIR"/*.1.bt2 | head -n 1)" .1.bt2)"
FEATURES="$SIM_DIR/truth/tables/origin_features.tsv"
ORIGINS="$SIM_DIR/truth/tables/origins.tsv"

run_star() { "${STAR_BIN:-STAR}" "$@"; }
run_bt2()  { bash -c "$1"; }
run_sam()  { bash -c "$1"; }
run_fc()   { "$@"; }

if [[ -n "$SIF_CACHE" ]]; then
    REAL_CACHE="$(readlink -f "$SIF_CACHE")"
    STAR_IMG=""; BT2_IMG=""; FC_IMG=""; SAM_IMG=""
    for img in "$REAL_CACHE"/*.img; do
        [[ -z "$STAR_IMG" ]] && apptainer exec --cleanenv "$img" STAR --version >/dev/null 2>&1 && STAR_IMG="$img" || true
        [[ -z "$BT2_IMG" ]]  && apptainer exec --cleanenv "$img" bowtie2 --version >/dev/null 2>&1 && BT2_IMG="$img" || true
        [[ -z "$FC_IMG" ]]   && apptainer exec --cleanenv "$img" featureCounts -v >/dev/null 2>&1 && FC_IMG="$img" || true
        [[ -z "$SAM_IMG" ]]  && apptainer exec --cleanenv "$img" samtools --version 2>/dev/null | head -n 1 | grep -q "samtools 1.2" && SAM_IMG="$img" || true
    done
    [[ -n "$BT2_IMG" && -n "$FC_IMG" ]] || { echo "ERROR: Missing Bowtie2/featureCounts images in $SIF_CACHE" >&2; exit 1; }
    BIND="$(dirname "$REF_FASTA"):$(dirname "$REF_FASTA"):ro,$BT2_INDEX_DIR:$BT2_INDEX_DIR:ro,$SIM_DIR:$SIM_DIR:ro,$OUTDIR:$OUTDIR,$WORK:$WORK"
    if [[ -n "$ERR3447780_CRAM" ]]; then
        REAL_CRAM="$(readlink -f "$ERR3447780_CRAM")"
        BIND="${BIND},$(dirname "$REAL_CRAM"):$(dirname "$REAL_CRAM"):ro"
    fi
    if [[ -n "$STAR_IMG" ]]; then
        run_star() { apptainer exec --cleanenv --bind "$BIND" "$STAR_IMG" "$@"; }
    elif [[ -n "$STAR_BIN" ]]; then
        run_star() { "$STAR_BIN" "$@"; }
    else
        echo "ERROR: No STAR container in $SIF_CACHE and STAR_BIN not set" >&2; exit 1
    fi
    run_bt2()  { apptainer exec --cleanenv --bind "$BIND" "$BT2_IMG" bash -c "$1"; }
    run_fc()   { apptainer exec --cleanenv --bind "$BIND" "$FC_IMG" "$@"; }
    [[ -n "$SAM_IMG" ]] && run_sam() { apptainer exec --cleanenv --bind "$BIND" "$SAM_IMG" bash -c "$1"; }
fi

# Build genome-only STAR index on tb927_plus_427_v1.0
run_star STAR --runMode genomeGenerate --runThreadN "$THREADS" \
    --genomeDir "$WORK/idx" --genomeFastaFiles "$REF_FASTA" --genomeSAindexNbases 11 > /dev/null 2>&1

SUMMARY="$OUTDIR/esag_truth_summary.tsv"
GENES="$OUTDIR/esag_truth_by_gene.tsv"
rm -f "$SUMMARY" "$GENES"

eval_bam() {
    local bam=$1 fq_r1=$2 kind=$3 err=$4 setting=$5 q=$6
    local fcdir="$WORK/fc/${kind}_${err}_${setting}"
    mkdir -p "$fcdir"
    local fc_opts=(-t CDS -g gene_id -C -O -Q "$q" -T "$THREADS" -a "$REF_GTF" -R CORE --tmpDir "$fcdir")
    [[ "$kind" == pe* ]] && fc_opts+=(-p -B --countReadPairs)
    run_fc featureCounts "${fc_opts[@]}" -o "$fcdir/counts.txt" "$bam" > /dev/null 2>&1
    python3 "$EVAL_SCRIPT" \
        --core "$fcdir/$(basename "$bam").featureCounts" \
        --input-fastq "$fq_r1" \
        --features "$FEATURES" --origins "$ORIGINS" \
        --out-summary "$SUMMARY" --out-genes "$GENES" \
        --kind "$kind" --error "$err" --setting "$setting"
    rm -rf "$fcdir"
}

for pool in $POOLS; do
    IFS=: read -r kind err <<< "$pool"
    echo "=== Pool: $kind $err ($(date -Is)) ==="
        if [[ "$kind" == pe* ]]; then
            FQ1="$WORK/fq/${kind}_${err}_R1.fq.gz"
            FQ2="$WORK/fq/${kind}_${err}_R2.fq.gz"
            cat "$SIM_DIR/reads/$kind"/*_${kind}_${err}_R1.fastq.gz > "$FQ1"
            cat "$SIM_DIR/reads/$kind"/*_${kind}_${err}_R2.fastq.gz > "$FQ2"

            # Bowtie2 EndToEnd (evaluated at both Q>=10 and Q>=2)
            run_bt2 "bowtie2 --very-sensitive --no-discordant --phred33 -p $THREADS -x $BT2_PFX -1 $FQ1 -2 $FQ2 2>/dev/null | samtools view -@ 8 -b -o $WORK/bam/bt2_e2e.bam -"
            eval_bam "$WORK/bam/bt2_e2e.bam" "$FQ1" "$kind" "$err" "bt2_e2e_q10" 10
            eval_bam "$WORK/bam/bt2_e2e.bam" "$FQ1" "$kind" "$err" "bt2_e2e_q2" 2
            rm -f "$WORK/bam/bt2_e2e.bam"

            # Bowtie2 Local (pipeline default, Q>=2)
            run_bt2 "bowtie2 --very-sensitive-local --no-discordant --phred33 -p $THREADS -x $BT2_PFX -1 $FQ1 -2 $FQ2 2>/dev/null | samtools view -@ 8 -b -o $WORK/bam/bt2_loc.bam -"
            eval_bam "$WORK/bam/bt2_loc.bam" "$FQ1" "$kind" "$err" "bt2_loc_q2" 2
            rm -f "$WORK/bam/bt2_loc.bam"

            STAR_IN=(--readFilesIn "$FQ1" "$FQ2" --readFilesCommand zcat)
            STAR_UNM=(--outSAMunmapped Within KeepPairs)
        else
            FQ1="$WORK/fq/${kind}_${err}.fq.gz"
            cat "$SIM_DIR/reads/$kind"/*_${kind}_${err}_R1.fastq.gz > "$FQ1"

            run_bt2 "bowtie2 --very-sensitive --phred33 -p $THREADS -x $BT2_PFX -U $FQ1 2>/dev/null | samtools view -@ 8 -b -o $WORK/bam/bt2_e2e.bam -"
            eval_bam "$WORK/bam/bt2_e2e.bam" "$FQ1" "$kind" "$err" "bt2_e2e_q10" 10
            eval_bam "$WORK/bam/bt2_e2e.bam" "$FQ1" "$kind" "$err" "bt2_e2e_q2" 2
            rm -f "$WORK/bam/bt2_e2e.bam"

            run_bt2 "bowtie2 --very-sensitive-local --phred33 -p $THREADS -x $BT2_PFX -U $FQ1 2>/dev/null | samtools view -@ 8 -b -o $WORK/bam/bt2_loc.bam -"
            eval_bam "$WORK/bam/bt2_loc.bam" "$FQ1" "$kind" "$err" "bt2_loc_q2" 2
            rm -f "$WORK/bam/bt2_loc.bam"

            STAR_IN=(--readFilesIn "$FQ1" --readFilesCommand zcat)
            STAR_UNM=(--outSAMunmapped Within)
        fi

        # STAR sweep: exact shipped pipeline default is star_e2e_sr2_mm03 (no --seedMultimapNmax override).
        # format: name:ends:sr:win:mmax:mmn:mmr
        for spec in \
            "star_e2e_sr1_deep:EndToEnd:1:1000:200:10:0.3" \
            "star_e2e_sr2_deep:EndToEnd:2:1000:200:10:0.3" \
            "star_e2e_sr1_mm03:EndToEnd:1:1000:200:999:0.03" \
            "star_e2e_sr2_mm04:EndToEnd:2:1000:200:999:0.04" \
            "star_e2e_sr2_mm03:EndToEnd:2:1000:200:999:0.03" \
            "star_e2e_sr2_mm02:EndToEnd:2:1000:200:999:0.02" \
            "star_loc_sr1_def:Local:1:1000:200:10:0.3"; do
            IFS=: read -r sname ends sr win mmax mmn mmr <<< "$spec"
            pref="$WORK/bam/${sname}."
            run_star STAR --runThreadN "$THREADS" --genomeDir "$WORK/idx" "${STAR_IN[@]}" \
                --alignIntronMax 1 --alignMatesGapMax 1000 --alignEndsType "$ends" \
                --outFilterMultimapScoreRange "$sr" \
                --outFilterMismatchNmax "$mmn" --outFilterMismatchNoverReadLmax "$mmr" \
                --winAnchorMultimapNmax "$win" \
                --outFilterMultimapNmax "$mmax" --outSAMmultNmax 1 \
                --outSAMprimaryFlag OneBestScore --outMultimapperOrder Random \
                "${STAR_UNM[@]}" \
                --outSAMtype BAM Unsorted --outFileNamePrefix "$pref" > /dev/null 2>&1
            eval_bam "${pref}Aligned.out.bam" "$FQ1" "$kind" "$err" "$sname" 255
            rm -f "${pref}"*
        done
        rm -f "$WORK/fq/${kind}_${err}"*.fq.gz
done

# Extract compact per-gene BES1 table (including BES40.4 and BES40.6) for e3 error model
python3 - "$GENES" "$OUTDIR/esag_truth_per_gene_bes1.tsv" <<'PY'
import csv, sys
with open(sys.argv[1], encoding="utf-8") as fi, open(sys.argv[2], "w", newline="", encoding="utf-8") as fo:
    r = csv.DictReader(fi, delimiter="\t")
    w = csv.DictWriter(fo, fieldnames=r.fieldnames, delimiter="\t")
    w.writeheader()
    for row in r:
        if row["bes"] == "BES1" and row["error"] == "e3":
            w.writerow(row)
PY

# Optional: extract per-read BES40.6 multi-mapping trace from ERR3447780 CRAM
if [[ -n "$ERR3447780_CRAM" ]]; then
    REAL_CRAM="$(readlink -f "$ERR3447780_CRAM")"
    echo "=== Running per-read BES40.6 diagnostic on $REAL_CRAM ==="
    # BES40.6 coordinates on FM162566.1 (from tb927_plus_427_v1.0.gtf)
    BES40_6_REG=$(awk -F'\t' '$3=="CDS" && $9 ~ /gene-Tb427\.BES40\.6[^0-9]/ {printf "%s:%d-%d\n", $1, $4, $5; exit}' "$REF_GTF")
    run_sam "samtools view -T $REF_FASTA -q 10 -f 2 -F 2308 $REAL_CRAM $BES40_6_REG | cut -f1 | sort -u > $WORK/bes40_6.names"
    run_sam "samtools view -T $REF_FASTA -N $WORK/bes40_6.names -b $REAL_CRAM | samtools collate -u -O - $WORK/b40_col | samtools fastq -n -1 $WORK/b40_R1.fq -2 $WORK/b40_R2.fq -0 /dev/null -s /dev/null -"
    run_star STAR --runThreadN 8 --genomeDir "$WORK/idx" \
        --readFilesIn "$WORK/b40_R1.fq" "$WORK/b40_R2.fq" \
        --alignIntronMax 1 --alignMatesGapMax 1000 --alignEndsType EndToEnd \
        --outFilterMultimapScoreRange 2 --outFilterMismatchNmax 999 --outFilterMismatchNoverReadLmax 0.03 \
        --winAnchorMultimapNmax 1000 --outFilterMultimapNmax 200 \
        --outSAMmultNmax 10 --outSAMattributes NH HI AS nM NM \
        --outSAMtype SAM --outFileNamePrefix "$WORK/b40_star." > /dev/null 2>&1
    cp "$WORK/b40_star.Log.final.out" "$OUTDIR/bes40_6_star_diag.log"
    python3 - "$WORK/b40_star.Aligned.out.sam" "$OUTDIR/bes40_6_star_diag_reads.tsv" <<'PY'
import csv, sys
from collections import defaultdict
by_read = defaultdict(list)
with open(sys.argv[1], encoding="utf-8") as fh:
    for line in fh:
        if line.startswith("@"):
            continue
        p = line.rstrip("\n").split("\t")
        flag = int(p[1])
        if not (flag & 0x40):  # R1 summary per pair (pair AS/nM are summed across mates in STAR)
            continue
        tags = {t.split(":")[0]: t.split(":", 2)[2] for t in p[11:] if ":" in t}
        by_read[p[0]].append((
            int(tags.get("HI", 0)),
            int(tags.get("NH", 0)),
            p[2],
            int(p[3]),
            int(tags.get("AS", 0)),
            int(tags.get("nM", 0)),
        ))
with open(sys.argv[2], "w", newline="", encoding="utf-8") as fo:
    w = csv.writer(fo, delimiter="\t")
    w.writerow(["read_id", "nh", "best_as", "second_as", "delta_as", "best_nm", "second_nm", "loci"])
    for rid in sorted(by_read):
        alns = sorted(by_read[rid], key=lambda x: (-x[4], x[0]))
        nh = alns[0][1]
        b_as, b_nm = alns[0][4], alns[0][5]
        s_as = alns[1][4] if len(alns) > 1 else ""
        s_nm = alns[1][5] if len(alns) > 1 else ""
        d_as = (b_as - s_as) if len(alns) > 1 else ""
        loci = ";".join(f"{c}:{pos}(AS={a},nM={m})" for _, _, c, pos, a, m in alns)
        w.writerow([rid, nh, b_as, s_as, d_as, b_nm, s_nm, loci])
PY
fi

echo "DONE: wrote $SUMMARY, $OUTDIR/esag_truth_per_gene_bes1.tsv"
