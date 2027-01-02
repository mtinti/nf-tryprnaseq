// Safe wrapper around deepTools bamCoverage using the pinned nf-core container.
// Checks usable mapped reads via samtools under `set -e` (so damaged BAMs always
// fail immediately) and writes a valid all-zero UCSC BigWig via pyBigWig ONLY when
// 0 usable reads exist or bamCoverage raises an explicit Python ZeroDivisionError.
process BAMCOVERAGE_SAFE {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::deeptools=3.5.6 bioconda::samtools=1.22"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/aa/aa2a707745965f561e777fdce54f18881d0e53a12c1b3a29ba1b2a6f2112f099/data' :
        'community.wave.seqera.io/library/deeptools_samtools:22ef5f45259c4336' }"

    input:
    tuple val(meta) , path(input)   , path(input_index)
    path(fasta)
    path(fasta_fai)
    tuple val(meta2), path(blacklist)

    output:
    tuple val(meta), path("*.bigWig")  , emit: bigwig  , optional: true
    tuple val(meta), path("*.bedgraph"), emit: bedgraph, optional: true
    tuple val("${task.process}"), val('deeptools'), eval('bamCoverage --version | sed "s/bamCoverage //g"') , emit: versions_deeptools, topic: versions
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'") , emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args          = task.ext.args ?: ''
    def prefix        = task.ext.prefix ?: "${meta.id}"
    def blacklist_cmd = blacklist ? "--blackListFileName ${blacklist}" : ""
    def extension     = args.contains("--outFileFormat bedgraph") || args.contains("-of bedgraph") ? "bedgraph" : "bigWig"
    def tokens        = args.tokenize()
    def mapq_idx      = tokens.indexOf('--minMappingQuality')
    def min_mapq      = (mapq_idx >= 0 && mapq_idx + 1 < tokens.size()) ? tokens[mapq_idx + 1] : '0'
    def exclude_flag  = args.contains('--ignoreDuplicates') ? '1028' : '4'
    def has_blacklist = blacklist ? 'true' : 'false'

    def is_cram       = input.Extension == "cram"
    def input_out     = is_cram ? "${input.BaseName}.bam" : "${input}"
    def fai_reference = fasta_fai ? "--fai-reference ${fasta_fai}" : ""
    def cram_prep     = is_cram ? """
    samtools view -T "${fasta}" "${input}" ${fai_reference} -@ ${task.cpus} -o "${input_out}"
    samtools index -b "${input_out}" -@ ${task.cpus}
    """ : ""

    """
    set -euo pipefail
    ${cram_prep}

    write_zero_bigwig() {
        samtools view -H "${input_out}" | awk -F'\\t' '/^@SQ/ {
            sn=""; ln=0
            for (i=2; i<=NF; i++) {
                if (\$i ~ /^SN:/) { sn = substr(\$i, 4) }
                else if (\$i ~ /^LN:/) { ln = substr(\$i, 4) + 0 }
            }
            if (sn != "" && ln > 0) print sn "\\t" ln
        }' > chrom.sizes
        python3 - "${prefix}.${extension}" <<'PY'
import sys
import pyBigWig

out_bw = sys.argv[1]
sizes = []
with open("chrom.sizes", encoding="utf-8") as fh:
    for line in fh:
        parts = line.rstrip("\\n").split("\\t")
        if len(parts) == 2 and int(parts[1]) > 0:
            sizes.append((parts[0], int(parts[1])))

if not sizes:
    raise SystemExit("ERROR: BAM header contains no positive-length @SQ contigs.")

bw = pyBigWig.open(out_bw, "w")
bw.addHeader(sizes)
for chrom, length in sizes:
    bw.addEntries([chrom], [0], ends=[length], values=[0.0])
bw.close()
PY
    }

    # Explicit multi-threaded samtools precheck under set -e: corrupt/truncated BAMs fail here immediately.
    usable_reads=\$(samtools view -@ ${task.cpus} -c -F ${exclude_flag} -q ${min_mapq} "${input_out}")

    if [ "${extension}" = "bigWig" ] && [ "\$usable_reads" -eq 0 ]; then
        echo "INFO: 0 qualifying mapped alignments (exclude_flag=${exclude_flag}, MAPQ >= ${min_mapq}); writing all-zero BigWig." >&2
        write_zero_bigwig
    else
        set +e
        bamCoverage \\
            --bam "${input_out}" \\
            ${args} \\
            --numberOfProcessors ${task.cpus} \\
            --outFileName "${prefix}.${extension}" \\
            ${blacklist_cmd} \\
            2> bamcoverage.err
        rc=\$?
        set -e
        cat bamcoverage.err >&2
        if [ "\$rc" -ne 0 ]; then
            # Only fall back to all-zero BigWig on ZeroDivisionError when a blacklist filter
            # could legitimately remove all remaining qualifying reads.
            if [ "${extension}" = "bigWig" ] && [ "${has_blacklist}" = "true" ] && [ ! -s "${prefix}.${extension}" ] && grep -q '^ZeroDivisionError' bamcoverage.err; then
                echo "INFO: bamCoverage raised ZeroDivisionError after blacklist filtering; writing all-zero BigWig." >&2
                write_zero_bigwig
            else
                exit "\$rc"
            fi
        fi
    fi
    """

    stub:
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def args      = task.ext.args ?: ''
    def extension = args.contains("--outFileFormat bedgraph") || args.contains("-of bedgraph") ? "bedgraph" : "bigWig"
    """
    touch "${prefix}.${extension}"
    """
}
