// Align Illumina paired-end or single-end reads with STAR using kinetoplastid / intronless defaults,
// preserving all unmapped reads (--outSAMunmapped Within [KeepPairs]) for lossless 6-check CRAM
// archival, emitting proper @RG tags for per-library SAMTOOLS_MARKDUP / Picard deduplication,
// and gracefully producing valid header-only BAMs on 0-read trimmed inputs.
process STAR_ALIGN {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::star=2.7.11b bioconda::samtools=1.21 conda-forge::gawk=5.3.1"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/26/268b4c9c6cbf8fa6606c9b7fd4fafce18bf2c931d1a809a0ce51b105ec06c89d/data' :
        'community.wave.seqera.io/library/htslib_samtools_star_gawk:ae438e9a604351a4' }"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(index)
    tuple val(meta3), path(fasta), path(fai)
    val sort_bam

    output:
    tuple val(meta), path("${prefix}.bam")          , emit: bam
    tuple val(meta), path("${prefix}.Log.final.out"), emit: log
    tuple val("${task.process}"), val('star'),     eval('STAR --version | sed "s/STAR_//"'), topic: versions, emit: versions_star
    tuple val("${task.process}"), val('samtools'), eval("samtools --version | sed -n '1s/samtools //p'"), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix       = task.ext.prefix ?: "${meta.id}"
    def args     = (task.ext.args ?: '').toString().trim()
    def args2    = (task.ext.args2 ?: '').toString().trim()
    def lb       = task.ext.rg_library ?: "${meta.sample_id}_lib"
    def readList = (reads instanceof List) ? reads : [ reads ]
    def is_gz    = readList[0].name.endsWith('.gz')
    def read_cmd = is_gz ? '--readFilesCommand zcat' : ''
    def read_in  = meta.single_end ? "\"${readList[0]}\"" : "\"${readList[0]}\" \"${readList[1]}\""
    def unmapped = args.contains('--outSAMunmapped')
        ? ''
        : (meta.single_end ? '--outSAMunmapped Within' : '--outSAMunmapped Within KeepPairs')
    def sam_attr = args.contains('--outSAMattributes') ? '' : '--outSAMattributes NH HI AS nM NM'
    def hd_so    = sort_bam ? 'coordinate' : 'unsorted'
    def do_sort  = sort_bam ? '1' : '0'
    def check_cmd = is_gz ? "gzip -dc \"${readList[0]}\"" : "cat \"${readList[0]}\""
    def verify_empty = is_gz ? "gzip -t \"${readList[0]}\"" : ":"
    """
    set -euo pipefail

    # Guard empty (0-read) trimmed FASTQs cleanly without SIGPIPE or early exit 0 (preserves Nextflow eval .command.env)
    FIRST_BYTE=\$(set +o pipefail; ${check_cmd} | head -c 1 | wc -c | tr -d ' ')
    if [ "\$FIRST_BYTE" = "0" ]; then
        ${verify_empty}
        {
            printf '@HD\\tVN:1.6\\tSO:${hd_so}\\n'
            awk -F'\\t' '\$2 + 0 > 0 { printf "@SQ\\tSN:%s\\tLN:%s\\n", \$1, \$2 }' "${fai}"
            printf '@RG\\tID:${meta.id}\\tSM:${meta.sample_id}\\tLB:${lb}\\tPU:${meta.id}_unit\\tPL:ILLUMINA\\n'
        } | samtools view -b -o "${prefix}.bam" -
        printf '                          Number of input reads |\\t0\\n' > "${prefix}.Log.final.out"
    else
        STAR \\
            --runThreadN ${task.cpus} \\
            --genomeDir "${index}" \\
            --readFilesIn ${read_in} \\
            ${read_cmd} \\
            --outSAMtype BAM Unsorted \\
            --outBAMcompression 1 \\
            ${unmapped} \\
            ${sam_attr} \\
            --outSAMattrRGline ID:${meta.id} SM:${meta.sample_id} LB:${lb} PU:${meta.id}_unit PL:ILLUMINA \\
            --outFileNamePrefix "${prefix}." \\
            ${args}

        if [ ! -s "${prefix}.Aligned.out.bam" ]; then
            echo "ERROR: STAR did not produce ${prefix}.Aligned.out.bam" >&2
            exit 1
        fi

        if [ "${do_sort}" = "1" ]; then
            samtools sort \\
                -@ ${task.cpus} \\
                ${args2} \\
                -T "${prefix}.sort_tmp" \\
                -o "${prefix}.bam" \\
                "${prefix}.Aligned.out.bam"
            rm -f "${prefix}.Aligned.out.bam"
        else
            mv "${prefix}.Aligned.out.bam" "${prefix}.bam"
        fi
    fi
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.bam" "${prefix}.Log.final.out"
    """
}
