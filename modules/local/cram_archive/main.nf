process CRAM_ARCHIVE {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::samtools=1.25"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data' :
        'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bam, stageAs: 'bam_in/source.bam'), path(bai, stageAs: 'bam_in/source.bam.bai'), path(fastq_1, stageAs: 'fq1/?/*'), path(fastq_2, stageAs: 'fq2/?/*')
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("${prefix}.cram")               , emit: cram
    tuple val(meta), path("${prefix}.cram.crai")          , emit: crai
    tuple val(meta), path("${prefix}.cram.md5")           , emit: md5
    tuple val(meta), path("${prefix}.cram_check.tsv")     , emit: report
    tuple val(meta), path("${prefix}.cram_reference.tsv") , emit: sequences
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def fq1_list = (fastq_1 instanceof List) ? fastq_1 : [ fastq_1 ]
    def fq2_list = fastq_2 ? ((fastq_2 instanceof List) ? fastq_2 : [ fastq_2 ]) : []
    def fq1_args = fq1_list.collect { "-1 '${it}'" }.join(' ')
    def fq2_args = fq2_list.collect { "-2 '${it}'" }.join(' ')
    """
    set -euo pipefail

    # 1. Encode full BAM (mapped + unmapped reads) to CRAM + CRAI in a single pass
    samtools view -@ ${task.cpus} -C -T "${fasta}" \\
        --write-index \\
        -o "${prefix}.cram##idx##${prefix}.cram.crai" \\
        bam_in/source.bam

    # 2. Run all 6 archive checks from myRna-seq@46a4caf (file_end, index, read_count,
    #    read_content against aligner FASTQs, reference M5/LN, and alignments checksum + 9-field diff)
    cram_check.sh \\
        -c "${prefix}.cram" \\
        -a bam_in/source.bam \\
        -r "${fasta}" \\
        -l "${meta.read_type}" \\
        ${fq1_args} \\
        ${fq2_args} \\
        -o "${prefix}.cram_check.tsv" \\
        -m "${prefix}.cram.md5" \\
        -s "${prefix}.cram_reference.tsv" \\
        -I \\
        -t ${task.cpus}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.cram" "${prefix}.cram.crai" "${prefix}.cram.md5" "${prefix}.cram_check.tsv" "${prefix}.cram_reference.tsv"
    """
}
