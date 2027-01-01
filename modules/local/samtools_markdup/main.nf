// Multi-threaded C duplicate marking/removal using the pinned htslib/samtools 1.25 container.
// Streams unsorted query-grouped Bowtie2 lane BAM(s) through samtools cat (if multi-lane),
// samtools fixmate -m (for paired-end), samtools sort -u, and samtools markdup --write-index
// in a single pass with zero intermediate BAM compression/disk writes.
process SAMTOOLS_MARKDUP {
    tag "${meta.id}"
    label 'process_high'

    conda "bioconda::samtools=1.25"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data' :
        'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bams, stageAs: 'in_bam/?/*')

    output:
    tuple val(meta), path("${prefix}.samtools_md.bam")     , emit: bam
    tuple val(meta), path("${prefix}.samtools_md.bam.bai") , emit: bai
    tuple val(meta), path("${prefix}.samtools_md.json")    , emit: metrics
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix         = task.ext.prefix ?: "${meta.id}"
    def args       = task.ext.args ?: ''
    def bam_list   = (bams instanceof List) ? bams : [ bams ]
    def bam_quoted = bam_list.collect { "'${it}'" }.join(' ')
    def is_multi   = bam_list.size() > 1
    def is_se      = meta.single_end ? true : false
    // Partition threads cleanly across concurrent pipe stages without heavy oversubscription
    def total_cpus = Math.max(1, task.cpus as int)
    def t_sort     = Math.max(1, (total_cpus * 0.5).intValue())
    def t_md       = Math.max(1, (total_cpus * 0.4).intValue())
    def t_fm       = Math.max(1, Math.min(4, (total_cpus * 0.25).intValue()))
    // Allocate up to 45% of task memory to samtools sort buffers (capped cleanly per thread)
    def avail_mb   = task.memory ? task.memory.mega : 8192
    def sort_mem   = Math.max(256, Math.min(2048, ((avail_mb * 0.45) / t_sort).intValue()))

    def input_cmd = is_multi ? """
    # Build merged header preserving @HD/@SQ/@PG from lane 1 and unique @RG lines across all lanes
    {
        samtools view -H '${bam_list[0]}'
        for b in ${bam_quoted}; do
            samtools view -H "\$b" | grep '^@RG' || true
        done
    } | awk '!seen[\$0]++' > merged_header.sam
    """ : ""

    def stream_cmd = is_multi
        ? "samtools cat -h merged_header.sam ${bam_quoted}"
        : ""

    if (is_se) {
        def sort_in = is_multi ? "${stream_cmd} | samtools sort -u -@ ${t_sort} -m ${sort_mem}M -T sort_tmp -" : "samtools sort -u -@ ${t_sort} -m ${sort_mem}M -T sort_tmp '${bam_list[0]}'"
        """
        set -euo pipefail
        ${input_cmd}
        ${sort_in} \\
            | samtools markdup ${args} --json -s -f "${prefix}.samtools_md.json" -@ ${t_md} -T md_tmp --write-index - "${prefix}.samtools_md.bam##idx##${prefix}.samtools_md.bam.bai"
        """
    } else {
        def fm_in = is_multi ? "${stream_cmd} | samtools fixmate -m -u -@ ${t_fm} - -" : "samtools fixmate -m -u -@ ${t_fm} '${bam_list[0]}' -"
        """
        set -euo pipefail
        ${input_cmd}
        ${fm_in} \\
            | samtools sort -u -@ ${t_sort} -m ${sort_mem}M -T sort_tmp - \\
            | samtools markdup ${args} --json -s -f "${prefix}.samtools_md.json" -@ ${t_md} -T md_tmp --write-index - "${prefix}.samtools_md.bam##idx##${prefix}.samtools_md.bam.bai"
        """
    }

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.samtools_md.bam" "${prefix}.samtools_md.bam.bai"
    printf '{"COMMAND":"samtools markdup","READ":0,"WRITTEN":0,"DUPLICATE TOTAL":0}\\n' > "${prefix}.samtools_md.json"
    """
}
