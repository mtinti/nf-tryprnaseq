// Compatibility fastp process omitting --detect_adapter_for_pe (for myrnaseq_compat bit-for-bit parity)
process FASTP_COMPAT {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::fastp=1.4.0"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/77/779b25fffc4544e4d4e3bebf1c1a1f2fee9166515bfa15908b2fee95f513a402/data' :
        'community.wave.seqera.io/library/fastp:1.4.0--df415eab5e33cb11' }"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*.fastp.fastq.gz'), emit: reads
    tuple val(meta), path('*.json')          , emit: json
    tuple val(meta), path('*.html')          , emit: html
    tuple val(meta), path('*.log')           , emit: log
    tuple val("${task.process}"), val('fastp'), eval('fastp --version 2>&1 | sed -e "s/fastp //g"'), emit: versions_fastp, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def threads = Math.max(2, task.cpus - (meta.single_end ? 1 : 2))
    if (meta.single_end) {
        """
        [ ! -f "${prefix}.fastq.gz" ] && ln -sf "${reads}" "${prefix}.fastq.gz"

        fastp \\
            --in1 "${prefix}.fastq.gz" \\
            --out1 "${prefix}.fastp.fastq.gz" \\
            --thread ${threads} \\
            --json "${prefix}.fastp.json" \\
            --html "${prefix}.fastp.html" \\
            ${args} \\
            2>| >(tee "${prefix}.fastp.log" >&2)
        """
    } else {
        """
        [ ! -f "${prefix}_R1.fastq.gz" ] && ln -sf "${reads[0]}" "${prefix}_R1.fastq.gz"
        [ ! -f "${prefix}_R2.fastq.gz" ] && ln -sf "${reads[1]}" "${prefix}_R2.fastq.gz"

        fastp \\
            --in1 "${prefix}_R1.fastq.gz" \\
            --in2 "${prefix}_R2.fastq.gz" \\
            --out1 "${prefix}_R1.fastp.fastq.gz" \\
            --out2 "${prefix}_R2.fastp.fastq.gz" \\
            --thread ${threads} \\
            --json "${prefix}.fastp.json" \\
            --html "${prefix}.fastp.html" \\
            ${args} \\
            2>| >(tee "${prefix}.fastp.log" >&2)
        """
    }

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def touch_reads = meta.single_end
        ? "echo '' | gzip > ${prefix}.fastp.fastq.gz"
        : "echo '' | gzip > ${prefix}_R1.fastp.fastq.gz; echo '' | gzip > ${prefix}_R2.fastp.fastq.gz"
    """
    ${touch_reads}
    touch "${prefix}.fastp.json" "${prefix}.fastp.html" "${prefix}.fastp.log"
    """
}
