process DOWNLOAD_FASTQ {
    tag "$meta.id"
    label 'process_low'

    conda "conda-forge::curl=8.11.1"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a9a7d146a9a0215c5386603fe7f0b3c347254854a447ed8dd4919a4b2eae2a88/data' :
        'community.wave.seqera.io/library/sra-tools_curl:c1e36977de327cd2' }"

    input:
    tuple val(meta), val(urls)
    val prefer_https_for_ena

    output:
    tuple val(meta), path("${prefix}*.fastq.gz"), emit: reads
    tuple val("${task.process}"), val('curl'), eval("curl --version | sed '1!d;s/curl //;s/ .*//'"), topic: versions, emit: versions_curl

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def rewrite_url = { String u ->
        if (prefer_https_for_ena && u.startsWith('ftp://ftp.sra.ebi.ac.uk/')) {
            return 'https://' + u.substring('ftp://'.length())
        }
        return u
    }
    def url_list = (urls instanceof List) ? urls : [ urls ]
    if (meta.single_end) {
        def u1 = rewrite_url(url_list[0].toString())
        """
        set -euo pipefail
        curl --fail --location --silent --show-error \\
            --connect-timeout 30 --retry 5 --retry-delay 5 \\
            -o "${prefix}.fastq.gz.part" \\
            "${u1}"
        test -s "${prefix}.fastq.gz.part"
        mv "${prefix}.fastq.gz.part" "${prefix}.fastq.gz"
        """
    } else {
        def u1 = rewrite_url(url_list[0].toString())
        def u2 = rewrite_url(url_list[1].toString())
        """
        set -euo pipefail
        curl --fail --location --silent --show-error \\
            --connect-timeout 30 --retry 5 --retry-delay 5 \\
            -o "${prefix}_R1.fastq.gz.part" \\
            "${u1}"
        test -s "${prefix}_R1.fastq.gz.part"
        mv "${prefix}_R1.fastq.gz.part" "${prefix}_R1.fastq.gz"

        curl --fail --location --silent --show-error \\
            --connect-timeout 30 --retry 5 --retry-delay 5 \\
            -o "${prefix}_R2.fastq.gz.part" \\
            "${u2}"
        test -s "${prefix}_R2.fastq.gz.part"
        mv "${prefix}_R2.fastq.gz.part" "${prefix}_R2.fastq.gz"
        """
    }

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end) {
        """
        touch "${prefix}.fastq.gz"
        """
    } else {
        """
        touch "${prefix}_R1.fastq.gz" "${prefix}_R2.fastq.gz"
        """
    }
}
