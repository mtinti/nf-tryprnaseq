// Fast UCSC bedGraphToBigWig converter using the pinned nf-core container.
process UCSC_BEDGRAPHTOBIGWIG {
    tag "$meta.id"
    label 'process_single'

    conda "bioconda::ucsc-bedgraphtobigwig=482"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/21/210205cab907384cc30cfb91fa1eb2d9458021e98debf6d23b90c33d9fb2eb4d/data' :
        'community.wave.seqera.io/library/ucsc-bedgraphtobigwig:482--2d280d39bedffa30' }"

    input:
    tuple val(meta), path(bedgraph), path(sizes)

    output:
    tuple val(meta), path("${prefix}.bigWig"), emit: bigwig
    tuple val("${task.process}"), val('ucsc-bedgraphtobigwig'), val('482'), topic: versions, emit: versions_ucsc

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -euo pipefail
    if LC_ALL=C sort -c -k1,1 -k2,2n "${bedgraph}" 2>/dev/null; then
        bedGraphToBigWig "${bedgraph}" "${sizes}" "${prefix}.bigWig"
    else
        LC_ALL=C sort -k1,1 -k2,2n -T . "${bedgraph}" > "${prefix}.sorted.bedGraph"
        bedGraphToBigWig "${prefix}.sorted.bedGraph" "${sizes}" "${prefix}.bigWig"
        rm -f "${prefix}.sorted.bedGraph"
    fi
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.bigWig"
    """
}
