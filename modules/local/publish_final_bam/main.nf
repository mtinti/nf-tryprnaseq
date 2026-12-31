process PUBLISH_FINAL_BAM {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::coreutils=9.5"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/coreutils:9.5' :
        'biocontainers/coreutils:9.5' }"

    input:
    tuple val(meta), path(bam, stageAs: "staged_in/source.bam"), path(bai, stageAs: "staged_in/source.bam.bai")

    output:
    tuple val(meta), path("${prefix}.bam"), path("${prefix}.bam.bai"), emit: bam_bai
    tuple val("${task.process}"), val('coreutils'), eval("cp --version | sed -n '1s/.*) //p'"), topic: versions, emit: versions_coreutils

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    cp -L staged_in/source.bam "${prefix}.bam"
    cp -L staged_in/source.bam.bai "${prefix}.bam.bai"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.bam" "${prefix}.bam.bai"
    """
}
