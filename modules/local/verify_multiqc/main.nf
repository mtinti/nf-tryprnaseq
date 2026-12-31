process VERIFY_MULTIQC {
    tag "multiqc_sources"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    path multiqc_data

    output:
    path "multiqc_sources_verified.txt", emit: report

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    check_multiqc_sources.py "${multiqc_data}" > multiqc_sources_verified.txt
    """

    stub:
    """
    echo "OK: stub" > multiqc_sources_verified.txt
    """
}
