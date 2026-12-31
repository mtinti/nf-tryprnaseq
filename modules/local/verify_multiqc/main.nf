process VERIFY_MULTIQC {
    tag "multiqc_sources"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    path multiqc_data
    val  expected_manifest_rows
    val  has_custom_config

    output:
    path "expected_multiqc_sources.tsv" , emit: manifest
    path "multiqc_sources_verified.txt" , emit: report

    when:
    task.ext.when == null || task.ext.when

    script:
    def custom_flag = has_custom_config ? '--custom-config' : ''
    """
    cat > expected_multiqc_sources.tsv <<'ROWS'
${expected_manifest_rows.trim()}
ROWS
    check_multiqc_sources.py "${multiqc_data}" \\
        --expected-manifest expected_multiqc_sources.tsv \\
        ${custom_flag} \\
        > multiqc_sources_verified.txt
    """

    stub:
    """
    printf 'module\\tsection\\tlabel\\tsource\\trequired\\n' > expected_multiqc_sources.tsv
    echo "OK: stub" > multiqc_sources_verified.txt
    """
}
