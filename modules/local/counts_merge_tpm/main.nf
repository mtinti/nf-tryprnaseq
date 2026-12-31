process COUNTS_MERGE_TPM {
    tag "$prefix"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    val  prefix
    val  manifest_rows
    path count_files, stageAs: 'counts/*'
    path summary_files, stageAs: 'summaries/*'
    val  expected_samples
    val  fail_on_zero_counts
    val  min_assigned_fraction

    output:
    path "${prefix}_counts_matrix.tsv"       , emit: counts
    path "${prefix}_tpm_matrix.tsv"          , emit: tpm
    path "${prefix}_rpkm_matrix.tsv"         , emit: rpkm
    path "${prefix}_assignment_qc_mqc.tsv"   , emit: qc
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //g'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def fail_flag = fail_on_zero_counts ? '--fail-on-zero' : ''
    """
    cat > manifest.tsv <<'ROWS'
${manifest_rows.trim()}
ROWS
    merge_counts_tpm.py \\
        --prefix "${prefix}" \\
        --manifest manifest.tsv \\
        --counts-dir counts \\
        --summaries-dir summaries \\
        --expected-samples "${expected_samples}" \\
        --min-assigned-fraction ${min_assigned_fraction} \\
        ${fail_flag}
    """

    stub:
    """
    touch "${prefix}_counts_matrix.tsv"
    touch "${prefix}_tpm_matrix.tsv"
    touch "${prefix}_rpkm_matrix.tsv"
    touch "${prefix}_assignment_qc_mqc.tsv"
    """
}
