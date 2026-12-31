process VERIFY_RUN_COMPLETENESS {
    tag "inventory"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    val  expected_samples
    val  expect_bam
    val  expect_cram
    val  expect_coverage
    path all_matrices, stageAs: 'all_mat/*'
    path uniq_matrices, stageAs: 'uniq_mat/*'
    path bam_files, stageAs: 'bam/*'
    path cram_files, stageAs: 'cram/*'
    path bw_all_files, stageAs: 'bw_all/*'
    path bw_uniq_files, stageAs: 'bw_uniq/*'

    output:
    path "run_inventory.tsv", emit: inventory
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //g'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def flags = []
    if (expect_bam)      flags << '--expect-bam'
    if (expect_cram)     flags << '--expect-cram'
    if (expect_coverage) flags << '--expect-coverage'
    def flag_str = flags.join(' ')
    """
    verify_run_completeness.py \\
        --expected-samples "${expected_samples}" \\
        ${flag_str} \\
        --output run_inventory.tsv
    """

    stub:
    """
    printf 'category\\tsample\\trelpath\\tbytes\\n' > run_inventory.tsv
    """
}
