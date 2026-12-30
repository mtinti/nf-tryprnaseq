process CHECK_MD5 {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::coreutils=9.5"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/coreutils:9.5' :
        'biocontainers/coreutils:9.5' }"

    input:
    tuple val(meta), path(reads), val(expected_md5s)

    output:
    tuple val(meta), path("*.md5.verified"), emit: verified
    tuple val("${task.process}"), val('coreutils'), eval("md5sum --version | sed -n '1s/.*) //p'"), topic: versions, emit: versions_coreutils

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def read_list = reads instanceof List ? reads : [reads]
    def md5_list  = expected_md5s instanceof List ? expected_md5s : [expected_md5s]
    def checks    = []
    read_list.eachWithIndex { f, idx ->
        def exp = (idx < md5_list.size() && md5_list[idx]) ? md5_list[idx].toString().trim().toLowerCase() : ""
        if (exp) {
            checks << """\
computed=\$(md5sum "${f}" | awk '{print tolower(\$1)}')
if [ "\$computed" != "${exp}" ]; then
    echo "ERROR: MD5 mismatch for ${f}: expected ${exp}, got \$computed" >&2
    exit 1
fi
printf '%s\\t%s\\tOK\\n' "${f}" "${exp}" >> "${prefix}.md5.verified"
"""
        } else {
            checks << """\
printf '%s\\tNONE\\tSKIPPED\\n' "${f}" >> "${prefix}.md5.verified"
"""
        }
    }
    def check_script = checks.join("\n")
    """
    : > "${prefix}.md5.verified"
    ${check_script}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.md5.verified"
    """
}
