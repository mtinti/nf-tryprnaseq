// Safe wrapper around subread featureCounts using the pinned nf-core container.
// If a paired-end library has 0 reads remaining after trimming (e.g. adapter-only or
// empty input), featureCounts -p exits with "No paired-end reads were detected".
// In that specific case only, we retry without paired-end flags so featureCounts emits
// a complete zero-count table + summary for every annotated feature and the cohort proceeds.
process FEATURECOUNTS_SAFE {
    tag "${meta.id}"
    label 'process_medium'

    conda "bioconda::subread=2.1.1"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/49/49d1257914d0c2c6bbf05d04b8bad37f23c20369a269033d9973fca590da89ca/data' :
        'community.wave.seqera.io/library/subread:2.1.1--c888fa34748dca4c' }"

    input:
    tuple val(meta), path(bams), path(annotation)

    output:
    tuple val(meta), path("*featureCounts.tsv")        , emit: counts
    tuple val(meta), path("*featureCounts.tsv.summary"), emit: summary
    tuple val("${task.process}"), val('subread'), eval("featureCounts -v 2>&1 | sed 's/featureCounts v//'"), emit: versions_subread, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args          = task.ext.args ?: ''
    def prefix        = task.ext.prefix ?: "${meta.id}"
    def paired_end    = meta.single_end ? '' : '-p'
    def is_paired_str = meta.single_end ? 'false' : 'true'
    def fallback_args = args.tokenize().findAll { it != '-B' && it != '--countReadPairs' && it != '-p' }.join(' ')

    def strandedness = 0
    if (meta.strandedness == 'forward') {
        strandedness = 1
    } else if (meta.strandedness == 'reverse') {
        strandedness = 2
    }
    """
    set -euo pipefail

    set +e
    featureCounts \\
        ${args} \\
        ${paired_end} \\
        -T ${task.cpus} \\
        -a ${annotation} \\
        -s ${strandedness} \\
        -o ${prefix}.featureCounts.tsv \\
        ${bams.join(' ')} \\
        2> fc.err
    rc=\$?
    set -e
    cat fc.err >&2

    if [ "\$rc" -ne 0 ]; then
        if [ "${is_paired_str}" = "true" ] && grep -q 'No paired-end reads were detected' fc.err; then
            echo "INFO: Paired-end BAM has 0 paired reads (e.g. empty after trimming); re-running featureCounts without -p/--countReadPairs to emit zero counts." >&2
            featureCounts \\
                ${fallback_args} \\
                -T ${task.cpus} \\
                -a ${annotation} \\
                -s ${strandedness} \\
                -o ${prefix}.featureCounts.tsv \\
                ${bams.join(' ')}
        else
            exit "\$rc"
        fi
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.featureCounts.tsv
    touch ${prefix}.featureCounts.tsv.summary
    """
}
