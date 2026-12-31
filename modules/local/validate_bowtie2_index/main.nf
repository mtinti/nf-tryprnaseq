process VALIDATE_BOWTIE2_INDEX {
    tag "$meta.id"
    label 'process_single'

    conda "bioconda::bowtie2=2.5.4"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/70/7093a62c894ad3337cabda5efadce78a3ecdb5ba34cf8646743c6d43d8c4b77d/data' :
        'community.wave.seqera.io/library/bowtie2_htslib_samtools_pigz:e1c7af09e1513a6c' }"

    input:
    tuple val(meta), path(index)
    tuple val(meta2), path(fasta), path(fai)

    output:
    path "bowtie2_index_validation.txt", emit: report
    tuple val("${task.process}"), val('bowtie2'), eval("bowtie2 --version | sed '1!d;s/.* //'"), topic: versions, emit: versions_bowtie2

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    set -euo pipefail

    INDEX_BASE=\$(find -L "${index}" -maxdepth 1 \\( -name "*.rev.1.bt2" -o -name "*.rev.1.bt2l" \\) | head -n 1 | sed -E 's/\\.rev\\.1\\.bt2l?\$//')
    if [ -z "\$INDEX_BASE" ]; then
        echo "ERROR: No Bowtie2 index (*.rev.1.bt2 / *.rev.1.bt2l) found in '${index}'." >&2
        exit 1
    fi

    # Extract contig names & lengths from Bowtie2 index and compare to FASTA .fai
    bowtie2-inspect -s "\$INDEX_BASE" \\
        | awk -F'\\t' '\$1 ~ /^Sequence-[0-9]+\$/ { split(\$2, a, /[ \\t]/); if (\$3+0 > 0) print a[1] "\\t" \$3 }' \\
        > idx_seqs.tsv

    awk -F'\\t' '\$2+0 > 0 { print \$1 "\\t" \$2 }' "${fai}" > fai_seqs.tsv

    if [ ! -s idx_seqs.tsv ]; then
        echo "ERROR: bowtie2-inspect returned no sequences for '\$INDEX_BASE'." >&2
        exit 1
    fi

    if ! cmp -s idx_seqs.tsv fai_seqs.tsv; then
        echo "ERROR: Pre-built --bowtie2_index '\$INDEX_BASE' does not match reference FASTA '${fasta}'." >&2
        echo "--- diff (index vs FASTA .fai) ---" >&2
        diff -u idx_seqs.tsv fai_seqs.tsv | head -n 40 >&2 || true
        exit 1
    fi

    N_SEQS=\$(wc -l < idx_seqs.tsv | tr -d ' ')
    printf 'status\\tPASS\\nindex\\t%s\\nfasta\\t%s\\nsequences\\t%s\\n' "\$INDEX_BASE" "${fasta}" "\$N_SEQS" > bowtie2_index_validation.txt
    """

    stub:
    """
    touch bowtie2_index_validation.txt
    """
}
