// Validate a pre-built --star_index directory against the reference FASTA .fai before alignment.
process VALIDATE_STAR_INDEX {
    tag "$meta.id"
    label 'process_single'

    conda "bioconda::star=2.7.11b bioconda::samtools=1.21 conda-forge::gawk=5.3.1"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/26/268b4c9c6cbf8fa6606c9b7fd4fafce18bf2c931d1a809a0ce51b105ec06c89d/data' :
        'community.wave.seqera.io/library/htslib_samtools_star_gawk:ae438e9a604351a4' }"

    input:
    tuple val(meta), path(index)
    tuple val(meta2), path(fasta), path(fai)

    output:
    path "star_index_validation.txt", emit: report
    tuple val("${task.process}"), val('star'), eval('STAR --version | sed "s/STAR_//"'), topic: versions, emit: versions_star

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    set -euo pipefail

    for req in Genome SA SAindex chrName.txt chrLength.txt chrNameLength.txt genomeParameters.txt; do
        if [ ! -s "${index}/\$req" ]; then
            echo "ERROR: Pre-built --star_index '${index}' is missing required non-empty file '\$req'." >&2
            exit 1
        fi
    done

    awk -F'\\t' '\$2+0 > 0 { print \$1 "\\t" \$2 }' "${index}/chrNameLength.txt" > idx_seqs.tsv
    awk -F'\\t' '\$2+0 > 0 { print \$1 "\\t" \$2 }' "${fai}" > fai_seqs.tsv

    if [ ! -s idx_seqs.tsv ]; then
        echo "ERROR: STAR index '${index}/chrNameLength.txt' contains no positive-length contigs." >&2
        exit 1
    fi

    if ! cmp -s idx_seqs.tsv fai_seqs.tsv; then
        echo "ERROR: Pre-built --star_index '${index}' does not match reference FASTA '${fasta}'." >&2
        echo "--- diff (STAR chrNameLength.txt vs FASTA .fai) ---" >&2
        diff -u idx_seqs.tsv fai_seqs.tsv | head -n 40 >&2 || true
        exit 1
    fi

    N_SEQS=\$(wc -l < idx_seqs.tsv | tr -d ' ')
    IDX_VER=\$(awk '\$1 == "versionGenome" { print \$2; exit }' "${index}/genomeParameters.txt" || echo "unknown")
    STAR_VER=\$(STAR --version | sed 's/STAR_//')
    printf 'status\\tPASS\\nindex\\t%s\\nfasta\\t%s\\nsequences\\t%s\\nindex_version\\t%s\\nstar_version\\t%s\\n' \\
        "${index}" "${fasta}" "\$N_SEQS" "\$IDX_VER" "\$STAR_VER" > star_index_validation.txt
    """

    stub:
    """
    touch star_index_validation.txt
    """
}
