// Build a genome-only STAR index (no splice junctions, tuned for intronless / kinetoplastid genomes)
// with automatic --genomeSAindexNbases and --genomeChrBinNbits sizing from the reference FASTA .fai.
process STAR_GENOMEGENERATE {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::star=2.7.11b bioconda::samtools=1.21 conda-forge::gawk=5.3.1"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/26/268b4c9c6cbf8fa6606c9b7fd4fafce18bf2c931d1a809a0ce51b105ec06c89d/data' :
        'community.wave.seqera.io/library/htslib_samtools_star_gawk:ae438e9a604351a4' }"

    input:
    tuple val(meta), path(fasta), path(fai)

    output:
    tuple val(meta), path("star"), emit: index
    tuple val("${task.process}"), val('star'), eval('STAR --version | sed "s/STAR_//"'), topic: versions, emit: versions_star

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    set -euo pipefail

    read -r SA_INDEX CHR_BIN_NBITS <<EOF_SIZING
\$(gawk -F'\\t' '
    \$2 + 0 > 0 { total += \$2 + 0; n++ }
    END {
        if (total <= 0 || n <= 0) { print "4 10"; exit }
        sa = int((log(total) / log(2)) / 2 - 1)
        if (sa < 4) sa = 4
        if (sa > 14) sa = 14
        avg = total / n
        if (avg < 1024) avg = 1024
        cb = int(log(avg) / log(2))
        if (cb < 10) cb = 10
        if (cb > 18) cb = 18
        print sa, cb
    }
' "${fai}")
EOF_SIZING

    mkdir -p star
    STAR \\
        --runMode genomeGenerate \\
        --runThreadN ${task.cpus} \\
        --genomeDir star \\
        --genomeFastaFiles "${fasta}" \\
        --genomeSAindexNbases "\$SA_INDEX" \\
        --genomeChrBinNbits "\$CHR_BIN_NBITS" \\
        ${args}

    # Record per-contig sequence digests (SN, LN, M5) for pre-built index provenance checks
    samtools dict "${fasta}" | awk -F'\\t' '
        \$1 == "@SQ" {
            sn = ""; ln = ""; m5 = ""
            for (i = 2; i <= NF; i++) {
                if (\$i ~ /^SN:/) sn = substr(\$i, 4)
                else if (\$i ~ /^LN:/) ln = substr(\$i, 4)
                else if (\$i ~ /^M5:/) m5 = tolower(substr(\$i, 4))
            }
            if (ln + 0 > 0) print sn "\\t" ln "\\t" m5
        }
    ' > star/reference_sequences.tsv
    """

    stub:
    """
    mkdir -p star
    touch star/Genome star/SA star/SAindex star/chrName.txt star/chrLength.txt star/chrStart.txt star/chrNameLength.txt star/genomeParameters.txt star/reference_sequences.tsv
    """
}
