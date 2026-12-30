process CRAM_ARCHIVE {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::samtools=1.22"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data' :
        'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("${prefix}.cram")          , emit: cram
    tuple val(meta), path("${prefix}.cram.crai")     , emit: crai
    tuple val(meta), path("${prefix}.cram.md5")      , emit: md5
    tuple val(meta), path("${prefix}.cram_check.tsv"), emit: report
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -euo pipefail

    # 1. Encode full BAM (mapped + unmapped reads) to CRAM + CRAI
    samtools view -@ ${task.cpus} -C -T "${fasta}" \\
        --write-index \\
        -o "${prefix}.cram##idx##${prefix}.cram.crai" \\
        "${bam}"

    # 2. Structural integrity check
    samtools quickcheck -v "${prefix}.cram"

    # 3. Record-level cryptographic checksum comparison (all reads in file order: count, flags, seq, name, qual, aux minus MD/NM, pos, mapq, cigar)
    ALL_FIELDS=(-P -C -O -c -b 0xfff -f 0 -F 0 -z all,cigarx -t '*,cF,MD,NM')
    samtools checksum -@ ${task.cpus} "\${ALL_FIELDS[@]}" -T -o bam_all.chk "${bam}"
    samtools checksum -@ ${task.cpus} "\${ALL_FIELDS[@]}" -T --input-fmt-option "reference=${fasta}" -o cram_all.chk "${prefix}.cram"

    bam_chk=\$(awk -F'\\t' '\$1=="all" && \$2=="all" {print \$3,\$4,\$5,\$6,\$7,\$8,\$9,\$10}' bam_all.chk)
    cram_chk=\$(awk -F'\\t' '\$1=="all" && \$2=="all" {print \$3,\$4,\$5,\$6,\$7,\$8,\$9,\$10}' cram_all.chk)
    if [ -z "\$bam_chk" ] || [ "\$bam_chk" != "\$cram_chk" ]; then
        echo "ERROR: CRAM checksum mismatch for ${meta.id}!" >&2
        echo "  BAM : \$bam_chk" >&2
        echo "  CRAM: \$cram_chk" >&2
        exit 1
    fi

    # 4. Flagstat exact comparison
    samtools flagstat -@ ${task.cpus} "${bam}" > bam.flagstat
    samtools flagstat -@ ${task.cpus} "${prefix}.cram" > cram.flagstat
    if ! diff -u bam.flagstat cram.flagstat >&2; then
        echo "ERROR: CRAM flagstat mismatch for ${meta.id}!" >&2
        exit 1
    fi

    # 5. Record stable MD5 checksums for CRAM & CRAI
    md5sum "${prefix}.cram" "${prefix}.cram.crai" > "${prefix}.cram.md5"

    # 6. Write verification report
    {
        printf 'check\\tstatus\\tdetail\\n'
        printf 'quickcheck\\tPASS\\t%s\\n' "${prefix}.cram"
        printf 'checksum\\tPASS\\t%s\\n' "\$cram_chk"
        printf 'flagstat\\tPASS\\texact match with BAM\\n'
        printf 'md5\\tPASS\\t%s\\n' "${prefix}.cram.md5"
    } > "${prefix}.cram_check.tsv"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.cram" "${prefix}.cram.crai" "${prefix}.cram.md5" "${prefix}.cram_check.tsv"
    """
}
