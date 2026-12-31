// Safe wrapper around NCBI sra-tools fasterq-dump using the pinned nf-core container.
// Uses --split-files for paired-end accessions so half-spot SRA archives (where R1 and R2
// occupy separate spot ranges, e.g. READ_LEN [0,100] then [100,0]) split cleanly into
// _1/_2 mates instead of collapsing into a single orphan file. When mate read IDs differ
// between _1 and _2, streams pair-synchronized headers directly into pigz without extra
// uncompressed scratch copies.
process FASTERQDUMP_SAFE {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::sra-tools=3.2.1 conda-forge::pigz=2.8"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/89/890f3d79c515c63de69ebc6871157fc246ea5e72135f20e4ed5a1c77a6e0081f/data'
        : 'community.wave.seqera.io/library/sra-tools_pigz:dd7a0b6dd85ec25a' }"

    input:
    tuple val(meta), path(sra)
    path ncbi_settings
    path certificate

    output:
    tuple val(meta), path('*.fastq.gz'), emit: reads
    tuple val("${task.process}"), val('sratools'), eval("prefetch --version 2>&1 | grep -Eo '[0-9.]+'"), topic: versions, emit: versions_sratools
    tuple val("${task.process}"), val('pigz'), eval("pigz --version 2>&1 | sed 's/pigz //g'"), topic: versions, emit: versions_pigz

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    def args2      = task.ext.args2 ?: ''
    def prefix     = task.ext.prefix ?: "${meta.id}"
    def outfile    = "${prefix}.fastq"
    def split_flag = meta.single_end ? '' : '--split-files'
    def key_file   = ''
    if (certificate.toString().endsWith('.jwt')) {
        key_file += " --perm ${certificate}"
    } else if (certificate.toString().endsWith('.ngc')) {
        key_file += " --ngc ${certificate}"
    }

    if (meta.single_end) {
        """
        set -euo pipefail
        export NCBI_SETTINGS="\$PWD/${ncbi_settings}"
        mkdir -p fq_tmp

        fasterq-dump \\
            $args \\
            --threads $task.cpus \\
            --temp fq_tmp \\
            --outfile $outfile \\
            ${key_file} \\
            ./${sra}

        rm -rf fq_tmp
        test -s "$outfile"
        pigz $args2 --no-name --processes $task.cpus "$outfile"
        """
    } else {
        """
        set -euo pipefail
        export NCBI_SETTINGS="\$PWD/${ncbi_settings}"
        mkdir -p fq_tmp

        fasterq-dump \\
            $split_flag \\
            $args \\
            --threads $task.cpus \\
            --temp fq_tmp \\
            --outfile $outfile \\
            ${key_file} \\
            ./${sra}

        rm -rf fq_tmp
        rm -f "$outfile"

        r1="${prefix}_1.fastq"
        r2="${prefix}_2.fastq"
        if [ ! -s "\$r1" ] || [ ! -s "\$r2" ]; then
            echo "ERROR: Expected non-empty paired files '\$r1' and '\$r2' from fasterq-dump --split-files." >&2
            ls -la >&2
            exit 1
        fi

        # Compare first read QNAME (stripping leading @, trailing whitespace comment, and /1 or /2 suffix)
        id1=\$(head -n 1 "\$r1" | awk '{id=\$1; sub(/^@/, "", id); sub(/\\/[12]\$/, "", id); print id}')
        id2=\$(head -n 1 "\$r2" | awk '{id=\$1; sub(/^@/, "", id); sub(/\\/[12]\$/, "", id); print id}')

        if [ "\$id1" != "\$id2" ]; then
            echo "INFO: Half-spot SRA archive detected (R1 id='\$id1' != R2 id='\$id2'); normalizing paired read headers while compressing." >&2
            n1=\$(wc -l < "\$r1" | tr -d ' ')
            n2=\$(wc -l < "\$r2" | tr -d ' ')
            if [ "\$n1" -ne "\$n2" ]; then
                echo "ERROR: Unequal line counts between \$r1 (\$n1) and \$r2 (\$n2)." >&2
                exit 1
            fi
            awk '{print (NR%4==1) ? "@1_" ++i " READ/1" : \$0}' "\$r1" | pigz $args2 --no-name --processes $task.cpus >| "${prefix}_1.fastq.gz"
            rm -f "\$r1"
            awk '{print (NR%4==1) ? "@1_" ++i " READ/2" : \$0}' "\$r2" | pigz $args2 --no-name --processes $task.cpus >| "${prefix}_2.fastq.gz"
            rm -f "\$r2"
        else
            pigz $args2 --no-name --processes $task.cpus "\$r1" "\$r2"
        fi
        """
    }

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end) {
        """
        touch "${prefix}.fastq.gz"
        """
    } else {
        """
        touch "${prefix}_1.fastq.gz" "${prefix}_2.fastq.gz"
        """
    }
}
