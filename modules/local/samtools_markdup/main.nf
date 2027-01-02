// Multi-threaded C duplicate marking/removal using the pinned htslib/samtools 1.25 container.
// Streams unsorted query-grouped Bowtie2 lane BAM(s) through samtools cat (if multi-lane
// within a library), samtools fixmate -m (for paired-end), samtools sort -u, and
// samtools markdup --write-index in a single pass with zero intermediate BAM compression/disk writes.
// When a sample combines multiple distinct @RG LB libraries, each library is deduplicated
// independently and merged with samtools merge so distinct libraries never compete as duplicates.
process SAMTOOLS_MARKDUP {
    tag "${meta.id}"
    label 'process_high'

    conda "bioconda::samtools=1.25"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data' :
        'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bams, stageAs: 'in_bam/?/*')

    output:
    tuple val(meta), path("${prefix}.samtools_md.bam")     , emit: bam
    tuple val(meta), path("${prefix}.samtools_md.bam.bai") , emit: bai
    tuple val(meta), path("${prefix}.samtools_md.json")    , emit: metrics
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix         = task.ext.prefix ?: "${meta.id}"
    def args       = (task.ext.args ?: '').toString().trim()
    def args2      = (task.ext.args2 ?: '').toString().trim()
    def bam_list   = (bams instanceof List) ? bams : [ bams ]
    def bam_quoted = bam_list.collect { "'${it}'" }.join(' ')
    def is_se      = meta.single_end ? true : false
    // Bounded phase-aware thread partitioning across the samtools sort barrier:
    // Phase A (input -> sort): fixmate + sort run concurrently while markdup waits for EOF.
    // Phase B (sort merge -> markdup): fixmate has exited while sort drains into markdup.
    // Keeping (t_fm + t_sort) and (t_sort + t_md) <= max(0, total_cpus - 2) guarantees a hard
    // thread ceiling <= task.cpus even during a disk-spilling sort merge.
    def total_cpus = Math.max(1, task.cpus as int)
    def budget     = Math.max(0, total_cpus - 2)
    def t_fm       = 0
    def t_sort     = 0
    def t_md       = 0
    if (is_se) {
        t_sort = Math.min(8, (budget / 2).intValue())
        t_md   = Math.max(0, budget - t_sort)
    } else {
        t_fm   = Math.min(4, Math.max(0, (budget * 0.25).intValue()))
        t_sort = Math.min(8, Math.max(0, ((budget - t_fm) * 0.5).intValue()))
        t_md   = Math.max(0, budget - t_sort)
    }
    def t_merge    = Math.max(0, total_cpus - 1)
    // Allocate up to 45% of task memory across all active samtools sort threads (t_sort + 1)
    def avail_mb   = task.memory ? task.memory.mega : 8192
    def sort_mem   = Math.max(256, Math.min(2048, ((avail_mb * 0.45) / (t_sort + 1)).intValue()))
    def is_se_flag = is_se ? '1' : '0'
    """
    set -euo pipefail

    # Keep all intermediate per-library files in a task-local subdirectory so sample IDs
    # (such as 'lib_0') can never collide with temporary BAM/JSON/list names.
    TMP_LIB_DIR="tmp_libs"
    mkdir -p "\${TMP_LIB_DIR}"

    run_library_pipe() {
        local out_bam="\$1"
        local out_bai="\$2"
        local out_json="\$3"
        local out_fmt="\$4"
        local tmp_tag="\$5"
        shift 5
        local group_bams=( "\$@" )
        local md_args=( ${args} )
        local fmt_args=( \$out_fmt )
        local idx_args=()
        local target="\${out_bam}"
        if [ -n "\${out_bai}" ]; then
            idx_args=( --write-index )
            target="\${out_bam}##idx##\${out_bai}"
        fi

        if [ "\${#group_bams[@]}" -gt 1 ]; then
            {
                samtools view -H "\${group_bams[0]}"
                for b in "\${group_bams[@]}"; do
                    samtools view -H "\$b" | grep '^@RG' || true
                done
            } | awk '!seen[\$0]++' > "\${TMP_LIB_DIR}/merged_header_\${tmp_tag}.sam"

            if [ "${is_se_flag}" = "1" ]; then
                samtools cat -h "\${TMP_LIB_DIR}/merged_header_\${tmp_tag}.sam" "\${group_bams[@]}" \\
                    | samtools sort -u -@ ${t_sort} -m ${sort_mem}M -T "\${TMP_LIB_DIR}/sort_\${tmp_tag}" - \\
                    | samtools markdup "\${md_args[@]+"\${md_args[@]}"}" "\${fmt_args[@]+"\${fmt_args[@]}"}" --json -s -f "\${out_json}" -@ ${t_md} -T "\${TMP_LIB_DIR}/md_\${tmp_tag}" "\${idx_args[@]+"\${idx_args[@]}"}" - "\${target}"
            else
                samtools cat -h "\${TMP_LIB_DIR}/merged_header_\${tmp_tag}.sam" "\${group_bams[@]}" \\
                    | samtools fixmate -m -u -@ ${t_fm} - - \\
                    | samtools sort -u -@ ${t_sort} -m ${sort_mem}M -T "\${TMP_LIB_DIR}/sort_\${tmp_tag}" - \\
                    | samtools markdup "\${md_args[@]+"\${md_args[@]}"}" "\${fmt_args[@]+"\${fmt_args[@]}"}" --json -s -f "\${out_json}" -@ ${t_md} -T "\${TMP_LIB_DIR}/md_\${tmp_tag}" "\${idx_args[@]+"\${idx_args[@]}"}" - "\${target}"
            fi
            rm -f "\${TMP_LIB_DIR}/merged_header_\${tmp_tag}.sam"
        else
            if [ "${is_se_flag}" = "1" ]; then
                samtools sort -u -@ ${t_sort} -m ${sort_mem}M -T "\${TMP_LIB_DIR}/sort_\${tmp_tag}" "\${group_bams[0]}" \\
                    | samtools markdup "\${md_args[@]+"\${md_args[@]}"}" "\${fmt_args[@]+"\${fmt_args[@]}"}" --json -s -f "\${out_json}" -@ ${t_md} -T "\${TMP_LIB_DIR}/md_\${tmp_tag}" "\${idx_args[@]+"\${idx_args[@]}"}" - "\${target}"
            else
                samtools fixmate -m -u -@ ${t_fm} "\${group_bams[0]}" - \\
                    | samtools sort -u -@ ${t_sort} -m ${sort_mem}M -T "\${TMP_LIB_DIR}/sort_\${tmp_tag}" - \\
                    | samtools markdup "\${md_args[@]+"\${md_args[@]}"}" "\${fmt_args[@]+"\${fmt_args[@]}"}" --json -s -f "\${out_json}" -@ ${t_md} -T "\${TMP_LIB_DIR}/md_\${tmp_tag}" "\${idx_args[@]+"\${idx_args[@]}"}" - "\${target}"
            fi
        fi
    }

    ALL_BAMS=( ${bam_quoted} )

    # Group input lane BAMs by @RG LB tag while preserving lane order (Bash 3.2+ compatible).
    # Reject any pre-merged input BAM containing multiple distinct @RG LB libraries.
    lb_order=()
    for b in "\${ALL_BAMS[@]}"; do
        bam_lbs=\$(
            samtools view -H "\$b" \\
                | awk -F'\\t' '\$1 == "@RG" { for (i = 2; i <= NF; i++) if (\$i ~ /^LB:/) print substr(\$i, 4) }' \\
                | awk '!seen[\$0]++'
        )
        n_lb=\$(printf '%s\\n' "\$bam_lbs" | awk 'NF > 0 { n++ } END { print n + 0 }')
        if [ "\$n_lb" -gt 1 ]; then
            echo "ERROR: Input BAM '\$b' contains multiple @RG LB libraries (\$(printf '%s' "\$bam_lbs" | tr '\\n' ' ')); pass per-lane/per-library BAMs or use --markduplicates_tool picard." >&2
            exit 1
        fi
        lb="__DEFAULT__"
        if [ "\$n_lb" -eq 1 ]; then
            lb="\$bam_lbs"
        fi
        found_idx=""
        i=0
        for existing in "\${lb_order[@]+"\${lb_order[@]}"}"; do
            if [ "\$existing" = "\$lb" ]; then
                found_idx="\$i"
                break
            fi
            i=\$(( i + 1 ))
        done
        if [ -z "\$found_idx" ]; then
            found_idx="\${#lb_order[@]}"
            lb_order+=( "\$lb" )
            printf '%s\\n' "\$b" > "\${TMP_LIB_DIR}/lb_group_\${found_idx}.list"
        else
            printf '%s\\n' "\$b" >> "\${TMP_LIB_DIR}/lb_group_\${found_idx}.list"
        fi
    done

    if [ "\${#lb_order[@]}" -le 1 ]; then
        # Fast path: single library across all input lane(s) -> zero intermediate BAM writes
        run_library_pipe \\
            "${prefix}.samtools_md.bam" \\
            "${prefix}.samtools_md.bam.bai" \\
            "${prefix}.samtools_md.json" \\
            "${args2}" \\
            "single" \\
            "\${ALL_BAMS[@]}"
    else
        # Multi-library path: deduplicate each @RG LB library independently, then merge & aggregate JSON stats
        lib_bams=()
        lib_jsons=()
        idx=0
        while [ "\$idx" -lt "\${#lb_order[@]}" ]; do
            grp_bams=()
            while IFS= read -r line; do
                [ -n "\$line" ] && grp_bams+=( "\$line" )
            done < "\${TMP_LIB_DIR}/lb_group_\${idx}.list"
            lib_bam="\${TMP_LIB_DIR}/lib_\${idx}.samtools_md.bam"
            lib_json="\${TMP_LIB_DIR}/lib_\${idx}.samtools_md.json"
            run_library_pipe \\
                "\${lib_bam}" \\
                "" \\
                "\${lib_json}" \\
                "--output-fmt-option level=1" \\
                "lib\${idx}" \\
                "\${grp_bams[@]}"
            lib_bams+=( "\${lib_bam}" )
            lib_jsons+=( "\${lib_json}" )
            idx=\$(( idx + 1 ))
        done

        merge_fmt_args=( ${args2} )
        samtools merge --write-index -@ ${t_merge} "\${merge_fmt_args[@]+"\${merge_fmt_args[@]}"}" \\
            -o "${prefix}.samtools_md.bam##idx##${prefix}.samtools_md.bam.bai" \\
            "\${lib_bams[@]}"

        perl -e '
            use strict;
            use warnings;
            my @order;
            my %sums;
            my \$cmd = "";
            for my \$f (@ARGV) {
                open my \$fh, "<", \$f or die "Cannot open \$f: \$!";
                while (<\$fh>) {
                    if (/^\\s*"COMMAND"\\s*:\\s*"(.*)"\\s*,?\\s*\$/) {
                        \$cmd = \$1 if \$cmd eq "";
                    } elsif (/^\\s*"([^"]+)"\\s*:\\s*(-?\\d+)\\s*,?\\s*\$/) {
                        my (\$k, \$v) = (\$1, \$2);
                        push @order, \$k unless exists \$sums{\$k};
                        \$sums{\$k} += \$v;
                    }
                }
                close \$fh;
            }
            print "{\\n";
            print "    \\"COMMAND\\": \\"\$cmd (aggregated across " . scalar(@ARGV) . " libraries)\\",\\n";
            for my \$i (0 .. \$#order) {
                my \$k = \$order[\$i];
                my \$comma = (\$i < \$#order) ? "," : "";
                print "    \\"\$k\\": \$sums{\$k}\$comma\\n";
            }
            print "}\\n";
        ' "\${lib_jsons[@]}" > "${prefix}.samtools_md.json"
    fi
    rm -rf "\${TMP_LIB_DIR}"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.samtools_md.bam" "${prefix}.samtools_md.bam.bai"
    printf '{"COMMAND":"samtools markdup","READ":0,"WRITTEN":0,"DUPLICATE TOTAL":0}\\n' > "${prefix}.samtools_md.json"
    """
}
