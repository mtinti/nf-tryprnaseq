// Fast multi-threaded C/Nim coverage track generator using the pinned nf-core
// htslib_mosdepth_gzip container. Runs mosdepth for both all-reads (MAPQ >= 0)
// and uniquely-mapped reads (MAPQ >= unique_mapq) concurrently, scales both tracks
// on the same sample-level normalization denominator (so unique <= all everywhere),
// merges consecutive equal-value bins (including 0 runs so basesCovered == genome
// length), and emits compact bedGraph tracks ready for UCSC bedGraphToBigWig.
process MOSDEPTH_COVERAGE {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::mosdepth=0.3.10"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a3/a3dc5ea2ce788c24079d24d1721ed28086874152c43b5e7dde3f638dcf64336a/data' :
        'community.wave.seqera.io/library/htslib_mosdepth_gzip:4108dd38be84e40a' }"

    input:
    tuple val(meta), path(bam), path(bai)
    path(fasta_fai)
    val(unique_mapq)
    val(bin_size)
    val(normalize)
    val(ignore_duplicates)

    output:
    tuple val(meta), path("${prefix}_all.bedGraph"),    path("${prefix}.chrom.sizes"), emit: bedgraph_all
    tuple val(meta), path("${prefix}_unique.bedGraph"), path("${prefix}.chrom.sizes"), emit: bedgraph_unique
    tuple val("${task.process}"), val('mosdepth'), eval('mosdepth --version 2>&1 | sed "s/.* //"'), topic: versions, emit: versions_mosdepth

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix           = task.ext.prefix ?: "${meta.id}"
    def exclude_flag = ignore_duplicates ? 1028 : 4
    def t_each       = Math.max(1, Math.min(4, (task.cpus / 2).intValue()))
    def norm_mode    = (normalize ?: 'RPKM').toString()
    """
    set -euo pipefail

    awk -F'\\t' '\$2 + 0 > 0 { print \$1 "\\t" \$2 }' "${fasta_fai}" | LC_ALL=C sort -k1,1 > "${prefix}.chrom.sizes"
    if [ ! -s "${prefix}.chrom.sizes" ]; then
        echo "ERROR: FASTA index contains no positive-length contigs." >&2
        exit 1
    fi

    # Run all-reads and MAPQ-filtered mosdepth passes concurrently; damaged/corrupt BAMs fail loudly.
    mosdepth \\
        --threads ${t_each} \\
        --by ${bin_size} \\
        --no-per-base \\
        --fast-mode \\
        -Q 0 \\
        -F ${exclude_flag} \\
        all_cov "${bam}" &
    pid_all=\$!

    mosdepth \\
        --threads ${t_each} \\
        --by ${bin_size} \\
        --no-per-base \\
        --fast-mode \\
        -Q ${unique_mapq} \\
        -F ${exclude_flag} \\
        uniq_cov "${bam}" &
    pid_uniq=\$!

    wait "\$pid_all"
    wait "\$pid_uniq"

    # Compute sample-level scale factor from all_cov so all and unique share the exact same scale (unique <= all).
    scale=\$(gzip -dc all_cov.regions.bed.gz | awk -F'\\t' -v mode="${norm_mode}" -v bsz="${bin_size}" '
        {
            d = \$4 + 0.0
            if (d > 0) {
                sum_bases += d * ((\$3 + 0) - (\$2 + 0))
                sum_depth += d
            }
        }
        END {
            if (mode == "None") {
                printf "%.12g\\n", 1.0
            } else if (mode == "BPM") {
                printf "%.12g\\n", (sum_depth > 0 ? 1e6 / sum_depth : 0.0)
            } else if (mode == "CPM") {
                printf "%.12g\\n", (sum_bases > 0 ? (bsz * 1e6) / sum_bases : 0.0)
            } else {
                # RPKM: exact per-base dimensional RPKM = depth * 1e9 / total_aligned_bases
                printf "%.12g\\n", (sum_bases > 0 ? 1e9 / sum_bases : 0.0)
            }
        }
    ')

    bed_to_bedgraph() {
        local in_gz="\$1"
        local out_bg="\$2"
        gzip -dc "\$in_gz" | awk -F'\\t' -v sc="\$scale" -v sizes="${prefix}.chrom.sizes" '
            BEGIN {
                OFS = "\\t"
                n_ord = 0
                while ((getline line < sizes) > 0) {
                    split(line, a, "\\t")
                    if (a[1] != "" && a[2] + 0 > 0) {
                        clen[a[1]] = a[2] + 0
                        ord[++n_ord] = a[1]
                    }
                }
                close(sizes)
                has_cur = 0
                n_out = 0
            }
            function fmt(v,    s) {
                if (v <= 0) return "0"
                s = sprintf("%.6f", v)
                sub(/0+\$/, "", s)
                sub(/\\.\$/, "", s)
                return (s == "" || s == "-0") ? "0" : s
            }
            {
                c = \$1
                if (!(c in clen)) next
                s = \$2 + 0
                e = \$3 + 0
                if (e > clen[c]) e = clen[c]
                if (e <= s) next
                v = fmt((\$4 + 0.0) * sc)
                if (has_cur && c == cur_c && s == cur_e && v == cur_v) {
                    cur_e = e
                } else {
                    if (has_cur) {
                        print cur_c, cur_s, cur_e, cur_v
                        n_out++
                    }
                    cur_c = c; cur_s = s; cur_e = e; cur_v = v
                    has_cur = 1
                }
            }
            END {
                if (has_cur) {
                    print cur_c, cur_s, cur_e, cur_v
                    n_out++
                }
                if (n_out == 0) {
                    for (i = 1; i <= n_ord; i++) {
                        c = ord[i]
                        print c, 0, clen[c], "0"
                    }
                }
            }
        ' | LC_ALL=C sort -k1,1 -k2,2n -T . > "\$out_bg"
    }

    bed_to_bedgraph all_cov.regions.bed.gz "${prefix}_all.bedGraph" &
    pid_bg1=\$!
    bed_to_bedgraph uniq_cov.regions.bed.gz "${prefix}_unique.bedGraph" &
    pid_bg2=\$!
    wait "\$pid_bg1"
    wait "\$pid_bg2"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}_all.bedGraph" "${prefix}_unique.bedGraph" "${prefix}.chrom.sizes"
    """
}
