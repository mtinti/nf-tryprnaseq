// Validate a pre-built --star_index directory against the reference FASTA before alignment:
// verifies required index files, exact contig names/order/lengths, optional provenance
// reference_sequences.tsv (SN/LN/M5), AND exact base-for-base sequence identity between
// the STAR Genome binary buffer and the supplied reference FASTA (works for both pipeline-
// generated and external pre-built STAR indexes).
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

    for req in Genome SA SAindex chrName.txt chrLength.txt chrStart.txt chrNameLength.txt genomeParameters.txt; do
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
        echo "ERROR: Pre-built --star_index '${index}' contig names/lengths do not match reference FASTA '${fasta}'." >&2
        echo "--- diff (STAR chrNameLength.txt vs FASTA .fai) ---" >&2
        diff -u idx_seqs.tsv fai_seqs.tsv | head -n 40 >&2 || true
        exit 1
    fi

    SEQ_CHECK_MODE="Genome_binary_exact"

    # 1) If provenance manifest reference_sequences.tsv is present, verify exact samtools dict M5 digests
    if [ -s "${index}/reference_sequences.tsv" ]; then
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
        ' > fasta_dict_seqs.tsv
        if ! cmp -s "${index}/reference_sequences.tsv" fasta_dict_seqs.tsv; then
            echo "ERROR: Pre-built --star_index '${index}/reference_sequences.tsv' sequence digests do not match reference FASTA '${fasta}'." >&2
            diff -u "${index}/reference_sequences.tsv" fasta_dict_seqs.tsv | head -n 40 >&2 || true
            exit 1
        fi
        SEQ_CHECK_MODE="Genome_binary_exact+reference_sequences.tsv"
    fi

    # 2) Always verify exact base-for-base sequence identity inside STAR's Genome binary against FASTA
    #    using pure perl-base (O(1) RAM, no external modules; catches same-length sequence mismatches
    #    even on external pre-built indexes with no provenance manifest).
    perl -e '
        use strict;
        use warnings;
        my (\$idx_dir, \$fasta_path) = @ARGV;

        open my \$fh_n, "<", "\$idx_dir/chrName.txt"   or die "Cannot open chrName.txt: \$!\\n";
        open my \$fh_l, "<", "\$idx_dir/chrLength.txt" or die "Cannot open chrLength.txt: \$!\\n";
        open my \$fh_s, "<", "\$idx_dir/chrStart.txt"  or die "Cannot open chrStart.txt: \$!\\n";
        my @names   = map { chomp; \$_ } <\$fh_n>;
        my @lengths = map { chomp; int(\$_) } <\$fh_l>;
        my @starts  = map { chomp; int(\$_) } <\$fh_s>;
        close \$fh_n; close \$fh_l; close \$fh_s;
        die "ERROR: Mismatched chrName/chrLength/chrStart counts in STAR index\\n"
            unless scalar(@names) == scalar(@lengths) && scalar(@starts) >= scalar(@names);

        my @idx_contigs;
        for my \$i (0 .. \$#names) {
            next if \$lengths[\$i] <= 0;
            push @idx_contigs, [\$names[\$i], \$starts[\$i], \$lengths[\$i]];
        }

        open my \$fh_g, "<:raw", "\$idx_dir/Genome" or die "Cannot open Genome binary: \$!\\n";
        my \$gsize = -s \$fh_g;
        open my \$fh_f, "<", \$fasta_path or die "Cannot open FASTA \$fasta_path: \$!\\n";

        my \$ci = -1;
        my (\$exp_name, \$exp_start, \$exp_len, \$pos) = ("", 0, 0, 0);
        my \$in_contig = 0;

        my \$finish_contig = sub {
            return unless \$in_contig;
            if (\$pos != \$exp_len) {
                die "ERROR: STAR index sequence length mismatch on contig [\$exp_name] (FASTA=\$pos vs index=\$exp_len)\\n";
            }
            \$in_contig = 0;
        };

        while (my \$line = <\$fh_f>) {
            \$line =~ s/[\\r\\n]+\\z//;
            if (\$line =~ /^>(\\S+)/) {
                my \$fa_name = \$1;
                \$finish_contig->();
                # Peek ahead: defer advancing index pointer until first non-empty sequence base
                \$in_contig = 0;
                \$exp_name  = \$fa_name;
                \$pos       = 0;
            } elsif (length(\$line)) {
                \$line =~ s/\\s+//g;
                next unless length(\$line);
                if (!\$in_contig) {
                    \$ci++;
                    die "ERROR: FASTA has more non-empty contigs than STAR index (extra: [\$exp_name])\\n"
                        if \$ci > \$#idx_contigs;
                    my (\$in_name, \$in_start, \$in_len) = @{\$idx_contigs[\$ci]};
                    die "ERROR: Contig order/name mismatch (FASTA=[\$exp_name] vs index=[\$in_name])\\n"
                        if \$exp_name ne \$in_name;
                    die "ERROR: STAR Genome binary truncated for contig [\$in_name]\\n"
                        if \$in_start + \$in_len > \$gsize;
                    seek(\$fh_g, \$in_start, 0) or die "Seek failed on Genome: \$!\\n";
                    \$exp_start = \$in_start;
                    \$exp_len   = \$in_len;
                    \$pos       = 0;
                    \$in_contig = 1;
                }
                \$line = uc(\$line);
                \$line =~ s/[^ACGT]/N/g;
                my \$n = length(\$line);
                die "ERROR: STAR index sequence length exceeded on contig [\$exp_name] (FASTA>" . (\$pos + \$n) . " vs index=\$exp_len)\\n"
                    if \$pos + \$n > \$exp_len;
                my \$nread = read(\$fh_g, my \$buf, \$n);
                die "ERROR: Short read on STAR Genome binary for contig [\$exp_name]\\n"
                    unless defined(\$nread) && \$nread == \$n;
                die "ERROR: Unexpected non-base byte in STAR Genome binary for contig [\$exp_name]\\n"
                    if \$buf =~ /[^\\x00-\\x04]/;
                \$buf =~ tr/\\x00\\x01\\x02\\x03\\x04/ACGTN/;
                if (\$buf ne \$line) {
                    die "ERROR: STAR index sequence mismatch on contig [\$exp_name] near base " . (\$pos + 1) . "\\n";
                }
                \$pos += \$n;
            }
        }
        \$finish_contig->();
        close \$fh_f;
        close \$fh_g;

        if (\$ci != \$#idx_contigs) {
            die "ERROR: STAR index has " . scalar(@idx_contigs) . " contigs but FASTA matched only " . (\$ci + 1) . "\\n";
        }
    ' "${index}" "${fasta}"

    N_SEQS=\$(wc -l < idx_seqs.tsv | tr -d ' ')
    IDX_VER=\$(awk '\$1 == "versionGenome" { print \$2; exit }' "${index}/genomeParameters.txt" || echo "unknown")
    STAR_VER=\$(STAR --version | sed 's/STAR_//')
    printf 'status\\tPASS\\nindex\\t%s\\nfasta\\t%s\\nsequences\\t%s\\nsequence_verification\\t%s\\nindex_version\\t%s\\nstar_version\\t%s\\n' \\
        "${index}" "${fasta}" "\$N_SEQS" "\$SEQ_CHECK_MODE" "\$IDX_VER" "\$STAR_VER" > star_index_validation.txt
    """

    stub:
    """
    touch star_index_validation.txt
    """
}
