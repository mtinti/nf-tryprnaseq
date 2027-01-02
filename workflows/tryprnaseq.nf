/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { GUNZIP as GUNZIP_FASTA                           } from '../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_ANNOTATION                      } from '../modules/nf-core/gunzip/main'
include { DOWNLOAD_FASTQ                                   } from '../modules/local/download_fastq/main'
include { SRATOOLS_PREFETCH                                } from '../modules/nf-core/sratools/prefetch/main'
include { FASTERQDUMP_SAFE as SRATOOLS_FASTERQDUMP         } from '../modules/local/fasterqdump_safe/main'
include { CHECK_MD5                                        } from '../modules/local/check_md5/main'
include { GFFREAD                                          } from '../modules/nf-core/gffread/main'
include { VALIDATE_GTF                                     } from '../modules/local/validate_gtf/main'
include { VALIDATE_BOWTIE2_INDEX                           } from '../modules/local/validate_bowtie2_index/main'
include { VALIDATE_STAR_INDEX                              } from '../modules/local/validate_star_index/main'
include { SAMTOOLS_FAIDX                                   } from '../modules/nf-core/samtools/faidx/main'
include { BOWTIE2_BUILD                                    } from '../modules/nf-core/bowtie2/build/main'
include { STAR_GENOMEGENERATE                              } from '../modules/local/star_genomegenerate/main'
include { FASTP                                            } from '../modules/nf-core/fastp/main'
include { FASTP_COMPAT                                     } from '../modules/local/fastp_compat/main'
include { BOWTIE2_ALIGN                                    } from '../modules/nf-core/bowtie2/align/main'
include { STAR_ALIGN                                       } from '../modules/local/star_align/main'
include { NANOPLOT                                         } from '../modules/nf-core/nanoplot/main'
include { MINIMAP2_ALIGN                                   } from '../modules/nf-core/minimap2/align/main'
include { SAMTOOLS_MERGE                                   } from '../modules/nf-core/samtools/merge/main'
include { PICARD_MARKDUPLICATES                            } from '../modules/nf-core/picard/markduplicates/main'
include { SAMTOOLS_MARKDUP                                 } from '../modules/local/samtools_markdup/main'
include { SAMTOOLS_INDEX                                   } from '../modules/nf-core/samtools/index/main'
include { PUBLISH_FINAL_BAM                                } from '../modules/local/publish_final_bam/main'
include { CRAM_ARCHIVE                                     } from '../modules/local/cram_archive/main'
include { SAMTOOLS_FLAGSTAT                                } from '../modules/nf-core/samtools/flagstat/main'
include { SAMTOOLS_IDXSTATS                                } from '../modules/nf-core/samtools/idxstats/main'
include { SAMTOOLS_STATS                                   } from '../modules/nf-core/samtools/stats/main'
include { FEATURECOUNTS_SAFE as FEATURECOUNTS_ALL          } from '../modules/local/featurecounts_safe/main'
include { FEATURECOUNTS_SAFE as FEATURECOUNTS_UNIQUE       } from '../modules/local/featurecounts_safe/main'
include { COUNTS_MERGE_TPM as COUNTS_MERGE_TPM_ALL         } from '../modules/local/counts_merge_tpm/main'
include { COUNTS_MERGE_TPM as COUNTS_MERGE_TPM_UNIQUE      } from '../modules/local/counts_merge_tpm/main'
include { BAMCOVERAGE_SAFE as BAMCOVERAGE_ALL              } from '../modules/local/bamcoverage_safe/main'
include { BAMCOVERAGE_SAFE as BAMCOVERAGE_UNIQUE           } from '../modules/local/bamcoverage_safe/main'
include { MOSDEPTH_COVERAGE                                } from '../modules/local/mosdepth_coverage/main'
include { UCSC_BEDGRAPHTOBIGWIG as UCSC_BEDGRAPHTOBIGWIG_ALL    } from '../modules/local/ucsc_bedgraphtobigwig/main'
include { UCSC_BEDGRAPHTOBIGWIG as UCSC_BEDGRAPHTOBIGWIG_UNIQUE } from '../modules/local/ucsc_bedgraphtobigwig/main'
include { VERIFY_RUN_COMPLETENESS                          } from '../modules/local/verify_run_completeness/main'
include { MULTIQC                                          } from '../modules/nf-core/multiqc/main'
include { VERIFY_MULTIQC                                   } from '../modules/local/verify_multiqc/main'
include { paramsSummaryMap                                 } from 'plugin/nf-schema'
include { paramsSummaryMultiqc                             } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML                           } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText                           } from '../subworkflows/local/utils_nfcore_tryprnaseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow TRYPRNASEQ {

    take:
    ch_samplesheet // channel: [ val(meta), local_files_or_urls_or_sra_accession ]

    main:

    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()

    // Expected unique sample IDs derived once from the validated samplesheet
    ch_expected_samples_csv = ch_samplesheet
        .map { meta, _payload -> meta.sample_id.toString() }
        .unique()
        .toList()
        .map { it.sort().join(',') }

    //
    // 1. Reference genome & annotation preparation (reusable value channels; supports plain & .gz)
    //
    def fasta_raw = file(params.fasta, checkIfExists: true)
    if (fasta_raw.name.endsWith('.gz')) {
        GUNZIP_FASTA ( Channel.value([ [ id: fasta_raw.baseName ], fasta_raw ]) )
        ch_fasta = GUNZIP_FASTA.out.gunzip.first()
    } else {
        ch_fasta = Channel.value([ [ id: fasta_raw.baseName ], fasta_raw ])
    }
    ch_fasta_only = ch_fasta.map { _meta, fasta -> fasta }

    SAMTOOLS_FAIDX (
        ch_fasta.map { meta, fasta -> [ meta, fasta, [] ] },
        false
    )
    ch_fai_only      = SAMTOOLS_FAIDX.out.fai.map { _meta, fai -> fai }.first()
    ch_fasta_fai     = ch_fasta.combine(ch_fai_only).first()
    ch_fasta_fai_gzi = ch_fasta_fai.map { meta, fasta, fai -> [ meta, fasta, fai, [] ] }.first()

    if (params.gtf) {
        def gtf_raw = file(params.gtf, checkIfExists: true)
        if (gtf_raw.name.endsWith('.gz')) {
            GUNZIP_ANNOTATION ( Channel.value([ [ id: gtf_raw.baseName ], gtf_raw ]) )
            ch_gtf_raw = GUNZIP_ANNOTATION.out.gunzip.map { _meta, gtf -> gtf }.first()
        } else {
            ch_gtf_raw = Channel.value(gtf_raw)
        }
    } else {
        def gff_raw = file(params.gff, checkIfExists: true)
        GFFREAD (
            Channel.value([ [ id: gff_raw.baseName ], gff_raw ]),
            ch_fasta_only
        )
        ch_gtf_raw = GFFREAD.out.gtf.map { _meta, gtf -> gtf }.first()
    }

    // Fail-fast annotation check before trimming/alignment starts
    VALIDATE_GTF (
        ch_gtf_raw,
        params.feature_type,
        params.attribute_type
    )
    ch_gtf_ready = VALIDATE_GTF.out.report.first()
    ch_gtf       = ch_gtf_raw.combine(ch_gtf_ready).map { gtf, _ok -> gtf }.first()

    //
    // 2. Input acquisition: SRA download vs throttled ENA/HTTP/FTP download vs local files + optional MD5
    //
    ch_samplesheet
        .branch { meta, payload ->
            sra    : meta.is_sra
            remote : meta.is_remote
            local  : true
        }
        .set { ch_input_branched }

    ch_ncbi_settings = file("${projectDir}/assets/ncbi_user_settings.mkfg", checkIfExists: true)

    SRATOOLS_PREFETCH (
        ch_input_branched.sra,
        ch_ncbi_settings,
        []
    )

    SRATOOLS_FASTERQDUMP (
        SRATOOLS_PREFETCH.out.sra,
        ch_ncbi_settings,
        []
    )

    ch_sra_reads = SRATOOLS_FASTERQDUMP.out.reads
        .map { meta, reads ->
            def sorted_reads = (reads instanceof List) ? reads.sort { it.name } : [ reads ]
            def expected_n   = (meta.read_type == 'paired') ? 2 : 1
            if (sorted_reads.size() != expected_n) {
                error(
                    "SRA layout mismatch for sample '${meta.id}': declared read_type='${meta.read_type}' " +
                    "(expected ${expected_n} FASTQ file(s)), but fasterq-dump returned ${sorted_reads.size()} file(s): " +
                    "${sorted_reads.collect { it.name }}"
                )
            }
            [ meta, sorted_reads ]
        }

    DOWNLOAD_FASTQ (
        ch_input_branched.remote
    )

    ch_downloaded_reads = DOWNLOAD_FASTQ.out.reads
        .map { meta, reads ->
            def sorted_reads = (reads instanceof List) ? reads.sort { it.name } : [ reads ]
            [ meta, sorted_reads ]
        }

    // DOWNLOAD_FASTQ verifies remote transfers inline (self-healing once on corrupt downloads),
    // while CHECK_MD5 serves as the single authoritative verification gate & receipt publisher
    // for all checksummed reads (local and remote) so cached downloads modified on -resume
    // are always re-validated before trimming.
    ch_input_branched.local
        .mix(ch_downloaded_reads)
        .branch { meta, reads ->
            has_md5 : meta.md5_1 || meta.md5_2
            no_md5  : true
        }
        .set { ch_md5_branched }

    CHECK_MD5 (
        ch_md5_branched.has_md5.map { meta, reads ->
            def md5s = meta.single_end ? [ meta.md5_1 ?: '' ] : [ meta.md5_1 ?: '', meta.md5_2 ?: '' ]
            [ meta, reads, md5s ]
        }
    )

    ch_verified_reads = ch_md5_branched.has_md5
        .join(CHECK_MD5.out.verified, failOnDuplicate: true, failOnMismatch: true)
        .map { meta, reads, _verified -> [ meta, reads ] }

    ch_reads = ch_verified_reads
        .mix(ch_md5_branched.no_md5)
        .mix(ch_sra_reads)

    //
    // 3. Read QC/trimming & genome alignment (gated on VALIDATE_GTF so bad GTF fails fast)
    //
    ch_reads
        .combine(ch_gtf_ready)
        .map { meta, reads, _ok -> [ meta, reads ] }
        .branch { meta, reads ->
            nanopore : meta.read_type == 'nanopore'
            illumina : true
        }
        .set { ch_reads_by_tech }

    // Build or validate short-read aligner index ONLY when Illumina samples are present
    ch_has_illumina = ch_samplesheet
        .filter { meta, _payload -> meta.read_type != 'nanopore' }
        .count()
        .filter { it > 0 }

    if (params.aligner == 'star') {
        if (params.star_index) {
            ch_star_index_raw = Channel.value([ [ id: 'star' ], file(params.star_index, checkIfExists: true) ])
            VALIDATE_STAR_INDEX (
                ch_star_index_raw.combine(ch_has_illumina).map { idx_meta, idx_dir, _n -> [ idx_meta, idx_dir ] },
                ch_fasta_fai
            )
            ch_star_ready  = VALIDATE_STAR_INDEX.out.report.first()
            ch_star_index  = ch_star_index_raw.combine(ch_star_ready).map { idx_meta, idx_dir, _ok -> [ idx_meta, idx_dir ] }.first()
            ch_illumina_in = ch_reads_by_tech.illumina
                .combine(ch_star_ready)
                .map { meta, reads, _ok -> [ meta, reads ] }
        } else {
            STAR_GENOMEGENERATE (
                ch_fasta_fai.combine(ch_has_illumina).map { meta, fasta, fai, _n -> [ meta, fasta, fai ] }
            )
            ch_star_index  = STAR_GENOMEGENERATE.out.index.first()
            ch_illumina_in = ch_reads_by_tech.illumina
        }
    } else if (params.bowtie2_index) {
        ch_bt2_index_raw = Channel.value([ [ id: 'bowtie2' ], file(params.bowtie2_index, checkIfExists: true) ])
        VALIDATE_BOWTIE2_INDEX (
            ch_bt2_index_raw.combine(ch_has_illumina).map { idx_meta, idx_dir, _n -> [ idx_meta, idx_dir ] },
            ch_fasta_fai
        )
        ch_bt2_ready   = VALIDATE_BOWTIE2_INDEX.out.report.first()
        ch_bt2_index   = ch_bt2_index_raw.combine(ch_bt2_ready).map { idx_meta, idx_dir, _ok -> [ idx_meta, idx_dir ] }.first()
        ch_illumina_in = ch_reads_by_tech.illumina
            .combine(ch_bt2_ready)
            .map { meta, reads, _ok -> [ meta, reads ] }
    } else {
        BOWTIE2_BUILD (
            ch_fasta.combine(ch_has_illumina).map { meta, fasta, _n -> [ meta, fasta ] }
        )
        ch_bt2_index   = BOWTIE2_BUILD.out.index.first()
        ch_illumina_in = ch_reads_by_tech.illumina
    }

    if (params.fastp_detect_adapter_for_pe) {
        FASTP (
            ch_illumina_in.map { meta, reads -> [ meta, reads, [] ] },
            false,
            false,
            false
        )
        ch_trimmed_reads = FASTP.out.reads
        ch_fastp_json    = FASTP.out.json
        ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.map { it[1] })
    } else {
        FASTP_COMPAT (
            ch_illumina_in
        )
        ch_trimmed_reads = FASTP_COMPAT.out.reads
        ch_fastp_json    = FASTP_COMPAT.out.json
        ch_multiqc_files = ch_multiqc_files.mix(FASTP_COMPAT.out.json.map { it[1] })
    }

    def use_samtools_markdup = (params.markduplicates_tool == 'samtools') && !params.skip_markduplicates

    if (params.aligner == 'star') {
        STAR_ALIGN (
            ch_trimmed_reads,
            ch_star_index,
            ch_fasta_fai,
            !use_samtools_markdup
        )
        ch_illumina_bam  = STAR_ALIGN.out.bam
        ch_bowtie2_log   = Channel.empty()
        ch_star_log      = STAR_ALIGN.out.log
        ch_multiqc_files = ch_multiqc_files.mix(ch_star_log.map { it[1] })
    } else {
        BOWTIE2_ALIGN (
            ch_trimmed_reads,
            ch_bt2_index,
            ch_fasta,
            false,
            !use_samtools_markdup
        )
        ch_illumina_bam  = BOWTIE2_ALIGN.out.bam
        ch_bowtie2_log   = BOWTIE2_ALIGN.out.log
        ch_star_log      = Channel.empty()
        ch_multiqc_files = ch_multiqc_files.mix(ch_bowtie2_log.map { it[1] })
    }

    ch_nanopore_reads = ch_reads_by_tech.nanopore
        .map { meta, reads -> [ meta, (reads instanceof List) ? reads[0] : reads ] }

    // Keep NANOPLOT invocation unconditional (empty channel when skipped) so toggling
    // --skip_nanoplot never shifts Nextflow's internal eval numbering on MINIMAP2_ALIGN.
    NANOPLOT ( params.skip_nanoplot ? Channel.empty() : ch_nanopore_reads )
    ch_multiqc_files = ch_multiqc_files.mix(
        NANOPLOT.out.txt.flatMap { _meta, txt_files -> (txt_files instanceof List) ? txt_files : [ txt_files ] }
    )

    MINIMAP2_ALIGN (
        ch_nanopore_reads,
        ch_fasta,
        true,
        'bai',
        false,
        false
    )

    //
    // 4. Single sample-assembly boundary: pair each lane's aligned BAM + aligner FASTQs,
    //    verify exact expected lane membership & order once, then merge technical replicates
    //
    ch_illumina_lane_complete = ch_trimmed_reads
        .join(ch_illumina_bam, failOnDuplicate: true)
        .map { meta, reads, bam -> [ meta, bam, (reads instanceof List ? reads : [ reads ]) ] }

    ch_nanopore_lane_complete = ch_reads_by_tech.nanopore
        .join(MINIMAP2_ALIGN.out.bam, failOnDuplicate: true)
        .map { meta, reads, bam -> [ meta, bam, (reads instanceof List ? reads : [ reads ]) ] }

    ch_assembled_samples = ch_illumina_lane_complete
        .mix(ch_nanopore_lane_complete)
        .map { meta, bam, aligner_reads ->
            def sample_meta = [
                id             : meta.sample_id,
                read_type      : meta.read_type,
                single_end     : meta.single_end,
                strandedness   : meta.strandedness,
                expected_lanes : meta.expected_lanes
            ]
            [ groupKey(sample_meta, meta.n_runs), [ meta.lane_idx, meta.id.toString(), bam, aligner_reads ] ]
        }
        .groupTuple()
        .map { key, lane_records ->
            def sample_meta  = key.getGroupTarget()
            def ordered      = lane_records.sort { it[0] }
            def actual_lanes = ordered.collect { it[1] }
            if (actual_lanes != sample_meta.expected_lanes) {
                error(
                    "Lane assembly mismatch for sample '${sample_meta.id}': " +
                    "expected lanes ${sample_meta.expected_lanes}, got ${actual_lanes}."
                )
            }
            def bams = ordered.collect { it[2] }
            def fq1  = ordered.collect { it[3][0] }
            def fq2  = (sample_meta.read_type == 'paired') ? ordered.collect { it[3][1] } : []
            def clean_meta = [
                id           : sample_meta.id,
                read_type    : sample_meta.read_type,
                single_end   : sample_meta.single_end,
                strandedness : sample_meta.strandedness
            ]
            [ clean_meta, bams, fq1, fq2 ]
        }

    ch_sample_fastqs = ch_assembled_samples
        .map { meta, _bams, fq1, fq2 -> [ meta.id, fq1, fq2 ] }

    //
    // 5. Mark/remove duplicates (Illumina only, unless skipped) + index final BAM
    //    - Modern default (--markduplicates_tool samtools): streams unsorted lane BAM(s)
    //      directly through samtools fixmate + sort + markdup --write-index in one C pipe.
    //    - Compatibility mode (--markduplicates_tool picard): coordinate SAMTOOLS_MERGE
    //      -> PICARD_MARKDUPLICATES -> SAMTOOLS_INDEX for exact myRna-seq parity.
    //
    ch_assembled_samples
        .map { meta, bams, _fq1, _fq2 -> [ meta, bams ] }
        .branch { meta, bams ->
            samtools_md : meta.read_type != 'nanopore' && use_samtools_markdup
            standard    : true
        }
        .set { ch_dedup_route }

    SAMTOOLS_MARKDUP (
        ch_dedup_route.samtools_md
    )
    ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_MARKDUP.out.metrics.map { it[1] })

    ch_samtools_bam_bai = SAMTOOLS_MARKDUP.out.bam
        .join(SAMTOOLS_MARKDUP.out.bai, failOnDuplicate: true)

    ch_grouped_bams = ch_dedup_route.standard
        .branch { meta, bams ->
            multi  : bams.size() > 1
            single : true
        }

    SAMTOOLS_MERGE (
        ch_grouped_bams.multi.map { meta, bams -> [ meta, bams, [] ] },
        ch_fasta_fai_gzi,
        ''
    )

    ch_sample_bam = SAMTOOLS_MERGE.out.bam
        .mix(ch_grouped_bams.single.map { meta, bams -> [ meta, bams[0] ] })

    ch_sample_bam
        .branch { meta, bam ->
            markdup : meta.read_type != 'nanopore' && !params.skip_markduplicates
            bypass  : true
        }
        .set { ch_bam_for_dedup }

    PICARD_MARKDUPLICATES (
        ch_bam_for_dedup.markdup,
        ch_fasta_fai
    )
    ch_multiqc_files = ch_multiqc_files.mix(PICARD_MARKDUPLICATES.out.metrics.map { it[1] })

    ch_final_bam = PICARD_MARKDUPLICATES.out.bam
        .mix(ch_bam_for_dedup.bypass)

    SAMTOOLS_INDEX ( ch_final_bam )

    ch_bam_bai = ch_final_bam
        .join(SAMTOOLS_INDEX.out.index, failOnDuplicate: true)
        .mix(ch_samtools_bam_bai)

    //
    // 5b. Unified final BAM+BAI export (--save_bam) & full 6-check CRAM archive (--write_cram)
    //
    ch_published_bam_files = Channel.value([])
    if (params.save_bam) {
        PUBLISH_FINAL_BAM ( ch_bam_bai )
        ch_published_bam_files = PUBLISH_FINAL_BAM.out.bam_bai
            .flatMap { _meta, bam, bai -> [ bam, bai ] }
            .toSortedList { a, b -> a.name <=> b.name }
    }

    ch_published_cram_files = Channel.value([])
    if (params.write_cram) {
        ch_cram_input = ch_bam_bai
            .map { meta, bam, bai -> [ meta.id, meta, bam, bai ] }
            .join(ch_sample_fastqs, failOnDuplicate: true)
            .map { _sid, meta, bam, bai, fq1, fq2 -> [ meta, bam, bai, fq1, fq2 ] }

        CRAM_ARCHIVE ( ch_cram_input, ch_fasta_fai )
        ch_published_cram_files = CRAM_ARCHIVE.out.cram.map { it[1] }
            .mix(CRAM_ARCHIVE.out.crai.map { it[1] })
            .mix(CRAM_ARCHIVE.out.md5.map { it[1] })
            .mix(CRAM_ARCHIVE.out.report.map { it[1] })
            .mix(CRAM_ARCHIVE.out.sequences.map { it[1] })
            .toSortedList { a, b -> a.name <=> b.name }
    }

    //
    // 6. Parallel BAM consumers: samtools QC, dual featureCounts, and dual bamCoverage
    //
    SAMTOOLS_FLAGSTAT ( ch_bam_bai )
    ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_FLAGSTAT.out.flagstat.map { it[1] })

    SAMTOOLS_IDXSTATS ( ch_bam_bai )
    ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_IDXSTATS.out.idxstats.map { it[1] })

    SAMTOOLS_STATS ( ch_bam_bai, ch_fasta_fai )
    ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_STATS.out.stats.map { it[1] })

    ch_fc_input = ch_bam_bai
        .combine(ch_gtf)
        .map { meta, bam, _bai, gtf -> [ meta, [ bam ], gtf ] }

    FEATURECOUNTS_ALL ( ch_fc_input )
    FEATURECOUNTS_UNIQUE ( ch_fc_input )
    ch_multiqc_files = ch_multiqc_files.mix(FEATURECOUNTS_ALL.out.summary.map { it[1] })

    //
    // 7. Manifest-driven cohort count / TPM / RPKM matrices + assignment QC (all & unique)
    //    Manifest text is passed as a val and written inside the task (no collectFile shutdown race)
    //
    ch_fc_all_paired = FEATURECOUNTS_ALL.out.counts
        .join(FEATURECOUNTS_ALL.out.summary, failOnDuplicate: true)

    ch_fc_all_manifest = ch_fc_all_paired
        .map { meta, counts, summary -> "${meta.id}\t${counts.name}\t${summary.name}" }
        .toList()
        .map { rows -> (["sample_id\tcount_file\tsummary_file"] + rows.sort()).join('\n') }

    COUNTS_MERGE_TPM_ALL (
        'all',
        ch_fc_all_manifest,
        ch_fc_all_paired.map { _meta, counts, _summary -> counts }.toSortedList { a, b -> a.name <=> b.name },
        ch_fc_all_paired.map { _meta, _counts, summary -> summary }.toSortedList { a, b -> a.name <=> b.name },
        ch_expected_samples_csv,
        params.fail_on_zero_counts,
        params.min_assigned_fraction
    )

    ch_fc_uniq_paired = FEATURECOUNTS_UNIQUE.out.counts
        .join(FEATURECOUNTS_UNIQUE.out.summary, failOnDuplicate: true)

    ch_fc_uniq_manifest = ch_fc_uniq_paired
        .map { meta, counts, summary -> "${meta.id}\t${counts.name}\t${summary.name}" }
        .toList()
        .map { rows -> (["sample_id\tcount_file\tsummary_file"] + rows.sort()).join('\n') }

    COUNTS_MERGE_TPM_UNIQUE (
        'unique',
        ch_fc_uniq_manifest,
        ch_fc_uniq_paired.map { _meta, counts, _summary -> counts }.toSortedList { a, b -> a.name <=> b.name },
        ch_fc_uniq_paired.map { _meta, _counts, summary -> summary }.toSortedList { a, b -> a.name <=> b.name },
        ch_expected_samples_csv,
        params.fail_on_zero_counts,
        params.min_assigned_fraction
    )

    ch_multiqc_files = ch_multiqc_files
        .mix(COUNTS_MERGE_TPM_ALL.out.qc)
        .mix(COUNTS_MERGE_TPM_UNIQUE.out.qc)

    //
    // 8. Coverage tracks (consistent with duplicate policy unless --coverage_ignore_duplicates)
    //
    ch_bw_all_files  = Channel.value([])
    ch_bw_uniq_files = Channel.value([])
    if (!params.skip_coverage) {
        if (params.coverage_tool == 'mosdepth') {
            ch_mosdepth_in = ch_bam_bai.map { meta, bam, bai ->
                def uniq_mapq = (meta.read_type == 'nanopore' && params.min_mapping_quality_nanopore != null)
                    ? params.min_mapping_quality_nanopore
                    : ((params.aligner == 'star' && params.min_mapping_quality_star != null)
                        ? params.min_mapping_quality_star
                        : params.min_mapping_quality)
                tuple(meta, bam, bai, uniq_mapq)
            }
            MOSDEPTH_COVERAGE (
                ch_mosdepth_in,
                ch_fai_only,
                params.coverage_bin_size,
                params.coverage_normalize,
                params.coverage_ignore_duplicates
            )
            UCSC_BEDGRAPHTOBIGWIG_ALL ( MOSDEPTH_COVERAGE.out.bedgraph_all )
            UCSC_BEDGRAPHTOBIGWIG_UNIQUE ( MOSDEPTH_COVERAGE.out.bedgraph_unique )
            ch_bw_all_files = UCSC_BEDGRAPHTOBIGWIG_ALL.out.bigwig
                .map { it[1] }
                .toSortedList { a, b -> a.name <=> b.name }
            ch_bw_uniq_files = UCSC_BEDGRAPHTOBIGWIG_UNIQUE.out.bigwig
                .map { it[1] }
                .toSortedList { a, b -> a.name <=> b.name }
        } else {
            BAMCOVERAGE_ALL (
                ch_bam_bai,
                ch_fasta_only,
                ch_fai_only,
                [ [], [] ]
            )
            ch_bw_all_files = BAMCOVERAGE_ALL.out.bigwig
                .map { it[1] }
                .toSortedList { a, b -> a.name <=> b.name }

            BAMCOVERAGE_UNIQUE (
                ch_bam_bai,
                ch_fasta_only,
                ch_fai_only,
                [ [], [] ]
            )
            ch_bw_uniq_files = BAMCOVERAGE_UNIQUE.out.bigwig
                .map { it[1] }
                .toSortedList { a, b -> a.name <=> b.name }
        }
    }

    //
    // 8b. Task-level final deliverable completeness check + run_inventory.tsv
    //     Runs as a process (never a channel operator), so errorStrategy='finish' is never interrupted
    //
    ch_all_mat_files = COUNTS_MERGE_TPM_ALL.out.counts
        .mix(COUNTS_MERGE_TPM_ALL.out.tpm)
        .mix(COUNTS_MERGE_TPM_ALL.out.rpkm)
        .mix(COUNTS_MERGE_TPM_ALL.out.qc)
        .toSortedList { a, b -> a.name <=> b.name }

    ch_uniq_mat_files = COUNTS_MERGE_TPM_UNIQUE.out.counts
        .mix(COUNTS_MERGE_TPM_UNIQUE.out.tpm)
        .mix(COUNTS_MERGE_TPM_UNIQUE.out.rpkm)
        .mix(COUNTS_MERGE_TPM_UNIQUE.out.qc)
        .toSortedList { a, b -> a.name <=> b.name }

    VERIFY_RUN_COMPLETENESS (
        ch_expected_samples_csv,
        params.save_bam as boolean,
        params.write_cram as boolean,
        !(params.skip_coverage as boolean),
        ch_all_mat_files,
        ch_uniq_mat_files,
        ch_published_bam_files,
        ch_published_cram_files,
        ch_bw_all_files,
        ch_bw_uniq_files
    )

    //
    // 9. Collate software versions (Nextflow 25.04 topic:versions + versions.yml files)
    //
    ch_topic_versions = channel.topic('versions')
        .distinct()
        .branch { entry ->
            versions_file  : entry instanceof Path
            versions_tuple : true
        }

    ch_versions_from_tuples = ch_topic_versions.versions_tuple
        .map { process, tool, version -> [ process.tokenize(':')[-1], tool, version ] }
        .groupTuple()
        .map { proc_name, tools, versions ->
            def lines = [ "${proc_name}:" ]
            [ tools, versions ].transpose().unique().sort { it[0] }.each { t, v ->
                lines << "    ${t}: ${v}"
            }
            lines.join('\n')
        }

    ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(ch_topic_versions.versions_file))
        .mix(ch_versions_from_tuples)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'tryprnaseq_software_mqc_versions.yml',
            sort: true,
            newLine: true
        )

    //
    // 10. Integrated MultiQC
    //
    ch_multiqc_report = Channel.empty()
    if (!params.skip_multiqc) {
        ch_multiqc_config = Channel.fromPath(
            "${projectDir}/assets/multiqc_config.yml", checkIfExists: true
        )
        ch_multiqc_custom_config = params.multiqc_config ?
            Channel.fromPath(params.multiqc_config, checkIfExists: true) :
            Channel.empty()
        ch_multiqc_logo = params.multiqc_logo ?
            Channel.fromPath(params.multiqc_logo, checkIfExists: true) :
            Channel.empty()

        summary_params = paramsSummaryMap(
            workflow, parameters_schema: "nextflow_schema.json"
        )
        ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params))
        ch_multiqc_files = ch_multiqc_files.mix(
            ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml')
        )

        ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
            file(params.multiqc_methods_description, checkIfExists: true) :
            file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
        ch_nanoplot_expected_csv = ch_samplesheet
            .filter { meta, _payload -> meta.read_type == 'nanopore' && !params.skip_nanoplot }
            .map { meta, _payload -> meta.id.toString() }
            .toSortedList()
            .map { it.join(',') }
        ch_nanoplot_succeeded_csv = NANOPLOT.out.txt
            .map { meta, _txt_files -> meta.id.toString() }
            .toSortedList()
            .map { it.join(',') }
        ch_methods_description = ch_nanoplot_expected_csv
            .combine(ch_nanoplot_succeeded_csv)
            .map { exp_csv, ok_csv ->
                def exp_lanes = exp_csv ? exp_csv.tokenize(',') : []
                def ok_lanes  = ok_csv  ? ok_csv.tokenize(',')  : []
                def missing   = exp_lanes.findAll { !(it in ok_lanes) }
                methodsDescriptionText(ch_multiqc_custom_methods_description, !ok_lanes.isEmpty(), missing)
            }

        ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
        ch_multiqc_files = ch_multiqc_files.mix(
            ch_methods_description.collectFile(
                name: 'methods_description_mqc.yaml',
                sort: true
            )
        )

        MULTIQC (
            ch_multiqc_files.collect(),
            ch_multiqc_config.toList(),
            ch_multiqc_custom_config.toList(),
            ch_multiqc_logo.toList(),
            [],
            []
        )

        // Build deterministic expected MultiQC source manifest from successful inputs
        // (Picard DuplicationMetrics, Bowtie2, and STAR are optional-if-empty on 0-read trimmed libraries)
        ch_expected_mqc_manifest = Channel.empty()
            .mix(ch_fastp_json.map { meta, f -> "fastp\tall_sections\t${meta.id}\t${f.name}\t1" })
            .mix(ch_bowtie2_log.map { meta, f -> "Bowtie 2 / HiSAT2\tall_sections\t${meta.id}\t${f.name}\t0" })
            .mix(ch_star_log.map { meta, f -> "STAR\tSummaryLog\t${meta.id}\t${f.name}\t0" })
            .mix(NANOPLOT.out.txt.flatMap { meta, txt_files ->
                def list_f = (txt_files instanceof List) ? txt_files : [ txt_files ]
                list_f.collect { f -> "NanoStat\tall_sections\t${meta.id}\t${f.name}\t1" }
            })
            .mix(PICARD_MARKDUPLICATES.out.metrics.map { meta, f -> "Picard\tDuplicationMetrics\t${meta.id}\t${f.name}\t0" })
            .mix(SAMTOOLS_MARKDUP.out.metrics.map { meta, f -> "Samtools\tmarkdup\t${meta.id}\t${f.name}\t0" })
            .mix(SAMTOOLS_FLAGSTAT.out.flagstat.map { meta, f -> "Samtools\tflagstat\t${meta.id}\t${f.name}\t1" })
            .mix(SAMTOOLS_IDXSTATS.out.idxstats.map { meta, f -> "Samtools\tidxstats\t${meta.id}\t${f.name}\t1" })
            .mix(SAMTOOLS_STATS.out.stats.map { meta, f -> "Samtools\tstats\t${meta.id}\t${f.name}\t1" })
            .mix(FEATURECOUNTS_ALL.out.summary.map { meta, f -> "featureCounts\tall_sections\t${meta.id}\t${f.name}\t1" })
            .toSortedList()
            .map { rows -> (["module\tsection\tlabel\tsource\trequired"] + rows).join('\n') }

        VERIFY_MULTIQC (
            MULTIQC.out.data,
            ch_expected_mqc_manifest,
            params.multiqc_config != null
        )
        ch_multiqc_report = MULTIQC.out.report.toList()
    }

    emit:
    multiqc_report = ch_multiqc_report
    counts_all     = COUNTS_MERGE_TPM_ALL.out.counts
    counts_unique  = COUNTS_MERGE_TPM_UNIQUE.out.counts
    tpm_all        = COUNTS_MERGE_TPM_ALL.out.tpm
    tpm_unique     = COUNTS_MERGE_TPM_UNIQUE.out.tpm
    inventory      = VERIFY_RUN_COMPLETENESS.out.inventory
    versions       = ch_collated_versions
}
