/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { GUNZIP as GUNZIP_FASTA                           } from '../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_ANNOTATION                      } from '../modules/nf-core/gunzip/main'
include { SRATOOLS_PREFETCH                                } from '../modules/nf-core/sratools/prefetch/main'
include { SRATOOLS_FASTERQDUMP                             } from '../modules/nf-core/sratools/fasterqdump/main'
include { CHECK_MD5                                        } from '../modules/local/check_md5/main'
include { GFFREAD                                          } from '../modules/nf-core/gffread/main'
include { VALIDATE_GTF                                     } from '../modules/local/validate_gtf/main'
include { VALIDATE_BOWTIE2_INDEX                           } from '../modules/local/validate_bowtie2_index/main'
include { SAMTOOLS_FAIDX                                   } from '../modules/nf-core/samtools/faidx/main'
include { BOWTIE2_BUILD                                    } from '../modules/nf-core/bowtie2/build/main'
include { FASTP                                            } from '../modules/nf-core/fastp/main'
include { FASTP_COMPAT                                     } from '../modules/local/fastp_compat/main'
include { BOWTIE2_ALIGN                                    } from '../modules/nf-core/bowtie2/align/main'
include { MINIMAP2_ALIGN                                   } from '../modules/nf-core/minimap2/align/main'
include { SAMTOOLS_MERGE                                   } from '../modules/nf-core/samtools/merge/main'
include { PICARD_MARKDUPLICATES                            } from '../modules/nf-core/picard/markduplicates/main'
include { SAMTOOLS_INDEX                                   } from '../modules/nf-core/samtools/index/main'
include { PUBLISH_FINAL_BAM                                } from '../modules/local/publish_final_bam/main'
include { CRAM_ARCHIVE                                     } from '../modules/local/cram_archive/main'
include { SAMTOOLS_FLAGSTAT                                } from '../modules/nf-core/samtools/flagstat/main'
include { SAMTOOLS_STATS                                   } from '../modules/nf-core/samtools/stats/main'
include { SUBREAD_FEATURECOUNTS as FEATURECOUNTS_ALL       } from '../modules/nf-core/subread/featurecounts/main'
include { SUBREAD_FEATURECOUNTS as FEATURECOUNTS_UNIQUE    } from '../modules/nf-core/subread/featurecounts/main'
include { COUNTS_MERGE_TPM as COUNTS_MERGE_TPM_ALL         } from '../modules/local/counts_merge_tpm/main'
include { COUNTS_MERGE_TPM as COUNTS_MERGE_TPM_UNIQUE      } from '../modules/local/counts_merge_tpm/main'
include { DEEPTOOLS_BAMCOVERAGE as BAMCOVERAGE_ALL         } from '../modules/nf-core/deeptools/bamcoverage/main'
include { DEEPTOOLS_BAMCOVERAGE as BAMCOVERAGE_UNIQUE      } from '../modules/nf-core/deeptools/bamcoverage/main'
include { MULTIQC                                          } from '../modules/nf-core/multiqc/main'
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
    ch_samplesheet // channel: [ val(meta), reads_or_sra_accession ]

    main:

    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()

    //
    // 1. Reference genome & annotation preparation (supports plain and .gz inputs)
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

    // Fail-fast annotation check before alignment starts
    VALIDATE_GTF (
        ch_gtf_raw,
        params.feature_type,
        params.attribute_type
    )
    ch_gtf_ready = VALIDATE_GTF.out.report.first()
    ch_gtf       = ch_gtf_raw.combine(ch_gtf_ready).map { gtf, _ok -> gtf }.first()

    //
    // 2. Input acquisition: SRA download vs direct local/HTTP/FTP staging + optional MD5 check
    //
    ch_samplesheet
        .branch { meta, payload ->
            sra    : meta.is_sra
            direct : true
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

    ch_input_branched.direct
        .branch { meta, reads ->
            has_md5 : meta.md5_1 || meta.md5_2
            no_md5  : true
        }
        .set { ch_direct_branched }

    CHECK_MD5 (
        ch_direct_branched.has_md5.map { meta, reads ->
            def md5s = meta.single_end ? [ meta.md5_1 ?: '' ] : [ meta.md5_1 ?: '', meta.md5_2 ?: '' ]
            [ meta, reads, md5s ]
        }
    )

    ch_verified_direct = ch_direct_branched.has_md5
        .join(CHECK_MD5.out.verified)
        .map { meta, reads, _verified -> [ meta, reads ] }

    ch_reads = ch_verified_direct
        .mix(ch_direct_branched.no_md5)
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

    // Build or validate Bowtie2 index ONLY when Illumina samples are present
    ch_has_illumina = ch_samplesheet
        .filter { meta, _payload -> meta.read_type != 'nanopore' }
        .count()
        .filter { it > 0 }

    if (params.bowtie2_index) {
        ch_bt2_index_raw = Channel.value([ [ id: 'bowtie2' ], file(params.bowtie2_index, checkIfExists: true) ])
        VALIDATE_BOWTIE2_INDEX (
            ch_bt2_index_raw.combine(ch_has_illumina).map { idx_meta, idx_dir, _n -> [ idx_meta, idx_dir ] },
            ch_fasta_fai
        )
        ch_bt2_ready    = VALIDATE_BOWTIE2_INDEX.out.report.first()
        ch_bt2_index    = ch_bt2_index_raw.combine(ch_bt2_ready).map { idx_meta, idx_dir, _ok -> [ idx_meta, idx_dir ] }.first()
        ch_illumina_in  = ch_reads_by_tech.illumina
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
        ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.map { it[1] })
    } else {
        FASTP_COMPAT (
            ch_illumina_in
        )
        ch_trimmed_reads = FASTP_COMPAT.out.reads
        ch_multiqc_files = ch_multiqc_files.mix(FASTP_COMPAT.out.json.map { it[1] })
    }

    BOWTIE2_ALIGN (
        ch_trimmed_reads,
        ch_bt2_index,
        ch_fasta,
        false,
        true
    )
    ch_multiqc_files = ch_multiqc_files.mix(BOWTIE2_ALIGN.out.log.map { it[1] })

    MINIMAP2_ALIGN (
        ch_reads_by_tech.nanopore.map { meta, reads -> [ meta, reads instanceof List ? reads[0] : reads ] },
        ch_fasta,
        true,
        'bai',
        false,
        false
    )

    //
    // 4. Merge technical replicate BAMs sharing the same sample_id (run_tag equivalent)
    //
    ch_aligned_bams = BOWTIE2_ALIGN.out.bam.mix(MINIMAP2_ALIGN.out.bam)

    ch_grouped_bams = ch_aligned_bams
        .map { meta, bam ->
            def sample_meta = [
                id           : meta.sample_id,
                read_type    : meta.read_type,
                single_end   : meta.single_end,
                strandedness : meta.strandedness
            ]
            [ groupKey(sample_meta, meta.n_runs), [ meta.lane_idx ?: 1, bam ] ]
        }
        .groupTuple()
        .map { key, lane_bams ->
            def ordered_bams = lane_bams.sort { it[0] }.collect { it[1] }
            [ key.getGroupTarget(), ordered_bams ]
        }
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

    //
    // 5. Mark/remove duplicates (Illumina only, unless skipped) + index final BAM
    //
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

    ch_bam_bai = ch_final_bam.join(SAMTOOLS_INDEX.out.index)

    //
    // 5b. Unified final BAM+BAI export (--save_bam) & verified CRAM archive (--write_cram)
    //
    if (params.save_bam) {
        PUBLISH_FINAL_BAM ( ch_bam_bai )
    }

    if (params.write_cram) {
        ch_cram_fastqs = ch_trimmed_reads
            .mix(ch_reads_by_tech.nanopore)
            .map { meta, reads ->
                def rlist = (reads instanceof List) ? reads : [ reads ]
                [ groupKey(meta.sample_id, meta.n_runs), [ meta.lane_idx ?: 1, meta.read_type, rlist ] ]
            }
            .groupTuple()
            .map { key, items ->
                def ordered   = items.sort { it[0] }
                def read_type = ordered[0][1]
                def fq1       = ordered.collect { it[2][0] }
                def fq2       = (read_type == 'paired') ? ordered.collect { it[2][1] } : []
                [ key.getGroupTarget(), fq1, fq2 ]
            }

        ch_cram_input = ch_bam_bai
            .map { meta, bam, bai -> [ meta.id, meta, bam, bai ] }
            .join(ch_cram_fastqs)
            .map { _sid, meta, bam, bai, fq1, fq2 -> [ meta, bam, bai, fq1, fq2 ] }

        CRAM_ARCHIVE ( ch_cram_input, ch_fasta_fai )
    }

    //
    // 6. Parallel BAM consumers: samtools QC, dual featureCounts, and dual bamCoverage
    //
    SAMTOOLS_FLAGSTAT ( ch_bam_bai )
    ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_FLAGSTAT.out.flagstat.map { it[1] })

    SAMTOOLS_STATS ( ch_bam_bai, ch_fasta_fai )
    ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_STATS.out.stats.map { it[1] })

    ch_fc_input = ch_bam_bai
        .combine(ch_gtf)
        .map { meta, bam, _bai, gtf -> [ meta, [ bam ], gtf ] }

    FEATURECOUNTS_ALL ( ch_fc_input )
    FEATURECOUNTS_UNIQUE ( ch_fc_input )
    ch_multiqc_files = ch_multiqc_files.mix(FEATURECOUNTS_ALL.out.summary.map { it[1] })

    //
    // 7. Cohort count / TPM / RPKM matrices + assignment QC (all & unique)
    //
    COUNTS_MERGE_TPM_ALL (
        'all',
        FEATURECOUNTS_ALL.out.counts.map { it[1] }.collect(),
        FEATURECOUNTS_ALL.out.summary.map { it[1] }.collect(),
        params.fail_on_zero_counts,
        params.min_assigned_fraction
    )

    COUNTS_MERGE_TPM_UNIQUE (
        'unique',
        FEATURECOUNTS_UNIQUE.out.counts.map { it[1] }.collect(),
        FEATURECOUNTS_UNIQUE.out.summary.map { it[1] }.collect(),
        params.fail_on_zero_counts,
        params.min_assigned_fraction
    )

    ch_multiqc_files = ch_multiqc_files
        .mix(COUNTS_MERGE_TPM_ALL.out.qc)
        .mix(COUNTS_MERGE_TPM_UNIQUE.out.qc)

    //
    // 8. Coverage tracks (consistent with duplicate policy unless --coverage_ignore_duplicates)
    //
    if (!params.skip_coverage) {
        BAMCOVERAGE_ALL (
            ch_bam_bai,
            ch_fasta_only,
            ch_fai_only,
            [ [], [] ]
        )

        BAMCOVERAGE_UNIQUE (
            ch_bam_bai,
            ch_fasta_only,
            ch_fai_only,
            [ [], [] ]
        )
    }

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
        ch_methods_description = Channel.value(
            methodsDescriptionText(ch_multiqc_custom_methods_description)
        )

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
        ch_multiqc_report = MULTIQC.out.report.toList()
    }

    emit:
    multiqc_report = ch_multiqc_report
    counts_all     = COUNTS_MERGE_TPM_ALL.out.counts
    counts_unique  = COUNTS_MERGE_TPM_UNIQUE.out.counts
    tpm_all        = COUNTS_MERGE_TPM_ALL.out.tpm
    tpm_unique     = COUNTS_MERGE_TPM_UNIQUE.out.tpm
    versions       = ch_versions
}
