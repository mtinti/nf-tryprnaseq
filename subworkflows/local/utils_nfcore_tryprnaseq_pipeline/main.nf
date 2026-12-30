//
// Subworkflow with functionality specific to the mtinti/tryprnaseq pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet

    main:

    ch_versions = Channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Validate mutual reference annotation requirement (--gtf XOR --gff)
    //
    if (!params.gtf && !params.gff) {
        error("Please provide an annotation file via either --gtf or --gff.")
    }
    if (params.gtf && params.gff) {
        error("Please provide either --gtf OR --gff, not both.")
    }

    //
    // Create channel from input samplesheet, supporting:
    //   - paired / single / nanopore read_type
    //   - local / http / https / ftp / s3 files AND SRA accessions (SRR/ERR/DRR)
    //   - technical replicate merging when multiple rows share the same sample ID
    //   - optional per-file md5_1 / md5_2 checksums
    //
    Channel
        .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .map { meta, fastq_1, fastq_2 ->
            def is_sra       = (fastq_1.toString() ==~ /^(SRR|ERR|DRR)[0-9]+$/)
            def read_type    = meta.read_type
            def single_end   = (read_type != 'paired')
            def strandedness = meta.strandedness ?: 'unstranded'
            def md5_1        = (meta.md5_1 instanceof String && meta.md5_1.trim()) ? meta.md5_1.trim() : null
            def md5_2        = (meta.md5_2 instanceof String && meta.md5_2.trim()) ? meta.md5_2.trim() : null
            def has_fastq_2  = (fastq_2 instanceof String && fastq_2.trim())

            if (!is_sra) {
                if (read_type == 'paired' && !has_fastq_2) {
                    error("Sample '${meta.id}': read_type is 'paired' but fastq_2 is missing.")
                }
                if (read_type != 'paired' && has_fastq_2) {
                    error("Sample '${meta.id}': read_type is '${read_type}' so fastq_2 must be empty.")
                }
            }

            def clean_meta = [
                id           : meta.id,
                sample_id    : meta.id,
                read_type    : read_type,
                single_end   : single_end,
                strandedness : strandedness,
                is_sra       : is_sra,
                md5_1        : md5_1,
                md5_2        : md5_2
            ]

            def reads_payload
            if (is_sra) {
                reads_payload = fastq_1.toString()
            } else if (single_end) {
                reads_payload = [ resolveReadPath(fastq_1.toString()) ]
            } else {
                reads_payload = [ resolveReadPath(fastq_1.toString()), resolveReadPath(fastq_2.toString()) ]
            }

            return [ meta.id, clean_meta, reads_payload ]
        }
        .groupTuple()
        .flatMap { sample_id, metas, payloads ->
            validateSampleGroup(sample_id, metas)
            def n_runs = metas.size()
            def out = []
            for (int i = 0; i < n_runs; i++) {
                def lane_id = (n_runs == 1) ? sample_id : "${sample_id}_T${i + 1}"
                def lane_meta = metas[i] + [
                    id        : lane_id,
                    sample_id : sample_id,
                    n_runs    : n_runs
                ]
                out << [ lane_meta, payloads[i] ]
            }
            return out
        }
        .set { ch_samplesheet }

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    workflow.onComplete {
        completionSummary(monochrome_logs)
    }

    workflow.onError {
        log.error "Pipeline failed. Please check the error output and .nextflow.log for details."
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def resolveReadPath(String p) {
    if (p ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/) {
        return file(p, checkIfExists: true)
    }
    def direct = file(p)
    if (direct.exists()) {
        return direct
    }
    def from_project = file("${projectDir}/${p}")
    if (from_project.exists()) {
        return from_project
    }
    error("Input FASTQ file not found: '${p}' (checked current directory and '${projectDir}')")
}

def validateSampleGroup(String sample_id, List metas) {
    def read_types = metas.collect { it.read_type }.unique()
    if (read_types.size() > 1) {
        error("Samplesheet error for sample '${sample_id}': multiple rows have conflicting read_type values: ${read_types}")
    }
    def strands = metas.collect { it.strandedness }.unique()
    if (strands.size() > 1) {
        error("Samplesheet error for sample '${sample_id}': multiple rows have conflicting strandedness values: ${strands}")
    }
}

def toolCitationText() {
    def citation_text = [
        "Tools used in the workflow included:",
        "fastp (Chen et al. 2018),",
        "Bowtie2 (Langmead & Salzberg 2012),",
        "minimap2 (Li 2018),",
        "SAMtools (Danecek et al. 2021),",
        "Picard,",
        "featureCounts (Liao et al. 2014),",
        "deepTools (Ramirez et al. 2016),",
        "and MultiQC (Ewels et al. 2016)."
    ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
        "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047–3048.</li>"
    ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    if (meta.manifest_map.doi) {
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href='https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    meta["tool_citations"] = toolCitationText()
    meta["tool_bibliography"] = toolBibliographyText()

    def methods_text = mqc_methods_yaml.text
    def engine = new groovy.text.SimpleTemplateEngine()
    return engine.createTemplate(methods_text).make(meta).toString()
}
