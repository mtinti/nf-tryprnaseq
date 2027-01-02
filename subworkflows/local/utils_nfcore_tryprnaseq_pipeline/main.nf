//
// Subworkflow with functionality specific to the mtinti/nf-tryprnaseq pipeline
//

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

workflow PIPELINE_INITIALISATION {

    take:
    version
    validate_params
    monochrome_logs
    nextflow_cli_args
    outdir
    input

    main:

    ch_versions = Channel.empty()

    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null
    )

    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Cross-parameter guards
    //
    if (!params.gtf && !params.gff) {
        error("Please provide an annotation file via either --gtf or --gff.")
    }
    if (params.gtf && params.gff) {
        error("Please provide either --gtf OR --gff, not both.")
    }
    if (params.write_cram && params.remove_duplicates) {
        error("--write_cram cannot be combined with --remove_duplicates true (CRAM archival preserves all reads).")
    }
    if (params.remove_duplicates && params.skip_markduplicates) {
        error("--remove_duplicates true cannot be combined with --skip_markduplicates true.")
    }
    if (!params.skip_coverage && params.coverage_tool == 'mosdepth' && params.coverage_normalize == 'RPGC') {
        error("--coverage_normalize RPGC is not supported with --coverage_tool mosdepth; use RPKM, CPM, BPM, None, or pass --coverage_tool deeptools.")
    }
    if (params.publish_dir_mode == 'move') {
        error("--publish_dir_mode 'move' is not supported because downstream tasks read published intermediate outputs; use 'copy' or 'symlink'.")
    }
    if (params.aligner == 'bowtie2' && params.bowtie2_index) {
        validateBowtie2IndexDir(params.bowtie2_index)
    }
    if (params.aligner == 'star' && params.star_index) {
        validateStarIndexDir(params.star_index)
    }
    if (params.aligner == 'star' && params.bowtie2_index) {
        log.warn("Parameter --bowtie2_index is ignored when --aligner star is selected (pass --star_index for a pre-built STAR index).")
    }
    if (params.aligner == 'bowtie2' && params.star_index) {
        log.warn("Parameter --star_index is ignored when --aligner bowtie2 is selected (pass --bowtie2_index for a pre-built Bowtie2 index).")
    }
    if (params.aligner == 'star' && params.min_mapping_quality != null && params.min_mapping_quality != 2) {
        log.warn("Parameter --min_mapping_quality (${params.min_mapping_quality}) has no effect on Illumina alignments when --aligner star is selected; STAR unique filtering uses --min_mapping_quality_star (${params.min_mapping_quality_star}).")
    }
    if (params.aligner == 'bowtie2' && params.min_mapping_quality_star != null && params.min_mapping_quality_star != 255) {
        log.warn("Parameter --min_mapping_quality_star (${params.min_mapping_quality_star}) has no effect when --aligner bowtie2 is selected; Bowtie2 unique filtering uses --min_mapping_quality (${params.min_mapping_quality}).")
    }

    //
    // Parse and strictly validate the entire samplesheet before launching any process
    //
    def raw_rows = samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")
    def validated_entries = parseAndValidateSamplesheet(raw_rows)

    Channel
        .fromList(validated_entries)
        .set { ch_samplesheet }

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

workflow PIPELINE_COMPLETION {

    take:
    outdir
    monochrome_logs
    multiqc_report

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
    VALIDATION HELPERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def isRemoteUrl(String p) {
    return (p ==~ /^(https?|ftp):\/\/.*/)
}

def normalizeRemoteUrl(String u, boolean prefer_https_for_ena) {
    if (prefer_https_for_ena && u.startsWith('ftp://ftp.sra.ebi.ac.uk/')) {
        return 'https://' + u.substring('ftp://'.length())
    }
    return u
}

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

def validateBowtie2IndexDir(String index_dir_path) {
    def dir = file(index_dir_path)
    if (!dir.exists() || !dir.isDirectory()) {
        error("--bowtie2_index must be an existing directory: '${index_dir_path}'")
    }
    def rev1_files = dir.listFiles()?.findAll { f ->
        f.name.endsWith('.rev.1.bt2') || f.name.endsWith('.rev.1.bt2l')
    } ?: []
    if (rev1_files.size() != 1) {
        error("--bowtie2_index directory '${index_dir_path}' must contain exactly one Bowtie2 index (*.rev.1.bt2 or *.rev.1.bt2l); found ${rev1_files.size()}.")
    }
    def rev1_name = rev1_files[0].name
    def ext       = rev1_name.endsWith('.bt2l') ? '.bt2l' : '.bt2'
    def prefix    = rev1_name.substring(0, rev1_name.length() - ".rev.1${ext}".length())
    def required_suffixes = [ ".1${ext}", ".2${ext}", ".3${ext}", ".4${ext}", ".rev.1${ext}", ".rev.2${ext}" ]
    def missing_or_empty  = []
    required_suffixes.each { suf ->
        def f = file("${index_dir_path}/${prefix}${suf}")
        if (!f.exists() || f.size() == 0) {
            missing_or_empty << "${prefix}${suf}"
        }
    }
    if (!missing_or_empty.isEmpty()) {
        error("--bowtie2_index directory '${index_dir_path}' has an incomplete or empty Bowtie2 index for prefix '${prefix}'. Missing/empty files: ${missing_or_empty.join(', ')}")
    }
}

def validateStarIndexDir(String index_dir_path) {
    def dir = file(index_dir_path)
    if (!dir.exists() || !dir.isDirectory()) {
        error("--star_index must be an existing directory: '${index_dir_path}'")
    }
    def required_files = [
        'Genome', 'SA', 'SAindex', 'chrName.txt', 'chrLength.txt',
        'chrStart.txt', 'chrNameLength.txt', 'genomeParameters.txt'
    ]
    def missing_or_empty = []
    required_files.each { name ->
        def f = file("${index_dir_path}/${name}")
        if (!f.exists() || f.size() == 0) {
            missing_or_empty << name
        }
    }
    if (!missing_or_empty.isEmpty()) {
        error("--star_index directory '${index_dir_path}' is missing required non-empty STAR index file(s): ${missing_or_empty.join(', ')}")
    }
}

def parseAndValidateSamplesheet(List raw_rows) {
    if (!raw_rows || raw_rows.isEmpty()) {
        error("Samplesheet error: CSV contains no sample rows (at least one sample is required).")
    }
    def grouped = [:].withDefault { [] }

    def reserved_exts = [
        '.bam', '.bai', '.cram', '.crai', '.fastq', '.fq', '.gz',
        '.idxstats', '.flagstat', '.stats', '.json', '.log', '.tsv',
        '.txt', '.html', '.bigwig', '.bedgraph', '.lane_merged', '.picard_md', '.samtools_md'
    ]
    raw_rows.eachWithIndex { row, row_idx ->
        def meta        = row[0]
        def fastq_1_raw = row[1]
        def fastq_2_raw = row[2]

        def sample_id    = meta.id.toString().trim()
        def sid_lower    = sample_id.toLowerCase()
        def bad_ext      = reserved_exts.find { sid_lower.endsWith(it) }
        if (bad_ext) {
            error("Samplesheet row ${row_idx + 2}: sample ID '${sample_id}' ends with reserved file extension '${bad_ext}', which collides with tool/MultiQC output filenames.")
        }
        def fq1_str      = fastq_1_raw.toString().trim()
        def fq2_str      = (fastq_2_raw instanceof String && fastq_2_raw.trim()) ? fastq_2_raw.trim() : null
        def is_sra       = (fq1_str ==~ /^(SRR|ERR|DRR)[0-9]+$/)
        if (!is_sra && isRemoteUrl(fq1_str)) {
            fq1_str = normalizeRemoteUrl(fq1_str, params.prefer_https_for_ena as boolean)
        }
        if (fq2_str && isRemoteUrl(fq2_str)) {
            fq2_str = normalizeRemoteUrl(fq2_str, params.prefer_https_for_ena as boolean)
        }
        def read_type    = meta.read_type.toString()
        def single_end   = (read_type != 'paired')
        def strandedness = meta.strandedness ?: 'unstranded'
        def md5_1        = (meta.md5_1 instanceof String && meta.md5_1.trim()) ? meta.md5_1.trim().toLowerCase() : null
        def md5_2        = (meta.md5_2 instanceof String && meta.md5_2.trim()) ? meta.md5_2.trim().toLowerCase() : null
        def library      = (meta.library instanceof String && meta.library.trim()) ? meta.library.trim() : null

        if (is_sra) {
            if (fq2_str) {
                error("Samplesheet row ${row_idx + 2} (sample '${sample_id}'): SRA accession '${fq1_str}' must not specify fastq_2.")
            }
            if (md5_1 || md5_2) {
                error("Samplesheet row ${row_idx + 2} (sample '${sample_id}'): SRA accession '${fq1_str}' does not use md5_1/md5_2 columns (validated via vdb-validate).")
            }
        } else {
            if (read_type == 'paired' && !fq2_str) {
                error("Samplesheet row ${row_idx + 2} (sample '${sample_id}'): read_type is 'paired' but fastq_2 is missing.")
            }
            if (read_type != 'paired' && fq2_str) {
                error("Samplesheet row ${row_idx + 2} (sample '${sample_id}'): read_type is '${read_type}' so fastq_2 must be empty.")
            }
            if (read_type != 'paired' && md5_2) {
                error("Samplesheet row ${row_idx + 2} (sample '${sample_id}'): read_type is '${read_type}' so md5_2 must be empty.")
            }
            if (fq2_str && fq1_str == fq2_str) {
                error("Samplesheet row ${row_idx + 2} (sample '${sample_id}'): fastq_1 and fastq_2 point to the same file '${fq1_str}'.")
            }
        }

        def payload
        def input_keys = []
        def is_remote  = false
        if (is_sra) {
            payload = fq1_str
            input_keys << "sra:${fq1_str}"
        } else if (single_end) {
            if (isRemoteUrl(fq1_str)) {
                is_remote = true
                payload   = [ fq1_str ]
                input_keys << "url:${fq1_str}"
            } else {
                def f1 = resolveReadPath(fq1_str)
                payload = [ f1 ]
                input_keys << "file:${f1.toUriString()}"
            }
        } else {
            def r1_remote = isRemoteUrl(fq1_str)
            def r2_remote = isRemoteUrl(fq2_str)
            if (r1_remote != r2_remote) {
                error("Samplesheet row ${row_idx + 2} (sample '${sample_id}'): mixing local file and remote URL in fastq_1/fastq_2 is not supported.")
            }
            if (r1_remote) {
                is_remote = true
                payload   = [ fq1_str, fq2_str ]
                input_keys << "url:${fq1_str}"
                input_keys << "url:${fq2_str}"
            } else {
                def f1 = resolveReadPath(fq1_str)
                def f2 = resolveReadPath(fq2_str)
                payload = [ f1, f2 ]
                input_keys << "file:${f1.toUriString()}"
                input_keys << "file:${f2.toUriString()}"
            }
        }

        def md5_keys = []
        if (md5_1) md5_keys << md5_1
        if (md5_2) md5_keys << md5_2

        grouped[sample_id] << [
            meta: [
                id           : sample_id,
                sample_id    : sample_id,
                read_type    : read_type,
                single_end   : single_end,
                strandedness : strandedness,
                is_sra       : is_sra,
                is_remote    : is_remote,
                md5_1        : md5_1,
                md5_2        : md5_2,
                library      : library
            ],
            payload    : payload,
            input_keys : input_keys,
            md5_keys   : md5_keys
        ]
    }

    // Check for lane-ID collisions (e.g. sample 'A' with 2 rows -> 'A_T1' colliding with sample 'A_T1')
    // Convert all keys to plain java.lang.String so Groovy GString never bypasses Set membership!
    def all_sample_ids     = grouped.keySet().collect { it.toString() } as Set
    def assigned_lane_ids  = [] as Set
    def global_seen_inputs = [:]

    def output = []
    grouped.each { raw_sample_id, entries ->
        def sample_id = raw_sample_id.toString()
        def read_types = entries.collect { it.meta.read_type }.unique()
        if (read_types.size() > 1) {
            error("Samplesheet error for sample '${sample_id}': multiple rows have conflicting read_type values: ${read_types}")
        }
        def strands = entries.collect { it.meta.strandedness }.unique()
        if (strands.size() > 1) {
            error("Samplesheet error for sample '${sample_id}': multiple rows have conflicting strandedness values: ${strands}")
        }

        // Prevent duplicate files, accessions, or identical MD5s across rows of the same sample;
        // warn (do not fail) if two distinct samples share an input file/accession.
        def seen_inputs = [] as Set
        def seen_md5s   = [] as Set
        entries.each { e ->
            e.input_keys.each { k ->
                if (!seen_inputs.add(k)) {
                    error("Samplesheet error for sample '${sample_id}': duplicate input '${k}' across rows would double-count reads.")
                }
                if (global_seen_inputs.containsKey(k) && global_seen_inputs[k] != sample_id) {
                    log.warn("Samplesheet warning: input '${k}' is used by both sample '${global_seen_inputs[k]}' and sample '${sample_id}'.")
                } else {
                    global_seen_inputs[k] = sample_id
                }
            }
            e.md5_keys.each { m ->
                if (!seen_md5s.add(m)) {
                    error("Samplesheet error for sample '${sample_id}': duplicate MD5 checksum '${m}' across rows would double-count reads.")
                }
            }
        }

        def n_runs = entries.size()
        def expected_lanes = (0..<n_runs).collect { idx ->
            (n_runs == 1) ? sample_id : "${sample_id}_T${idx + 1}".toString()
        }
        entries.eachWithIndex { e, idx ->
            String lane_id = expected_lanes[idx]
            if (n_runs > 1 && all_sample_ids.contains(lane_id)) {
                error("Samplesheet error: generated lane ID '${lane_id}' for multi-run sample '${sample_id}' collides with another sample named '${lane_id}'.")
            }
            if (!assigned_lane_ids.add(lane_id)) {
                error("Samplesheet error: duplicate lane ID '${lane_id}'.")
            }
            def lane_meta = e.meta + [
                id             : lane_id,
                sample_id      : sample_id,
                n_runs         : n_runs,
                lane_idx       : idx + 1,
                expected_lanes : expected_lanes
            ]
            output << [ lane_meta, e.payload ]
        }
    }

    return output
}

def toolCitationText(boolean include_nanoplot) {
    def citation_text = [
        "Tools used in the workflow included:",
        "fastp (Chen et al. 2018),",
        include_nanoplot ? "NanoPlot (De Coster & Rademakers 2023)," : "",
        params.aligner == 'star' ? "STAR (Dobin et al. 2013)," : "Bowtie2 (Langmead & Salzberg 2012),",
        "minimap2 (Li 2018),",
        "SAMtools (Danecek et al. 2021),",
        "Picard,",
        "featureCounts (Liao et al. 2014),",
        params.coverage_tool == 'mosdepth' ? "mosdepth (Pedersen & Quinlan 2018)," : "deepTools (Ramirez et al. 2016),",
        "and MultiQC (Ewels et al. 2016)."
    ].findAll { it }.join(' ').trim()

    return citation_text
}

def toolBibliographyText(boolean include_nanoplot) {
    def reference_text = [
        include_nanoplot ? "<li>De Coster, W., & Rademakers, R. (2023). NanoPack2: population-scale evaluation of long-read sequencing data. Bioinformatics, 39(5), btad311.</li>" : "",
        "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047–3048.</li>"
    ].findAll { it }.join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml, boolean include_nanoplot, List missing_nanoplot_lanes) {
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

    def citations = toolCitationText(include_nanoplot)
    if (missing_nanoplot_lanes && !missing_nanoplot_lanes.isEmpty()) {
        citations = "${citations} Optional NanoPlot read QC was omitted for lane(s): ${missing_nanoplot_lanes.join(', ')}."
    }
    meta["tool_citations"] = citations
    meta["tool_bibliography"] = toolBibliographyText(include_nanoplot)

    def methods_text = mqc_methods_yaml.text
    def engine = new groovy.text.SimpleTemplateEngine()
    return engine.createTemplate(methods_text).make(meta).toString()
}
