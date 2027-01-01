# mtinti/nf-tryprnaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.2.0 - 2027-01-01

Performance release introducing streamed C-based duplicate marking (`samtools markdup`), faster CRAM archival and verification, inline download MD5 self-healing, fast intermediate compression, and uncapped `dundee_slurm` thread scaling. On a 72.2M paired-end read benchmark (`ERR15084297`, 32 cores), compute time dropped `1.88x` under `myrnaseq_compat` (0/8,963 feature count differences and byte-identical BigWigs) and `2.68x` under default `--markduplicates_tool samtools` (0/8,963 feature count differences).

### `Added`

- `--markduplicates_tool samtools|picard` parameter (default: `samtools`; `myrnaseq_compat` remains pinned to `picard` + `bowtie2 --reorder` for bit-for-bit parity with `myRna-seq v1.0`).
- Local `SAMTOOLS_MARKDUP` process streaming unsorted Bowtie2 lane BAM(s) through `samtools fixmate -m`, `samtools sort -u`, and `samtools markdup --json --write-index` in C using the existing pinned `htslib_samtools:1.25` container, with per-library (`@RG LB`) duplicate isolation when a sample combines multiple libraries, plus native MultiQC `Samtools markdup` reporting and cohort aggregation support.

### `Changed`

- Accelerated `CRAM_ARCHIVE` and `bin/cram_check.sh` via single-pass `samtools view -C --write-index`, native C `samtools import` for paired FASTQ verification, elimination of three redundant read/record scans, and CPU-bounded concurrent check execution.
- Added inline MD5 verification and single-retry self-healing to `DOWNLOAD_FASTQ` with fast failure (non-retryable exit `42` after two complete mismatched transfers; exit `44` on HTTP 404) and direct emission of per-lane `*.md5.verified` receipts so remote downloads are not re-read by `CHECK_MD5`.
- Enabled fast level-1 compression for intermediate trimmed FASTQs (`fastp --compression 1`) and intermediate BAMs (when `--save_bam false`), removed `--reorder` from the default modern `bowtie2_args` (retained in `myrnaseq_compat`), and scaled `dundee_slurm` CPU allocations cleanly across allocated cores while fixing config include precedence so profile overrides apply over default module settings.

## v1.1.1 - 2027-01-01

This release changes documentation only. The code of the pipeline is that of v1.0.0.

- The README has a section "Used For", which names the meta-analysis of VSG expression.
- The README of `studies/vsg_meta_analysis/` gives the result of the finished run: all 770 count tables of the 385 runs equal those of myRna-seq v1.0.

## v1.1.0 - 2027-01-01

This release adds the reference genome and the files of the VSG meta-analysis, so that the repository holds all that the study needs. The code of the pipeline is that of v1.0.0.

### `Added`

- `reference/tb927_plus_427_v1.0/`: the reference genome tb927_plus_427_v1.0 and its annotation, with the list of genes to use with care and the list of changes. The files are those of myRna-seq v1.0. The README gives the instructions for this pipeline.
- `studies/vsg_meta_analysis/`: the sample sheet of the 385 runs in the format of this pipeline, the list of runs and the two experiment tables.
- The README names the Zenodo DOI of the pipeline, and `CITATION.cff` carries it.
- The README shows badges for the latest release, the licence, the Nextflow version, Docker and Singularity.
- The README credits the AI coding assistants that helped to develop the pipeline.

## v1.0.0 - 2027-01-01

First release of mtinti/nf-tryprnaseq. The pipeline aligns and counts RNA-seq reads from kinetoplastids and other organisms with intronless genomes. It uses Nextflow DSL2 and [nf-core](https://nf-co.re/) modules, and it started from the nf-core template 3.3.2.

### `Added`

- Input from local files, HTTP, HTTPS or FTP addresses, and SRA, ENA or DDBJ run accessions. Downloads resume after an interruption, and MD5 checks are optional.
- Illumina paired-end and single-end reads: trimming with fastp and genomic alignment with Bowtie2.
- Oxford Nanopore reads: quality control with NanoPlot and alignment with minimap2.
- Merging of sequencing lanes that share a sample name, and duplicate marking with Picard for Illumina reads.
- Counting with featureCounts for all reads and for uniquely mapped reads, with merged tables of counts, TPM and RPKM.
- BigWig coverage tracks for both read sets.
- Optional BAM export and optional CRAM export. The pipeline checks each CRAM file against its BAM file.
- A MultiQC report, and a check that every sample has all its expected output files.
- Valid empty outputs for samples with no mapped reads.
- The `myrnaseq_compat` profile, which uses the settings of the earlier `myRna-seq` pipeline at commit `46a4caf`.
- The `dundee_slurm` profile, Slurm scripts for single jobs and job arrays, and a script that joins the results of separate runs.
- Tests on synthetic data, which run on GitHub Actions.
