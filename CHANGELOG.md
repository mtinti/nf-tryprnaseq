# mtinti/nf-tryprnaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

- The README and `CITATION.cff` name the Zenodo DOI of the pipeline.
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
