# mtinti/nf-tryprnaseq

[![Run nf-test](https://github.com/mtinti/nf-tryprnaseq/actions/workflows/nf-test.yml/badge.svg)](https://github.com/mtinti/nf-tryprnaseq/actions/workflows/nf-test.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25864158.svg)](https://doi.org/10.5281/zenodo.25864158)
[![Latest release](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fapi.github.com%2Frepos%2Fmtinti%2Fnf-tryprnaseq%2Freleases%2Flatest&query=%24.tag_name&label=release&color=blue)](https://github.com/mtinti/nf-tryprnaseq/releases/latest)
[![Licence: MIT](https://img.shields.io/github/license/mtinti/nf-tryprnaseq)](LICENSE)

[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A525.04.0-0DC09D?logo=nextflow&logoColor=white)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

**mtinti/nf-tryprnaseq** is a lean Nextflow DSL2 RNA-seq pipeline built from pinned [nf-core/modules](https://nf-co.re/modules) for **kinetoplastid and intronless-genome organisms** (such as *Trypanosoma brucei*). It supports Illumina paired-end, Illumina single-end, and Oxford Nanopore long-read datasets from local files, HTTP/HTTPS/FTP URLs, or NCBI SRA accessions (`SRR`/`ERR`/`DRR`), producing genomic alignments, dual **all-reads** and **uniquely-mapped (MAPQ-filtered)** count/TPM/RPKM matrices, BigWig coverage tracks, optional verified CRAM archives, and an integrated MultiQC report.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/tryprnaseq_metro_map_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="docs/images/tryprnaseq_metro_map_light.svg">
    <img alt="mtinti/nf-tryprnaseq workflow metro map" src="docs/images/tryprnaseq_metro_map_light.svg" width="100%">
  </picture>
</p>

## Pipeline Summary

1. **Input acquisition & validation**: Local files, throttled ENA/HTTP/FTP downloads (`DOWNLOAD_FASTQ` via `curl` with retries, `maxForks`, inline MD5 verification + single re-download self-healing, and automatic `ftp://ftp.sra.ebi.ac.uk/` → `https://` rewrite via `--prefer_https_for_ena`), or NCBI/ENA accessions (`sratools/prefetch` + `sratools/fasterqdump` for Illumina and Nanopore), followed by `CHECK_MD5` verification receipts for all checksummed inputs (local and downloaded) and strict samplesheet schema checks.
2. **Reference preparation**: Automatic `.gz` decompression (`gunzip`), GFF3→GTF conversion (`gffread -T`), fail-fast annotation validation (`VALIDATE_GTF`), FASTA indexing (`samtools faidx`), and Illumina genome index building (`bowtie2/build` by default, or intronless `STAR_GENOMEGENERATE` with `--aligner star`, skipped on ONT-only runs or when `--bowtie2_index` / `--star_index` is supplied).
3. **Read QC & alignment**: `fastp` trimming + genomic `Bowtie2` (`--very-sensitive-local` by default, configurable via `--bowtie2_args`) or optional, experimental intronless `STAR` (`--aligner star`, configurable via `--star_args` with `--min_mapping_quality_star 255` for `NH=1` unique filtering; note that multi-threaded `--outMultimapperOrder Random` makes `unique` counts deterministic while `all` counts/coverage vary slightly across runs unless `--outMultimapperOrder Old_2.4` is used) for Illumina; parallel read-only `NanoPlot` QC (skippable via `--skip_nanoplot`) + direct `minimap2` alignment (`-x map-ont`, configurable) for Nanopore.
4. **Technical replicate merging, deduplication & archival**: Multi-lane BAM merging and per-library duplicate marking/removal (`--markduplicates_tool samtools` streams unsorted Illumina lanes through `samtools fixmate`/`sort`/`markdup` per `@RG LB` library by default; `--markduplicates_tool picard`, used by `myrnaseq_compat`, runs `samtools merge` + `Picard MarkDuplicates` + `samtools index`), optional unified BAM/BAI export (`--save_bam`), and optional verified CRAM archival (`--write_cram`).
5. **Parallel quantification, coverage & QC**: Dual `featureCounts` (`all` and `unique` with separate `--min_mapping_quality` / `--min_mapping_quality_star` / `--min_mapping_quality_nanopore`), merged cohort `counts`/`TPM`/`RPKM` matrices, dual all/unique BigWig coverage tracks (`--coverage_tool mosdepth` using fast C/Nim `mosdepth` + UCSC `bedGraphToBigWig` by default; `--coverage_tool deeptools`, used by `myrnaseq_compat`, using `deepTools bamCoverage`), `samtools flagstat`/`idxstats`/`stats`, task-level deliverable verification (`pipeline_info/run_inventory.tsv`), and integrated `MultiQC` (`nanostat`, `samtools` markdup/flagstat/idxstats/stats, `fastp`, `bowtie2`/`star`, `picard`, `featureCounts`) with collated software versions.

## Quick Start

```bash
# Run deterministic synthetic test suite (Docker / Singularity / Conda)
nextflow run . -profile test,docker --outdir results_test

# Run with compatibility profile targeting myRna-seq@46a4caf (VSG meta-analysis v2 settings:
# Bowtie2 --very-sensitive --no-discordant --phred33, MAPQ 10 short / 60 ONT,
# minimap2 -x splice -uf -k14 -G 10000, bamCoverage --ignoreDuplicates, verified CRAMs;
# note: these match the VSG v2 study parameters, not the older config.yaml local/MAPQ 2 defaults)
nextflow run . -profile myrnaseq_compat,singularity \
  --input samplesheet.csv \
  --fasta reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.fa.gz \
  --gtf reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.gtf.gz \
  --outdir results
```

### Samplesheet Format (`samplesheet.csv`)

```csv
sample,fastq_1,fastq_2,read_type,strandedness,md5_1,md5_2,library
SAMPLE_PE,reads_R1.fastq.gz,reads_R2.fastq.gz,paired,reverse,abc123...,def456...,lib1
SAMPLE_MERGED,lane1_R1.fastq.gz,lane1_R2.fastq.gz,paired,reverse,,,lib2
SAMPLE_MERGED,lane2_R1.fastq.gz,lane2_R2.fastq.gz,paired,reverse,,,lib2
SAMPLE_SE,single.fastq.gz,,single,forward,,,
SAMPLE_ONT,nanopore.fastq.gz,,nanopore,forward,,,
SAMPLE_SRA,SRR35542580,,paired,unstranded,,,
```

Multiple rows sharing the same `sample` ID are aligned independently (preserving per-lane QC in MultiQC), deduplicated within each library (`library` column or `--rg_library_mode`), and merged per sample (streamed in `SAMTOOLS_MARKDUP` by default, or via `samtools merge` + `Picard MarkDuplicates` with `--markduplicates_tool picard` / `myrnaseq_compat`) prior to quantification. Sample IDs must match `^[A-Za-z0-9][A-Za-z0-9._-]*$` and must not end in reserved tool/MultiQC suffixes (`.bam`, `.bai`, `.cram`, `.crai`, `.fastq`, `.fq`, `.gz`, `.idxstats`, `.flagstat`, `.stats`, `.json`, `.log`, `.tsv`, `.txt`, `.html`, `.bigwig`, `.bedgraph`, `.lane_merged`, `.picard_md`, `.samtools_md`).

> **Nextflow version**: CI tests and validates **Nextflow `25.04.7`** for all command-line parameters (`--write_cram`, `--min_mapping_quality 10`, etc.). On **Nextflow `26.04+`**, supply typed boolean/numeric options via `-params-file params.json` (or run with `NXF_SYNTAX_PARSER=v1`) so `nf-schema` receives typed values rather than raw strings.
>
> **Coverage scale (`--coverage_tool mosdepth` vs `deeptools`)**: Default `mosdepth` BigWigs report exact CIGAR aligned-base depth normalized by total aligned bases (with `unique` scaled on the same sample `all`-reads denominator so `unique <= all` holds everywhere, secondary alignments included like `deepTools`, and `0x400`-marked duplicates excluded only when `--coverage_ignore_duplicates` [default `false`] or `--remove_duplicates` is enabled). Values sit on a different, read-length- and bin-size-dependent scale from `v1.2.0` / `deepTools` read-count RPKM (substantially lower on both Illumina and Nanopore reads) and must **not** be plotted on the same y-axis; pass `--coverage_tool deeptools` (or `-profile myrnaseq_compat`) to reproduce the legacy `v1.2.0` / `myRna-seq` BigWig scale.
>
> **Empty inputs & `--write_cram`**: Samples with zero mapped reads (including empty FASTQs or paired-end libraries trimmed to zero reads) produce complete count matrices (`ZERO_COUNTS` in `*_assignment_qc_mqc.tsv`), valid all-zero BigWigs, and valid verified 0-read CRAM archives (checking `file_end`, `index`, `read_count`, `read_content`, `reference`, and `alignments` while still rejecting any non-empty library that loses reads or writes a broken CRAM).
>
> **Output directory hygiene & launcher handoff**: Give each distinct run or Slurm array task its own fresh `--outdir` (while retaining `-work-dir` for `-resume`). Only accept outputs after Nextflow exits `0`, then verify published paths, byte sizes, matrix sample headers, CRAM MD5 digests, and MultiQC source attribution against `pipeline_info/run_inventory.tsv` with:
> `bin/verify_run_completeness.py --verify-outdir <OUTDIR> --expected-samples <S1,S2,...> [--expect-bam] [--expect-cram] [--expect-coverage] [--require-file multiqc/multiqc_report.html] [--custom-multiqc-config]`
> *(Pass `--custom-multiqc-config` when verifying a run launched with a custom `--multiqc_config`.)*

## Used For

- [Meta-analysis of VSG expression in *Trypanosoma brucei*](https://vsgs-web-server.pages.dev/): 385 published RNA-seq runs from 33 publications on the control of VSG expression, counted on the reference `tb927_plus_427_v1.0`. The sample sheet and the experiment tables are in [`studies/vsg_meta_analysis/`](studies/vsg_meta_analysis/README.md).

## Reference Genome and Study Files

The repository holds reference data and study folders next to the code:

- [`reference/tb927_plus_427_v1.0/`](reference/tb927_plus_427_v1.0/README.md): a reference genome and annotation for RNA-seq of *Trypanosoma brucei* Lister 427 cells. It joins the chromosomes of strain TREU927 with the VSGs, expression sites and procyclin genes of Lister 427. Its README describes the settings, the tests and the limits.
- [`studies/vsg_meta_analysis/`](studies/vsg_meta_analysis/README.md): the sample sheet of 385 published runs on the control of VSG expression, and the tables that say which runs are compared with which.
- [`studies/star_vs_bowtie2/`](studies/star_vs_bowtie2/README.md): reproducible ESAG ground-truth accuracy, VEX2 RNAi fold-change, and diploid-core (`Tb427v12`) throughput comparison supporting the optional intronless `--aligner star` mode.

The first two folders were first released with the pipeline [myRna-seq](https://github.com/mtinti/myRna-seq) v1.0. With the profile `myrnaseq_compat`, this pipeline gives the same counts as myRna-seq v1.0 for the runs of the study.

## Credits & Citations

`mtinti/nf-tryprnaseq` was developed by Michele Tinti (University of Dundee) using the [nf-core](https://nf-co.re) framework and community modules under the MIT license.

To cite the pipeline, use the DOI [10.5281/zenodo.25864158](https://doi.org/10.5281/zenodo.25864158). It always points to the latest release on Zenodo, and each release has a DOI of its own there.

This pipeline was developed with the help of AI coding assistants. OpenAI Codex and Google Antigravity wrote and reviewed much of the code under the direction of the author, and Claude prepared the release. The author reviewed the design and the results and is responsible for the pipeline.

> **The nf-core framework for community-curated bioinformatics pipelines.**
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
