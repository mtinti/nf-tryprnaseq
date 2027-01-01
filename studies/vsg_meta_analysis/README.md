# VSG meta-analysis: runs and experiment tables

This folder lists the sequencing runs of a meta-analysis of published RNA-seq experiments on the control of VSG
expression in *Trypanosoma brucei*, and says which runs are compared with which. The runs are counted with this
pipeline and the reference genome in `reference/tb927_plus_427_v1.0/`.

The two experiment tables are those of version 3 of the analysis, as they stood on 31 December 2026. The folder was
first released with the pipeline myRna-seq v1.0. The sample sheet is new, in the format of this pipeline.

## Files

| File | Content |
|---|---|
| `samplesheet.csv` | The sample sheet of the pipeline for all 385 runs: 379 short-read runs, then 6 Nanopore runs. |
| `runs.tsv` | One row for each of the 385 runs: its study, kind of reads, source, bases, read length, and the comparisons that use it. |
| `experiment_table.tsv` | One row for each of the 56 factors of the figure: the factor, its publication, and its control and treatment runs. |
| `experiment_table_all_comparisons.tsv` | The same for all 79 comparisons of these factors, for example every time point of a series. |
| `MD5SUMS` | The checksums of the four files above. |

## How to count the runs

The profile `myrnaseq_compat` holds the settings of the study: Bowtie2 end-to-end and mapping quality 10 for the
short-read runs, minimap2 and mapping quality 60 for the Nanopore runs, and a CRAM file for each run. The README of the
reference folder says why.

```bash
git clone --branch 1.1.0 https://github.com/mtinti/nf-tryprnaseq
cd nf-tryprnaseq
nextflow run . -profile myrnaseq_compat,singularity \
  --input studies/vsg_meta_analysis/samplesheet.csv \
  --fasta reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.fa.gz \
  --gtf reference/tb927_plus_427_v1.0/tb927_plus_427_v1.0.gtf.gz \
  --outdir results_vsg_meta_analysis
```

This command counts all 385 runs in one run of the pipeline. We did not run it in this form. We ran the study on a Slurm
cluster with one array task for each run, as section 3 of `docs/dundee_slurm.md` describes, with the profiles
`myrnaseq_compat,dundee_slurm` and a Bowtie2 index that we had built before. The script `bin/aggregate_cohort.py` then
joins the count tables of the tasks. That document also gives the memory and the temporary disk space that a task needs.

The run used commit `6bc3f1d` of the pipeline. Releases 1.0.0 and 1.1.0 differ from that commit in the version number, the
name of the pipeline, the documentation and the files of this folder and of the reference folder.

**What we checked.** All 385 runs finished on 1 January 2027. For each run we compared the two count tables, of all
reads and of unique reads, with those of myRna-seq v1.0. All 770 tables are equal at all 8,963 features. The figures
and tables of the [web site of the meta-analysis](https://vsgs-web-server.pages.dev/) rest on these counts.

The sample sheet has one line for each run, and the name of a sample is its run accession.

- 355 runs come from the European Nucleotide Archive, with the md5 sum of each read file: 349 short-read runs and
  the 6 Nanopore runs.
- 30 paired-end runs of the study PRJNA784098 come from the Sequence Read Archive. The sheet names each of them by
  its run accession, and the pipeline fetches the reads. The European Nucleotide Archive holds one read file for each
  of these runs, which does not give the pairs.
- Every run has the strand setting `unstranded`.

## How the tables fit together

A row of an experiment table names its runs in the columns `control_runs` and `treatment_runs`.

- A comma and a space separate samples: `SRR1, SRR2` are two samples.
- A plus sign joins the runs of one sample: `SRR1+SRR2` is one sample that was sequenced in two runs. Add the counts
  of these runs before you compute a value.

`runs.tsv` gives the other direction. Its columns `in_experiment_table` and `in_all_comparisons` name each comparison
that uses the run, with the role of the run, for example `RBP10_2_RNAi15:treatment`. A control run can serve several
comparisons.

Three control runs are in the archive under two accessions each, with the same reads: SRR10871270 and SRR11449135,
SRR10871271 and SRR11449136, SRR10871272 and SRR11449137. Both accessions of each pair are in the tables, because
different comparisons name them.

## Columns of the experiment tables

| Column | Content |
|---|---|
| `factor` | The protein, drug or condition that the experiment changes. |
| `factor_kind` | `tested factor`, or `control factor` when the publication reports no broad effect on VSGs or expression sites. |
| `gene_name`, `gene_id` | The targeted gene and its TREU927 id, when there is one. |
| `pmid`, `doi`, `title` | The publication. |
| `claim_kind`, `claim`, `claim_quote` | What the publication reports for the factor, in short, and in its own words. |
| `paper_comparison`, `departs_from_paper` | The comparison of the publication, and whether the row differs from it. |
| `experiment`, `comparison` | The name of the experiment and of the comparison in the analysis. |
| `control_condition`, `treatment_condition`, `time_h` | The two conditions, and the time of the treatment in hours. |
| `control_runs`, `treatment_runs` | The runs of each side. |
| `study_accession` | The archive study. |
| `read_layout` | Paired-end, single-end or Nanopore reads. |
| `probable_runs`, `open_point` | Runs whose role is probable and not certain, and a question on the row that is not decided. |

## Limits

- The reference README says that the read length changes the ESAG counts. `runs.tsv` gives the read length of each
  run in `read_1_length` and `read_2_length`, measured on the reads before trimming. In every comparison of the two
  tables, the control and the treatment runs have the same kind of reads and the same read length. Use caution when
  you compare the ESAG counts of two different comparisons.
- The Nanopore runs belong to one factor, the PIP5Pase D360A/N362A mutant. They are aligned with minimap2 and
  counted with mapping quality 60, the highest value that minimap2 gives. In our six runs this removed 69 % of the
  reads that mapping quality 2 counts for the ESAGs, and 13 % for the genes of the TREU927 chromosomes.
