# RNA-seq differential expression and exon-intron workflow

This repository is a Slurm workflow for paired-end RNA-seq: STAR alignment, HTSeq gene counts, QC/PCA, DESeq2 contrasts, and eisaR exon–intron analysis. It is adapted from an eight-group experiment with three replicates per group. The example manifest contains invented sample IDs and no sequence data.

## Layout and input

- `scripts/` contains the Slurm and R/R Markdown workflows.
- `examples/samples.csv` shows the semicolon-delimited manifest format: `Sample;Condition;Treatment`. The scripts expect `WT`, `KO`, `RE`, `MUT` crossed with `CTRL`, `DM1`, with three replicates per group. Edit contrast definitions in the R scripts for another design.
- Place real `samples.csv` in the repository root and keep input FASTQ folders outside the repository. Generated alignment files go to `data/<Sample>/`.
- Use the same genome build and GTF for STAR, HTSeq, and eisaR. The STAR index and real inputs are not included.

## What each script does

| Script | Purpose and output |
| --- | --- |
| `scripts/build_star_index.sbatch` | Builds a STAR genome index from `GENOME_FASTA` and `GTF_FILE` in the new `STAR_INDEX_DIR`. Run once per reference setup; `STAR_SJDB_OVERHANG=58` matches exp2's 59-base reads. |
| `scripts/align_and_count.sbatch` | Merges FASTQ lanes for each selected sample, aligns paired reads with STAR, sorts and indexes the BAM, then counts genes with HTSeq. Writes to `data/<Sample>/`; requires `FASTQ_DIR`, `SAMPLE_GLOB`, `STAR_INDEX_DIR`, `GTF_FILE`, and `HTSEQ_STRANDED`. |
| `scripts/run_analysis.sbatch` | Slurm launcher for QC or either DESeq2 script. Select the analysis with `ANALYSIS_STEP=qc`, `deseq2_within`, or `deseq2_vs_wt`. |
| `scripts/qc_pca.Rmd` | Imports HTSeq counts and STAR logs, calculates sample QC and normalized counts, and creates PCA plots. Writes the rendered report and files in `qc_pca/`. |
| `scripts/deseq2_within_condition.R` | Tests DM1 versus CTRL separately within WT, KO, RE, and MUT using DESeq2. Writes result tables and plots in `deseq2_within_condition/`. |
| `scripts/deseq2_vs_wt_ctrl.R` | Tests each of the six KO, RE, and MUT groups against WT_CTRL using pairwise DESeq2 models. Writes result tables and plots in `deseq2_vs_WT_CTRL/`. |
| `scripts/eisar_gene_counts.sbatch` | Checks eisaR dependencies, sets its thread count, and launches `eisar_gene_counts.R` with the project directory and GTF. |
| `scripts/eisar_gene_counts.R` | Counts exons and gene bodies from existing paired-end BAMs, derives intron counts, and runs ten eisaR contrasts: four DM1 versus CTRL and six versus WT_CTRL. Writes counts, parameters, and results in a new `eisaR_gene_counts/` directory. |

`config.example.sh` documents the required paths and settings; copy it to the ignored `config.local.sh` before running. `examples/samples.csv` shows the required metadata columns and group labels.

## Setup and Slurm commands

Install STAR, samtools, HTSeq, R, DESeq2, tidyverse, ggrepel, pheatmap, RColorBrewer, ComplexHeatmap, rmarkdown, and the Bioconductor packages eisaR, GenomicFeatures, GenomicRanges, GenomicAlignments, Rsamtools, SummarizedExperiment, BiocParallel, and AnnotationDbi. Check your cluster's module or Conda setup before submitting.

From the repository root, copy and edit `config.example.sh` as `config.local.sh`, then run:

```bash
source config.local.sh
cp examples/samples.csv samples.csv  # Replace invented rows with your own manifest.
sbatch scripts/build_star_index.sbatch  # Skip if STAR_INDEX_DIR already exists.
sbatch scripts/align_and_count.sbatch
sbatch --export=ALL,ANALYSIS_STEP=qc scripts/run_analysis.sbatch
sbatch --export=ALL,ANALYSIS_STEP=deseq2_within scripts/run_analysis.sbatch
sbatch --export=ALL,ANALYSIS_STEP=deseq2_vs_wt scripts/run_analysis.sbatch
sbatch scripts/eisar_gene_counts.sbatch
```

Submit each dependent step after the preceding job finishes successfully. `SAMPLE_GLOB` selects FASTQ folders; each needs paired `*_L*_R1_*.fastq.gz` and `*_L*_R2_*.fastq.gz` files. Set `HTSEQ_STRANDED` from a library-strand check. The eisaR script counts paired fragments without strand and is intended for that analysis choice; inspect genes overlapping on opposite strands before interpretation.

## Analysis choices

The DESeq2 scripts run DM1 versus CTRL within each condition and six groups versus WT_CTRL. These pairwise tests do not test a condition-by-treatment interaction. Enrichr calls are disabled by default because enabling them transmits gene lists externally.

All QC and DESeq2 count matrices exclude HTSeq diagnostic rows beginning with `__`. The original analysis scripts did not exclude these rows, so existing DESeq2 output from that workspace must be re-evaluated before use; this repository contains the corrected import logic only.

eisaR groups exons by gene **before** counting, avoiding multi-exon double counting. It derives intronic counts as gene-body minus exon counts, reports negative differences, and uses `runEISA(modelSamples=TRUE, geneSelection="filterByExpr", statFramework="QLF", effects="predFC", sizeFactor="exon")`. It uses `GenomicAlignments::summarizeOverlaps` on existing BAMs rather than `QuasR::qCount`. Results are written to a fresh `eisaR_gene_counts/` directory; the script stops if that directory already exists.

## Relation to the original exp2 run

This is a revised workflow, not an exact archive of the commands that produced the existing exp2 results. The original STAR index was built with `--sjdbOverhang 58`, matching the observed 59-base reads; the example config now uses the same value. Original HTSeq counting used sorted SAM and `-s reverse`; this workflow uses sorted BAM and a configurable `HTSEQ_STRANDED`. Original QC and DESeq2 imports included HTSeq `__` diagnostic rows, while this workflow removes them, which can change normalization and differential-expression results. Enrichr is off by default. The eisaR counting and model settings match the selected exp2 analysis when run with the same BAMs, GTF, and software versions. This revised workflow has not been run end to end.

## Checks and data handling

Before a full run, use `bash -n scripts/*.sbatch` and parse the `.R` files with `Rscript -e "parse(file='scripts/eisar_gene_counts.R')"`. Verify the sample manifest, BAM indices, STAR `Log.final.out`, and count files. Store software versions with each analysis using `sessionInfo()` or your environment manager. The `.gitignore` excludes real manifests, sequencing data, output directories, and logs. Review `git status` before every commit; ignored files are not a substitute for checking what enters Git history.
