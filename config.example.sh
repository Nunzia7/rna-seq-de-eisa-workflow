#!/usr/bin/env bash
# Copy to config.local.sh, edit the paths, and source it from the project root.
export RNASEQ_PROJECT_DIR="$PWD"
export GENOME_FASTA=/path/to/hg38.fa
export GTF_FILE=/path/to/genes.gtf
export STAR_INDEX_DIR="$RNASEQ_PROJECT_DIR/references/STAR_hg38_index"
export STAR_SJDB_OVERHANG=58  # Matches exp2's 59-base reads; use read length minus one for other data.
export FASTQ_DIR=/path/to/sample_fastq_folders
export SAMPLE_GLOB='EX*'
export HTSEQ_STRANDED=reverse  # Confirm experimentally: yes, no, or reverse.
# Optional: export EISAR_RSCRIPT=/path/to/conda_env/bin/Rscript
