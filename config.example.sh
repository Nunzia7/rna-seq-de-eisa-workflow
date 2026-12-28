#!/usr/bin/env bash
# Copy to config.local.sh, edit the paths, and source it from the project root.
export RNASEQ_PROJECT_DIR="$PWD"
export GENOME_FASTA=/path/to/reference.fa
export GTF_FILE=/path/to/genes.gtf
export STAR_INDEX_DIR="$RNASEQ_PROJECT_DIR/references/STAR_index"
export STAR_SJDB_OVERHANG=  # Set to read length minus one before building an index.
export FASTQ_DIR=/path/to/sample_fastq_folders
export SAMPLE_GLOB='EX*'
export HTSEQ_STRANDED=  # Set to yes, no, or reverse after checking library strandness.
# Optional: export EISAR_RSCRIPT=/path/to/conda_env/bin/Rscript
