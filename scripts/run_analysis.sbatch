#!/usr/bin/env bash
#SBATCH --job-name=rnaseq_analysis
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=analysis_%j.out
#SBATCH --error=analysis_%j.err

set -euo pipefail
: "${ANALYSIS_STEP:?Set ANALYSIS_STEP to qc, deseq2_within, or deseq2_vs_reference}"
project_dir=${RNASEQ_PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}
export RNASEQ_PROJECT_DIR="$project_dir"
cd "$project_dir"
[[ -f samples.csv ]] || { echo "Missing samples.csv" >&2; exit 1; }

case "$ANALYSIS_STEP" in
  qc) Rscript -e 'rmarkdown::render("scripts/qc_pca.Rmd")' ;;
  deseq2_within) Rscript scripts/deseq2_within_condition.R ;;
  deseq2_vs_reference) Rscript scripts/deseq2_vs_reference.R ;;
  *) echo "Unknown ANALYSIS_STEP: $ANALYSIS_STEP" >&2; exit 1 ;;
esac
