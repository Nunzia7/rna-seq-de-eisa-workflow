#!/usr/bin/env bash
#SBATCH --job-name=eisar_gene_counts
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=48:00:00
#SBATCH --output=eisar_gene_counts_%j.out
#SBATCH --error=eisar_gene_counts_%j.err

set -euo pipefail

: "${GTF_FILE:?Set GTF_FILE to the gene annotation used for STAR}"
project_dir=${RNASEQ_PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}
rscript=${EISAR_RSCRIPT:-Rscript}
[[ -f "$GTF_FILE" && -f "$project_dir/samples.csv" ]] || {
  echo "Missing GTF_FILE or samples.csv" >&2; exit 1;
}
command -v "$rscript" >/dev/null || { echo "Rscript is unavailable: $rscript" >&2; exit 1; }
export EISAR_THREADS=${SLURM_CPUS_PER_TASK:-8}

"$rscript" -e '
  packages <- c("eisaR", "GenomicFeatures", "GenomicRanges", "GenomicAlignments",
                "Rsamtools", "SummarizedExperiment", "BiocParallel", "AnnotationDbi")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
'
"$rscript" "$project_dir/scripts/eisar_gene_counts.R" "$project_dir" "$GTF_FILE"
