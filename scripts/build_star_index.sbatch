#!/usr/bin/env bash
#SBATCH --job-name=star_index
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --time=48:00:00
#SBATCH --output=star_index_%j.out
#SBATCH --error=star_index_%j.err

set -euo pipefail

: "${GENOME_FASTA:?Set GENOME_FASTA to the reference FASTA}"
: "${GTF_FILE:?Set GTF_FILE to the matching gene annotation}"
: "${STAR_INDEX_DIR:?Set STAR_INDEX_DIR to a new output directory}"
: "${STAR_SJDB_OVERHANG:?Set STAR_SJDB_OVERHANG to read length minus one}"
[[ -f "$GENOME_FASTA" && -f "$GTF_FILE" ]] || { echo "Missing FASTA or GTF" >&2; exit 1; }
[[ ! -e "$STAR_INDEX_DIR" ]] || { echo "Index path already exists: $STAR_INDEX_DIR" >&2; exit 1; }
command -v STAR >/dev/null || { echo "STAR is not on PATH" >&2; exit 1; }

mkdir -p "$STAR_INDEX_DIR"
STAR --runThreadN "${SLURM_CPUS_PER_TASK:-16}" \
  --runMode genomeGenerate --genomeDir "$STAR_INDEX_DIR" \
  --genomeFastaFiles "$GENOME_FASTA" --sjdbGTFfile "$GTF_FILE" \
  --sjdbOverhang "$STAR_SJDB_OVERHANG"
[[ -f "$STAR_INDEX_DIR/genomeParameters.txt" ]] || { echo "STAR index incomplete" >&2; exit 1; }
