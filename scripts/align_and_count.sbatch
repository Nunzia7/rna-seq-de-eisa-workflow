#!/usr/bin/env bash
#SBATCH --job-name=rnaseq_align_count
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=48:00:00
#SBATCH --output=align_count_%j.out
#SBATCH --error=align_count_%j.err

set -euo pipefail

# Export these variables when submitting from the project root; keep paths local.
: "${FASTQ_DIR:?Set FASTQ_DIR to the directory containing sample folders}"
: "${SAMPLE_GLOB:?Set SAMPLE_GLOB to a sample-folder pattern}"
: "${STAR_INDEX_DIR:?Set STAR_INDEX_DIR to the STAR reference index}"
: "${GTF_FILE:?Set GTF_FILE to the matching gene annotation}"
: "${HTSEQ_STRANDED:?Set HTSEQ_STRANDED to yes, no, or reverse after checking the library}"
project_dir=${RNASEQ_PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}
[[ "$HTSEQ_STRANDED" =~ ^(yes|no|reverse)$ ]] || { echo "Invalid HTSEQ_STRANDED" >&2; exit 1; }
[[ -d "$FASTQ_DIR" && -f "$STAR_INDEX_DIR/genomeParameters.txt" && -f "$GTF_FILE" ]] || {
  echo "Missing FASTQ directory, STAR index, or GTF" >&2; exit 1;
}
for tool in STAR samtools htseq-count zcat; do
  command -v "$tool" >/dev/null || { echo "Missing command: $tool" >&2; exit 1; }
done

mkdir -p "$project_dir/data"
mapfile -t sample_dirs < <(compgen -G "$FASTQ_DIR/$SAMPLE_GLOB" || true)
(( ${#sample_dirs[@]} > 0 )) || { echo "No sample folders match SAMPLE_GLOB" >&2; exit 1; }

for sample_dir in "${sample_dirs[@]}"; do
  [[ -d "$sample_dir" ]] || { echo "Not a sample directory: $sample_dir" >&2; exit 1; }
  sample=$(basename "$sample_dir")
  out_dir="$project_dir/data/$sample"
  [[ ! -e "$out_dir" ]] || { echo "Output already exists: $out_dir" >&2; exit 1; }
  mkdir -p "$out_dir"

  # zcat creates plain FASTQ files despite the .fastq.gz source extension.
  shopt -s nullglob
  r1=( "$sample_dir"/*_L*_R1_*.fastq.gz )
  r2=( "$sample_dir"/*_L*_R2_*.fastq.gz )
  shopt -u nullglob
  (( ${#r1[@]} > 0 && ${#r1[@]} == ${#r2[@]} )) || {
    echo "Missing or unmatched FASTQ mates for $sample" >&2; exit 1;
  }
  for mate1 in "${r1[@]}"; do
    mate2=${mate1/_R1_/_R2_}
    [[ -f "$mate2" ]] || { echo "Missing mate for $mate1" >&2; exit 1; }
  done
  zcat "${r1[@]}" > "$out_dir/${sample}_R1.fastq"
  zcat "${r2[@]}" > "$out_dir/${sample}_R2.fastq"

  STAR --genomeDir "$STAR_INDEX_DIR" \
    --readFilesIn "$out_dir/${sample}_R1.fastq" "$out_dir/${sample}_R2.fastq" \
    --outFileNamePrefix "$out_dir/${sample}_" \
    --runThreadN "${SLURM_CPUS_PER_TASK:-16}"
  rm -- "$out_dir/${sample}_R1.fastq" "$out_dir/${sample}_R2.fastq"

  samtools sort -@ "${SLURM_CPUS_PER_TASK:-16}" \
    -o "$out_dir/${sample}_Aligned.out.sorted.bam" \
    "$out_dir/${sample}_Aligned.out.sam"
  samtools index "$out_dir/${sample}_Aligned.out.sorted.bam"
  rm -- "$out_dir/${sample}_Aligned.out.sam"

  # HTSeq counts are separate from the exon/intron counts used by eisaR.
  htseq-count -f bam -r pos -m union -s "$HTSEQ_STRANDED" \
    -t exon -i gene_id "$out_dir/${sample}_Aligned.out.sorted.bam" "$GTF_FILE" \
    > "$out_dir/${sample}_counts.txt"
  echo "Completed $sample"
done
