#!/usr/bin/env Rscript

# EISA on paired-end BAMs with gene-level exon and gene-body counts.
# Existing STAR BAMs are counted with GenomicAlignments instead of QuasR qCount.
# This counts paired fragments once per gene; no realignment is done.
# Usage: Rscript scripts/eisar_gene_counts.R PROJECT_DIR ANNOTATION_GTF

suppressPackageStartupMessages({
  library(eisaR)
  library(GenomicFeatures)
  library(GenomicRanges)
  library(GenomicAlignments)
  library(Rsamtools)
  library(SummarizedExperiment)
  library(BiocParallel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Expected PROJECT_DIR and ANNOTATION_GTF")
project_dir <- normalizePath(args[[1]], mustWork = TRUE)
gtf_file <- normalizePath(args[[2]], mustWork = TRUE)
out_dir <- file.path(project_dir, "eisaR_gene_counts")
metadata_file <- file.path(project_dir, "samples.csv")
data_dir <- file.path(project_dir, "data")
n_threads <- as.integer(Sys.getenv("EISAR_THREADS", "8"))
if (is.na(n_threads) || n_threads < 1L) stop("EISAR_THREADS must be positive")
if (!file.exists(metadata_file) || !dir.exists(data_dir)) stop("Missing metadata or data/")
if (file.exists(out_dir)) stop("Output path already exists: ", out_dir)

samples <- read.table(metadata_file, header = TRUE, sep = ";",
                      stringsAsFactors = FALSE, strip.white = TRUE,
                      fileEncoding = "UTF-8-BOM", check.names = FALSE)
names(samples) <- sub("^\ufeff", "", names(samples))
required <- c("Sample", "Condition", "Treatment")
if (!all(required %in% names(samples))) stop("Missing metadata columns")
samples[required] <- lapply(samples[required], function(x) trimws(as.character(x)))
if (anyNA(samples[required]) || any(samples[required] == "") ||
    anyDuplicated(samples$Sample)) stop("Invalid or duplicated sample metadata")
samples$Group <- paste(samples$Condition, samples$Treatment, sep = "_")
expected_groups <- as.vector(outer(c("condition1", "condition2", "condition3", "condition4"),
                                   c("control", "treatment"), paste, sep = "_"))
if (!setequal(samples$Group, expected_groups) ||
    any(table(samples$Group) != 3L)) stop("Expected eight groups of three samples")
samples$bam_file <- file.path(data_dir, samples$Sample,
                              paste0(samples$Sample, "_Aligned.out.sorted.bam"))
samples$bai_file <- paste0(samples$bam_file, ".bai")
if (any(!file.exists(samples$bam_file)) || any(!file.exists(samples$bai_file))) {
  stop("Missing BAM or BAI for at least one sample")
}

contrasts <- data.frame(
  Family = c(rep("treatment_vs_control_within_condition", 4L), rep("six_vs_condition1_control", 6L)),
  Target = c(paste0(c("condition1", "condition2", "condition3", "condition4"), "_treatment"),
             "condition2_control", "condition2_treatment", "condition3_control", "condition3_treatment", "condition4_control", "condition4_treatment"),
  Reference = c(paste0(c("condition1", "condition2", "condition3", "condition4"), "_control"), rep("condition1_control", 6L))
)
contrasts$Contrast <- paste(contrasts$Target, "vs", contrasts$Reference, sep = "_")

if (!dir.create(out_dir)) stop("Could not create fresh output directory: ", out_dir)
write.csv(samples, file.path(out_dir, "sample_table.csv"), row.names = FALSE)
write.csv(contrasts, file.path(out_dir, "contrasts.csv"), row.names = FALSE)
writeLines(c(paste("GTF:", gtf_file),
             "Counter: summarizeOverlaps on GRangesList grouped by gene",
             "strandedData: FALSE; ignore.strand: TRUE",
             "singleEnd: FALSE; fragments: TRUE",
             paste("Threads:", n_threads)),
           file.path(out_dir, "run_parameters.txt"))

message("Building TxDb and exon/gene-body regions")
txdb <- GenomicFeatures::makeTxDbFromGFF(gtf_file)
AnnotationDbi::saveDb(txdb, file.path(out_dir, "txdb_from_annotation.sqlite"))
regions <- eisaR::getRegionsFromTxDb(txdb, strandedData = FALSE)

# One GRangesList element per gene prevents multi-exon reads being summed twice.
# Counting paired fragments without strand is appropriate only after checking
# the library and the intended treatment of overlapping antisense genes.
exon_by_gene <- split(regions$exons, names(regions$exons))
body_by_gene <- split(regions$genebodies, names(regions$genebodies))
if (!setequal(names(exon_by_gene), names(body_by_gene))) {
  stop("Exon and gene-body regions have different gene identifiers")
}
body_by_gene <- body_by_gene[names(exon_by_gene)]
bam_files <- Rsamtools::BamFileList(samples$bam_file, yieldSize = 2000000)
names(bam_files) <- samples$Sample

count_by_gene <- function(features, label) {
  message("Counting ", label, " for ", length(bam_files), " BAMs")
  se <- GenomicAlignments::summarizeOverlaps(
    features, bam_files, mode = "Union", singleEnd = FALSE, fragments = TRUE,
    # Ambiguous overlaps may contribute to each gene; review loci of interest.
    ignore.strand = TRUE, inter.feature = FALSE,
    BPPARAM = BiocParallel::MulticoreParam(workers = n_threads)
  )
  counts <- SummarizedExperiment::assay(se)
  rownames(counts) <- names(features)
  colnames(counts) <- samples$Sample
  counts
}

cnt_exon <- count_by_gene(exon_by_gene, "exons")
cnt_body <- count_by_gene(body_by_gene, "gene bodies")
stopifnot(identical(dimnames(cnt_exon), dimnames(cnt_body)))
cnt_intron <- cnt_body - cnt_exon

# The vignette subtracts directly. Drop genes with negative differences instead
# of silently replacing them by zero; exon regions can extend beyond gene bodies.
negative <- rowSums(cnt_intron < 0L) > 0L
write.csv(data.frame(gene = rownames(cnt_intron)[negative]),
          file.path(out_dir, "genes_with_negative_intron_difference.csv"), row.names = FALSE)
message("Dropping ", sum(negative), " genes with negative intron differences")
cnt_exon <- cnt_exon[!negative, , drop = FALSE]
cnt_body <- cnt_body[!negative, , drop = FALSE]
cnt_intron <- cnt_intron[!negative, , drop = FALSE]
if (nrow(cnt_exon) < 2L) stop("Too few genes after checking intron counts")

saveRDS(list(exon = cnt_exon, intron = cnt_intron, genebody = cnt_body),
        file.path(out_dir, "count_matrices.rds"))
for (label in c("exon", "intron", "genebody")) {
  counts <- switch(label, exon = cnt_exon, intron = cnt_intron, genebody = cnt_body)
  write.csv(data.frame(gene = rownames(counts), counts, check.names = FALSE),
            file.path(out_dir, paste0(label, "_counts_all_samples.csv")), row.names = FALSE)
}

run_one <- function(family, target, reference, label) {
  selected <- samples[samples$Group %in% c(reference, target), ]
  selected <- selected[order(match(selected$Group, c(reference, target)),
                             selected$Sample), ]
  if (nrow(selected) != 6L || any(table(selected$Group) != 3L)) {
    stop("Expected three replicates per group for ", label)
  }
  ex <- cnt_exon[, selected$Sample, drop = FALSE]
  intr <- cnt_intron[, selected$Sample, drop = FALSE]
  condition <- factor(selected$Group, levels = c(reference, target))
  message("Running eisaR: ", label)
  result <- eisaR::runEISA(ex, intr, condition, modelSamples = TRUE,
                          geneSelection = "filterByExpr", statFramework = "QLF",
                          effects = "predFC", sizeFactor = "exon")

  contrast_dir <- file.path(out_dir, family, label)
  dir.create(contrast_dir, recursive = TRUE)
  write.csv(selected, file.path(contrast_dir, "sample_table.csv"), row.names = FALSE)
  saveRDS(result, file.path(contrast_dir, "eisaR_result.rds"))
  ids <- rownames(result$contrasts)
  result_df <- data.frame(gene = ids, as.data.frame(result$contrasts),
                          as.data.frame(result$tab.ExIn[ids, , drop = FALSE]),
                          check.names = FALSE)
  result_df <- result_df[order(result_df$FDR, result_df$PValue, na.last = TRUE), ]
  write.csv(result_df, file.path(contrast_dir, "eisaR_results.csv"), row.names = FALSE)
  significant <- result_df[!is.na(result_df$FDR) & result_df$FDR < 0.05, ]
  write.csv(significant, file.path(contrast_dir, "eisaR_significant_ExIn_FDR005.csv"),
            row.names = FALSE)
  grDevices::pdf(file.path(contrast_dir, "eisaR_plot.pdf"), width = 7, height = 6)
  tryCatch({
    plot <- eisaR::plotEISA(result, contrast = "ExIn", maxFDR = 0.05)
    if (inherits(plot, "ggplot")) print(plot)
  }, finally = grDevices::dev.off())
  data.frame(Family = family, Contrast = label, n_samples = nrow(selected),
             n_genes_input = nrow(ex), n_genes_quantifiable = nrow(result$contrasts),
             n_significant_ExIn_FDR005 = nrow(significant))
}

summary_rows <- vector("list", nrow(contrasts))
for (i in seq_len(nrow(contrasts))) {
  summary_rows[[i]] <- run_one(contrasts$Family[i], contrasts$Target[i],
                               contrasts$Reference[i], contrasts$Contrast[i])
  write.csv(do.call(rbind, summary_rows[seq_len(i)]),
            file.path(out_dir, "eisaR_summary.csv"), row.names = FALSE)
}
message("Completed ", nrow(contrasts), " contrasts: ", out_dir)
