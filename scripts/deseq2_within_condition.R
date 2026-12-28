#!/usr/bin/env Rscript

# Compare treatment with control separately within each condition. This script uses
# ~ Treatment in each subset; it does not test a condition-by-treatment interaction.

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(ComplexHeatmap)
  library(grid)
})

set.seed(1234)


args <- commandArgs(trailingOnly = TRUE)
project_dir <- normalizePath(Sys.getenv("RNASEQ_PROJECT_DIR", unset = "."), mustWork = TRUE)
if (!file.exists(file.path(project_dir, "samples.csv"))) stop("Missing samples.csv")
out_dir <- file.path(project_dir, "deseq2_within_condition")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("Project directory: ", project_dir)
message("Output directory: ", out_dir)

input_table <- read.table(
  file.path(project_dir, "samples.csv"),
  header = TRUE,
  sep = ";",
  stringsAsFactors = FALSE,
  strip.white = TRUE,
  fileEncoding = "UTF-8-BOM",
  check.names = FALSE
)
colnames(input_table) <- gsub("^\\ufeff", "", colnames(input_table))

stopifnot(all(c("Sample", "Condition", "Treatment") %in% colnames(input_table)))

input_table <- input_table %>%
  mutate(
    Sample = trimws(Sample),
    Condition = factor(trimws(Condition)),
    Treatment = factor(trimws(Treatment)),
    Group = paste(Condition, Treatment, sep = "_")
  )

if ("Batch" %in% names(input_table)) {
  input_table$Batch <- factor(trimws(as.character(input_table$Batch)))
}

choose_deseq2_design <- function(sample_table, base_design = ~ Treatment,
                                batch_design = ~ Batch + Treatment) {
  if (!("Batch" %in% colnames(sample_table)) ||
      length(unique(sample_table$Batch)) < 2L) {
    return(base_design)
  }

  design_matrix <- model.matrix(batch_design, data = sample_table)
  if (qr(design_matrix)$rank < ncol(design_matrix)) {
    warning(
      "using ", deparse(base_design), " instead of ", deparse(batch_design), "."
    )
    return(base_design)
  }

  batch_design
}

read_count_file <- function(sample_id) {
  count_file <- file.path(project_dir, "data", sample_id, paste0(sample_id, "_counts.txt"))

  if (!file.exists(count_file)) {
    stop("Count file not found: ", count_file)
  }

  read.table(
    count_file,
    header = FALSE,
    sep = "\t",
    col.names = c("gene", sample_id),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

message("Reading count files...")
count_list <- lapply(input_table$Sample, read_count_file)

gene_ids_identical <- all(vapply(
  count_list,
  function(x) identical(x$gene, count_list[[1]]$gene),
  logical(1)
))

if (!gene_ids_identical) {
  stop("Gene IDs are not in the same order in all count files.")
}

count_matrix <- count_list %>%
  reduce(full_join, by = "gene") %>%
  column_to_rownames("gene") %>%
  as.matrix()

storage.mode(count_matrix) <- "integer"
# HTSeq's __* rows are assignment diagnostics, not genes.
count_matrix <- count_matrix[!startsWith(rownames(count_matrix), "__"), , drop = FALSE]
count_matrix <- count_matrix[, input_table$Sample, drop = FALSE]

write.csv(count_matrix, file.path(out_dir, "raw_count_matrix.csv"))

make_ma_plot <- function(res, title, output_file) {
  plot_df <- as.data.frame(res) %>%
    filter(is.finite(baseMean), is.finite(log2FoldChange)) %>%
    mutate(
      significant = !is.na(padj) & padj < 0.05,
      baseMean_plot = pmax(baseMean, 1e-3)
    )

  lfc_lim <- suppressWarnings(quantile(abs(plot_df$log2FoldChange), 0.995, na.rm = TRUE))
  if (is.na(lfc_lim) || !is.finite(lfc_lim)) {
    lfc_lim <- 2
  }
  lfc_lim <- min(max(lfc_lim, 2), 10)

  p <- ggplot(plot_df, aes(x = baseMean_plot, y = log2FoldChange)) +
    geom_point(data = filter(plot_df, !significant), color = "grey45", alpha = 0.65, size = 1.4) +
    geom_point(data = filter(plot_df, significant), color = "#d73027", alpha = 0.9, size = 1.8) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
    scale_x_log10() +
    coord_cartesian(ylim = c(-lfc_lim, lfc_lim)) +
    theme_bw(base_size = 14) +
    labs(
      title = title,
      x = "mean of normalized counts",
      y = "log2 fold change",
      caption = "Red: padj < 0.05"
    )

  ggsave(output_file, p, width = 9, height = 7, device = "pdf")
  invisible(p)
}

make_volcano_plot <- function(res_df, title, output_file) {
  plot_df <- res_df %>%
    mutate(
      significant = !is.na(padj) & padj < 0.05,
      neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
      label = if_else(significant & rank(padj, ties.method = "first") <= 15, gene, NA_character_)
    )

  p <- ggplot(plot_df, aes(x = log2FoldChange, y = neg_log10_padj, color = significant)) +
    geom_point(alpha = 0.55, size = 0.8, na.rm = TRUE) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_text_repel(aes(label = label), size = 3, max.overlaps = Inf, na.rm = TRUE) +
    scale_color_manual(values = c(`FALSE` = "grey70", `TRUE` = "#d73027")) +
    theme_bw() +
    labs(
      title = title,
      x = "log2 fold change",
      y = "-log10 adjusted p-value",
      color = "padj < 0.05"
    )

  ggsave(output_file, p, width = 8, height = 6, device = "pdf")
  invisible(p)
}

make_top_gene_heatmap <- function(vsd, res_df, contrast_label, treatment_condition, cell_line_out_dir, n_top = 50) {
  top_genes <- res_df %>%
    filter(!is.na(padj)) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    slice_head(n = n_top) %>%
    pull(gene)

  if (length(top_genes) < 2) {
    warning("Not enough genes for heatmap: ", contrast_label)
    return(invisible(NULL))
  }

  samples_keep <- colData(vsd)$Treatment %in% c("control", treatment_condition)

  if (sum(samples_keep) < 2) {
    warning(
      "Skipping heatmap for ", contrast_label,
      ": fewer than two samples found for conditions control and ", treatment_condition, "."
    )
    return(invisible(NULL))
  }

  sample_order <- order(
    factor(
      colData(vsd)$Treatment[samples_keep],
      levels = c("control", treatment_condition)
    ),
    colnames(vsd)[samples_keep]
  )

  mat <- assay(vsd)[top_genes, samples_keep, drop = FALSE]
  mat <- mat[, sample_order, drop = FALSE]
  mat <- mat - rowMeans(mat)


  annotation_col <- as.data.frame(
    colData(vsd)[samples_keep, "Treatment", drop = FALSE]
  )
  annotation_col <- annotation_col[sample_order, , drop = FALSE]

  condition_runs <- rle(as.character(annotation_col$Treatment))
  gaps_col <- head(cumsum(condition_runs$lengths), -1)

  heatmap_file <- file.path(cell_line_out_dir, paste0("heatmap_top", length(top_genes), "_", contrast_label, ".pdf"))

  pheatmap::pheatmap(
    mat,
    annotation_col = annotation_col,
    color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(255),
    cluster_cols = FALSE,
    gaps_col = gaps_col,
    main = paste0(
      "Top ", length(top_genes), " DE genes: ", contrast_label
    ),
    fontsize_row = 7,
    fontsize_col = 9,
    border_color = NA,
    filename = heatmap_file,
    width = 9,
    height = 10
  )
}

make_complexheatmap_clusters <- function(
  vsd,
  res_df,
  contrast_label,
  treatment_condition,
  cell_line_out_dir,
  n_top = 500,
  n_clusters = 2,
  run_enrichr = FALSE
) {
  sig_genes <- res_df %>%
    filter(!is.na(padj), padj < 0.05) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    pull(gene)

  if (length(sig_genes) >= 2) {
    genes_use <- head(sig_genes, n_top)
    gene_selection_label <- "padj005"
  } else {
    genes_use <- res_df %>%
      filter(!is.na(padj)) %>%
      arrange(padj, desc(abs(log2FoldChange))) %>%
      slice_head(n = n_top) %>%
      pull(gene)
    gene_selection_label <- paste0("top", length(genes_use))
  }

  genes_use <- intersect(genes_use, rownames(vsd))

  if (length(genes_use) < 2) {
    warning("Not enough genes for ComplexHeatmap: ", contrast_label)
    return(invisible(NULL))
  }

  samples_keep <- colData(vsd)$Treatment %in% c("control", treatment_condition)
  if (sum(samples_keep) < 2) {
    warning(
      "Skipping ComplexHeatmap for ", contrast_label,
      ": fewer than two samples found for conditions control and ", treatment_condition, "."
    )
    return(invisible(NULL))
  }

  sample_order <- order(
    factor(
      colData(vsd)$Treatment[samples_keep],
      levels = c("control", treatment_condition)
    ),
    colnames(vsd)[samples_keep]
  )

  mat <- assay(vsd)[genes_use, samples_keep, drop = FALSE]
  mat <- mat[, sample_order, drop = FALSE]
  mat <- t(scale(t(mat)))
  mat[is.na(mat)] <- 0

  annotation_col <- as.data.frame(colData(vsd)[samples_keep, c("Treatment"), drop = FALSE])
  annotation_col <- annotation_col[sample_order, , drop = FALSE]

  condition_colors <- c( "control" = "#1f78b4", "treatment" = "#e31a1c")
  #batch_colors <- setNames(
  #  brewer.pal(max(3, nlevels(droplevels(annotation_col$Batch))), "Set2")[seq_len(nlevels(droplevels(annotation_col$Batch)))],
  #  levels(droplevels(annotation_col$Batch))
  #)

  col_annotation <- HeatmapAnnotation(
    df = annotation_col,
    col = list(
      Treatment = condition_colors[names(condition_colors) %in% levels(droplevels(annotation_col$Treatment))]
    )
  )

  ht <- Heatmap(
    mat,
    name = "Z-score",
    top_annotation = col_annotation,
    clustering_distance_rows = "euclidean",
    clustering_method_rows = "ward.D2",
    cluster_columns = FALSE,
    row_km = min(n_clusters, nrow(mat)),
    cluster_row_slices = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_split = factor(
      annotation_col$Treatment,
      levels = c("control", treatment_condition)
    ),
    column_title = paste0(contrast_label, " - ", gene_selection_label),
    use_raster = FALSE
  )

  heatmap_pdf <- file.path(
    cell_line_out_dir,
    paste0("ComplexHeatmap_clusters_", gene_selection_label, "_", contrast_label, ".pdf")
  )
  pdf(heatmap_pdf, width = 12, height = 10)
  ht_drawn <- draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  dev.off()

  cluster_dir <- file.path(cell_line_out_dir, paste0("clusters_", gene_selection_label, "_", contrast_label))
  dir.create(cluster_dir, showWarnings = FALSE, recursive = TRUE)

  row_clusters <- row_order(ht_drawn)
  cluster_gene_lists <- list()

  for (cluster_name in names(row_clusters)) {
    cluster_genes <- rownames(mat)[row_clusters[[cluster_name]]]
    cluster_gene_lists[[cluster_name]] <- cluster_genes

    cluster_df <- res_df %>%
      filter(gene %in% cluster_genes) %>%
      mutate(Cluster = cluster_name) %>%
      select(Cluster, gene, log2FoldChange, padj, pvalue, baseMean, everything())

    write.csv(
      cluster_df,
      file.path(cluster_dir, paste0("cluster_", cluster_name, "_genes.csv")),
      row.names = FALSE
    )
  }

  if (isTRUE(run_enrichr)) {
    enrichr_dbs <- c(
      "GO_Molecular_Function_2021",
      "GO_Cellular_Component_2021",
      "GO_Biological_Process_2021",
      "MSigDB_Hallmark_2020",
      "KEGG_2021_Human",
      "Reactome_2016"
    )

    enrichr_dir <- file.path(cluster_dir, "enrichr")
    dir.create(enrichr_dir, showWarnings = FALSE, recursive = TRUE)

    enrichr_results <- tryCatch(
      {
        lapply(names(cluster_gene_lists), function(cluster_name) {
          genes <- cluster_gene_lists[[cluster_name]]
          if (length(genes) < 2) {
            return(NULL)
          }

          enriched <- enrichR::enrichr(genes, enrichr_dbs)

          for (db_name in names(enriched)) {
            write.csv(
              enriched[[db_name]],
              file.path(enrichr_dir, paste0("cluster_", cluster_name, "_", db_name, ".csv")),
              row.names = FALSE
            )
          }

          enriched
        })
      },
      error = function(e) {
        warning("EnrichR failed for ", contrast_label, ": ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(enrichr_results)) {
      names(enrichr_results) <- names(cluster_gene_lists)

      cluster_top_terms <- vapply(
        names(cluster_gene_lists),
        function(cluster_name) {
          enriched_cluster <- enrichr_results[[cluster_name]]
          if (is.null(enriched_cluster)) {
            return("No EnrichR result")
          }

          top_terms <- unlist(lapply(enrichr_dbs, function(db_name) {
            db_res <- enriched_cluster[[db_name]]
            if (is.null(db_res) || nrow(db_res) == 0 || !("Adjusted.P.value" %in% colnames(db_res))) {
              return(character(0))
            }
            db_res %>%
              arrange(Adjusted.P.value) %>%
              filter(!is.na(Adjusted.P.value), Adjusted.P.value < 0.05) %>%
              slice_head(n = 1) %>%
              pull(Term)
          }))

          top_terms <- unique(top_terms)
          if (length(top_terms) == 0) {
            return("No significant EnrichR terms")
          }

          paste(head(top_terms, 4), collapse = "\n")
        },
        character(1)
      )

      cluster_order <- names(row_clusters)
      row_index_ordered <- unlist(row_clusters[cluster_order], use.names = FALSE)
      mat_annotated <- mat[row_index_ordered, , drop = FALSE]
      row_split_annotated <- factor(
        rep(cluster_order, lengths(row_clusters[cluster_order])),
        levels = cluster_order
      )
      cluster_labels_annotated <- paste0(
        "Cluster ", cluster_order, "\n",
        cluster_top_terms[cluster_order]
      )

      ht_annotated <- Heatmap(
        mat_annotated,
        name = "Z-score",
        top_annotation = col_annotation,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        row_split = row_split_annotated,
        cluster_row_slices = FALSE,
        show_row_names = FALSE,
        show_column_names = TRUE,
        column_split = factor(
          annotation_col$Treatment,
          levels = c("control", treatment_condition)
        ),
        column_title = paste0(contrast_label, " - ", gene_selection_label, " annotated"),
        use_raster = FALSE
      ) + rowAnnotation(
        enrichment = anno_empty(
          border = FALSE,
          width = unit(190, "mm") + unit(4, "mm")
        ),
        show_annotation_name = FALSE
      )

      annotated_heatmap_pdf <- file.path(
        cell_line_out_dir,
        paste0("ComplexHeatmap_clusters_", gene_selection_label, "_", contrast_label, "_annotated_enrichr.pdf")
      )
      pdf(annotated_heatmap_pdf, width = 24, height = 12)
      draw(ht_annotated, heatmap_legend_side = "right", annotation_legend_side = "right")

      for (i in seq_along(cluster_order)) {
        decorate_annotation("enrichment", slice = i, {
          grid.rect(
            x = 0,
            width = unit(2, "mm"),
            gp = gpar(fill = i, col = NA),
            just = "left"
          )
          grid.text(
            cluster_labels_annotated[[i]],
            x = unit(5, "mm"),
            just = "left",
            gp = gpar(fontsize = 11)
          )
        })
      }
      dev.off()
    }
  }

  invisible(list(
    heatmap_file = heatmap_pdf,
    cluster_dir = cluster_dir,
    clusters = cluster_gene_lists
  ))
}

run_cell_line_deseq2 <- function(condition, analysis_name, use_batch_correction) {
  message("\nRunning DESeq2 for cell line: ", condition, " [", analysis_name, "]")

  analysis_out_dir <- file.path(out_dir, analysis_name)
  cell_line_out_dir <- file.path(analysis_out_dir, condition)
  dir.create(cell_line_out_dir, showWarnings = FALSE, recursive = TRUE)

  sample_table <- input_table %>%
    filter(Condition == condition) %>%
    droplevels() %>%
    as.data.frame()

  if (nrow(sample_table) == 0) {
    stop("No samples found for cell line: ", condition)
  }

  condition_counts <- table(sample_table$Treatment)

  samples_use <- sample_table$Sample
  count_matrix_use <- count_matrix[, samples_use, drop = FALSE]

  rownames(sample_table) <- sample_table$Sample
  if (!identical(colnames(count_matrix_use), rownames(sample_table))) {
    stop("Sample order mismatch between count matrix and sample table for ", condition)
  }

  design_formula <- if (use_batch_correction) {
    choose_deseq2_design(sample_table)
  } else {
    ~ Treatment
  }
  message("  DESeq2 design: ", deparse(design_formula))

  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix_use,
    colData = sample_table,
    design = design_formula
  )

  smallest_group_size <- min(table(dds$Treatment))
  keep <- rowSums(counts(dds) >= 10) >= smallest_group_size

  message(
    condition, ": retained ", sum(keep), " genes out of ", length(keep),
    " after filtering (counts >= 10 in at least ", smallest_group_size, " samples)."
  )

  if (sum(keep) < 2) {
    stop("Too few genes retained after filtering for ", condition)
  }

  dds <- dds[keep, ]
  dds <- DESeq(dds)

  normalized_counts <- counts(dds, normalized = TRUE)
  write.csv(
    normalized_counts,
    file.path(cell_line_out_dir, paste0("normalized_counts_", analysis_name, "_", condition, ".csv"))
  )

  vsd <- vst(dds, blind = FALSE)

  if (use_batch_correction) {
    assay(vsd) <- batch_correct_vst_assay(assay(vsd), sample_table)
  }

  write.csv(
    assay(vsd),
    file.path(cell_line_out_dir, paste0("vst_counts_", analysis_name, "_", condition, ".csv"))
  )

  contrast_summary <- tibble()
  contrast_conditions <- c("treatment")

  for (condition_name in contrast_conditions) {
    contrast_label <- paste0(condition_name, "_vs_control")
    message("  Contrast: ", contrast_label)

    res <- results(dds, contrast = c("Treatment", condition_name, "control"))
    res_df <- as.data.frame(res) %>%
      rownames_to_column("gene") %>%
      arrange(padj, pvalue)

    out_csv <- file.path(cell_line_out_dir, paste0("DESeq2_results_", analysis_name, "_", condition, "_", contrast_label, ".csv"))
    write.csv(res_df, out_csv, row.names = FALSE)

    sig_df <- res_df %>%
      filter(!is.na(padj), padj < 0.05)

    sig_csv <- file.path(cell_line_out_dir, paste0("DESeq2_significant_padj005_", analysis_name, "_", condition, "_", contrast_label, ".csv"))
    write.csv(sig_df, sig_csv, row.names = FALSE)

    make_ma_plot(
      res,
      title = paste0(condition, " - ", condition_name, " vs control [", analysis_name, "]"),
      output_file = file.path(cell_line_out_dir, paste0("MAplot_", analysis_name, "_", condition, "_", contrast_label, ".pdf"))
    )

    make_volcano_plot(
      res_df,
      title = paste0(condition, " - ", condition_name, " vs control [", analysis_name, "]"),
      output_file = file.path(cell_line_out_dir, paste0("volcano_", analysis_name, "_", condition, "_", contrast_label, ".pdf"))
    )

    make_top_gene_heatmap(vsd, res_df, contrast_label, condition_name, cell_line_out_dir)

    #n_clusters_condition <- complexheatmap_n_clusters_by_cell_line_condition %>%
    #  filter(Cell_line == condition, Condition == condition_name) %>%
    #  pull(n_clusters)

    #if (length(n_clusters_condition) == 0 || is.na(n_clusters_condition[[1]])) {
    #  n_clusters_condition <- 2
    #} else {
    #  n_clusters_condition <- n_clusters_condition[[1]]
    #}

    n_clusters_condition <- 2

    make_complexheatmap_clusters(
      vsd,
      res_df,
      contrast_label,
      condition_name,
      cell_line_out_dir,
      n_clusters = n_clusters_condition
    )

    contrast_summary <- bind_rows(
      contrast_summary,
      tibble(
        Cell_line = condition,
        Analysis = analysis_name,
        Batch_correction = use_batch_correction,
        Design = deparse(design_formula),
        Contrast = contrast_label,
        Reference = "control",
        Treatment = condition_name,
        genes_tested = nrow(res_df),
        significant_padj_0_05 = nrow(sig_df),
        up_in_treatment_padj_0_05 = sum(sig_df$log2FoldChange > 0, na.rm = TRUE),
        down_in_treatment_padj_0_05 = sum(sig_df$log2FoldChange < 0, na.rm = TRUE),
        result_file = out_csv,
        significant_file = sig_csv
      )
    )
  }

  write.csv(
    contrast_summary,
    file.path(cell_line_out_dir, paste0("DESeq2_summary_", analysis_name, "_", condition, ".csv")),
    row.names = FALSE
  )

  list(dds = dds, vsd = vsd, summary = contrast_summary)
}

analysis_configs <- tibble(
  analysis_name = c("no_batch_correction"),
  use_batch_correction = c(FALSE)
)

results_by_analysis <- lapply(seq_len(nrow(analysis_configs)), function(i) {
  analysis_name <- analysis_configs$analysis_name[[i]]
  use_batch_correction <- analysis_configs$use_batch_correction[[i]]

  results_by_cell_line <- lapply(
    c("condition1", "condition2", "condition3", "condition4"),
    run_cell_line_deseq2,
    analysis_name = analysis_name,
    use_batch_correction = use_batch_correction
  )
  names(results_by_cell_line) <- c("condition1", "condition2", "condition3", "condition4")

  all_summaries_analysis <- bind_rows(lapply(results_by_cell_line, `[[`, "summary"))
  write.csv(
    all_summaries_analysis,
    file.path(out_dir, analysis_name, paste0("DESeq2_summary_all_cell_lines_", analysis_name, ".csv")),
    row.names = FALSE
  )

  results_by_cell_line
})
names(results_by_analysis) <- analysis_configs$analysis_name

all_summaries <- bind_rows(lapply(results_by_analysis, function(results_by_cell_line) {
  bind_rows(lapply(results_by_cell_line, `[[`, "summary"))
}))

write.csv(
  all_summaries,
  file.path(out_dir, "DESeq2_summary_all_cell_lines.csv"),
  row.names = FALSE
)

message("\nAnalysis complete. Summary:")
print(all_summaries)
message("\nResults written to: ", out_dir)
