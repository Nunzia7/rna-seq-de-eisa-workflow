#!/usr/bin/env Rscript

# Compare each non-reference group with condition1_control using pairwise ~ Group models.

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

# ============================================================
# CONFIGURATION
# ============================================================

# Optional Enrichr calls transmit gene lists to an external service.
run_enrichr <- FALSE
n_top_heatmap <- 50
n_top_complexheatmap <- 500
n_gene_clusters <- 2

if (run_enrichr && !requireNamespace("enrichR", quietly = TRUE)) {
  stop("Install enrichR or set run_enrichr <- FALSE.")
}

project_dir <- normalizePath(Sys.getenv("RNASEQ_PROJECT_DIR", unset = "."), mustWork = TRUE)
if (!file.exists(file.path(project_dir, "samples.csv"))) stop("Missing samples.csv")

out_dir <- file.path(
  project_dir,
  "deseq2_vs_condition1_control"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("Project directory: ", project_dir)
message("Output directory: ", out_dir)

# ============================================================
# INPUT TABLE
# ============================================================

input_table <- read.table(
  file.path(project_dir, "samples.csv"),
  header = TRUE,
  sep = ";",
  stringsAsFactors = FALSE,
  strip.white = TRUE,
  fileEncoding = "UTF-8-BOM",
  check.names = FALSE
)

colnames(input_table) <- sub(
  "^\\ufeff", "", colnames(input_table)
)

required_columns <- c("Sample", "Condition", "Treatment")

if (!all(required_columns %in% colnames(input_table))) {
  stop("Input table requires Sample, Condition, and Treatment.")
}

input_table <- input_table %>%
  mutate(
    Sample = trimws(as.character(Sample)),
    Condition = trimws(as.character(Condition)),
    Treatment = trimws(as.character(Treatment)),
    Group = paste(Condition, Treatment, sep = "_")
  )

if (
  anyNA(input_table[, required_columns]) ||
  any(vapply(
    input_table[, required_columns, drop = FALSE],
    function(x) any(x == ""),
    logical(1)
  ))
) {
  stop("Missing metadata in Sample, Condition, or Treatment.")
}

if (anyDuplicated(input_table$Sample)) {
  stop("Duplicate Sample names in the input table.")
}

# ============================================================
# SIX CONTRASTS
# ============================================================

contrasts_to_run <- tibble::tribble(
  ~Target,     ~Reference,
  "condition2_control",   "condition1_control",
  "condition2_treatment",    "condition1_control",
  "condition3_control",   "condition1_control",
  "condition3_treatment",    "condition1_control",
  "condition4_control",  "condition1_control",
  "condition4_treatment",   "condition1_control"
) %>%
  mutate(Contrast = paste0(Target, "_vs_", Reference))

required_groups <- unique(c(
  contrasts_to_run$Target,
  contrasts_to_run$Reference
))

missing_groups <- setdiff(
  required_groups,
  unique(input_table$Group)
)

if (length(missing_groups) > 0) {
  stop("Missing groups: ", paste(missing_groups, collapse = ", "))
}

replicate_counts <- table(
  factor(input_table$Group, levels = required_groups)
)

if (any(replicate_counts != 3)) {
  stop("Exactly three replicates are required for each group.")
}

write.csv(
  contrasts_to_run,
  file.path(out_dir, "contrasts.csv"),
  row.names = FALSE
)

# ============================================================
# READ GENE COUNTS
# Expected files: two columns without a header, gene ID and count
# ============================================================

read_count_file <- function(sample_id) {
  count_file <- file.path(
    project_dir,
    "data",
    sample_id,
    paste0(sample_id, "_counts.txt")
  )

  if (!file.exists(count_file)) {
    stop("Count file not found: ", count_file)
  }

  dat <- read.table(
    count_file,
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = "",
    quote = "",
    colClasses = "character"
  )

  if (ncol(dat) != 2) {
    stop("Expected two columns in: ", count_file)
  }

  names(dat) <- c("gene", "count")
  dat$gene <- trimws(dat$gene)

  if (
    anyNA(dat$gene) ||
    any(dat$gene == "") ||
    anyDuplicated(dat$gene)
  ) {
    stop("Missing or duplicate gene IDs in: ", count_file)
  }

  dat$count <- suppressWarnings(as.numeric(dat$count))

  if (
    any(!is.finite(dat$count)) ||
    any(dat$count < 0) ||
    any(dat$count != floor(dat$count)) ||
    any(dat$count > .Machine$integer.max)
  ) {
    stop("Invalid counts in: ", count_file)
  }

  dat$count <- as.integer(dat$count)
  dat
}

# condition1_treatment is not used in these six contrasts.
samples_to_read <- input_table %>%
  filter(Group %in% required_groups) %>%
  pull(Sample)

message("Reading count files...")

count_list <- setNames(
  lapply(samples_to_read, read_count_file),
  samples_to_read
)

reference_genes <- count_list[[1]]$gene

same_gene_sets <- vapply(
  count_list,
  function(dat) setequal(dat$gene, reference_genes),
  logical(1)
)

if (!all(same_gene_sets)) {
  stop("Count files do not contain the same set of genes.")
}

# Align count files even when their gene rows are ordered differently.
count_matrix <- do.call(
  cbind,
  lapply(count_list, function(dat) {
    dat$count[match(reference_genes, dat$gene)]
  })
)

rownames(count_matrix) <- reference_genes
colnames(count_matrix) <- samples_to_read
storage.mode(count_matrix) <- "integer"
# HTSeq's __* rows are assignment diagnostics, not genes.
count_matrix <- count_matrix[!startsWith(rownames(count_matrix), "__"), , drop = FALSE]

write.csv(
  count_matrix,
  file.path(out_dir, "raw_count_matrix_used.csv")
)

# ============================================================
# MA PLOT
# ============================================================

make_ma_plot <- function(res_df, title, output_file) {
  plot_df <- res_df %>%
    filter(
      is.finite(baseMean),
      baseMean > 0,
      is.finite(log2FoldChange)
    ) %>%
    mutate(
      significant = !is.na(padj) & padj < 0.05
    )

  p <- ggplot(
    plot_df,
    aes(x = baseMean, y = log2FoldChange, color = significant)
  ) +
    geom_point(alpha = 0.6, size = 1) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.4
    ) +
    scale_x_log10() +
    scale_color_manual(
      values = c(`FALSE` = "grey65", `TRUE` = "#d73027"),
      drop = FALSE
    ) +
    theme_bw(base_size = 12) +
    labs(
      title = title,
      x = "Mean normalized counts",
      y = "log2 fold change",
      color = "padj < 0.05"
    )

  ggsave(
    output_file,
    plot = p,
    width = 9,
    height = 7
  )
}

# ============================================================
# VOLCANO PLOT
# ============================================================

make_volcano_plot <- function(res_df, title, output_file) {
  label_genes <- res_df %>%
    filter(
      !is.na(padj),
      padj < 0.05,
      is.finite(log2FoldChange)
    ) %>%
    arrange(padj) %>%
    slice_head(n = 15) %>%
    pull(gene)

  plot_df <- res_df %>%
    filter(
      !is.na(padj),
      is.finite(log2FoldChange)
    ) %>%
    mutate(
      significant = padj < 0.05,
      # Keep adjusted p-values of zero visible on the plot.
      neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
      label = if_else(gene %in% label_genes, gene, NA_character_)
    )

  p <- ggplot(
    plot_df,
    aes(
      x = log2FoldChange,
      y = neg_log10_padj,
      color = significant
    )
  ) +
    geom_point(alpha = 0.6, size = 1) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dotted"
    ) +
    geom_text_repel(
      aes(label = label),
      seed = 1234,
      size = 3,
      max.overlaps = Inf,
      na.rm = TRUE,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = c(`FALSE` = "grey70", `TRUE` = "#d73027"),
      drop = FALSE
    ) +
    theme_bw(base_size = 12) +
    labs(
      title = title,
      x = "log2 fold change",
      y = "-log10 adjusted p-value",
      color = "padj < 0.05"
    )

  ggsave(
    output_file,
    plot = p,
    width = 9,
    height = 7
  )
}

# ============================================================
# PREPARE HEATMAP DATA
# ============================================================

prepare_heatmap_data <- function(
    vsd,
    genes,
    target_group,
    reference_group
) {
  metadata <- as.data.frame(colData(vsd))

  sample_order <- order(
    factor(
      metadata$Group,
      levels = c(reference_group, target_group)
    ),
    rownames(metadata)
  )

  metadata <- metadata[sample_order, , drop = FALSE]

  annotation <- metadata[, c("Group", "Condition", "Treatment"), drop = FALSE]

  annotation$Group <- factor(
    annotation$Group,
    levels = c(reference_group, target_group)
  )

  genes <- intersect(unique(genes), rownames(vsd))

  mat <- assay(vsd)[genes, sample_order, drop = FALSE]

  # Remove constant rows before computing Z-scores.
  gene_sd <- apply(mat, 1, sd)
  mat <- mat[is.finite(gene_sd) & gene_sd > 0, , drop = FALSE]

  if (nrow(mat) < 2) {
    return(NULL)
  }

  mat <- t(scale(t(mat)))

  list(
    mat = mat,
    annotation = annotation,
    group_colors = setNames(
      c("#1f78b4", "#e31a1c"),
      c(reference_group, target_group)
    )
  )
}

# ============================================================
# TOP-GENE HEATMAP
# ============================================================

make_top_gene_heatmap <- function(
    vsd,
    res_df,
    contrast_label,
    target_group,
    reference_group,
    contrast_out_dir,
    n_top = 50
) {
  genes <- res_df %>%
    filter(!is.na(padj), is.finite(log2FoldChange)) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    slice_head(n = n_top) %>%
    pull(gene)

  hm <- prepare_heatmap_data(
    vsd, genes, target_group, reference_group
  )

  if (is.null(hm)) {
    warning("Too few genes for heatmap: ", contrast_label)
    return(invisible(NULL))
  }

  group_runs <- rle(as.character(hm$annotation$Group))
  gaps_col <- head(cumsum(group_runs$lengths), -1)

  pheatmap::pheatmap(
    hm$mat,
    annotation_col = hm$annotation,
    annotation_colors = list(Group = hm$group_colors),
    color = colorRampPalette(
      rev(RColorBrewer::brewer.pal(9, "RdBu"))
    )(255),
    cluster_cols = FALSE,
    gaps_col = gaps_col,
    main = paste0(
      "Top ", nrow(hm$mat), " genes ranked by padj: ",
      contrast_label
    ),
    fontsize_row = 7,
    fontsize_col = 7,
    border_color = NA,
    filename = file.path(
      contrast_out_dir,
      paste0("heatmap_top", nrow(hm$mat), ".pdf")
    ),
    width = 11,
    height = 10
  )
}

# ============================================================
# ENRICHR BY CLUSTER
# ============================================================

run_cluster_enrichment <- function(
    genes,
    cluster_name,
    enrichr_dir
) {
  databases <- c(
    "GO_Molecular_Function_2021",
    "GO_Cellular_Component_2021",
    "GO_Biological_Process_2021",
    "MSigDB_Hallmark_2020",
    "KEGG_2021_Human",
    "Reactome_2016"
  )

  if (length(genes) < 2) {
    return("Too few genes for enrichment")
  }

  tryCatch({
    enriched <- enrichR::enrichr(genes, databases)

    top_terms <- character()

    for (db_name in names(enriched)) {
      tab <- enriched[[db_name]]

      write.csv(
        tab,
        file.path(
          enrichr_dir,
          paste0("cluster_", cluster_name, "_", db_name, ".csv")
        ),
        row.names = FALSE
      )

      if (
        nrow(tab) > 0 &&
        all(c("Adjusted.P.value", "Term") %in% names(tab))
      ) {
        terms <- tab %>%
          filter(
            !is.na(Adjusted.P.value),
            Adjusted.P.value < 0.05
          ) %>%
          arrange(Adjusted.P.value) %>%
          slice_head(n = 1) %>%
          pull(Term)

        top_terms <- c(top_terms, terms)
      }
    }

    top_terms <- head(unique(top_terms), 4)

    if (length(top_terms) == 0) {
      return("No significant EnrichR terms")
    }

    paste(top_terms, collapse = "\n")
  }, error = function(e) {
    warning(
      "EnrichR failed for cluster ", cluster_name, ": ",
      conditionMessage(e)
    )
    "EnrichR failed"
  })
}

# ============================================================
# COMPLEXHEATMAP, CLUSTERS, AND ENRICHMENT
# ============================================================

make_complexheatmap_clusters <- function(
    vsd,
    res_df,
    contrast_label,
    target_group,
    reference_group,
    contrast_out_dir,
    n_top = 500,
    n_clusters = 2,
    run_enrichr = FALSE
) {
  sig_genes <- res_df %>%
    filter(
      !is.na(padj),
      padj < 0.05,
      is.finite(log2FoldChange)
    ) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    pull(gene)

  if (length(sig_genes) >= 2) {
    genes <- head(sig_genes, n_top)
    selection_label <- "significant_padj005"
  } else {
    # Fall back to testable genes when fewer than two genes are DE.
    genes <- res_df %>%
      filter(!is.na(padj), is.finite(log2FoldChange)) %>%
      arrange(padj, desc(abs(log2FoldChange))) %>%
      slice_head(n = n_top) %>%
      pull(gene)

    selection_label <- "top_ranked_not_significant"
  }

  hm <- prepare_heatmap_data(
    vsd, genes, target_group, reference_group
  )

  if (is.null(hm)) {
    warning("Too few genes for ComplexHeatmap: ", contrast_label)
    return(invisible(NULL))
  }

  mat <- hm$mat

  # Limit k to the number of distinct available profiles.
  n_distinct_profiles <- nrow(unique(as.data.frame(mat)))

  k <- max(
    1L,
    min(as.integer(n_clusters), nrow(mat), n_distinct_profiles)
  )

  col_annotation <- ComplexHeatmap::HeatmapAnnotation(
    df = hm$annotation[, c("Condition", "Treatment"), drop = FALSE],
    col = list(
      Condition = c(
        "condition1"  = "#66C2A5",
        "condition2"  = "#FC8D62",
        "condition3"  = "#8DA0CB",
        "condition4" = "#E78AC3"
      ),
      Treatment = c(
        "control" = "#377EB8",
        "treatment"  = "#E41A1C"
      )
    )
  )

  set.seed(1234)

  ht <- ComplexHeatmap::Heatmap(
    mat,
    name = "Z-score",
    top_annotation = col_annotation,
    clustering_distance_rows = "euclidean",
    clustering_method_rows = "ward.D2",
    cluster_columns = FALSE,
    row_km = k,
    cluster_row_slices = FALSE,
    column_split = hm$annotation$Group,
    cluster_column_slices = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_names_gp = grid::gpar(fontsize = 7),
    column_title = paste(contrast_label, selection_label, sep = "\n"),
    use_raster = FALSE
  )

  heatmap_file <- file.path(
    contrast_out_dir,
    paste0("ComplexHeatmap_", selection_label, ".pdf")
  )

  ht_drawn <- local({
    grDevices::pdf(heatmap_file, width = 12, height = 10)
    on.exit(grDevices::dev.off(), add = TRUE)

    ComplexHeatmap::draw(
      ht,
      heatmap_legend_side = "right",
      annotation_legend_side = "right"
    )
  })

  row_clusters <- ComplexHeatmap::row_order(ht_drawn)

  # With one cluster, row_order may return a vector.
  if (!is.list(row_clusters)) {
    row_clusters <- list(row_clusters)
  }

  names(row_clusters) <- as.character(seq_along(row_clusters))

  cluster_dir <- file.path(
    contrast_out_dir,
    paste0("clusters_", selection_label)
  )
  dir.create(cluster_dir, recursive = TRUE, showWarnings = FALSE)

  cluster_gene_lists <- lapply(
    row_clusters,
    function(index) rownames(mat)[index]
  )

  for (cluster_name in names(cluster_gene_lists)) {
    cluster_genes <- cluster_gene_lists[[cluster_name]]

    cluster_df <- res_df %>%
      filter(gene %in% cluster_genes) %>%
      mutate(Cluster = cluster_name) %>%
      select(Cluster, everything())

    write.csv(
      cluster_df,
      file.path(
        cluster_dir,
        paste0("cluster_", cluster_name, "_genes.csv")
      ),
      row.names = FALSE
    )
  }

  # Skip enrichment when clusters were selected without significance.
  if (
    !isTRUE(run_enrichr) ||
    selection_label != "significant_padj005"
  ) {
    return(invisible(cluster_gene_lists))
  }

  enrichr_dir <- file.path(cluster_dir, "enrichr")
  dir.create(enrichr_dir, recursive = TRUE, showWarnings = FALSE)

  cluster_terms <- vapply(
    names(cluster_gene_lists),
    function(cluster_name) {
      run_cluster_enrichment(
        genes = cluster_gene_lists[[cluster_name]],
        cluster_name = cluster_name,
        enrichr_dir = enrichr_dir
      )
    },
    character(1)
  )

  write.csv(
    tibble(
      Cluster = names(cluster_terms),
      Top_terms = unname(cluster_terms)
    ),
    file.path(enrichr_dir, "cluster_top_terms.csv"),
    row.names = FALSE
  )

  # The second heatmap preserves row order and clusters from the first.
  cluster_order <- names(row_clusters)

  ordered_indices <- unlist(
    row_clusters,
    use.names = FALSE
  )

  mat_annotated <- mat[ordered_indices, , drop = FALSE]

  row_split <- factor(
    rep(cluster_order, lengths(row_clusters)),
    levels = cluster_order
  )

  cluster_labels <- vapply(
    cluster_order,
    function(cluster_name) {
      text <- paste0(
        "Cluster ", cluster_name, "\n",
        cluster_terms[[cluster_name]]
      )

      paste(strwrap(text, width = 65), collapse = "\n")
    },
    character(1)
  )

  ht_annotated <- ComplexHeatmap::Heatmap(
    mat_annotated,
    name = "Z-score",
    top_annotation = col_annotation,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_split = row_split,
    cluster_row_slices = FALSE,
    column_split = hm$annotation$Group,
    cluster_column_slices = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_names_gp = grid::gpar(fontsize = 7),
    column_title = contrast_label,
    use_raster = FALSE
  ) +
    ComplexHeatmap::rowAnnotation(
      enrichment = ComplexHeatmap::anno_block(
        labels = cluster_labels,
        labels_rot = 0,
        labels_gp = grid::gpar(fontsize = 9),
        gp = grid::gpar(fill = "grey95", col = "white")
      ),
      width = grid::unit(140, "mm"),
      show_annotation_name = FALSE
    )

  local({
    grDevices::pdf(
      file.path(
        contrast_out_dir,
        "ComplexHeatmap_annotated_enrichr.pdf"
      ),
      width = 20,
      height = 12
    )
    on.exit(grDevices::dev.off(), add = TRUE)

    ComplexHeatmap::draw(
      ht_annotated,
      heatmap_legend_side = "right",
      annotation_legend_side = "right"
    )
  })

  invisible(cluster_gene_lists)
}

# ============================================================
# DESEQ2 FOR ONE CONTRAST
# ============================================================

run_pairwise_deseq2 <- function(
    target_group,
    reference_group = "condition1_control"
) {
  contrast_label <- paste0(target_group, "_vs_", reference_group)

  message("\n========================================")
  message("Running: ", contrast_label)

  contrast_out_dir <- file.path(out_dir, contrast_label)
  dir.create(
    contrast_out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  sample_table <- input_table %>%
    filter(Group %in% c(reference_group, target_group)) %>%
    as.data.frame()

  sample_table$Group <- factor(
    sample_table$Group,
    levels = c(reference_group, target_group)
  )

  sample_table <- sample_table[
    order(sample_table$Group, sample_table$Sample),
    ,
    drop = FALSE
  ]

  rownames(sample_table) <- sample_table$Sample

  group_counts <- table(sample_table$Group)

  if (any(group_counts != 3)) {
    stop("Expected three replicates per group: ", contrast_label)
  }

  count_matrix_use <- count_matrix[
    ,
    sample_table$Sample,
    drop = FALSE
  ]

  stopifnot(
    identical(
      colnames(count_matrix_use),
      rownames(sample_table)
    )
  )

  write.csv(
    sample_table,
    file.path(contrast_out_dir, "sample_table.csv"),
    row.names = FALSE
  )

  # Batch and cell-line terms are not included in this pairwise model.
  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix_use,
    colData = sample_table,
    design = ~ Group
  )

  min_samples <- min(group_counts)

  keep <- rowSums(counts(dds) >= 10) >= min_samples

  message(
    "Retained ", sum(keep), " / ", length(keep),
    " genes: counts >= 10 in at least ", min_samples, " samples."
  )

  if (sum(keep) < 2) {
    stop("Too few genes after filtering: ", contrast_label)
  }

  dds <- dds[keep, ]
  dds <- DESeq(dds)

  write.csv(
    counts(dds, normalized = TRUE),
    file.path(contrast_out_dir, "normalized_counts.csv")
  )

  # VST values are used only for visualization.
  vsd <- varianceStabilizingTransformation(
    dds,
    blind = FALSE
  )

  write.csv(
    assay(vsd),
    file.path(contrast_out_dir, "vst_counts.csv")
  )

  res <- results(
    dds,
    contrast = c("Group", target_group, reference_group),
    alpha = 0.05
  )

  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene") %>%
    arrange(padj, pvalue)

  sig_df <- res_df %>%
    filter(!is.na(padj), padj < 0.05)

  write.csv(
    res_df,
    file.path(contrast_out_dir, "DESeq2_results.csv"),
    row.names = FALSE
  )

  write.csv(
    sig_df,
    file.path(contrast_out_dir, "DESeq2_significant_padj005.csv"),
    row.names = FALSE
  )

  saveRDS(
    dds,
    file.path(contrast_out_dir, "dds.rds")
  )

  make_ma_plot(
    res_df,
    title = contrast_label,
    output_file = file.path(contrast_out_dir, "MAplot.pdf")
  )

  make_volcano_plot(
    res_df,
    title = contrast_label,
    output_file = file.path(contrast_out_dir, "volcano.pdf")
  )

  make_top_gene_heatmap(
    vsd = vsd,
    res_df = res_df,
    contrast_label = contrast_label,
    target_group = target_group,
    reference_group = reference_group,
    contrast_out_dir = contrast_out_dir,
    n_top = n_top_heatmap
  )

  make_complexheatmap_clusters(
    vsd = vsd,
    res_df = res_df,
    contrast_label = contrast_label,
    target_group = target_group,
    reference_group = reference_group,
    contrast_out_dir = contrast_out_dir,
    n_top = n_top_complexheatmap,
    n_clusters = n_gene_clusters,
    run_enrichr = run_enrichr
  )

  summary <- tibble(
    Contrast = contrast_label,
    Target = target_group,
    Reference = reference_group,
    Design = "~ Group",
    n_target = unname(group_counts[target_group]),
    n_reference = unname(group_counts[reference_group]),
    genes_retained = nrow(res_df),
    genes_with_pvalue = sum(!is.na(res_df$pvalue)),
    genes_with_padj = sum(!is.na(res_df$padj)),
    significant_padj005 = nrow(sig_df),
    up_in_target = sum(sig_df$log2FoldChange > 0, na.rm = TRUE),
    down_in_target = sum(sig_df$log2FoldChange < 0, na.rm = TRUE)
  )

  write.csv(
    summary,
    file.path(contrast_out_dir, "DESeq2_summary.csv"),
    row.names = FALSE
  )

  message(
    "Completed: ", contrast_label,
    " | Significant genes: ", nrow(sig_df)
  )

  # Save complete analysis objects to disk.
  summary
}

# ============================================================
# RUN THE SIX CONTRASTS
# ============================================================

summaries <- vector("list", nrow(contrasts_to_run))

for (i in seq_len(nrow(contrasts_to_run))) {
  summaries[[i]] <- run_pairwise_deseq2(
    target_group = contrasts_to_run$Target[[i]],
    reference_group = contrasts_to_run$Reference[[i]]
  )

  # Update the summary after each contrast.
  write.csv(
    bind_rows(summaries),
    file.path(out_dir, "DESeq2_summary_all_six_contrasts.csv"),
    row.names = FALSE
  )
}

all_summaries <- bind_rows(summaries)

capture.output(
  sessionInfo(),
  file = file.path(out_dir, "sessionInfo.txt")
)

message("\nAnalysis complete.")
print(all_summaries)
message("\nResults written to: ", out_dir)
