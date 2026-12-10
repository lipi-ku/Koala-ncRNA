



# ==============================================================================
# Differential Expression Analysis of Target ncRNAs Using DESeq2
#
# Experimental groups: ABC, AB, AC, A, and N
# Reference groups for contrasts: A and N
# LFC shrinkage method: ashr
# Multiple-testing correction: Benjamini-Hochberg
# ==============================================================================


# ==============================================================================
# 1. INSTALL AND LOAD REQUIRED PACKAGES
# ==============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  BiocManager::install("DESeq2")
}

if (!requireNamespace("ashr", quietly = TRUE)) {
  install.packages("ashr")
}

library(DESeq2)


# ==============================================================================
# 2. LOAD RAW COUNT DATA
# ==============================================================================

counts_raw <- read.csv(
  "raw_counts_key_lncRNA.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Validate feature identifiers

stopifnot("feature_id" %in% colnames(counts_raw))
stopifnot(!anyNA(counts_raw$feature_id))
stopifnot(!anyDuplicated(counts_raw$feature_id))
stopifnot(all(nzchar(counts_raw$feature_id)))

# Extract count matrix

rownames(counts_raw) <- counts_raw$feature_id

count_matrix <- as.matrix(
  counts_raw[, colnames(counts_raw) != "feature_id", drop = FALSE]
)

# Validate count values

stopifnot(is.numeric(count_matrix))
stopifnot(all(is.finite(count_matrix)))
stopifnot(all(count_matrix >= 0))
stopifnot(!anyDuplicated(colnames(count_matrix)))

# Convert fractional counts to integers
# This preserves the preprocessing used in the original analysis.
# The origin of fractional counts must be documented.

count_matrix_int <- round(count_matrix)

# Report basic data information

cat("Number of features:", nrow(count_matrix_int), "\n")
cat("Number of samples:", ncol(count_matrix_int), "\n")

cat(
  "Number of fractional count values:",
  sum(count_matrix != count_matrix_int), "\n"
)

cat(
  "Number of all-zero features:",
  sum(rowSums(count_matrix_int) == 0), "\n"
)

cat(
  "Features with positive counts across all samples:",
  sum(rowSums(count_matrix_int > 0) == ncol(count_matrix_int)),
  "\n"
)


# ==============================================================================
# 3. CONSTRUCT SAMPLE METADATA
# ==============================================================================

sample_names <- colnames(count_matrix_int)

# Extract experimental groups from sample identifiers

group_labels <- sub("-[0-9]+$", "", sample_names)

expected_groups <- c("A", "ABC", "AB", "AC", "N")

stopifnot(all(group_labels %in% expected_groups))
stopifnot(all(expected_groups %in% group_labels))
stopifnot(identical(as.integer(table(factor(group_labels, levels = expected_groups))),
                    c(6L, 8L, 1L, 1L, 6L)))

colData <- data.frame(
  sample_id = sample_names,
  group = factor(
    group_labels,
    levels = expected_groups
  ),
  row.names = sample_names
)

# Set A as the model reference group

colData$group <- relevel(colData$group, ref = "A")

# Confirm alignment between count matrix and metadata

stopifnot(
  identical(colnames(count_matrix_int), rownames(colData))
)

# Report sample sizes

print(table(colData$group))


# ==============================================================================
# 4. CONSTRUCT DESEQ2 DATASET AND FIT MODEL
# ==============================================================================

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix_int,
  colData = colData,
  design = ~ group
)

# Estimate size factors, dispersions, and model coefficients

dds <- DESeq(dds)

# Display fitted model coefficients

print(resultsNames(dds))


# ==============================================================================
# 5. DEFINE OUTPUT DIRECTORY
# ==============================================================================

output_dir <- "DESeq2_results"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ==============================================================================
# 6. DEFINE DIFFERENTIAL EXPRESSION CONTRASTS
# ==============================================================================

contrasts_list <- list(
  
  ABC_vs_A = c("group", "ABC", "A"),
  AB_vs_A  = c("group", "AB",  "A"),
  AC_vs_A  = c("group", "AC",  "A"),
  
  ABC_vs_N = c("group", "ABC", "N"),
  AB_vs_N  = c("group", "AB",  "N"),
  AC_vs_N  = c("group", "AC",  "N"),
  
  A_vs_N   = c("group", "A",   "N")
  
)

# Comparisons involving AB or AC are exploratory
# because each group contains only one biological sample.


# ==============================================================================
# 7. DIFFERENTIAL EXPRESSION ANALYSIS AND LFC SHRINKAGE
# ==============================================================================

DE_results <- list()

for (comparison in names(contrasts_list)) {
  
  contrast_vector <- contrasts_list[[comparison]]
  
  # Extract Wald test results
  
  res <- results(
    dds,
    contrast = contrast_vector,
    alpha = 0.05,
    pAdjustMethod = "BH"
  )
  
  # Apply adaptive shrinkage to log2 fold changes
  
  res_shrunk <- lfcShrink(
    dds,
    contrast = contrast_vector,
    res = res,
    type = "ashr"
  )
  
  # Store results
  
  DE_results[[comparison]] <- res_shrunk
  
  # Export results
  
  write.csv(
    as.data.frame(res_shrunk),
    file = file.path(
      output_dir,
      paste0("DE_results_", comparison, ".csv")
    )
  )
  
  cat("Completed:", comparison, "\n")
  
}


# ==============================================================================
# 8. EXPORT DESEQ2 NORMALIZED COUNTS
# ==============================================================================

# Median-of-ratios normalized counts

normalized_counts <- counts(
  dds,
  normalized = TRUE
)

write.csv(
  as.data.frame(normalized_counts),
  file = file.path(
    output_dir,
    "DESeq2_normalized_counts.csv"
  )
)


# ==============================================================================
# 9. EXPORT VARIANCE-STABILIZED EXPRESSION VALUES
# ==============================================================================

# Use the full varianceStabilizingTransformation function
# because the dataset contains a small number of features.

vsd <- varianceStabilizingTransformation(
  dds,
  blind = FALSE,
  fitType = "mean"
)

vst_matrix <- assay(vsd)

write.csv(
  as.data.frame(vst_matrix),
  file = file.path(
    output_dir,
    "DESeq2_vst_normalized_counts.csv"
  )
)


# ==============================================================================
# 10. EXPORT SAMPLE METADATA AND NORMALIZATION FACTORS
# ==============================================================================

sample_metadata <- as.data.frame(colData)

sample_metadata$size_factor <- sizeFactors(dds)

write.csv(
  sample_metadata,
  file = file.path(
    output_dir,
    "Sample_metadata_and_size_factors.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 11. SUMMARIZE DIFFERENTIAL EXPRESSION RESULTS
# ==============================================================================

DE_summary <- do.call(
  rbind,
  lapply(names(DE_results), function(comparison) {
    
    res <- as.data.frame(DE_results[[comparison]])
    
    data.frame(
      Comparison = comparison,
      Total_features = nrow(res),
      Tested_features = sum(!is.na(res$pvalue)),
      Features_with_padj = sum(!is.na(res$padj)),
      Significant_FDR_0.05 = sum(
        res$padj < 0.05,
        na.rm = TRUE
      )
    )
    
  })
)

write.csv(
  DE_summary,
  file = file.path(output_dir, "DE_summary.csv"),
  row.names = FALSE
)

print(DE_summary)


# ==============================================================================
# 12. RECORD R AND PACKAGE VERSIONS
# ==============================================================================

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "R_sessionInfo.txt")
)


# ==============================================================================
# ANALYSIS COMPLETED
# ==============================================================================

cat("\nDifferential expression analysis completed successfully.\n")

cat(
  "Results saved in:",
  normalizePath(output_dir),
  "\n"
)


















# ================================================================
# Expression plots and exploratory ncRNA–gene Spearman correlations
# Input: target_ncRNAs_CPM.csv, Key_genes_CPM_V2.csv
# R packages: tidyverse, patchwork, svglite
# ================================================================

library(tidyverse)
library(patchwork)
library(svglite)

# 1. Configuration -------------------------------------------------
ncrna_file <- "target_ncRNAs_CPM.csv"
gene_file  <- "Key_genes_CPM_V2.csv"
out_dir    <- "ncRNA_gene_analysis_results_V3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

heatmap_star_basis <- "FDR"  # "raw" or "FDR"; both versions are exported
group_order <- c("ABC", "AB", "AC", "A", "N")
group_colors <- c(ABC = "#B58CE2", AB = "#319EFC",
                  AC = "#4CBD8F", A = "#FD9D30", N = "#BFC3C7")
gene_order <- c("SLC24A3", "ICK", "CD68", "EIF4A1", "SENP3",
                "TNFSF13", "TNFSF12", "FMR1", "FXR2")

# 2. Load and validate data ----------------------------------------
lnc_raw  <- read.csv(ncrna_file, check.names = FALSE, stringsAsFactors = FALSE)
gene_raw <- read.csv(gene_file, check.names = FALSE, stringsAsFactors = FALSE,
                     fileEncoding = "UTF-8-BOM")

validate_cpm <- function(dat, id_col) {
  if (!id_col %in% names(dat)) stop("Missing identifier column: ", id_col)
  sample_cols <- setdiff(names(dat), id_col)
  if (length(sample_cols) == 0L) stop("No sample columns found.")
  if (anyNA(dat[[id_col]]) || anyDuplicated(dat[[id_col]]) ||
      any(!nzchar(dat[[id_col]]))) stop("Invalid or duplicated feature IDs in ", id_col)
  if (anyDuplicated(names(dat))) stop("Duplicate column names detected.")
  if (!all(grepl("^(ABC|AB|AC|A|N)-[0-9]+$", sample_cols))) {
    stop("Unexpected sample names: ",
         paste(sample_cols[!grepl("^(ABC|AB|AC|A|N)-[0-9]+$", sample_cols)],
               collapse = ", "))
  }
  if (!all(vapply(dat[sample_cols], is.numeric, logical(1)))) {
    stop("Some CPM columns are nonnumeric in ", id_col)
  }
  vals <- as.matrix(dat[sample_cols])
  if (any(!is.finite(vals)) || any(vals < 0)) {
    stop("CPM values must be finite and nonnegative in ", id_col)
  }
  invisible(sample_cols)
}

lnc_samples  <- validate_cpm(lnc_raw,  "feature_id")
gene_samples <- validate_cpm(gene_raw, "gene_name")
if (!setequal(lnc_samples, gene_samples)) {
  stop("The ncRNA and gene CSV files do not contain identical sample IDs.")
}
# Preserve the ncRNA file's sample order, then explicitly align gene data.
common_samples <- lnc_samples
if (!all(gene_order %in% gene_raw$gene_name)) {
  stop("Missing gene(s): ",
       paste(setdiff(gene_order, gene_raw$gene_name), collapse = ", "))
}
if (!setequal(gene_raw$gene_name, gene_order)) {
  stop("The gene input must contain exactly the nine selected genes.")
}
stopifnot(length(common_samples) == 22L,
          identical(as.integer(table(factor(sub("-[0-9]+$", "", common_samples),
                                             levels = group_order))),
                    c(8L, 1L, 1L, 6L, 6L)),
          nrow(lnc_raw) == 9L,
          setequal(lnc_raw$feature_id, counts_raw$feature_id),
          setequal(common_samples, sample_names))
lnc_order <- lnc_raw$feature_id

# 3. Long-format log2(CPM + 1) data --------------------------------
to_long <- function(dat, id_col) {
  dat %>%
    pivot_longer(cols = all_of(common_samples),
                 names_to = "Sample", values_to = "CPM") %>%
    mutate(Group = factor(sub("-[0-9]+$", "", Sample),
                          levels = group_order),
           log2CPM = log2(CPM + 1))
}
lnc_long  <- to_long(lnc_raw,  "feature_id")
gene_long <- to_long(gene_raw, "gene_name")

# 4. Summaries on the plotted (transformed) scale ------------------
summarize_expression <- function(dat, id_col) {
  dat %>%
    group_by(across(all_of(id_col)), Group) %>%
    summarise(n = sum(!is.na(log2CPM)),
              Mean = mean(log2CPM, na.rm = TRUE),
              SD = if (sum(!is.na(log2CPM)) >= 2) sd(log2CPM, na.rm = TRUE)
                   else NA_real_,
              SEM = if (sum(!is.na(log2CPM)) >= 2)
                        sd(log2CPM, na.rm = TRUE) / sqrt(sum(!is.na(log2CPM)))
                    else NA_real_,
              .groups = "drop")
}
lnc_summary  <- summarize_expression(lnc_long,  "feature_id")
gene_summary <- summarize_expression(gene_long, "gene_name")
write.csv(lnc_summary, file.path(out_dir, "ncRNA_expression_summary.csv"), row.names = FALSE)
write.csv(gene_summary, file.path(out_dir, "gene_expression_summary.csv"), row.names = FALSE)

# 5. Independent-sample Wilcoxon tests: ABC vs A, ABC vs N, A vs N
# Both feature categories use three contrasts; AB and AC remain descriptive.
compare_abc_a <- function(dat, id_col) {
  dat %>%
    filter(Group %in% c("ABC", "A")) %>%
    group_by(across(all_of(id_col))) %>%
    group_modify(~ {
      x <- .x$log2CPM[.x$Group == "ABC"]
      y <- .x$log2CPM[.x$Group == "A"]
      x <- x[is.finite(x)]
      y <- y[is.finite(y)]
      p <- if (length(x) < 2 || length(y) < 2) {
        NA_real_
      } else if (length(unique(c(x, y))) == 1) {
        NA_real_  # Rank-test variance is zero
      } else {
        suppressWarnings(wilcox.test(x, y, exact = FALSE,
                                     correct = TRUE)$p.value)
      }
      tibble(n_ABC = length(x), n_A = length(y), p_value = p)
    }) %>%
    ungroup() %>%
    mutate(FDR = p.adjust(p_value, method = "BH"),
           significance = case_when(
             is.na(FDR) ~ "NA",
             FDR < 0.001 ~ "***", FDR < 0.01 ~ "**",
             FDR < 0.05 ~ "*", TRUE ~ "ns"))
}
gene_comparisons <- list(
  c("ABC", "A"),
  c("ABC", "N"),
  c("A", "N")
)

gene_stats <- gene_long %>%
  group_by(gene_name) %>%
  group_modify(~{
    map_dfr(gene_comparisons, function(comp) {
      
      x <- .x$log2CPM[.x$Group == comp[1]]
      y <- .x$log2CPM[.x$Group == comp[2]]
      
      x <- x[is.finite(x)]
      y <- y[is.finite(y)]
      
      p <- if (
        length(x) < 2 ||
        length(y) < 2 ||
        length(unique(c(x, y))) < 2
      ) {
        NA_real_
      } else {
        wilcox.test(x, y, exact = FALSE)$p.value
      }
      
      tibble(
        group1 = comp[1],
        group2 = comp[2],
        p_value = p
      )
    })
  }) %>%
  ungroup() %>%
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    significance = case_when(
      is.na(FDR)  ~ NA_character_,
      FDR < 0.001 ~ "***",
      FDR < 0.01  ~ "**",
      FDR < 0.05  ~ "*",
      TRUE        ~ "ns"
    )
  )
# ncRNA: three planned independent-sample comparisons.
comparisons <- tibble(group1 = c("ABC", "A", "ABC"),
                      group2 = c("A", "N", "N"))
lnc_stats <- expand_grid(feature_id = lnc_order, comparison = 1:3) %>%
  mutate(group1 = comparisons$group1[comparison],
         group2 = comparisons$group2[comparison]) %>%
  rowwise() %>%
  mutate(result = list({
    x <- lnc_long$log2CPM[lnc_long$feature_id == feature_id & lnc_long$Group == group1]
    y <- lnc_long$log2CPM[lnc_long$feature_id == feature_id & lnc_long$Group == group2]
    x <- x[is.finite(x)]; y <- y[is.finite(y)]
    p <- if (length(x) < 2 || length(y) < 2 ||
             length(unique(c(x, y))) < 2) NA_real_ else
      wilcox.test(x, y, exact = FALSE, correct = TRUE)$p.value
    tibble(n1 = length(x), n2 = length(y), p_value = p)
  })) %>%
  ungroup() %>% unnest(result) %>%
  mutate(FDR = p.adjust(p_value, method = "BH"),
         significance = case_when(is.na(FDR) ~ "NA", FDR < 0.001 ~ "***",
                                  FDR < 0.01 ~ "**", FDR < 0.05 ~ "*", TRUE ~ "ns"))
write.csv(gene_stats, file.path(out_dir, "gene_ABC_vs_A_Wilcoxon_BH.csv"), row.names = FALSE)
write.csv(lnc_stats, file.path(out_dir, "ncRNA_pairwise_Wilcoxon_BH.csv"), row.names = FALSE)

# 6. Expression plot function --------------------------------------
small_theme <- theme_classic(base_family = "sans", base_size = 14) +
  theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 14),
        axis.text.x = element_text(size = 13, color = "black"),
        axis.text.y = element_text(size = 13, color = "black"),
        legend.position = "none",
        plot.margin = margin(5, 6, 5, 5))

make_expression_plot <- function(dat, summ, stat, title_text) {
  if (nrow(dat) == 0 || nrow(summ) == 0) stop("No data for ", title_text)
  ymax <- max(c(dat$log2CPM, summ$Mean + replace_na(summ$SEM, 0)),
              na.rm = TRUE)
  # Constant-zero features still need a readable y-axis.
  plot_top <- if (ymax < 0.01) 0.10 else ymax * 1.35
  bracket_y <- if (ymax < 0.01) 0.07 else ymax * 1.12
  multi <- all(c("group1", "group2") %in% names(stat))
  if (multi && any(!is.na(stat$FDR))) {
    base <- max(ymax, 0.001)
    plot_top <- base * 2.0
  }
  tip <- plot_top * 0.025

  p <- ggplot() +
    geom_col(data = summ, aes(x = Group, y = Mean, fill = Group),
             width = 0.65) +
    geom_errorbar(data = filter(summ, n > 1),
                  aes(x = Group, ymin = pmax(Mean - SEM, 0),
                      ymax = Mean + SEM),
                  width = 0.14, linewidth = 0.45) +
    geom_jitter(data = dat, aes(x = Group, y = log2CPM),
                width = 0.06, height = 0, size = 2.0, color = "black") +
    scale_fill_manual(values = group_colors, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = c(0, plot_top), clip = "off") +
    labs(title = title_text, y = expression(log[2] * "(CPM + 1)")) +
    small_theme

  # Bracket spans category positions 1 (ABC) and 4 (A).
  # Every statistic displayed is BH-adjusted, NOT a raw p-value.
  if (multi && any(!is.na(stat$FDR))) {
    ann <- stat %>% filter(!is.na(FDR)) %>%
      mutate(x1 = match(group1, group_order), x2 = match(group2, group_order),
             yy = base * (1.15 + 0.27 * (row_number() - 1)))
    for (i in seq_len(nrow(ann))) {
      a <- ann[i, ]
      p <- p +
        annotate("segment", x = a$x1, xend = a$x2, y = a$yy, yend = a$yy, linewidth = 0.35) +
        annotate("segment", x = c(a$x1, a$x2), xend = c(a$x1, a$x2),
                 y = a$yy - tip, yend = a$yy, linewidth = 0.35) +
        annotate("text", x = (a$x1 + a$x2)/2, y = a$yy + tip * 1.5,
                 label = a$significance, size = 4.2)
    }
  } else if (!multi && nrow(stat) == 1 && !is.na(stat$FDR)) {
    p <- p +
      annotate("segment", x = 1, xend = 4,
               y = bracket_y, yend = bracket_y, linewidth = 0.35) +
      annotate("segment", x = c(1, 4), xend = c(1, 4),
               y = bracket_y - tip, yend = bracket_y, linewidth = 0.35) +
      annotate("text", x = 2.5, y = bracket_y + tip * 1.5,
               label = stat$significance, size = 4.2)
  }
  p
}

# 7. Export all 9 gene and 9 ncRNA expression panels ---------------
gene_plots <- lapply(gene_order, function(id) {
  make_expression_plot(filter(gene_long, gene_name == id),
                       filter(gene_summary, gene_name == id),
                       filter(gene_stats, gene_name == id), id)
})
panel_genes <- wrap_plots(gene_plots, ncol = 3)

lnc_plots <- lapply(lnc_order, function(id) {
  make_expression_plot(filter(lnc_long, feature_id == id),
                       filter(lnc_summary, feature_id == id),
                       filter(lnc_stats, feature_id == id), id) +
    theme(plot.title = element_text(size = 12.5))
})
panel_ncrnas <- wrap_plots(lnc_plots, ncol = 3)
# Convenience aliases
panel_b <- panel_genes

ggsave(file.path(out_dir, "Figure_genes_3x3.pdf"), panel_genes,
       width = 13, height = 12, units = "in")
ggsave(file.path(out_dir, "Figure_genes_3x3.svg"), panel_genes,
       width = 13, height = 12, units = "in", device = svglite::svglite)
ggsave(file.path(out_dir, "Figure_ncRNAs_3x3.pdf"), panel_ncrnas,
       width = 15, height = 13, units = "in")
ggsave(file.path(out_dir, "Figure_ncRNAs_3x3.svg"), panel_ncrnas,
       width = 15, height = 13, units = "in", device = svglite::svglite)

# 8. Spearman correlation across all 22 matched samples ------------
# Spearman ranks are unaffected by log2(CPM + 1). Here we use raw CPM.
lnc_mat <- lnc_raw %>%
  select(feature_id, all_of(common_samples)) %>%
  column_to_rownames("feature_id") %>% as.matrix()
gene_mat <- gene_raw %>%
  select(gene_name, all_of(common_samples)) %>%
  column_to_rownames("gene_name") %>% as.matrix()
storage.mode(lnc_mat) <- "double"
storage.mode(gene_mat) <- "double"

cor_one_pair <- function(ncrna, gene) {
  x <- unname(lnc_mat[ncrna, common_samples])
  y <- unname(gene_mat[gene, common_samples])
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < 3 || length(unique(x)) < 2 || length(unique(y)) < 2) {
    return(tibble(n_pairs = n, rho = NA_real_, p_value = NA_real_))
  }
  z <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  tibble(n_pairs = n, rho = unname(z$estimate), p_value = z$p.value)
}

cor_results <- tidyr::expand_grid(ncRNA = lnc_order,
                                  Gene = gene_raw$gene_name) %>%
  mutate(result = purrr::map2(ncRNA, Gene, cor_one_pair)) %>%
  unnest(result) %>%
  mutate(FDR = p.adjust(p_value, method = "BH"),
         significance = case_when(
           is.na(FDR) ~ "NA", FDR < 0.001 ~ "***",
           FDR < 0.01 ~ "**", FDR < 0.05 ~ "*", TRUE ~ "ns"))

# 9. Heatmaps: correlation coefficients and significance stars --------
# Raw p stars are exploratory; FDR stars account for multiple testing.
# The primary plot is selected by heatmap_star_basis at the top.
star_labels <- function(p) {
  case_when(is.na(p) ~ "", p < 0.001 ~ "***", p < 0.01 ~ "**",
            p < 0.05 ~ "*", TRUE ~ "")
}
cor_results <- cor_results %>%
  mutate(raw_stars = star_labels(p_value), FDR_stars = star_labels(FDR))
write.csv(cor_results, file.path(out_dir, "Final_Spearman_correlation_results.csv"),
          row.names = FALSE, na = "NA")

make_heatmap <- function(basis = c("raw", "FDR")) {
  basis <- match.arg(basis)
  heatmap_data <- cor_results %>%
    mutate(ncRNA = factor(ncRNA, levels = rev(lnc_order)),
           Gene = factor(Gene, levels = gene_order),
           stars = if (basis == "raw") raw_stars else FDR_stars,
           rho_label = if_else(is.na(rho), "NA", sprintf("%.2f", rho)),
           label_color = if_else(!is.na(rho) & rho <= -0.75, "white", "black"))
  star_note <- if (basis == "raw") "Stars: raw p-values (unadjusted; exploratory)" else
    "Stars: BH-adjusted p-values (FDR)"
  ggplot(heatmap_data, aes(x = Gene, y = ncRNA, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = rho_label, color = label_color),
              nudge_y = 0.10, size = 5.2) +
    geom_text(data = filter(heatmap_data, stars != ""),
              aes(label = stars, color = label_color),
              nudge_y = -0.22, size = 5.4, fontface = "bold") +
    scale_color_identity() +
    scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#F46D6D",
                         midpoint = 0, limits = c(-1, 1),
                         breaks = seq(-1, 1, 0.5),
                         na.value = "#BFC3C7", name = "Spearman\nrho") +
    guides(fill = guide_colorbar(barheight = grid::unit(65, "mm"),
                                 barwidth = grid::unit(6, "mm"))) +
    scale_x_discrete(expand = expansion(add = 0)) +
    scale_y_discrete(expand = expansion(add = 0)) +
    coord_fixed() +
    labs(x = "Target gene", y = "ncRNA",
         caption = paste0("All matched samples (n = ", length(common_samples),
                          "). Grey = undefined correlation.\n", star_note,
                          ": * < 0.05; ** < 0.01; *** < 0.001.")) +
    theme_minimal(base_family = "sans", base_size = 16) +
    theme(panel.grid = element_blank(),
          axis.title = element_text(size = 20, face = "bold"),
          axis.text.x = element_text(size = 15, angle = 45, hjust = 1, color = "black"),
          axis.text.y = element_text(size = 14, color = "black"),
          legend.title = element_text(size = 17, face = "bold"),
          legend.text = element_text(size = 15),
          plot.caption = element_text(size = 12, hjust = 0),
          plot.margin = margin(12, 15, 12, 12))
}
panel_heatmap_raw <- make_heatmap("raw")
panel_heatmap_fdr <- make_heatmap("FDR")
panel_heatmap <- if (match.arg(heatmap_star_basis, c("raw", "FDR")) == "raw")
  panel_heatmap_raw else panel_heatmap_fdr
panel_c <- panel_heatmap

for (basis in c("raw", "FDR")) {
  pp <- if (basis == "raw") panel_heatmap_raw else panel_heatmap_fdr
  stem <- paste0("Figure_Spearman_heatmap_", basis)
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), pp,
         width = 13, height = 11, units = "in")
  ggsave(file.path(out_dir, paste0(stem, ".svg")), pp,
         width = 13, height = 11, units = "in", device = svglite::svglite)
}

# 9b. Scatterplot of URS0000DFB714 and FMR1 (log2 CPM + 1) ----------
# The line and confidence band are illustrative; inference is Spearman-based.
scatter_data <- tibble(
  Sample = common_samples,
  Group = factor(sub("-[0-9]+$", "", common_samples), levels = group_order),
  ncRNA_log2CPM = log2(unname(lnc_mat["URS0000DFB714_38626", common_samples]) + 1),
  FMR1_log2CPM = log2(unname(gene_mat["FMR1", common_samples]) + 1)
)
scatter_stat <- filter(cor_results, ncRNA == "URS0000DFB714_38626", Gene == "FMR1")
stopifnot(nrow(scatter_stat) == 1L)
scatter_plot <- ggplot(scatter_data, aes(ncRNA_log2CPM, FMR1_log2CPM)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = "black", fill = "grey80") +
  geom_point(aes(color = Group), size = 3) +
  scale_color_manual(values = group_colors, drop = FALSE) +
  labs(x = "URS0000DFB714 (log2(CPM + 1))", y = "FMR1 (log2(CPM + 1))",
       subtitle = sprintf("Spearman rho = %.3f; p = %.2g; FDR = %.4f",
                          scatter_stat$rho, scatter_stat$p_value, scatter_stat$FDR)) +
  theme_classic(base_size = 14)
ggsave(file.path(out_dir, "Figure_URS0000DFB714_FMR1_scatter.pdf"), scatter_plot,
       width = 7, height = 5, units = "in")

# 10. Reproducibility and console summary --------------------------
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "R_sessionInfo.txt"))
message("Samples: ", length(common_samples))
message("Group counts: ", paste(names(table(gene_long$Group)),
                                 as.integer(table(gene_long$Group) /
                                   nrow(gene_raw)), collapse = "; "))
message("Correlations estimable: ", sum(!is.na(cor_results$rho)),
        " / ", nrow(cor_results))
message("Spearman pairs with BH-FDR < 0.05: ",
        sum(cor_results$FDR < 0.05, na.rm = TRUE))
message("Spearman pairs with raw p < 0.05: ", sum(cor_results$p_value < 0.05, na.rm = TRUE))
message("All results saved in: ", normalizePath(out_dir))
