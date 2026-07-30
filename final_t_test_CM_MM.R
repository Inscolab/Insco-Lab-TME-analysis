###############################################################################
# Title: Immune original-label Welch t-tests (CM vs MM)
# READY-TO-RUN VERSION
#
# What this script does:
#  - Loads Immuno_clusters/immuno_seurat.rds
#  - Uses original_labels as biological cell-type labels
#  - Restricts analysis to CM1, CM2, CM3, MM1, MM2, MM3
#  - Uses all immune cells in the object as denominator
#  - Runs per-label Welch t-tests
#  - Runs combined-label Welch t-tests for:
#       Macrophage_2 + Macrophage_17 + DCs_19
#  - Saves detailed txt outputs
#  - Adds cell numbers below each CM/MM box in plots
###############################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ------------------------------
# 0. USER SETTINGS
# ------------------------------
rds_file <- "No_RBC_Immuno_clusters/immuno_seurat.rds"
outdir   <- "Immune_OriginalLabels_CM_vs_MM_withCellNumbers_norbc_sepDC"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

label_col  <- "original_labels"
sample_col <- "orig.ident"

sample_id_map <- c(
  "GFP1"   = "CM1",
  "GFP2"   = "CM2",
  "GFP3"   = "CM3",
  "CDK131" = "MM1",
  "CDK132" = "MM2",
  "CDK133" = "MM3",
  "CM1"    = "CM1",
  "CM2"    = "CM2",
  "CM3"    = "CM3",
  "MM1"    = "MM1",
  "MM2"    = "MM2",
  "MM3"    = "MM3"
)

keep_samples <- c("CM1", "CM2", "CM3", "MM1", "MM2", "MM3")

sample_dot_colors <- c(
  "CM1" = "green3",
  "CM2" = "forestgreen",
  "CM3" = "olivedrab3",
  "MM1" = "#7A2160",
  "MM2" = "#C51B7D",
  "MM3" = "tomato3"
)

group_fill_colors <- c("CM" = "#7FC97F", "MM" = "#BEAED4")

label_order_requested <- c(
  "Macrophage_2",
  "T cells_10",
  "B cells_14",
  "NK_15",
  "RBC_16",
  "Macrophage_17",
  "Granulocyte_18",
  "DCs_19"
)

combine_members <- c("Macrophage_2", "Macrophage_17")
combined_label  <- "Macrophages_DCs"

# ------------------------------
# 1. HELPERS
# ------------------------------
order_samples <- function(samples) {
  samples <- unique(as.character(samples))
  
  get_prefix <- function(x) {
    if (grepl("^CM", x)) return("CM")
    if (grepl("^MM", x)) return("MM")
    return("Other")
  }
  
  get_num <- function(x) {
    m <- regmatches(x, regexpr("[0-9]+(?!.*[0-9])", x, perl = TRUE))
    if (length(m) == 0 || m == "") return(Inf)
    as.numeric(m)
  }
  
  pref <- vapply(samples, get_prefix, character(1))
  num  <- vapply(samples, get_num, numeric(1))
  
  pref_rank <- dplyr::case_when(
    pref == "CM" ~ 1,
    pref == "MM" ~ 2,
    TRUE         ~ 3
  )
  
  samples[order(pref_rank, num, samples)]
}

ensure_sample_colors <- function(sample_levels, color_map) {
  color_map <- color_map[!is.na(names(color_map))]
  missing <- setdiff(sample_levels, names(color_map))
  
  if (length(missing) > 0) {
    auto_cols <- grDevices::hcl.colors(length(missing), palette = "Dark 3")
    names(auto_cols) <- missing
    color_map <- c(color_map, auto_cols)
  }
  
  color_map[sample_levels]
}

safe_ttest <- function(df) {
  df <- df %>% dplyr::filter(Group %in% c("CM", "MM"))
  
  if (!all(c("CM", "MM") %in% unique(as.character(df$Group)))) return(NULL)
  
  n_cm <- sum(df$Group == "CM")
  n_mm <- sum(df$Group == "MM")
  
  if (n_cm < 2 || n_mm < 2) return(NULL)
  
  tryCatch(
    t.test(Proportion ~ Group, data = df, var.equal = FALSE),
    error = function(e) NULL
  )
}

make_n_label_df <- function(df, xvar) {
  x_levels <- levels(df[[xvar]])
  if (is.null(x_levels)) x_levels <- unique(as.character(df[[xvar]]))
  
  out <- df %>%
    dplyr::mutate(
      PlotX = as.character(.data[[xvar]]),
      Group = as.character(Group)
    ) %>%
    dplyr::group_by(PlotX, Group) %>%
    dplyr::summarise(N_cells = sum(Cell_Count, na.rm = TRUE), .groups = "drop")
  
  out <- tidyr::expand_grid(
    PlotX = x_levels,
    Group = c("CM", "MM")
  ) %>%
    dplyr::left_join(out, by = c("PlotX", "Group")) %>%
    dplyr::mutate(
      N_cells = tidyr::replace_na(N_cells, 0L),
      label = paste0("n=", N_cells),
      PlotX = factor(PlotX, levels = x_levels)
    )
  
  ymax <- suppressWarnings(max(df$Proportion, na.rm = TRUE))
  if (!is.finite(ymax) || is.na(ymax) || ymax <= 0) ymax <- 1
  
  out$y <- -0.10 * ymax
  attr(out, "plot_y_min") <- -0.18 * ymax
  attr(out, "plot_y_max") <- 1.15 * ymax + 0.02
  
  out
}

# ------------------------------
# 2. LOAD + RENAME SAMPLES + KEEP ONLY 6 SAMPLES
# ------------------------------
seurat_obj <- readRDS(rds_file)
message("Loaded: ", rds_file)
message("Original number of cells: ", ncol(seurat_obj))

if (!(label_col %in% colnames(seurat_obj@meta.data))) {
  stop("Column '", label_col, "' not found in metadata.")
}

old_ids <- as.character(seurat_obj@meta.data[[sample_col]])
new_ids <- unname(sample_id_map[old_ids])

keep_idx   <- !is.na(new_ids)
keep_cells <- rownames(seurat_obj@meta.data)[keep_idx]

seurat_obj <- subset(seurat_obj, cells = keep_cells)
seurat_obj@meta.data[[sample_col]] <- new_ids[keep_idx]

message("Cells retained after sample filtering: ", ncol(seurat_obj))
message("Sample counts after renaming:")
print(table(seurat_obj@meta.data[[sample_col]]))

# ------------------------------
# 3. BUILD METADATA
# ------------------------------
meta_all <- seurat_obj@meta.data %>%
  dplyr::mutate(
    Sample = as.character(.data[[sample_col]]),
    Label  = as.character(.data[[label_col]]),
    Group = dplyr::case_when(
      grepl("^CM", Sample) ~ "CM",
      grepl("^MM", Sample) ~ "MM",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::filter(Group %in% c("CM", "MM"))

sample_levels <- order_samples(keep_samples)
meta_all$Sample <- factor(meta_all$Sample, levels = sample_levels)
meta_all$Group  <- factor(meta_all$Group, levels = c("CM", "MM"))

present_labels <- label_order_requested[label_order_requested %in% unique(meta_all$Label)]
missing_labels <- setdiff(label_order_requested, unique(meta_all$Label))

message("Labels present in object and used:")
print(present_labels)

message("Requested labels missing from object:")
print(missing_labels)

write.table(
  data.frame(PresentLabel = present_labels),
  file.path(outdir, "Labels_present_in_object.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

write.table(
  data.frame(MissingLabel = missing_labels),
  file.path(outdir, "Labels_missing_from_object.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

if (length(present_labels) == 0) {
  stop("None of the requested labels are present in the object.")
}

# save all labels in object
all_labels_table <- meta_all %>%
  dplyr::count(Label, name = "TotalCells") %>%
  dplyr::arrange(match(Label, present_labels), Label)

write.table(
  all_labels_table,
  file.path(outdir, "All_labels_total_cell_counts.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

# denominator = all immune cells in object
immune_totals <- meta_all %>%
  dplyr::count(Sample, name = "Group_TotalCells") %>%
  dplyr::mutate(
    Sample = as.character(Sample),
    Group = ifelse(grepl("^CM", Sample), "CM", "MM")
  )

message("Immune cells per sample used as denominator:")
print(immune_totals)

write.table(
  immune_totals,
  file.path(outdir, "Immune_total_cells_per_sample.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

# ------------------------------
# 4. NUMERATOR CELLS
# ------------------------------
meta_num <- meta_all %>%
  dplyr::filter(Label %in% present_labels)

message("Cells retained as numerators: ", nrow(meta_num))

label_counts_by_sample <- meta_all %>%
  dplyr::count(Label, Sample, name = "Cell_Count") %>%
  tidyr::pivot_wider(names_from = Sample, values_from = Cell_Count, values_fill = 0)

write.table(
  label_counts_by_sample,
  file.path(outdir, "Label_counts_by_sample.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

label_counts_by_group <- meta_all %>%
  dplyr::count(Label, Group, name = "Cell_Count") %>%
  tidyr::pivot_wider(names_from = Group, values_from = Cell_Count, values_fill = 0)

write.table(
  label_counts_by_group,
  file.path(outdir, "Label_counts_by_group.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

# ------------------------------
# 5. BUILD PER-LABEL LONG DATA
# ------------------------------
cell_counts <- meta_num %>%
  dplyr::count(Label, Sample, name = "Cell_Count") %>%
  dplyr::rename(Cluster = Label) %>%
  dplyr::mutate(Sample = as.character(Sample))

all_combinations <- tidyr::expand_grid(
  Cluster = present_labels,
  Sample  = sample_levels
)

long_data <- all_combinations %>%
  dplyr::left_join(cell_counts, by = c("Cluster", "Sample")) %>%
  dplyr::mutate(Cell_Count = tidyr::replace_na(Cell_Count, 0L)) %>%
  dplyr::left_join(immune_totals, by = "Sample") %>%
  dplyr::mutate(
    Proportion = 100 * Cell_Count / Group_TotalCells,
    Cluster = factor(Cluster, levels = present_labels),
    Group   = factor(Group, levels = c("CM", "MM")),
    Sample  = factor(Sample, levels = sample_levels)
  )

write.table(
  long_data,
  file.path(outdir, "Immune_PerLabel_long_data.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

perlabel_n_table <- long_data %>%
  dplyr::group_by(Cluster, Group) %>%
  dplyr::summarise(TotalNumeratorCells = sum(Cell_Count), .groups = "drop")

write.table(
  perlabel_n_table,
  file.path(outdir, "Immune_PerLabel_CellNumbers_used_in_plots.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

# percentages by sample wide format
percent_by_sample_wide <- long_data %>%
  dplyr::select(Cluster, Sample, Proportion) %>%
  tidyr::pivot_wider(names_from = Sample, values_from = Proportion)

write.table(
  percent_by_sample_wide,
  file.path(outdir, "Immune_PerLabel_percentages_by_sample_wide.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

# ------------------------------
# 6. PER-LABEL T-TESTS
# ------------------------------
detailed_log <- file.path(outdir, "Immune_Detailed_ttest_output.txt")
log_conn <- file(detailed_log, "wt")

summary_list <- list()

for (cl in present_labels) {
  cluster_data <- long_data %>% dplyr::filter(Cluster == cl)
  tt <- safe_ttest(cluster_data)
  
  cat("--------------------------------------------------\n", file = log_conn)
  cat("Cluster: ", cl, "\n\n", file = log_conn)
  
  if (is.null(tt)) {
    cat("Not enough data for t-test\n", file = log_conn)
    summary_list[[cl]] <- data.frame(
      Cluster = cl,
      p_value = NA_real_
    )
    next
  }
  
  capture.output(print(tt), file = log_conn, append = TRUE)
  
  summary_list[[cl]] <- data.frame(
    Cluster = cl,
    p_value = tt$p.value
  )
}

close(log_conn)

summary_table <- dplyr::bind_rows(summary_list)
summary_table$p_adj_BH <- NA_real_

valid_idx <- !is.na(summary_table$p_value)
if (any(valid_idx)) {
  summary_table$p_adj_BH[valid_idx] <- p.adjust(summary_table$p_value[valid_idx], method = "BH")
}

write.table(
  summary_table,
  file.path(outdir, "Immune_All_Labels_ttest_summary.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

message("✔ Per-label immune t-tests completed")

# ------------------------------
# 7. PER-LABEL BOXPLOT PDF
# ------------------------------
sample_colors_use <- ensure_sample_colors(levels(long_data$Sample), sample_dot_colors)

n_labels_percluster <- make_n_label_df(long_data, "Cluster")
plot_y_min_percluster <- attr(n_labels_percluster, "plot_y_min")
plot_y_max_percluster <- attr(n_labels_percluster, "plot_y_max")

pdf(file.path(outdir, "Immune_PerLabel_CM_vs_MM_Boxplots.pdf"),
    width = 10, height = 7)

p <- ggplot(long_data, aes(x = Cluster, y = Proportion, fill = Group)) +
  geom_boxplot(
    outlier.shape = NA,
    position = position_dodge(width = 0.8),
    alpha = 0.6
  ) +
  geom_point(
    aes(color = Sample),
    position = position_jitterdodge(jitter.width = 0.03, dodge.width = 0.7),
    size = 2
  ) +
  geom_text(
    data = n_labels_percluster,
    aes(x = PlotX, y = y, label = label, group = Group),
    inherit.aes = FALSE,
    position = position_dodge(width = 0.8),
    size = 3.3,
    color = "black"
  ) +
  scale_fill_manual(values = group_fill_colors, breaks = c("CM", "MM")) +
  scale_color_manual(values = sample_colors_use, breaks = levels(long_data$Sample)) +
  coord_cartesian(ylim = c(plot_y_min_percluster, plot_y_max_percluster), clip = "off") +
  theme_classic() +
  labs(
    title = "Immune per-label proportions (denominator = all immune cells in object)",
    x = "Immune label",
    y = "Proportion of immune cells (%)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
    legend.position = "right",
    plot.margin = margin(5.5, 5.5, 30, 5.5)
  )

if (nrow(summary_table) > 0) {
  for (i in seq_len(nrow(summary_table))) {
    cl   <- summary_table$Cluster[i]
    pval <- summary_table$p_value[i]
    
    if (is.na(pval)) next
    
    label_text <- ifelse(pval < 0.001, "<0.001", sprintf("%.3f", pval))
    vals <- long_data$Proportion[long_data$Cluster == cl]
    
    if (length(vals) > 0 && any(!is.na(vals))) {
      y_pos <- max(vals, na.rm = TRUE) * 1.08 + 0.01
      p <- p + annotate("text", x = cl, y = y_pos, label = label_text, size = 4.5)
    }
  }
}

print(p)
dev.off()

message("✔ Saved per-label PDF")

# ------------------------------
# 8. P-VALUE ORDERED PER-LABEL PDF
# ------------------------------
if (nrow(summary_table) > 0) {
  p_order <- summary_table %>%
    dplyr::mutate(sort_p = ifelse(is.na(p_value), Inf, p_value)) %>%
    dplyr::arrange(sort_p) %>%
    dplyr::pull(Cluster)
  
  long_data_p <- long_data
  long_data_p$Cluster <- factor(as.character(long_data_p$Cluster), levels = p_order)
  
  n_labels_percluster_p <- make_n_label_df(long_data_p, "Cluster")
  plot_y_min_percluster_p <- attr(n_labels_percluster_p, "plot_y_min")
  plot_y_max_percluster_p <- attr(n_labels_percluster_p, "plot_y_max")
  
  pdf(file.path(outdir, "Immune_OrderedByP_PerLabel_CM_vs_MM_Boxplots.pdf"),
      width = 10, height = 7)
  
  p_ord <- ggplot(long_data_p, aes(x = Cluster, y = Proportion, fill = Group)) +
    geom_boxplot(
      outlier.shape = NA,
      position = position_dodge(width = 0.8),
      alpha = 0.6
    ) +
    geom_point(
      aes(color = Sample),
      position = position_jitterdodge(jitter.width = 0.03, dodge.width = 0.7),
      size = 2
    ) +
    geom_text(
      data = n_labels_percluster_p,
      aes(x = PlotX, y = y, label = label, group = Group),
      inherit.aes = FALSE,
      position = position_dodge(width = 0.8),
      size = 3.3,
      color = "black"
    ) +
    scale_fill_manual(values = group_fill_colors, breaks = c("CM", "MM")) +
    scale_color_manual(values = sample_colors_use, breaks = levels(long_data_p$Sample)) +
    coord_cartesian(ylim = c(plot_y_min_percluster_p, plot_y_max_percluster_p), clip = "off") +
    theme_classic() +
    labs(
      title = "Immune per-label proportions ordered by p-value",
      x = "Immune label",
      y = "Proportion of immune cells (%)"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
      legend.position = "right",
      plot.margin = margin(5.5, 5.5, 30, 5.5)
    )
  
  for (i in seq_len(nrow(summary_table))) {
    cl   <- summary_table$Cluster[i]
    pval <- summary_table$p_value[i]
    
    if (is.na(pval)) next
    
    label_text <- ifelse(pval < 0.001, "<0.001", sprintf("%.3f", pval))
    vals <- long_data_p$Proportion[long_data_p$Cluster == cl]
    
    if (length(vals) > 0 && any(!is.na(vals))) {
      y_pos <- max(vals, na.rm = TRUE) * 1.08 + 0.01
      p_ord <- p_ord + annotate("text", x = cl, y = y_pos, label = label_text, size = 4.5)
    }
  }
  
  print(p_ord)
  dev.off()
  
  message("✔ Saved p-ordered per-label PDF")
}

# ------------------------------
# 9. COMBINED ANALYSIS
# ------------------------------
combine_members_available <- intersect(combine_members, present_labels)

write.table(
  data.frame(AvailableCombineMembers = combine_members_available),
  file.path(outdir, "Available_combine_members.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

if (length(combine_members_available) == 0) {
  message("No combined members are present. Skipping combined analysis.")
} else {
  combined_long <- long_data %>%
    dplyr::mutate(
      CombinedCluster = dplyr::case_when(
        as.character(Cluster) %in% combine_members_available ~ combined_label,
        TRUE ~ as.character(Cluster)
      )
    ) %>%
    dplyr::group_by(CombinedCluster, Sample, Group, Group_TotalCells) %>%
    dplyr::summarise(Cell_Count = sum(Cell_Count), .groups = "drop") %>%
    dplyr::mutate(
      Proportion = 100 * Cell_Count / Group_TotalCells
    )
  
  combined_order <- c(
    combined_label,
    setdiff(present_labels, combine_members_available)
  )
  
  combined_long$CombinedCluster <- factor(
    combined_long$CombinedCluster,
    levels = combined_order
  )
  combined_long$Group  <- factor(combined_long$Group, levels = c("CM", "MM"))
  combined_long$Sample <- factor(combined_long$Sample, levels = sample_levels)
  
  write.table(
    combined_long,
    file.path(outdir, "Immune_Combined_long_data.txt"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  combined_n_table <- combined_long %>%
    dplyr::group_by(CombinedCluster, Group) %>%
    dplyr::summarise(TotalNumeratorCells = sum(Cell_Count), .groups = "drop")
  
  write.table(
    combined_n_table,
    file.path(outdir, "Immune_Combined_CellNumbers_used_in_plots.txt"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  combined_summary_list <- list()
  
  for (cl in combined_order) {
    df_cl <- combined_long %>% dplyr::filter(CombinedCluster == cl)
    tt <- safe_ttest(df_cl)
    
    combined_summary_list[[cl]] <- data.frame(
      CombinedCluster = cl,
      p_value = if (is.null(tt)) NA_real_ else tt$p.value
    )
  }
  
  combined_summary <- dplyr::bind_rows(combined_summary_list)
  combined_summary$p_adj_BH <- NA_real_
  
  valid_idx2 <- !is.na(combined_summary$p_value)
  if (any(valid_idx2)) {
    combined_summary$p_adj_BH[valid_idx2] <- p.adjust(combined_summary$p_value[valid_idx2], method = "BH")
  }
  
  write.table(
    combined_summary,
    file.path(outdir, "Immune_Combined_ttest_summary.txt"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  n_labels_combined <- make_n_label_df(combined_long, "CombinedCluster")
  plot_y_min_combined <- attr(n_labels_combined, "plot_y_min")
  plot_y_max_combined <- attr(n_labels_combined, "plot_y_max")
  
  pdf(file.path(outdir, "Immune_Combined_Boxplots.pdf"),
      width = 10, height = 7)
  
  p2 <- ggplot(combined_long, aes(x = CombinedCluster, y = Proportion, fill = Group)) +
    geom_boxplot(
      outlier.shape = NA,
      position = position_dodge(width = 0.8),
      alpha = 0.6
    ) +
    geom_point(
      aes(color = Sample),
      position = position_jitterdodge(jitter.width = 0.03, dodge.width = 0.7),
      size = 2
    ) +
    geom_text(
      data = n_labels_combined,
      aes(x = PlotX, y = y, label = label, group = Group),
      inherit.aes = FALSE,
      position = position_dodge(width = 0.8),
      size = 3.3,
      color = "black"
    ) +
    scale_fill_manual(values = group_fill_colors, breaks = c("CM", "MM")) +
    scale_color_manual(values = sample_colors_use, breaks = levels(combined_long$Sample)) +
    coord_cartesian(ylim = c(plot_y_min_combined, plot_y_max_combined), clip = "off") +
    theme_classic() +
    labs(
      title = paste0(
        "Immune combined analysis: ", combined_label,
        " (denominator = all immune cells in object)"
      ),
      x = "Immune label / combined label",
      y = "Proportion of immune cells (%)"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
      legend.position = "right",
      plot.margin = margin(5.5, 5.5, 30, 5.5)
    )
  
  if (nrow(combined_summary) > 0) {
    for (i in seq_len(nrow(combined_summary))) {
      cl   <- combined_summary$CombinedCluster[i]
      pval <- combined_summary$p_value[i]
      
      if (is.na(pval)) next
      
      label_text <- ifelse(pval < 0.001, "<0.001", sprintf("%.3f", pval))
      vals <- combined_long$Proportion[combined_long$CombinedCluster == cl]
      
      if (length(vals) > 0 && any(!is.na(vals))) {
        y_pos <- max(vals, na.rm = TRUE) * 1.08 + 0.01
        p2 <- p2 + annotate("text", x = cl, y = y_pos, label = label_text, size = 4.5)
      }
    }
  }
  
  print(p2)
  dev.off()
  
  message("✔ Saved combined PDF")
}

message("✔✔ ALL IMMUNE ANALYSIS FINISHED")
message("Results directory: ", normalizePath(outdir))