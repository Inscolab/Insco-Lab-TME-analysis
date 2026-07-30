# =============================================================================
# MACROPHAGE PSEUDOBULK DESEQ2 ANALYSIS
# Zebrafish CM vs MM macrophages
# Includes: M1/M2 marker analysis, human ortholog mapping, heatmaps, volcanos
#
# KEY SETTINGS:
#   - All significance / Y-axes use pvalue (not padj)
#   - All labels on all plots use "zebrafish (HUMAN)" dual format
#     (falls back to zebrafish name alone when no ortholog exists)
#   - Volcano 1 : top 10 lowest pvalue + top 10 highest LFC up + top 10 lowest LFC down
#   - Volcano 3 : M1/M2 markers with full explicit legend
#   - Heatmaps 2 & 4 : M1 block (top) | M1+M2 (middle) | M2 block (bottom),
#                      hierarchical clustering within each block separately
#   - NEW: every heatmap (1,2,3,4) now also gets a HORIZONTAL twin
#          (samples = rows, genes = columns), gene labels slanted 45 degrees.
#          Heatmaps 1 & 3 (top-N DE gene heatmaps) are generated for every
#          value in top_n_list (default: 30 and 60), vertical + horizontal.
# =============================================================================

# -----------------------------------------------------------------------------
# LOAD LIBRARIES
# -----------------------------------------------------------------------------
library(Seurat)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(dplyr)
library(tidyr)
library(RColorBrewer)
library(grid)
library(gridExtra)

# -----------------------------------------------------------------------------
# USER INPUTS — edit these paths and settings
# -----------------------------------------------------------------------------
input_rds        <- "new_addmacrophage_clusters234/macrophage_seurat.rds"
ortholog_file    <- "zf_mart_export050223.txt"
prefix           <- "macrophage_pseudobulk_new_heatmap"
prefix_safe      <- gsub("[^A-Za-z0-9_.-]", "_", prefix)
outdir           <- file.path(getwd(), paste0(prefix_safe, "_DESeq2_outputs"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

control_label        <- "CM"
case_label           <- "MM"
control_pattern      <- "^CM"
case_pattern         <- "^MM"
ignore_case_patterns <- TRUE

GOI <- c("nid2a", "socs3a", "mhc1uba", "irf1b", "braf", "mitfa", "CCND1", "PTEN")

alpha           <- 0.05
top_n           <- 30                 # kept for backward compatibility (used as default)
top_n_list      <- c(30, 60)          # NEW: generate top-N DE heatmaps (1 & 3) for each of these
volcano_label_n <- 10   # top N lowest pvalue + top N up LFC + top N down LFC

plot_width           <- 8
plot_height          <- 6
heatmap_width        <- 10          # wider to accommodate dual gene labels
heatmap_height_top   <- 14
base_font_size       <- 13
heatmap_fontsize_row <- 14           # slightly smaller to fit dual labels
heatmap_fontsize_col <- 16

# NEW: horizontal heatmap sizing (samples = rows, genes = columns)
heatmap_width_horizontal_base  <- 12   # base width; grows with number of genes
heatmap_height_horizontal      <- 6    # short — few sample rows
angle_col_horizontal           <- 45   # slant gene labels 45 degrees
heatmap_fontsize_genes_h       <- 11   # gene (column) label size on horizontal heatmaps
heatmap_fontsize_samples_h     <- 14   # sample (row) label size on horizontal heatmaps

point_size           <- 1.4
point_alpha          <- 0.6
ggrepel_text_size    <- 5

col_control  <- "#1B9E77"
col_case     <- "#D95F02"
col_up       <- "#B2182B"
col_down     <- "#2166AC"
col_nonsig   <- "grey80"
col_goi      <- "#7B3294"
col_m1       <- "#E41A1C"
col_m2       <- "#377EB8"
col_hmap_low  <- "#2166AC"
col_hmap_mid  <- "white"
col_hmap_high <- "#B2182B"

# =============================================================================
# STEP 1 — READ SEURAT OBJECT
# =============================================================================
message("Reading Seurat RDS: ", input_rds)
me <- readRDS(input_rds)
me <- JoinLayers(me)

cat("Samples found:\n")
print(sort(unique(as.character(me@meta.data$orig.ident))))
cat("\nCluster counts:\n")
print(table(as.character(me@meta.data$seurat_clusters)))

# =============================================================================
# STEP 2 — PSEUDOBULK MATRIX
# =============================================================================
message("Aggregating counts into pseudobulk matrix...")
pb_list <- AggregateExpression(
  me,
  assays        = "RNA",
  group.by      = "orig.ident",
  return.seurat = FALSE
)
pb <- round(as.matrix(pb_list$RNA))
cat("Pseudobulk matrix dimensions (genes x samples):\n")
print(dim(pb))

write.table(
  data.frame(gene = rownames(pb), pb, check.names = FALSE),
  file      = file.path(outdir, paste0(prefix_safe, "_pseudobulk_counts.txt")),
  sep       = "\t", quote = FALSE, row.names = FALSE
)

# =============================================================================
# STEP 3 — SAMPLE METADATA
# =============================================================================
message("Building sample metadata...")
coldata <- data.frame(sample = colnames(pb), stringsAsFactors = FALSE)
coldata$condition <- ifelse(
  grepl(control_pattern, coldata$sample, ignore.case = ignore_case_patterns),
  control_label, case_label
)

unmatched <- !grepl(control_pattern, coldata$sample, ignore.case = ignore_case_patterns) &
  !grepl(case_pattern,    coldata$sample, ignore.case = ignore_case_patterns)
if (any(unmatched))
  warning("Unmatched samples (assigned to ", case_label, "): ",
          paste(coldata$sample[unmatched], collapse = ", "))

coldata$condition <- factor(coldata$condition, levels = c(control_label, case_label))
rownames(coldata) <- coldata$sample

cat("Sample metadata:\n"); print(coldata)
write.table(coldata,
            file = file.path(outdir, paste0(prefix_safe, "_sample_metadata.txt")),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

# =============================================================================
# STEP 4 — DESEQ2
# =============================================================================
message("Running DESeq2...")
dds <- DESeqDataSetFromMatrix(countData = pb, colData = coldata, design = ~ condition)
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", case_label, control_label), alpha = alpha)
res    <- res[order(res$pvalue, na.last = TRUE), ]
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df[, c("gene", setdiff(colnames(res_df), "gene"))]

sig_count <- sum(res_df$pvalue < alpha, na.rm = TRUE)
cat("\nSignificant genes (pvalue <", alpha, "):", sig_count, "\n")

write.table(res_df,
            file = file.path(outdir, paste0(prefix_safe, "_DESeq_", case_label, "_vs_", control_label, ".txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

up_genes   <- res_df %>% filter(pvalue < alpha, log2FoldChange > 0) %>% arrange(pvalue)
down_genes <- res_df %>% filter(pvalue < alpha, log2FoldChange < 0) %>% arrange(pvalue)
cat("Upregulated:", nrow(up_genes), "| Downregulated:", nrow(down_genes), "\n")

# =============================================================================
# STEP 5 — VST TRANSFORM
# =============================================================================
message("Running VST transform...")
vsd     <- vst(dds, blind = TRUE)
vsd_mat <- assay(vsd)

write.table(
  data.frame(gene = rownames(vsd_mat), vsd_mat, check.names = FALSE),
  file = file.path(outdir, paste0(prefix_safe, "_vst_matrix.txt")),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# =============================================================================
# STEP 6 — PCA PLOT
# =============================================================================
message("Generating PCA plot...")
pca_data    <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))
pca_colors  <- setNames(c(col_control, col_case), c(control_label, case_label))

p_pca <- ggplot(pca_data, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 3) +
  geom_text_repel(size = ggrepel_text_size) +
  scale_color_manual(values = pca_colors) +
  labs(title = paste0(prefix, ": PCA (", case_label, " vs ", control_label, ")"),
       x = paste0("PC1: ", percent_var[1], "% variance"),
       y = paste0("PC2: ", percent_var[2], "% variance"),
       color = "Condition") +
  theme_classic(base_size = base_font_size) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(outdir, paste0(prefix_safe, "_PCA_", case_label, "_vs_", control_label, ".pdf")),
       plot = p_pca, width = plot_width, height = plot_height)

# =============================================================================
# STEP 7 — DEFINE M1 / M2 MARKER GENE LISTS
# =============================================================================
message("Defining M1/M2 macrophage marker gene sets...")
m1_markers <- c(
  "tnfa", "tnfb", "il1b", "il6", "il12a", "il12b", "il18",
  "cxcl9", "cxcl10", "cxcl11",
  "irf1a", "irf1b", "irf5", "stat1a", "stat1b",
  "nos2a", "nos2b",
  "cd86", "cd80",
  "cybb", "nox1",
  "mhc1uba", "mhc1ubb", "mhc2a", "mhc2dab",
  "tlr4a", "tlr4ba",
  "socs3a", "socs3b", "irf7", "mx1", "mx2", "mx3"
)

m2_markers <- c(
  "il10", "il13", "tgfb1a", "tgfb1b", "tgfb2", "tgfb3",
  "stat6", "pparg", "ppard", "klf4",
  "mrc1a", "mrc1b",
  "cd163", "cd163l",
  "arg1", "arg2",
  "fizz1",
  "msr1", "msr2",
  "marco",
  "vegfaa", "vegfab", "tgm2",
  "socs1a", "socs1b",
  "chil1", "chil3",
  "ccl17", "ccl22",
  "retnla"
)

m1_markers      <- m1_markers[m1_markers %in% rownames(vsd_mat)]
m2_markers      <- m2_markers[m2_markers %in% rownames(vsd_mat)]
all_mac_markers <- union(m1_markers, m2_markers)

cat("M1 markers found:", length(m1_markers), "\n")
if (length(m1_markers) > 0) cat(paste(m1_markers, collapse = ", "), "\n")
cat("M2 markers found:", length(m2_markers), "\n")
if (length(m2_markers) > 0) cat(paste(m2_markers, collapse = ", "), "\n")

# =============================================================================
# STEP 8 — LOAD HUMAN ORTHOLOGS AND JOIN TO res_df
# =============================================================================
message("Loading human ortholog file: ", ortholog_file)
orthologs_raw <- read.csv(ortholog_file, header = TRUE, stringsAsFactors = FALSE)
orthologs_raw <- orthologs_raw[!is.na(orthologs_raw$Human.gene.name) &
                                 orthologs_raw$Human.gene.name != "", ]

orthologs <- orthologs_raw %>%
  dplyr::select(Gene.name, Human.gene.name) %>%
  dplyr::distinct() %>%
  dplyr::group_by(Gene.name) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup() %>%
  dplyr::rename(zebrafish_gene = Gene.name, human_gene = Human.gene.name)

cat("Ortholog mappings loaded:", nrow(orthologs), "\n")

res_df <- res_df %>%
  left_join(orthologs, by = c("gene" = "zebrafish_gene"))

cat("DE genes with human ortholog:", sum(!is.na(res_df$human_gene)), "of", nrow(res_df), "\n")

# ---- HELPER: build a "zebrafish (HUMAN)" display label for any gene vector ----
# If human_gene exists: "zf (HUMAN)"; otherwise just "zf"
# Input: a character vector of zebrafish gene names
# Returns: named character vector (names = zebrafish genes, values = display labels)
make_dual_labels <- function(gene_vec, ortholog_df = res_df) {
  # ortholog_df must have columns: gene, human_gene
  lkp <- ortholog_df %>%
    filter(gene %in% gene_vec) %>%
    select(gene, human_gene) %>%
    distinct(gene, .keep_all = TRUE)
  
  lbl <- ifelse(!is.na(lkp$human_gene),
                paste0(lkp$gene, " (", lkp$human_gene, ")"),
                lkp$gene)
  setNames(lbl, lkp$gene)
}

write.table(res_df,
            file = file.path(outdir, paste0(prefix_safe, "_DESeq_", case_label, "_vs_", control_label, "_with_orthologs.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Refresh up/down with human_gene column
up_genes   <- res_df %>% filter(pvalue < alpha, log2FoldChange > 0) %>% arrange(pvalue)
down_genes <- res_df %>% filter(pvalue < alpha, log2FoldChange < 0) %>% arrange(pvalue)

write.table(head(up_genes,   top_n),
            file = file.path(outdir, paste0(prefix_safe, "_top", top_n, "_upregulated_with_orthologs.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(head(down_genes, top_n),
            file = file.path(outdir, paste0(prefix_safe, "_top", top_n, "_downregulated_with_orthologs.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Also add human_gene to mac_marker_df (for the saved table)
mac_marker_df <- res_df %>%
  filter(gene %in% all_mac_markers) %>%
  mutate(
    marker_type = case_when(
      gene %in% m1_markers & gene %in% m2_markers ~ "M1_and_M2",
      gene %in% m1_markers                         ~ "M1",
      gene %in% m2_markers                         ~ "M2",
      TRUE                                          ~ "other"),
    significant = ifelse(!is.na(pvalue) & pvalue < alpha, "yes", "no")) %>%
  arrange(marker_type, pvalue)

write.table(mac_marker_df,
            file = file.path(outdir, paste0(prefix_safe, "_macrophage_markers_DEresults.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================================
# STEP 9 — M1/M2 MARKERS IN UP/DOWN GENES
# =============================================================================
message("Checking M1/M2 markers in up/downregulated genes...")
m1_up   <- intersect(up_genes$gene,   m1_markers)
m1_down <- intersect(down_genes$gene, m1_markers)
m2_up   <- intersect(up_genes$gene,   m2_markers)
m2_down <- intersect(down_genes$gene, m2_markers)

cat("\nM1 markers UP in",   case_label, ":", length(m1_up),   "\n")
if (length(m1_up)   > 0) cat(paste(m1_up,   collapse = ", "), "\n")
cat("M1 markers DOWN in", case_label, ":", length(m1_down), "\n")
if (length(m1_down) > 0) cat(paste(m1_down, collapse = ", "), "\n")
cat("M2 markers UP in",   case_label, ":", length(m2_up),   "\n")
if (length(m2_up)   > 0) cat(paste(m2_up,   collapse = ", "), "\n")
cat("M2 markers DOWN in", case_label, ":", length(m2_down), "\n")
if (length(m2_down) > 0) cat(paste(m2_down, collapse = ", "), "\n")

m1m2_summary <- data.frame(
  category = c("M1_upregulated","M1_downregulated","M2_upregulated","M2_downregulated"),
  count    = c(length(m1_up), length(m1_down), length(m2_up), length(m2_down)),
  genes    = c(paste(m1_up,collapse=", "), paste(m1_down,collapse=", "),
               paste(m2_up,collapse=", "), paste(m2_down,collapse=", "))
)

write.table(m1m2_summary,
            file = file.path(outdir, paste0(prefix_safe, "_M1M2_marker_summary.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================================
# SHARED HEATMAP INFRASTRUCTURE
# =============================================================================
annot_colors_condition <- list(
  Condition = setNames(c(col_control, col_case), c(control_label, case_label))
)

annot_colors_dir <- list(
  Direction = c("Up" = col_up, "Down" = col_down),
  Condition = setNames(c(col_control, col_case), c(control_label, case_label))
)

annot_colors_mac <- list(
  MarkerType = c("M1" = col_m1, "M2" = col_m2, "M1+M2" = "purple", "other" = "grey80"),
  Condition  = setNames(c(col_control, col_case), c(control_label, case_label))
)

sample_annot_df <- data.frame(
  Condition = coldata[colnames(vsd_mat), "condition"],
  row.names = colnames(vsd_mat)
)

zscore_rows <- function(mat) {
  if (nrow(mat) < 2) return(mat)
  zmat <- t(scale(t(mat)))
  zmat[is.nan(zmat)] <- 0
  zmat
}

# Helper: rename rows of a z-scored matrix to dual "zf (HUMAN)" labels
# Preserves row order; any gene with no ortholog keeps its zebrafish name.
rename_rows_dual <- function(mat, ortholog_df = res_df) {
  lbl_map  <- make_dual_labels(rownames(mat), ortholog_df)
  new_nms  <- lbl_map[rownames(mat)]
  # Fall back to original name for genes not in lookup (shouldn't happen but safe)
  new_nms[is.na(new_nms)] <- rownames(mat)[is.na(new_nms)]
  rownames(mat) <- unname(new_nms)
  mat
}

# ---- NEW: generic horizontal-heatmap writer ---------------------------------
# Takes a VERTICAL z-scored matrix (genes = rows [already dual-labeled],
# samples = columns), transposes it (samples = rows, genes = columns), and
# saves a pheatmap PDF with gene labels slanted at 45 degrees via angle_col.
#
#   mat_z_lbl        : z-scored matrix, rownames = dual gene labels, colnames = samples
#   gene_annot_df    : data.frame, row.names = dual gene labels (matches mat_z_lbl rows),
#                      e.g. Direction ("Up"/"Down") or MarkerType ("M1"/"M2"/"M1+M2")
#   sample_annot_df  : data.frame, row.names = sample names, e.g. Condition
#   annot_colors     : list of annotation color scales (covers both gene_annot_df and sample_annot_df)
#   cluster_genes    : logical — cluster the gene dimension (columns, post-transpose)
#   cluster_samples  : logical — cluster the sample dimension (rows, post-transpose)
#   gaps_genes       : optional integer vector — gap positions along the gene axis
#                      (passed to gaps_col post-transpose); NULL = no gaps
#   main_title       : plot title
#   filepath         : output PDF path
#   width, height    : PDF dimensions (auto width helper provided separately)
#   fontsize_genes   : column (gene) label font size
#   fontsize_samples : row (sample) label font size
save_horizontal_heatmap <- function(mat_z_lbl, gene_annot_df, sample_annot_df, annot_colors,
                                    cluster_genes = TRUE, cluster_samples = TRUE,
                                    gaps_genes = NULL,
                                    main_title, filepath,
                                    width, height,
                                    fontsize_genes = heatmap_fontsize_genes_h,
                                    fontsize_samples = heatmap_fontsize_samples_h) {
  mat_h <- t(mat_z_lbl)   # now: rows = samples, columns = genes
  
  pdf(filepath, width = width, height = height)
  pheatmap(
    mat_h,
    annotation_row    = sample_annot_df,
    annotation_col    = gene_annot_df,
    annotation_colors = annot_colors,
    color             = colorRampPalette(c(col_hmap_low, col_hmap_mid, col_hmap_high))(100),
    cluster_rows      = cluster_samples,
    cluster_cols      = cluster_genes,
    gaps_col          = gaps_genes,
    show_rownames     = TRUE,
    show_colnames     = TRUE,
    fontsize_row      = fontsize_samples,
    fontsize_col      = fontsize_genes,
    angle_col         = angle_col_horizontal,   # 45-degree slanted gene labels
    main              = main_title,
    border_color      = NA
  )
  dev.off()
}

# Auto-width helper for horizontal heatmaps: grows with number of genes so
# slanted labels don't overlap.
horizontal_width_for_n_genes <- function(n_genes) {
  max(heatmap_width_horizontal_base, 6 + n_genes * 0.28)
}

# =============================================================================
# VOLCANO PLOTS
# Label format on ALL volcanos: "zebrafish (HUMAN)" when ortholog exists,
# plain zebrafish name otherwise.
# =============================================================================
# build_vdf: builds data frame for volcano plotting.
# label_gene column is set to the DUAL label ("zf (HUMAN)") for selected genes.
build_vdf <- function(df,
                      label_top_n       = 0,   # top N by lowest pvalue (sig only)
                      label_up_n        = 0,   # top N up by highest LFC (sig)
                      label_down_n      = 0,   # top N down by lowest LFC (sig)
                      extra_label_genes = NULL) {  # extra zebrafish gene names to label
  out <- df %>%
    filter(!is.na(pvalue), !is.na(log2FoldChange)) %>%
    mutate(
      neg_log10_pval = -log10(pvalue),
      direction = case_when(
        pvalue < alpha & log2FoldChange > 0 ~ "up",
        pvalue < alpha & log2FoldChange < 0 ~ "down",
        TRUE                                ~ "ns"),
      # Dual display label for every gene (used when selected for labeling)
      dual_label = ifelse(!is.na(human_gene),
                          paste0(gene, " (", human_gene, ")"),
                          gene))
  
  auto_top  <- out %>% filter(direction != "ns") %>%
    arrange(pvalue) %>% head(label_top_n) %>% pull(gene)
  auto_up   <- out %>% filter(direction == "up") %>%
    arrange(desc(log2FoldChange)) %>% head(label_up_n) %>% pull(gene)
  auto_down <- out %>% filter(direction == "down") %>%
    arrange(log2FoldChange) %>% head(label_down_n) %>% pull(gene)
  
  all_label_genes <- unique(c(auto_top, auto_up, auto_down, extra_label_genes))
  
  # label_gene = dual label when selected, NA otherwise
  out$label_gene <- ifelse(out$gene %in% all_label_genes, out$dual_label, NA_character_)
  out
}

# ---- VOLCANO 1: Standard — top 10 lowest pvalue + top 10 up + top 10 down ----
message("Generating Volcano 1: Standard...")
vdf1 <- build_vdf(res_df,
                  label_top_n  = volcano_label_n,
                  label_up_n   = volcano_label_n,
                  label_down_n = volcano_label_n)

p_v1 <- ggplot(vdf1, aes(log2FoldChange, neg_log10_pval)) +
  geom_point(data = subset(vdf1, direction == "ns"),   color = col_nonsig, size = point_size, alpha = point_alpha) +
  geom_point(data = subset(vdf1, direction == "down"),  color = col_down,   size = point_size, alpha = point_alpha) +
  geom_point(data = subset(vdf1, direction == "up"),    color = col_up,     size = point_size, alpha = point_alpha) +
  geom_text_repel(data = subset(vdf1, !is.na(label_gene)),
                  aes(label = label_gene),
                  size = ggrepel_text_size, max.overlaps = 30) +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0,             linetype = "dashed", color = "grey40") +
  labs(
    title    = paste0(prefix, ": ", case_label, " vs ", control_label),
    subtitle = paste0("Labels: top ", volcano_label_n, " lowest p-value + top ", volcano_label_n,
                      " up (LFC) + top ", volcano_label_n, " down (LFC)  |  format: zebrafish (HUMAN)"),
    x = paste0("log2FC (", case_label, " / ", control_label, ")"),
    y = "-log10(p-value)") +
  theme_classic(base_size = base_font_size) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(outdir, paste0(prefix_safe, "_volcano_standard.pdf")),
       plot = p_v1, width = plot_width, height = plot_height)

# ---- VOLCANO 2: Human orthologs — top 10 up/down WITH ortholog, labeled by human name ----
message("Generating Volcano 2: Human orthologs labeled...")
top_human_up   <- res_df %>%
  filter(pvalue < alpha, log2FoldChange > 0, !is.na(human_gene)) %>%
  arrange(desc(log2FoldChange)) %>% head(10)
top_human_down <- res_df %>%
  filter(pvalue < alpha, log2FoldChange < 0, !is.na(human_gene)) %>%
  arrange(log2FoldChange) %>% head(10)
human_highlight_genes <- c(top_human_up$gene, top_human_down$gene)

vdf2 <- build_vdf(res_df, extra_label_genes = human_highlight_genes)
vdf2$highlighted <- vdf2$gene %in% human_highlight_genes

p_v2 <- ggplot(vdf2, aes(log2FoldChange, neg_log10_pval)) +
  geom_point(data = subset(vdf2, direction == "ns"),                  color = col_nonsig, size = point_size,       alpha = point_alpha) +
  geom_point(data = subset(vdf2, direction == "down" & !highlighted), color = col_down,   size = point_size,       alpha = point_alpha) +
  geom_point(data = subset(vdf2, direction == "up"   & !highlighted), color = col_up,     size = point_size,       alpha = point_alpha) +
  geom_point(data = subset(vdf2, highlighted & direction == "up"),    color = col_up,     size = point_size * 1.8, alpha = 1) +
  geom_point(data = subset(vdf2, highlighted & direction == "down"),  color = col_down,   size = point_size * 1.8, alpha = 1) +
  geom_text_repel(data = subset(vdf2, !is.na(label_gene)),
                  aes(label = label_gene),
                  size = ggrepel_text_size, fontface = "bold", max.overlaps = 35) +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0,             linetype = "dashed", color = "grey40") +
  labs(
    title    = paste0(prefix, ": ", case_label, " vs ", control_label, " — Human Orthologs"),
    subtitle = "Top 10 up/down with human ortholog; labels: zebrafish (HUMAN) bold",
    x = paste0("log2FC (", case_label, " / ", control_label, ")"),
    y = "-log10(p-value)") +
  theme_classic(base_size = base_font_size) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(outdir, paste0(prefix_safe, "_volcano_human_orthologs.pdf")),
       plot = p_v2, width = plot_width, height = plot_height)

# ---- VOLCANO 3: M1/M2 markers highlighted — full explicit legend, dual labels ----
message("Generating Volcano 3: M1/M2 markers highlighted...")
vdf3 <- build_vdf(res_df, extra_label_genes = all_mac_markers)
vdf3$mac_type <- case_when(
  vdf3$gene %in% m1_markers & vdf3$gene %in% m2_markers ~ "M1+M2",
  vdf3$gene %in% m1_markers                              ~ "M1",
  vdf3$gene %in% m2_markers                              ~ "M2",
  vdf3$direction == "up"                                 ~ "Up (other)",
  vdf3$direction == "down"                               ~ "Down (other)",
  TRUE                                                   ~ "Not significant")

# Labels: dual format for M1/M2 markers; NA for background genes
vdf3$label_gene <- ifelse(
  vdf3$mac_type %in% c("M1", "M2", "M1+M2"),
  vdf3$dual_label,
  NA_character_)

# All six possible categories — only those actually present in the data will
# appear in the factor (droplevels ensures no phantom levels).
all_v3_levels <- c("M1", "M2", "M1+M2", "Up (other)", "Down (other)", "Not significant")
vdf3$legend_group <- factor(vdf3$mac_type, levels = all_v3_levels)
vdf3$legend_group <- droplevels(vdf3$legend_group)           # remove absent levels
present_levels    <- levels(vdf3$legend_group)               # only what's in the data

# Full lookup tables — subsetting by present_levels makes everything consistent
legend_colors_all <- c(
  "M1"              = col_m1,
  "M2"              = col_m2,
  "M1+M2"           = "purple",
  "Up (other)"      = col_up,
  "Down (other)"    = col_down,
  "Not significant" = col_nonsig)

legend_shapes_all <- c(
  "M1"              = 17,    # triangle-up
  "M2"              = 15,    # square
  "M1+M2"           = 8,     # asterisk/star
  "Up (other)"      = 16,    # circle
  "Down (other)"    = 16,
  "Not significant" = 16)

legend_sizes_all  <- c(
  "M1"              = 3.5,
  "M2"              = 3.5,
  "M1+M2"           = 3.5,
  "Up (other)"      = point_size,
  "Down (other)"    = point_size,
  "Not significant" = point_size)

legend_alphas_all <- c(
  "M1"              = 1,
  "M2"              = 1,
  "M1+M2"           = 1,
  "Up (other)"      = point_alpha,
  "Down (other)"    = point_alpha,
  "Not significant" = point_alpha)

# Subset to only the levels that actually exist — vectors now match factor length
legend_colors <- legend_colors_all[present_levels]
legend_shapes <- legend_shapes_all[present_levels]
legend_sizes  <- legend_sizes_all[present_levels]
legend_alphas <- legend_alphas_all[present_levels]

# override.aes sizes: 4 for M1/M2/M1+M2 markers, 3 for everything else
override_sizes <- ifelse(present_levels %in% c("M1","M2","M1+M2"), 4, 3)

p_v3 <- ggplot(vdf3, aes(log2FoldChange, neg_log10_pval,
                         color = legend_group, shape = legend_group,
                         size  = legend_group, alpha = legend_group)) +
  geom_point() +
  geom_text_repel(data = subset(vdf3, !is.na(label_gene)),
                  aes(label = label_gene),
                  size = ggrepel_text_size, max.overlaps = 40,
                  show.legend = FALSE) +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0,             linetype = "dashed", color = "grey40") +
  scale_color_manual(name = "Gene category", values = legend_colors) +
  scale_shape_manual(name = "Gene category", values = legend_shapes) +
  scale_size_manual( name = "Gene category", values = legend_sizes)  +
  scale_alpha_manual(name = "Gene category", values = legend_alphas) +
  guides(
    shape = "none", size = "none", alpha = "none",
    color = guide_legend(
      title        = "Gene category",
      title.theme  = element_text(face = "bold", size = base_font_size - 1),
      label.theme  = element_text(size = base_font_size - 2),
      override.aes = list(
        shape = unname(legend_shapes[present_levels]),
        size  = override_sizes,
        alpha = 1))) +
  labs(
    title    = paste0(prefix, ": ", case_label, " vs ", control_label, " — M1/M2 Markers"),
    subtitle = paste0("M1 triangle (n=", length(m1_markers),
                      ")  M2 square (n=", length(m2_markers),
                      ")  M1+M2 star  |  labels: zebrafish (HUMAN)  |  pvalue < ", alpha),
    x = paste0("log2FC (", case_label, " / ", control_label, ")"),
    y = "-log10(p-value)") +
  theme_classic(base_size = base_font_size) +
  theme(plot.title   = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        legend.text  = element_text(size = base_font_size - 2),
        legend.key.size = unit(0.6, "cm"))

ggsave(file.path(outdir, paste0(prefix_safe, "_volcano_M1M2_markers.pdf")),
       plot = p_v3, width = plot_width + 2, height = plot_height)

# ---- VOLCANO 4: GOI highlighted — dual labels everywhere ----
message("Generating Volcano 4: GOI highlighted...")
goi_present <- GOI[GOI %in% res_df$gene]
cat("GOI found in DE results:", paste(goi_present, collapse = ", "), "\n")

vdf4 <- build_vdf(res_df,
                  label_top_n       = volcano_label_n,
                  label_up_n        = volcano_label_n,
                  label_down_n      = volcano_label_n,
                  extra_label_genes = goi_present)
vdf4$is_goi <- vdf4$gene %in% goi_present

p_v4 <- ggplot(vdf4, aes(log2FoldChange, neg_log10_pval)) +
  geom_point(data = subset(vdf4, direction == "ns"   & !is_goi), color = col_nonsig, size = point_size, alpha = point_alpha) +
  geom_point(data = subset(vdf4, direction == "down" & !is_goi), color = col_down,   size = point_size, alpha = point_alpha) +
  geom_point(data = subset(vdf4, direction == "up"   & !is_goi), color = col_up,     size = point_size, alpha = point_alpha) +
  geom_point(data = subset(vdf4, is_goi), color = col_goi, size = 4, alpha = 1, shape = 18) +
  geom_text_repel(data = subset(vdf4, !is.na(label_gene) & !is_goi),
                  aes(label = label_gene),
                  size = ggrepel_text_size, max.overlaps = 25) +
  geom_text_repel(data = subset(vdf4, !is.na(label_gene) & is_goi),
                  aes(label = label_gene),
                  size = ggrepel_text_size, fontface = "bold.italic",
                  color = col_goi, max.overlaps = 25) +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0,             linetype = "dashed", color = "grey40") +
  labs(
    title    = paste0(prefix, ": ", case_label, " vs ", control_label, " — GOI Highlighted"),
    subtitle = paste0("◆ GOI (purple bold); top ", volcano_label_n,
                      " lowest p-value + up/down also labeled  |  format: zebrafish (HUMAN)"),
    x = paste0("log2FC (", case_label, " / ", control_label, ")"),
    y = "-log10(p-value)") +
  theme_classic(base_size = base_font_size) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(outdir, paste0(prefix_safe, "_volcano_GOI.pdf")),
       plot = p_v4, width = plot_width, height = plot_height)

# =============================================================================
# HEATMAPS
# Row labels (vertical) / column labels (horizontal) on ALL heatmaps use the
# "zebrafish (HUMAN)" dual format. Horizontal heatmaps slant gene labels 45°.
# =============================================================================

# -----------------------------------------------------------------------------
# HEATMAP 1 (+ horizontal twin): Top-N DE genes, dual labels
# Generated once per value in top_n_list (vertical AND horizontal each time)
# -----------------------------------------------------------------------------
generate_heatmap1 <- function(topn) {
  message("Generating Heatmap 1 (top ", topn, " DE genes)...")
  
  top_genes_all <- intersect(
    c(head(up_genes$gene,   ceiling(topn / 2)),
      head(down_genes$gene, ceiling(topn / 2))),
    rownames(vsd_mat))
  
  if (length(top_genes_all) < 2) {
    message("Not enough significant DE genes for heatmap 1 (topn=", topn,
            ", found: ", length(top_genes_all), "). Skipping.")
    return(invisible(NULL))
  }
  
  mat_top   <- vsd_mat[top_genes_all, ]
  mat_top_z <- zscore_rows(mat_top)
  
  # Direction annotation uses original gene names as row.names before renaming
  row_annot_top <- data.frame(
    Direction = ifelse(top_genes_all %in% up_genes$gene, "Up", "Down"),
    row.names = top_genes_all)
  
  # Rename rows to dual labels; update annotation row.names to match
  mat_top_z_lbl  <- rename_rows_dual(mat_top_z)
  lbl_map_top    <- make_dual_labels(top_genes_all)
  new_rn_top     <- lbl_map_top[top_genes_all]
  new_rn_top[is.na(new_rn_top)] <- top_genes_all[is.na(new_rn_top)]
  rownames(row_annot_top) <- unname(new_rn_top)
  
  height_v <- max(6, topn * 0.28 + 4)
  
  # ---- vertical (original orientation) ----
  pdf(file.path(outdir, paste0(prefix_safe, "_heatmap_top", topn, "_DE_genes.pdf")),
      width = heatmap_width, height = height_v)
  pheatmap(
    mat_top_z_lbl,
    annotation_col    = sample_annot_df,
    annotation_row    = row_annot_top,
    annotation_colors = annot_colors_dir,
    color             = colorRampPalette(c(col_hmap_low, col_hmap_mid, col_hmap_high))(100),
    cluster_rows      = TRUE,
    cluster_cols      = TRUE,
    show_rownames     = TRUE,
    show_colnames     = TRUE,
    fontsize_row      = heatmap_fontsize_row,
    fontsize_col      = heatmap_fontsize_col,
    main              = paste0(prefix, ": Top ", topn, " DE Genes\n",
                               "(Z-score VST, ", case_label, " vs ", control_label,
                               ", sorted by p-value  |  rows: zebrafish (HUMAN))"),
    border_color      = NA)
  dev.off()
  
  # ---- NEW: horizontal (samples = rows, genes = columns, 45° gene labels) ----
  save_horizontal_heatmap(
    mat_z_lbl        = mat_top_z_lbl,
    gene_annot_df    = row_annot_top,
    sample_annot_df  = sample_annot_df,
    annot_colors     = annot_colors_dir,
    cluster_genes    = TRUE,
    cluster_samples  = TRUE,
    gaps_genes       = NULL,
    main_title       = paste0(prefix, ": Top ", topn, " DE Genes (Horizontal)\n",
                              "(Z-score VST, ", case_label, " vs ", control_label,
                              ", sorted by p-value  |  columns: zebrafish (HUMAN))"),
    filepath         = file.path(outdir, paste0(prefix_safe, "_heatmap_top", topn, "_DE_genes_HORIZONTAL.pdf")),
    width            = horizontal_width_for_n_genes(length(top_genes_all)),
    height           = heatmap_height_horizontal
  )
}

for (n in top_n_list) generate_heatmap1(n)

# -----------------------------------------------------------------------------
# HEATMAP 2 (+ horizontal twin): M1/M2 markers — separate within-block
# clustering, dual labels
# -----------------------------------------------------------------------------
message("Generating Heatmap 2: M1/M2 markers with separate hierarchical clustering...")

m1_only   <- setdiff(m1_markers, m2_markers)
m2_only   <- setdiff(m2_markers, m1_markers)
m1m2_both <- intersect(m1_markers, m2_markers)

m1_only_in   <- m1_only[m1_only       %in% rownames(vsd_mat)]
m2_only_in   <- m2_only[m2_only       %in% rownames(vsd_mat)]
m1m2_both_in <- m1m2_both[m1m2_both   %in% rownames(vsd_mat)]

all_mac_in_data <- c(m1_only_in, m1m2_both_in, m2_only_in)

if (length(all_mac_in_data) >= 2) {
  
  mat_mac   <- vsd_mat[all_mac_in_data, ]
  mat_mac_z <- zscore_rows(mat_mac)
  
  hclust_block <- function(mat) {
    if (nrow(mat) < 2) return(rownames(mat))
    hc <- hclust(dist(mat), method = "complete")
    rownames(mat)[hc$order]
  }
  
  m1_ordered   <- if (length(m1_only_in)   >= 2) hclust_block(mat_mac_z[m1_only_in,   , drop = FALSE]) else m1_only_in
  both_ordered <- if (length(m1m2_both_in) >= 2) hclust_block(mat_mac_z[m1m2_both_in, , drop = FALSE]) else m1m2_both_in
  m2_ordered   <- if (length(m2_only_in)   >= 2) hclust_block(mat_mac_z[m2_only_in,   , drop = FALSE]) else m2_only_in
  
  final_row_order   <- c(m1_ordered, both_ordered, m2_ordered)
  final_row_order   <- final_row_order[final_row_order %in% rownames(mat_mac_z)]
  mat_mac_z_ordered <- mat_mac_z[final_row_order, , drop = FALSE]
  
  # Row annotation (original gene names)
  row_annot_mac <- data.frame(
    MarkerType = case_when(
      final_row_order %in% m1_only_in   ~ "M1",
      final_row_order %in% m2_only_in   ~ "M2",
      final_row_order %in% m1m2_both_in ~ "M1+M2",
      TRUE                              ~ "other"),
    row.names = final_row_order)
  
  # Gap positions
  gap_after <- c()
  if (length(m1_ordered)   > 0) gap_after <- c(gap_after, length(m1_ordered))
  if (length(both_ordered) > 0) gap_after <- c(gap_after, length(m1_ordered) + length(both_ordered))
  
  # Rename rows to dual labels; update row annotation names
  mat_mac_z_lbl  <- rename_rows_dual(mat_mac_z_ordered)
  lbl_map_mac    <- make_dual_labels(final_row_order)
  new_rn_mac     <- lbl_map_mac[final_row_order]
  new_rn_mac[is.na(new_rn_mac)] <- final_row_order[is.na(new_rn_mac)]
  rownames(row_annot_mac) <- unname(new_rn_mac)
  
  # ---- vertical (original orientation) ----
  pdf(file.path(outdir, paste0(prefix_safe, "_heatmap_M1M2_markers.pdf")),
      width  = heatmap_width,
      height = max(6, length(all_mac_in_data) * 0.32 + 5))
  pheatmap(
    mat_mac_z_lbl,
    annotation_col    = sample_annot_df,
    annotation_row    = row_annot_mac,
    annotation_colors = annot_colors_mac,
    color             = colorRampPalette(c(col_hmap_low, col_hmap_mid, col_hmap_high))(100),
    cluster_rows      = FALSE,
    cluster_cols      = TRUE,
    gaps_row          = gap_after,
    show_rownames     = TRUE,
    show_colnames     = TRUE,
    fontsize_row      = heatmap_fontsize_row,
    fontsize_col      = heatmap_fontsize_col,
    main              = paste0(prefix, ": Macrophage M1/M2 Markers\n",
                               "M1 (top) | M1+M2 (middle) | M2 (bottom) — clustered within blocks\n",
                               "rows: zebrafish (HUMAN)"),
    border_color      = NA)
  dev.off()
  
  # ---- NEW: horizontal (samples = rows, genes = columns, 45° gene labels) ----
  # Block order (M1 | M1+M2 | M2) is preserved left-to-right along columns,
  # with the same gap positions now expressed as gaps_col inside the helper.
  save_horizontal_heatmap(
    mat_z_lbl        = mat_mac_z_lbl,
    gene_annot_df    = row_annot_mac,
    sample_annot_df  = sample_annot_df,
    annot_colors     = annot_colors_mac,
    cluster_genes    = FALSE,   # preserve M1 | M1+M2 | M2 block order
    cluster_samples  = TRUE,
    gaps_genes       = gap_after,
    main_title       = paste0(prefix, ": Macrophage M1/M2 Markers (Horizontal)\n",
                              "M1 | M1+M2 | M2 (left to right)  |  columns: zebrafish (HUMAN)"),
    filepath         = file.path(outdir, paste0(prefix_safe, "_heatmap_M1M2_markers_HORIZONTAL.pdf")),
    width            = horizontal_width_for_n_genes(length(all_mac_in_data)),
    height           = heatmap_height_horizontal
  )
  
} else {
  message("Not enough M1/M2 markers in data for heatmap 2 (found: ", length(all_mac_in_data), "). Skipping.")
}

# -----------------------------------------------------------------------------
# HEATMAP 3 (+ horizontal twin): Top-N DE genes with human ortholog, dual
# labels. Generated once per value in top_n_list.
# -----------------------------------------------------------------------------
generate_heatmap3 <- function(topn) {
  message("Generating Heatmap 3 (top ", topn, " DE genes with human ortholog)...")
  
  top_human_up_h   <- res_df %>%
    filter(pvalue < alpha, log2FoldChange > 0, !is.na(human_gene)) %>%
    arrange(pvalue) %>% head(ceiling(topn / 2))
  top_human_down_h <- res_df %>%
    filter(pvalue < alpha, log2FoldChange < 0, !is.na(human_gene)) %>%
    arrange(pvalue) %>% head(ceiling(topn / 2))
  
  top_human_genes  <- intersect(c(top_human_up_h$gene, top_human_down_h$gene), rownames(vsd_mat))
  
  if (length(top_human_genes) < 2) {
    message("Not enough genes with human orthologs for heatmap 3 (topn=", topn,
            ", found: ", length(top_human_genes), "). Skipping.")
    return(invisible(NULL))
  }
  
  mat_human   <- vsd_mat[top_human_genes, ]
  mat_human_z <- zscore_rows(mat_human)
  
  row_annot_human <- data.frame(
    Direction = ifelse(top_human_genes %in% top_human_up_h$gene, "Up", "Down"),
    row.names = top_human_genes)
  
  mat_human_z_lbl <- rename_rows_dual(mat_human_z)
  lbl_map_hum     <- make_dual_labels(top_human_genes)
  new_rn_hum      <- lbl_map_hum[top_human_genes]
  new_rn_hum[is.na(new_rn_hum)] <- top_human_genes[is.na(new_rn_hum)]
  rownames(row_annot_human) <- unname(new_rn_hum)
  
  height_v <- max(6, topn * 0.28 + 4)
  
  # ---- vertical (original orientation) ----
  pdf(file.path(outdir, paste0(prefix_safe, "_heatmap_human_orthologs_top", topn, ".pdf")),
      width = heatmap_width + 1, height = height_v)
  pheatmap(
    mat_human_z_lbl,
    annotation_col    = sample_annot_df,
    annotation_row    = row_annot_human,
    annotation_colors = annot_colors_dir,
    color             = colorRampPalette(c(col_hmap_low, col_hmap_mid, col_hmap_high))(100),
    cluster_rows      = TRUE,
    cluster_cols      = TRUE,
    show_rownames     = TRUE,
    show_colnames     = TRUE,
    fontsize_row      = heatmap_fontsize_row,
    fontsize_col      = heatmap_fontsize_col,
    main              = paste0(prefix, ": Top ", topn, " DE Genes with Human Orthologs\n",
                               "(Z-score VST, sorted by p-value  |  rows: zebrafish (HUMAN))"),
    border_color      = NA)
  dev.off()
  
  # ---- NEW: horizontal (samples = rows, genes = columns, 45° gene labels) ----
  save_horizontal_heatmap(
    mat_z_lbl        = mat_human_z_lbl,
    gene_annot_df    = row_annot_human,
    sample_annot_df  = sample_annot_df,
    annot_colors     = annot_colors_dir,
    cluster_genes    = TRUE,
    cluster_samples  = TRUE,
    gaps_genes       = NULL,
    main_title       = paste0(prefix, ": Top ", topn, " DE Genes with Human Orthologs (Horizontal)\n",
                              "(Z-score VST, sorted by p-value  |  columns: zebrafish (HUMAN))"),
    filepath         = file.path(outdir, paste0(prefix_safe, "_heatmap_human_orthologs_top", topn, "_HORIZONTAL.pdf")),
    width            = horizontal_width_for_n_genes(length(top_human_genes)),
    height           = heatmap_height_horizontal
  )
}

for (n in top_n_list) generate_heatmap3(n)

# -----------------------------------------------------------------------------
# HEATMAP 4 (+ horizontal twin): M1/M2 markers + significance arrows/asterisks,
# dual labels
# -----------------------------------------------------------------------------
message("Generating Heatmap 4: M1/M2 markers with significance annotation...")

if (length(all_mac_in_data) >= 2) {
  
  mat_mac2   <- vsd_mat[final_row_order, , drop = FALSE]
  mat_mac2_z <- zscore_rows(mat_mac2)
  
  mac_sig <- res_df %>%
    filter(gene %in% final_row_order) %>%
    mutate(
      sig_marker = case_when(
        !is.na(pvalue) & pvalue < 0.001 ~ "***",
        !is.na(pvalue) & pvalue < 0.01  ~ "**",
        !is.na(pvalue) & pvalue < 0.05  ~ "*",
        TRUE                             ~ ""),
      direction_arrow = case_when(
        !is.na(log2FoldChange) & log2FoldChange > 0 & !is.na(pvalue) & pvalue < alpha ~ "\u2191",
        !is.na(log2FoldChange) & log2FoldChange < 0 & !is.na(pvalue) & pvalue < alpha ~ "\u2193",
        TRUE                                                                            ~ ""),
      # Dual label + significance: "zf (HUMAN) ↑***"
      dual_lbl = ifelse(!is.na(human_gene),
                        paste0(gene, " (", human_gene, ")"),
                        gene),
      row_label = paste0(dual_lbl, " ", direction_arrow, sig_marker)) %>%
    select(gene, row_label) %>%
    distinct(gene, .keep_all = TRUE)
  
  mac_label_map4 <- setNames(mac_sig$row_label, mac_sig$gene)
  all_labels4    <- vapply(final_row_order, function(g) {
    lbl <- mac_label_map4[g]
    if (is.na(lbl)) g else lbl
  }, character(1))
  
  rownames(mat_mac2_z) <- all_labels4
  
  row_annot_mac4 <- data.frame(
    MarkerType = case_when(
      final_row_order %in% m1_only_in   ~ "M1",
      final_row_order %in% m2_only_in   ~ "M2",
      final_row_order %in% m1m2_both_in ~ "M1+M2",
      TRUE                              ~ "other"),
    row.names = all_labels4)
  
  # ---- vertical (original orientation) ----
  pdf(file.path(outdir, paste0(prefix_safe, "_heatmap_M1M2_significance.pdf")),
      width  = heatmap_width + 1,
      height = max(6, length(final_row_order) * 0.35 + 5))
  pheatmap(
    mat_mac2_z,
    annotation_col    = sample_annot_df,
    annotation_row    = row_annot_mac4,
    annotation_colors = annot_colors_mac,
    color             = colorRampPalette(c(col_hmap_low, col_hmap_mid, col_hmap_high))(100),
    cluster_rows      = FALSE,
    cluster_cols      = TRUE,
    gaps_row          = gap_after,
    show_rownames     = TRUE,
    show_colnames     = TRUE,
    fontsize_row      = heatmap_fontsize_row,
    fontsize_col      = heatmap_fontsize_col,
    main              = paste0(prefix, ": M1/M2 Markers + Significance\n",
                               "M1 (top) | M1+M2 (middle) | M2 (bottom)\n",
                               "rows: zebrafish (HUMAN) \u2191\u2193  |  * p<0.05, ** p<0.01, *** p<0.001"),
    border_color      = NA)
  dev.off()
  
  # ---- NEW: horizontal (samples = rows, genes = columns, 45° gene labels) ----
  # mat_mac2_z already has dual+significance labels as rownames — reuse directly.
  save_horizontal_heatmap(
    mat_z_lbl        = mat_mac2_z,
    gene_annot_df    = row_annot_mac4,
    sample_annot_df  = sample_annot_df,
    annot_colors     = annot_colors_mac,
    cluster_genes    = FALSE,   # preserve M1 | M1+M2 | M2 block order
    cluster_samples  = TRUE,
    gaps_genes       = gap_after,
    main_title       = paste0(prefix, ": M1/M2 Markers + Significance (Horizontal)\n",
                              "M1 | M1+M2 | M2 (left to right)  |  columns: zebrafish (HUMAN) \u2191\u2193  |  ",
                              "* p<0.05, ** p<0.01, *** p<0.001"),
    filepath         = file.path(outdir, paste0(prefix_safe, "_heatmap_M1M2_significance_HORIZONTAL.pdf")),
    width            = horizontal_width_for_n_genes(length(final_row_order)),
    height           = heatmap_height_horizontal
  )
  
} else {
  message("Not enough M1/M2 markers for heatmap 4. Skipping.")
}

# =============================================================================
# SUMMARY REPORT
# =============================================================================
message("Writing summary report...")
summary_file <- file.path(outdir, paste0(prefix_safe, "_analysis_summary.txt"))
sink(summary_file)

cat("=================================================================\n")
cat("MACROPHAGE PSEUDOBULK DESEQ2 ANALYSIS SUMMARY\n")
cat("=================================================================\n\n")
cat("Input RDS:     ", input_rds,     "\n")
cat("Ortholog file: ", ortholog_file, "\n")
cat("Comparison:    ", case_label, "vs", control_label, "\n")
cat("Alpha:         ", alpha, " (applied to pvalue throughout)\n")
cat("Label format:  zebrafish (HUMAN) on all plots\n")
cat("Top-N values:  ", paste(top_n_list, collapse = ", "), " (vertical + horizontal heatmaps 1 & 3)\n\n")

cat("--- Sample Metadata ---\n"); print(coldata)
cat("\n--- DESeq2 Summary ---\n"); print(summary(res))

cat("\n--- Significant Gene Counts (pvalue <", alpha, ") ---\n")
cat("Total:         ", sig_count,        "\n")
cat("Upregulated:   ", nrow(up_genes),   "\n")
cat("Downregulated: ", nrow(down_genes), "\n")

cat("\n--- Top 20 Upregulated Genes ---\n")
print(head(up_genes[, intersect(c("gene","log2FoldChange","pvalue","human_gene"), colnames(up_genes))], 20))
cat("\n--- Top 20 Downregulated Genes ---\n")
print(head(down_genes[, intersect(c("gene","log2FoldChange","pvalue","human_gene"), colnames(down_genes))], 20))

cat("\n--- M1/M2 Marker Summary ---\n"); print(m1m2_summary)
cat("\nM1 markers found in data:", length(m1_markers), "\n")
cat("M2 markers found in data:", length(m2_markers), "\n")

cat("\n--- Genes of Interest (GOI) ---\n")
goi_de <- res_df %>%
  filter(gene %in% GOI) %>%
  select(gene, log2FoldChange, pvalue, human_gene) %>%
  arrange(pvalue)
print(goi_de)

cat("\n--- Output Files ---\n")
for (f in sort(list.files(outdir, pattern = prefix_safe))) cat(" ", f, "\n")

sink()

cat("\n=================================================================\n")
cat("ANALYSIS COMPLETE — outputs in:", outdir, "\n")
cat("=================================================================\n")