# Load libraries
library(Seurat)
library(ggplot2)
library(dplyr)
library(pheatmap)

# -----------------------------
# 1️⃣ Load merged Seurat object
# -----------------------------

# Load the original merged object
merged <- readRDS(file.path("merged_outputs/merged_checkpoint_singlets.rds"))

# Rename sample IDs:
# GFP1 -> CM1, GFP2 -> CM2, GFP3 -> CM3
# CDK131 -> MM1, CDK132 -> MM2, CDK133 -> MM3, CDK134 -> MM4
if ("sample" %in% colnames(merged@meta.data)) {
  merged$sample <- gsub("^GFP", "CM", merged$sample)
  merged$sample <- gsub("^CDK13", "MM", merged$sample)
}

if ("orig.ident" %in% colnames(merged@meta.data)) {
  merged$orig.ident <- gsub("^GFP", "CM", merged$orig.ident)
  merged$orig.ident <- gsub("^CDK13", "MM", merged$orig.ident)
}

# -----------------------------
# 3️⃣ Subset annotated clusters (non-melanoma)
# -----------------------------
set.seed(123)

melanoma_clusters <- c("0", "1", "3" ,"4", "5", "6", "7", "8", "9", "11", "12", "13", "20", "21")

melanoma_cells <- rownames(merged@meta.data)[
  Idents(merged) %in% melanoma_clusters
]

#melanoma_cells <- rownames(merged@meta.data)[merged$melanoma_clusters %in% melanoma_clusters]

merged_subset <- subset(merged, cells = melanoma_cells)

melanoma_seurat <- subset(merged, cells = melanoma_cells)

# -----------------------------
# 4️⃣ Create output directory
# -----------------------------
output_dir <- "melanoma_clusters_20dim"
if(!dir.exists(output_dir)) dir.create(output_dir)

# -----------------------------
# 5️⃣ Preprocessing and UMAP
# -----------------------------
set.seed(123)
melanoma_seurat <- NormalizeData(melanoma_seurat)
set.seed(123)
melanoma_seurat <- FindVariableFeatures(melanoma_seurat)
set.seed(123)
melanoma_seurat <- ScaleData(melanoma_seurat)
set.seed(123)
melanoma_seurat <- RunPCA(melanoma_seurat)
set.seed(123)
melanoma_seurat <- FindNeighbors(melanoma_seurat, dims = 1:20)
set.seed(123)
melanoma_seurat <- FindClusters(melanoma_seurat, resolution = 0.5)
set.seed(123)
melanoma_seurat <- RunUMAP(melanoma_seurat, dims = 1:20)

# Save cell counts per cluster
cell_counts <- table(Idents(melanoma_seurat))
write.table(cell_counts, file = file.path(output_dir, "cell_counts_per_cluster.txt"), sep = "\t", quote = FALSE, col.names = NA)

# -----------------------------
# 6️⃣ UMAP plots
# -----------------------------
condition_colors <- c(
  "CM1" = "dodgerblue", "CM2" = "cyan4", "CM3" = "cyan",
  "MM1" = "red3", "MM2" = "coral", "MM3" = "lightpink", "MM4" = "tomato2"
)

# UMAP by sample
set.seed(123)
p1 <- DimPlot(melanoma_seurat, group.by = "sample", pt.size = 0.5) +
  scale_color_manual(values = condition_colors) + ggtitle("UMAP by Sample")
ggsave(filename = file.path(output_dir, "UMAP_by_sample.pdf"), plot = p1, width = 8, height = 7)

# UMAP by cluster
set.seed(123)
p2 <- DimPlot(melanoma_seurat, group.by = "seurat_clusters", pt.size = 0.5, label = TRUE) + ggtitle("UMAP by Cluster")
ggsave(filename = file.path(output_dir, "UMAP_by_cluster.pdf"), plot = p2, width = 8, height = 7)

# UMAP by original labels
p2a <- DimPlot(
  melanoma_seurat,
  group.by = "original_labels",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.4
) + ggtitle("UMAP — Original Cell Type Labels")

ggsave(file.path(output_dir, "UMAP_original_labels.pdf"), p2a, width = 8, height = 7)

# -----------------------------
# 7️⃣ Merge replicates into conditions
# -----------------------------
melanoma_seurat$condition_group <- ifelse(
  melanoma_seurat$sample %in% c("CM1", "CM2", "CM3"), "CM",
  ifelse(melanoma_seurat$sample %in% c("MM1", "MM2", "MM3", "MM4"), "MM", NA)
)
Idents(melanoma_seurat) <- "condition_group"

# UMAP by condition
set.seed(123)
p3 <- DimPlot(melanoma_seurat, group.by = "condition_group", pt.size = 0.5) +
  scale_color_manual(values = c("CM" = "blue", "MM" = "red")) +
  ggtitle("UMAP by Condition")
ggsave(filename = file.path(output_dir, "UMAP_by_condition.pdf"), plot = p3, width = 8, height = 7)

# -----------------------------
# 7️⃣ Merge replicates into conditions
# -----------------------------
melanoma_seurat$condition_group <- ifelse(
  melanoma_seurat$sample %in% c("CM1", "CM2", "CM3"), "CM",
  ifelse(melanoma_seurat$sample %in% c("MM1", "MM2", "MM3", "MM4"), "MM", NA)
)
Idents(melanoma_seurat) <- "condition_group"

# UMAP by condition
set.seed(123)
p3 <- DimPlot(melanoma_seurat, group.by = "condition_group", pt.size = 0.5) +
  scale_color_manual(values = c("CM" = "blue", "MM" = "red")) + ggtitle("UMAP by Condition")
ggsave(filename = file.path(output_dir, "UMAP_by_condition.pdf"), plot = p3, width = 8, height = 7)

# -----------------------------
# 11️⃣ Save Seurat object
# -----------------------------
set.seed(123)
saveRDS(melanoma_seurat, file = file.path(output_dir, "melanoma_annotated_seurat_20dim.rds"))