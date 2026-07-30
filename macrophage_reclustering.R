
# Load libraries
library(Seurat)
library(ggplot2)
library(dplyr)
library(pheatmap)

# -----------------------------
# 1️⃣ Load merged Seurat object
# -----------------------------
merged <- readRDS(file.path("merged_outputs/merged_checkpoint_singlets.rds"))

# -----------------------------
# 2️⃣ Rename sample names
# -----------------------------
merged$sample <- dplyr::recode(
  merged$sample,
  "GFP1"   = "CM1",
  "GFP2"   = "CM2",
  "GFP3"   = "CM3",
  "CDK131" = "MM1",
  "CDK132" = "MM2",
  "CDK133" = "MM3"
)

# -----------------------------
# 3️⃣ Annotate remaining clusters
# -----------------------------
merged$macrophage_clusters <- ifelse(
  Idents(merged) == 2, "Macrophage_2",
  ifelse(
    Idents(merged) == 17, "Macrophage_17",
    ifelse(
      Idents(merged) == 19, "DCs_19",
      paste0(Idents(merged), "_non_macrophage")
    )
  )
)

# Save annotated cluster assignment for verification
write.table(
  merged$macrophage_clusters,
  file = "newadd_macrophage_clusters_all_cells.txt",
  quote = FALSE,
  col.names = FALSE
)

# -----------------------------
# 4️⃣ Subset annotated clusters
# -----------------------------
set.seed(123)

macrophage_clusters <- c(
  "Macrophage_2",
  "Macrophage_17",
  "DCs_19"
)

macrophage_cells <- rownames(merged@meta.data)[
  merged$macrophage_clusters %in% macrophage_clusters
]

# Add readable labels before subsetting
merged$original_cluster_labels <- merged$macrophage_clusters

# Subset object
macrophage_seurat <- subset(merged, cells = macrophage_cells)

# -----------------------------
# 5️⃣ Create output directory
# -----------------------------
output_dir <- "new_addmacrophage_clusters"
if (!dir.exists(output_dir)) dir.create(output_dir)

# -----------------------------
# 6️⃣ Preprocessing and UMAP
# -----------------------------
set.seed(123)
macrophage_seurat <- NormalizeData(macrophage_seurat)

set.seed(123)
macrophage_seurat <- FindVariableFeatures(macrophage_seurat)

set.seed(123)
macrophage_seurat <- ScaleData(macrophage_seurat)

set.seed(123)
macrophage_seurat <- RunPCA(macrophage_seurat)

set.seed(123)
macrophage_seurat <- FindNeighbors(macrophage_seurat, dims = 1:20)

set.seed(123)
macrophage_seurat <- FindClusters(macrophage_seurat, resolution = 0.5)

set.seed(123)
macrophage_seurat <- RunUMAP(macrophage_seurat, dims = 1:20)

# Save cell counts per cluster
cell_counts <- table(Idents(macrophage_seurat))
write.table(
  cell_counts,
  file = file.path(output_dir, "cell_counts_per_cluster.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# -----------------------------
# 7️⃣ UMAP plots
# -----------------------------
condition_colors <- c(
  "CM1" = "dodgerblue",
  "CM2" = "cyan4",
  "CM3" = "cyan",
  "MM1" = "red3",
  "MM2" = "coral",
  "MM3" = "lightpink"
)

# UMAP by sample
set.seed(123)
p1 <- DimPlot(macrophage_seurat, group.by = "sample", pt.size = 0.5) +
  scale_color_manual(values = condition_colors) +
  ggtitle("UMAP by Sample")

ggsave(
  filename = file.path(output_dir, "UMAP_by_sample.pdf"),
  plot = p1,
  width = 8,
  height = 7
)

# UMAP by cluster
set.seed(123)
p2 <- DimPlot(
  macrophage_seurat,
  group.by = "seurat_clusters",
  pt.size = 0.5,
  label = TRUE
) + ggtitle("UMAP by Cluster")

ggsave(
  filename = file.path(output_dir, "UMAP_by_cluster.pdf"),
  plot = p2,
  width = 8,
  height = 7
)

# UMAP by original labels
p2a <- DimPlot(
  macrophage_seurat,
  group.by = "original_cluster_labels",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.4
) + ggtitle("UMAP — Original Cell Type Labels")

ggsave(
  file.path(output_dir, "UMAP_original_labels.pdf"),
  p2a,
  width = 8,
  height = 7
)

# -----------------------------
# 8️⃣ Merge replicates into conditions
# -----------------------------
macrophage_seurat$condition_group <- ifelse(
  macrophage_seurat$sample %in% c("CM1", "CM2", "CM3"), "Control",
  ifelse(macrophage_seurat$sample %in% c("MM1", "MM2", "MM3"), "Treated", NA)
)

Idents(macrophage_seurat) <- "condition_group"

# UMAP by condition
set.seed(123)
p3 <- DimPlot(macrophage_seurat, group.by = "condition_group", pt.size = 0.5) +
  scale_color_manual(values = c("Control" = "blue", "Treated" = "red")) +
  ggtitle("UMAP by Condition")

ggsave(
  filename = file.path(output_dir, "UMAP_by_condition.pdf"),
  plot = p3,
  width = 8,
  height = 7
)

# -----------------------------
# 9️⃣ Save Seurat object
# -----------------------------
set.seed(123)
saveRDS(macrophage_seurat, file = file.path(output_dir, "macrophage_seurat.rds"))