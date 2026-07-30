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
# 2️⃣ Annotate clusters (clean version)
# -----------------------------

# Define cluster → label mapping
cluster_labels <- c(
  
  "2"  = "Macrophage_2",
  "10" = "T cells_10",
  "14" = "B cells_14",
  "15" = "NK_15",
  "16" = "RBC_16",
  "17" = "Macrophage_17",
  "18" = "Granulocyte_18",
  "19" = "DCs_19"
)



# Annotate cells individually (safe, avoids overlap error)
cell_ids <- rownames(merged@meta.data)
original_labels <- sapply(merged$seurat_clusters, function(cl) {
  if (cl %in% names(cluster_labels)) {
    cluster_labels[[as.character(cl)]]
  } else {
    paste0(cl, "_Melanoma")
  }
})
names(original_labels) <- cell_ids

# Add labels to metadata
merged$original_labels <- original_labels

# Save annotated cluster assignment for verification
write.table(merged$original_labels,
            file = "immuno_clusters_all_cells.txt",
            quote = FALSE, col.names = FALSE)

# -----------------------------
# 3️⃣ Subset annotated clusters (non-melanoma)
# -----------------------------

set.seed(123)
annotated_clusters <- c(
  "2"  = "Macrophage_2",
  "10" = "T cells_10",
  "14" = "B cells_14",
  "15" = "NK_15",
  "16" = "RBC_16",
  "17" = "Macrophage_17",
  "18" = "Granulocyte_18",
  "19" = "DCs_19"
)
annotated_cells <- rownames(merged@meta.data)[merged$original_labels %in% annotated_clusters]

annotated_seurat <- subset(merged, cells = annotated_cells)

# -----------------------------
# 4️⃣ Create output directory
# -----------------------------
output_dir <- "Immuno_clusters"
if(!dir.exists(output_dir)) dir.create(output_dir)

# -----------------------------
# 5️⃣ Preprocessing and UMAP
# -----------------------------
set.seed(123)
annotated_seurat <- NormalizeData(annotated_seurat)
set.seed(123)
annotated_seurat <- FindVariableFeatures(annotated_seurat)
set.seed(123)
annotated_seurat <- ScaleData(annotated_seurat)
set.seed(123)
annotated_seurat <- RunPCA(annotated_seurat)
set.seed(123)
annotated_seurat <- FindNeighbors(annotated_seurat, dims = 1:20)
set.seed(123)
annotated_seurat <- FindClusters(annotated_seurat, resolution = 0.5)
set.seed(123)
annotated_seurat <- RunUMAP(annotated_seurat, dims = 1:20)

# Save cell counts per cluster
cell_counts <- table(Idents(annotated_seurat))
write.table(cell_counts, file = file.path(output_dir, "cell_counts_per_cluster.txt"),
            sep = "\t", quote = FALSE, col.names = NA)

# -----------------------------
# 6️⃣ UMAP plots
# -----------------------------
condition_colors <- c(
  "CM1" = "dodgerblue", "CM2" = "cyan4", "CM3" = "cyan",
  "MM1" = "red3", "MM2" = "coral", "MM3" = "lightpink"
)

# UMAP by sample
set.seed(123)
p1 <- DimPlot(annotated_seurat, group.by = "sample", pt.size = 0.5) +
  scale_color_manual(values = condition_colors) +
  ggtitle("UMAP by Sample")
ggsave(filename = file.path(output_dir, "UMAP_by_sample.pdf"), plot = p1, width = 8, height = 7)

# UMAP by cluster
set.seed(123)
p2 <- DimPlot(annotated_seurat, group.by = "seurat_clusters", pt.size = 0.5, label = TRUE) +
  ggtitle("UMAP by Cluster")
ggsave(filename = file.path(output_dir, "UMAP_by_cluster.pdf"), plot = p2, width = 8, height = 7)

# UMAP by original labels
p2a <- DimPlot(
  annotated_seurat,
  group.by = "original_labels",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.4
) + ggtitle("UMAP — Original Cell Type Labels")

ggsave(file.path(output_dir, "UMAP_original_labels.pdf"), p2a, width = 8, height = 7)

# -----------------------------
# 7️⃣ Merge replicates into conditions
# -----------------------------
annotated_seurat$condition_group <- ifelse(
  annotated_seurat$sample %in% c("CM1","CM2","CM3"), "Control",
  ifelse(annotated_seurat$sample %in% c("MM1","MM2","MM3"), "Treated", NA)
)
Idents(annotated_seurat) <- "condition_group"

# UMAP by condition
set.seed(123)
p3 <- DimPlot(annotated_seurat, group.by = "condition_group", pt.size = 0.5) +
  scale_color_manual(values = c("Control"="blue","Treated"="red")) +
  ggtitle("UMAP by Condition")
ggsave(filename = file.path(output_dir, "UMAP_by_condition.pdf"), plot = p3, width = 8, height = 7)

set.seed(123)
saveRDS(annotated_seurat, file = file.path(output_dir, "immuno_seurat.rds"))
