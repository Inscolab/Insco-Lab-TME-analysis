# Load libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(pheatmap)
})

# -----------------------------
# 1️⃣ Load merged Seurat object
# -----------------------------
merged <- readRDS(file.path("merged_outputs/merged_checkpoint_singlets.rds"))

# -----------------------------
# 2️⃣ Rename sample IDs
# -----------------------------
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
# 3️⃣ Create original labels
# -----------------------------
melanoma_clusters <- c("0", "1", "3", "4", "5", "6", "7", "8", "9", "11", "12", "13", "20", "21")

cluster_labels <- c(
  "0"  = "Melanoma_0",
  "1"  = "Melanoma_1",
  "3"  = "Melanoma_3",
  "4"  = "Melanoma_4",
  "5"  = "Melanoma_5",
  "6"  = "Melanoma_6",
  "7"  = "Melanoma_7",
  "8"  = "Melanoma_8",
  "9"  = "Melanoma_9",
  "11" = "Melanoma_11",
  "12" = "Melanoma_12",
  "13" = "Melanoma_13",
  "20" = "Melanoma_20",
  "21" = "Melanoma_21"
)

merged$original_cluster_id <- as.character(merged$seurat_clusters)

cell_ids <- rownames(merged@meta.data)
original_labels <- sapply(as.character(merged$seurat_clusters), function(cl) {
  if (cl %in% names(cluster_labels)) {
    cluster_labels[[cl]]
  } else {
    paste0(cl, "_Other")
  }
})
names(original_labels) <- cell_ids

merged$original_labels <- original_labels

# save full annotation table
write.table(
  merged@meta.data[, c("orig.ident", "sample", "seurat_clusters", "original_cluster_id", "original_labels"), drop = FALSE],
  file = "melanoma_original_labels_all_cells.txt",
  sep = "\t",
  quote = FALSE,
  row.names = TRUE,
  col.names = NA
)

# -----------------------------
# 4️⃣ Subset melanoma clusters
# -----------------------------
set.seed(123)

melanoma_cells <- rownames(merged@meta.data)[
  as.character(merged$seurat_clusters) %in% melanoma_clusters
]

merged_subset <- subset(merged, cells = melanoma_cells)
melanoma_seurat <- subset(merged, cells = melanoma_cells)

message("Cells retained in melanoma subset: ", ncol(melanoma_seurat))
message("Original melanoma cluster counts:")
print(table(melanoma_seurat$original_cluster_id))

# -----------------------------
# 5️⃣ Create output directory
# -----------------------------
output_dir <- "melanoma_clusters_20dim"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# save metadata for subset before reclustering
write.table(
  melanoma_seurat@meta.data[, c("orig.ident", "sample", "seurat_clusters", "original_cluster_id", "original_labels"), drop = FALSE],
  file = file.path(output_dir, "melanoma_subset_metadata_before_reclustering.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = TRUE,
  col.names = NA
)

# -----------------------------
# 6️⃣ Preprocessing and UMAP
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

# Save cell counts per NEW reclustered cluster
cell_counts_new <- table(Idents(melanoma_seurat))
write.table(
  cell_counts_new,
  file = file.path(output_dir, "cell_counts_per_reclustered_cluster.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# Save cell counts per ORIGINAL melanoma label
cell_counts_original <- table(melanoma_seurat$original_labels)
write.table(
  cell_counts_original,
  file = file.path(output_dir, "cell_counts_per_original_label.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# Save cross-table: original labels vs new reclustered clusters
orig_vs_new <- table(
  OriginalLabel = melanoma_seurat$original_labels,
  ReclusteredCluster = Idents(melanoma_seurat)
)
write.table(
  orig_vs_new,
  file = file.path(output_dir, "original_labels_vs_reclustered_clusters.txt"),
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
  "MM3" = "lightpink",
  "MM4" = "tomato2"
)

# UMAP by sample
set.seed(123)
p1 <- DimPlot(melanoma_seurat, group.by = "sample", pt.size = 0.5) +
  scale_color_manual(values = condition_colors) +
  ggtitle("UMAP by Sample")

ggsave(
  filename = file.path(output_dir, "UMAP_by_sample.pdf"),
  plot = p1,
  width = 8,
  height = 7
)

# UMAP by reclustered cluster
set.seed(123)
p2 <- DimPlot(melanoma_seurat, group.by = "seurat_clusters", pt.size = 0.5, label = TRUE) +
  ggtitle("UMAP by Reclustered Cluster")

ggsave(
  filename = file.path(output_dir, "UMAP_by_reclustered_cluster.pdf"),
  plot = p2,
  width = 8,
  height = 7
)

# UMAP by original labels
set.seed(123)
p2a <- DimPlot(
  melanoma_seurat,
  group.by = "original_labels",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.4
) + ggtitle("UMAP — Original Melanoma Labels")

ggsave(
  file.path(output_dir, "UMAP_original_labels.pdf"),
  p2a,
  width = 8,
  height = 7
)

# -----------------------------
# 8️⃣ Merge replicates into conditions
# -----------------------------
melanoma_seurat$condition_group <- ifelse(
  melanoma_seurat$sample %in% c("CM1", "CM2", "CM3"), "CM",
  ifelse(melanoma_seurat$sample %in% c("MM1", "MM2", "MM3", "MM4"), "MM", NA)
)

# UMAP by condition
set.seed(123)
p3 <- DimPlot(melanoma_seurat, group.by = "condition_group", pt.size = 0.5) +
  scale_color_manual(values = c("CM" = "blue", "MM" = "red")) +
  ggtitle("UMAP by Condition")

ggsave(
  filename = file.path(output_dir, "UMAP_by_condition.pdf"),
  plot = p3,
  width = 8,
  height = 7
)

# -----------------------------
# 9️⃣ Save final Seurat object
# -----------------------------
saveRDS(
  melanoma_seurat,
  file = file.path(output_dir, "melanoma_annotated_seurat_20dim.rds")
)

message("✔ Finished")
message("Saved object: ", normalizePath(file.path(output_dir, "melanoma_annotated_seurat_20dim.rds")))
message("Output directory: ", normalizePath(output_dir))