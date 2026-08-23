# ============================================================
# 02_dimensionality_reduction_clustering.R
# ============================================================

library(Seurat)
library(ggplot2)

repo_root <- normalizePath(".", mustWork = TRUE)
result_dir <- file.path(repo_root, "results")
fig_dir <- file.path(repo_root, "figures")

seurat_object <- readRDS(
  file.path(result_dir, "01_preprocessed_seurat.rds")
)

seurat_object <- ScaleData(seurat_object)

seurat_object <- RunPCA(
  seurat_object,
  npcs = 50
)

pdf(file.path(fig_dir, "figure3_elbow_plot.pdf"), width = 8, height = 6)
print(ElbowPlot(seurat_object, ndims = 50))
dev.off()

png(file.path(fig_dir, "figure3_elbow_plot.png"), width = 1400, height = 1000, res = 180)
print(ElbowPlot(seurat_object, ndims = 50))
dev.off()

pcs <- 15

seurat_object <- FindNeighbors(
  seurat_object,
  dims = 1:pcs
)

seurat_object <- FindClusters(
  seurat_object,
  resolution = 0.6
)

seurat_object <- RunUMAP(
  seurat_object,
  dims = 1:pcs
)

cluster_plot <- DimPlot(
  seurat_object,
  reduction = "umap",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("UMAP: clustered cells")

pdf(file.path(fig_dir, "figure4_umap_clusters.pdf"), width = 8, height = 6)
print(cluster_plot)
dev.off()

png(file.path(fig_dir, "figure4_umap_clusters.png"), width = 1500, height = 1100, res = 180)
print(cluster_plot)
dev.off()

saveRDS(
  seurat_object,
  file.path(result_dir, "02_clustered_seurat.rds")
)
