# ============================================================
# 03_cell_type_annotation.R
# Cell-type annotation using SingleR + celldex
# ============================================================

library(Seurat)
library(SingleR)
library(celldex)
library(ggplot2)

repo_root <- normalizePath(".", mustWork = TRUE)
result_dir <- file.path(repo_root, "results")
fig_dir <- file.path(repo_root, "figures")

seurat_object <- readRDS(
  file.path(result_dir, "02_clustered_seurat.rds")
)

ref <- MouseRNAseqData()

annotations <- SingleR(
  test = GetAssayData(
    seurat_object,
    layer = "data"
  ),
  ref = ref,
  labels = ref$label.main
)

seurat_object$celltype <- annotations$labels

annotation_plot <- DimPlot(
  seurat_object,
  group.by = "celltype",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("UMAP: Annotated Cell Types")

pdf(file.path(fig_dir, "figure5_umap_celltypes.pdf"), width = 10, height = 7)
print(annotation_plot)
dev.off()

png(file.path(fig_dir, "figure5_umap_celltypes.png"), width = 1800, height = 1300, res = 180)
print(annotation_plot)
dev.off()

annotation_table <- as.data.frame(table(
  Cluster = seurat_object$seurat_clusters,
  CellType = seurat_object$celltype
))

write.csv(
  annotation_table,
  file.path(result_dir, "cluster_celltype_counts.csv"),
  row.names = FALSE
)

saveRDS(
  seurat_object,
  file.path(result_dir, "03_annotated_seurat.rds")
)
