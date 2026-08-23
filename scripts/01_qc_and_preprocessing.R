# ============================================================
# 01_qc_and_preprocessing.R
# ============================================================

library(Seurat)
library(ggplot2)

repo_root <- normalizePath(".", mustWork = TRUE)
raw_dir <- file.path(repo_root, "data", "raw_10x")
fig_dir <- file.path(repo_root, "figures")
result_dir <- file.path(repo_root, "results")

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)

if (!dir.exists(raw_dir)) {
  stop(
    "Raw 10X directory not found: ", raw_dir,
    "\nPlace matrix.mtx(.gz), barcodes.tsv(.gz), and features.tsv(.gz) in data/raw_10x/."
  )
}

raw_data <- Read10X(data.dir = raw_dir)

message("Raw matrix dimensions: ", paste(dim(raw_data), collapse = " x "))

seurat_object <- CreateSeuratObject(
  counts = raw_data,
  project = "B16_Melanoma",
  min.cells = 3,
  min.features = 200
)

# Original analysis metadata.
seurat_object$genotype <- "WT"
seurat_object$sample <- "sample1"

# Mitochondrial genes in the supplied mouse workflow use the mt- prefix.
seurat_object[["percent.mt"]] <- PercentageFeatureSet(
  seurat_object,
  pattern = "^mt-"
)

pdf(file.path(fig_dir, "figure1_qc_violin.pdf"), width = 10, height = 4)
print(
  VlnPlot(
    seurat_object,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    pt.size = 0.1,
    ncol = 3
  )
)
dev.off()

png(file.path(fig_dir, "figure1_qc_violin.png"), width = 1800, height = 700, res = 180)
print(
  VlnPlot(
    seurat_object,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    pt.size = 0.1,
    ncol = 3
  )
)
dev.off()

seurat_object <- subset(
  seurat_object,
  subset = nFeature_RNA > 200 &
           nFeature_RNA < 6000 &
           percent.mt < 15
)

seurat_object <- NormalizeData(
  seurat_object,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

seurat_object <- FindVariableFeatures(
  seurat_object,
  selection.method = "vst",
  nfeatures = 2000
)

var_plot <- VariableFeaturePlot(seurat_object)

var_plot_labeled <- LabelPoints(
  plot = var_plot,
  points = head(VariableFeatures(seurat_object), 20),
  repel = TRUE
)

pdf(file.path(fig_dir, "figure2_variable_features.pdf"), width = 9, height = 6)
print(var_plot_labeled)
dev.off()

png(file.path(fig_dir, "figure2_variable_features.png"), width = 1600, height = 1100, res = 180)
print(var_plot_labeled)
dev.off()

saveRDS(
  seurat_object,
  file.path(result_dir, "01_preprocessed_seurat.rds")
)
