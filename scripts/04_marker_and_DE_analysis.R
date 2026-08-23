# ============================================================
# 04_marker_and_DE_analysis.R
# Marker genes and cluster 0 vs cluster 1 differential expression
# ============================================================

library(Seurat)
library(dplyr)
library(ggplot2)

repo_root <- normalizePath(".", mustWork = TRUE)
result_dir <- file.path(repo_root, "results")
fig_dir <- file.path(repo_root, "figures")

seurat_object <- readRDS(
  file.path(result_dir, "03_annotated_seurat.rds")
)

markers <- FindAllMarkers(
  seurat_object,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

top_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(
    n = 5,
    order_by = avg_log2FC
  ) %>%
  ungroup()

write.csv(
  markers,
  file.path(result_dir, "all_cluster_markers.csv"),
  row.names = FALSE
)

write.csv(
  top_markers,
  file.path(result_dir, "cluster_markers_top5.csv"),
  row.names = FALSE
)

de_genes <- FindMarkers(
  seurat_object,
  ident.1 = 0,
  ident.2 = 1,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

de_genes$gene <- rownames(de_genes)

de_genes$significance <- ifelse(
  de_genes$p_val_adj < 0.05 &
    abs(de_genes$avg_log2FC) > 0.5,
  "Yes",
  "No"
)

write.csv(
  de_genes,
  file.path(result_dir, "cluster0_vs_cluster1_DEGs.csv"),
  row.names = FALSE
)

# Avoid Inf on the volcano plot when adjusted P values are exactly zero.
de_genes$plot_p_adj <- pmax(
  de_genes$p_val_adj,
  .Machine$double.xmin
)

volcano_plot <- ggplot(
  de_genes,
  aes(
    x = avg_log2FC,
    y = -log10(plot_p_adj),
    colour = significance
  )
) +
  geom_point(alpha = 0.8) +
  scale_color_manual(values = c("grey", "red")) +
  theme_minimal() +
  labs(
    title = "Volcano Plot: cluster 0 vs cluster 1",
    x = "Log2 fold change",
    y = "-log10 adjusted P-value"
  )

pdf(file.path(fig_dir, "figure6_volcano_cluster0_vs_cluster1.pdf"),
    width = 8, height = 6)
print(volcano_plot)
dev.off()

png(file.path(fig_dir, "figure6_volcano_cluster0_vs_cluster1.png"),
    width = 1500, height = 1100, res = 180)
print(volcano_plot)
dev.off()
