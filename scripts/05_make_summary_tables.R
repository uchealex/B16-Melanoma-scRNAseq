# ============================================================
# 05_make_summary_tables.R
# Utility script for inspecting the supplied analysis outputs.
# Does not require the raw scRNA-seq matrix.
# ============================================================

library(dplyr)

repo_root <- normalizePath(".", mustWork = TRUE)

markers <- read.csv(
  file.path(repo_root, "data", "cluster_markers.csv"),
  check.names = FALSE
)

de <- read.csv(
  file.path(repo_root, "data", "cluster0_vs_cluster1_DEGs.csv"),
  check.names = FALSE
)

marker_summary <- markers %>%
  group_by(cluster) %>%
  summarise(
    n_markers = n(),
    top_marker = gene[which.max(avg_log2FC)],
    top_avg_log2FC = max(avg_log2FC, na.rm = TRUE),
    .groups = "drop"
  )

de_summary <- de %>%
  summarise(
    n_genes = n(),
    n_significant = sum(significance == "Yes"),
    n_up_cluster0 = sum(significance == "Yes" & avg_log2FC > 0),
    n_up_cluster1 = sum(significance == "Yes" & avg_log2FC < 0)
  )

dir.create(
  file.path(repo_root, "results"),
  showWarnings = FALSE,
  recursive = TRUE
)

write.csv(
  marker_summary,
  file.path(repo_root, "results", "marker_summary.csv"),
  row.names = FALSE
)

write.csv(
  de_summary,
  file.path(repo_root, "results", "DE_summary.csv"),
  row.names = FALSE
)

print(marker_summary)
print(de_summary)
