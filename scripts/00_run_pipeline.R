# ============================================================
# 00_run_pipeline.R
# End-to-end entry point for the B16 melanoma scRNA-seq workflow
# ============================================================

options(stringsAsFactors = FALSE)

repo_root <- normalizePath(".", mustWork = TRUE)

source(file.path(repo_root, "scripts", "01_qc_and_preprocessing.R"))
source(file.path(repo_root, "scripts", "02_dimensionality_reduction_clustering.R"))
source(file.path(repo_root, "scripts", "03_cell_type_annotation.R"))
source(file.path(repo_root, "scripts", "04_marker_and_DE_analysis.R"))

message("Pipeline completed successfully.")
