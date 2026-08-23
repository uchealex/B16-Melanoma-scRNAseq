# Results

The repository includes supplied marker and differential-expression results in `data/`.

When the full pipeline is run, generated tables are written here, including:

- `all_cluster_markers.csv`
- `cluster_markers_top5.csv`
- `cluster0_vs_cluster1_DEGs.csv`
- `cluster_celltype_counts.csv`
- `marker_summary.csv`
- `DE_summary.csv`

The Seurat `.rds` objects are ignored by Git by default because they can be large.
