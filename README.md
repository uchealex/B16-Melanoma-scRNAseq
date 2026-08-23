# Single-Cell RNA-seq Analysis of the B16 Melanoma Immune Microenvironment

A reproducible **Seurat-based single-cell RNA-seq (scRNA-seq) workflow in R** for quality control, normalization, feature selection, dimensionality reduction, graph-based clustering, cell-type annotation, cluster marker discovery, and differential expression analysis.

The project is based on a **B16 melanoma mouse dataset** and was developed as a portfolio project demonstrating an end-to-end scRNA-seq analysis workflow suitable for research and bioinformatics roles.

> **Important:** The repository contains the marker and differential-expression result tables generated from the original analysis, but not the raw 10X matrix. The raw count matrix is intentionally excluded because it was not supplied with this repository. To reproduce the complete analysis from raw counts, place the 10X files in `data/raw_10x/` and run the pipeline.

## Analysis overview

```text
10X raw counts
      │
      ▼
Create Seurat object
      │
      ▼
Quality control
(nFeature_RNA, nCount_RNA, mitochondrial RNA)
      │
      ▼
Filtering
      │
      ▼
Log-normalization
      │
      ▼
Highly variable genes
      │
      ▼
Scaling → PCA
      │
      ▼
PC selection
      │
      ▼
KNN graph → Louvain clustering
      │
      ▼
UMAP visualization
      │
      ├───────────────┐
      ▼               ▼
SingleR/celldex     Cluster markers
cell-type annotation       │
      │                     ▼
      ▼               Cluster 0 vs 1
Annotated UMAP              DE analysis
                            │
                            ▼
                       Volcano plot
```

## Key results available in this repository

The supplied marker table contains **85 marker genes across 17 clusters (0–16), with the top 5 markers per cluster**.

Examples of high-ranking cluster markers include:

| Cluster | Representative markers | Biological interpretation* |
|---|---|---|
| 0 | `Ly6i`, `Cxcl10`, `Ms4a4c`, `Il1b` | inflammatory/activated myeloid program |
| 1 | `Cd209f`, `Cd209g`, `C6`, `Lyve1`, `Cd163` | macrophage-like / scavenging program |
| 2 | `Cxcl3`, `Mmp12`, `Arg1` | activated myeloid / inflammatory-remodeling program |
| 6 | `Cxcr6`, `Lag3` | activated lymphocyte/NK-associated program |
| 8 | `Cd209a`, `H2-Ob`, `Xcr1` | dendritic-cell-associated program |
| 12 | `Ncr1`, `Klrb1c`, `Klra4`, `Gzma` | NK-cell-associated program |
| 16 | `Gypa`, `Alas2`, `Hba-a1` | erythroid/blood-cell-associated program |

\*These are **biological interpretations of marker patterns**, not definitive cell-type calls. The original pipeline uses SingleR/celldex for automated annotation and should be validated with canonical marker genes and, where appropriate, reference mapping.

The supplied cluster 0 vs cluster 1 differential-expression table contains **2,323 genes**, of which **1,557 meet the stored significance criterion** (`adjusted P < 0.05` and `|log2FC| > 0.5`).

Among the strongest positive markers for cluster 0 relative to cluster 1 are:

- `Ly6i`
- `Gm9733`
- `Ass1`
- `Ly6c2`
- `Upp1`
- `Cxcl9`
- `Klrk1`
- `Irg1`
- `Il1b`
- `Ptgs2`

The strongest genes in the opposite direction include `Gas6`, `Serpinb6a`, `Igf1`, `Cbr2`, and `Folr2`, supporting a substantial transcriptional distinction between the two clusters.

## Figures

The original R analysis generates six primary figures. Place the corresponding SVG files in `figures/` using these names:

1. `figure1_qc_violin.svg` — QC metrics before filtering
2. `figure2_variable_features.svg` — highly variable genes
3. `figure3_elbow_plot.svg` — PCA elbow plot
4. `figure4_umap_clusters.svg` — UMAP colored by cluster
5. `figure5_umap_celltypes.svg` — UMAP colored by SingleR-predicted cell type
6. `figure6_volcano_cluster0_vs_cluster1.svg` — cluster 0 vs cluster 1 volcano plot

If your existing figures have different filenames, either rename them or update the image paths in this README.

## Repository structure

```text
scRNAseq_Seurat_B16_Melanoma/
├── README.md
├── LICENSE
├── .gitignore
├── DESCRIPTION
├── renv.lock                  # optional environment lockfile placeholder
├── data/
│   ├── raw_10x/               # place 10X matrix files here; not included
│   ├── cluster_markers.csv
│   └── cluster0_vs_cluster1_DEGs.csv
├── figures/
│   └── .gitkeep
├── results/
│   ├── cluster_markers_top5.csv
│   └── cluster0_vs_cluster1_DEGs.csv
├── scripts/
│   ├── 00_run_pipeline.R
│   ├── 01_qc_and_preprocessing.R
│   ├── 02_dimensionality_reduction_clustering.R
│   ├── 03_cell_type_annotation.R
│   ├── 04_marker_and_DE_analysis.R
│   └── 05_make_summary_tables.R
├── R/
│   └── plotting_helpers.R
└── docs/
    └── methods.md
```

## Requirements

The workflow uses:

- R
- Seurat
- ggplot2
- dplyr
- SingleR
- celldex

The original analysis uses Seurat's `layer = "data"` syntax, so a recent Seurat release is recommended.

### Install packages

```r
install.packages(c("Seurat", "ggplot2", "dplyr"))

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("SingleR", "celldex"))
```

## Input data

For a standard 10X Genomics dataset, put the raw files in:

```text
data/raw_10x/
├── matrix.mtx
├── barcodes.tsv
└── features.tsv
```

or the compressed equivalents:

```text
matrix.mtx.gz
barcodes.tsv.gz
features.tsv.gz
```

The main script can also be modified to point directly to an existing 10X directory.

## Running the pipeline

From the repository root:

```bash
Rscript scripts/00_run_pipeline.R
```

The pipeline is split into logical stages so that individual analyses can be rerun independently.

### Stage 1 — QC and preprocessing

Creates the Seurat object, adds metadata, calculates mitochondrial RNA percentage, generates QC plots, filters low-quality cells, normalizes expression, and identifies highly variable genes.

Current filtering thresholds:

```text
nFeature_RNA > 200
nFeature_RNA < 6000
percent.mt < 15
```

### Stage 2 — PCA, neighbors, clustering and UMAP

The workflow:

1. scales the expression matrix;
2. runs PCA with 50 components;
3. examines the elbow plot;
4. selects 15 PCs;
5. constructs a nearest-neighbor graph;
6. clusters cells at resolution 0.6;
7. computes UMAP using PCs 1–15.

These parameters reproduce the analysis represented by the supplied R code.

### Stage 3 — Cell-type annotation

SingleR is used with the `MouseRNAseqData()` reference from celldex.

The predicted labels are stored as:

```text
seurat_object$celltype
```

Automated annotation is treated as an initial annotation layer rather than an unquestionable ground truth.

### Stage 4 — Marker genes and differential expression

`FindAllMarkers()` identifies positive marker genes for every cluster.

The repository preserves the original criterion:

```text
min.pct = 0.25
logfc.threshold = 0.25
```

The top five markers by average log2 fold change are retained for each cluster.

Cluster 0 vs cluster 1 differential expression is performed with:

```text
ident.1 = 0
ident.2 = 1
min.pct = 0.25
logfc.threshold = 0.25
```

The volcano plot defines significance as:

```text
adjusted P < 0.05 AND |average log2 fold change| > 0.5
```

## Reproducibility notes

The original analysis manually assigns:

```r
seurat_object$genotype <- "WT"
seurat_object$sample <- "sample1"
```

This is appropriate only if the raw dataset truly represents a WT sample named `sample1`. For a multi-sample project, metadata should instead be imported from a sample sheet and encoded before integration or downstream comparisons.

For a publication-grade analysis, additional steps may be appropriate depending on the experimental design:

- doublet detection;
- ambient RNA assessment;
- cell-cycle scoring;
- sample-level QC;
- batch-effect assessment/correction;
- biological replicate-aware differential expression;
- pseudobulk analysis;
- reference-based annotation validation;
- pathway enrichment;
- ligand-receptor analysis;
- sensitivity analysis for QC and clustering parameters.

## Portfolio skills demonstrated

This project demonstrates:

**Single-cell analysis**
- 10X Genomics data ingestion
- Seurat object construction
- cell-level QC
- mitochondrial-content assessment
- expression filtering
- normalization
- highly variable gene selection

**Dimensionality reduction and clustering**
- PCA
- principal-component selection
- KNN graph construction
- graph-based clustering
- UMAP

**Cell annotation**
- SingleR
- celldex reference datasets
- marker-based biological interpretation

**Statistical analysis**
- cluster marker identification
- differential expression
- adjusted P-values
- log2 fold-change thresholds
- volcano visualization

**Reproducible research**
- modular R scripts
- structured outputs
- publication-oriented figures
- explicit analysis parameters
- GitHub-ready project organization

## Suggested resume entry

**Single-Cell RNA-seq Analysis of the B16 Melanoma Microenvironment | R / Seurat**

Developed an end-to-end single-cell RNA-seq workflow for a murine B16 melanoma dataset using Seurat, covering cell-level quality control, normalization, highly variable gene selection, PCA/UMAP dimensionality reduction, graph-based clustering, SingleR cell-type annotation, cluster marker identification, and differential expression analysis. Identified 17 transcriptionally distinct clusters and characterized cluster-specific expression programs, including inflammatory myeloid, macrophage/dendritic, NK-associated, and erythroid signatures; performed differential expression between clusters 0 and 1 and visualized significant transcriptional differences using a volcano plot.

## Scientific interpretation

The marker profiles indicate substantial cellular heterogeneity within the B16 melanoma-associated dataset. Cluster 0 is characterized by inflammatory genes such as `Cxcl10` and `Il1b`, whereas cluster 1 has a macrophage-associated program featuring `Lyve1`, `Cd163`, and `Cd209` family genes. Other clusters show signatures consistent with dendritic-cell, NK-cell, cycling, stromal-like, and erythroid/blood-associated populations.

The cluster 0 vs cluster 1 analysis further supports this distinction. Cluster 0 shows strong enrichment of inflammatory and interferon-associated genes including `Ly6i`, `Cxcl9`, `Ly6c2`, `Irg1`, and `Il1b`, while cluster 1-associated genes include `Gas6`, `Igf1`, `Folr2`, and `Cbr2`.

These interpretations should be considered **hypothesis-generating** unless supported by additional marker validation, replicate-aware analysis, and/or orthogonal biological evidence.

## Citation

If this workflow is used in a scientific project, cite the software and reference resources used by the analysis, including Seurat, SingleR, celldex, and the relevant 10X Genomics dataset.

## License

MIT License. See `LICENSE`.
