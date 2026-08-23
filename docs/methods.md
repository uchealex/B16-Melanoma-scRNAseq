# Methods

## Data preprocessing

Raw 10X count data are imported with `Read10X()` and represented as a Seurat object. Genes detected in fewer than three cells and cells with fewer than 200 detected genes are excluded during object construction.

The percentage of mitochondrial transcripts is calculated using the mouse mitochondrial gene prefix `mt-`.

Cells are retained when:

- `nFeature_RNA > 200`
- `nFeature_RNA < 6000`
- `percent.mt < 15`

Expression values are normalized using Seurat's LogNormalize method with a scale factor of 10,000.

## Feature selection

The 2,000 most variable genes are selected using the variance-stabilizing transformation (`vst`) method.

## Dimensionality reduction and clustering

Expression values are centered and scaled before PCA. Fifty principal components are computed, and the elbow plot is used to assess dimensionality. The original workflow uses the first 15 PCs for downstream neighbor graph construction and UMAP.

Graph-based clustering is performed at resolution 0.6.

## Cell-type annotation

Cell identities are predicted using SingleR against the mouse RNA-seq reference supplied by celldex (`MouseRNAseqData`).

Automated reference annotation should be considered an initial hypothesis and validated against canonical marker genes and the biological context of the experiment.

## Marker analysis

Cluster-specific positive markers are identified with `FindAllMarkers()` using:

- `only.pos = TRUE`
- `min.pct = 0.25`
- `logfc.threshold = 0.25`

The top five genes per cluster are selected by average log2 fold change.

## Differential expression

Cluster 0 is compared with cluster 1 using `FindMarkers()` with:

- `ident.1 = 0`
- `ident.2 = 1`
- `min.pct = 0.25`
- `logfc.threshold = 0.25`

Genes are classified as significant for the volcano plot when:

```text
adjusted P < 0.05
AND
|average log2 fold change| > 0.5
```

For visualization, zero adjusted P-values are replaced by the smallest positive floating-point value before `-log10()` transformation.

## Interpretation

The supplied result tables contain 17 clusters and show transcriptional programs compatible with multiple myeloid, lymphoid, dendritic, stromal-like, cycling, and erythroid/blood-associated populations.

The analysis is intentionally presented as a reproducible workflow rather than a claim that automated annotation alone establishes definitive cell identities.
