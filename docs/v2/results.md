# Results and interpretation

Start with `results/index.html` inside the project. It links to published analyses, their reports and QC summaries. Keep linked files together when copying the offline site. You can move a complete `seurat.rds` independently.

## Where to look

| Location under `results/` | What to check |
|---|---|
| `qc/report.html` | Input and retained counts, applied limits and warnings. When QC differs by analysis, use `<name>/qc/report.html`. |
| `comparison.tsv` | Analysis mode, integration, markers, doublets, primary resolution, cell count, clusters and freshness |
| `agreement.tsv` | Adjusted Rand index for pairs of current partitions with identical cell IDs. Absent when there is no eligible pair. |
| `<name>/report.html` | UMAP, PCA, cluster composition, resolution comparisons and available markers |
| `<name>/parameters.yaml` | Requested settings, effective dimensions and software versions |
| `<name>/tables/metadata.tsv` | One row per retained cell with stable IDs, sample annotations, QC and cluster labels |
| `<name>/figures/` | Saved figures and report previews |
| `<name>/plots/` | Gene plots requested after analysis |
| `<name>/seurat.rds` | Complete joint object when export is enabled |

For independent analyses, open `<name>/samples/<sample>/` for each capture's tables, plots and object. A QC-only run has no cluster or marker outputs. A deferred export can be created with `cellsnake export -o study --name default`.

## Read a complete Seurat object

After the [quickstart](tutorial.md), open R in the directory containing `study/`.

```r
library(Seurat)
obj <- readRDS("study/results/default/seurat.rds")
validObject(obj)
Layers(obj[["RNA"]])
Reductions(obj)
table(obj$sample, Idents(obj))
DimPlot(obj, reduction = "umap", group.by = "sample")
obj@misc$cellsnake$effective
```

The RNA assay keeps joined counts, normalized data and scaled variable features. The object includes cell and feature metadata, PCA, neighbor graphs, UMAP and primary identities. An integrated object also retains `umap.unintegrated` and the corresponding `integrated.rpca` or `integrated.cca` reduction. Use `obj@misc$cellsnake` to see configuration, versions and artifact references.

## Read the marker tables

**Descriptive ranking** writes `tables/ranked_markers.tsv`. Use `id` to track the original feature and `feature` to find its unique Seurat name. `n_in` and `n_out` give group sizes. `mean_in` and `mean_out` use linear normalized RNA. `pct_in` and `pct_out` are fractions between 0 and 1. A value of 0.75 means 75% detection. `delta_pct` is the inside fraction minus the outside fraction.

**Wilcoxon testing** writes `tables/wilcox_markers.tsv` with `p_val`, `p_val_adj`, `avg_log2FC`, `pct.1` and `pct.2`. The backend appears in `parameters.yaml`. Raw p-values determine the initial order. Because the methods rank genes differently, their top hits can differ even for the same cells.

**No markers** can mean that only one cluster exists, no eligible contrast passed the thresholds, or `--markers none` was selected. A completed ranking with no hits still has column headers.

## Compare partitions

An adjusted Rand index of 1 means two partitions agree up to relabeling. It says nothing about cell types. Look for a corresponding composition change in `tables/cluster_composition.tsv` and use `tables/resolution_overlap.tsv` to follow splits across resolutions. Compare the [four-donor example](pbmc.md) for a case where donor composition changed after integration.
