# Quickstart

[Install CellSnake](release.md), activate the environment and run the commands from the extracted distribution. The fixture has two captures with overlapping barcode names and reversed feature order. Each has 60 synthetic cells and 160 genes. Use it to inspect command behavior, file formats and reuse.

The [four-donor PBMC tutorial](pbmc.md) provides an alternative real-data example. For that example, use a separate project and the default filtering. The synthetic walkthrough below changes the QC settings.

## Review capture quality

```bash
Rscript --vanilla tests/fixtures/joint.R demo-input
cellsnake init demo-input -o study --full
cellsnake run -o study --until qc
```

Open `study/results/qc/report.html`. Inspect the thresholds, matches for mitochondrial genes, number of cells removed and the per-cell reasons. With your own data, confirm the species and inspect these summaries before changing thresholds. Use one cell-called matrix per physical capture. You can add donor and condition columns to `study/samples.csv`.

## Establish a baseline

```bash
cellsnake run -o study --name default --qc none --nfeatures 100 --npcs 20 --dims 10 --resolution 0.5 --resolutions 0.3,1.1 --cores 2
cellsnake run -o study --name default --dry-run
```

The synthetic example deliberately retains all nonempty cells so the expected total is 120. The primary partition is 0.5. Compare the alternate partitions in `results/default/report.html`. All three reuse the same graph. Only the primary labels determine the fast descriptive ranking.

The baseline should write a complete `study/results/default/seurat.rds` containing 160 features and 120 cells. In the dry run, each numerical stage should show `0 scheduled`. If you see work scheduled, check [cache reuse](reruns.md).

## Compare strategies

```bash
cellsnake run -o study --name aligned --from default --integrate rpca --batch sample --cores 2
cellsnake run -o study --name individual --from default --independent --cores 2
cellsnake config -o study --diff default aligned
cellsnake run -o study --analyses default,aligned,individual --verify
```

Open `study/results/index.html`. Inspect both UMAP colorings and sample composition. The RPCA result includes the uncorrected UMAP for comparison. You can substitute `cca` in a new analysis. Check biological preservation when batch and condition overlap. Independent mode creates separate results in `individual/samples/A` and `individual/samples/B`. Cluster numbers have meaning only within their own partition.

## Test markers and export later

```bash
cellsnake run -o study --name tested --from default --markers wilcox --no-export
cellsnake plot -o study --name tested --genes Gene8,ID14 --format png
cellsnake export -o study --name tested
cellsnake history -o study --name tested
```

Compare `tables/ranked_markers.tsv` under `default` with `tables/wilcox_markers.tsv` under `tested`. Both use normalized RNA. The latter returns Seurat's statistical columns. Treat the results as exploratory cluster markers.

```r
library(Seurat)
obj <- readRDS("study/results/tested/seurat.rds")
stopifnot(ncol(obj) == 120, validObject(obj))
table(obj$sample, Idents(obj))
obj@misc$cellsnake$effective
```

For doublet detection, use the [real PBMC captures](pbmc.md). Tiny synthetic captures can yield unreliable predictions.

## Inspect storage

```bash
cellsnake status -o study
cellsnake cache info -o study
cellsnake cache clean -o study --dry-run
```

The preview lists only cache entries that no registered analysis or published result needs. Keep the history and original inputs for reproducibility.
