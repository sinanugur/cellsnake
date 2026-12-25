# Quickstart

## Run your own samples

[Install cellsnake](release.md) and put your filtered Cell Ranger outputs in `data/`, one folder per capture. You can also use a [sample sheet or count matrix](inputs.md).

```bash
cellsnake run data/ -o study
```

Open `study/results/index.html` and review the QC summary for each sample before interpreting clusters or markers. The complete Seurat object is in `study/results/default/seurat.rds`. Run `cellsnake run -o study` to resume with the saved settings.

To review filtering first, add `--until qc` to the first command. Inspect `study/results/qc/report.html`, then resume to finish the analysis.

## Practice with example data

Follow the [four-donor PBMC tutorial](pbmc.md) for real data. For a small offline exercise, run the commands below from an empty directory. The two synthetic captures each have 60 cells and 160 genes. The exercise changes filtering and clustering settings for these small matrices.

### Review capture quality

```bash
cellsnake example
cellsnake run demo-input -o study --until qc
```

Open `study/results/qc/report.html`. Inspect the thresholds, matches for mitochondrial genes, number of cells removed and the per-cell reasons. With your own data, confirm the species and inspect these summaries before changing thresholds. Use one cell-called matrix per physical capture. You can add donor and condition columns to `study/samples.csv`.

### Establish a baseline

```bash
cellsnake run -o study --qc none --resolution 0.5 --resolutions 0.3,1.1
cellsnake run -o study --dry-run
```

The synthetic example deliberately retains all nonempty cells so the expected total is 120. The primary partition is 0.5. Compare the alternate partitions in `results/default/report.html`. All three reuse the same graph. Only the primary labels determine the fast descriptive ranking.

The baseline should write a complete `study/results/default/seurat.rds` containing 160 features and 120 cells. In the dry run, each numerical stage should show `0 scheduled`. If you see work scheduled, check [cache reuse](reruns.md).

### Compare strategies

```bash
cellsnake run -o study --name aligned --integrate rpca
cellsnake run -o study --name individual --from default --independent
cellsnake config -o study --diff default aligned
cellsnake run -o study --analyses default,aligned,individual --verify
```

Open `study/results/index.html`. Inspect both UMAP colorings and sample composition. The RPCA result includes the uncorrected UMAP for comparison. You can substitute `cca` in a new analysis. Check biological preservation when batch and condition overlap. Independent mode creates separate results in `individual/samples/A` and `individual/samples/B`. Cluster numbers have meaning only within their own partition.

### Test markers and export later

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

### Inspect storage

```bash
cellsnake status -o study
cellsnake cache info -o study
cellsnake cache clean -o study --dry-run
```

The preview lists only cache entries that no registered analysis or published result needs. Keep the history and original inputs for reproducibility.
