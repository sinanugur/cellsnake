# Scientific workflow

CellSnake starts from cell-called UMI counts. It computes quality metrics and exclusion decisions for each capture, then uses all retained cells in a joint Seurat v5 analysis by default. The default has no batch correction or doublet detection.

## Review quality before clustering

```bash
cellsnake run samples.csv -o study --until qc
```

Open `study/results/qc/report.html`. For each sample, compare input and retained counts, median counts and features, mitochondrial fractions and gene matches. For a specific decision, inspect `<sample>/cells.tsv.gz` and `<sample>/summary.json` under the QC directory. A cell may fail several thresholds.

| Mode | How cells pass |
|---|---|
| `--qc auto` | Estimate lower bounds on log1p counts and detected features, and an upper bound on mitochondrial percentage, within each capture. |
| `--qc fixed` | Apply only numeric bounds. Supply at least one numeric threshold in the analysis. |
| `--qc none` | Keep all nonempty cells before optional doublet removal. |

Automatic bounds use the median plus or minus `qc.nmads` scaled median absolute deviations (MADs), with a default multiplier of 3. CellSnake estimates them from nonempty cells and back-transforms log bounds. A value exactly on the limit passes. A numeric override replaces its corresponding automatic bound. The [sample sheet](inputs.md) can override a limit for a single capture.

An adaptive check is skipped if fewer than 50 usable values are available or the MAD is zero. Missing mitochondrial matches make the percentage unavailable. A numeric mitochondrial cutoff then stops the run. Check `project.species` and the gene patterns. High counts and high feature numbers alone are flags unless you set numeric upper limits. Inspect warnings when a sample loses more than 30% of its cells.

For example, compare a fixed filter with the saved defaults before committing to it. Choose limits appropriate to your own tissue.

```bash
cellsnake run -o study --name fixed --from default --until qc \
  --qc fixed --min-features 200 --max-mito 15
cellsnake config -o study --diff default fixed
```

When QC decisions differ, inspect `study/results/default/qc/` and `study/results/fixed/qc/`. Use `cellsnake run -o study --name default` to continue the original analysis.

## Optional doublet detection

Use one physical capture per sample row. Keep donors multiplexed in one capture together for scoring. Repeated nonempty `capture` or `capture_id` values are rejected when detection is enabled. Install [scDblFinder in a compatible environment](release.md) first.

```bash
cellsnake run -o study --name flagged --from default \
  --doublets scdblfinder --doublet-action flag --until qc
cellsnake run -o study --name flagged
cellsnake run -o study --name removed --from flagged --doublet-action remove
```

scDblFinder scores nonempty cells before final filtering using random mode and a serial worker per capture. With `--doublet-rate auto` the package estimates the rate. An explicit rate such as `0.06` is an expected fraction of 6% per capture. The observed fraction may differ.

**Flag** adds predictions without changing cell membership. **Remove** also excludes predicted doublets, even with `--qc none`. Compare total calls with the number of *additional* removals after ordinary QC. The [PBMC example](pbmc.md) illustrates the difference.

## Normalize and find neighborhoods

1. Match features by ID, preserve the ID-to-symbol mapping, and prefix barcodes by sample. CellSnake creates a Seurat RNA assay with capture-specific layers.
2. Seurat LogNormalize divides each cell's counts by its library size, multiplies by 10,000 and applies `log1p`. VST selects up to 2,000 variable features by default across the layers.
3. Scale variable features and compute up to 50 approximate principal components (PCs). CellSnake limits PCs by the numbers of cells and variable features. Check actual values in `parameters.yaml`.
4. Use the first 30 available dimensions of PCA or an [integrated reduction](integration.md). Annoy finds 20 neighbors by default. Louvain clustering uses the shared nearest-neighbor graph at resolution 0.8.
5. Compute a separate UMAP with R's uwot backend, 30 neighbors, cosine distance and minimum distance 0.3. UMAP displays the cells. Cluster membership comes from the graph, so changing the UMAP appearance alone leaves the partition unchanged.

## Choose a marker method

Markers compare each primary cluster with the remaining cells using joined, normalized RNA, including after integration.

**Fast descriptive ranks** are the default. For each feature, CellSnake reverses the log transform, then computes means and detection fractions inside and outside the cluster. The effect is `log2((mean_in + 1) / (mean_out + 1))`. By default a feature needs at least 10% detection inside the cluster, a log2 fold change of at least 0.25 and a positive difference in detection fractions. Sorting uses descending absolute effect, descending absolute prevalence difference and stable ID. These rankings have no p-values.

**Wilcoxon** uses Seurat `FindAllMarkers` with `test.use = "wilcox"`. A contrast needs at least three cells on each side. The output uses a raw p-value reporting threshold of 0.01 and includes adjusted p-values. The worker announces the backend. Base R can be slow on large datasets. See [measured times](benchmarks.md) and [the output columns](results.md).

```bash
cellsnake run -o study --name tested --from default --markers wilcox
```

Use `--markers none` to skip ranking. Both methods are exploratory cluster comparisons. A condition-level comparison needs a separate analysis that accounts for biological replicates.
