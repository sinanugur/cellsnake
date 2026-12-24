# Four-donor PBMC tutorial

**Do the same cells cluster together after donor integration?** In this example you will follow a donor-enriched cluster from QC through marker ranking, then compare two integration methods on the same retained cells.

The figures and numbers below come from the first repetition of the **CellSnake 2.0.0rc1** benchmark. The commands use the RC2 CLI. Different software environments can change partitions and cluster labels. Use the tables from your own run when interpreting a cluster.

## 1. Download four filtered matrices

Start in the extracted source directory with [CellSnake installed](release.md). Use a fresh `pbmc` project. Allow about 102 MiB for the inputs and several GiB for checkpoints, history and exported objects. The [benchmark](benchmarks.md) gives measured resource use.

```bash
Rscript --vanilla tools/pbmc22k.R pbmc-input
cellsnake run pbmc-input/samples.csv -o pbmc --name baseline --until qc --cores 4
```

The R helper downloads four filtered HDF5 matrices, verifies SHA-256 checksums and creates `pbmc-input/samples.csv`. It reuses verified files. Each donor has one capture, so `sample` and `donor` define the same groups in this example.

## 2. Investigate the largest QC loss

Open `pbmc/results/qc/report.html`. All four matrices have 38,606 feature IDs. Their columns total 22,203 barcodes, 13 more than the 22,190 cells listed across the dataset pages. We used every matrix column.

| Capture | Input | Removed | Retained | Retained (%) |
|---|---:|---:|---:|---:|
| D1 | 5,710 | 353 | 5,357 | 93.8 |
| D2 | 5,989 | 824 | 5,165 | 86.2 |
| D3 | 4,782 | 334 | 4,448 | 93.0 |
| D4 | 5,722 | 540 | 5,182 | 90.6 |
| **Total** | **22,203** | **2,051** | **20,152** | **90.8** |

D2 lost the largest fraction. Look inside its QC record before changing the thresholds. Run the R examples from the directory containing `pbmc/`.

```r
qc <- "pbmc/results/qc"
d2 <- jsonlite::read_json(file.path(qc, "D2/summary.json"))
unlist(d2$thresholds)
unlist(d2$failures)
```

The adaptive mitochondrial cutoff for D2 was about 4.29%. Of its 824 excluded cells, 796 exceeded that cutoff, 170 had low feature counts and 142 had low total counts. The categories overlap. Open `D2/cells.tsv.gz` to see each cell's combination of reasons. A high removal fraction warrants review of the sample and gene matches before overriding any limit.

## 3. Find a donor-enriched cluster

```bash
cellsnake run -o pbmc --name baseline --cores 8
cellsnake run -o pbmc --name baseline --dry-run
```

Open `pbmc/results/baseline/report.html`. The uncorrected analysis found 27 clusters at resolution 0.8. Six had more than 80% of their cells from one donor. Use counts to identify these clusters, since nearby points can cover one another on the plot.

```r
results <- "pbmc/results"
composition <- function(name) {
  x <- read.delim(file.path(results, name, "tables/cluster_composition.tsv"))
  xtabs(cells ~ cluster + sample, data = x)
}
counts <- composition("baseline")
share <- prop.table(counts, 1)
dominant <- apply(share, 1, max) > 0.8
counts[dominant, , drop = FALSE]
sum(counts[dominant, , drop = FALSE])
```

Those six clusters contained 4,761 cells. **Cluster 3** was particularly uneven. D2 contributed 1,583 of 1,593 cells. Check what the marker table tells you about this cluster.

```r
m <- read.delim(file.path(results, "baseline/tables/ranked_markers.tsv"))
subset(m, cluster == 3 & rank <= 2,
       select = c(feature, pct_in, pct_out, log2_fc))
```

| Feature | Detected inside | Detected outside | Log2 fold change |
|---|---:|---:|---:|
| S100A9 | 99.75% | 23.56% | 4.45 |
| S100A8 | 99.44% | 18.51% | 3.89 |

These genes separate the cluster from the rest of this sample mixture. With so few cells from the other donors in the cluster, this contrast alone cannot tell you whether the pattern is shared across donors. Compare expression by donor and inspect nearby populations before assigning a label.

```bash
cellsnake plot -o pbmc --name baseline --genes S100A9,S100A8 --format png
```

Find the new plots under `pbmc/results/baseline/plots/`. The {download}`original marker dot plot (PDF) <figures/baseline-marker_dotplot.pdf>` shows the full set of top-ranked genes. Dot size encodes detection and color encodes log1p mean normalized expression.

## 4. Compare RPCA and CCA

Create two named analyses from the same baseline. Use `--from` the first time you create a name. On later runs omit it.

```bash
cellsnake run -o pbmc --name rpca --from baseline --integrate rpca --batch sample --cores 8
cellsnake run -o pbmc --name cca --from baseline --integrate cca --batch sample --cores 8
cellsnake run -o pbmc --analyses baseline,rpca,cca --dry-run
```

These are the original CellSnake report previews. Donor colors are consistent across the plots. Each map has its own coordinate system, so compare donor composition within regions rather than their absolute positions.

```{figure} figures/rpca-before_integration.png
:alt: Uncorrected UMAP. The upper right region has separate donor-enriched areas for D1, D2, D3 and D4.
:width: 580px

**Uncorrected PCA.** Several regions at upper right are dominated by individual donors. The large region at left contains cells from all four.
```

```{figure} figures/rpca-after_integration.png
:alt: RPCA UMAP of the same cells colored by donor. Several large regions contain overlapping colors.
:width: 580px

**RPCA.** Donor colors overlap across much of the map. The primary partition now has 22 clusters.
```

```{figure} figures/cca-after_integration.png
:alt: CCA UMAP colored by the same four donors. The CCA partition has 20 clusters.
:width: 580px

**CCA.** This analysis retains the same cells and produces 20 clusters. Check the composition table to quantify the change.
```

```r
sapply(c("baseline", "rpca", "cca"), function(name) {
  n <- composition(name)
  c(cells = sum(n), clusters = nrow(n),
    dominant = sum(apply(prop.table(n, 1), 1, max) > 0.8))
})
read.delim(file.path(results, "agreement.tsv"))
```

| Analysis | Cells | Clusters | Over 80% from one donor | Adjusted Rand index vs baseline |
|---|---:|---:|---:|---:|
| Baseline | 20,152 | 27 | 6 | 1.000 |
| RPCA | 20,152 | 22 | 0 | 0.625 |
| CCA | 20,152 | 20 | 0 | 0.584 |

Both methods reduced donor dominance by this measure. The adjusted Rand index compares which cells cluster together, independent of the numbers assigned to clusters. Neither measurement establishes which biological distinctions were preserved. Check marker expression, rare populations and donor-specific variation alongside the plots. Open `pbmc/results/index.html` to switch the maps between sample and cluster colors.

## 5. Change one setting at a time

Try several resolutions on the baseline graph. This command keeps 0.8 primary and adds four more partitions.

```bash
cellsnake run -o pbmc --name resolutions --from baseline --resolutions 0.4,0.6,1,1.2
cellsnake run -o pbmc --name fine --from baseline --resolution 1.2
```

In `resolutions/tables/resolution_summary.tsv`, the five resolutions produced 19, 22, 27, 29 and 30 clusters in ascending order. The `fine` analysis reused the 1.2 partition and recomputed its markers. See [what triggers new work](reruns.md).

If scDblFinder is installed, score the captures without removing predicted doublets.

```bash
cellsnake run -o pbmc --name flagged --from baseline \
  --doublets scdblfinder --doublet-action flag --cores 4
```

The benchmark flagged 965 input barcodes. Ten already failed ordinary QC, leaving 955 flagged cells among the 20,152 retained cells. Compare `flagged/qc/summary.tsv` with `flagged/tables/metadata.tsv` under `pbmc/results/`. After introducing a different QC workflow, look for the original summary under `baseline/qc/`.

## Data and figures

The original filtered Chromium GEM-X 3′ v4 matrices are from 10x Genomics under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [donor 1](https://www.10xgenomics.com/datasets/5k_Human_Donor1_PBMC_3p_gem-x), [donor 2](https://www.10xgenomics.com/datasets/5k_Human_Donor2_PBMC_3p_gem-x), [donor 3](https://www.10xgenomics.com/datasets/5k_Human_Donor3_PBMC_3p_gem-x) and [donor 4](https://www.10xgenomics.com/datasets/5k_Human_Donor4_PBMC_3p_gem-x). CellSnake generated the figures after QC, normalization, dimensional reduction and clustering. The before and after maps come from `rpca/figures/` and `cca/figures/`. The marker plot comes from `baseline/figures/`.
