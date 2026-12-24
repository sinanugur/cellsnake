# Multiple samples and integration

Begin with an uncorrected joint analysis so you have a reference for every alternative. The commands below use a new project with two or more captures in `samples.csv`.

```bash
cellsnake run samples.csv -o study --name baseline --cores 4
```

| Question | Mode | Output |
|---|---|---|
| Which groups appear when I analyze the cells together? | Joint, the default | Shared PCA, graph, UMAP and clusters |
| Do the results change after aligning groups? | Joint with RPCA or CCA | Integrated coordinates and an uncorrected UMAP for comparison |
| What structure does each capture have on its own? | Independent | A separate analysis and object per capture |

## Compare RPCA and CCA

Use `--batch sample` to align captures. Choose another complete sample-sheet field, such as `--batch donor`, if that better represents the grouping you intend to align. Check the study design first. If each group contains a different condition, integration could obscure the difference you wanted to study.

```bash
cellsnake run -o study --name rpca --from baseline --integrate rpca --batch sample
cellsnake run -o study --name cca --from baseline --integrate cca --batch sample
cellsnake run -o study --analyses baseline,rpca,cca --dry-run
```

Seurat's `IntegrateLayers` uses normalized layers split by the selected groups. Reciprocal PCA (RPCA) and canonical correlation analysis (CCA) each produce a reduction for neighbors, clustering and UMAP. The original normalized RNA remains available for marker ranking. Integration needs at least two groups and six retained cells per group. Small groups can still yield too few anchors.

Open `study/results/index.html`. Compare the uncorrected and integrated maps, the distribution of samples within clusters and the marker tables. A change in mixing alone cannot tell you whether meaningful cell populations were preserved. See [the PBMC comparison](pbmc.md) for matched figures.

## Run each capture independently

```bash
cellsnake run -o study --name separate --from baseline --independent --cores 4
```

CellSnake reuses per-sample QC and fits downstream steps separately. The parent report links to `study/results/separate/samples/<sample>/`. Each sample has its own coordinate system and cluster labels. Cluster 2 in one sample has no implied counterpart in another.

Use `--joint` to switch back. If you copy settings from an integrated analysis, pass `--independent --integrate none` together.

## Explore resolutions on one graph

```bash
cellsnake run -o study --name grid --from baseline --resolutions 0.4,0.6,1,1.2
cellsnake run -o study --name fine --from grid --resolution 1.2
```

The first command keeps the primary resolution and adds four alternatives. The second makes 1.2 primary in a new analysis. CellSnake reuses the corresponding partition and computes its markers. Clear extra partitions with `--resolutions none`.

- `tables/resolution_summary.tsv` gives the number and sizes of clusters at each resolution.
- `tables/resolution_composition.tsv` counts the cells from each sample.
- `tables/resolution_overlap.tsv` compares adjacent partitions when multiple resolutions exist.
- The exported object stores `RNA_snn_res.<value>` columns. `seurat_clusters` and the active identities refer to the primary partition.

Only compare partitions with matching cell IDs using [agreement scores](results.md).
