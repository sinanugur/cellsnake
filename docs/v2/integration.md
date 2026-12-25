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

cellsnake reuses per-sample QC and fits downstream steps separately. The parent report links to `study/results/separate/samples/<sample>/`. Each sample has its own coordinate system and cluster labels. Cluster 2 in one sample has no implied counterpart in another.

Use `--joint` to switch back. If you copy settings from an integrated analysis, pass `--independent --integrate none` together.

## Explore resolutions on one graph

```bash
cellsnake run -o study --name grid --from baseline --resolutions 0.4,0.6,1,1.2
cellsnake run -o study --name fine --from grid --resolution 1.2
```

The first command keeps the primary resolution and adds four alternatives. The second makes 1.2 primary in a new analysis. cellsnake reuses the corresponding partition and computes its markers. Clear extra partitions with `--resolutions none`.

- `tables/resolution_summary.tsv` gives the number and sizes of clusters at each resolution.
- `tables/resolution_composition.tsv` counts the cells from each sample.
- `tables/resolution_overlap.tsv` compares adjacent partitions when multiple resolutions exist.
- The exported object stores `RNA_snn_res.<value>` columns. `seurat_clusters` and the active identities refer to the primary partition.

Only compare partitions with matching cell IDs using [agreement scores](results.md).

## Select a resolution automatically

The default resolution is 0.8. To let cellsnake select a resolution on the same neighbor graph, run

```bash
cellsnake run -o study --name automatic --from baseline --resolution auto
```

cellsnake tests 0.2, 0.5, 0.8, 1.1 and 1.4. It then tries steps of 0.1 up to 0.2 on either side of the first choice, staying inside the original range. To test only specific resolutions, supply a list.

```bash
cellsnake run -o study --name focused --from baseline --resolution auto --resolutions 0.4,0.6,0.8,1
```

The project remembers both `auto` and the list. Use `--resolutions none` to restore the built-in grid, including when a parent analysis already has extra resolutions. Independent analyses select separately for each sample. Integrated analyses use the corrected graph.

### How to interpret the choice

This heuristic takes inspiration from [chooseR](https://doi.org/10.1186/s12859-021-03957-4). cellsnake measures how well clusters survive subsampling of a **fixed graph**. A stable partition can still reflect batch effects. Check the markers and sample composition before assigning biological meaning.

1. Each candidate uses ordinary Seurat Louvain clustering on the full shared nearest neighbor graph. cellsnake draws 80% of cells per capture without replacement ten times, using the same seeded subsets across candidates. Each draw reclusters the induced graph with its original edge weights.
2. For each full cluster restricted to the draw, cellsnake finds the best matching cluster by Jaccard overlap, the intersection divided by the union. Isolated cells count against recovery. A draw needs at least three connected members to score a cluster.
3. A cluster is weak if fewer than half the draws support it or its median overlap is below 0.6. The candidate score is the median across supported clusters. Single-cluster partitions and those with more than 20% weak clusters are ineligible.
4. Within 0.05 of the best eligible score, cellsnake prefers more clusters, then higher stability, then lower resolution. If no candidate qualifies, it warns and uses the tested resolution nearest 0.8, preferring multi-cluster partitions.

Review the report and `tables/resolution_selection.tsv` for the scores and selected row. Inspect `tables/cluster_stability.tsv` for weak or undersampled clusters. Only the winner drives markers and active Seurat identities. Find the numeric value in `parameters.yaml` under `effective.resolution` or in `object@misc$cellsnake$effective$resolution`.

Adjust the [automatic settings](configuration.md) in YAML if needed. For example, to score only the five built-in candidates with more draws, use

```yaml
clustering:
  resolution: auto
  resolutions: []
  auto:
    adaptive: false
    repetitions: 20
```

On a cold cache, `--dry-run` shows the first round. Further candidates and marker work depend on those scores. See [reruns](reruns.md) for cache reuse.

### Validation examples

On the 120-cell offline demo with QC disabled, 100 variable features, 20 PCs and 10 dimensions, the adaptive search scored nine resolutions with ten draws each. Several candidates tied with four clusters and a median Jaccard of 1. The tie rule selected 0.4. A verified rerun scheduled no numerical jobs.

A shorter check used the cached, uncorrected [four-donor PBMC graph](pbmc.md) with 20,152 retained cells, seed 42 and two 80% draws per candidate.

| Resolution | Clusters | Median Jaccard | Weak clusters |
|---|---:|---:|---:|
| 0.4 | 19 | 0.988 | 1 |
| 0.8 | 27 | 0.956 | 4 |

Both scores were within 0.05 of the best. The selector chose 0.8 for its higher cluster count. This limited check exercised scoring on a real graph. The full adaptive search with ten draws could select a different resolution. Inspect the weak clusters before interpreting the extra groups.
