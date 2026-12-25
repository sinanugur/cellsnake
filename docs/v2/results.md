# Results and interpretation

Start with `results/index.html` inside the project. It links to published analyses, their reports and QC summaries. Keep linked files together when copying the offline site. You can move a complete `seurat.rds` independently.

## Where to look

| Location under `results/` | What to check |
|---|---|
| `qc/report.html` | Input and retained counts, applied limits and warnings. When QC differs by analysis, use `<name>/qc/report.html`. |
| `comparison.tsv` | Analysis mode, integration, markers, doublets, primary resolution, cell count, clusters and freshness |
| `agreement.tsv` | Adjusted Rand index for pairs of current partitions with identical cell IDs. Absent when there is no eligible pair. |
| `<name>/report.html` | Cell type maps, composition, PCA, resolution comparisons and available markers |
| `<name>/parameters.yaml` | Requested settings, effective dimensions and software versions |
| `<name>/tables/metadata.tsv` | One row per retained cell with stable IDs, sample annotations, QC and cluster labels |
| `<name>/tables/annotation.tsv` | [SingleR predictions](annotation.md), review flags and score gaps when annotation ran |
| `<name>/tables/marker_evidence.tsv` | Per-cluster votes, fractions and missing markers when validation runs |
| `<name>/tables/cell_type_composition.tsv` | Cell counts and percentages for every final cell type in every sample |
| `<name>/tables/cell_type_by_condition.tsv` | Mean sample percentages when each sample has a condition |
| `<name>/tables/annotation_template.tsv` | Editable copy for [manual labels](annotation.md#review-and-correct-cell-types) |
| `<name>/figures/` | Saved figures and report previews |
| `<name>/plots/` | Gene plots requested after analysis |
| `<name>/seurat.rds` | Complete joint object when export is enabled |

For independent analyses, open `<name>/samples/<sample>/` for each capture's tables, plots and object. A QC-only run has no cluster or marker outputs. A deferred export can be created with `cellsnake export -o study --name default`.

## Suggested next steps

Open **Suggested next steps** near the top of the 2.1 analysis report. Expand an item to see why it appears, follow a link to the supporting table or copy a command. The section works offline. Opening it runs no jobs.

Run commands in the original project directory containing `cellsnake.yaml`. A copied HTML report alone has no numerical checkpoints. For a new analysis, `--from` copies the saved settings and `-n` selects a new name. Change the proposed name if it already exists. Review the `--dry-run` plan before removing that flag. A new analysis can reuse matching checkpoints and starts without manual label overrides.

| What the report finds | What to explore |
|---|---|
| Unassigned cells | Review the affected clusters. For mixed or conflicting signals, compare marker expression before editing the label template. Manual corrections update the suggestions. |
| Joint analysis with marker evidence or rankings | Plot a small set of genes that the project can identify uniquely. The command writes plots under the analysis's `plots/` directory. |
| Different cell type shares across samples | Inspect the label with the largest percentage range, including the counts and sample sizes at both extremes. The report omits ranges below 0.1 percentage points and excludes `Unassigned` as a candidate. These differences are descriptive. |
| A single fixed resolution | Preview automatic resolution selection on the saved graph. If several resolutions were evaluated, inspect cluster overlap. If automatic selection flagged weak clusters, inspect stability scores. |
| Marker ranking disabled or descriptive markers available | Preview fast ranking or optional Wilcoxon testing. The comparison is each cluster against other cells. |
| Joint analysis without an export | Preview export of the saved analysis to Seurat. |

Independent sample reports scope label corrections to the selected sample and link to its markers. The parent report compares matching labels across samples. A gene available in one sample may be absent elsewhere, so independent reports omit project-wide gene plot commands.

## Compare cell types across samples

In the 2.1 development report, open **Cell type composition**. The UMAP and horizontal bars use the same colors within a report. The table starts with percentages. Select **Show cell counts instead of percentages** to inspect the corresponding counts. Shading always indicates the percentage, and the last column counts cells across all samples. Each percentage is the count divided by all retained cells in that sample, including `Unassigned`, multiplied by 100. A zero means no cells received that label in the sample.

The report uses the primary resolution and the final `cell_type` labels. [Manual corrections](annotation.md#review-and-correct-cell-types) update both the figures and the tables. If every cell is unassigned, cellsnake keeps the count table and skips the plots. With `--no-annotation`, it skips cell type outputs altogether.

- For joint analyses with two to twelve samples, expand **Compare samples on the same UMAP**. The panels show subsets of one embedding. Each point retains its original position.
- For independent analyses, follow **Independent sample summaries** from the project index. The combined table matches exact cell type names. Check label consistency across samples before interpreting differences. Each sample has its own UMAP.
- When every sample has a nonempty `condition` in the sample sheet, expand **Mean percentages by condition**. The mean includes zero counts and gives each sample equal weight. Multiple captures from one donor can give that donor more weight. This summary performs no differential abundance test.

Select a figure to open it in the requested output format. The figures use the 14 most abundant assigned labels and group any remaining labels under **Other types**. `Unassigned` stays separate. The report table and TSVs retain every label. Bar charts show up to 30 samples per page.

See the [PBMC example](annotation.md#four-donor-pbmc-example) for an annotated donor comparison.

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
