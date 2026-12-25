# Cell type annotation

The 2.1 development workflow predicts a broad cell type for each cluster with [SingleR](https://bioconductor.org/books/release/SingleRBook/advanced-options.html). A regular run uses the human reference by default. Specify the species for mouse data.

```bash
cellsnake run data/ -o study
cellsnake run blood/ -o immune --tissue pbmc
cellsnake run mouse/ -o mouse-study --species mouse
```

Open `results/default/report.html` and review **Cell type annotation** alongside the markers. Use `--no-annotation` to turn annotation off for an analysis. Use `--annotation singler` to require SingleR, or `--annotation auto` to restore automatic behavior.

## Review and correct cell types

The report compares SingleR predictions with a small panel of lineage markers. Check **Possible mixed clusters** first. The report shows how many cells support each lineage, including the cluster size as the denominator. Click **Per-lineage support and missing genes** for the full table.

To apply a correction, download the label template in the report or copy `results/default/tables/annotation_template.tsv` outside the results directory. Edit only `cell_type_manual` in the copy, then run the following commands.

```bash
cellsnake annotate -o study -n default --labels labels.tsv --dry-run
cellsnake annotate -o study -n default --labels labels.tsv
```

The template contains one row per cluster. A blank manual label restores the automatic label. To change only a few clusters, keep the header and those rows. Omitted rows retain their overrides. For independent analyses, use a template under `samples/<sample>/tables/` and add `--sample <sample>`. Remove every override on the selected partition with `cellsnake annotate -o study -n default --clear`.

The partition column binds the template to the analysis, sample, clustering checkpoint and cell assignments. Edits persist on the same partition through report, export and reference changes. Switching partitions or creating another named analysis cannot silently transfer old labels. Returning to a saved partition restores its edits. Keep a copy of each edited TSV for sharing.

The command republishes results from existing checkpoints. It preserves the previous export and report choices. Writing the updated Seurat object can still take time. The cluster identities, original SingleR results and marker flags remain available after correction.

## Marker-only annotation

Use this mode offline without SingleR or a reference download. It works even when descriptive and Wilcoxon marker ranking are disabled.

```bash
cellsnake run blood/ -o study --annotation markers --offline
cellsnake run blood/ -o study --name custom --marker-panel panel.tsv
```

The built-in human and mouse blood panels cover T, B, NK, monocyte, dendritic, platelet and progenitor populations. They are exploratory and have limited scope outside blood. Use a custom tab-separated file for other tissues or species. Use exact, case-sensitive gene symbols, at least two different positive markers per label and optional negative markers. For example, a minimal panel could contain

```text
cell_type	positive	negative
T cells	CD3D,CD3E,TRAC	MS4A1
B cells	MS4A1,CD79A,CD79B	CD3D
```

`--marker-panel panel.tsv` alone selects marker-only mode. To validate SingleR with a custom panel, add `--annotation singler` and match the reference label names exactly. cellsnake saves the panel contents in YAML. Reapply the file after changes or use `--marker-panel auto` to restore the built-in panel. The `--annotation` choice persists separately.

## How marker validation works

Validation uses the original sparse RNA counts at the primary resolution. It runs during publication, independently of marker ranking. In the built-in panels, comparable SingleR names map to broad lineages. Unsupported reference labels and weak evidence do not force a new identity.

1. A cell needs detectable counts for at least two positive genes and no detected negative genes in a panel. Missing and duplicated symbols are excluded. The score is the fraction of available positive genes detected.
2. A cell votes for at most one lineage. The best score must exceed the next score by at least 0.15. A cluster with at least three votes and 20% of all its cells supporting each of two or more lineages is flagged as potentially mixed. Co-expression alone cannot cast two votes.
3. With one supported lineage, compare it with SingleR when at least two positive markers for the predicted lineage are available. Marker-only assignment needs at least three votes and 30% of the cluster. Mixed or conflicting predictions are held for review as `Unassigned`.
4. The built-in human panel checks CD4 versus CD8B in cells expressing at least two T-lineage genes. Both subtype genes must be measured. At least three cells, at least 15% of the cluster and a threefold lead in exclusive detections are required to flag an opposing CD4/CD8 prediction.

These thresholds are starting heuristics. Closely related cell types, sparse counts, ambient RNA and activation states can produce misleading signals. A mixed flag is a reason to inspect the cluster. It does not classify individual cells as doublets. Set `annotation.validate_markers: false` in YAML to keep SingleR without marker checks.

## Four-donor PBMC example

To see the [composition report](results.md#compare-cell-types-across-samples) with cellsnake 2.1, use the [PBMC tutorial](pbmc.md) inputs and add the immune preset to the baseline run.

```bash
cellsnake run -o pbmc --name baseline --tissue pbmc
```

These figures use the saved 20,152-cell baseline partition and UMAP, with Monaco predictions and marker validation. Seven distinct labels cover 19,343 cells. Another 809 cells remain unassigned. Each cell contributes to exactly one row. For example, the generic T cell label excludes cells labeled CD4+ or CD8+ T cells.

```{figure} figures/pbmc-cell-types.png
:alt: Stacked percentages for the four donors. D2 has the largest monocyte share and D4 has the largest B cell share.
:width: 600px

Monocyte labels account for 34.6% of D2 and 17.9% of D1. Compare counts and review ambiguous clusters before interpreting these differences.
```

```{figure} figures/pbmc-types-by-donor.png
:alt: Shared UMAP split by donor with the same colors for cell types in each panel.
:width: 680px

D4 has 1,007 B cell labels among 5,182 retained cells. The green population is visible at lower right. The positions come from the joint embedding.
```

### Follow the suggested analyses

In the four-donor [report suggestions](results.md#suggested-next-steps), the first item identifies 809 unassigned cells. Cluster 17 has conflicting CD4 and CD8B evidence. Clusters 19, 24 and 26 have possible mixtures. With the corresponding 2.1 project open in your terminal, inspect the suggested genes on the saved UMAP.

```bash
cellsnake plot -n baseline --genes CD4,CD8B,CD3D,KLRD1,PF4,CD34,CD3E,KLRF1
```

The generic **T cells** label ranges from 673 of 5,165 cells in D2 (13.0%) to 1,862 of 4,448 in D3 (41.9%). Inspect the separately assigned CD4+ and CD8+ populations before interpreting this range as a change in overall T cell abundance.

## Choose a reference

The first run that needs a prediction downloads the selected [celldex](https://bioconductor.org/packages/release/data/experiment/vignettes/celldex/inst/doc/userguide.html) snapshot, pinned to 2024-02-26. Only the reference files travel over the network. No sample data leaves the machine.

| Name | Species | Selection |
|---|---|---|
| `hpca` | Human | General default, also called `human` |
| `blueprint` | Human | Explicit Blueprint/ENCODE reference |
| `monaco` | Human | PBMC preset |
| `mouse_rnaseq` | Mouse | General default, also called `mouse` |
| `immgen` | Mouse | Mouse immune preset with `--tissue pbmc` |

Use `--reference NAME` to override the preset. The reference must match the project's species. To compare predictions on the same partition, give the alternative analysis a new name.

```bash
cellsnake run -o study -n immune --reference monaco
cellsnake run -o study -n general --tissue general
```

A new tissue selection restores automatic reference choice unless a reference is given in the same command. This reuses upstream results, including clustering and markers. The annotation checkpoint includes the selected partition, original RNA preprocessing, software versions and reference checksums. Independent analyses annotate each sample separately. With multiple resolutions, only the primary or automatically selected partition receives labels.

The Linux x86-64 environment and image include SingleR. The R 4.3 ARM64 lock covers the core analysis. For a separate R environment, install SingleR from Bioconductor. The existing hdf5r reader handles the pinned reference files directly. No celldex installation is needed.

With `auto`, a missing SingleR installation, custom species or a Matrix Market input with fewer than 200 distinct feature IDs triggers a visible skip. Explicit SingleR, PBMC or reference selection requires the runtime and a supported species. QC-only runs, dry runs and the small default demo never download references.

## Prepare an offline machine

On a connected machine, select a cache directory if the per-user default is unsuitable. Use the same directory on compute nodes or copy the whole directory to the offline machine and set `CELLSNAKE_REF_CACHE` there.

```bash
export CELLSNAKE_REF_CACHE=/shared/cellsnake/refs
cellsnake doctor
cellsnake refs list
cellsnake refs download human
cellsnake refs verify human
cellsnake refs path
```

`human` downloads HPCA only. For human PBMC runs, download and verify `monaco` instead. `refs list` and `doctor` check file presence. `doctor --verbose` lists all references. `refs verify NAME` checks the three SHA-256 digests and exits with an error on a missing or damaged file. Omitting the name verifies the entire catalog. Downloading again repairs missing or corrupt files. A verified read-only cache works without a write lock.

```bash
cellsnake run data/ -o study --offline
```

`--offline` applies to one run. Set `CELLSNAKE_OFFLINE=1` to disable downloads across commands. If a required file is missing, cellsnake explains how to prepare it. An unchanged project can reuse completed predictions even if the global reference cache is unavailable. Project cache cleanup leaves reference files alone.

## Interpret predictions

cellsnake sums original log-normalized RNA expression within each cluster using sparse matrix multiplication. It matches exact gene symbols, ignoring ambiguous duplicates. Ensembl-only inputs generally have insufficient overlap. Check that feature names contain symbols and that the species matches. Each cluster needs at least 200 expressed, matched genes. This is a conservative starting threshold for this release.

`tables/annotation.tsv` contains cluster sizes, raw predictions, retained labels, status and the fine-tuning score gap (`delta_next`). The gap is not a probability. SingleR pruning or a missing or nonpositive gap produces `review`. Too few usable genes produces `insufficient_overlap` or `insufficient_expression`. These clusters retain `Unassigned` as the displayed cell type.

`tables/metadata.tsv` and `seurat.rds` include `cell_type`, `cell_type_singler` and `cell_type_status`. The final label is `cell_type`. The raw reference proposal is `cell_type_singler`, and `cell_type_auto` records the result after automatic checks. `cell_type_manual` records corrections. When validation runs, inspect `cell_type_marker`, `marker_status` and `mixed_cluster` alongside the final label. Seurat identities remain the original clusters. See `parameters.yaml` for the reference, checksums and gene overlap. Cluster labels can hide mixed cell populations, and pruning can miss incorrect assignments when there are few clusters. Inspect marker expression before interpreting a label.
