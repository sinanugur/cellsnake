# CellSnake 2.0 design

This page records design decisions and early proposals. For supported commands and options, see the [CLI reference](cli.md) and [configuration reference](configuration.md).

**Development record for RC2.** The README documents the implemented CLI, including deferred delivery and cache cleanup. The CLI supports local and Slurm profiles. Explicit stage forcing remains a proposal. These commands describe an unreleased version. See the [implementation plan](implementation.md) for build order, tests and release gates.

## The user experience

A single command takes cell-called RNA count matrices to per-sample QC, a joint analysis, a report and a portable Seurat v5 object. The user can branch from that analysis, compare resolutions and request statistical markers without repeating compatible work.

The first release targets conventional UMI-based single-cell RNA sequencing. The main design test is a researcher who processes four samples, revisits the clustering, compares RPCA with the original analysis, then adds a fifth sample.

```bash
cellsnake init data/
cellsnake run --until qc
cellsnake run --name baseline --cores 8
cellsnake run --name rpca --from baseline --integrate rpca --batch batch
cellsnake run --name highres --from rpca --resolution 1.2 --no-export
cellsnake run --all-analyses --dry-run
cellsnake run --all-analyses
cellsnake run --name highres --markers wilcox
```

In this example, add the `batch` column to `samples.csv` before requesting RPCA. An empty project can instead start with `cellsnake run data/` or `cellsnake run samples.csv`. Directory initialization names the first analysis `default` unless the user supplies a name. The example deliberately creates `baseline` as a separate analysis after QC.

**Release decisions**

| Area | 2.0 behavior |
|---|---|
| Execution | R CLI, one Snakemake graph per invocation, R with Seurat 5.x. Package the workflow in this repository. |
| Samples | QC per sample, joint uncorrected analysis by default. Independent mode runs the same downstream steps separately. |
| Integration | Explicit RPCA or CCA using Seurat v5 layers. Preserve uncorrected PCA. |
| Exploration | Named analyses with inheritance, shared project cache and multiple resolutions per analysis. |
| Markers | Fast descriptive ranking by default. Wilcoxon on request. |
| Delivery | Offline reports, TSV tables, selected figures and a complete RDS per analysis by default. |
| Compatibility | Fresh CLI, schema and output layout. Existing 0.x projects remain untouched. |

## Project and input contract

```text
project/
  cellsnake.yaml             editable project and named analyses
  samples.csv                input manifest and biological metadata
  data/                      user-owned, may live elsewhere
  results/
    index.html               links, QC and analysis comparison
    qc/                      shared QC summaries and per-sample decisions
    baseline/
      parameters.yaml        resolved settings and provenance
      report.html
      seurat.rds
      figures/
      tables/
    rpca/
    highres/
  .cellsnake/
    cache/                   reusable artifacts grouped by stage
    history/                 execution records and resolved snapshots
    logs/
    state.rds               active analysis and published result references
  .snakemake/                Snakemake-managed state
```

Independent mode publishes `results/<name>/samples/<sample>/` with a full set of per-sample results and an analysis-level summary. Give different QC policies separate summaries inside their analysis directories. Only identical QC decisions share the project-level view. A QC-only run with different policies publishes each summary under its analysis name. Never discover integration inputs by scanning results.

**Inputs.** Accept a sample sheet, a directory of sample folders, a single Cell Ranger output, a filtered 10x HDF5 file, a Matrix Market bundle or a trusted Seurat RDS containing retrievable RNA counts. Select gene expression features for multimodal 10x data. Reject unsupported assays and normalized-only inputs with an actionable message. Recompute from counts for RDS import. Preserve original identifiers and relevant cell metadata. Document that importing previous reductions and continuing an arbitrary Seurat analysis are outside this release.

```text
sample,path,donor,condition,batch,qc_max_mito
S1,data/S1,D1,control,B1,
S2,data/S2,D2,control,B2,
S3,data/S3,D3,treated,B1,20
S4,data/S4,D4,treated,B2,
```

- Require unique `sample` and `path` entries. Resolve relative paths against the sheet directory. Treat identifiers as strings, preserving leading zeros. Validate names used in paths, duplicates, feature identity and barcode uniqueness before merging.
- Assume one physical capture per input. Prefix cell IDs with a stable sample identifier and retain original barcodes. Keep donor, batch and sample distinct. Multiple donors multiplexed in one capture require capture-level processing. Reject ambiguous layouts for doublet detection until explicit mapping is supported.
- Propagate biological columns to cell metadata. Reserve `qc_` columns for per-sample settings. Blank overrides inherit common settings. Fail on conflicting reserved column names.
- Prefer filtered matrices. When two formats represent the same Cell Ranger sample, use a documented, deterministic preference (proposed HDF5 first). Report the selected file. Require clarification for unrelated candidate matrices. Never treat raw droplet matrices as cell-called by default.
- Directory projects remember their discovery root. On rerun, preview additions, retain existing metadata and append unambiguous samples on successful execution. Stop on missing prior samples, conflicting paths or missing required metadata. Explicit sample sheets control their membership directly.

## Configuration and CLI

One editable `cellsnake.yaml` holds the shared settings and named overrides. This example exercises the core settings and three analyses. For a minimal generated file, omit unchanged defaults and use `analyses: {default: {}}`.

```yaml
version: 2
project:
  samples: samples.csv
  species: human
analysis:
  mode: joint
  seed: 42
qc:
  mode: auto
  nmads: 3
  min_features: auto
  min_counts: auto
  max_features: null
  max_counts: null
  max_mito: auto
doublets:
  method: none
  action: flag
  expected_rate: auto
normalization:
  method: lognormalize
  scale_factor: 10000
  nfeatures: 2000
reduction:
  npcs: 50
  dims: 30
integration:
  method: none
  batch: sample
neighbors:
  k: 20
  method: annoy
clustering:
  algorithm: louvain
  resolution: 0.8
  resolutions: []
umap:
  n_neighbors: 30
  min_dist: 0.3
  metric: cosine
markers:
  method: fast
  min_pct: 0.10
  logfc_threshold: 0.25
  only_positive: true
  top_n: 10
output:
  export: true
  report: true
  format: pdf
cache:
  policy: standard
analyses:
  baseline: {}
  rpca:
    integration:
      method: rpca
      batch: batch
  highres:
    extends: rpca
    clustering:
      resolution: 1.2
```

**Resolution order.** Apply versioned defaults, shared YAML, ancestors from oldest to nearest, the named overrides, then explicit analytical CLI options. Apply nonempty sample QC overrides last for that sample. Merge mappings recursively, replace lists and distinguish absent, false, zero and explicit null. Reject unknown fields, cycles, missing parents, invalid ranges, duplicate keys and incompatible options before scheduling.

**Inheritance proposal.** YAML `extends` is a live link. Show affected children in the preview when a parent changes. CLI `--from` copies the selected parent's current effective analysis settings into an independent snapshot, tracking its origin in history. This keeps exploratory branches stable. New names without `--from` copy the active settings when available. Reject `--from` on an existing target. A new project uses shared defaults.

**Persistence.** Save explicit analytical overrides on the selected analysis only after successful execution. Preserve prior YAML in run history when updating settings. The R YAML writer can change formatting and drop comments. A hand edit changes the next resolved configuration. Mark prior results out of date when their inputs or settings differ. Keep the exact settings and software versions used for each publication. A failed attempt records its requested settings for retry without changing the last successful analysis.

| Command or option | Behavior |
|---|---|
| `init [INPUT] [--full]` | Generate the manifest and short or fully documented YAML. Refuse to overwrite user files. |
| `run [INPUT] [-o PROJECT] [-c FILE]` | Initialize or update a project. Import external YAML explicitly, validate before saving and show changes. |
| `--name NAME [--from PARENT]` | Create or select a single analysis. With no selection, use the active analysis, then `default`, then a sole configured name. Otherwise require a selection. |
| `--all-analyses` or `--analyses A,B` | Build one graph with the union of targets. Leave the active analysis unchanged. Reject analytical CLI overrides in multi-analysis mode. |
| `--independent` or `--joint` | Select the analysis unit. Reject integration in independent mode or with fewer than two eligible groups. |
| `--qc`, `--min-features`, `--min-counts`, `--max-features`, `--max-counts`, `--max-mito`, `--doublets`, `--doublet-action`, `--doublet-rate` | Override QC and detection settings. |
| `--nfeatures`, `--npcs`, `--dims`, `--integrate`, `--batch`, `--seed` | Set preprocessing, integration and stochastic settings. |
| `--resolution`, `--resolutions`, `--markers` | Set the primary resolution, additional comma-separated resolutions and marker method. |
| `--until qc` | Stop after QC decisions and summaries. Existing downstream publications retain their previous provenance. |
| `--no-export`, `--no-report` | Suppress these targets for this invocation only. A skipped outdated export must never appear current. |
| `--cores`, `--jobs`, `--profile`, `--verbose` | Local CPU budget, scheduler concurrency, Snakemake profile, detailed logging. Execution settings stay out of saved scientific preferences. |
| `--dry-run`, `--force STAGE` | Explain reuse, scheduled work and reasons without project writes, or explicitly rebuild a stage and affected consumers. |
| `list`, `status`, `history`, `config --name NAME`, `config --diff A B` | Inspect analysis identity, freshness, failures, settings and differences. |
| `export --name NAME`, `report --name NAME`, `plot --genes LIST` | Materialize current results or selected gene plots using compatible artifacts. Preview missing prerequisites. |
| `cache info`, `cache clean --dry-run`, `cache clean` | Show shared disk use, preview deletions or remove only unreachable artifacts. |
| `doctor`, `--version` | Report core and optional capabilities, versions and missing prerequisites. |

## Scientific workflow

### 1. Measure quality before filtering

Compute counts, detected genes, mitochondrial, ribosomal and hemoglobin percentages from sparse RNA counts. Report a defined complexity measure such as detected genes divided by positive total counts. Store metric definitions, matched gene counts and species-specific patterns. Provide custom patterns or feature lists for nonstandard identifiers. Missing mitochondrial matches mean unavailable, never zero. Warn and disable the automatic mitochondrial check in that case. Fail an explicitly requested numeric mitochondrial filter if it cannot be evaluated.

Separate basic input validity from biological filtering. Reject invalid counts, exclude empty cells with a recorded reason and retain every original barcode in the QC ledger. A QC run should explain unexpected cell losses before expensive joint processing begins.

| Mode | Decision rule |
|---|---|
| `auto` (default) | Per sample, flag low log1p total counts and low log1p detected genes below median minus 3 scaled MADs. Flag high mitochondrial percentage above median plus 3 scaled MADs on the percentage scale. Apply these exclusions unless overridden. |
| `fixed` | Apply supplied numeric limits only. Require at least one threshold. A project can explicitly choose 200 genes and 10% mitochondrial content. |
| `none` | Compute available metrics and retain all valid cells. Explicit doublet removal remains a separate decision. |

Use R's scaled `mad` consistently. Back-transform lower bounds with `expm1` for reporting. Values exactly on a bound pass. Upper count and feature outliers are informational unless an explicit maximum is set. Preserve multiple failure reasons per cell. Report the number removed by each criterion and the union, avoiding double counting.

**Provisional safeguards to validate.** For fewer than 50 valid cells or a zero MAD, skip the affected automatic criterion and issue a visible warning. Warn when more than 30% of a sample would be removed. Stop downstream analysis when a sample has no usable cells. Preserve QC diagnostics. Review these provisional values on representative tissues before release. MAD filtering assumes a largely good-quality population and can reject real cell types. See [OSCA on QC](https://bioconductor.org/books/3.20/OSCA.basic/quality-control.html).

### 2. Optional doublet detection

Always expose high-count and high-feature outlier flags separately from doublet calls. The default `method: none` requires no doublet packages. For `scdblfinder`, run once per capture on cell-called counts after minimal validity screening and before final QC. Save barcode, score, class, method version, seed and expected-rate policy. Flag by default. With `action: remove`, intersect predicted singlets with QC-passing cells. Cache predictions independently of the removal policy.

Document the technology assumptions behind automatic rate estimation and allow a capture-appropriate expected rate. Fail preflight when requested capabilities are missing. No package installation during execution. See [scDblFinder guidance on captures and filtering](https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html).

### 3. Normalize, reduce and cluster

1. Assemble retained cells in stable order. Keep RNA counts sparse and all eligible genes available for markers. Use separate layers per sample for the default joint analysis. Independent mode branches after sample filtering.
2. Apply [LogNormalize](https://satijalab.org/seurat/reference/normalizedata) with scale factor 10,000 and [VST variable feature selection](https://satijalab.org/seurat/reference/findvariablefeatures) with a target of 2,000 features. Select consensus variable features across layers. [Scale only variable genes](https://satijalab.org/seurat/reference/scaledata). Avoid implicit covariate regression.
3. Calculate 50 approximate PCs when supported. Use 30 for neighbors and UMAP by default. Check rank, eligible features, cell counts and neighbor limits. Record any safe reductions in effective dimensions and stop with guidance when clustering is infeasible.
4. Use uncorrected PCA unless integration is explicitly requested. For RPCA or CCA, group layers by the requested metadata field, validate group sizes and warn on potential confounding with condition. Keep normalization and consensus variable feature selection per capture. Regroup a copy of the normalized data by the integration field so compatible preprocessing can be reused. Preserve uncorrected PCA, integrated reduction and the grouping map. Follow [Seurat layer integration](https://satijalab.org/seurat/articles/seurat5_integration).
5. Build an Annoy neighbor graph and Louvain clusters. Compute UMAP from the selected reduction independently of cluster labels. Compare requested resolutions on the same graph and coordinates. Store named membership columns, set the primary identity explicitly and run markers only for the primary partition. Report cluster sizes, sample composition and overlap across resolutions.
6. Join RNA layers for expression testing. Keep original RNA counts and normalized data. Never use corrected coordinates or scaled variable genes as the expression matrix for marker discovery.

### 4. Fast descriptive markers and optional Wilcoxon

**Default output** — `tables/ranked_markers.tsv`. Rank positive cluster markers against the remaining cells. Describe effect size and prevalence. Omit significance fields entirely. Keep the table separate from statistical results and from any future sample-level condition comparison.

For each gene and cluster, calculate the following on all retained cells in the analysis unit.

1. Start with sparse log-normalized RNA data. Apply `expm1` to stored nonzero values only, yielding linear normalized values `X`. Construct a sparse cell-by-cluster membership matrix `G`, aligned by exact cell ID.
2. Compute expression sums `X G` and detection counts `(X > 0) G`. Subtract each cluster's totals from the all-cell totals for its complement. Divide by the corresponding group sizes for mean expression and detection fractions. For large inputs process gene blocks and avoid any dense genes-by-cells copy.
3. **Proposed descriptive convention** — `log2_fc = log2((mean_in + 1) / (mean_out + 1))`, with one normalized expression unit added to both means. `delta_pct = pct_in - pct_out` uses fractions in [0,1] for the two prevalence columns. The difference lies in [-1,1]. Record this convention explicitly. Seurat's own fold-change calculation can differ.
4. For positive ranking require `pct_in >= 0.10`, `log2_fc >= 0.25` and `delta_pct > 0`. Sort within cluster by descending fold change, descending detection difference and stable feature ID. Use unrounded values for filtering and sorting. For signed ranking (`only_positive: false`), also include genes with outside prevalence at least 0.10, fold change at most −0.25 on the log2 scale and negative detection difference. Use the configured thresholds for both signs and sort by absolute effects.
5. Export all passing rows. Use the top 10 per cluster for summaries. Columns include cluster, stable gene ID, symbol, group sizes, means, fractions, difference, fold change and rank. Flag small groups in the report. For one cluster or no eligible genes, return a valid empty table with an explanation.

**Hand-check fixture.** In a two-cell cluster, a gene has linear normalized values 4 and 0. Outside, both cells have 0. Means are 2 and 0, detection fractions are 0.5 and 0, and the proposed log2 fold change is log2(3), about 1.585. This gene passes. A gene expressed equally in every cell fails.

**On demand** — `--markers wilcox` runs [Seurat FindAllMarkers](https://satijalab.org/seurat/reference/findallmarkers) on joined normalized RNA with Wilcoxon, `min.pct=0.10`, `logfc.threshold=0.25`, positive markers and `densify=FALSE`. Retain Seurat's statistics and filtering semantics in `tables/wilcox_markers.tsv`. Record the actual backend, including Presto if used. Treat these as exploratory cluster markers. No claims of replicated condition effects. `--markers none` omits both methods.

### 5. Publish a result researchers can reuse

- Open `results/index.html` offline to compare cell retention, analysis settings, cluster counts, UMAPs and links. Show warnings and stale status. Keep comparisons descriptive when cell sets differ. Do not imply identical cluster numbers identify the same population.
- Include sample QC summaries, per-cell decisions, metadata, cluster composition, marker tables, UMAPs, a marker dot plot and an optional resolution comparison. Use a lightweight template and local assets. Escape user metadata. No runtime internet or interactive plotting stack required.
- Export `seurat.rds` by default. Include counts, normalized RNA, selected features, scaled variable genes, metadata, PCA, optional integrated reduction, graph, UMAP, requested cluster assignments and primary identities. Verify a clean R session can load a copied file after hiding the work cache.
- `--no-export` suppresses only final assembly. Retain enough state to export later. A new analysis with changed inputs must never inherit a stale RDS or mismatched marker table. Keep the last complete publication accessible if an update fails.

## Boundaries for 2.0

Defer SCTransform, Harmony, Leiden, BPCells, sketching, H5AD, formal empty-droplet calling, multiplex demultiplexing, automatic biological annotation, enrichment, pseudobulk differential expression, trajectories, cell communication, microbiome analysis and a general plugin system. Prioritize a measured end-to-end implementation of the workflow above before expanding the method list.
