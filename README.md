# CellSnake 2.0 release candidate 2

CellSnake runs **joint, integrated and independent RNA analyses in Seurat v5** from cell-called UMI counts. The CLI, project configuration, QC, analysis, marker ranking, plotting and export run in R. Snakemake schedules jobs locally or through an optional executor. Python is used only by Snakemake and its dependencies. Analysis uses native R checkpoints and runs offline.

## Install and run

The tested target is Linux x86-64. From the extracted archive or repository root, install the explicit core lock with micromamba. The lock includes R 4.3.1, Seurat 5.1.0 and Snakemake 9.13.6.

```bash
micromamba create -y -n cellsnake2 -f locks/linux-64.txt
micromamba activate cellsnake2
Rscript --vanilla tools/release.R install "$CONDA_PREFIX"
cellsnake doctor
cellsnake run samples.csv -o project --cores 2
```

The installer copies the runtime into a versioned directory and creates a command in the prefix's `bin` directory. It refuses an existing installation. To work directly from the checkout, activate the environment and use `export PATH="$PWD/bin:$PATH"` in place of the install step. Keep `bin/` and `cellsnake/` together. `environment.yml` lists the direct requirements for a new solve. Use the lock to reproduce the tested build. No submodule checkout or pip installation is required.

Read the [quickstart](docs/v2/tutorial.md), [installation guide](docs/v2/release.md), [migration guide](docs/v2/migration.md) and [benchmark results](docs/v2/benchmarks.md). Find every option in the [CLI reference](docs/v2/cli.md) and [configuration reference](docs/v2/configuration.md). The optional detector and Slurm plugin are outside the core environment.

For a real-data example, see the [four-donor PBMC walkthrough](docs/v2/pbmc.md). It includes a checksum-verified R download helper and measurements from the RC1 release on 22,203 cells.

### Reproduce the small joint example

```bash
Rscript --vanilla tests/fixtures/joint.R demo-input
cellsnake run demo-input -o demo --qc none --nfeatures 100 --npcs 20 --dims 10 --resolution 0.5 --cores 2
cellsnake run -o demo --dry-run
cellsnake run -o demo --name alternative --from default --resolution 1.1 --no-export
cellsnake export -o demo --name alternative
```

The synthetic example has two captures with 60 cells each and reversed feature order. It disables biological filtering for a deterministic comparison. The final command exports the alternate object using existing calculations. Review `results/qc/report.html` and `results/default/report.html` inside the project.

```r
library(Seurat)
obj <- readRDS("demo/results/default/seurat.rds")
DimPlot(obj, reduction = "umap", group.by = "sample")
```

## Inputs and QC

Use one cell-called capture per sample. Supply a directory of samples, a filtered Cell Ranger output, a Matrix Market bundle (plain or gzipped), 10x v3 HDF5, a trusted Seurat RDS with RNA counts, or a CSV. A sheet provides explicit paths, analytical metadata and optional sample-level QC overrides.

```csv
sample,path,donor,condition,qc_max_mito
S1,data/S1,001,control,
S2,data/S2,002,treated,15
```

Paths are relative to the CSV. Sample and analysis names begin with a letter or digit and may contain letters, digits, underscores, dots and hyphens. Directory discovery remembers its root and appends new captures on successful reruns. Raw droplet calling and multiplex demultiplexing are outside this release. Use consistent stable feature IDs across samples. For RDS inputs, row names serve as IDs. Imported cell metadata has a `source.` prefix.

```bash
cellsnake init data/ -o study --full
cellsnake run -o study --until qc
cellsnake run -o study --qc fixed --min-features 200 --max-mito 15 --until qc
cellsnake run -o study
```

- `--qc auto` uses lower log1p count and feature bounds and an upper mitochondrial percentage bound at three scaled MADs per sample. Adjust `--nmads` or override numeric thresholds. Review warnings for fewer than 50 usable cells, zero MADs, missing gene matches and high attrition.
- `--qc fixed` uses only numeric bounds. Supported names are `--min-features`, `--max-features`, `--min-counts`, `--max-counts` and `--max-mito` (0–100). Sample columns such as `qc_max_mito` take precedence. Exact boundaries pass.
- `--qc none` keeps nonempty cells. The cell ledger includes all exclusion reasons. High-count flags alone do not establish doublets.
- Use `project.species` (human, mouse or custom) and `qc.mito_pattern`, `qc.ribo_pattern` and `qc.hb_pattern` for dataset-specific R regular expressions. Numeric mitochondrial filtering requires matching genes.

### Optional doublet detection

Detection is off by default. To enable it, install the Bioconductor package and its dependencies in the same R environment. The core environment file is unchanged.

```bash
conda install -n cellsnake2 -c conda-forge -c bioconda bioconductor-scdblfinder
cellsnake doctor
cellsnake run -o study --name flagged --from default --doublets scdblfinder --until qc
cellsnake run -o study --name flagged
cellsnake run -o study --name removed --from flagged --doublet-action remove
```

Each row represents one physical capture. Keep multiplexed donors from a single capture together for scoring. CellSnake rejects repeated nonempty `capture` or `capture_id` values when detection is enabled. [scDblFinder](https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html) runs in random mode on nonempty cell-called RNA counts before final QC. Each job uses the analysis seed and a serial BiocParallel worker. Use `-j` to process multiple captures concurrently.

- `--doublet-rate auto` lets the installed package estimate the rate under its standard 10x assumptions. For other chemistries or loading conditions, supply an appropriate fraction such as `--doublet-rate 0.06` for 6%. The rate applies to each capture in that analysis. The observed fraction can differ from the expected rate.
- `--doublet-action flag` is the default. It adds `doublet_score` and `doublet_class` to the QC ledger, retained cell metadata and exported object. Empty cells have no score. Check the QC report and class UMAP before deciding whether to filter.
- `--doublet-action remove` excludes predicted doublets even with `--qc none`. The ledger retains every reason. The summary distinguishes all predictions from additional removals after ordinary QC. Review warnings, especially for small captures.

Changing the action or QC thresholds reuses predictions. Flagging alone reuses the numerical analysis. Changing the expected rate or seed recomputes predictions. Use `--doublets none` to disable detection.

## Joint workflow and outputs

1. Match features by ID, retain the ID and symbol map and prefix barcodes by capture. Keep sparse RNA counts. Assemble sample-specific Seurat v5 layers.
2. LogNormalize at 10,000 counts, select 2,000 consensus variable genes by VST and scale only variable features. Calculate 50 approximate PCs, using 30 for the Annoy graph and R-native uwot UMAP. Use Louvain at resolution 0.8. Adjust `--nfeatures`, `--npcs`, `--dims`, `--resolution` and `--seed`. Effective dimensions and neighbors are capped for small inputs. The eight-cell QC fixture is for `--until qc` only.
3. Join original RNA layers for markers and export. Fast ranking compares each cluster with its complement using blockwise sparse sums and detection fractions over all eligible genes. Fold change is log2 of the ratio of linear normalized means after adding one to each. Defaults require at least 10% prevalence inside, log2 fold change at least 0.25 and positive prevalence difference. Sort by effect, prevalence difference and stable ID. These descriptive results contain no p-values. Use `--markers none` to skip. Use `--markers wilcox` for statistical testing.
4. Each `results/<name>/` holds `seurat.rds`, `parameters.yaml`, a local HTML report, UMAP, PCA and marker plots, and TSV tables for metadata, cluster composition and ranked markers. A single cluster or no passing markers produces a header-only ranking. `--no-export` and `--no-report` apply to one invocation. Figure formats are PDF, PNG and SVG.

The RDS includes joined counts, normalized RNA, scaled variable features, cell and feature metadata, PCA, graphs, UMAP, active cluster identities and provenance. It can be moved independently of the cache. The default workflow has no batch correction.

### RDS compression and deferred export

The default `gzip` saves space. Set `--rds-compression none` to write a larger uncompressed file using base R. Both modes produce a complete Seurat object readable by `readRDS()`. Compression is saved as `output.rds_compression` on the selected analysis. Set it on `run`, including when deferring export. Changing compression reuses the numerical cache.

```bash
cellsnake run -o study --name default --rds-compression none --no-export
cellsnake export -o study --name default
cellsnake run -o study --name default --rds-compression gzip
```

### Optional Wilcoxon markers

```bash
cellsnake run -o study --name tested --from default --markers wilcox
```

The worker announces its backend before testing. The core environment uses base R, which can be slow on larger datasets. Install Presto in a compatible environment for accelerated Wilcoxon testing. Descriptive ranks and Wilcoxon results use different criteria.

This reuses the primary clusters and calls [Seurat FindAllMarkers](https://satijalab.org/seurat/reference/findallmarkers) on joined, log-normalized RNA with `densify=FALSE`. Integrated analyses use the same uncorrected expression data. Seurat uses Presto if available. No extra package is required. The backend is recorded in the report, `parameters.yaml` and `obj@misc$cellsnake$effective$wilcox`.

`tables/wilcox_markers.tsv` contains Seurat's raw and adjusted p-values, average log2 fold change, detection fractions, feature IDs and per-cluster ranks. Results use Seurat's raw p-value cutoff of 0.01. Ranks use increasing p-value, decreasing absolute fold change and stable feature ID. Contrasts need three cells on both sides. Empty results keep the header. Treat these as exploratory cluster markers. Condition effects require a separate analysis with biological replicates.

For example, this YAML enables both options for one analysis. The thresholds also apply to fast markers when that method is selected.

```yaml
analyses:
  reviewed:
    doublets:
      method: scdblfinder
      action: flag
      expected_rate: auto
    markers:
      method: wilcox
      min_pct: 0.10
      logfc_threshold: 0.25
      only_positive: true
      top_n: 10
```

## Compare analyses

Start from one project with a sample sheet. The example uses the built-in `sample` column. Set `--batch batch` or `--batch donor` to group captures by an existing metadata field.

```bash
cellsnake run samples.csv -o study --name baseline --resolution 0.5
cellsnake run -o study --name rpca --from baseline --integrate rpca --batch sample
cellsnake run -o study --name cca --from baseline --integrate cca --batch sample
cellsnake run -o study --name separate --from baseline --independent
cellsnake run -o study --name baseline --resolutions 0.3,0.5,0.8,1.2
cellsnake run -o study --all-analyses --dry-run
```

**Integration.** Use `--integrate none` for uncorrected PCA. RPCA and CCA call Seurat v5 `IntegrateLayers` on normalized RNA layers split by the chosen groups. Sample-wise normalization, consensus variable genes, the uncorrected PCA and reference UMAP are shared. Integrated coordinates drive neighbors, Louvain clustering and the final UMAP. Marker calculations always use the original normalized RNA. The RDS keeps `pca`, `integrated.rpca` or `integrated.cca`, `umap.unintegrated` and `umap`. Check the before/after plots, recorded group sizes and effective dimensions. Use at least two complete groups with at least six retained cells apiece. Small groups and few anchors may still make integration infeasible. Interpret correction carefully when conditions and groups overlap poorly.

**Independent mode.** `--independent` starts a separate downstream workflow for each capture after QC. Each has its own `results/<name>/samples/<sample>/`, including an RDS by default. The parent report compares samples. Use `--joint` to switch back. An analysis cannot request independent mode and integration together. When inheriting an integrated configuration, explicitly set `--integrate none` for the independent branch.

**Resolutions.** The positive values in `--resolutions` supplement the primary `--resolution`. Duplicates are removed. Use `--resolutions none` to clear the list. Every partition uses one shared neighbor graph and one UMAP per analysis unit. Each RDS retains `RNA_snn_res.<value>` columns with `seurat_clusters` and active identities set to the primary partition. Markers run only for that partition. Promote a cached resolution with `cellsnake run -o study --name baseline --resolution 0.8`. The tables directory includes cluster size summaries, composition by sample and cell overlap between adjacent resolutions.

**Offline comparison.** Open `results/index.html` to switch all UMAPs between cluster and sample colors. Follow the cards to individual results. `comparison.tsv` lists settings, cell counts, cluster sizes and freshness. `agreement.tsv` compares primary partitions for current results with identical cell IDs using the adjusted Rand index. It is omitted if there is no matching pair. Different cell sets and older publications are flagged. Matching cluster numbers across separate analyses do not establish matching biological populations.

### Reproduce the four-way example

```bash
Rscript --vanilla tests/fixtures/joint.R demo-input
cellsnake run demo-input --config tests/fixtures/phase4.yaml -o comparison --all-analyses --cores 2
cellsnake run -o comparison --all-analyses --dry-run
Rscript --vanilla tests/verify_phase4.R comparison/results
```

The fixture deliberately disables biological filtering. The four analyses reuse one joint preprocessing calculation and two independent ones. The YAML also illustrates how to store a resolution list.

## Projects and reruns

Use `-o` to select the project (default working directory), `--config FILE` to import YAML and `cellsnake config -o study` to inspect fully resolved settings. Use `cellsnake list`, `--name`, `--from`, `--all-analyses` or `--analyses A,B` for named work. A child created by `--from` copies the parent settings. YAML `extends` remains a live link. Single-analysis overrides persist after success. YAML writeback may reformat the file and remove comments. Prior configurations are retained in run history.

One Snakemake graph shares unique artifacts across selected names. Resolution changes reuse counts, QC, PCA, neighbors and UMAP. `--dry-run` previews cache misses without writing to the project. `--verify` rehashes files instead of trusting unchanged timestamps and sizes. Keep `.cellsnake/` for reuse. It contains native R checkpoints, run plans and archived publications. Allow space for these files, especially uncompressed sparse count and preprocessing checkpoints. Old Python alpha caches are separate. Start a fresh project when migrating from 0.x or alpha 1.

### Inspect the project

```bash
cellsnake status -o study --verify
cellsnake history -o study --name filtered
cellsnake config -o study --diff default filtered
```

`status` checks the saved settings, sample metadata, per-capture QC overrides and input content against each publication. It reports `current`, `outdated`, `incomplete`, `qc-only` or `missing`. The two output columns show which files exist on disk. An outdated file belongs to an earlier run. Use `--verify` to rehash input files. Publication checks cover presence and file size, so they cannot detect a same-size edit. The comparison index updates on publication. Use `status` for a live check after editing YAML or CSV. After upgrading from an earlier alpha, run each named analysis once to create the new publication records. Compatible numerical checkpoints remain reusable.

`history` lists UTC run IDs, commands, analysis names, cache counts and failures. Each run has a directory under `.cellsnake/history/` with the original request, resolved settings and execution plan when available. `config --diff A B` compares resolved settings, including inherited values. The dry run also names children affected by a parent override.

### Export, report and plot from cache

```bash
cellsnake run -o study --name default --no-export --no-report
cellsnake export -o study --name default --dry-run
cellsnake export -o study --name default
cellsnake report -o study --name default
cellsnake plot -o study --name default --genes CD3D,MS4A1 --format png
```

These commands accept `--analyses A,B` and `--all-analyses`. They use the saved settings without changing the active analysis or output preferences. A deferred export keeps any report, and a deferred report keeps any export. Preview with `--dry-run`. If inputs or settings have changed, refresh the analysis with `run`. Missing or damaged checkpoints need a regular run to repair them. No numerical jobs run during these commands.

`plot` draws the selected UMAP colored by joined, log-normalized RNA. Use a comma-separated list of feature IDs, symbols or Seurat feature names. Use stable IDs when symbols are ambiguous. Figures are saved under `results/<name>/plots/` or each independent sample's `plots/` folder. PDF, PNG and SVG are supported. A request that fails for any gene or sample rolls back all plots in that request.

### Inspect and clean the shared cache

```bash
cellsnake cache info -o study
cellsnake cache clean -o study --dry-run
cellsnake cache clean -o study
```

The table counts each managed artifact once. Shared bytes are referenced by multiple analyses. Cleanup removes only unreachable managed entries. It protects registered configurations, published snapshots, QC inputs and the checkpoints for deferred exports. It skips linked directories, incomplete receipts and entries with unknown files. Older publication records conservatively protect older execution plans. Cleanup uses the project lock and requires readable inputs and the packages needed to plan registered analyses. History and published files are outside the cleanup scope.

### Recover a failed run

CellSnake stages publication changes and journals replacements of results, settings, the discovered sample sheet and project state. A failed update restores the preceding publication. If the process stops during replacement, the next writing command recovers the interrupted update under the project lock. A concurrent edit to a managed settings file is preserved. Review `history` and repeat the failed command with its overrides to retry. A plain `run` uses the last saved settings. Valid numerical outputs from the failed attempt remain available for reuse.

## Tests

Run `Rscript --vanilla tests/suite.R core` from an extracted release in the locked environment. Run `Rscript --vanilla tests/suite.R doublets` separately with scDblFinder installed. The suites create disposable synthetic projects. The individual commands below are useful for debugging. Use fresh scratch paths.

```bash
Rscript --vanilla tests/release.R
Rscript --vanilla tests/unit.R
Rscript --vanilla tests/lifecycle.R
Rscript --vanilla tests/integration.R qc /tmp/example-qc
Rscript --vanilla tests/integration.R formats /tmp/example-formats
Rscript --vanilla tests/integration.R joint /tmp/example-joint
Rscript --vanilla tests/integration.R rerun /tmp/example-joint
Rscript --vanilla tests/integration.R phase4 /tmp/example-phase4
Rscript --vanilla tests/lifecycle_cli.R prepare /tmp/example-life /tmp/example-phase4
Rscript --vanilla tests/lifecycle_cli.R deliver /tmp/example-life
Rscript --vanilla tests/lifecycle_cli.R recover /tmp/example-life
Rscript --vanilla tests/lifecycle_cli.R stale /tmp/example-life
Rscript --vanilla tests/integration.R wilcox /tmp/example-joint
# Requires scDblFinder
Rscript --vanilla tests/integration.R doublets /tmp/example-doublets
```

See the [design](docs/v2/design.md), [implementation milestones](docs/v2/implementation.md) and [benchmark protocol](tests/benchmarks/README.md).
