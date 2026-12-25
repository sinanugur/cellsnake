# Configuration reference

The project stores settings in `cellsnake.yaml`. Start with `cellsnake init samples.csv -o study --full` to see the defaults. Use `cellsnake config -o study` to inspect the effective configuration after inheritance and overrides.

## A project with three analyses

Save this as `study.yaml`. The example assumes that `samples.csv` has at least two captures with enough cells for integration.

{download}`Download study.yaml <examples/study.yaml>`

```{literalinclude} examples/study.yaml
:language: yaml
```

```bash
cellsnake run samples.csv -c study.yaml -o comparison --all-analyses --dry-run
cellsnake run samples.csv -c study.yaml -o comparison --all-analyses --cores 4
cellsnake config -o comparison --diff baseline aligned
```

A CSV on the command line supplies the path for the new project. If you omit the input, `project.samples` resolves relative to the project directory. Paths *within* the CSV resolve relative to that CSV.

## How settings combine

1. Start with the built-in defaults and apply shared sections at the top level.
2. Resolve `extends` recursively, then apply the named analysis's own fields. The example's `aligned` branch follows changes to `baseline`. A new name created with `--from` instead gets a copy.
3. Apply single-analysis CLI overrides. Successful runs remember the changes. Sample-specific QC columns take precedence for that capture.
4. Apply one-run controls such as `--no-export`. They do not change the saved preferences.

Use `version: 2` and at least one named analysis. Use `{}` to inherit all shared defaults. Keep `project` at the top level. Names start with a letter or digit and allow periods, underscores and hyphens. The names `qc`, `index.html`, `comparison.tsv` and `agreement.tsv` are reserved. Unknown keys and inheritance cycles cause errors. YAML writeback may reformat your file and remove comments. Keep a separate copy of any annotated template.

## Defaults and accepted values

The settings below use `section.key` notation. In YAML, nest each key beneath its section as in the example.

| Setting | Default | Meaning |
|---|---|---|
| `project.samples` | `samples.csv` | Sample sheet |
| `project.species` | `human` | `human`, `mouse` or `custom` gene patterns |
| `analysis.mode` | `joint` | `joint` or `independent` |
| `analysis.seed` | `42` | Nonnegative integer |
| `qc.mode` | `auto` | `auto`, `fixed` or `none` |
| `qc.nmads` | `3` | Positive multiplier for adaptive bounds |
| `qc.min_features`, `qc.min_counts` | `auto` | Automatic lower bound, nonnegative integer or `null` |
| `qc.max_features`, `qc.max_counts` | `null` | Optional nonnegative integer upper bound |
| `qc.max_mito` | `auto` | Automatic upper bound, 0–100 percent or `null` |
| `qc.mito_pattern`, `qc.ribo_pattern`, `qc.hb_pattern` | `null` | Optional R regular expressions applied to gene symbols |
| `doublets.method` | `none` | `none` or `scdblfinder` |
| `doublets.action` | `flag` | `flag` or `remove` |
| `doublets.expected_rate` | `auto` | Package estimate or a fraction strictly between 0 and 1 |

See [quality control](workflow.md) for boundary behavior. Fixed QC needs a numeric threshold. With custom species, set the patterns needed for your study.

| Setting | Default | Meaning |
|---|---|---|
| `normalization.method` | `lognormalize` | Supported normalization method |
| `normalization.scale_factor` | `10000` | Positive library size factor |
| `normalization.nfeatures` | `2000` | Requested variable features |
| `reduction.npcs`, `reduction.dims` | `50`, `30` | Requested PCs and number used downstream |
| `integration.method` | `none` | `none`, `rpca` or `cca` |
| `integration.batch` | `sample` | Sample metadata field for group assignment |
| `neighbors.k`, `neighbors.method` | `20`, `annoy` | Neighbor count and supported search method |
| `clustering.algorithm` | `louvain` | Supported community detection algorithm |
| `clustering.resolution` | `0.8` | Positive primary resolution or `auto` for [automatic selection](integration.md#select-a-resolution-automatically) |
| `clustering.resolutions` | `[]` | Additional positive values. In automatic mode a nonempty list sets the exact candidates |
| `clustering.auto.method` | `jaccard` | Best cluster overlap on subsampled graphs |
| `clustering.auto.fraction` | `0.8` | Fraction sampled per capture, strictly between 0 and 1 |
| `clustering.auto.repetitions` | `10` | Repeated subsamples per resolution, from 2 to 1000 |
| `clustering.auto.tolerance` | `0.05` | Allowed absolute difference from the best eligible stability score, from 0 to 1 |
| `clustering.auto.adaptive` | `true` | Refine the built-in grid around its preliminary winner |
| `umap.n_neighbors` | `30` | Neighborhood size for the UMAP embedding |
| `umap.min_dist` | `0.3` | Minimum distance from 0 to 1 |
| `umap.metric` | `cosine` | Supported UMAP distance metric |

Counts of features, PCs, dimensions and neighbors must be positive integers. Check effective dimensions and neighborhood sizes in the saved results.

| Setting | Default | Meaning |
|---|---|---|
| `annotation.method` | `auto` | [SingleR annotation](annotation.md), `singler` to require it, `markers` for marker-only calls or `none` |
| `annotation.reference` | `auto` | Species and tissue preset, or a name from `cellsnake refs list` |
| `annotation.validate_markers` | `true` | Check SingleR calls and flag possible mixtures |
| `annotation.marker_panel` | `auto` | Built-in blood panel or a mapping of labels to positive and optional negative gene lists saved by `--marker-panel` |
| `annotation.tissue` | `general` | `general` or `pbmc` |
| `markers.method` | `fast` | `fast`, `wilcox` or `none` |
| `markers.min_pct` | `0.10` | Detection fraction from 0 to 1 |
| `markers.logfc_threshold` | `0.25` | Nonnegative fold-change threshold on the log2 scale |
| `markers.only_positive` | `true` | Restrict results to positive markers |
| `markers.top_n` | `10` | Hits per cluster shown in the report |
| `output.export`, `output.report` | `true`, `true` | Save a complete object and analysis report |
| `output.rds_compression` | `gzip` | `gzip` or `none` |
| `output.format` | `pdf` | `pdf`, `png` or `svg` |
| `cache.policy` | `standard` | Supported cache policy |

See the [CLI reference](cli.md) for settings you can change from the command line.
