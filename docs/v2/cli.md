# CLI reference

Run `cellsnake --help` for a quick start and `cellsnake run --help` for analysis options. Use `cellsnake --version` for the release and `cellsnake doctor` to check the environment. Add `--verbose` to `doctor` for package versions. Project commands accept `-o DIR` or `--outdir DIR`. The default is the working directory.

## Annotation references

Use `cellsnake refs list`, `cellsnake refs path`, `cellsnake refs download NAME` and `cellsnake refs verify NAME` to [prepare the offline cache](annotation.md). `cellsnake doctor` reports missing default references without downloading them.

## Create and run

For practice, `cellsnake example` creates two synthetic samples in a new `demo-input/` directory offline. `cellsnake example pbmc` downloads four [PBMC matrices](pbmc.md) to `pbmc-input/` and verifies their checksums. Use `-o DIR` to choose a different destination.

```text
cellsnake init [INPUT] [-o DIR] [-c FILE] [--full]
cellsnake run [INPUT] [-o DIR] [-c FILE] [SELECTION] [OPTIONS]
```

`INPUT` can be a CSV, capture directory, parent directory, HDF5 or Seurat RDS. See [input formats](inputs.md). Omit it to reuse a project's saved inputs. `init` creates settings and records samples without doing the numerical analysis. `--full` expands the default configuration. `run` can also create a project directly. `-c FILE` or `--config FILE` supplies a [version 2 YAML configuration](configuration.md).

### Select analyses

| Option | Behavior |
|---|---|
| `-n NAME`, `--name NAME` | Select one analysis. A run can create a new name. |
| `--from NAME` | Copy this analysis's settings when creating a new name with `run`. |
| `--analyses A,B` | Run a comma-separated list of existing names together. |
| `--all-analyses` | Select all defined analyses. |

Choose one of `--name`, `--analyses` and `--all-analyses`. Without a selection, cellsnake prefers the active name, then `default`, then the only analysis if there is just one. Specify a name if several remain possible.

### Run controls

| Option | Behavior |
|---|---|
| `--offline` | Disable reference downloads for this run. |
| `--until qc` | Stop after per-capture QC and optional doublet detection. |
| `-j N`, `--cores N` | Local CPU budget, default 1 for the local profile. |
| `--profile local`, `--profile slurm`, `--profile DIR` | Select a built-in or trusted custom Snakemake profile. See [installation](release.md). |
| `--jobs N` | Snakemake limit on simultaneous jobs. |
| `--dry-run` | Preview cached and scheduled work without writing project changes or submitting jobs. |
| `--verify` | Rehash inputs and verify numerical cache files when evaluating the run. |
| `--verbose` | Show input paths, per-stage cache counts and the scheduler log with shell commands. |
| `--no-export`, `--no-report` | Skip the Seurat export or analysis report for this invocation. QC still has its own report. |

### Saved settings for a single analysis

Use these options on `run`. The [configuration reference](configuration.md) lists defaults and additional YAML-only controls. Successful overrides persist. `--species` is a project-wide setting.

| Option | Values |
|---|---|
| `--species` | `human`, `mouse`, `custom` |
| `--qc`, `--nmads` | `auto`, `fixed` or `none` for QC. Use a positive MAD multiplier. |
| `--min-features`, `--min-counts` | Nonnegative integer, `auto` or `null` |
| `--max-features`, `--max-counts` | Nonnegative integer or `null` |
| `--max-mito` | Percentage from 0 to 100, `auto` or `null` |
| `--doublets` | `none` or `scdblfinder` |
| `--doublet-action`, `--doublet-rate` | `flag` or `remove`, and `auto` or a fraction strictly between 0 and 1. Enable the detector first or in the same command. |
| `--joint`, `--independent` | Choose one mode. Independent analysis requires integration to be off. |
| `--integrate`, `--batch` | `none`, `rpca` or `cca`, and the name of a sample metadata column |
| `--nfeatures`, `--npcs`, `--dims` | Positive integers. Dimensions cannot exceed requested PCs. |
| `--seed` | Nonnegative integer |
| `--resolution` | Positive primary value (default 0.8) or `auto` for [stability selection](integration.md#select-a-resolution-automatically). |
| `--resolutions` | Comma-separated extra values, or the exact candidates with `auto`. Use `none` to clear the list. |
| `--annotation`, `--no-annotation` | `auto`, `singler`, `markers`, `none`. The shortcut saves `none`. |
| `--marker-panel` | [Marker panel TSV](annotation.md#marker-only-annotation) or `auto` |
| `--tissue`, `--reference` | `general` or `pbmc`, and a [reference name](annotation.md) or `auto`. |
| `--markers` | `fast`, `wilcox` or `none` |
| `--format` | `pdf`, `png` or `svg` |
| `--rds-compression` | `gzip` or `none`. Set this on `run` even when exporting later. |

## Edit labels

```text
cellsnake annotate [-o DIR] [-n NAME] [--sample SAMPLE] (--labels TSV | --clear) [--dry-run]
```

Edit a copy of the [annotation template](annotation.md#review-and-correct-cell-types). Specify the sample only for independent analyses.

## Inspect a project

```bash
cellsnake list -o study
cellsnake config -o study --name baseline
cellsnake config -o study --diff baseline fine
cellsnake status -o study --verify
cellsnake history -o study --name baseline
```

`list` marks the active name. `config` without a selection prints all resolved analyses. `--diff` takes two separate names. `status` checks saved settings, inputs and published products. `history` shows previous invocations, including failures. Omit `--name` to see all history.

## Deliver results from cache

```bash
cellsnake export -o study --name baseline
cellsnake report -o study --analyses baseline,fine
cellsnake plot -o study --name baseline --genes S100A8,S100A9 --format png
```

These commands accept existing analysis selections, `--dry-run` and `--verify`. They require current results and relevant checkpoints. `plot` accepts a comma-separated list of feature IDs or unambiguous names. Its optional `--format` affects those plots only. See [results](results.md).

## Manage storage

```bash
cellsnake cache info -o study
cellsnake cache clean -o study --dry-run
```

Remove `--dry-run` only after reviewing the proposed removals. See [cache scope and recovery](reruns.md).
