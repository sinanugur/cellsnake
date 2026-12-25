# Named analyses and reruns

A **project** owns one sample sheet, saved settings and a shared cache. An **analysis** is a named set of settings and results in that project. Give a variant a new name to keep the original results accessible.

## Copy a baseline and inspect the difference

```bash
cellsnake run samples.csv -o study --name baseline --cores 4
cellsnake run -o study --name fine --from baseline --resolution 1.2
cellsnake list -o study
cellsnake config -o study --diff baseline fine
cellsnake run -o study --analyses baseline,fine --dry-run
```

A successful single-analysis run makes that name active, marked with `*` in `list`. A bare `cellsnake run -o study` resumes it. Specify `--name baseline` to select the original. Use `--from` only when creating a new name. It copies settings at that moment. With no explicit parent, a new name copies the active analysis when one exists. YAML [`extends`](configuration.md) stays linked to its parent.

`--analyses baseline,fine` and `--all-analyses` plan one graph across the selection. Identical work is scheduled once. Set analytical overrides on individual analyses before selecting several together.

## Predict what will rerun

| Change | Expected work with a valid cache |
|---|---|
| Same inputs and settings | No new numerical jobs |
| Additional resolution | New clustering on the existing graph |
| Automatic selection | Reuse partitions and stability scores. Compute markers only for the selected partition if missing |
| More stability repetitions | Extend the longest compatible shorter run in the cache |
| Different stability tolerance | Reuse scores. Refinement may request new candidates and the winner may change |
| Different primary resolution | Reuse or create that partition and recalculate its markers |
| Marker method | New marker stage, with original preprocessing, graph and embedding |
| Output format or RDS compression | Refresh deliverables only |
| QC threshold for one capture | Recompute affected decisions and dependent analyses. Other captures keep their QC. |
| Add a capture | Import and QC the new input, then refit the joint population |
| Flag doublets | Score captures, update QC and published metadata. Existing joint coordinates can be reused. |
| Switch from flag to remove | Reuse predictions and refit analyses using the removal decisions |

`--dry-run` previews scheduled jobs without writing project changes. It does not predict publication time. A new report or large RDS can still take time when all numerical jobs are cached. In the [four-donor benchmark](benchmarks.md), adding the last donor took almost as long as starting from scratch because the joint population changed.

## Defer an export or report

```bash
cellsnake run -o study --name draft --from baseline --no-export --no-report
cellsnake report -o study --name draft
cellsnake export -o study --name draft
```

The two skip flags apply to one invocation. The YAML output preferences persist. The export and report commands preserve each other's completed products. They use saved checkpoints and do not start numerical work. If the analysis is outdated or a required checkpoint is missing, refresh it with `run`.

For a larger, uncompressed RDS, specify `--rds-compression none` on `run`. That choice persists even with `--no-export`. Restore `gzip` for smaller files.

## Inspect and clean a project

```bash
cellsnake status -o study --verify
cellsnake history -o study --name baseline
cellsnake cache info -o study
cellsnake cache clean -o study --dry-run
```

`status` reports `current`, `qc-only`, `missing`, `incomplete` or `outdated`. The export and report columns describe files on disk. Presence alone cannot establish freshness. Use `run --verify` to check numerical receipts with fresh hashes.

Inspect the preview before running `cellsnake cache clean -o study`. Cleanup removes unreachable managed checkpoints and protects shared or published work. Publications and history occupy additional space outside the cache. Keep `.cellsnake/`, the YAML, sample sheet and inputs together to preserve reuse. A copied complete Seurat RDS opens independently of the project.

See [interrupted runs and project locks](troubleshooting.md) if a command stops midway.
