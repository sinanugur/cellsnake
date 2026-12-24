# Troubleshooting and FAQ

Start with `cellsnake doctor`. For an existing project, check the last run and the work a retry would schedule.

```bash
cellsnake history -o study
cellsnake status -o study --verify
cellsnake run -o study --dry-run --verify
```

Runs that start Snakemake save its output in `study/.cellsnake/history/<run>/snakemake.log`. A failed job prints the log path. Use `--verbose` on the next run to see commands and diagnostic output as the analysis proceeds.

## Why is an input missing or ambiguous?

Discovery uses the folder or file name as the sample ID. For paths containing spaces, use a CSV with a short sample ID and the original path. Project directories can contain spaces.

Resolve paths in a sheet from the CSV directory. Check for duplicate sample IDs, multiple rows pointing to the same matrix, raw droplet directories and duplicate compressed and uncompressed files. For an incomplete Matrix Market bundle, check for the features and barcodes files next to the matrix. See [supported inputs](inputs.md).

## Why did QC skip a filter?

An adaptive bound needs at least 50 usable cells and nonzero MAD. Inspect the warning, threshold and matched-gene counts in the sample's `summary.json`. If mitochondrial genes do not match, check species, symbols and `qc.mito_pattern` before setting a numeric cutoff. For an empty sample, inspect `cells.tsv.gz` before relaxing a threshold. Do not carry the synthetic quickstart's `--qc none` into a real experiment without reviewing the consequences.

## Where did the QC report go?

When all analyses share QC, open `results/qc/report.html`. Once QC differs, each named analysis has a `qc/` folder. This can happen after enabling doublet flags even if every ordinary QC decision stays the same.

## Why is integration failing?

Check the column named by `--batch`, including blank values after adding samples. You need at least two groups and six retained cells per group. Inspect the number of shared features and group sizes. Small groups may still have too few anchors. To return to an uncorrected joint analysis, use `--joint --integrate none`. If each batch contains only one condition, review confounding before interpreting any correction.

## Why is my rerun slow with zero scheduled jobs?

A new analysis may still need figures, reports and a compressed Seurat export. Inspect [benchmark timings](benchmarks.md). During exploration use `--no-export`. If you have enough disk space, test `--rds-compression none`. Changing the set of cells in a joint analysis triggers new numerical work.

## Why is a gene missing or ambiguous?

Check the marker table's `id`, `symbol` and `feature` columns. Try the stable ID, for example `cellsnake plot -o pbmc --name baseline --genes ENSG00000163220` for S100A9 in the PBMC example. Marker tables only include genes that pass the selected thresholds. Inspect the RNA assay feature metadata for the full mapping.

## How do I recover an interrupted run?

Wait for any active writer to finish. Avoid deleting locks or editing `.cellsnake/`. If a previous writer stopped during publication, the next writing command recovers the journal under the project lock. Read-only commands can report a pending run until recovery.

Repeat the failed invocation including any overrides you still want. A plain `run` uses the last saved settings. The history distinguishes interrupted and failed attempts. A concurrent edit to a managed settings file is preserved. After recovery, check `status` and preview the next run again.

## Why is export unavailable?

`export`, `report` and `plot` require a current analysis and the relevant checkpoints. For a missing or damaged artifact, run `cellsnake run -o study --name default --verify` with the correct name, then try again. For an older project see [migration](migration.md).

## How much memory should I request?

Start with a representative subset and monitor the entire allocation. Concurrent imports, independent preprocessing and doublet workers can peak together. Reduce `--cores` or distributed `--jobs` to limit concurrency. Keep enough memory on the controller for assembling the final object. The [PBMC measurements](benchmarks.md) apply to the documented dataset and settings.
