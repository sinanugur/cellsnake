# Migrating from 0.x

cellsnake 2.0 ships its Python CLI, R analysis code and Snakemake workflow together. The new project format starts from the original cell-called matrices. Keep the original software, configuration and results together if you need to reproduce a 0.x analysis.

## Recreate a study

1. [Install cellsnake 2.0](release.md) into a fresh environment. Leave the old checkout and its submodule untouched.
2. Prepare a [sample sheet](inputs.md) with the original capture IDs, raw UMI counts, condition and donor metadata. Use a separate output directory.
3. Review per-sample QC and compare retained cells with the historical analysis. Revisit thresholds before comparing downstream results.
4. Start a baseline. Give each alternative a descriptive name. Compare the saved settings and outputs before retiring the earlier workflow.

```bash
cellsnake run samples.csv -o study-v2 --name baseline --until qc
cellsnake run -o study-v2 --name baseline --cores 4
cellsnake run -o study-v2 --name fine --from baseline --resolution 1.2
cellsnake config -o study-v2 --diff baseline fine
```

| Earlier workflow | cellsnake 2.0 |
|---|---|
| Python entry point and separate workflow checkout | Python CLI with a bundled R workflow and Snakemake profiles |
| Parameter combinations in directory names | [Named analyses](reruns.md) in a single project |
| Previous workflow caches | Fresh `.cellsnake/` checkpoints shared across analyses |
| Previous result directories | `results/index.html`, reports, tables and portable objects |
| Statistical marker tables | Descriptive ranks by default. Use `--markers wilcox` for statistical tests. |

Do not copy old configuration keys into the version 2 YAML. Start with `cellsnake init samples.csv -o another-study --full` to inspect all defaults in a fresh project. Numerical results can change with filtering, preprocessing and clustering settings.

## Updating a release candidate project

Back up the project and install 2.0.0 in a fresh environment. Preview the work with `cellsnake run -o study --name baseline --dry-run`, substituting your saved analysis name. Repeat without `--dry-run` to refresh it.

The Seurat project name changed to lowercase `cellsnake`. Since the cache tracks the contents of the workflow scripts, expect one recomputation from preprocessing onward for projects created before this change. Compatible imports and per-sample QC remain reusable. Allow time and disk space for the new checkpoints. Subsequent runs can reuse them, and [deferred export](reruns.md) uses the saved compression setting.
