# CellSnake 2.0 implementation plan

This developer checklist records work across releases. For installation and current validation results, see the [release guide](release.md).

**Development record for RC2.** The R CLI supports joint, RPCA, CCA and independent analyses, resolution exploration, project comparison, optional per-capture scDblFinder calls and Wilcoxon testing. Project commands inspect history and freshness, compare settings, clean unreachable cache entries, and deliver exports, reports and gene plots from cache. See the [qualification record](release.md) and [measured timings](benchmarks.md). See the [design](design.md) and the repository README for current scope.

## Starting point and migration

The inspected checkout is `7adf99d` (package 0.2.0.12). It points to [scrna-workflow at 5d9279c](https://github.com/sinanugur/scrna-workflow/tree/5d9279c08dd58756bc0cce7edfa134d487a79caa) via `cellsnake/scrna`. The submodule was uninitialized locally. Keep these revisions as references for migration tests and benchmarking.

| Existing area | Change in 2.0 |
|---|---|
| `cellsnake/command_line.py` | Replace docopt, hand-built shell strings and duplicate defaults with typed options, validated configuration and subprocess argument lists. |
| Legacy Python packaging | Distribute the executable R entry point with its R modules, defaults and Snakemake workflow as one source archive. |
| `environment.yml`, Dockerfile | Replace the mixed 4.3 and optional-analysis environment with a solved Seurat 5.x core and an optional doublet environment. Rebuild the image from the tested environment. |
| `cellsnake/scrna` submodule | Bring new workflow sources under `cellsnake/workflow/`. Remove the old reference at cutover after the packaged workflow passes. |
| `config.yaml`, `metadata.csv` and tutorials | Replace examples with `cellsnake.yaml`, `samples.csv` and a fresh project tutorial. Preserve access to the 0.x documentation via the earlier release. |

Use a development branch for implementation. Run 2.0 in a new project root. Detect old projects and offer a new output path. Never delete or silently reinterpret old analyses.

## Responsibilities and layout

| Location | Role |
|---|---|
| bin/cellsnake | Executable Rscript entry point |
| cellsnake/R/config.R and inputs.R | CLI, validation, discovery and analysis inheritance |
| cellsnake/R/main.R and cache.R | Project setup, artifact keys and Snakemake execution |
| cellsnake/R/lifecycle.R | Publication journal, recovery, history, freshness, cache reachability and gene plots |
| cellsnake/R/publish.R | QC and joint reports, plots, tables and portable Seurat objects |
| cellsnake/workflow/Snakefile | Schedule the union of selected dependencies using paths only |
| cellsnake/workflow/scripts/ | Native R stages for counts, QC, PCA, graph, UMAP, clustering and marker ranking |
| tests/ | R unit and integration checks plus synthetic fixtures |

Snakemake supplies its own Python runtime. All application and analysis code runs in R. RDS checkpoints preserve sparse matrices. The project passes a small dependency manifest to Snakemake and records full stage settings in RDS. The environment file lists the direct dependencies.

## Snakemake and cache design

### Execution sequence

1. Resolve the project, validate inputs and calculate effective parameters for each selected name. Serialize writers with a project lock in addition to Snakemake's working-directory protections. Dry runs use a temporary planning area and never write project state.
2. Enumerate sample jobs and joint or independent analysis units. Compute artifact keys in dependency order. Deduplicate identical keys across all selected branches. Include primary clustering plus the distinct requested comparison resolutions.
3. Save an immutable execution plan and input snapshot for a real run. Submit one Snakemake invocation against the union of requested outputs. Use concrete filenames or constrained wildcards and input functions. A shared artifact has a single producing rule.
4. Keep [Snakemake's default rerun triggers](https://snakemake.readthedocs.io/en/stable/executing/cli.html) and enable incomplete-job recovery. Declare actual files and stage-specific parameters. Exclude run timestamps, the entire changing YAML, the all-analysis plan filename and unrelated script files from shared rule dependencies. Use project-local rule outputs for reuse as described in [Snakemake's caching guidance](https://snakemake.readthedocs.io/en/stable/executing/caching.html).
5. Validate artifacts, assemble requested results in staging and publish only complete analysis directories. Write history, active selection and settings after successful publication. If YAML or input state changed during execution, preserve the user's edits and mark the pending publication for reconciliation.

### Artifact identity

Use a deterministic digest over canonical structured data. Include stage name and schema, ordered upstream keys, relevant parameter values, relevant input metadata, implementation and shared helper versions, numerical backend and package versions, and seeds where used. Normalize numeric types and option defaults. Sort unordered fields while preserving explicit cell and feature order. Include execution choices that genuinely affect numerical results.

- Fingerprint every matrix component including barcodes and features. Hash contents on first use. A proposed fast path can reuse a stored digest for unchanged file identity, size and high-resolution timestamps. Document its limits and support full verification for restored files. Confirm source consistency before publishing.
- Include sample identity and any cell-ID mapping in sample artifacts. Split technical inputs from plotting labels. Hash the integration grouping vector for integration-dependent work. A donor label used only in the report must not invalidate PCA.
- Never include analysis name, wall time, output folder or queue account in a shared numerical artifact key. Avoid the previous parameter directory layout. A typical internal artifact is `.cellsnake/cache/clusters/<digest>/assignments.tsv.gz`.
- Store a completion record with schema, parents, dimensions, cell and feature order signatures, effective parameters, backend and checksums. Write temporary files in the same filesystem and finalize only after validation. Rebuild incomplete or damaged entries. A cache hit requires a matching, valid artifact.
- Use one authoritative artifact per calculation. Keep cheap intermediates embedded in a stage when splitting them would force another large read or write. Benchmark the boundaries below.

### Rule boundaries and outputs

| Rule or operation | Direct inputs and key determinants | Reusable output |
|---|---|---|
| `import_sample` | Raw matrix bundle, sample ID, feature mapping and reader | Sparse counts or validated source reference, barcode map |
| `qc_metrics` | Counts and species or gene patterns | QC table and available metric flags |
| `doublets` | Minimally valid capture counts, detector, expected rate and seed | Optional scores and calls |
| `doublet_qc` | Capture scores, QC decisions and action | Annotated ledger and final retention |
| `select_cells` | Metrics, QC policy, applicable calls and removal choice | Cell decisions, retained IDs and summaries |
| `preprocess` | Counts, retained cell IDs, layer grouping, normalization, HVGs, PCs and seed | Reusable Seurat object with PCA |
| `integrate` | Compatible preprocessing, grouping, method, dimensions and seed | Integrated reduction. With no correction select PCA directly. |
| `neighbors` | Selected reduction, dimensions, neighbor settings and seed | Sparse graph |
| `umap` | Selected reduction, dimensions, UMAP parameters and seed | Cell coordinates |
| `cluster` | Graph, resolution, algorithm and seed | One membership vector per resolution |
| `markers`, `wilcox` | Joined normalized RNA, primary partition, thresholds, method and backend | Ranked or Wilcoxon table |
| `figures` and `report` | Only relevant tables, coordinates, labels and figure settings | Selected plots and offline HTML |
| `assemble_seurat` | Preprocessed object, reductions, graph, coordinates, identities, QC and metadata | Self-contained RDS for each requested analysis unit |
| `publish` | Validated requested products and resolved settings | Named results, provenance and project index |

Join RNA layers once per compatible expression representation when practical. Benchmark joining at consumption versus materializing another large checkpoint. Flag-only doublet predictions affect metadata and leave the numerical preprocessing key unchanged. Use separate retention and annotation outputs to avoid false invalidation. Make identical groupings reusable even when different metadata column names describe them.

### Rerun acceptance matrix

Review the actual set of executed jobs and output checksums on a fixture. A new path alone does not prove reuse.

| User action | Expected work | Must be reused when compatible |
|---|---|---|
| Identical rerun | Status or history only | All analytical artifacts and current exports |
| Change colors or `top_n` | Affected figures and report | Marker table, clusters and all upstream calculations |
| Switch fast to Wilcoxon | Statistical table, marker plots and report | Existing expression, labels, graph and UMAP |
| Change primary resolution | Missing membership, markers, label-dependent outputs and RDS | PCA, integration, graph and UMAP |
| Return to an earlier resolution | Reassemble affected publications, reuse retained results | Earlier membership and marker table |
| Change dimensions used | Integration if relevant, neighbors, UMAP and dependents | Sufficient existing PCA |
| Add RPCA branch | Integration and downstream work, resplit the normalized data by the requested grouping | Sample artifacts and compatible PCA |
| Change one sample's QC | Its decisions, affected downstream work and reports | All input metrics, other samples and compatible doublet predictions |
| Add one sample | New sample jobs and joint descendants | Existing sample jobs and unaffected independent analyses |
| Edit a condition label used only for display | Metadata, affected plots, report and export | All numerical steps |
| Run `export` after `--no-export` | Assembly and publication only, provided dependencies remain cached | All numerical steps |

### Storage, reliability and HPC

Use `standard` retention first. Retain expensive checkpoints and lightweight component tables shared by live analyses. Include active runs, published snapshots and registered analyses in the reachability calculation. Preserve required export inputs for analyses created with `--no-export`. Display shared and reclaimable bytes without double counting. Lock cleanup against running workflows. Defer aggressive retention modes until cleanup tests pass.

Stage files beside their final destination. Preserve the prior successful result during replacements with a recoverable publication record. Test interruption before and after each rename and state update. Record partial outcomes in multi-analysis failures and never show failed outputs as current. On retry, reuse completed work. Repeat the failed invocation with the same overrides to retry unsaved settings. A bare run always resolves the saved configuration. Keep published RDS files independent of cache cleanup.

Parallelize per-capture stages and independent analyses within resource limits. Limit nested BLAS, R and worker threads. Benchmark memory per stage and constrain simultaneous large object reads. Provide a local profile and a documented Slurm profile with explicit memory, threads and wall time. Cluster benchmarks and scheduler submissions require separate approval. No large analyses on the login node.

## Implementation milestones

Each milestone ends in an observable result. Keep commits small enough to review independently. Avoid porting unrelated modules during the migration.

| Order | Deliverable | Exit test |
|---|---|---|
| 0. Baseline | Record reference revisions, input fixtures, environment inventory and measurement procedure. Document comparable legacy steps. | Tiny two-sample fixture has expected counts, identities, QC outcomes and marker examples. |
| 1. Project foundation | Package skeleton, CLI, schema, sample discovery, validation, inheritance and read-only planning. | A fresh project and a three-analysis YAML resolve predictably. Dry run leaves no project changes. Conflicts fail before scheduling. |
| 2. First runnable workflow | Installable Snakemake workflow, stage identifiers, import, metrics, decisions and QC report. | `cellsnake run samples.csv --until qc` works offline. A single threshold change reuses counts and metrics. |
| 3. Single end-to-end analysis | Joint LogNormalize, PCA, graph, Louvain, UMAP, fast markers, core figures, HTML and portable RDS. | A complete baseline run succeeds from an extracted source archive and passes numerical and RDS checks. An identical rerun executes no numerical jobs. |
| 4. Branching and reuse | Independent mode, RPCA, CCA, multiple resolutions, shared named branches and project comparison. | Baseline, RPCA and higher-resolution RPCA run together. With matching layers there is one preprocessing job, one RPCA computation and two distinct graphs. |
| 5. Optional science | scDblFinder capture jobs, flag or remove policy, Wilcoxon and backend reporting. | Core-only environment still passes. Switching flag to remove reuses calls. Switching marker method reuses clusters. |
| 6. Project lifecycle | History, settings persistence, stale result handling, cache inspection and cleanup, export, report and plot commands. | Recovery and cleanup tests pass. A suppressed export can be materialized without repeating numerical work. |
| 7. Release qualification | Resolve dependencies, verify profiles, benchmark, refresh README, tutorials, package metadata and container. Retire legacy submodule at cutover. | Fresh install, offline example, reproducibility checks, scheduler smoke test when approved and measured benchmark report. |

**First implementation target.** Deliver milestones 0–2 together for review before expanding the workflow. They test whether input recognition, QC decisions, project persistence and cache invalidation work in a small, inspectable project.

## Verification and performance plan

### Automated checks

- **CLI and schema.** Cover spaces in paths, duplicate sample IDs, zero and false overrides, null thresholds, invalid configuration keys, YAML backups, inheritance cycles, snapshot copies, active-name restoration and missing optional packages.
- **Input equivalence.** Represent the same tiny counts in Matrix Market, 10x HDF5 and RNA-count RDS. Compare feature maps, barcode alignment and metrics. Verify filtered matrix preference and rejection of raw-only discovery.
- **Quality.** Test human and mouse symbols, unmatched genes, zero counts, fixed boundaries, zero MAD, tiny samples, multiple exclusion reasons, sample overrides and empty retention. Verify capture-specific doublet jobs with and without removal.
- **Numerical checks.** Compare normalization and variable features to direct calls in the pinned Seurat environment. Test small ranks and invalid groupings. Confirm cluster columns and reductions align after shuffling metadata. Compare partitions without relying on arbitrary numeric cluster labels.
- **Markers.** Compare sparse calculations with an independent dense calculation on tiny matrices. Cover zeros, tied genes, duplicate symbols, all cells in one cluster, tiny groups and empty results. Verify the hand-check fixture. Compare Wilcoxon with a direct Seurat call under the same backend and confirm descriptive tables contain no p-values.
- **Reruns and failure.** Exercise every row of the rerun matrix. Simulate corrupt cache files, missing outputs, interrupted writes, concurrent runs, user-edited YAML and stale exports. Verify that cleaning one branch cannot break another.
- **Distribution.** Extract and run the source archive in a fresh environment outside the source tree. Check packaged workflow assets, `doctor`, offline reports, relative links, complete portable RDS files and optional environments. Test both single and combined invocations.

### Measurement protocol

Start with deterministic tiny fixtures in routine tests. Use approved workloads for larger measurements. Suggested sizes are 3k and 10k cells for overhead and ordinary processing, 50k and 100k for joint analysis, and an optional 500k stress case after memory review. Record dataset origin, sample count, sparsity, features, hardware, storage, environment, threads, seeds and run repetitions.

Measure cold end-to-end runs, unchanged reruns, resolution changes, marker switching, new samples, three named analyses together versus separately, and deferred export. Record wall time, peak resident memory, input/output volume, cache and publication sizes, per-rule invocation counts and install footprint. Report medians and spread across repeated runs where practical. Separate queue delay from execution time.

Compare equivalent operations with the pinned legacy workflow where runnable. Distinguish savings from skipped optional analyses from improvements in the same operation. Report top marker overlap with Wilcoxon as a diagnostic. The two methods can legitimately produce different rankings. Set performance targets from the first measurements. Do not publish an unmeasured speedup.

### Phase 8 · Release hardening

RC2 adds persistent gzip or uncompressed RDS delivery, Wilcoxon backend messages, checks for damaged artifact receipts, a four-donor PBMC download helper and automated source and container validation. Run the suites from the actual extracted distribution. Verify the installed command from a new prefix. Keep the single-allocation and per-stage Slurm qualifications separate. The [release guide](release.md) describes validation scope.

### Phase 9 · Documentation

The manual separates the user guide from these development notes. It includes a CLI reference, YAML defaults, migration instructions and a worked example with figures from the RC1 PBMC benchmark. From the repository root, install the documentation-only requirements in an isolated environment and build with warnings treated as errors.

```bash
python -m pip install -r docs/requirements.txt
sphinx-build -W --keep-going -b html docs docs/_build/html
```

### Release checklist

- [x] Resolve and lock a real Seurat 5.x and Snakemake combination and document installed capabilities.
- [x] Validate the proposed QC safeguards, descriptive marker convention and inheritance behavior on example projects.
- [x] Verify deterministic packaging, install the archive into a fresh prefix and run the QC fixture.
- [x] Verify an individual worker on Slurm and validate the resulting cache artifact.
- [ ] Build and smoke-test the Docker image.
- [ ] Pass core and optional test suites, including the rerun matrix and interruption recovery.
- [x] Demonstrate a complete exported object away from the original project and offline HTML with no missing assets.
- [x] Document benchmark results, resource recommendations, known limits and the 0.x migration path.
- [x] Publish a tutorial covering QC review, joint and independent analyses, integration, named comparisons, fast markers, Wilcoxon and deferred export.
