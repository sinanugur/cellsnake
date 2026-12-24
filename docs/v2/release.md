# CellSnake 2.0.0rc2

## Installation

Use an extracted source archive on Linux x86-64. Verify the checksum beside the archive before extracting. The explicit core lock includes all runtime dependencies for the example, including HDF5 input. An internet connection or a populated Conda package cache is required for installation. Analysis and report viewing work offline.

```bash
sha256sum -c cellsnake-2.0.0rc2.tar.gz.sha256
tar -xzf cellsnake-2.0.0rc2.tar.gz
cd cellsnake-2.0.0rc2
micromamba create -y -n cellsnake2 -f locks/linux-64.txt
micromamba activate cellsnake2
Rscript --vanilla tools/release.R install "$CONDA_PREFIX"
cellsnake doctor
```

For development, add the checkout's `bin` directory to PATH instead of installing. To build the source archive from a checkout, run `Rscript --vanilla tools/release.R pack dist` with GNU tar and the core environment. The archive bundles the workflow, profiles, CLI, sample fixtures, tests, license and documentation.

The [tutorial](tutorial.md) walks through a local analysis. The [measurement report](benchmarks.md) describes the fixture, results and limits.

## Changes in RC2

Use `cellsnake run -o study --name default --rds-compression none` for an uncompressed RDS or select `gzip` for the default. The setting persists for deferred exports. Changes to compression reuse numerical stages. Allow extra disk space for uncompressed objects. The optional Wilcoxon worker reports the backend and flags the slow base R fallback. Missing or malformed cache receipts no longer qualify for reuse.

For an RC1 project, run the named analysis again before using deferred delivery. RC2 refreshes publication records and invalidates affected Wilcoxon checkpoints. Use a new software prefix and keep your original environment for reproducing RC1 results.

## Local and cluster execution

The default `--profile local` uses one core unless `--cores` is given. The CLI limits common numerical thread pools to one thread per job. A larger core budget lets independent stages run concurrently. Start with two cores on the example. Estimate memory from a representative subset before increasing concurrency, particularly for integration or independent analyses.

To use a single existing Slurm allocation, activate the environment on the allocated node and run `cellsnake run -o study --profile local --cores "$SLURM_CPUS_PER_TASK"` when the site sets that variable. This uses the existing CPU budget without submitting nested jobs. Reserve enough memory for publication in the calling R process.

For separate jobs per stage, install the [Snakemake Slurm executor](https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/slurm.html) and its jobstep helper into a copy of the locked environment. The add-on lock targets the exact core lock.

```bash
micromamba create -y -n cellsnake-slurm -f locks/linux-64.txt
micromamba install -y -n cellsnake-slurm -f locks/slurm-addon-linux-64.txt
micromamba activate cellsnake-slurm
Rscript --vanilla tools/release.R install "$CONDA_PREFIX"
cp -R cellsnake/profiles/slurm site-profile
cellsnake run -o study --profile site-profile --jobs 2 --dry-run
```

Set the site account, partition and resource limits in `site-profile/config.yaml`. The supplied Slurm profile starts with two concurrent jobs, one CPU, 8192 MiB and 60 minutes per job. These are editable starting values. Make the installation, inputs, project and environment visible at identical paths on every worker. The controller performs publication locally, so run it on a host suitable for loading Seurat objects. Use `--profile slurm` for the packaged defaults when your site supplies accounting settings. A CellSnake dry run previews cache misses without submitting. Removing `--dry-run` enables real execution. Execution controls do not alter analytical cache keys. Only use trusted [Snakemake profiles](https://snakemake.readthedocs.io/en/stable/executing/cli.html).

## Optional detector and container

Install `bioconductor-scdblfinder` in a separate compatible R environment if needed. This can change the dependency solution. Check `cellsnake doctor` before enabling it. The core lock excludes the detector and the Slurm add-on. The optional detector was tested separately with scDblFinder 1.16.0 during Phase 5.

The Dockerfile uses the same core lock and performs a build-time capability check. The [micromamba base image](https://micromamba-docker.readthedocs.io/en/latest/quick_start.html) activates the environment at startup. Use a writable mounted directory for project files.

```bash
docker build --platform linux/amd64 -t cellsnake:2.0.0rc2 .
docker run --rm --network none cellsnake:2.0.0rc2 cellsnake doctor
docker run --rm --network none -v "$PWD:/work:ro" -w /work cellsnake:2.0.0rc2 cellsnake run metadata.csv -o /tmp/smoke --until qc
```

## Migration and qualification

Keep historical 0.x projects with their original environment. Start a fresh 2.0 project from cell-called matrices. Supply one row per capture in a new sample sheet, transfer relevant metadata and review QC decisions before running the joint workflow. Recreate parameter variants as named analyses. Legacy Python flags, old result folders and the external workflow submodule have been retired. Re-run earlier 2.0 alpha analyses to refresh publication records as needed.

RC1 passed a fresh locked installation, input-format checks, numerical workflows, repeatability tests and deferred delivery checks. The [real-data benchmark](benchmarks.md) used a single Slurm allocation with local execution. With RC2 the optional Slurm executor planned 11 numerical jobs in a dry run. A separate live smoke test submitted one synthetic import using the release Snakefile, a shared R 4.3.1 environment, Snakemake 9.13.6 and the two locked executor plugins. The job finished in seven seconds with one CPU, 4 GiB and a ten-minute limit. Matrix values, cell identifiers and the receipt passed verification. This test covers a single remote worker. A complete multi-job distributed analysis still needs validation.

RC2 adds offline regression checks for cache damage, compression, backend messages and recovery. Two source builds produced the same SHA-256. The extracted archive installed in a fresh prefix and ran the QC fixture, including an unchanged rerun. Bounded checks also covered Matrix Market, HDF5 and RDS input, interrupted publication, locking, stale outputs, deferred uncompressed export, a copied gzip Seurat object and Wilcoxon comparisons with Seurat using both base R and Presto. These local checks used the existing Linux core environment with optional libraries added separately and compatible synthetic checkpoints for delivery and marker tests. Full cold core and optional detector suites remain to be run on RC2. Run the complete suites on a compute host from the extracted release.

```bash
Rscript --vanilla tests/suite.R core
# In an environment with the optional detector
Rscript --vanilla tests/suite.R doublets
```

The repository CI workflow tests a clean locked installation, builds the archive twice, compares the two builds, runs the core suite from an extracted archive, and builds and tests the container. Until verified separately, treat the Docker image and distributed Slurm executor as experimental. Evaluate QC and marker choices for each study.
