# CellSnake 2.0.0rc2

Use the locked environment for a first installation. **Linux x86-64** is the tested target. The command line and scientific stages run in R. Snakemake schedules work and brings its own Python dependencies. The release includes the workflow in the same tree.

## Install with micromamba

Start in the directory containing the archive and its checksum. If you already have the source checkout at RC2, start at the micromamba command from the repository root. The explicit core lock includes all runtime dependencies for the example, including HDF5 input. An internet connection or a populated Conda package cache is required for installation. Analysis and report viewing work offline.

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

For Conda, use `conda create -y -n cellsnake2 --file locks/linux-64.txt` and `conda activate cellsnake2`, then run the same installer and doctor commands. The installer refuses to overwrite an existing installation. Choose a new prefix when upgrading.

`cellsnake --version` should print `2.0.0rc2`. Check that `cellsnake doctor` reports **Core ready**. Missing optional packages are expected in this environment. Keep the source directory for the example inputs and helper scripts.

Continue to the [quickstart](tutorial.md) or [migrate an older study](migration.md).

## Optional R packages

Run the following only in a separate, compatible environment that already contains CellSnake. Solving optional dependencies may change the pinned versions. Check the environment again before analysis.

```bash
micromamba install -c conda-forge -c bioconda bioconductor-scdblfinder
cellsnake doctor
```

Presto accelerates optional Wilcoxon tests when available in the R library. Neither package is required for the default [workflow](workflow.md).

## Slurm and local execution

The default `--profile local` uses one core unless `--cores` is given. The CLI limits common numerical thread pools to one thread per job. A larger core budget lets independent stages run concurrently. Start with two cores on the example. Estimate memory from a representative subset before increasing concurrency, particularly for integration or independent analyses.

### One allocation

To use a single existing Slurm allocation, activate the environment on the allocated node and run `cellsnake run -o study --profile local --cores "$SLURM_CPUS_PER_TASK"` when the site sets that variable. This uses the existing CPU budget without submitting nested jobs. Reserve enough memory for publication in the calling R process.

### One job per stage

For separate jobs per stage, install the [Snakemake Slurm executor](https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/slurm.html) and its jobstep helper into a copy of the locked environment. The add-on lock targets the exact core lock.

```bash
micromamba create -y -n cellsnake-slurm -f locks/linux-64.txt
micromamba install -y -n cellsnake-slurm -f locks/slurm-addon-linux-64.txt
micromamba activate cellsnake-slurm
Rscript --vanilla tools/release.R install "$CONDA_PREFIX"
cp -R cellsnake/profiles/slurm site-profile
cellsnake run metadata.csv -o slurm-smoke --profile site-profile --jobs 2 --until qc --dry-run
```

Set the site account, partition and resource limits in `site-profile/config.yaml`. The supplied Slurm profile starts with two concurrent jobs, one CPU, 8192 MiB and 60 minutes per job. These are editable starting values. Make the installation, inputs, project and environment visible at identical paths on every worker. The controller performs publication locally, so run it on a host suitable for loading Seurat objects. Use `--profile slurm` for the packaged defaults when your site supplies accounting settings. A CellSnake dry run previews cache misses without submitting. Removing `--dry-run` enables real execution. Execution controls do not alter analytical cache keys. Only use trusted [Snakemake profiles](https://snakemake.readthedocs.io/en/stable/executing/cli.html).

## Docker

The Dockerfile uses the same core lock and performs a build-time capability check. The [micromamba base image](https://micromamba-docker.readthedocs.io/en/latest/quick_start.html) activates the environment at startup. The example uses a read-only source mount and a disposable project inside the container. For a real analysis, mount a writable output directory and point `-o` there.

```bash
docker build --platform linux/amd64 -t cellsnake:2.0.0rc2 .
docker run --rm --network none cellsnake:2.0.0rc2 cellsnake doctor
docker run --rm --network none -v "$PWD:/work:ro" -w /work cellsnake:2.0.0rc2 cellsnake run metadata.csv -o /tmp/smoke --until qc
```

## Release checks

RC1 passed a fresh locked installation, input-format checks, numerical workflows, repeatability tests and deferred delivery checks. The [real-data benchmark](benchmarks.md) used a single Slurm allocation with local execution. With RC2 the optional Slurm executor planned 11 numerical jobs in a dry run. A separate live smoke test submitted one synthetic import using the release Snakefile, a shared R 4.3.1 environment, Snakemake 9.13.6 and the two locked executor plugins. The job finished in seven seconds with one CPU, 4 GiB and a ten-minute limit. Matrix values, cell identifiers and the receipt passed verification. This test covers a single remote worker. A complete multi-job distributed analysis still needs validation.

RC2 adds offline regression checks for cache damage, compression, backend messages and recovery. Two source builds produced the same SHA-256. The extracted archive installed in a fresh prefix and ran the QC fixture, including an unchanged rerun. Bounded checks also covered Matrix Market, HDF5 and RDS input, interrupted publication, locking, stale outputs, deferred uncompressed export, a copied gzip Seurat object and Wilcoxon comparisons with Seurat using both base R and Presto. These local checks used the existing Linux core environment with optional libraries added separately and compatible synthetic checkpoints for delivery and marker tests. Full cold core and optional detector suites remain to be run on RC2. Run the complete suites on a compute host from the extracted release.

```bash
Rscript --vanilla tests/suite.R core
# In an environment with the optional detector
Rscript --vanilla tests/suite.R doublets
```

The repository CI workflow tests a clean locked installation, builds the archive twice, compares the two builds, runs the core suite from an extracted archive, and builds and tests the container. Until verified separately, treat the Docker image and distributed Slurm executor as experimental. Evaluate QC and marker choices for each study.
