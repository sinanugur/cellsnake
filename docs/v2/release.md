# CellSnake 2.0.0

## Install on Linux

Use **Linux x86-64** with Conda, Mamba or micromamba. Run this command from the CellSnake 2.0.0 source directory.

```bash
./install
```

If you have a source checkout, the same command works from the repository root. For a [release download](https://github.com/sinanugur/cellsnake/releases), choose the versioned CellSnake tarball and its checksum. Verify and unpack them before installing.

```bash
sha256sum -c cellsnake-2.0.0.tar.gz.sha256
tar -xzf cellsnake-2.0.0.tar.gz
cd cellsnake-2.0.0
./install
```

The installer uses the pinned dependencies in `locks/linux-64.txt`. It creates a private environment in `~/.local/share/cellsnake/2.0.0` and a command at `~/.local/bin/cellsnake`. The first installation needs network access or a populated package cache. Analysis, the synthetic example and reports work offline.

If your shell cannot find the command, or finds an older one, add `export PATH="$HOME/.local/bin:$PATH"` to your shell startup file and open a new terminal. Check `cellsnake --version` and continue to the [quickstart](tutorial.md).

## Existing environments and upgrades

The installer leaves existing commands and environments untouched. To keep several versions side by side, create and activate a separate environment. Use `./install --active` to install into that environment. Reactivate it whenever you want to use this copy.

```bash
conda create -n cellsnake-2.0.0 --file locks/linux-64.txt
conda activate cellsnake-2.0.0
./install --active
```

Use the [migration guide](migration.md) for existing studies. The Bioconda and Docker counters on GitHub include historical versions. Check the version before starting a new project.

## Optional R packages

Use a separate, active micromamba environment with CellSnake installed as described above. Solving optional dependencies may change the pinned versions. Check the environment again before analysis.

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
./install --active
cp -R cellsnake/profiles/slurm site-profile
cellsnake run examples/metadata.csv -o slurm-smoke --profile site-profile --jobs 2 --until qc --dry-run
```

Set the site account, partition and resource limits in `site-profile/config.yaml`. The supplied Slurm profile starts with two concurrent jobs, one CPU, 8192 MiB and 60 minutes per job. These are editable starting values. Make the installation, inputs, project and environment visible at identical paths on every worker. The controller performs publication locally, so run it on a host suitable for loading Seurat objects. Use `--profile slurm` for the packaged defaults when your site supplies accounting settings. A CellSnake dry run previews cache misses without submitting. Removing `--dry-run` enables real execution. Execution controls do not alter analytical cache keys. Only use trusted [Snakemake profiles](https://snakemake.readthedocs.io/en/stable/executing/cli.html).

## Docker

The Dockerfile uses the same core lock and performs a build-time capability check. The [micromamba base image](https://micromamba-docker.readthedocs.io/en/latest/quick_start.html) activates the environment at startup. The example uses a read-only source mount and a disposable project inside the container. For a real analysis, mount a writable output directory and point `-o` there.

```bash
docker build --platform linux/amd64 -t cellsnake:2.0.0 .
docker run --rm --network none cellsnake:2.0.0 cellsnake doctor
docker run --rm --network none -v "$PWD:/work:ro" -w /work cellsnake:2.0.0 cellsnake run examples/metadata.csv -o /tmp/smoke --until qc
```

## Validation history

RC1 passed a fresh locked installation, input-format checks, numerical workflows, repeatability tests and deferred delivery checks. The [real-data benchmark](benchmarks.md) used a single Slurm allocation with local execution. With RC2 the optional Slurm executor planned 11 numerical jobs in a dry run. A separate live smoke test submitted one synthetic import using the release Snakefile, a shared R 4.3.1 environment, Snakemake 9.13.6 and the two locked executor plugins. The job finished in seven seconds with one CPU, 4 GiB and a ten-minute limit. Matrix values, cell identifiers and the receipt passed verification. This test covers a single remote worker. A complete multi-job distributed analysis still needs validation.

[RC2 release checks](https://github.com/sinanugur/cellsnake/actions/runs/51682958451) passed the clean Linux installation, reproducible archive build, core suite from the extracted archive, documentation build and offline Docker QC example. The core suite covers input formats, joint and independent analysis, integration, Wilcoxon testing, reruns and recovery. The optional scDblFinder suite still needs verification on the release build. Treat distributed Slurm execution as experimental.
