# cellsnake 2.1.0.dev0

cellsnake uses Python for the command line, Snakemake for scheduling and R for all analysis. The package includes the workflow, configuration defaults and execution profiles. Python passes command options to R. It never loads count matrices or converts Seurat objects to AnnData.

This page covers the development branch. The public installation commands below target 2.0.0. See [cluster annotation](annotation.md) for the new 2.1 workflow and reference setup.

## Bioconda

For a new installation on Linux x86-64, use [Bioconda](https://anaconda.org/bioconda/cellsnake) to install the complete environment. The version pin prevents installing an older 0.x release. If your channel has yet to publish 2.0.0, follow the wheel instructions below.

```bash
conda create -n cellsnake -c conda-forge -c bioconda cellsnake=2.0.0
conda activate cellsnake
cellsnake doctor
```

When you see **Core ready**, continue to the [quickstart](tutorial.md). Use a fresh environment and [migrate existing projects](migration.md) when upgrading from 0.x.

## PyPI

The [Python package](https://pypi.org/project/cellsnake/) includes the CLI and analysis scripts. Use the following command once 2.0.0 is available on PyPI.

```bash
python -m pip install cellsnake==2.0.0
cellsnake doctor
```

The CLI uses only the Python standard library. Help and version checks work without R. Analysis needs `Rscript` and Snakemake 9 on PATH. If Snakemake is missing, use `python -m pip install 'cellsnake[snakemake]==2.0.0'` with Python 3.11 or newer. Pip cannot supply R packages.

The tested core includes R 4.3, Seurat 5, SeuratObject 5, Matrix, jsonlite, yaml, digest, filelock, hdf5r, uwot, RcppAnnoy and irlba. Check versions with `cellsnake doctor --verbose`.

## Install a release wheel

Download the wheel from a [release](https://github.com/sinanugur/cellsnake/releases) or the `cellsnake-package` artifact of a [CI run](https://github.com/sinanugur/cellsnake/actions/workflows/release-checks.yml). In a prepared environment, run the following from the download directory. No source checkout is required.

```bash
sha256sum -c cellsnake-2.0.0-py3-none-any.whl.sha256
python -m pip install cellsnake-2.0.0-py3-none-any.whl
cellsnake doctor
```

For a fresh, reproducible Linux installation, extract the matching source distribution beside the wheel. Its explicit lock includes Python, R and Snakemake. Use a recent pip (22.3 or newer) from your existing Python installation to install the wheel into the locked environment without changing its dependencies.

```bash
tar -xzf cellsnake-2.0.0.tar.gz
conda create -p "$PWD/cellsnake-env" --file cellsnake-2.0.0/locks/linux-64.txt
python -m pip --python "$PWD/cellsnake-env/bin/python" install --no-index --no-deps cellsnake-2.0.0-py3-none-any.whl
conda activate "$PWD/cellsnake-env"
cellsnake doctor
```

## Optional R packages

Use a separate, active micromamba environment with cellsnake installed as described above. Solving optional dependencies may change the pinned versions. Check the environment again before analysis.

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

For separate jobs per stage, install the [Snakemake Slurm executor](https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/slurm.html) and its jobstep helper into a copy of the locked environment. Start in the extracted source directory with the wheel one directory above it. The add-on lock targets the exact core lock.

```bash
micromamba create -y -p "$PWD/cellsnake-slurm" -f locks/linux-64.txt
micromamba install -y -p "$PWD/cellsnake-slurm" -f locks/slurm-addon-linux-64.txt
python -m pip --python "$PWD/cellsnake-slurm/bin/python" install --no-index --no-deps ../cellsnake-2.0.0-py3-none-any.whl
micromamba activate "$PWD/cellsnake-slurm"
cp -R cellsnake/profiles/slurm site-profile
cellsnake run examples/metadata.csv -o slurm-smoke --profile site-profile --jobs 2 --until qc --dry-run
```

Set the site account, partition and resource limits in `site-profile/config.yaml`. The supplied Slurm profile starts with two concurrent jobs, one CPU, 8192 MiB and 60 minutes per job. These are editable starting values. Make the installation, inputs, project and environment visible at identical paths on every worker. The controller performs publication locally, so run it on a host suitable for loading Seurat objects. Use `--profile slurm` for the packaged defaults when your site supplies accounting settings. A cellsnake dry run previews cache misses without submitting. Removing `--dry-run` enables real execution. Execution controls do not alter analytical cache keys. Only use trusted [Snakemake profiles](https://snakemake.readthedocs.io/en/stable/executing/cli.html).

## Docker

Docker selects the matching Linux AMD64 or ARM64 image from [Docker Hub](https://hub.docker.com/r/sinanugur/cellsnake/tags). On Windows, use [Docker Desktop with WSL 2](https://docs.docker.com/desktop/features/wsl/) in Linux container mode. The demo commands work in Bash, Zsh and PowerShell.

### Keep the demo data and results

Each `docker run` starts a new container. By default, `cellsnake example` creates `/tmp/demo-input` inside that container, and `--rm` removes it when the command finishes. Use the same writable [bind mount](https://docs.docker.com/engine/storage/bind-mounts/) for both commands so the analysis can read the generated data.

```bash
mkdir cellsnake-test
cd cellsnake-test
docker run --rm -v "${PWD}:/work" -w /work sinanugur/cellsnake:latest cellsnake example
docker run --rm -v "${PWD}:/work" -w /work sinanugur/cellsnake:latest cellsnake run demo-input -o study
```

The option `-v "${PWD}:/work"` shares your current folder with the container. The option `-w /work` makes that folder the working directory. After the first run, look for `demo-input/A/` and `demo-input/B/` on your computer. After the second run, open `study/results/index.html` in a browser or load `study/results/default/seurat.rds` in R.

If `demo-input/` already exists, skip generation and reuse it. On Linux, if the container cannot write to the folder, add `--user "$(id -u):$(id -g)" -e HOME=/tmp` after `docker run` in both commands.

### Run interactively

From the same `cellsnake-test` folder, start a shell with the same mount.

```bash
docker run --rm -it -v "${PWD}:/work" -w /work sinanugur/cellsnake:latest bash
```

Inside the container, check the environment, generate the demo only if needed, and run the analysis. The files in `/work` stay on your computer after you exit.

```bash
cellsnake doctor
if [ ! -d demo-input ]; then cellsnake example; fi
cellsnake run demo-input -o study
exit
```

### Build from source

From the repository root, build for the Docker engine's architecture. The Dockerfile selects `locks/linux-64.txt` for Linux AMD64 (Intel or AMD) and `locks/linux-aarch64.txt` for Linux ARM64 (including Apple silicon with Docker Desktop). Each build runs `cellsnake doctor`.

```bash
docker build -t cellsnake:2.0.0 .
docker run --rm --network none cellsnake:2.0.0 cellsnake doctor
```

The [micromamba base image](https://micromamba-docker.readthedocs.io/en/latest/quick_start.html) activates the environment at startup. This example mounts the source read-only and writes disposable results inside the container. To keep results, mount a writable output directory and point `-o` there.

```bash
docker run --rm --network none -v "${PWD}:/work:ro" -w /work cellsnake:2.0.0 cellsnake run examples/metadata.csv -o /tmp/smoke --until qc
```

To build for a specific machine, add `--platform linux/amd64` or `--platform linux/arm64` to `docker build`. For releases published with the Docker workflow, pull the version tag from [Docker Hub](https://hub.docker.com/r/sinanugur/cellsnake/tags) without the leading `v`. Docker selects the matching architecture from the [multi-platform image](https://docs.docker.com/build/building/multi-platform/). The `latest` tag tracks the current stable release.

## Validation history

RC1 passed a fresh locked installation, input-format checks, numerical workflows, repeatability tests and deferred delivery checks. The [real-data benchmark](benchmarks.md) used a single Slurm allocation with local execution. With RC2 the optional Slurm executor planned 11 numerical jobs in a dry run. A separate live smoke test submitted one synthetic import using the release Snakefile, a shared R 4.3.1 environment, Snakemake 9.13.6 and the two locked executor plugins. The job finished in seven seconds with one CPU, 4 GiB and a ten-minute limit. Matrix values, cell identifiers and the receipt passed verification. This test covers a single remote worker. A complete multi-job distributed analysis still needs validation.

The [2.0 branch checks](https://github.com/sinanugur/cellsnake/actions/runs/51700750085) passed the installed wheel example, reproducible builds, documentation and offline Docker QC example. The core suite ran from the extracted source distribution and covered input formats, joint and independent analysis, integration, [automatic resolution selection](integration.md#select-a-resolution-automatically), Wilcoxon testing, reruns and recovery. The optional scDblFinder suite passed in a separate environment. Distributed Slurm execution remains experimental.
