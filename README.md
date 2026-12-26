<p align="center">
  <img src="docs/_static/cellsnake-logo-blue-small.png" alt="cellsnake" width="400">
</p>

[![Release](https://img.shields.io/github/v/release/sinanugur/cellsnake?include_prereleases&sort=date)](https://github.com/sinanugur/cellsnake/releases)
[![CI](https://github.com/sinanugur/cellsnake/actions/workflows/release-checks.yml/badge.svg)](https://github.com/sinanugur/cellsnake/actions/workflows/release-checks.yml)
[![Documentation](https://img.shields.io/badge/docs-2.0-blue)](docs/v2/tutorial.md)
[![PyPI](https://img.shields.io/pypi/v/cellsnake)](https://pypi.org/project/cellsnake/)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/cellsnake?label=Bioconda%20downloads)](https://anaconda.org/bioconda/cellsnake)
[![Docker pulls](https://img.shields.io/docker/pulls/sinanugur/cellsnake)](https://hub.docker.com/r/sinanugur/cellsnake)

Analyze single-cell RNA sequencing data with one command. cellsnake checks each sample separately, clusters cells together with Seurat v5, and produces an offline report, marker tables and a Seurat object.

## Installation

**Bioconda** installs cellsnake, R, Seurat v5 and Snakemake together on Linux x86-64.

```bash
conda create -n cellsnake -c conda-forge -c bioconda cellsnake=2.0.0
conda activate cellsnake
```

**PyPI** is for environments that already have Seurat v5, its [R dependencies](docs/v2/release.md) and Snakemake 9.

```bash
python -m pip install cellsnake==2.0.0
```

These commands require version 2.0.0 on the selected channel. For a pre-release build, use the [wheel instructions](docs/v2/release.md#install-a-release-wheel).

### Try the demo with Docker

The [Docker image](https://hub.docker.com/r/sinanugur/cellsnake) includes cellsnake and its dependencies for Linux AMD64 and ARM64. On Windows, use Docker Desktop in Linux container mode. Run these commands in the same terminal.

```bash
mkdir cellsnake-test
cd cellsnake-test
docker run --rm -v "${PWD}:/work" -w /work sinanugur/cellsnake:latest cellsnake example
docker run --rm -v "${PWD}:/work" -w /work sinanugur/cellsnake:latest cellsnake run demo-input -o study
```

Both containers share the local `cellsnake-test` folder through `/work`, so `demo-input/` and `study/` survive `--rm`. Open `study/results/index.html` in your browser. See the [Docker guide](docs/v2/release.md#docker) for permissions, interactive use and local builds.

## Quick start

Put one filtered Cell Ranger output per sample in `data/`, for example `data/donor1/` and `data/donor2/`. A single sample works too.

```bash
cellsnake run data/ -o study
```

Open `study/results/index.html` to review QC, clusters and markers. Load `study/results/default/seurat.rds` in R to continue your analysis.

To practice offline, run `cellsnake example` and use `demo-input/` in place of `data/`.

Resume with `cellsnake run -o study`. For multiple samples, try RPCA integration under a new name to keep the original results.

```bash
cellsnake run -o study --name integrated --integrate rpca
```

## Options

| Add to `cellsnake run` | What it does |
| --- | --- |
| `--until qc` | Stop after quality control. |
| `--species mouse` | Use mouse gene patterns. The default is human. |
| `--independent` | Analyze samples separately. |
| `--resolution auto` | Choose a resolution by cluster stability, or set a number. The default is 0.8. |
| `--markers wilcox` | Run Wilcoxon tests for cluster markers. |
| `--cores 4` | Use up to four CPU cores. |

[All options](docs/v2/cli.md) · [Input formats](docs/v2/inputs.md) · [Four-donor PBMC example](docs/v2/pbmc.md)

## Citation

If you use cellsnake in your research, please cite the paper and report the software version you used.

Umu SU, Rapp Vander-Elst K, Karlsen VT, Chouliara M, Bækkevold ES, Jahnsen FL, Domanska D (2023). [Cellsnake: a user-friendly tool for single-cell RNA sequencing analysis](https://doi.org/10.1093/gigascience/giad091). *GigaScience*, 12, giad091.
