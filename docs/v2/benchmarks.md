# Performance and memory

## Four-donor PBMC workload

The four filtered 10x Genomics Chromium GEM-X 3′ v4 matrices contained 22,203 barcodes across 38,606 features. The dataset pages list 22,190 cells in total. We used all matrix columns. Default per-capture QC retained 20,152 cells (90.8%). The public datasets are provided by 10x Genomics under CC BY 4.0. See [donor 1](https://www.10xgenomics.com/datasets/5k_Human_Donor1_PBMC_3p_gem-x), [donor 2](https://www.10xgenomics.com/datasets/5k_Human_Donor2_PBMC_3p_gem-x), [donor 3](https://www.10xgenomics.com/datasets/5k_Human_Donor3_PBMC_3p_gem-x) and [donor 4](https://www.10xgenomics.com/datasets/5k_Human_Donor4_PBMC_3p_gem-x).

Use the [four-donor tutorial](pbmc.md) to download the same inputs, review QC and compare UMAPs. The timings below start after download and exclude scheduler queue time.

These measurements used **2.0.0rc1** and its default gzip export. They establish a reference for 2.0. No speedup is assumed for the new uncompressed mode. Snakemake ran locally inside one Slurm allocation with eight CPUs and 64 GiB, with one BLAS thread per worker. Each repetition used separate projects for one donor, two growing to four donors and four donors from scratch. Filesystem caches remained enabled. The table shows medians of three completed repetitions each. Timings include command startup and publication. Peak memory sums worker and controller RSS samples taken about once per second. Shared pages may count twice and brief spikes may be missed.

| Scenario | Seconds | Peak GiB |
|---|---:|---:|
| One donor, cold | 85.5 | 2.16 |
| Two donors, cold | 129.1 | 3.61 |
| Four donors, cold | 206.5 | 5.98 |
| Unchanged rerun | 1.21 | 0.26 |
| Append donor 3 | 163.1 | 4.22 |
| Append donor 4 | 205.3 | 5.97 |
| Four more resolutions | 108.1 | 3.33 |
| Promote cached resolution 1.2 | 115.6 | 4.02 |
| Publish from cache without RDS | 14.8 | 2.55 |
| Deferred RDS export | 91.9 | 2.90 |
| Independent samples | 153.4 | 7.15 |
| RPCA | 201.1 | 5.40 |
| CCA | 227.1 | 4.59 |
| scDblFinder, flag only | 148.3 | 8.32 |
| Wilcoxon with Presto | 300.4 | 6.95 |

Options reuse the populated four-donor project. Adding a donor retained earlier per-sample work and recomputed the joint population. All 24 cell metadata and marker tables matched across the three repetitions. A separate R process reopened and validated the first default Seurat object. These checks measure reproducibility on one machine and dataset. Review biological interpretation separately.

Download the {download}`scenario measurements (TSV) <examples/pbmc-scenarios.tsv>` and {download}`stage measurements (TSV) <examples/pbmc-stages.tsv>` from this benchmark. In the scenario table, `lo` and `hi` are minimum and maximum elapsed seconds. `tree_gib` is the median of the sampled process-tree peaks, and `max_tree_gib` is their maximum. Cache and output sizes include earlier analyses in the same project. The interrupted base R Wilcoxon attempt is excluded from these completed measurements.

### Where time went

For the default four-donor run, Snakemake occupied 113.3 seconds of the 206.5-second median. A further 91.2 seconds elapsed during publication and bookkeeping. The stages below can overlap, so adding their durations overstates elapsed time. Peak memory here is the largest **individual worker** per stage, summarized over the three runs.

| Default stage | Active seconds | Worker peak (GiB) |
|---|---:|---:|
| Import four captures concurrently | 8.3 | 1.02 |
| Joint preprocessing and PCA | 60.6 | 5.66 |
| Neighbors | 9.8 | 0.55 |
| UMAP | 24.9 | 0.53 |
| Clustering | 8.0 | 0.45 |
| Descriptive markers | 21.6 | 3.76 |

### Resource guidance

- The cold joint run averaged 1.26 CPUs. Joint preprocessing took 60.6 seconds and a single worker reached 5.66 GiB. Parallel sample work raises aggregate memory use. Slurm recorded a 10.8 GiB peak across the entire job. For a similar four-donor test, start with 4–8 CPUs and 16 GiB, monitor usage and adapt to the data. This is a sizing suggestion. The measured allocation was 64 GiB.
- The cold cache took 2.69 GiB and results took 0.41 GiB including a 405 MiB RDS. Reserve additional space for named variants, staged replacements, history and uncompressed exports.
- The paired publication timings suggest about 77 seconds for adding a gzip RDS. They include serialization and writes. Use `--no-export` for exploration and `cellsnake export` when ready.
- Descriptive ranking took 21.6 seconds for the worker alone. Wilcoxon with Presto took 206.4 seconds for that worker. A separate base R Wilcoxon attempt timed out after 1,200 seconds during testing, reaching 9.15 GiB. It was excluded from medians and further repetitions. Use optional Presto for larger Wilcoxon workloads.

## Synthetic fixture

These measurements show the fixed costs of a small workflow and the work reused on subsequent commands. They do not predict throughput or memory for large experiments.

### Method

Three fresh projects used the deterministic `cellsnake example` generator with seed 42. Each had 120 cells in two captures and 160 genes with 12,559 nonzero counts across 19,200 entries. The run used no biological filtering, 100 variable features, 20 PCs, ten dimensions and resolution 0.5. Each project had its own new cache. OS caches were left in place.

Timings preceded the final fix for spaces in the installation path. That fix changes the worker file digest, so existing worker caches are rebuilt once. The Linux x86-64 host used AMD EPYC 7702 CPUs and local XFS scratch. The local Snakemake profile had two cores and one numerical thread per job. The explicit lock supplied R 4.3.1, Seurat 5.1.0, Matrix 1.6.5 and Snakemake 9.13.6. Wilcoxon used R's stats backend. The 324-package environment occupied about 1.58 GiB of allocated disk space excluding the package cache. R printed build-version warnings for packages built under R 4.3.3.

GNU time measured the entire command, including startup, hashing and publication. Peak RSS is the median largest process high-water mark in MiB. Simultaneous workers can consume more memory in total. Jobs count numerical stage invocations from the saved schedule. No scheduler queue was involved.

| Scenario | Median seconds | Range | Peak RSS MiB | Jobs |
|---|---:|---:|---:|---:|
| Cold joint analysis | 23.81 | 23.74–23.83 | 414.5 | 11 |
| Unchanged rerun | 1.05 | 1.03–1.07 | 69.6 | 0 |
| New resolution 1.1 | 13.52 | 13.51–13.54 | 406.9 | 2 |
| Switch to Wilcoxon | 10.38 | 10.35–10.60 | 407.2 | 1 |
| Copy without export | 4.98 | 4.96–4.99 | 408.7 | 0 |
| Deferred export | 4.99 | 4.98–4.99 | 405.7 | 0 |
| Publish three matching names together | 5.52 | 5.52–5.57 | 409.1 | 0 |
| Publish three matching names separately | 15.05 | 14.99–15.09 | 408.9 | 0 |
| Add a third capture, QC only | 4.85 | 4.80–4.90 | 200.7 | 3 |

The three-name comparison used different names for the two strategies, identical saved settings and a warm numerical cache. The combined command ran first. Each separate total sums three commands within one replicate. Adding a sample copied capture A under a new identifier to isolate scheduling behavior. The median cold cache was 812,586 bytes and the median published results directory was 413,331 bytes. The raw file `tests/benchmarks/linux-64.csv` includes per-stage counts, disk use and GNU time block counters. Filesystem cache hits can yield zero physical input blocks.

All three cold runs agreed on ordered cell identifiers, cluster identities, marker rows and UMAP coordinates within tolerance 1e-8. This small fixture ran locally without a matched 0.x experiment. No speedup over the legacy release is claimed.

### Reproduce the fixture

Use the tested core environment from the extracted archive. Each scenario requires its predecessors. Use a fresh scratch directory on a suitable compute allocation.

```bash
for replicate in 1 2 3; do
  for scenario in cold rerun resolution wilcox defer export combined separate1 separate2 separate3 add_sample; do
    Rscript --vanilla tests/benchmarks/run.R scratch "$replicate" "$scenario" || exit 1
  done
done
Rscript --vanilla tests/benchmarks/summarize.R scratch measurements.csv
Rscript --vanilla tests/release.R scratch
```

## Marker validation in 2.1 development

We checked the [annotation workflow](annotation.md) on the saved four-donor baseline, using the original sparse counts for 47 panel genes in all 20,152 retained cells. The same 27 clusters and saved SingleR predictions were used throughout.

| Reference | Supported | Possible mixture | Conflicting | Untested |
|---|---:|---:|---:|---:|
| Monaco | 23 | 3 | 1 | 0 |
| Blueprint/ENCODE | 21 | 3 | 2 | 1 |
| HPCA | 20 | 3 | 1 | 3 |

The panel flagged clusters 19 and 24 for T and NK cell signals. In cluster 26, 15 of 24 cells supported progenitors and seven supported platelets. The panel computes these flags directly from counts, so changing the reference does not independently confirm them. Conflicts include CD4 versus CD8 disagreements. The results measure agreement with an exploratory blood panel. There are no independent ground-truth labels.

With the panel counts in memory, median validation time ranged from 68 to 77 ms per reference over five warm calls on one CPU thread. These timings exclude reading the full matrix, running SingleR, drawing plots and exporting the Seurat object.
