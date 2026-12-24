# Inputs and sample sheets

Start with **cell-called, unnormalized RNA counts**. Each sample represents one physical capture. A donor sequenced in two separate captures needs two sample names. Put the shared donor ID in metadata. CellSnake does not call cells from raw droplets or demultiplex donors.

## Choose an input

| Input | What CellSnake reads |
|---|---|
| Filtered Cell Ranger directory | A filtered matrix in the directory or its `outs/` subdirectory. A standard filtered HDF5 file takes priority over the corresponding directory. |
| Matrix Market directory | `matrix.mtx`, `features.tsv` or `genes.tsv`, and `barcodes.tsv`. Each can be gzipped. Keep just one version of each file. |
| 10x v3 HDF5 | An `.h5` file with the `matrix/features` layout. Multimodal matrices contribute the Gene Expression rows. |
| Seurat RDS | A trusted Seurat object with an RNA assay and counts. RNA row names become feature IDs. Extra cell metadata uses the `source.` prefix. |
| Parent directory | One supported bundle per immediate child. CellSnake uses directory names or file stems as sample names. |
| CSV sheet | Explicit sample names, paths, study metadata and optional QC overrides. |

Count values must be finite, nonnegative integers. Supply stable feature IDs shared across captures. For example, avoid combining an RDS keyed by gene symbols with an HDF5 keyed by Ensembl IDs. A repeated ID with conflicting symbols across captures stops preprocessing. Barcodes must be unique within a capture. CellSnake prefixes them with the sample name, so `D1:AAAC` and `D2:AAAC` remain distinct.

## Write a sample sheet

Save this as `samples.csv` next to the `matrices/` directory. Replace the example paths with your own. A column such as `donor` is metadata unless you explicitly use it as an integration group.

```text
sample,path,donor,condition,qc_max_mito
A1,matrices/A1,001,control,
A2,matrices/A2,001,control,15
B1,matrices/B1.h5,002,treated,
B2,matrices/B2.h5,002,treated,
```

- `sample` and `path` are required. Resolve relative paths from the **CSV directory**. CellSnake remembers the supplied sheet and reads it again on reruns. Edit that file to add samples.
- Use a unique sample name and a distinct input matrix per row. Start names with a letter or digit. The remaining characters can include letters, digits, underscores, periods and hyphens.
- Extra columns stay as character strings, preserving IDs like `001`. Avoid generated fields such as `barcode`, `cell_id`, `qc_pass` and `seurat_clusters`.
- The allowed overrides are `qc_min_features`, `qc_max_features`, `qc_min_counts`, `qc_max_counts` and `qc_max_mito`. Blanks inherit the analysis settings. Here A2 has a 15% mitochondrial upper bound when filtering is enabled. Review whether that limit is appropriate for the tissue.

```bash
cellsnake run samples.csv -o study --until qc --dry-run
cellsnake run samples.csv -o study --until qc
```

The dry run checks paths and plans work. Inspect the real run's `study/results/qc/summary.tsv` for retention and warnings. To compare two QC settings from the source directory, try the bundled eight-barcode example. These matrices are only suitable for QC.

```bash
cellsnake run examples/metadata.csv -c examples/config.yaml -o small --all-analyses --until qc
```

## Discover captures automatically

For a project that grows as new captures arrive, use a dedicated parent directory. Keep project output outside it.

```bash
cellsnake init matrices/ -o growing-study --full
cellsnake run -o growing-study --until qc
```

CellSnake writes `growing-study/samples.csv` and remembers the discovery directory. After adding another capture to `matrices/`, preview `cellsnake run -o growing-study --until qc --dry-run`. A successful run appends new rows. Existing sample paths must still match. Add any missing metadata before integrating by donor or batch.

See [the scientific workflow](workflow.md) for filtering and [reruns](reruns.md) for the work triggered by adding a capture.
