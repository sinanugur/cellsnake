# cellsnake 2.1.0.dev0

- Find suggested next steps in the HTML report, including genes to plot, labels to review and previews of additional analyses.
- Explore final cell type labels on UMAP, switch between sample percentages and counts, and compare mean sample percentages by condition in the offline HTML report.
- Review sparse marker evidence and possible mixed clusters, run marker-only annotation offline and use `cellsnake annotate` to correct labels without rerunning the workflow.
- Predict broad cell types with SingleR at the primary clustering resolution. Review assignments in the offline report, annotation TSV and Seurat metadata.
- Fetch pinned celldex data on demand. Prepare offline machines with `cellsnake refs download`, inspect the cache with `cellsnake doctor` and verify files with `cellsnake refs verify`.
- Include SingleR in the Linux x86-64 runtime. The R 4.3 ARM64 lock still provides the core workflow.

# cellsnake 2.0.0

cellsnake 2.0 takes filtered single-cell RNA counts to per-sample QC, joint Seurat v5 analysis, marker tables, offline reports and portable Seurat objects. Start a new project for 0.x data.

- Restore the Python command-line interface and package the R workflow, profiles and defaults in a PyPI wheel. Bioconda manages the complete runtime. Count matrices and Seurat objects stay in R.
- Start with `cellsnake run data/ -o study`. Resume with `cellsnake run -o study` or use a new name to compare settings.
- Choose a clustering resolution with `--resolution auto`. cellsnake scores subsamples of the cached graph in R and reports stability for each candidate and cluster. The default stays at 0.8.
- Follow progress and see result paths in the terminal. Use `--verbose` for scheduler details and `--dry-run` to preview cache reuse.
- Use `cellsnake example` for a small offline dataset or `cellsnake example pbmc` for the four-donor tutorial. Find sample sheets and settings under `examples/`.
- Plan for a one-time refresh from preprocessing onward when upgrading a release candidate project to the lowercase Seurat project name. Preview the work with `--dry-run`.

# cellsnake 2.0.0rc2

- Configure gzip or uncompressed Seurat exports per analysis with `--rds-compression`. Gzip remains the default. Changing compression reuses numerical checkpoints.
- Announce the Wilcoxon backend and flag the potential cost of base R testing.
- Reject malformed cache receipts during reuse and protect partial entries during cleanup.
- Add an offline regression suite, CI checks for the archive and container, and a checksum-verified download helper for four 10x PBMC datasets.
- Refresh analyses made with RC1 using `cellsnake run` before deferred delivery. The output settings and Wilcoxon worker changed. Existing compatible numerical results remain reusable.

# cellsnake 2.0.0rc1

- The R CLI and Snakemake workflow replace the 0.x Python package and external workflow checkout.
- Named analyses share per-capture QC, numerical checkpoints and optional doublet predictions.
- Seurat v5 supports joint, independent, RPCA and CCA analyses with multiple resolutions.
- Descriptive markers are the default. Wilcoxon testing and scDblFinder are opt-in.
- Reports, gene plots and portable Seurat objects can be created from saved checkpoints.
- The Linux x86-64 distribution includes an explicit core lock, local and Slurm profiles, installation tooling and offline tests.

Start a new project from your original cell-called counts. Keep the 0.x project and software together for historical reproduction. The new CLI does not read legacy analysis directories or reuse their checkpoints.
