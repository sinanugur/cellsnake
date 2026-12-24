# CellSnake 2.0.0rc2

- Configure gzip or uncompressed Seurat exports per analysis with `--rds-compression`. Gzip remains the default. Changing compression reuses numerical checkpoints.
- Announce the Wilcoxon backend and flag the potential cost of base R testing.
- Reject malformed cache receipts during reuse and protect partial entries during cleanup.
- Add an offline regression suite, CI checks for the archive and container, and a checksum-verified download helper for four 10x PBMC datasets.
- Refresh analyses made with RC1 using `cellsnake run` before deferred delivery. The output settings and Wilcoxon worker changed. Existing compatible numerical results remain reusable.

# CellSnake 2.0.0rc1

- The R CLI and Snakemake workflow replace the 0.x Python package and external workflow checkout.
- Named analyses share per-capture QC, numerical checkpoints and optional doublet predictions.
- Seurat v5 supports joint, independent, RPCA and CCA analyses with multiple resolutions.
- Descriptive markers are the default. Wilcoxon testing and scDblFinder are opt-in.
- Reports, gene plots and portable Seurat objects can be created from saved checkpoints.
- The Linux x86-64 distribution includes an explicit core lock, local and Slurm profiles, installation tooling and offline tests.

Start a new project from your original cell-called counts. Keep the 0.x project and software together for historical reproduction. The new CLI does not read legacy analysis directories or reuse their checkpoints.
