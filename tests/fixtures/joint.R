# Deterministic sparse UMI counts. Both cell populations occur in both captures.
args <- commandArgs(trailingOnly = TRUE)
set.seed(42)
for (sample in c("A", "B")) {
  path <- file.path(args[1], sample)
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  n <- 60L
  genes <- paste0("Gene", 1:160)
  genes[1:3] <- c("MT-A", "RPS2", "HBA1")
  counts <- matrix(rpois(length(genes) * n, lambda = runif(length(genes), .1, 2)), ncol = n)
  counts[4:20, 1:30] <- counts[4:20, 1:30] + 8L
  counts[21:37, 31:60] <- counts[21:37, 31:60] + 8L
  if (sample == "B") counts[38:41, ] <- counts[38:41, ] + 3L
  order <- if (sample == "B") rev(seq_along(genes)) else seq_along(genes)
  Matrix::writeMM(Matrix::Matrix(counts[order, ], sparse = TRUE), file.path(path, "matrix.mtx"))
  writeLines(paste(paste0("ID", order), genes[order], "Gene Expression", sep = "\t"),
             file.path(path, "features.tsv"))
  writeLines(paste0("bc", 1:n), file.path(path, "barcodes.tsv"))
}
