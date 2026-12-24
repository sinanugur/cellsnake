demo_counts <- function(out) {
  # Deterministic sparse UMI counts. Both cell populations occur in both captures.
  if (!dir.create(out,recursive=TRUE,showWarnings=FALSE))
    fail("Choose a new example directory with cellsnake example -o DIR. Cannot create ",out)
  set.seed(42)
  for (sample in c("A", "B")) {
    path <- file.path(out, sample)
    if (!dir.create(path)) fail("Cannot create ",path)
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
}

pbmc_counts <- function(directory) {
  # Fetch four public 10x Genomics PBMC captures. See docs/v2/benchmarks.md for attribution.
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  out <- normalizePath(directory,mustWork=TRUE)
  sums <- c(
    D1="6c46fc939ed9d39d8cc228c29f2e6e6b0af0771a1a2c2bf1abc71e6788b122d5",
    D2="dbeb85c62cc14389c31bc7713fde032c78c6c3882f4a157caccdee8130ba1f28",
    D3="c3f45154a23810da224d884954efc229e5b26c5d88bdb6943a9d099a400ffd10",
    D4="ed8ec6a78506cf59dad57b17fad57008fd41faa70a1b37d39de853017690889f")
  samples <- data.frame(sample=names(sums),path=paste0(names(sums),".h5"),donor=names(sums))
  sheet <- file.path(out,"samples.csv")
  if (file.exists(sheet) && !identical(read.csv(sheet,colClasses="character"),samples))
    stop("Choose a directory without a different samples.csv")
  old <- options(timeout=max(600,getOption("timeout")))
  on.exit(options(old))
  fetch <- function(i) {
    dest <- file.path(out,samples$path[i])
    existing <- file.exists(dest)
    if (existing) path <- dest else {
      path <- tempfile("matrix-",out)
      on.exit(unlink(path))
      id <- sprintf("5k_Human_Donor%d_PBMC_3p_gem-x",i)
      key <- paste(id,id,sep="_")
      url <- paste0("https://cf.10xgenomics.com/samples/cell-exp/9.0.0/",key,"/",
                    key,"_count_sample_filtered_feature_bc_matrix.h5")
      if (download.file(url,path,mode="wb")!=0L) stop("Download failed for ",id)
    }
    if (!identical(digest::digest(file=path,algo="sha256"),sums[[i]]))
      stop("SHA-256 mismatch for ",dest,". Check the source before replacing any files.")
    if (!existing && (file.exists(dest) || !file.rename(path,dest))) stop("Cannot install ",dest)
    message("Verified ",dest)
  }
  for (i in seq_along(sums)) fetch(i)
  if (!file.exists(sheet)) write.csv(samples,sheet,row.names=FALSE)
  message("Sample sheet at ",sheet)
}
