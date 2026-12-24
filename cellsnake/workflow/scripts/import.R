import <- function(inputs, spec, dest) {
  suppressPackageStartupMessages(library(Matrix))
  files <- inputs
  read_tsv <- function(file) {
    read.delim(file, header = FALSE, quote = "", comment.char = "", colClasses = "character",
               na.strings = character(), check.names = FALSE)
  }
  
  if (spec$kind == "mtx") {
    mat <- readMM(files[1])
    features <- read_tsv(files[2])
    barcodes <- read_tsv(files[3])[[1]]
    if (nrow(features) != nrow(mat) || length(barcodes) != ncol(mat)) {
      stop("Matrix dimensions disagree with features or barcodes")
    }
    keep <- if (ncol(features) >= 3) features[[3]] == "Gene Expression" else rep(TRUE, nrow(mat))
    ids <- features[[1]][keep]
    symbols <- features[[min(ncol(features), 2)]][keep]
    mat <- mat[keep, , drop = FALSE]
    colnames(mat) <- barcodes
  } else if (spec$kind == "h5") {
    # Read 10x v3 CSC arrays directly, retaining both stable IDs and symbols.
    h5 <- hdf5r::H5File$new(files[1], mode = "r")
    if (!h5$exists("matrix/features")) stop("Expected a 10x v3 HDF5 matrix")
    x <- h5[["matrix"]]
    mat <- sparseMatrix(i = x[["indices"]][], p = x[["indptr"]][], x = x[["data"]][],
                        dims = x[["shape"]][], index1 = FALSE)
    colnames(mat) <- x[["barcodes"]][]
    f <- x[["features"]]
    keep <- if (f$exists("feature_type")) f[["feature_type"]][] == "Gene Expression" else rep(TRUE, nrow(mat))
    ids <- f[["id"]][][keep]
    symbols <- f[["name"]][][keep]
    mat <- mat[keep, , drop = FALSE]
    h5$close_all()
  } else {
    suppressPackageStartupMessages(library(SeuratObject))
    obj <- readRDS(files[1])
    if (!inherits(obj, "Seurat") || !"RNA" %in% Assays(obj)) stop("Expected a Seurat object with RNA")
    assay <- obj[["RNA"]]
    layers <- grep("^counts($|[.])", Layers(assay), value = TRUE)
    if (!length(layers)) stop("Seurat RDS must contain RNA counts")
    if (length(layers) > 1) assay <- JoinLayers(assay, layers = "counts", new = "counts")
    mat <- LayerData(assay, layer = if (length(layers) > 1) "counts" else layers[1])
    ids <- symbols <- rownames(mat)
  }
  if (!nrow(mat) || !ncol(mat) || is.null(colnames(mat))) stop("Missing RNA features or cells")
  check_ids <- function(v) {
    if (!length(v) || anyNA(v) || any(!nzchar(v)) || anyDuplicated(v) || any(grepl("[\t\r\n]", v))) {
      stop("Missing, invalid or duplicate feature IDs or barcodes")
    }
  }
  check_ids(ids)
  check_ids(colnames(mat))
  mat <- drop0(as(mat, "CsparseMatrix"))
  if (!inherits(mat, "dgCMatrix") || any(!is.finite(mat@x)) ||
      any(mat@x < 0) || any(mat@x != floor(mat@x))) stop("Expected nonnegative integer RNA counts")
  rownames(mat) <- ids
  barcodes <- colnames(mat)
  colnames(mat) <- paste0(spec$sample, ":", barcodes)
  metadata <- if (spec$kind == "rds") obj[[]][barcodes, , drop = FALSE] else NULL
  saveRDS(list(counts = mat, symbols = symbols, barcodes = barcodes, metadata = metadata),
          file = file.path(dest,"counts.rds"), compress = FALSE)
}
