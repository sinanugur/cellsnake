# Construct equivalent v3 HDF5 and Seurat v5 counts from S1 without external data.
suppressPackageStartupMessages(library(SeuratObject))
args <- commandArgs(trailingOnly = TRUE)
matrix <- as(Matrix::readMM(file.path(args[1], "matrix.mtx")), "CsparseMatrix")
features <- read.delim(file.path(args[1], "features.tsv"), header = FALSE)
rownames(matrix) <- features$V2
colnames(matrix) <- LETTERS[1:4]
object <- CreateSeuratObject(matrix)
saveRDS(object, file.path(args[2], "RDS.rds"))

file <- hdf5r::H5File$new(file.path(args[2], "HDF.h5"), mode = "w")
m <- file$create_group("matrix")
m[["indices"]] <- matrix@i
m[["indptr"]] <- matrix@p
m[["shape"]] <- dim(matrix)
m[["data"]] <- matrix@x
m[["barcodes"]] <- colnames(matrix)
f <- m$create_group("features")
f[["name"]] <- features$V2
f[["id"]] <- features$V1
f[["feature_type"]] <- features$V3
file$close_all()
