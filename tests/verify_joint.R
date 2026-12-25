# Deliberately work from copied results, in a new session without the workflow cache.
suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(trailingOnly=TRUE)
path <- args[1]
stopifnot(identical(readBin(file.path(path,"seurat.rds"),"raw",2L),as.raw(c(31,139))))
obj <- readRDS(file.path(path,"seurat.rds"))
stopifnot(Project(obj)=="cellsnake",obj@misc$cellsnake$config$output$rds_compression=="gzip")
ids <- colnames(obj)
counts <- LayerData(obj, assay="RNA", layer="counts")
data <- LayerData(obj, assay="RNA", layer="data")
markers <- read.delim(file.path(path,"tables/ranked_markers.tsv"),colClasses="character")
stopifnot(validObject(obj),inherits(obj[["RNA"]],"Assay5"),inherits(counts,"dgCMatrix"),
          identical(ids, colnames(counts)), identical(ids, colnames(data)),
          identical(ids, rownames(obj[[]])),identical(ids,rownames(Embeddings(obj,"pca"))),
          identical(ids,rownames(Embeddings(obj,"umap"))),
          identical(ids,rownames(obj[["RNA_nn"]])),identical(ids,colnames(obj[["RNA_snn"]])),
          all(as.character(Idents(obj)) == as.character(obj$seurat_clusters)),
          all(obj$donor == ifelse(obj$sample=="A","001","002")),
          length(VariableFeatures(obj)) == 100L,nrow(obj)==160,ncol(obj)==120,
          all(is.finite(Embeddings(obj,"umap"))),nrow(markers)>0L,
          !any(grepl("p_val", names(markers))))
for (capture in c("A","B")) {
  root <- file.path(args[2],capture)
  original <- Matrix::readMM(file.path(root,"matrix.mtx"))
  genes <- read.delim(file.path(root,"features.tsv"),header=FALSE)[[2]]
  cells <- paste0(capture,":",readLines(file.path(root,"barcodes.tsv")))
  stopifnot(all(counts[genes,cells]==original))
}
# Independent dense calculation is limited to this tiny test fixture.
linear <- sweep(as.matrix(counts),2,colSums(counts),"/")*10000
stopifnot(max(abs(log1p(linear)-as.matrix(data))) < 1e-10)
for (group in levels(Idents(obj))) {
  inside <- as.character(Idents(obj))==group
  diff <- rowMeans(linear[,inside,drop=FALSE]>0)-rowMeans(linear[,!inside,drop=FALSE]>0)
  fc <- log2((rowMeans(linear[,inside,drop=FALSE])+1)/(rowMeans(linear[,!inside,drop=FALSE])+1))
  keep <- fc >= .25 & diff > 0 & rowMeans(linear[,inside,drop=FALSE]>0)>=.1
  rows <- markers[markers$cluster==group,,drop=FALSE]
  stopifnot(setequal(rownames(counts)[keep],rows$feature),
            all(abs(fc[rows$feature]-as.numeric(rows$log2_fc))<1e-10),
            all(abs(diff[rows$feature]-as.numeric(rows$delta_pct))<1e-10),
            identical(as.integer(rows$rank),seq_len(nrow(rows))))
}
cat("Verified exported Seurat object and",nrow(markers),"marker rows across",nlevels(Idents(obj)),"clusters\n")
