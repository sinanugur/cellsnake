suppressPackageStartupMessages(library(SeuratObject))
root <- commandArgs(trailingOnly=TRUE)[1]
flag <- readRDS(file.path(root,"flagged/seurat.rds"))
removed <- readRDS(file.path(root,"removed/seurat.rds"))
stopifnot(validObject(flag),validObject(removed),ncol(flag)==132L,
          identical(colnames(removed),colnames(flag)[flag$doublet_class=="singlet"]),
          all(removed$doublet_class=="singlet"), all(is.finite(flag$doublet_score)))
for (sample in c("A","B")) {
  file <- file.path("qc",sample,"cells.tsv.gz")
  x <- read.delim(file.path(root,"flagged",file))
  y <- read.delim(file.path(root,"removed",file))
  ok <- x$qc_pass
  stopifnot(identical(x$cell_id,y$cell_id),identical(x$doublet_score,y$doublet_score),
            sum(ok)==66L,is.na(x$doublet_class[!ok]),all(y$qc_pass==(x$doublet_class %in% "singlet")),
            identical(x$doublet_class[ok],unname(flag$doublet_class[match(x$cell_id[ok],colnames(flag))])),
            all(y$qc_reason[y$doublet_class %in% "doublet"]=="doublet"))
}
cat(ncol(flag)-ncol(removed),"predicted doublets removed across two captures\n")
