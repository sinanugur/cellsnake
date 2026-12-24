# Add mixed profiles and a zero-count barcode to each synthetic capture.
args <- commandArgs(TRUE)
source("cellsnake/R/examples.R")
demo_counts(args[1])
for (sample in c("A","B")) {
  path <- file.path(args[1],sample)
  file <- file.path(path,"matrix.mtx")
  x <- Matrix::readMM(file)
  mixed <- x[,1:6] + x[,31:36]
  Matrix::writeMM(cbind(x,mixed,x[,1,drop=FALSE]*0),file)
  writeLines(c(paste0("bc",1:60),paste0("mix",1:6),"empty"),file.path(path,"barcodes.tsv"))
}
