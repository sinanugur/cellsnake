# Each input is one physical capture. Only empty barcodes are excluded here.
doublets <- function(inputs, settings, dest) {
  suppressPackageStartupMessages(library(Matrix))
  counts <- readRDS(file.path(inputs,"counts.rds"))$counts
  counts <- counts[,Matrix::colSums(counts)>0,drop=FALSE]
  if (ncol(counts)<2L) stop("Too few nonempty cells for scDblFinder in ",settings$sample)
  set.seed(settings$seed)
  args <- list(sce=counts, clusters=FALSE, verbose=FALSE,
               BPPARAM=BiocParallel::SerialParam(RNGseed=settings$seed))
  if (is.numeric(settings$expected_rate)) args$dbr <- settings$expected_rate
  notes <- character()
  detector <- scDblFinder::scDblFinder
  sce <- tryCatch(withCallingHandlers(do.call(detector,args),warning=function(w) {
    notes <<- unique(c(notes,conditionMessage(w)))
  }),error=function(e)
    stop("scDblFinder failed for ",settings$sample,": ",conditionMessage(e),call.=FALSE))
  meta <- SummarizedExperiment::colData(sce)
  if (anyDuplicated(rownames(meta)) || !setequal(rownames(meta),colnames(counts)))
    stop("scDblFinder returned different cells for ",settings$sample)
  calls <- data.frame(cell_id=rownames(meta), doublet_score=meta$scDblFinder.score,
                      doublet_class=as.character(meta$scDblFinder.class))
  info <- c(settings,list(method="scDblFinder",version=as.character(packageVersion("scDblFinder"))))
  saveRDS(list(calls=calls,info=info,warnings=notes),file.path(dest,"calls.rds"))
}
