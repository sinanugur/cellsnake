# Seurat uses Presto when available. Its limma fallback checks for integer overflow.
wilcox_backend <- function(n) {
  if (requireNamespace("presto",quietly=TRUE)) return("presto")
  if (as.double(n)^2 <= .Machine$integer.max && requireNamespace("limma",quietly=TRUE)) return("limma")
  "stats"
}

wilcox <- function(inputs, settings, dest) {
  suppressPackageStartupMessages(library(Seurat))
  object <- readRDS(file.path(inputs[1],"object.rds"))
  groups <- readRDS(file.path(inputs[2],"clusters.rds"))
  stopifnot(identical(names(groups),colnames(object)), !anyNA(groups),
            identical(Layers(object[["RNA"]], search="^data$"), "data"))
  Idents(object) <- factor(groups)
  sizes <- table(groups)
  skipped <- names(sizes)[sizes < 3L | length(groups)-sizes < 3L]
  info <- list(backend="none", assay="RNA", layer="data", return_threshold=0.01,
               skipped_clusters=as.list(skipped))
  result <- data.frame(p_val=numeric(), avg_log2FC=numeric(), pct.1=numeric(),
                       pct.2=numeric(), p_val_adj=numeric(), cluster=character(), gene=character())
  if (length(skipped) < length(sizes)) {
    info$backend <- wilcox_backend(ncol(object))
    message("Wilcoxon backend: ",info$backend)
    if (info$backend=="stats")
      message("Warning: base R Wilcoxon testing can be slow on large datasets. ",
              "Install optional Presto for faster testing or use --markers fast for descriptive ranks.")
    # FindAllMarkers catches per-cluster errors. Permit Seurat's small-group
    # exclusions, but never publish partial results after a failed test.
    tests <- withCallingHandlers(
      FindAllMarkers(object, assay="RNA", slot="data", test.use="wilcox",
                     only.pos=settings$only_positive, min.pct=settings$min_pct,
                     logfc.threshold=settings$logfc_threshold, densify=FALSE,
                     return.thresh=info$return_threshold, verbose=FALSE),
      warning=function(w) {
        msg <- conditionMessage(w)
        if (startsWith(msg,"When testing ") && !grepl("fewer than 3 cells",msg,fixed=TRUE))
          stop(msg,call.=FALSE)
      })
    if (nrow(tests)) result <- tests
  }
  result$cluster <- as.character(result$cluster)
  features <- object[["RNA"]][[]]
  idx <- match(result$gene,rownames(features))
  stopifnot(!anyNA(idx))
  result$id <- features$id[idx]
  result$symbol <- features$symbol[idx]
  result$feature <- result$gene
  result <- result[order(result$cluster,result$p_val,-abs(result$avg_log2FC),result$id,method="radix"),]
  result$rank <- sequence(rle(result$cluster)$lengths)
  saveRDS(result,file.path(dest,"markers.rds"))
  saveRDS(info,file.path(dest,"test.rds"))
}
