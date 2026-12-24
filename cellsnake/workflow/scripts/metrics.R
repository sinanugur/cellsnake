metrics <- function(inputs, spec, dest) {
  suppressPackageStartupMessages(library(Matrix))
  data <- readRDS(file.path(inputs,"counts.rds"))
  counts <- data$counts
  total <- colSums(counts)
  detected <- diff(counts@p)
  matches <- list()
  percentage <- function(key) {
    pattern <- spec$patterns[[key]]
    hits <- if (is.null(pattern)) integer() else grep(pattern, data$symbols)
    matches[[key]] <<- length(hits)
    if (!length(hits)) return(rep(NA_real_, length(total)))
    100 * colSums(counts[hits, , drop = FALSE]) / ifelse(total > 0, total, NA_real_)
  }
  metrics <- data.frame(cell_id = colnames(counts), sample = spec$sample, barcode = data$barcodes,
                        nCount_RNA = total, nFeature_RNA = detected,
                        percent.mt = percentage("mito"), percent.ribo = percentage("ribo"),
                        percent.hb = percentage("hb"),
                        complexity = detected / ifelse(total > 0, total, NA_real_))
  saveRDS(list(metrics = metrics, matches = matches), file.path(dest,"metrics.rds"), compress = FALSE)
}
