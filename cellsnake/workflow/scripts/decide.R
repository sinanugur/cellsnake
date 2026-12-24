decide <- function(inputs, qc, dest) {
  input <- readRDS(file.path(inputs,"metrics.rds"))
  m <- input$metrics
  valid <- m$nCount_RNA > 0
  warnings <- character()
  limits <- list()
  warn <- function(message) warnings <<- unique(c(warnings, message))
  if (!input$matches$mito) warn("No mitochondrial features matched. Mitochondrial percentage is unavailable.")
  if (qc$mode != "none" && is.numeric(qc$max_mito) && !input$matches$mito) {
    stop("Cannot apply max_mito without matching mitochondrial genes. Check species or qc.mito_pattern.")
  }
  adaptive <- function(values, lower, log_scale, label) {
    x <- values[valid & is.finite(values)]
    if (length(x) < 50) {
      warn("Fewer than 50 usable cells. Skipped affected adaptive checks.")
      return(NULL)
    }
    if (log_scale) x <- log1p(x)
    spread <- mad(x)
    if (spread == 0) {
      warn(paste("Zero MAD. Skipped adaptive check for", label))
      return(NULL)
    }
    bound <- median(x) + (if (lower) -1 else 1) * qc$nmads * spread
    if (log_scale) expm1(bound) else bound
  }
  outlier <- function(x, label) {
    upper <- adaptive(x, FALSE, TRUE, label)
    if (is.null(upper)) return(rep(NA, nrow(m)))
    valid & x > upper
  }
  m$high_count_outlier <- outlier(m$nCount_RNA, "counts")
  m$high_feature_outlier <- outlier(m$nFeature_RNA, "features")
  fail <- list(empty = !valid)
  apply_limit <- function(key, values, reason) {
    if (qc$mode == "none") return(invisible(NULL))
    value <- qc[[key]]
    lower <- startsWith(key, "min_")
    if (identical(value, "auto")) {
      if (qc$mode != "auto") return(invisible(NULL))
      value <- adaptive(values, lower, key != "max_mito", key)
    }
    if (is.null(value)) return(invisible(NULL))
    limits[[key]] <<- value
    fail[[reason]] <<- valid & (if (lower) values < value else values > value)
  }
  apply_limit("min_features", m$nFeature_RNA, "low_features")
  apply_limit("min_counts", m$nCount_RNA, "low_counts")
  apply_limit("max_features", m$nFeature_RNA, "high_features")
  apply_limit("max_counts", m$nCount_RNA, "high_counts")
  apply_limit("max_mito", m$percent.mt, "high_mito")
  reason <- rep("", nrow(m))
  for (name in names(fail)) {
    idx <- fail[[name]]
    reason[idx] <- paste0(reason[idx], name, ",")
  }
  m$qc_pass <- reason == ""
  m$qc_reason <- ifelse(m$qc_pass, "pass", sub(",$", "", reason))
  if (mean(!m$qc_pass) > 0.30) warn("More than 30% of input cells were removed.")
  if (!any(m$qc_pass)) warn("No usable cells. Review filtering before downstream analysis.")
  out <- gzfile(file.path(dest,"cells.tsv.gz"), "wt")
  write.table(m, out, sep = "\t", row.names = FALSE, quote = FALSE)
  close(out)
  medians <- lapply(m[c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo", "percent.hb")],
                    function(x) c(median(x, na.rm = TRUE), median(x[m$qc_pass], na.rm = TRUE)))
  summary <- list(medians = medians, sample = m$sample[1], input = nrow(m), retained = sum(m$qc_pass),
                  removed = sum(!m$qc_pass), thresholds = if (length(limits)) limits else setNames(list(), character()), matches = input$matches,
                  failures = lapply(fail, sum), warnings = I(warnings))
  jsonlite::write_json(summary, file.path(dest,"summary.json"), auto_unbox = TRUE, na = "null", digits = NA, pretty = TRUE)
  saveRDS(m, file.path(dest, "cells.rds"))
  saveRDS(summary, file.path(dest, "summary.rds"))
}
