# Descriptive cluster-versus-rest statistics. No hypothesis tests or significance fields.
rank_markers <- function(data, groups, features, settings, block_size = 1024L) {
  stopifnot(identical(rownames(data), rownames(features)),
            identical(colnames(data), names(groups)), !anyNA(groups))
  empty <- data.frame(cluster = character(), id = character(), symbol = character(),
                      feature = character(), n_in = integer(), n_out = integer(),
                      mean_in = numeric(), mean_out = numeric(), pct_in = numeric(),
                      pct_out = numeric(), delta_pct = numeric(), log2_fc = numeric(),
                      rank = integer())
  groups <- factor(groups)
  labels <- levels(groups)
  if (length(labels) < 2L) return(empty)
  membership <- Matrix::sparseMatrix(i = seq_along(groups), j = as.integer(groups), x = 1)
  sizes <- tabulate(groups, nbins = length(labels))
  blocks <- lapply(seq.int(1L, nrow(data), by = block_size), function(start) {
    rows <- start:min(nrow(data), start + block_size - 1L)
    x <- data[rows, , drop = FALSE]
    x@x <- expm1(x@x)
    sums <- as.matrix(x %*% membership)
    detection <- as.matrix((x > 0) %*% membership)
    totals <- rowSums(sums)
    positive <- rowSums(detection)
    result <- lapply(seq_along(labels), function(i) {
      n <- sizes[i]
      other <- ncol(data) - n
      inside <- sums[, i] / n
      outside <- pmax(0, totals - sums[, i]) / other
      pct <- detection[, i] / n
      rest <- (positive - detection[, i]) / other
      diff <- pct - rest
      fc <- log2((inside + 1) / (outside + 1))
      keep <- pct >= settings$min_pct & fc >= settings$logfc_threshold & diff > 0
      if (!settings$only_positive) {
        keep <- keep | (rest >= settings$min_pct & fc <= -settings$logfc_threshold & diff < 0)
      }
      if (!any(keep)) return(NULL)
      data.frame(cluster = labels[i], features[rows[keep], c("id", "symbol", "feature"), drop = FALSE],
                 n_in = n, n_out = other, mean_in = inside[keep], mean_out = outside[keep],
                 pct_in = pct[keep], pct_out = rest[keep], delta_pct = diff[keep],
                 log2_fc = fc[keep], row.names = NULL)
    })
    do.call(rbind, result)
  })
  result <- do.call(rbind, blocks)
  if (is.null(result)) return(empty)
  result <- result[order(result$cluster, -abs(result$log2_fc), -abs(result$delta_pct),
                         result$id, method = "radix"), ]
  result$rank <- sequence(rle(result$cluster)$lengths)
  result
}

markers <- function(inputs, settings, dest) {
  suppressPackageStartupMessages(library(SeuratObject))
  object <- readRDS(file.path(inputs[1], "object.rds"))
  groups <- readRDS(file.path(inputs[2], "clusters.rds"))
  data <- LayerData(object[["RNA"]], layer = "data")
  table <- rank_markers(data, groups, object[["RNA"]][[]], settings)
  saveRDS(table, file.path(dest, "markers.rds"))
}
