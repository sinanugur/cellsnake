# Seurat stages exchange native R objects. All joins use explicit cell/feature IDs.
load_seurat <- function(seed) {
  suppressPackageStartupMessages(library(Seurat))
  options(Seurat.object.assay.version = "v5")
  set.seed(seed)
}

prepare_sample <- function(counts_path, qc_path) {
  raw <- readRDS(file.path(counts_path, "counts.rds"))
  cells <- readRDS(file.path(qc_path, "cells.rds"))
  stopifnot(identical(cells$cell_id, colnames(raw$counts)))
  keep <- cells$qc_pass
  if (!any(keep)) stop("No cells survived QC for ", cells$sample[1], ". Review --until qc.")
  meta <- cells[keep, , drop = FALSE]
  rownames(meta) <- meta$cell_id
  if (!is.null(raw$metadata)) {
    extra <- raw$metadata[keep, , drop = FALSE]
    extra <- extra[, setdiff(names(extra), names(meta)), drop = FALSE]
    names(extra) <- paste0("source.", names(extra))
    meta <- cbind(meta, extra)
  }
  list(counts = raw$counts[, keep, drop = FALSE], meta = meta,
       features = data.frame(id = rownames(raw$counts), symbol = raw$symbols))
}

preprocess <- function(inputs, settings, dest) {
  load_seurat(settings$seed)
  parts <- lapply(seq(1, length(inputs), 2), function(i) prepare_sample(inputs[i], inputs[i + 1]))
  samples <- vapply(parts, function(x) x$meta$sample[1], "")
  features <- do.call(rbind, lapply(parts, "[[", "features"))
  features <- unique(features)
  if (anyDuplicated(features$id)) stop("The same feature ID has conflicting symbols across samples.")
  features <- features[order(features$id, method = "radix"), ]
  symbols <- ifelse(is.na(features$symbol) | features$symbol == "", features$id, features$symbol)
  features$feature <- make.unique(gsub("[_|]", "-", symbols))
  rownames(features) <- features$feature
  common <- Reduce(intersect, lapply(parts, function(x) rownames(x$counts)))
  if (length(common) < 4) stop("Fewer than four shared RNA features. Check feature identifiers.")
  matrices <- lapply(parts, function(x) {
    m <- x$counts
    rownames(m) <- features$feature[match(rownames(m), features$id)]
    m
  })
  names(matrices) <- samples
  columns <- Reduce(union, lapply(parts, function(x) names(x$meta)))
  meta <- do.call(rbind, lapply(parts, function(x) {
    for (field in setdiff(columns, names(x$meta))) x$meta[[field]] <- NA
    x$meta[, columns, drop = FALSE]
  }))
  rm(parts)
  if (nrow(meta) < 6L) stop("At least six retained cells are required for a joint analysis.")
  object <- CreateSeuratObject(counts = if (length(matrices) == 1) matrices[[1]] else matrices,
                               project = "cellsnake", meta.data = meta)
  rm(matrices)
  stopifnot(identical(colnames(object), rownames(meta)))
  object$orig.ident <- object$sample
  object <- NormalizeData(object, normalization.method = "LogNormalize",
                          scale.factor = settings$scale_factor, verbose = FALSE)
  object <- FindVariableFeatures(object, selection.method = "vst",
                                 nfeatures = min(nrow(object), settings$nfeatures), verbose = FALSE)
  genes <- VariableFeatures(object)
  if (length(genes) < 4L) stop("Too few variable genes for PCA. Check counts and filtering.")
  object <- ScaleData(object, features = genes, verbose = FALSE)
  npcs <- min(settings$npcs, length(genes) - 1L, ncol(object) - 1L)
  object <- RunPCA(object, features = genes, npcs = npcs, approx = TRUE,
                   seed.use = settings$seed, verbose = FALSE)
  # Integration is opt-in in a later milestone. Use the original normalized RNA for markers.
  object <- JoinLayers(object, assay = "RNA")
  object[["RNA"]] <- AddMetaData(object[["RNA"]], features[rownames(object), , drop = FALSE])
  object@misc$cellsnake <- list(samples = samples, normalization = settings)
  pcs <- Embeddings(object, "pca")
  if (ncol(pcs) < 2L || any(!is.finite(pcs))) stop("Insufficient usable PCs")
  saveRDS(pcs, file.path(dest, "pcs.rds"), compress = FALSE)
  saveRDS(object, file.path(dest, "object.rds"), compress = FALSE)
}

pc_input <- function(inputs, settings) {
  load_seurat(settings$seed)
  pcs <- readRDS(file.path(inputs[1], "pcs.rds"))
  pcs[, seq_len(min(ncol(pcs), settings$dims)), drop = FALSE]
}

neighbors <- function(inputs, settings, dest) {
  x <- pc_input(inputs, settings)
  k <- min(nrow(x) - 1L, settings$k)
  graphs <- FindNeighbors(x, k.param = k, nn.method = "annoy", compute.SNN = TRUE, verbose = FALSE)
  saveRDS(list(nn = graphs$nn, snn = graphs$snn, k = k, dims = ncol(x)),
          file.path(dest, "graph.rds"), compress = FALSE)
}

embedding <- function(inputs, settings, dest) {
  x <- pc_input(inputs, settings)
  k <- min(nrow(x) - 1L, settings$n_neighbors)
  reduction <- RunUMAP(x, umap.method = "uwot", n.neighbors = k, min.dist = settings$min_dist,
                       metric = settings$metric, seed.use = settings$seed, verbose = FALSE)
  saveRDS(list(reduction = reduction, k = k), file.path(dest, "umap.rds"))
}

cluster <- function(inputs, settings, dest) {
  load_seurat(settings$seed)
  graph <- readRDS(file.path(inputs[1], "graph.rds"))$snn
  labels <- FindClusters(graph, algorithm = 1L, resolution = settings$resolution,
                         random.seed = settings$seed, verbose = FALSE)
  ids <- setNames(as.character(labels[[1]]), rownames(labels))
  stopifnot(identical(names(ids), colnames(graph)), !anyNA(ids))
  saveRDS(ids, file.path(dest, "clusters.rds"))
}
