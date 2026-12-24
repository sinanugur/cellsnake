# The shared preprocessing checkpoint has joined counts, data and scale.data.
# Split a private copy of normalized data for anchors. Only the new coordinates
# leave this job, so corrected expression cannot enter RNA marker ranking.
integration <- function(inputs, settings, dest) {
  suppressPackageStartupMessages(library(Seurat))
  set.seed(settings$seed)
  object <- readRDS(file.path(inputs[1], "object.rds"))
  cell_ids <- colnames(object)
  groups <- settings$groups[match(object$sample, names(settings$groups))]
  if (anyNA(groups) || length(unique(groups)) < 2L) stop("Missing integration groups after QC")
  names(groups) <- cell_ids
  sizes <- table(groups)
  smallest <- min(sizes)
  if (smallest < 6L) stop("Integration requires at least six retained cells per group")
  features <- intersect(VariableFeatures(object), rownames(LayerData(object, layer = "scale.data")))
  if (length(features) < 4L) stop("Too few scaled features to integrate")
  n <- min(settings$dims, ncol(Embeddings(object,"pca")), smallest - 1L, length(features) - 1L)
  if (n < 2L) stop("Integration needs at least two usable dimensions")
  # Avoid special characters in layer names and maintain deterministic layer order.
  object[["RNA"]] <- split(object[["RNA"]], f = factor(groups), layers = "data")
  layers <- Layers(object, search = "^data\\.")
  if (length(layers) != length(sizes)) stop("Unexpected integration layer count")
  method <- switch(settings$method, rpca = RPCAIntegration, cca = CCAIntegration,
                   stop("Unsupported integration method"))
  name <- paste0("integrated.", settings$method)
  weight <- min(100L, floor(smallest/2))
  object <- IntegrateLayers(object, method = method, orig.reduction = "pca",
                            new.reduction = name, features = features, layers = layers,
                            dims = seq_len(n), dims.to.integrate = n, k.weight = weight,
                            k.score = min(30L, smallest - 1L), verbose = FALSE)
  coords <- Embeddings(object, name)
  if (!setequal(rownames(coords),cell_ids) || anyDuplicated(rownames(coords)) ||
      ncol(coords) < n || any(!is.finite(coords))) stop("Invalid integrated coordinates")
  saveRDS(coords[cell_ids,seq_len(n),drop=FALSE],file.path(dest,"pcs.rds"),compress=FALSE)
  saveRDS(list(dims=n,k.weight=weight,group_sizes=sizes),file.path(dest,"integration.rds"))
}
