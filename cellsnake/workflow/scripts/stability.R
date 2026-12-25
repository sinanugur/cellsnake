# Only sampled cells enter the comparison. Isolates stay in the reference
# denominator but cannot contribute a match. Cluster labels need not agree.
best_jaccard <- function(reference, replicate) {
  n <- nlevels(reference)
  a <- as.integer(reference)
  b <- match(replicate,unique(replicate[!is.na(replicate)]))
  keep <- !is.na(b)
  size <- tabulate(a,n)
  score <- numeric(n)
  if (any(keep)) {
    counts <- Matrix::sparseMatrix(i=a[keep],j=b[keep],x=1)
    pairs <- Matrix::summary(counts)
    union_size <- size[pairs$i] + tabulate(b)[pairs$j] - pairs$x
    best <- tapply(pairs$x / union_size,pairs$i,max)
    score[as.integer(names(best))] <- best
  }
  # Require enough connected cells to judge whether a cluster recurs.
  score[tabulate(a[keep],n)<3L] <- NA_real_
  score
}

sample_cells <- function(groups, fraction, seed) {
  set.seed(seed)
  sort(unlist(lapply(groups,function(indices) {
    n <- length(indices)
    indices[sample.int(n,max(1L,floor(n*fraction)))]
  }),use.names=FALSE))
}

score_subgraph <- function(graph, reference, groups, settings, iteration) {
  seed <- as.integer((as.double(settings$seed) + iteration) %% .Machine$integer.max)
  idx <- sample_cells(groups,settings$fraction,seed)
  subgraph <- graph[idx,idx,drop=FALSE]
  connected <- Matrix::colSums(subgraph) > Matrix::diag(subgraph)
  labels <- rep(NA_character_,length(idx))
  if (sum(connected)>=3L) {
    if (!all(connected)) subgraph <- subgraph[connected,connected,drop=FALSE]
    fit <- Seurat::FindClusters(SeuratObject::as.Graph(subgraph),algorithm=1L,
                                resolution=settings$resolution,random.seed=seed,verbose=FALSE)
    stopifnot(identical(rownames(fit),colnames(subgraph)),!anyNA(fit[[1]]))
    labels[connected] <- as.character(fit[[1]])
  }
  list(scores=best_jaccard(reference[idx],labels),isolated=sum(!connected),sampled=length(idx))
}

# One R process per candidate. Read the sparse graph once for all repetitions.
stability <- function(inputs, settings, dest) {
  suppressPackageStartupMessages(library(Seurat))
  graph <- readRDS(file.path(inputs[1],"graph.rds"))$snn
  ids <- readRDS(file.path(inputs[2],"clusters.rds"))
  stopifnot(identical(names(ids),colnames(graph)),identical(rownames(graph),colnames(graph)))
  reference <- factor(ids)
  groups <- split(seq_along(ids),sub(":.*$","",names(ids)))
  runs <- if (is.null(settings$reuse)) list() else readRDS(file.path(settings$reuse,"scores.rds"))$runs
  for (i in seq.int(length(runs)+1L,settings$repetitions))
    runs[[i]] <- score_subgraph(graph,reference,groups,settings,i)
  saveRDS(list(sizes=table(reference),runs=runs),file.path(dest,"scores.rds"))
}
