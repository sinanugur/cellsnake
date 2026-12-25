# The pinned celldex snapshots store symbols, broad labels and logcounts in
# separate HDF5 files. Read only matched rows, in reference order.
read_reference <- function(spec, symbols) {
  open_part <- function(part) {
    path <- spec$paths[[part]]
    if (identify(path)$sha!=spec$sha256[[part]]) stop("Reference changed: ",path)
    hdf5r::H5File$new(path,mode="r")
  }
  rows <- open_part("genes")
  on.exit(rows$close_all())
  genes <- rows[["data_frame/row_names"]][]
  columns <- open_part("labels")
  on.exit(columns$close_all(),add=TRUE)
  index <- match("label.main",columns[["data_frame/column_names"]][])
  labels <- columns[[paste0("data_frame/data/",index-1L)]][]
  assay <- open_part("expression")
  on.exit(assay$close_all(),add=TRUE)
  matrix <- assay[["dense_array/data"]]
  stopifnot(!anyDuplicated(genes),!anyNA(labels),all(nzchar(labels)),
            all(matrix$dims==c(length(genes),length(labels))))
  keep <- which(genes %in% symbols)
  if (length(keep)<spec$min_shared) return(list(genes=genes[keep]))
  # Avoid thousands of disjoint HDF5 selections for whole transcriptomes.
  x <- if (length(keep)>1000L) matrix[,][keep,,drop=FALSE] else matrix[keep,,drop=FALSE]
  rownames(x) <- genes[keep]
  list(genes=genes[keep],expression=x,labels=labels)
}

cluster_profiles <- function(object,ids) {
  rna <- object[["RNA"]]
  x <- SeuratObject::LayerData(rna,layer="data")
  features <- rna[[]][rownames(x),,drop=FALSE]
  stopifnot(identical(names(ids),colnames(x)),identical(rownames(features),rownames(x)))
  symbols <- features$symbol
  missing <- is.na(symbols) | !nzchar(symbols)
  symbols[missing] <- features$id[missing]
  # Seurat's make.unique suffixes are not gene identifiers.
  unique_symbol <- !duplicated(symbols) & !duplicated(symbols,fromLast=TRUE)
  groups <- factor(ids)
  membership <- Matrix::sparseMatrix(i=seq_along(ids),j=as.integer(groups),x=1,
                                      dimnames=list(NULL,levels(groups)))
  profiles <- x %*% membership
  rownames(profiles) <- symbols
  profiles[unique_symbol & Matrix::rowSums(profiles)>0,,drop=FALSE]
}

classify_profiles <- function(profiles,ids,ref,minimum) {
  clusters <- colnames(profiles)
  rows <- data.frame(cluster=clusters,cells=as.integer(table(factor(ids,levels=clusters))),
                     cell_type="Unassigned",cell_type_singler=NA_character_,
                     cell_type_status="insufficient_overlap",delta_next=NA_real_)
  if (length(ref$genes)<minimum) return(rows)
  test <- as.matrix(profiles[ref$genes,,drop=FALSE])
  usable <- colSums(test>0)>=minimum
  rows$cell_type_status <- "insufficient_expression"
  if (!any(usable)) return(rows)
  # Equivalent to SingleR's cluster sums, with only genes x clusters dense.
  pred <- SingleR::SingleR(test=test[,usable,drop=FALSE],ref=ref$expression,
                            labels=ref$labels,num.threads=1L,prune=TRUE)
  pos <- match(rownames(pred),clusters)
  stopifnot(!anyDuplicated(pos),setequal(pos,which(usable)))
  rows$cell_type_singler[pos] <- pred$labels
  rows$delta_next[pos] <- pred$delta.next
  keep <- !is.na(pred$pruned.labels) & is.finite(pred$delta.next) & pred$delta.next>0
  rows$cell_type[pos[keep]] <- pred$pruned.labels[keep]
  rows$cell_type_status[pos] <- ifelse(keep,"predicted","review")
  rows
}

annotation <- function(inputs,settings,dest) {
  suppressPackageStartupMessages(library(SeuratObject))
  ids <- readRDS(file.path(inputs[2],"clusters.rds"))
  profiles <- cluster_profiles(readRDS(file.path(inputs[1],"object.rds")),ids)
  ref <- read_reference(settings,rownames(profiles))
  rows <- classify_profiles(profiles,ids,ref,settings$min_shared)
  info <- c(settings[setdiff(names(settings),"paths")],
            list(method="SingleR",level="cluster",labels="label.main",shared_genes=length(ref$genes)))
  info$sha256 <- as.list(info$sha256)
  if (any(rows$cell_type_status!="predicted"))
    warning("Some clusters are unassigned. Review tables/annotation.tsv and the reference choice.",call.=FALSE)
  saveRDS(list(rows=rows,info=info),file.path(dest,"annotation.rds"))
}
