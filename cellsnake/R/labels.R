# Overrides belong to a specific analysis, sample and cell-to-cluster assignment.
# They live in the transactionally saved project state, outside numerical keys.
partition_id <- function(name,sample,branch,ids) {
  hash(list(name,sample,basename(branch$cluster),ids))
}

edit_labels <- function(previous,path,token,clusters) {
  if (is.null(path)) return(NULL)
  x <- read.delim(path,quote="",comment.char="",check.names=FALSE,colClasses="character",
                  na.strings=character(),fill=FALSE,fileEncoding="UTF-8-BOM",row.names=NULL)
  required <- c("partition","cluster","cell_type_manual")
  if (!nrow(x) || anyNA(x) || anyDuplicated(names(x)) || !all(required %in% names(x)) ||
      length(setdiff(names(x),c(required,"cell_type_auto"))))
    fail("Edit the annotation_template.tsv columns and keep partition, cluster and cell_type_manual.")
  if (any(x$partition!=token)) fail("These labels belong to a different analysis, sample or partition. Download the current template.")
  if (anyDuplicated(x$cluster) || !all(x$cluster %in% clusters))
    fail("Unknown or repeated cluster in annotation template.")
  values <- trimws(x$cell_type_manual)
  if (any(grepl("[[:cntrl:]]",values)) || any(nchar(values)>200L))
    fail("Use single-line labels up to 200 characters.")
  labels <- setNames(rep("",length(clusters)),clusters)
  if (length(previous)) labels[names(previous)] <- previous
  labels[x$cluster] <- values
  labels <- labels[nzchar(labels)]
  if (length(labels)) labels else NULL
}

update_overrides <- function(state,name,branch,opt) {
  sample <- fallback(opt$sample,"")
  if (!is.null(branch$units)) {
    if (!sample %in% names(branch$units)) fail("Choose --sample for an independent analysis.")
    branch <- branch$units[[sample]]
  } else if (nzchar(sample)) fail("--sample requires an independent analysis.")
  ids <- readRDS(file.path(branch$cluster,"clusters.rds"))
  token <- partition_id(name,sample,branch,ids)
  labels <- fallback(state$manual[[name]],list())
  labels[[token]] <- edit_labels(labels[[token]],opt$labels,token,unique(ids))
  state$manual[[name]] <- labels
  message("Manual labels · ",length(labels[[token]])," of ",length(unique(ids))," clusters")
  state
}

bind_overrides <- function(branch,name,labels) {
  if (!length(labels)) return(branch)
  bind <- function(b,sample) {
    ids <- readRDS(file.path(b$cluster,"clusters.rds"))
    attr(b,"manual") <- labels[[partition_id(name,sample,b,ids)]]
    b
  }
  if (is.null(branch$units)) return(bind(branch,""))
  for (sample in names(branch$units)) branch$units[[sample]] <- bind(branch$units[[sample]],sample)
  branch
}

apply_labels <- function(rows,labels) {
  rows$cell_type_auto <- rows$cell_type
  rows$cell_type_manual <- NA_character_
  if (length(labels)) {
    idx <- match(names(labels),rows$cluster)
    stopifnot(!anyNA(idx))
    rows$cell_type_manual[idx] <- unname(labels)
    rows$cell_type[idx] <- unname(labels)
    rows$cell_type_status[idx] <- "manual"
  }
  rows
}

review_annotations <- function(object,ids,cfg,branch,name,sample) {
  token <- partition_id(name,sample,branch,ids)
  only <- cfg$annotation$method=="markers"
  validate <- only || (!is.null(branch$annotation) && cfg$annotation$validate_markers)
  if (!is.null(branch$annotation)) {
    result <- readRDS(file.path(branch$annotation,"annotation.rds"))
    rows <- result$rows
    rows$singler_status <- rows$cell_type_status
    info <- result$info
  } else {
    sizes <- table(ids)
    rows <- data.frame(cluster=names(sizes),cells=as.integer(sizes),cell_type="Unassigned",
                       cell_type_singler=NA_character_,cell_type_status="unassigned")
    info <- list(method=if (only) "markers" else "manual",skipped=attr(branch,"annotation_skip"))
  }
  pos <- match(ids,rows$cluster)
  stopifnot(!anyDuplicated(rows$cluster),!anyNA(pos),setequal(ids,rows$cluster),
            all(tabulate(pos,nbins=nrow(rows))==rows$cells))
  evidence <- NULL
  if (validate) {
    panel <- marker_panel(cfg)
    builtin <- identical(cfg$annotation$marker_panel,"auto")
    genes <- unique(unlist(panel,use.names=FALSE))
    if (builtin && cfg$project$species=="human") genes <- union(genes,c("CD4","CD8B"))
    markers <- marker_evidence(panel_counts(object,genes),ids,panel)
    rows <- validate_calls(rows,markers,panel,only,builtin)
    evidence <- markers$evidence
    info$validation <- list(panel=if (builtin) paste0(cfg$project$species,"-blood-v1") else "custom",
                            panel_hash=hash(panel),mixed_clusters=sum(rows$mixed_cluster))
  }
  labels <- attr(branch,"manual")
  rows <- apply_labels(rows,labels)
  info$partition <- token
  if (length(labels)) info$manual <- as.list(labels)
  template <- data.frame(cluster=rows$cluster,cell_type_auto=rows$cell_type_auto,
                         cell_type_manual=rows$cell_type_manual,partition=token)
  template$cell_type_manual[is.na(template$cell_type_manual)] <- ""
  list(info=info,rows=rows,template=template,evidence=evidence,index=pos)
}

annotation_report <- function(result,name,sample) {
  info <- result$info
  rows <- result$rows
  columns <- intersect(c("cluster","cells","cell_type","cell_type_status","cell_type_singler",
                         "cell_type_marker","marker_status","mixed_lineages","t_subtype"),names(rows))
  mixed <- NULL
  if (any(rows$mixed_cluster)) {
    evidence <- result$evidence
    selected <- evidence$cluster %in% rows$cluster[rows$mixed_cluster] &
                evidence$support>=3 & evidence$fraction>=.20
    detail <- evidence[selected,c("cluster","lineage","support","cells","fraction")]
    detail <- detail[order(detail$cluster,-detail$support),]
    detail$fraction <- sprintf("%.1f%%",100*detail$fraction)
    mixed <- c("<h3>Possible mixed clusters</h3>",
               "<p>Cells with weak or tied evidence do not vote. Check individual marker expression before assigning one label to a whole cluster.</p>",
               html_table(detail))
  }
  c('<h2 id="annotation">Cell type annotation</h2>',
    if (!is.null(info$skipped)) paste0("<aside>",esc(info$skipped),"</aside>"),
    if (info$method=="SingleR") sprintf(
      "<p>SingleR · %s · celldex %s (%s) · %d shared expressed genes. One broad prediction per cluster from original RNA. Inspect raw calls and score gaps in the table download.</p>",
      esc(info$species),esc(info$asset),esc(info$version),info$shared_genes),
    if (info$method=="markers") "<p>Marker-only annotation. A label requires support from at least 30% of the cluster and at least three cells.</p>",
    if (any(rows$cell_type=="Unassigned"))
      sprintf("<aside>%d clusters unassigned. Check marker support, reference choice and gene overlap.</aside>",sum(rows$cell_type=="Unassigned")),
    if (!is.null(info$validation)) c(
      sprintf("<p>Marker panel · %s. %d possible mixed clusters. Each flagged lineage has distinct support from at least three cells and 20%% of the cluster. These flags need review and do not identify doublets.</p>",
              esc(info$validation$panel),info$validation$mixed_clusters),
      '<a href="tables/marker_evidence.tsv">Per-lineage support and missing genes</a> · '),
    '<a href="tables/annotation.tsv">Cluster annotations</a>',html_table(rows[columns]),mixed,
    '<p>Save the <a href="tables/annotation_template.tsv" download>label template</a> as labels.tsv in the project directory. Edit cell_type_manual and keep the partition column. A blank clears that override.</p>',
    sprintf('<code>cellsnake annotate -n %s%s --labels labels.tsv --dry-run</code>',
            esc(name),if (nzchar(sample)) paste0(" --sample ",esc(sample)) else ""))
}
