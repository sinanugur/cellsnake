# Publication runs in the CLI's R session. No expression data is passed to Snakemake.
esc <- function(x) {
  x <- gsub("&","&amp;",as.character(x),fixed=TRUE)
  gsub(">","&gt;",gsub("<","&lt;",x,fixed=TRUE),fixed=TRUE)
}
html <- function(path, title, body) {
  writeLines(c('<!doctype html><html lang="en"><meta charset="utf-8">',
               '<meta name="viewport" content="width=device-width,initial-scale=1">',
               paste0("<title>",esc(title),"</title>"),
               '<style>body{font:16px/1.55 system-ui;max-width:62rem;margin:4% auto;padding:0 1em;color:#153349}
               h1,h2{letter-spacing:-.025em}a{color:#00685d}th,td{padding:.55em;border-bottom:1px solid #cee;text-align:left}
               th{background:#e6f4ef}table{display:block;overflow:auto}aside{background:#fff5dc;padding:1em}
               .suggestions details{background:#f2f8f7;padding:.7rem 1rem;margin:.35rem 0;border-radius:.35rem}
               .suggestions pre{overflow:auto;background:#153349;color:white;padding:.75rem;user-select:all}
               .suggestions p{margin:.5rem 0}.suggestions summary{overflow-wrap:anywhere}
               .type-figures{display:flex;align-items:center;flex-wrap:wrap;gap:1rem}
               .type-figures a{flex:1 1 20rem}.type-figures img,.type-split img{width:100%;min-width:0}
               .type-split{max-width:48rem;margin:auto}summary{cursor:pointer;font-weight:600;color:#00685d}
               details{margin:1rem 0}.composition table{margin:1rem 0;font-variant-numeric:tabular-nums;max-height:32rem}
               .composition td{text-align:right;min-width:5rem}.composition th{position:sticky;background:#edf6f6}
               .composition th:first-child{left:0;min-width:9rem}.composition thead th{top:0;z-index:1}
               .composition thead th:first-child{z-index:2}.count,#counts:checked~table .percent{display:none}
               #counts:checked~table .count{display:inline}img{width:48%;min-width:min(100%,340px)}section{border-top:2px solid #167e75;margin-top:2rem}</style>',
               paste0("<body><small>cellsnake ",release,"</small><h1>",esc(title),"</h1>"),
               body,"</body></html>"),path)
}
html_table <- function(rows) {
  header <- paste0("<th>",esc(names(rows)),"</th>",collapse="")
  lines <- apply(rows,1,function(row) paste0("<td>",esc(row),"</td>",collapse=""))
  c(paste0("<table><tr>",header,"</tr>"),paste0("<tr>",lines,"</tr>"),"</table>")
}
tsv <- function(x,path) write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE)

qc_report <- function(path, decisions) {
  dir.create(path,recursive=TRUE)
  rows <- details <- list()
  for (id in names(decisions)) {
    label(id)
    src <- decisions[[id]]
    if (!grepl("^\\.cellsnake/cache/(decide|doublet_qc)/[a-f0-9]{64}$",src)) fail("Invalid QC reference")
    info <- readRDS(file.path(src,"summary.rds"))
    dest <- file.path(path,id)
    dir.create(dest)
    if (!all(file.copy(file.path(src,c("summary.json","cells.tsv.gz")),dest))) fail("QC copy failed")
    note <- paste(info$warnings,collapse=" ")
    if (nzchar(note)) message("QC warning for ",id," · ",note)
    rows[[id]] <- data.frame(sample=id,input=info$input,retained=info$retained,removed=info$removed,
                              retention_pct=round(100*info$retained/info$input,1),warnings=note)
    if (!is.null(info$doublets)) {
      d <- info$doublets
      rows[[id]]$scored <- d$scored
      rows[[id]]$doublets <- d$predicted
      rows[[id]]$action <- d$action
      rows[[id]]$removed_by_doublets <- d$additional_removed
    }
    medians <- data.frame(Metric=names(info$medians),round(do.call(rbind,info$medians),2))
    names(medians) <- c("Metric","Before","Retained")
    fmt <- function(x) if (length(x)) paste(names(x),signif(unlist(x),4),sep=" = ",collapse=", ") else "None"
    details[[id]] <- c(paste0("<section><h2>",id,"</h2>"),
                       if (nzchar(note)) paste0("<aside>",esc(note),"</aside>"),
                       paste0("<p>Applied limits · ",esc(fmt(info$thresholds)),"</p>"),
                       html_table(medians),paste0("<p>Exclusions · ",esc(fmt(info$failures)),"</p>"),
                       sprintf('<a href="%s/cells.tsv.gz">Cell decisions</a> · <a href="%s/summary.json">Full metrics</a></section>',id,id))
  }
  summary <- do.call(rbind,rows)
  message("QC retained ",sum(summary$retained)," of ",sum(summary$input)," cells")
  tsv(summary,file.path(path,"summary.tsv"))
  html(file.path(path,"report.html"),"Sample quality",
       c(sprintf('<strong>%d of %d cells retained</strong> · <a href="summary.tsv">Download summary</a>',
                 sum(summary$retained),sum(summary$input)),html_table(summary[setdiff(names(summary),"warnings")]),
         "<p>A cell may fail multiple checks. High-count flags alone do not establish doublets.</p>",unlist(details)))
}

scatter <- function(x, groups, title) {
  groups <- factor(groups)
  cols <- hcl.colors(nlevels(groups),"Dark 3")
  par(mar=c(5,5,3,1))
  plot(x[,1],x[,2],pch=16,cex=min(.9,25/sqrt(nrow(x))),col=cols[groups],
       xlab=colnames(x)[1],ylab=colnames(x)[2],main=title,bty="n")
  legend("topright",legend=levels(groups),col=cols,pch=16,bty="n",cex=.8,ncol=ceiling(nlevels(groups)/15))
}

figure <- function(path, format, draw) {
  height <- fallback(attr(draw,"height"),6)
  switch(format,pdf=pdf(path,width=7,height=height,useDingbats=FALSE),
         png=png(path,width=1050,height=round(150*height),res=150,type="cairo"),
         svg=svg(path,width=7,height=height))
  on.exit(dev.off())
  draw()
}

assemble <- function(branch, metadata, cfg, name, dest, runtime, export, report, sample_id = "") {
  suppressPackageStartupMessages(library(SeuratObject))
  object <- readRDS(file.path(branch$preprocess,"object.rds"))
  graph <- readRDS(file.path(branch$neighbors,"graph.rds"))
  umap <- readRDS(file.path(branch$embedding,"umap.rds"))
  partitions <- lapply(branch$partitions,function(path) readRDS(file.path(path,"clusters.rds")))
  choice <- attr(branch,"selection")
  primary <- fallback(choice$resolution,cfg$clustering$resolution)
  ids <- partitions[[as.character(primary)]]
  stopifnot(!is.null(ids),identical(branch$cluster,branch$partitions[[as.character(primary)]]))
  cells <- colnames(object)
  stopifnot(all(vapply(partitions,function(x) identical(names(x),cells),logical(1))))
  for (index in list(names(ids),rownames(graph$nn),colnames(graph$nn),rownames(graph$snn),
                     colnames(graph$snn),rownames(Embeddings(umap$reduction)),
                     rownames(Embeddings(object,"pca")),rownames(object[[]]))) {
    if (!identical(index,cells)) fail("Inconsistent cell ordering in cache")
  }
  method <- cfg$integration$method
  reduction <- "pca"
  integration_info <- NULL
  if (method != "none") {
    reduction <- paste0("integrated.",method)
    coords <- readRDS(file.path(branch$integration,"pcs.rds"))
    integration_info <- readRDS(file.path(branch$integration,"integration.rds"))
    before <- readRDS(file.path(branch$uncorrected,"umap.rds"))$reduction
    stopifnot(identical(rownames(coords),cells),identical(rownames(Embeddings(before)),cells))
    object[[reduction]] <- CreateDimReducObject(embeddings=coords,assay="RNA",key=paste0("integrated",method,"_"))
    Key(before) <- "rawUMAP_"
    object[["umap.unintegrated"]] <- before
    labels <- metadata[[cfg$integration$batch]]
    integration_info$groups <- as.list(setNames(labels,metadata$sample))
    integration_info$group_sizes <- as.list(setNames(as.integer(integration_info$group_sizes),unique(labels)))
  }
  if (cfg$doublets$method=="scdblfinder" && cfg$doublets$action=="flag") {
    calls <- do.call(rbind,lapply(branch$qc,function(path) {
      x <- readRDS(file.path(path,"cells.rds"))
      x[x$qc_pass,c("cell_id","doublet_score","doublet_class")]
    }))
    stopifnot(!anyDuplicated(calls$cell_id),setequal(cells,calls$cell_id))
    positions <- match(cells,calls$cell_id)
    object$doublet_score <- calls$doublet_score[positions]
    object$doublet_class <- calls$doublet_class[positions]
  }
  idx <- match(object$sample,metadata$sample)
  stopifnot(!anyNA(idx))
  for (field in setdiff(names(metadata),"sample")) {
    if (field %in% c(names(object[[]]),"RNA","RNA_nn","RNA_snn",Reductions(object),"umap","seurat_clusters",paste0("RNA_snn_res.",names(partitions))))
      fail("Metadata column conflicts with Seurat: ",field)
    object[[field]] <- metadata[[field]][idx]
  }
  DefaultAssay(graph$nn) <- DefaultAssay(graph$snn) <- "RNA"
  object[["RNA_nn"]] <- graph$nn
  object[["RNA_snn"]] <- graph$snn
  object[["umap"]] <- umap$reduction
  object$seurat_clusters <- factor(ids)
  for (r in names(partitions))
    object[[paste0("RNA_snn_res.",r)]] <- factor(partitions[[r]])
  Idents(object) <- "seurat_clusters"
  effective <- list(resolution=primary,reduction=reduction,integration=integration_info,npcs=ncol(Embeddings(object,"pca")),dims=graph$dims,k=graph$k,
                    n_neighbors=umap$k,nfeatures=length(VariableFeatures(object)))
  annotation_panel <- NULL
  annotation <- NULL
  if (cfg$annotation$method!="none") {
    annotation <- review_annotations(object,ids,cfg,branch,name,sample_id)
    effective$annotation <- annotation$info
    fields <- c("cell_type","cell_type_singler","cell_type_status","cell_type_manual",
                "cell_type_auto","cell_type_marker","marker_status","mixed_cluster")
    for (field in intersect(fields,names(annotation$rows)))
      object[[field]] <- annotation$rows[[field]][annotation$index]
    annotation_panel <- annotation_report(annotation,name,sample_id)
  }
  if (!is.null(choice)) effective$selection <- choice[c("summary","warnings")]
  if (cfg$markers$method=="wilcox")
    effective$wilcox <- readRDS(file.path(branch$markers,"test.rds"))
  if (cfg$doublets$method=="scdblfinder")
    effective$doublets <- lapply(branch$qc,function(path) readRDS(file.path(path,"summary.rds"))$doublets)
  provenance <- list(name=name,version=release,config=cfg,effective=effective,
                     software=as.list(runtime),artifacts=lapply(branch,function(paths) {
                       values <- basename(paths)
                       if (!is.null(names(paths))) as.list(setNames(values,names(paths))) else values
                     }))
  object@misc$cellsnake <- provenance
  validObject(object)
  dir.create(file.path(dest,"tables"),recursive=TRUE)
  if (!is.null(annotation)) {
    tsv(annotation$rows,file.path(dest,"tables/annotation.tsv"))
    tsv(annotation$template,file.path(dest,"tables/annotation_template.tsv"))
    if (!is.null(annotation$evidence)) tsv(annotation$evidence,file.path(dest,"tables/marker_evidence.tsv"))
  }
  dir.create(file.path(dest,"figures"))
  writeLines(yaml::as.yaml(provenance),file.path(dest,"parameters.yaml"))
  if (export) saveRDS(object,file.path(dest,"seurat.rds"),
                      compress=cfg$output$rds_compression=="gzip")
  saveRDS(as.integer(object$seurat_clusters)[order(cells,method="radix")],
          file.path(dest,".partition.rds"))
  meta <- object[[]]
  type_panel <- counts <- NULL
  if (!is.null(annotation)) {
    counts <- type_counts(meta)
    type_panel <- composition_report(counts,metadata,dest,cfg$output$format,report,
                                     meta,Embeddings(object,"umap"))
  }
  flat <- vapply(meta,function(v) is.atomic(v) && is.null(dim(v)),logical(1))
  tsv(meta[,flat,drop=FALSE],file.path(dest,"tables/metadata.tsv"))
  composition <- as.data.frame(table(cluster=object$seurat_clusters,sample=object$sample))
  names(composition)[3] <- "cells"
  tsv(composition,file.path(dest,"tables/cluster_composition.tsv"))
  plots <- list(umap_clusters=function() scatter(Embeddings(object,"umap"),ids,"Clusters"),
                umap_samples=function() scatter(Embeddings(object,"umap"),object$sample,"Samples"),
                pca=function() scatter(Embeddings(object,"pca"),object$sample,"Principal components"))
  if (cfg$doublets$method=="scdblfinder" && cfg$doublets$action=="flag")
    plots$umap_doublets <- function() scatter(Embeddings(object,"umap"),object$doublet_class,"scDblFinder")
  integration_panel <- NULL
  if (method != "none") {
    batch <- cfg$integration$batch
    groups <- object[[]][[batch]]
    old <- Embeddings(object,"umap.unintegrated")
    now <- Embeddings(object,"umap")
    note <- batch_note(cfg,metadata)
    integration_panel <- c("<h2>Integration by ",esc(batch),"</h2>",
      if (!is.null(note)) paste0("<aside>",esc(note),"</aside>"),
      "<p>Both plots use the same group colors. The second UMAP uses corrected coordinates. RNA counts and expression remain uncorrected.</p>",
      draw_preview(dest,"figures/before_integration",cfg$output$format,
                   function() scatter(old,groups,"Uncorrected"),report),
      draw_preview(dest,"figures/after_integration",cfg$output$format,
                   function() scatter(now,groups,toupper(method)),report))
  }
  resolution_panel <- resolution_report(partitions,meta,primary,
                                        Embeddings(object,"umap"),dest,cfg$output$format,report,choice)
  notes <- ranked <- NULL
  if (!is.null(branch$markers)) {
    ranked <- readRDS(file.path(branch$markers,"markers.rds"))
    file <- marker_file(cfg$markers$method)
    tsv(ranked,file.path(dest,file))
    if (cfg$markers$method=="wilcox") {
      test <- effective$wilcox
      notes <- c("<h2>Wilcoxon markers</h2>",
                 sprintf("<p>Cluster versus remaining cells on normalized RNA. Backend · %s. Seurat returns raw p &lt; %g. These exploratory tests do not establish replicated condition effects.</p>",esc(test$backend),test$return_threshold),
                 if (length(test$skipped_clusters)) paste0("<aside>Skipped clusters with fewer than three cells on either side · ",esc(paste(test$skipped_clusters,collapse=", ")),"</aside>"))
      columns <- c("avg_log2FC","pct.1","pct.2","p_val","p_val_adj")
    } else {
      notes <- c("<h2>Descriptive markers</h2>",
                 "<p>Cluster versus remaining cells. Fold changes use mean linear normalized RNA plus one. No significance tests were performed.</p>")
      columns <- c("log2_fc","pct_in","pct_out")
    }
    notes <- c(notes,sprintf('<a href="%s">Full marker table</a>',file))
    if (!nrow(ranked)) notes <- c(notes,"<p>No eligible contrasts or genes passed the thresholds.</p>")
    else {
      top <- subset(ranked,rank <= cfg$markers$top_n)
      notes <- c(notes, html_table(top[,c("cluster","rank","feature",columns)]))
      features <- unique(top$feature)
      plots$marker_dotplot <- function() {
        x <- LayerData(object[["RNA"]],layer="data")[features,,drop=FALSE]
        x@x <- expm1(x@x)
        groups <- factor(ids)
        g <- Matrix::sparseMatrix(i=seq_along(groups), j=as.integer(groups),
                                  x=1/as.numeric(table(groups)[groups]))
        detect <- as.matrix((x > 0) %*% g)
        means <- log1p(as.matrix(x %*% g))
        par(mar=c(5,8,3,8),las=1)
        colors <- hcl.colors(100,"Viridis")
        size <- min(1.4, 124 / length(features))
        plot.new()
        plot.window(xlim=c(.5,ncol(means)+.5),ylim=c(nrow(means)+.5,.5),xaxs="i",yaxs="i")
        title("Top markers by cluster",xlab="Cluster")
        abline(h=seq_along(features),col="#ecf1f4")
        points(col(means),row(means),pch=16,cex=size*sqrt(detect),
               col=colors[1+floor(99*means/max(means))])
        axis(1,seq_len(ncol(means)),levels(groups))
        axis(2,seq_along(features),features,cex.axis=min(.8,88/length(features)))
        par(xpd=NA)
        legend("topright",inset=c(-.35,0),title="Detected",bty="n",cex=.75,pch=16,
               pt.cex=size*sqrt(c(.25,.5,1)),legend=c("25%","50%","100%"))
        legend("bottomright",inset=c(-.35,0),title="log1p mean",bty="n",cex=.75,
               pch=16,col=colors[c(1,50,100)],legend=round(c(0,.5,1)*max(means),2))
      }
      attr(plots$marker_dotplot,"height") <- min(22,max(6,2+length(features)*.19))
    }
  }
  previews <- unlist(lapply(names(plots),function(key)
    draw_preview(dest,paste0("figures/",key),cfg$output$format,plots[[key]],report)))
  title <- if (nzchar(sample_id)) paste(name,sample_id,sep=" / ") else name
  if (report) html(file.path(dest,"report.html"), title, c(
    sprintf("<strong>%s · %s</strong>",cfg$analysis$mode,reduction),
    sprintf("<p>%d cells · %d samples · %d clusters · %d PCs used · resolution %s</p>",
            ncol(object),nrow(metadata),nlevels(object$seurat_clusters),graph$dims,primary),
    if (export) '<a href="seurat.rds">Seurat object</a> · ',
    '<a href="tables/metadata.tsv">Cell metadata</a> · <a href="parameters.yaml">Settings</a>',
    if (!is.null(effective$doublets)) sprintf("<p>scDblFinder · %s · %d predicted doublets before QC across %d captures.</p>",
      cfg$doublets$action,sum(vapply(effective$doublets,"[[",0,"predicted")),length(branch$qc)),
    if (!is.null(annotation)) '<p><a href="#cell-types">Composition</a> · <a href="#annotation">Review labels</a> · <a href="#embeddings">Clusters and samples</a></p>',
    downstream_report(cfg,name,sample_id,metadata,counts,annotation,object[["RNA"]][[]],
                      ranked,choice,nlevels(object$seurat_clusters),export),
    type_panel,annotation_panel,
    '<h2 id="embeddings">Clusters and samples</h2>',"<div>",previews,"</div>",integration_panel,resolution_panel,
    if (any(table(ids)<10)) "<aside>Some clusters have fewer than ten cells. Interpret rankings cautiously.</aside>",
    '<h2>Cluster composition</h2><a href="tables/cluster_composition.tsv">Download table</a>',
    html_table(composition),notes))
  files <- list.files(dest,recursive=TRUE,all.files=TRUE,no..=TRUE)
  saveRDS(setNames(file.size(file.path(dest,files)),files),file.path(dest,".products.rds"))
  comparison_row(name,sample_id,cfg,object,export,report)
}
publish <- function(plan, selection, samples, state, tx, opt, runtime) {
  run <- tx$run
  state$qc <- fallback(state$qc,list())
  state$qc[names(plan$branches)] <- lapply(plan$branches,"[[","qc")
  state$qc <- state$qc[intersect(names(state$qc), names(selection$doc$analyses))]
  state$qc_artifacts <- fallback(state$qc_artifacts,list())
  state$qc_signatures <- fallback(state$qc_signatures,list())
  for (name in names(plan$branches)) {
    state$qc_artifacts[[name]] <- branch_artifacts(plan,list(qc=plan$branches[[name]]$qc))
    state$qc_signatures[[name]] <- analysis_signature(selection$configs[[name]],samples,plan$sources)
  }
  shared <- length(unique(vapply(state$qc,hash,""))) == 1
  staged <- list()
  script <- vapply(c("publish.R","compare.R","labels.R","validation.R","composition.R","suggestions.R"),function(f) identify(file.path(home,"R",f))$sha,"")
  if (is.null(opt$until) && !file.exists("results/.cellsnake-index") &&
      any(file.exists(file.path("results",c("index.html","comparison.tsv","agreement.tsv")))))
    fail("Refusing to overwrite unmanaged comparison files")
  for (name in names(plan$branches)) {
    b <- plan$branches[[name]]
    if (is.null(b$preprocess) && is.null(b$units)) next
    cfg <- selection$configs[[name]]
    if (cfg$annotation$method!="none") b <- bind_overrides(b,name,state$manual[[name]])
    previous <- publication(name)
    deliver <- delivery(cfg,opt,previous)
    export <- deliver$export
    report <- deliver$report
    if (name == "qc") fail("The analysis name qc is reserved for quality reports")
    target <- file.path("results",name)
    key <- hash(list(script,b,samples$metadata,cfg,export,report))
    marker <- file.path(target,".cellsnake-analysis")
    if (dir.exists(target) && !file.exists(marker) &&
        !identical(list.files(target,all.files=TRUE,no..=TRUE),"qc"))
      fail("Refusing to replace unmanaged folder ",target)
    independent <- !is.null(b$units)
    if (file.exists(marker) && identical(readLines(marker),key) &&
        file.exists(file.path(target,".summary.rds")) &&
        (!report || file.exists(file.path(target,"report.html")))) {
      if (!independent && unit_complete(target,export,report,cfg$markers$method)) next
      if (independent && products_complete(target,required=cfg$annotation$method!="none") && all(vapply(names(b$units),function(id)
        unit_complete(file.path(target,"samples",id),export,report,cfg$markers$method),logical(1)))) next
    }
    stage <- file.path(run,"publish",name)
    rows <- if (independent) {
      independent_outputs(b,samples$metadata,cfg,name,target,stage,runtime,export,report,script)
    } else assemble(b,samples$metadata,cfg,name,stage,runtime,export,report)
    signature <- state$qc_signatures[[name]]
    if (identical(previous$signature,signature) &&
        setequal(previous$artifacts,branch_artifacts(plan,b))) {
      for (path in published_units(target,rows)) {
        plots <- file.path(path,"plots")
        dest <- paste0(stage,substring(path,nchar(target)+1L))
        if (dir.exists(plots) && !dir.exists(file.path(dest,"plots")) &&
            !file.copy(plots,dest,recursive=TRUE,copy.date=TRUE))
          fail("Could not retain gene plots")
      }
    }
    saveRDS(list(rows=rows,signature=signature,artifacts=branch_artifacts(plan,b)),file.path(stage,".summary.rds"))
    writeLines(key,file.path(stage,".cellsnake-analysis"))
    staged[[target]] <- stage
  }
  qc <- if (shared) list("results/qc"=state$qc[[1]]) else
    setNames(state$qc,file.path("results",names(state$qc),"qc"))
  for (target in names(qc)) {
    key <- hash(list(script,qc[[target]]))
    stamp <- file.path(target,".cellsnake-qc")
    if (dir.exists(target) && !file.exists(stamp)) fail("Unmanaged QC folder: ",target)
    parent <- staged[[dirname(target)]]
    if (is.null(parent) && file.exists(stamp) && identical(readLines(stamp),key) &&
        file.exists(file.path(target,"report.html"))) next
    stage <- if (is.null(parent)) tempfile("qc-",run) else file.path(parent,"qc")
    if (!shared) message("QC for ",basename(dirname(target)))
    qc_report(stage,qc[[target]])
    writeLines(key,file.path(stage,".cellsnake-qc"))
    if (is.null(parent)) staged[[target]] <- stage
  }
  for (target in names(staged)) install_product(tx,staged[[target]],target)
  for (old in setdiff(state$published,names(qc))) {
    if (grepl("^results/([A-Za-z0-9][A-Za-z0-9_.-]*/)?qc$",old) &&
        file.exists(file.path(old,".cellsnake-qc"))) install_product(tx,NULL,old)
  }
  project_index(selection$doc,plan,samples,names(qc),tx)
  state$published <- names(qc)
  if (opt$command=="run") state$active <- selection$active
  state$sources <- plan$sources
  state
}

# Only announce committed outputs. QC-only runs can have an older analysis on disk.
show_results <- function(analyses, qc, full) {
  message(if (full) "Analysis complete" else "QC complete")
  if (!full) {
    for (folder in intersect(qc,c("results/qc",file.path("results",analyses,"qc"))))
      message("QC report  ",normalizePath(file.path(folder,"report.html")))
    return(invisible(NULL))
  }
  index <- if (file.exists("results/index.html")) "results/index.html" else "results/comparison.tsv"
  message("Results    ",normalizePath(index))
  for (name in analyses) {
    path <- file.path("results",name)
    rows <- publication(name)$rows
    units <- published_units(path,rows)
    for (i in seq_along(units)) {
      message("  ",name,if (nzchar(rows$sample[i])) paste0("/",rows$sample[i]),"    ",
              rows$cells[i]," cells, ",rows$clusters[i]," clusters")
      if (rows$export[i]) message("  Seurat   ",normalizePath(file.path(units[i],"seurat.rds")))
    }
  }
}
