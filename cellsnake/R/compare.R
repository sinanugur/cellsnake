# Partitions share one embedding. Cluster numbers are local to each partition.
partition_tables <- function(partitions, samples, primary) {
  sizes <- lapply(partitions, table)
  summary <- do.call(rbind, lapply(names(sizes), function(res) {
    n <- as.numeric(sizes[[res]])
    data.frame(resolution=res, primary=res == as.character(primary), clusters=length(n),
               smallest=min(n), median=median(n), largest=max(n))
  }))
  composition <- do.call(rbind, lapply(names(partitions), function(res) {
    counts <- table(cluster=partitions[[res]], sample=samples)
    cells <- as.data.frame(counts, responseName="cells")
    data.frame(resolution=res, cells, fraction_of_cluster=as.vector(prop.table(counts,1)))
  }))
  overlap <- do.call(rbind, lapply(seq_len(length(partitions)-1L), function(i) {
    counts <- table(from_cluster=partitions[[i]], to_cluster=partitions[[i+1L]])
    cells <- as.data.frame(counts,responseName="cells")
    result <- data.frame(from_resolution=names(partitions)[i],to_resolution=names(partitions)[i+1L],
                         cells, fraction_from=as.vector(prop.table(counts,1)),
                         fraction_to=as.vector(prop.table(counts,2)))
    result[result$cells > 0,,drop=FALSE]
  }))
  list(summary=summary, composition=composition, overlap=overlap)
}

stability_report <- function(choice,dest,format,report) {
  tab <- choice$summary
  tsv(tab,file.path(dest,"tables/resolution_selection.tsv"))
  tsv(choice$clusters,file.path(dest,"tables/cluster_stability.tsv"))
  curve <- function() {
    par(mar=c(4,4,3,1))
    plot(tab$resolution,tab$stability,ylim=c(0,1),type="b",bty="n",pch=16,
         xlab="Resolution",ylab="Median cluster Jaccard",main=paste("Partition stability · selected",choice$resolution))
    abline(v=choice$resolution,col="#167e75",lty=2)
    points(tab$resolution,tab$stability,pch=19,cex=1.4,
           col=ifelse(tab$selected,"#167e75",ifelse(tab$eligible,"#394960","#b84a24")))
  }
  bars <- function() {
    x <- choice$clusters[choice$clusters$resolution==choice$resolution,]
    par(mar=c(5,4,3,1))
    mids <- barplot(ifelse(is.na(x$jaccard),0,x$jaccard),names.arg=x$cluster,las=2,
                    ylim=c(0,1),border=NA,col=ifelse(x$weak,"#b84a24","#167e75"),
                    ylab="Median Jaccard",main=paste("Clusters at resolution",choice$resolution))
    abline(h=0.6,lty=2)
    missing <- is.na(x$jaccard)
    if (any(missing)) points(mids[missing],rep(.03,sum(missing)),pch=4,col="#b84a24")
  }
  previews <- c(draw_preview(dest,"figures/resolution_stability",format,curve,report),
                draw_preview(dest,"figures/cluster_stability",format,bars,report))
  c("<h2>Automatic resolution selection</h2>",
    "<p>Stability measures recovery of clusters on subsampled neighbor graphs. Check markers and sample composition before interpreting cell types. Crosses indicate insufficient support.</p>",
    if (length(choice$warnings)) paste0("<aside>",esc(choice$warnings),"</aside>"),
    "<div>",previews,"</div>",
    html_table(transform(tab,stability=round(stability,3),isolated_fraction=round(isolated_fraction,3))),
    '<a href="tables/resolution_selection.tsv">Candidate scores</a> · ',
    '<a href="tables/cluster_stability.tsv">Cluster scores</a> · ',
    '<a href="tables/resolution_summary.tsv">Cluster sizes</a> · ',
    '<a href="tables/resolution_composition.tsv">Sample composition</a>',
    if (nrow(tab)>1L) ' · <a href="tables/resolution_overlap.tsv">Adjacent partitions</a>')
}

resolution_report <- function(partitions, meta, primary, coords, dest, format, report, choice=NULL) {
  tab <- partition_tables(partitions,meta$sample,primary)
  tsv(tab$summary,file.path(dest,"tables/resolution_summary.tsv"))
  tsv(tab$composition,file.path(dest,"tables/resolution_composition.tsv"))
  if (!is.null(tab$overlap)) tsv(tab$overlap,file.path(dest,"tables/resolution_overlap.tsv"))
  if (!is.null(choice)) return(stability_report(choice,dest,format,report))
  if (is.null(tab$overlap)) return(NULL)
  previews <- character()
  for (r in names(partitions)) {
    draw <- function() scatter(coords,partitions[[r]],paste("Resolution",r))
    stem <- paste0("figures/resolution_",r)
    previews <- c(previews, draw_preview(dest,stem,format,draw,report))
  }
  c("<h2>Resolution comparison</h2>",
    "<p>Each plot uses the same cells and UMAP. Match clusters by shared cells. Numeric labels can change between resolutions.</p>",
    html_table(tab$summary),
    '<a href="tables/resolution_summary.tsv">Cluster sizes</a> · ',
    '<a href="tables/resolution_composition.tsv">Sample composition</a> · ',
    '<a href="tables/resolution_overlap.tsv">Overlap between adjacent resolutions</a>',
    "<div>",previews,"</div>")
}

draw_preview <- function(dest,stem,format,draw,report,alt=stem) {
  file <- paste0(stem,".",format)
  figure(file.path(dest,file),format,draw)
  if (!report) return(NULL)
  preview <- paste0(stem,".png")
  if (file != preview) figure(file.path(dest,preview),"png",draw)
  sprintf('<a href="%s"><img src="%s" alt="%s"></a>',file,preview,esc(alt))
}

batch_note <- function(cfg,metadata) {
  if (cfg$integration$method!="none" && cfg$integration$batch %in% names(metadata) && confounded(metadata[[cfg$integration$batch]],metadata[["condition"]]))
    return("Each integration group has only one condition. Review possible confounding before interpreting the corrected embedding.")
  NULL
}

# Compare partitions up to relabeling. Count cell pairs using the contingency
# matrix without constructing a cells-by-cells co-membership matrix.
adjusted_rand <- function(a,b) {
  stopifnot(length(a) == length(b),length(a) > 1L,!anyNA(a),!anyNA(b))
  counts <- table(a,b)
  pairs <- function(n) sum(choose(n,2))
  x <- pairs(rowSums(counts))
  y <- pairs(colSums(counts))
  expected <- x*y/choose(length(a),2)
  scale <- (x+y)/2 - expected
  if (scale == 0) return(1) # both partitions constant or both all singletons
  (pairs(counts)-expected)/scale
}

agreement_table <- function(rows,prefix) {
  eligible <- which(rows$status == "current")
  sets <- split(eligible,rows$cell_set[eligible])
  result <- lapply(sets,function(idx) {
    if (length(idx)<2L) return(NULL)
    partitions <- lapply(idx,function(i)
      readRDS(file.path("results",prefix[i],".partition.rds")))
    pairs <- combn(seq_along(idx),2)
    scores <- apply(pairs,2,function(p) adjusted_rand(partitions[[p[1]]],partitions[[p[2]]]))
    labels <- sub("/$","",prefix[idx])
    data.frame(first=labels[pairs[1,]],second=labels[pairs[2,]],
               cells=rows$cells[idx[1]],adjusted_rand=scores)
  })
  do.call(rbind,result)
}

# Store only small comparison rows alongside a completed analysis. Indexing never
# needs to deserialize Seurat objects, including for previously published names.
comparison_row <- function(name, sample, cfg, object, export, report) {
  ids <- Idents(object)
  data.frame(analysis=name, sample=sample, mode=cfg$analysis$mode,
             integration=cfg$integration$method, markers=cfg$markers$method,
             doublets=if (cfg$doublets$method=="none") "none" else cfg$doublets$action,
             batch=if (cfg$integration$method=="none") "" else cfg$integration$batch,
             resolution=object@misc$cellsnake$effective$resolution, cells=length(ids),
             clusters=nlevels(ids), smallest=min(table(ids)), largest=max(table(ids)),
             cell_set=hash(sort(colnames(object),method="radix")), export=export, report=report)
}

comparison_html <- function(rows, prefix, context) {
  columns <- c("analysis","sample","mode","integration","batch","markers","doublets","resolution","cells","clusters","smallest","largest")
  if ("status" %in% names(rows)) columns <- c(columns,"status")
  cards <- lapply(seq_len(nrow(rows)),function(i) {
    row <- rows[i,]
    path <- prefix[i]
    title <- if (row$mode=="independent") paste(row$analysis,row$sample,sep=" / ") else row$analysis
    c('<section style="display:inline-block;vertical-align:top;width:48%;min-width:min(100%,320px)">',
      sprintf("<h3>%s</h3>",esc(title)),
      sprintf("<p>%s · resolution %s · %d clusters</p>",row$integration,row$resolution,row$clusters),
      if (row$report) sprintf(paste0('<a href="%sreport.html">',
          '<img class="clusters" style="width:100%%" src="%sfigures/umap_clusters.png" alt="Clusters for %s">',
          '<img class="samples" style="width:100%%" src="%sfigures/umap_samples.png" alt="Samples for %s"></a>'),
          path,path,esc(title),path,esc(title)),
      if (row$report) sprintf('<a href="%sreport.html">Analysis report</a> · ',path),
      sprintf('<a href="%stables/resolution_summary.tsv">Resolutions</a>',path),
      if (row$export) sprintf(' · <a href="%sseurat.rds">Seurat RDS</a>',path),"</section>")
  })
  c(context,'<p><a href="comparison.tsv">Download comparison</a></p>',
    if (length(unique(rows$cell_set))>1L)
      "<aside>Cell sets differ across results. Compare counts and cluster sizes in that context.</aside>",
    "<p>Each analysis has its own cluster labels. UMAP axes from separate fits are not aligned.</p>",
    html_table(rows[,columns,drop=FALSE]),
    '<h2>UMAP comparison</h2>',
    '<style>section img.samples{display:none}#sample-view:checked ~ section img.samples{display:inline}#sample-view:checked ~ section img.clusters{display:none}</style>',
    '<input type="checkbox" id="sample-view"> <label for="sample-view">Color by sample instead of cluster</label><br>',
    unlist(cards))
}

# A compact publication record keeps project comparisons independent of caches.
project_index <- function(doc, plan, samples, qc_paths, tx) {
  configs <- resolve(doc)
  summaries <- lapply(names(configs),function(name) {
    path <- file.path("results",name,".summary.rds")
    if (!file.exists(path)) return(NULL)
    record <- readRDS(path)
    signature <- analysis_signature(configs[[name]],samples,plan$sources)
    if (is.null(record$rows$markers)) record$rows$markers <- "unknown"
    if (is.null(record$rows$doublets)) record$rows$doublets <- "none"
    record$rows$status <- freshness(record,dirname(path),signature)
    record$rows
  })
  rows <- do.call(rbind,summaries)
  if (is.null(rows)) return()
  directory <- file.path(tx$run,"index")
  dir.create(directory)
  index <- file.path(directory,"index.html")
  table <- file.path(directory,"comparison.tsv")
  owned <- file.path(directory,".cellsnake-index")
  products <- c("index.html","comparison.tsv","agreement.tsv",".cellsnake-index")
  if (!file.exists("results/.cellsnake-index") && any(file.exists(file.path("results",products))))
    fail("Refusing to overwrite unmanaged comparison files")
  prefix <- paste0(rows$analysis,"/",ifelse(rows$mode=="joint","",paste0("samples/",rows$sample,"/")))
  agreement <- file.path(directory,"agreement.tsv")
  scores <- agreement_table(rows,prefix)
  if (!is.null(scores)) write_atomic(agreement,function(tmp) tsv(scores,tmp))
  write_atomic(table,function(tmp) tsv(rows,tmp))
  if (any(rows$report)) {
    qc <- sub("^results/","",qc_paths)
    context <- c(sprintf('<a href="%s/report.html">%s</a> ',qc,qc),
                 if (any(rows$status!="current"))
                   "<aside>Outdated rows use earlier settings or inputs. Rerun those analyses to refresh.</aside>")
    independent <- unique(rows$analysis[rows$mode=="independent" & rows$report])
    if (length(independent))
      context <- c(context,"<h2>Independent sample summaries</h2>",
                   sprintf('<a href="%s/report.html">%s · all samples</a> ',independent,esc(independent)))
    warnings <- unique(unlist(lapply(configs[intersect(unique(rows$analysis),names(configs))],
                                    batch_note,metadata=samples$metadata)))
    if (length(warnings)) context <- c(context,paste0("<aside>",esc(warnings),"</aside>"))
    if (!is.null(scores)) {
      scores$adjusted_rand <- round(scores$adjusted_rand,3)
      context <- c(context,"<h2>Cluster agreement</h2>",
                   '<p>Adjusted Rand index for current results with identical cell IDs. A score of 1 indicates matching partitions up to relabeling. Agreement alone does not measure biological quality. <a href="agreement.tsv">Download scores</a></p>',
                   html_table(scores))
    }
    write_atomic(index,function(tmp) html(tmp,"Project comparison",comparison_html(rows,prefix,context)))
  }
  writeLines(release,owned)
  for (product in products) {
    staged <- file.path(directory,product)
    install_product(tx,if (file.exists(staged)) staged,file.path("results",product))
  }
}

marker_file <- function(method) {
  switch(method, fast="tables/ranked_markers.tsv", wilcox="tables/wilcox_markers.tsv", none=NULL)
}

unit_complete <- function(path, export, report, method) {
  products <- c(".partition.rds","parameters.yaml","tables/metadata.tsv","tables/cluster_composition.tsv",
                "tables/resolution_summary.tsv","tables/resolution_composition.tsv",
                marker_file(method), if (export) "seurat.rds",
                if (report) c("report.html","figures/umap_clusters.png"))
  all(file.exists(file.path(path,products))) && products_complete(path)
}

products_complete <- function(path,required=FALSE) {
  manifest <- file.path(path,".products.rds")
  if (!file.exists(manifest)) return(!required)
  sizes <- tryCatch(readRDS(manifest),error=function(e) NULL)
  length(sizes)>0 && identical(unname(sizes),file.size(file.path(path,names(sizes))))
}

independent_outputs <- function(branch, metadata, cfg, name, target, stage, runtime, export, report, script) {
  parent <- file.path(stage,"samples")
  dir.create(parent,recursive=TRUE)
  rows <- lapply(names(branch$units),function(sample) {
    b <- branch$units[[sample]]
    labels <- metadata[metadata$sample==sample,,drop=FALSE]
    rownames(labels) <- NULL
    path <- file.path(parent,sample)
    old <- file.path(target,"samples",sample)
    stamp <- file.path(old,".unit.rds")
    key <- hash(list(script,b,labels,cfg,export,report))
    if (file.exists(stamp) && unit_complete(old,export,report,cfg$markers$method)) {
      previous <- readRDS(stamp)
      if (identical(key,previous$key)) {
        if (!file.copy(old,parent,recursive=TRUE,copy.date=TRUE)) fail("Cannot reuse ",old)
        return(previous$row)
      }
    }
    row <- assemble(b,labels,cfg,name,path,runtime,export,report,sample)
    saveRDS(list(key=key,row=row),file.path(path,".unit.rds"))
    row
  })
  rows <- do.call(rbind,rows)
  tsv(rows,file.path(stage,"comparison.tsv"))
  writeLines(yaml::as.yaml(cfg),file.path(stage,"parameters.yaml"))
  panel <- NULL
  if (cfg$annotation$method!="none") {
    dir.create(file.path(stage,"tables"))
    dir.create(file.path(stage,"figures"))
    counts <- independent_counts(parent,names(branch$units))
    panel <- composition_report(counts,metadata,stage,cfg$output$format,report)
    if (report) panel <- c(suggestion_panel(sample_step(counts,metadata)),panel)
    files <- unlist(lapply(c("tables","figures"),function(dir)
      file.path(dir,list.files(file.path(stage,dir)))))
    saveRDS(setNames(file.size(file.path(stage,files)),files),file.path(stage,".products.rds"))
  }
  if (report) html(file.path(stage,"report.html"),paste(name,"· Independent samples"),
                   comparison_html(rows,paste0("samples/",rows$sample,"/"),
                                   c("<p>Each sample was processed and clustered separately. Compare matching cell type labels across samples with care.</p>",panel)))
  rows
}
