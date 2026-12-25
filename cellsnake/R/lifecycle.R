# A single writer owns the project lock. Journal each replacement before either
# rename. Moving the journal into history is the commit point for the entire run.
pending <- ".cellsnake/pending.rds"

move_path <- function(from,to) {
  dir.create(dirname(to),recursive=TRUE,showWarnings=FALSE)
  if (!file.rename(from,to)) fail("Cannot move ",from," to ",to)
}

begin_run <- function(opt) {
  tx <- new.env(parent=emptyenv())
  tx$run <- file.path(".cellsnake/history",format(Sys.time(),"%Y%m%dT%H%M%OS6",tz="UTC"))
  if (!dir.create(tx$run,recursive=TRUE)) fail("Could not start history record")
  tx$moves <- list()
  saveRDS(opt,file.path(tx$run,"request.rds"))
  writeLines("running",file.path(tx$run,"status"))
  write_atomic(pending,function(p) saveRDS(list(run=tx$run,moves=list()),p))
  tx
}

install_product <- function(tx,source,target,editable=FALSE) {
  if (is.null(source) && !file.exists(target)) return(invisible(NULL))
  if (!is.null(source) && !file.exists(source)) fail("Missing staged output ",source)
  backup <- file.path(tx$run,paste0("previous-",length(tx$moves)+1L))
  entry <- list(target=target,backup=backup,source=source,existed=file.exists(target),
                editable=editable,sha=if (editable) identify(source)$sha)
  tx$moves <- append(tx$moves,list(entry))
  write_atomic(pending,function(p) saveRDS(list(run=tx$run,moves=tx$moves),p))
  if (entry$existed) move_path(target,backup)
  if (!is.null(source)) move_path(source,target)
}

rollback <- function(reason="interrupted") {
  if (!file.exists(pending)) return(invisible(NULL))
  log <- readRDS(pending)
  for (m in rev(log$moves)) {
    # A restored backup is already final, even if recovery itself was interrupted.
    if (m$existed && !file.exists(m$backup)) next
    if (file.exists(m$target)) {
      if (isTRUE(m$editable) && !identical(identify(m$target)$sha,m$sha)) {
        message("Keeping concurrent edit to ",m$target,". Prior version in ",log$run)
        next
      }
      if (is.null(m$source) || file.exists(m$source)) fail("Recovery conflict at ",m$target)
      move_path(m$target,m$source)
    }
    if (m$existed) move_path(m$backup,m$target)
  }
  writeLines(reason,file.path(log$run,"status"))
  move_path(pending,file.path(log$run,"rolled-back.rds"))
  message("Rolled back ",basename(log$run)," (",reason,")")
}

commit_run <- function(tx) {
  writeLines("complete",file.path(tx$run,"status"))
  move_path(pending,file.path(tx$run,"committed.rds"))
}

show_history <- function(name) {
  cat("run_utc\tstatus\tcommand\tanalyses\tdetail\n")
  for (dir in list.dirs(".cellsnake/history",recursive=FALSE)) {
    read <- function(path) {
      file <- file.path(dir,path)
      if (file.exists(file)) readRDS(file)
    }
    settings <- read("settings.rds")
    request <- fallback(read("request.rds"),settings$options)
    selected <- names(settings$selection$configs)
    if (!length(selected)) selected <- request$name
    if (!is.null(name) && !name %in% selected) next
    status <- file.path(dir,"status")
    error <- file.path(dir,"error.txt")
    detail <- if (file.exists(error)) paste(readLines(error),collapse=" ") else
      paste(if (!is.null(request$from)) paste("from",request$from),
            if (!is.null(request$until)) "QC only",
            if (isTRUE(request[["no-export"]])) "no export",
            if (isTRUE(request[["no-report"]])) "no report",
            if (length(request$genes)) paste(request$genes,collapse=","))
    jobs <- read("schedule.rds")
    if (length(jobs)) detail <- paste(detail,sum(jobs),"cached,",sum(!jobs),"scheduled")
    cat(basename(dir),if (file.exists(status)) readLines(status,n=1L) else "interrupted",
        request$command,paste(selected,collapse=","),trimws(detail),sep="\t")
    cat("\n")
  }
}

config_diff <- function(configs,pair) {
  if (!all(pair %in% names(configs))) fail("Unknown analysis in --diff")
  a <- configs[[pair[1]]]
  b <- configs[[pair[2]]]
  fmt <- function(x) as.character(jsonlite::toJSON(x,auto_unbox=TRUE,null="null",digits=NA))
  cat("setting",pair,sep="\t")
  cat("\n")
  for (section in setdiff(names(a),"version"))
    for (key in names(a[[section]])) {
      x <- a[[section]][[key]]
      y <- b[[section]][[key]]
      if (!identical(x,y)) {
        cat(paste(section,key,sep="."),fmt(x),fmt(y),sep="\t")
        cat("\n")
      }
    }
}

# Include per-sample overrides and the association between samples and files.
analysis_signature <- function(config,samples,sources) {
  if (!identical(config$clustering$resolution,"auto")) config$clustering$auto <- NULL
  inputs <- lapply(samples$rows,function(row)
    list(sample=row$sample,kind=row$kind,overrides=row$overrides,
         hashes=unname(lapply(sources[row$files],"[[","sha"))))
  hash(list(config,samples$metadata,inputs))
}

published_units <- function(path,rows) {
  if (rows$mode[1]=="joint") path else file.path(path,"samples",rows$sample)
}

freshness <- function(record,path,signature) {
  if (is.null(record)) return("missing")
  if (!identical(record$signature,signature)) return("outdated")
  rows <- record$rows
  units <- published_units(path,rows)
  if (!file.exists(file.path(path,".cellsnake-analysis")) ||
      (any(rows$report) && !file.exists(file.path(path,"report.html"))) ||
      (rows$mode[1]=="independent" && !products_complete(path)) ||
      !all(vapply(seq_along(units),function(i)
        unit_complete(units[i],rows$export[i],rows$report[i],rows$markers[i]),logical(1))))
    return("incomplete")
  "current"
}

publication <- function(name) {
  path <- file.path("results",name,".summary.rds")
  if (file.exists(path)) readRDS(path)
}

show_status <- function(configs,samples,sources,state) {
  cat("analysis\tstatus\texport_on_disk\treport_on_disk\n")
  for (name in names(configs)) {
    path <- file.path("results",name)
    rec <- publication(name)
    sig <- analysis_signature(configs[[name]],samples,sources)
    status <- freshness(rec,path,sig)
    if (is.null(rec) && !is.null(state$qc[[name]]))
      status <- if (identical(state$qc_signatures[[name]],sig)) "qc-only" else "outdated"
    present <- function(file) !is.null(rec) &&
      all(file.exists(file.path(published_units(path,rec$rows),file)))
    cat(name,status,present("seurat.rds"),present("report.html"),sep="\t")
    cat("\n")
  }
}

# Follow upstream paths including those that are not exposed in a branch (e.g.
# import, metrics and doublet calls). Count each directory once per analysis.
branch_artifacts <- function(plan,branch) {
  paths <- unique(unname(unlist(branch,use.names=FALSE)))
  frontier <- paths
  while (length(frontier)) {
    jobs <- plan$jobs[basename(frontier)]
    parents <- unlist(lapply(jobs,function(j) if (j$stage!="import") j$inputs),use.names=FALSE)
    frontier <- setdiff(parents,paths)
    paths <- c(paths,frontier)
  }
  paths
}

cache_usage <- function(plan,state,clean,dry) {
  roots <- lapply(plan$branches,function(b) branch_artifacts(plan,b))
  protect <- function(name,paths) roots[[name]] <<- union(roots[[name]],paths)
  for (name in names(state$qc)) protect(name,state$qc_artifacts[[name]])
  legacy <- FALSE
  for (name in list.dirs("results",full.names=FALSE,recursive=FALSE)) {
    record <- publication(name)
    if (is.null(record)) next
    if (is.null(record$artifacts)) legacy <- TRUE
    protect(name,record$artifacts)
  }
  # Older projects only stored the parent edges in the execution plans.
  if (legacy || length(setdiff(names(state$qc),names(state$qc_artifacts)))) {
    message("Protecting pre-lifecycle plans for older publications")
    for (dir in list.dirs(".cellsnake/history",recursive=FALSE)) {
      path <- file.path(dir,"plan.rds")
      if (file.exists(path) && !file.exists(file.path(dir,"committed.rds"))) {
        old <- readRDS(path)
        for (name in names(old$branches)) protect(name,branch_artifacts(old,old$branches[[name]]))
      }
    }
  }
  refs <- table(unlist(roots,use.names=FALSE))
  cache <- ".cellsnake/cache"
  stages <- c("import","metrics","decide","doublets","doublet_qc","preprocess","integration",
              "neighbors","embedding","cluster","stability","markers","wilcox","annotation")
  linked <- function(paths) any(nzchar(Sys.readlink(paths),keepNA=TRUE),na.rm=TRUE)
  if (linked(c(".cellsnake",cache))) fail("Refusing a linked cache")
  total <- shared <- reclaim <- 0
  garbage <- character()
  cat("stage\tentries\tbytes\tshared_bytes\treclaimable_bytes\n")
  for (stage in stages) {
    parent <- file.path(cache,stage)
    if (!dir.exists(parent) || linked(parent)) next
    paths <- list.dirs(parent,recursive=FALSE)
    paths <- paths[grepl("^[a-f0-9]{64}$",basename(paths))]
    bytes <- common <- unused <- 0
    count <- 0L
    for (path in paths) {
      if (linked(path)) next
      files <- list.files(path,all.files=TRUE,no..=TRUE,full.names=TRUE)
      if (linked(files) || any(dir.exists(files))) next
      if (!"complete.rds" %in% basename(files)) next
      receipt <- tryCatch(readRDS(file.path(path,"complete.rds")),error=function(e) NULL)
      if (!valid_receipt(receipt) ||
          !setequal(setdiff(basename(files),c("complete.rds",".snakemake_timestamp")),names(receipt))) next
      size <- sum(file.size(files))
      bytes <- bytes + size
      count <- count + 1L
      if (!path %in% names(refs)) {
        garbage <- c(garbage,path)
        unused <- unused + size
      } else if (refs[[path]]>1L) common <- common + size
    }
    cat(stage,count,bytes,common,unused,sep="\t")
    cat("\n")
    total <- total+bytes
    shared <- shared+common
    reclaim <- reclaim+unused
  }
  cat(sprintf("Total %.0f bytes, shared %.0f bytes, reclaimable %.0f bytes\n",total,shared,reclaim))
  if (clean) for (path in garbage) {
    cat(if (dry) "Would remove" else "Removing",path,"\n")
    if (!dry && unlink(path,recursive=TRUE,expand=FALSE)!=0L) fail("Could not clean ",path)
  }
}

# Existing publications and user-requested output controls are independent.
delivery <- function(cfg,opt,previous) {
  export <- cfg$output$export && !isTRUE(opt[["no-export"]])
  report <- cfg$output$report && !isTRUE(opt[["no-report"]])
  if (opt$command %in% c("export","report","annotate")) {
    export <- opt$command=="export" || isTRUE(previous$rows$export[1])
    report <- opt$command=="report" || isTRUE(previous$rows$report[1])
  }
  list(export=export,report=report)
}

gene_index <- function(map,gene) {
  index <- which(map$id==gene)
  if (!length(index)) index <- which(map$symbol==gene | map$feature==gene)
  index
}

plot_genes <- function(tx,branch,path,genes,format) {
  suppressPackageStartupMessages(library(SeuratObject))
  object <- readRDS(file.path(branch$preprocess,"object.rds"))
  xy <- Embeddings(readRDS(file.path(branch$embedding,"umap.rds"))$reduction)
  data <- LayerData(object[["RNA"]],layer="data")
  map <- object[["RNA"]][[]]
  stopifnot(identical(colnames(data),rownames(xy)),identical(rownames(data),rownames(map)))
  for (gene in genes) {
    index <- gene_index(map,gene)
    if (length(index)!=1L) fail("Unknown or ambiguous gene ",gene," in ",path,". Use a unique feature ID.")
    value <- as.numeric(data[index,])
    draw_order <- order(value)
    colors <- hcl.colors(100,"Viridis")
    file <- paste0("gene-",gsub("[^A-Za-z0-9_.-]","_",substr(gene,1,70)),"-",
                   substr(hash(map$id[index]),1,10),".",format)
    target <- file.path(path,"plots",file)
    staged <- tempfile("gene-",tx$run)
    figure(staged,format,function() {
      maximum <- max(value)
      order_max <- if (maximum>0) maximum else 1
      col <- colors[1+floor(99*value/order_max)]
      plot(xy[draw_order,,drop=FALSE],col=col[draw_order],pch=16,cex=min(.9,25/sqrt(nrow(xy))),
           main=gene,sub="RNA · log-normalized expression",bty="n")
      ticks <- if (maximum>0) seq(0,maximum,length.out=5) else 0
      legend("topright",legend=signif(ticks,3),col=colors[1+floor(99*ticks/order_max)],
             pch=16,bty="n")
    })
    install_product(tx,staged,target)
    message("Plot: ",normalizePath(target))
  }
}
