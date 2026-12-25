hash <- function(value) digest::digest(value, algo = "sha256")
stamp <- function(path) {
  info <- file.info(path)
  if (anyNA(info$size)) fail("Missing file: ", paste(path[is.na(info$size)],collapse=", "))
  unname(c(info$size, as.numeric(info$mtime), as.numeric(info$ctime)))
}
identify <- function(path, previous = NULL) {
  before <- stamp(path)
  if (identical(before, previous$stat)) return(previous)
  value <- digest::digest(file = path, algo = "sha256")
  if (!identical(before, stamp(path))) fail("File changed while reading ",path)
  list(stat = before, sha = value)
}

write_atomic <- function(path, writer) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- tempfile(".write-",dirname(path))
  on.exit(unlink(tmp))
  writer(tmp)
  if (!file.rename(tmp,path)) fail("Cannot publish ",path)
}

valid_receipt <- function(x) {
  files <- names(x)
  is.list(x) && length(files)>0L && !anyNA(files) && !anyDuplicated(files) &&
    all(nzchar(files) & basename(files)==files & !startsWith(files,".")) &&
    !"complete.rds" %in% files && all(vapply(x,function(entry) {
      is.list(entry) && is.character(entry$sha) && length(entry$sha)==1L &&
        grepl("^[0-9a-f]{64}$",entry$sha) && is.numeric(entry$stat) &&
        length(entry$stat)==3L && all(is.finite(entry$stat))
    },logical(1)))
}

current <- function(path, verify) {
  tryCatch({
    receipt <- file.path(path,"complete.rds")
    if (!file.exists(receipt)) return(FALSE)
    expected <- readRDS(receipt)
    valid_receipt(expected) && all(vapply(names(expected),function(file) {
      old <- expected[[file]]
      identical(old$sha,identify(file.path(path,file), if (!verify) old)$sha)
    },logical(1)))
  }, error = function(e) FALSE)
}

doublet_packages <- c("scDblFinder","SingleCellExperiment","SummarizedExperiment","BiocParallel","xgboost")

versions <- function() {
  packages <- c("Matrix","Seurat","SeuratObject","jsonlite","hdf5r","uwot","RcppAnnoy","irlba",
                "digest","yaml","filelock",doublet_packages,"SingleR","presto","limma")
  c(R = as.character(getRversion()),setNames(vapply(packages,function(pkg)
    tryCatch(as.character(packageVersion(pkg)),error=function(e) "missing"),""),packages))
}

# Only group membership determines integration. Renaming group labels leaves the
# geometry unchanged. The original labels still go into the report and object.
confounded <- function(groups,condition) {
  !is.null(condition) && length(unique(condition))>1L &&
    all(rowSums(table(groups,condition)>0L)==1L)
}

integration_groups <- function(cfg, metadata) {
  if (cfg$integration$method=="none") return(NULL)
  key <- cfg$integration$batch
  labels <- metadata[[key]]
  if (is.null(labels) || anyNA(labels) || any(!nzchar(trimws(labels))) ||
      length(unique(labels)) < 2L) fail("Integration requires at least two groups with no missing values in ",key)
  if (cfg$analysis$mode!="joint") fail("Independent mode cannot use integration")
  condition <- metadata[["condition"]]
  if (confounded(labels,condition))
    warning("Each integration group has only one condition. Check for confounding before interpreting results.",
            call.=FALSE)
  setNames(match(labels,unique(labels)),metadata$sample)
}

make_plan <- function(samples, configs, previous, joint, runtime, root=".", verify=FALSE) {
  jobs <- list()
  pending_selection <- FALSE
  pending_references <- character()
  paths <- unique(unlist(lapply(samples$rows,"[[","files"),use.names=FALSE))
  sources <- setNames(lapply(paths,function(p) identify(p,previous[[p]])),paths)
  scripts <- file.path(home,"workflow","scripts")
  files <- list.files(scripts,full.names=TRUE)
  code <- setNames(vapply(files,function(p) identify(p)$sha,""),basename(files))
  add <- function(stage, inputs, settings, packages) {
    script <- if (stage %in% c("preprocess","neighbors","embedding","cluster")) "joint" else stage
    needed <- c("R", packages)
    if (any(runtime[needed]=="missing")) fail("Missing R package: ",paste(needed[runtime[needed]=="missing"],collapse=", "))
    upstream <- if (stage=="import") lapply(sources[inputs],"[[","sha") else inputs
    key_for <- function(params)
      hash(list(stage, code[c("worker.R",paste0(script,".R"))], runtime[needed], upstream, params))
    key <- key_for(settings)
    dest <- file.path(".cellsnake","cache",stage,key)
    if (!is.null(jobs[[key]])) return(dest)
    # A verified shorter run is an optional acceleration, never part of the
    # identity of a longer run. Each iteration has its own deterministic seed.
    if (stage=="stability" && !current(file.path(root,dest),verify)) {
      shorter <- settings
      for (n in rev(seq_len(settings$repetitions-1L))) {
        shorter$repetitions <- n
        path <- file.path(dirname(dest),key_for(shorter))
        if (current(file.path(root,path),verify)) {
          settings$reuse <- path
          break
        }
      }
    }
    if (stage=="annotation") settings$paths <- reference_paths(settings)
    jobs[[key]] <<- list(stage=stage,script=script,inputs=inputs,settings=settings,dest=dest)
    dest
  }
  branches <- lapply(configs,function(cfg) {
    if (cfg$doublets$method=="scdblfinder") {
      for (field in intersect(c("capture","capture_id"),names(samples$metadata))) {
        ids <- trimws(samples$metadata[[field]])
        if (anyDuplicated(ids[nzchar(ids)]))
          fail("scDblFinder requires one input per physical capture. Duplicate ",field," in sample sheet.")
      }
    }
    grouping <- integration_groups(cfg,samples$metadata)
    patterns <- switch(cfg$project$species,
                       human = list("^MT-", "^RP[SL][0-9]", "^HB[ABDEGQZ]"),
                       mouse = list("^mt-", "^Rp[sl][0-9]", "^Hb[ab]-"),
                       custom = list(NULL,NULL,NULL))
    names(patterns) <- c("mito","ribo","hb")
    for (k in names(patterns)) {
      custom <- cfg$qc[[paste0(k,"_pattern")]]
      if (!is.null(custom)) patterns[[k]] <- custom
    }
    parts <- lapply(samples$rows,function(row) {
      extra <- switch(row$kind,h5="hdf5r",rds="SeuratObject",mtx=NULL)
      counts <- add("import",row$files,row[c("sample","kind")],c("Matrix", extra))
      metrics <- add("metrics",counts,list(sample=row$sample,patterns=patterns),"Matrix")
      qc <- cfg$qc[c("mode","nmads",limits)]
      qc[names(row$overrides)] <- row$overrides
      check_qc(qc)
      decisions <- add("decide",metrics,qc,"jsonlite")
      ledger <- decisions
      if (cfg$doublets$method == "scdblfinder") {
        calls <- add("doublets",counts,
                     list(sample=row$sample,seed=cfg$analysis$seed,expected_rate=cfg$doublets$expected_rate),
                     c("Matrix",doublet_packages))
        ledger <- add("doublet_qc",c(decisions,calls),cfg$doublets["action"],"jsonlite")
      }
      # Flag-only annotations are joined at publication, outside the numerical path.
      list(inputs=c(counts, if (cfg$doublets$action=="remove") ledger else decisions), qc=ledger)
    })
    out <- list(qc=setNames(vapply(parts,"[[","","qc"),samples$metadata$sample))
    if (!joint) return(out)
    if (!startsWith(runtime["Seurat"],"5.") || !startsWith(runtime["SeuratObject"],"5."))
      fail("Joint analysis requires Seurat 5 and SeuratObject 5")
    annotation <- annotation_spec(cfg,runtime,samples$rows)
    engine <- c("Seurat","SeuratObject","Matrix")
    seed <- list(seed=cfg$analysis$seed)
    pcs <- c(seed, cfg$reduction["dims"])
    unit <- function(indices) {
      b <- list(qc=out$qc[indices])
      b$preprocess <- add("preprocess",unlist(lapply(parts[indices],"[[","inputs"),use.names=FALSE),
                          c(seed,cfg$normalization,cfg$reduction["npcs"]),c(engine,"irlba"))
      space <- b$preprocess
      if (!is.null(grouping)) {
        b$integration <- add("integration",space,
                            c(pcs,list(method=cfg$integration$method,groups=grouping)),c(engine,"irlba","RcppAnnoy"))
        b$uncorrected <- add("embedding",space,c(pcs,cfg$umap),c(engine,"uwot"))
        space <- b$integration
      }
      b$neighbors <- add("neighbors",space,c(pcs,cfg$neighbors),c(engine,"RcppAnnoy"))
      b$embedding <- add("embedding",space,c(pcs,cfg$umap),c(engine,"uwot"))
      if (!is.null(annotation$skip)) attr(b,"annotation_skip") <- annotation$skip
      primary <- cfg$clustering$resolution
      if (identical(primary,"auto")) {
        b <- auto_partitions(b,cfg$clustering,seed,engine,add,root,verify)
        if (is.null(b$cluster)) {
          pending_selection <<- TRUE
          pending_references <<- union(pending_references,annotation$id)
          return(b)
        }
      } else {
        resolutions <- sort(unique(c(primary,unlist(cfg$clustering$resolutions))))
        keys <- as.character(resolutions)
        if (anyDuplicated(keys)) fail("Resolution values too close to distinguish")
        b$partitions <- setNames(vapply(resolutions,function(r)
          add("cluster",b$neighbors,c(seed,list(resolution=r)),engine),""),keys)
        b$cluster <- b$partitions[[as.character(primary)]]
      }
      if (!is.null(annotation$id))
        b$annotation <- add("annotation",c(b$preprocess,b$cluster),annotation,
                            c("SeuratObject","Matrix","SingleR","hdf5r"))
      marker_settings <- cfg$markers[setdiff(names(cfg$markers),"top_n")]
      if (cfg$markers$method=="fast")
        b$markers <- add("markers",c(b$preprocess,b$cluster),marker_settings,c("SeuratObject","Matrix"))
      if (cfg$markers$method=="wilcox") {
        # Seurat selects an installed accelerator automatically.
        optional <- c("presto","limma")
        b$markers <- add("wilcox",c(b$preprocess,b$cluster),marker_settings,
                         c(engine,optional[runtime[optional]!="missing"]))
      }
      b
    }
    if (cfg$analysis$mode=="joint") return(unit(seq_along(parts)))
    out$units <- setNames(lapply(seq_along(parts),unit),samples$metadata$sample)
    out
  })
  list(jobs=jobs,branches=branches,sources=sources,pending_selection=pending_selection,
       pending_references=pending_references)
}

# The Linux lock contains packages built with different R patch versions.
# Keep warnings about other R series, package versions and scientific results.
patch_warning <- function(line) {
  series <- paste(R.version$major,sub("[.].*$","",R.version$minor),sep=".")
  grepl("package .* was built under R version",line) &&
    grepl(paste0("under R version ",series,"."),line,fixed=TRUE)
}

# Stream the scheduler output to disk. Only show the first start of each stage
# and actionable diagnostics unless the user asks for the complete log.
run_scheduler <- function(args, run, verbose) {
  labels <- c(import="Reading counts",metrics="Measuring cell quality",decide="Filtering cells",
              doublets="Detecting doublets",doublet_qc="Applying doublet settings",
              preprocess="Normalizing counts and computing PCA",integration="Integrating samples",
              neighbors="Building the neighbor graph",embedding="Computing UMAP",
              cluster="Clustering cells",stability="Checking cluster stability",
              annotation="Annotating clusters with SingleR",markers="Ranking markers",wilcox="Testing markers")
  path <- file.path(run,"snakemake.log")
  log <- file(path,"at")
  on.exit(close(log))
  # Every user-supplied argument is quoted once, including paths with spaces.
  stream <- pipe(paste("snakemake",paste(shQuote(args),collapse=" "),"2>&1"),"r")
  on.exit(if (!is.null(stream)) close(stream),add=TRUE)
  seen <- character()
  detail <- NULL
  warning_body <- FALSE
  repeat {
    line <- readLines(stream,n=1L,warn=FALSE)
    if (!length(line)) break
    writeLines(line,log)
    if (verbose) message(line)
    if (grepl("^Error(:| in )",line) && is.null(detail)) detail <- line
    if (verbose) next
    # R prints deferred warnings on the following line, sometimes numbered.
    if (warning_body || grepl("^(Warning:|Wilcoxon backend:|[0-9]+: )",line)) {
      if (!patch_warning(line)) message(line)
    }
    warning_body <- grepl("^Warning messages?:$",line)
    if (!grepl("^Job [0-9]+: cellsnake · ",line)) next
    stage <- strsplit(line," · ",fixed=TRUE)[[1]][2]
    if (stage %in% names(labels) && !stage %in% seen) {
      message("  ",labels[[stage]])
      seen <- c(seen,stage)
      flush(log)
    }
  }
  status <- close(stream)
  stream <- NULL
  if (status != 0L) fail(fallback(detail,"Snakemake failed."),"\nSee ",normalizePath(path))
}

schedule <- function(plan, run, opt) {
  jobs <- plan$jobs
  targets <- vapply(jobs,"[[","","dest")
  history <- file.path(run,"schedule.rds")
  earlier <- if (!is.null(run) && file.exists(history)) readRDS(history)
  # Avoid hashing the same large inputs and graphs again during refinement.
  fresh <- !names(jobs) %in% names(earlier)
  valid <- vapply(names(jobs),function(id)
    current(targets[[id]],isTRUE(opt$verify) && !id %in% names(earlier)),logical(1))
  if (!is.null(run)) saveRDS(c(earlier,valid[fresh]),history)
  if (!is.null(earlier) && all(valid)) return(invisible(NULL))
  verbose <- isTRUE(opt$verbose)
  if (verbose || isTRUE(opt[["dry-run"]])) {
    stages <- vapply(jobs,"[[","","stage")
    for (stage in unique(stages)) {
      hits <- valid[stages == stage]
      message(stage, ": ",sum(hits)," cached, ",sum(!hits)," scheduled")
    }
  } else if (all(valid)) {
    message("All numerical results are up to date")
  } else if (any(valid)) {
    message("Reusing ",sum(valid)," of ",length(valid)," computations")
  }
  # Preflight cold auto-resolution runs before paying for graph stability.
  # An already completed prediction needs no external reference files.
  if (is.null(earlier)) {
    for (name in names(plan$branches)) {
      branch <- plan$branches[[name]]
      note <- attr(fallback(branch$units,list(branch))[[1]],"annotation_skip")
      if (!is.null(note)) message("Annotation skipped · ",name," · ",note)
    }
  }
  needed <- Filter(function(job) job$stage=="annotation",jobs[!valid])
  ids <- union(plan$pending_references,vapply(needed,function(job) job$settings$id,""))
  for (id in ids) {
    spec <- references[[id]]
    message("SingleR    ",spec$species," · ",id," ",spec$version," · ",reference_status(spec))
    if (!isTRUE(opt[["dry-run"]])) fetch_reference(id,isTRUE(opt$offline) || offline_mode())
  }
  if (isTRUE(opt[["dry-run"]]) || all(valid)) return(invisible(NULL))
  for (id in names(jobs)[!valid]) {
    dest <- jobs[[id]]$dest
    if (dir.exists(dest) && !file.rename(dest,file.path(run,paste0("invalid-",id))))
      fail("Could not quarantine ",dest)
  }
  # Only job dependencies pass through Snakemake. R reads the full plan directly.
  manifest <- list(plan=file.path(run,"plan.rds"), targets=as.list(unname(targets)),
                   inputs=lapply(jobs,function(job) as.list(unname(job$inputs))))
  file <- file.path(run,"dag.json")
  jsonlite::write_json(manifest,file,auto_unbox=TRUE)
  args <- c("--snakefile",file.path(home,"workflow","Snakefile"),
            "--profile",opt$profile,
            if (!is.null(opt$cores)) c("--cores",opt$cores),
            if (!is.null(opt$jobs)) c("--jobs",opt$jobs),
            "--rerun-incomplete","--configfile",file,"--nocolor",
            if (verbose) "--printshellcmds")
  run_scheduler(args,run,verbose)
  for (f in names(plan$sources))
    if (!identical(plan$sources[[f]]$stat,stamp(f))) fail("Input changed during execution: ",f)
}
