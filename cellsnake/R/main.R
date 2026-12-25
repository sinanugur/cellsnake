# Keep user paths relative to the calling directory until the project is selected.
main <- function(opt) {
  if (opt$command=="refs") return(reference_command(opt))
  if (opt$command=="example") {
    dataset <- fallback(opt$input,"demo")
    if (!dataset %in% c("demo","pbmc")) fail("Choose cellsnake example demo or cellsnake example pbmc.")
    out <- path.expand(fallback(opt$outdir,paste0(dataset,"-input")))
    source(file.path(home,"R/examples.R"),local=TRUE)
    if (dataset=="pbmc" && offline_mode()) fail("The PBMC example needs network access. Try cellsnake example demo.")
    if (dataset=="demo") demo_counts(out) else pbmc_counts(out)
    input <- if (dataset=="demo") out else file.path(out,"samples.csv")
    message("Example ready. Try cellsnake run ",shQuote(input)," -o study")
    return(invisible(NULL))
  }
  if (opt$command == "doctor") {
    cat("cellsnake",release,"\n")
    runtime <- versions()
    doctor_references(runtime,isTRUE(opt$verbose))
    if (!nzchar(Sys.which("snakemake"))) fail("Missing Snakemake 9. Activate the Bioconda environment or install the cellsnake[snakemake] extra.")
    snake <- system2("snakemake","--version",stdout=TRUE)
    cat("R",runtime["R"],"| Seurat",runtime["Seurat"],"| Snakemake",snake,"\n")
    if (isTRUE(opt$verbose)) print(runtime)
    core <- setdiff(names(runtime),c(doublet_packages,"SingleR","presto","limma"))
    absent <- core[runtime[core]=="missing"]
    if (length(absent)) fail("Missing core R packages: ",paste(absent,collapse=", "))
    if (!length(snake) || !startsWith(snake[1],"9.") ||
        !all(startsWith(runtime[c("Seurat","SeuratObject")],"5.")))
      fail("cellsnake requires Snakemake 9, Seurat 5 and SeuratObject 5")
    cat("Core ready.\n")
    if (isTRUE(opt$verbose)) cat("scDblFinder",if (any(runtime[doublet_packages]=="missing")) "unavailable (optional)" else "installed","\n")
    return(invisible(NULL))
  }
  if (opt$command=="run") {
    directory <- if (opt$profile %in% c("local","slurm"))
      file.path(home,"profiles",opt$profile) else opt$profile
    if (!dir.exists(directory) || !length(list.files(directory,pattern="^config(-v[0-9]+[+])?[.]ya?ml$")))
      fail("Missing Snakemake profile: ",directory)
    opt$profile <- normalizePath(directory)
    if (isTRUE(opt$verbose)) message("Snakemake profile · ",opt$profile)
  }
  initial <- getwd()
  root <- absolute(fallback(opt$outdir,initial),initial)
  dry <- isTRUE(opt[["dry-run"]])
  materialize <- opt$command %in% c("export","report","plot","annotate")
  writing <- !dry && (opt$command %in% c("run","init") || materialize)
  if (!opt$command %in% c("init","run","history") && !file.exists(file.path(root,"cellsnake.yaml")) &&
      !file.exists(file.path(root,".cellsnake/pending.rds"))) fail("Missing project: ",root)
  if (any(dir.exists(file.path(root,c("analyses","analyses_integrated","results_integrated")))))
    fail("Legacy results detected. Choose a new -o directory.")
  if (opt$command %in% c("init","run") && is.null(opt$input) && is.null(opt$config) &&
      !any(file.exists(file.path(root,c("cellsnake.yaml","samples.csv",pending)))))
    fail("No inputs or saved project found. Try cellsnake run data/ -o study.")
  if (writing || opt$command=="cache") {
    if (writing) dir.create(file.path(root,".cellsnake"),recursive=TRUE,showWarnings=FALSE)
    root <- normalizePath(root,mustWork=TRUE)
    lock <- filelock::lock(file.path(root,".cellsnake/lock"),timeout=0)
    if (is.null(lock)) fail("This project is already running")
    on.exit(filelock::unlock(lock),add=TRUE)
  }
  if (opt$command!="history" && file.exists(file.path(root,pending))) {
    if (!writing) fail("A run is pending. Retry the run to recover before inspection or cleanup.")
    setwd(root)
    rollback()
    setwd(initial)
  }
  if (opt$command=="history") {
    setwd(root)
    return(show_history(opt$name))
  }
  cfg <- file.path(root,"cellsnake.yaml")
  state_file <- file.path(root,".cellsnake","state.rds")
  state <- if (file.exists(state_file)) readRDS(state_file) else list(active="")
  if (opt$command == "init" && file.exists(cfg)) fail("Project already initialized")
  if (opt$command %in% c("config","list")) {
    all <- resolve(yaml::read_yaml(cfg,eval.expr=FALSE))
    if (!is.null(opt$diff)) return(config_diff(all,opt$diff))
    if (opt$command == "list") {
      for (name in names(all)) cat(if (identical(state$active,name)) "*" else " ",name,"\n")
    } else {
      if (!is.null(opt$name) && !opt$name %in% names(all)) fail("Unknown analysis")
      cat(yaml::as.yaml(if (is.null(opt$name)) all else all[[opt$name]]))
    }
    return(invisible(NULL))
  }
  snapshot <- function(path) if (file.exists(path)) identify(path)$sha else NULL
  before <- snapshot(cfg)
  doc <- if (!is.null(opt$config) || file.exists(cfg)) {
    yaml::read_yaml(fallback(opt$config,cfg),eval.expr=FALSE)
  } else if (isTRUE(opt$full)) defaults else list(version=2L,project=defaults$project,
                                                  qc=defaults$qc[c("mode","nmads")])
  if (!is.list(doc)) fail("Expected a YAML configuration mapping")
  doc$version <- fallback(doc$version,2L)
  doc$project$samples <- fallback(doc$project$samples,"samples.csv")
  if (!is.null(opt$species)) doc$project$species <- opt$species
  if (is.null(doc$analyses)) doc$analyses <- setNames(list(mapping()),fallback(opt$name,"default"))
  if (!is.null(opt$input)) {
    if (!file.exists(opt$input)) fail("Input not found: ",opt$input,". Check the path or use a sample sheet.")
    input <- normalizePath(opt$input,mustWork=TRUE)
    if (!dir.exists(input) && grepl("\\.csv$",input,ignore.case=TRUE)) {
      if (!is.null(before) && input != normalizePath(absolute(doc$project$samples,root),mustWork=TRUE))
        fail("Edit project.samples to change the sample sheet")
      doc$project$samples <- input
      state[["source"]] <- NULL
    } else {
      if (!is.null(before) && !identical(state[["source"]],input)) fail("Use the saved inputs or a new -o project")
      state[["source"]] <- input
    }
  }
  resolve(doc)
  sheet <- absolute(doc$project$samples,root)
  sheet_before <- snapshot(sheet)
  if (!is.null(state[["source"]]) && (sheet != file.path(root,"samples.csv") ||
      (is.null(before) && !is.null(sheet_before)))) fail("Discovery requires a new project samples.csv")
  samples <- read_samples(sheet,state[["source"]],isTRUE(opt$verbose))
  previous <- if (!isTRUE(opt$verify)) state$sources
  if (opt$command=="status") {
    paths <- unique(unlist(lapply(samples$rows,"[[","files"),use.names=FALSE))
    sources <- setNames(lapply(paths,function(p) identify(p,previous[[p]])),paths)
    setwd(root)
    return(show_status(resolve(doc),samples,sources,state))
  }
  unchanged <- function() {
    if (!identical(before,snapshot(cfg)) || !identical(sheet_before,snapshot(sheet)))
      fail("Project changed during execution. Rerun to reconcile.")
  }
  if (opt$command=="cache") {
    setwd(root)
    plan <- make_plan(samples,resolve(doc),previous,TRUE,versions())
    unchanged()
    return(cache_usage(plan,state,opt$action=="clean",dry))
  }
  if (writing) {
    setwd(root)
    tx <- begin_run(opt)
    on.exit(if (file.exists(pending)) rollback("failed"),add=TRUE,after=FALSE)
    run <- tx$run
  }
  tryCatch({
    if (opt$command!="init") {
      requested <- opt
      if (opt$command=="plot") requested$format <- NULL
      selection <- select_analyses(doc,requested,state$active)
      changed <- names(Filter(identity,Map(function(x,y) !identical(x,y),
                        resolve(doc),resolve(selection$doc)[names(doc$analyses)])))
      affected <- setdiff(changed,names(selection$configs))
      if (length(affected)) message("Also changes inherited settings of: ",paste(affected,collapse=", "))
      doc <- selection$doc
      full_run <- is.null(opt$until)
      if (opt$command=="run") {
        message("cellsnake ",release,if (dry) "  |  Dry run",if (!full_run) "  |  QC only")
        message("Samples    ",length(samples$rows))
        for (name in names(selection$configs)) {
          cfg_run <- selection$configs[[name]]
          message("Analysis   ",name,if (full_run) paste0("  |  ",cfg_run$analysis$mode,
                  "  |  integration ",cfg_run$integration$method,"  |  resolution ",cfg_run$clustering$resolution))
        }
      }
      runtime <- versions()
      if (writing) saveRDS(list(selection=selection,samples=samples$table,software=runtime,options=opt),
                           file.path(run,"settings.rds"))
      # A cold auto run needs scores before it can name the marker input.
      # All rounds share the transaction, scheduler log and history record.
      for (phase in 1:3) {
        plan <- make_plan(samples,selection$configs,previous,full_run,runtime,root,isTRUE(opt$verify))
        if (writing) saveRDS(plan,file.path(run,"plan.rds"))
        if (materialize || dry) break
        schedule(plan,run,opt)
        if (!plan$pending_selection) break
        if (phase==3L) fail("Could not complete automatic resolution selection")
        unchanged()
        previous <- plan$sources
      }
      for (name in names(plan$branches)) {
        b <- plan$branches[[name]]
        units <- fallback(b$units,list(b))
        for (i in seq_along(units)) {
          choice <- attr(units[[i]],"selection")
          if (is.null(choice)) next
          message("Selected   ",name,if (!is.null(b$units)) paste0("/",names(units)[i]),
                  "  |  resolution ",choice$resolution)
          for (note in choice$warnings) message("  ",note)
        }
      }
      if (materialize) {
        setwd(root)
        for (name in names(plan$branches)) {
          b <- plan$branches[[name]]
          config <- selection$configs[[name]]
          path <- file.path("results",name)
          record <- publication(name)
          signature <- analysis_signature(config,samples,plan$sources)
          if (is.null(record) || !identical(record$signature,signature))
            fail("Missing or outdated analysis ",name,". Run it first with cellsnake run --name ",name)
          if (any(vapply(fallback(b$units,list(b)),function(u)
              !is.null(u$stability) && is.null(u$cluster),logical(1)))) {
            message(name," missing cached stages: stability")
            if (!dry) fail("Run cellsnake run --name ",name," to repair the cache")
            next
          }
          if (!setequal(record$artifacts,branch_artifacts(plan,b)))
            fail("Cached software or workflow differs for ",name,". Refresh it with cellsnake run --name ",name)
          required <- unique(unlist(b,use.names=FALSE))
          if (opt$command=="plot") {
            units <- fallback(b$units,list(b))
            required <- unique(unlist(lapply(units,function(u) c(u$preprocess,u$embedding)),use.names=FALSE))
          }
          missing <- required[!vapply(required,current,logical(1),verify=isTRUE(opt$verify))]
          if (length(missing)) {
            message(name," missing cached stages: ",paste(unique(basename(dirname(missing))),collapse=", "))
            if (!dry) fail("Run cellsnake run --name ",name," to repair the cache")
          } else {
            message(name," · ",opt$command," from cache, 0 numerical jobs")
            if (opt$command=="annotate") {
              if (config$annotation$method=="none") fail("Annotation is disabled. Enable annotation with cellsnake run first.")
              state <- update_overrides(state,name,b,opt)
              if (!dry) saveRDS(state$manual[[name]],file.path(run,"manual.rds"))
            }
            if (opt$command=="plot" && !dry) {
              paths <- published_units(path,record$rows)
              for (i in seq_along(units))
                plot_genes(tx,units[[i]],paths[i],opt$genes,fallback(opt$format,config$output$format))
            }
          }
        }
        if (dry) return(invisible(NULL))
      } else if (dry) {
        if (dir.exists(root)) setwd(root) else plan$jobs <- lapply(plan$jobs,function(job) {
          job$dest <- file.path(root,job$dest)
          job
        })
        schedule(plan,NULL,opt)
        if (plan$pending_selection) message("Further candidates and markers depend on the stability scores.")
        return(invisible(NULL))
      }
      unchanged()
      if (opt$command!="plot") {
        if (opt$command=="run") message("Preparing results")
        state <- publish(plan,selection,samples,state,tx,opt,runtime)
      }
      for (file in names(plan$sources))
        if (!identical(stamp(file),plan$sources[[file]]$stat)) fail("Input changed during publication: ",file)
    }
    unchanged()
    if (opt$command=="init") saveRDS(list(selection=list(configs=resolve(doc))),file.path(run,"settings.rds"))
    if (!materialize) {
      if (length(samples$added)) {
        staged <- file.path(run,"samples.csv")
        write.csv(samples$table,staged,row.names=FALSE)
        install_product(tx,staged,"samples.csv",editable=TRUE)
      }
      if (is.null(before) || !identical(doc,yaml::read_yaml(cfg,eval.expr=FALSE))) {
        if (!is.null(before) && !file.copy(cfg,file.path(run,"previous.yaml"))) fail("Could not snapshot configuration")
        staged <- file.path(run,"cellsnake.yaml")
        writeLines(yaml::as.yaml(doc,precision=15),staged)
        install_product(tx,staged,"cellsnake.yaml",editable=TRUE)
      }
    }
    if (opt$command!="plot") {
      staged <- file.path(run,"state.rds")
      saveRDS(state,staged)
      install_product(tx,staged,".cellsnake/state.rds")
    }
    commit_run(tx)
    if (opt$command=="init") message("Initialized ",cfg)
    if (opt$command=="run" || opt$command %in% c("report","export","annotate"))
      show_results(names(selection$configs),state$published,full_run)
  },error=function(e) {
    if (writing) writeLines(conditionMessage(e),file.path(run,"error.txt"))
    stop(e)
  })
}
