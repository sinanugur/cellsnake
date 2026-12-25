# Snakemake owns parallelism. Limit numerical libraries inherited by R workers.
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1",BLIS_NUM_THREADS="1",RCPP_PARALLEL_NUM_THREADS="1")
# Rscript escapes spaces in the --file argument on Unix.
script <- sub("^--file=", "",grep("^--file=",commandArgs(),value=TRUE)[1])
entry <- normalizePath(gsub("~+~"," ",script,fixed=TRUE),mustWork=TRUE)
home <- dirname(dirname(entry))
release <- readLines(file.path(home,"VERSION"),n=1L)
tryCatch({
  # The only data sent by the launcher is a small mapping of CLI arguments.
  for (pkg in c("jsonlite","yaml")) {
    if (!requireNamespace(pkg,quietly=TRUE))
      stop("Missing R package ",pkg,". Activate the cellsnake Bioconda environment.",call.=FALSE)
  }
  for (module in c("config","inputs","cache","resolution","compare","labels","composition","suggestions","publish","lifecycle","main"))
    source(file.path(home,"R",paste0(module,".R")))
  options_cli <- normalize_options(jsonlite::fromJSON(commandArgs(trailingOnly=TRUE)[[1]]))
  withCallingHandlers(main(options_cli),warning=function(w) {
    if (!isTRUE(options_cli$verbose) && patch_warning(conditionMessage(w)))
      invokeRestart("muffleWarning")
  })
}, error=function(e) { message("cellsnake: ",conditionMessage(e)); quit(status=1L) })
