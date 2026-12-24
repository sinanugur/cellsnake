# Static release checks and optional verification of independent benchmark runs.
home <- normalizePath("cellsnake")
source(file.path(home,"R/config.R"))
release <- readLines(file.path(home,"VERSION"))
stopifnot(length(release)==1L,identical(yaml::read_yaml("CITATION.cff")$version,release),
          any(grepl(paste0('version="',release,'"'),readLines("Dockerfile"),fixed=TRUE)),
          file.access("bin/cellsnake",1)==0L,
          identical(system2("bin/cellsnake","--version",stdout=TRUE),release))
stopifnot(identical(readLines("CHANGELOG.md",n=1L),paste("# CellSnake",release)),
          identical(readLines("docs/v2/release.md",n=1L),paste("# CellSnake",release)),
          all(file.exists(c("tests/suite.R","tools/pbmc22k.R","docs/v2/benchmarks.md"))))
core <- readLines("locks/linux-64.txt")
addon <- readLines("locks/slurm-addon-linux-64.txt")
for (lock in list(core,addon)) {
  stopifnot(identical(lock[2],"@EXPLICIT"),!anyDuplicated(lock),
            all(grepl("^https://conda[.]anaconda[.]org/(conda-forge|bioconda)/(linux-64|noarch)/[^/]+#[0-9a-f]{32}$",
                      lock[-(1:2)])))
}
stopifnot(!any(grepl("slurm|scdblfinder|xgboost",core,ignore.case=TRUE)),
          sum(grepl("/snakemake-executor-plugin-slurm",addon))==2L)
for (spec in yaml::read_yaml("environment.yml")$dependencies) {
  parts <- strsplit(spec,"=",fixed=TRUE)[[1]]
  prefix <- paste0("/",parts[1],"-",if (length(parts)>1L) parts[2] else "")
  stopifnot(any(grepl(prefix,core,fixed=TRUE)))
}
for (profile in c("local","slurm")) {
  settings <- yaml::read_yaml(file.path(home,"profiles",profile,"config.yaml"))
  stopifnot(settings$executor==profile)
}
opt <- parse_cli(c("run","--profile","slurm","--jobs","3"))
stopifnot(opt$jobs==3L,is.null(opt$cores),
          inherits(try(parse_cli(c("run","--jobs","0")),silent=TRUE),"try-error"))
cat("Release metadata, lock, CLI and profiles passed\n")

args <- commandArgs(TRUE)
if (length(args)) {
  suppressPackageStartupMessages(library(SeuratObject))
  baseline <- NULL
  for (rep in 1:3) {
    root <- file.path(args[1],rep)
    path <- file.path(root,"project/results/default")
    obj <- readRDS(file.path(path,"seurat.rds"))
    stopifnot(validObject(obj),ncol(obj)==120L,nrow(obj)==160L,
              read.csv(file.path(root,"rerun.csv"))$scheduled==0L)
    snapshot <- list(cells=colnames(obj),cluster=as.character(Idents(obj)),
                     umap=Embeddings(obj,"umap"),
                     markers=readLines(file.path(path,"tables/ranked_markers.tsv")))
    if (is.null(baseline)) baseline <- snapshot
    stopifnot(isTRUE(all.equal(snapshot,baseline,tolerance=1e-8)))
  }
  cat("Three independent projects agree on cell IDs, cluster labels, UMAP and marker rows\n")
}
