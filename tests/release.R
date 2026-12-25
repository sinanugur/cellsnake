# Static release checks and optional verification of independent benchmark runs.
home <- normalizePath("cellsnake")
source(file.path(home,"R/config.R"))
source("tests/cli.R")
release <- readLines(file.path(home,"VERSION"))
cit <- yaml::read_yaml("CITATION.cff")
stopifnot(length(release)==1L,identical(cit$title,"cellsnake"),identical(cit$version,release),
          any(grepl(paste0('version="',release,'"'),readLines("Dockerfile"),fixed=TRUE)),
          file.access("bin/cellsnake",1)==0L,
          identical(system2("bin/cellsnake","--version",stdout=TRUE),release))
stopifnot(identical(readLines("CHANGELOG.md",n=1L),paste("# cellsnake",release)),
          identical(readLines("docs/v2/release.md",n=1L),paste("# cellsnake",release)),
          all(file.exists(c("tests/suite.R","cellsnake/R/examples.R","docs/v2/benchmarks.md",
                            "examples/config.yaml","examples/metadata.csv","docs/_static/cellsnake-logo-blue-small.png"))))
sheet <- read.csv("examples/metadata.csv")
stopifnot(all(dir.exists(file.path("examples",sheet$path))))
stopifnot(identical(parse_cli("example")$command,"example"),
          isTRUE(parse_cli(c("doctor","--verbose"))$verbose))
demo <- tempfile("demo inputs ")
stopifnot(system2("bin/cellsnake",c("example","-o",shQuote(demo)))==0L,
          all(file.exists(file.path(demo,c("A","B"),"matrix.mtx"))))
before <- readLines(file.path(demo,"A/matrix.mtx"))
stopifnot(system2("bin/cellsnake",c("example","-o",shQuote(demo)),stderr=FALSE)!=0L,
          identical(before,readLines(file.path(demo,"A/matrix.mtx"))))
overview <- system2("bin/cellsnake","--help",stdout=TRUE)
options_help <- system2("bin/cellsnake",c("run","--help"),stdout=TRUE)
stopifnot(any(grepl("cellsnake run data/ -o study",overview,fixed=TRUE)),
          any(grepl("cellsnake run --help",overview,fixed=TRUE)),
          any(grepl("--integrate",options_help,fixed=TRUE)),
          any(grepl("--until qc",options_help,fixed=TRUE)))
read_lock <- function(platform,prefix="") {
  lock <- readLines(paste0("locks/",prefix,platform,".txt"))
  pattern <- paste0("^https://conda[.]anaconda[.]org/(conda-forge|bioconda)/(",
                    platform,"|noarch)/[^/]+#[0-9a-f]{32}$")
  stopifnot(identical(lock[1],paste("# platform:",platform)),
            identical(lock[2],"@EXPLICIT"),!anyDuplicated(lock),
            all(grepl(pattern,lock[-(1:2)])))
  lock
}
addon <- read_lock("linux-64","slurm-addon-")
stopifnot(sum(grepl("/snakemake-executor-plugin-slurm",addon))==2L)
for (platform in c("linux-64","linux-aarch64")) {
  core <- read_lock(platform)
  stopifnot(!any(grepl("slurm|scdblfinder|xgboost",core,ignore.case=TRUE)),
            any(grepl(paste0("/",platform,"/python-3."),core,fixed=TRUE)))
  for (spec in yaml::read_yaml("environment.yml")$dependencies) {
    # Bioconda has no R 4.3 build of SingleR for ARM64.
    if (platform=="linux-aarch64" && startsWith(spec,"bioconductor-singler=")) next
    parts <- strsplit(spec,"=",fixed=TRUE)[[1]]
    prefix <- paste0("/",parts[1],"-",if (length(parts)>1L) parts[2] else "")
    stopifnot(any(grepl(prefix,core,fixed=TRUE)))
  }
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
