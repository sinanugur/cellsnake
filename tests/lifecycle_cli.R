# Run against a disposable copy of the synthetic multi-sample project.
args <- commandArgs(TRUE)
mode <- args[1]
if (mode=="prepare") {
  # Copy only the synthetic fixture configuration and cache into a fresh project.
  stopifnot(length(args)==3L,!file.exists(args[2]))
  src <- normalizePath(args[3],mustWork=TRUE)
  cache <- file.path(args[2],".cellsnake")
  stopifnot(dir.create(cache,recursive=TRUE),
            file.copy(file.path(src,".cellsnake/cache"),cache,recursive=TRUE),
            file.copy(file.path(src,c("samples.csv","cellsnake.yaml")),args[2]),
            file.create(file.path(cache,"lifecycle-test")))
} else stopifnot(length(args)==2L)
root <- normalizePath(args[2])
cli <- normalizePath("bin/cellsnake")
home <- normalizePath("cellsnake")
for (m in c("config","cache","lifecycle")) source(file.path(home,"R",paste0(m,".R")))
setwd(root)
stopifnot(file.exists(".cellsnake/lifecycle-test"))
invoke <- function(...,expected=0L) {
  out <- suppressWarnings(system2(cli,shQuote(c(...)),stdout=TRUE,stderr=TRUE))
  if (fallback(attr(out,"status"),0L)!=expected) stop(paste(out,collapse="\n"))
  cat(grep("numerical jobs|Rolled back|already running|outdated|failed|scheduled",out,value=TRUE),sep="\n")
  out
}
base <- "results/baseline"
obj <- file.path(base,"seurat.rds")
report <- file.path(base,"report.html")
if (mode=="prepare") {
  scheduled <- invoke("run","--name","baseline","--no-export","--no-report")
  stopifnot(any(grepl("All numerical results are up to date",scheduled)),!file.exists(obj),!file.exists(report))
  plain <- invoke("run","--name","baseline","--no-export","--no-report","--rds-compression","none")
  stopifnot(any(grepl("All numerical results are up to date",plain)),!file.exists(obj),
            resolve(yaml::read_yaml("cellsnake.yaml"))$baseline$output$rds_compression=="none")
  invisible(invoke("cache","clean","--dry-run"))
  invisible(invoke("cache","clean"))
  invisible(invoke("export","--name","baseline","--dry-run"))
  stopifnot(!file.exists(obj))
} else if (mode=="deliver") {
  for (command in c("plot","export","report")) {
    out <- invoke(command,"--name","baseline",if (command=="plot") c("--genes","Gene8,ID14","--format","png"))
    stopifnot(any(grepl("0 numerical jobs",out)))
    if (command=="export") stopifnot(file.exists(obj),!file.exists(report),
          identical(readBin(obj,"raw",2L),charToRaw("X\n")),
          inherits(readRDS(obj),"Seurat"))
  }
  stopifnot(file.exists(report),file.exists(obj),length(list.files(file.path(base,"plots")))==2L,
            any(grepl("baseline\tcurrent\tTRUE\tTRUE",invoke("status","--verify"))))
} else if (mode=="recover") {
  saved <- file.path(base,"figures/pca.png")
  bytes <- readBin(saved,"raw",file.size(saved))
  writeLines("truncated",saved)
  stopifnot(any(grepl("baseline\tincomplete",invoke("status"))))
  writeBin(bytes,saved)
  lock <- filelock::lock(".cellsnake/lock")
  locked <- invoke("cache","clean",expected=1L)
  filelock::unlock(lock)
  stopifnot(any(grepl("already running",locked)))
  prior <- tools::md5sum(c(obj,report,"cellsnake.yaml",".cellsnake/state.rds"))
  # An incomplete publication has replaced the previous directory.
  tx <- begin_run(list(command="run",name="baseline"))
  staged <- file.path(tx$run,"incomplete")
  dir.create(staged)
  install_product(tx,staged,base)
  stopifnot(!file.exists(obj))
  invisible(invoke("plot","--name","baseline","--genes","Gene19,missing-gene",expected=1L))
  stopifnot(identical(prior,tools::md5sum(names(prior))),!file.exists(pending),
            length(list.files(file.path(base,"plots")))==2L)
  hist <- invoke("history","--name","baseline")
  stopifnot(any(grepl("interrupted",hist)),any(grepl("failed",hist)))
} else if (mode=="stale") {
  stopifnot(any(grepl("integration.method",invoke("config","--diff","baseline","rpca"))))
  sheet <- read.csv("samples.csv",colClasses="character")
  sheet$qc_min_counts <- c("5","")
  write.csv(sheet,"samples.csv",row.names=FALSE)
  stopifnot(any(grepl("baseline\toutdated",invoke("status"))))
  invisible(invoke("export","--name","baseline",expected=1L))
  invisible(invoke("run","--name","baseline","--until","qc"))
  stopifnot(file.exists(obj),read.delim("results/comparison.tsv")$status[1]=="outdated")
} else stop("Expected prepare, deliver, recover or stale")
cat(mode,"lifecycle checks passed\n")
