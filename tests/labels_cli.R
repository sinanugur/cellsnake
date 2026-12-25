# Run on a disposable copy of a completed joint project.
args <- commandArgs(TRUE)
root <- normalizePath(args[1],mustWork=TRUE)
which_step <- if (length(args)>1L) args[2] else "all"
step <- function(name) which_step %in% c(name,"all")
path <- file.path(root,"results/default")
table_dir <- file.path(path,"tables")
file <- file.path(root,"manual edits.tsv")
template <- file.path(table_dir,"annotation_template.tsv")
annotation <- file.path(table_dir,"annotation.tsv")
read <- function(f) read.delim(f,quote="",colClasses="character",na.strings=character())
write <- function(x) write.table(x,file,sep="\t",row.names=FALSE,quote=FALSE)
invoke <- function(command,...,expected=0L) {
  argv <- c(command,"-n","default","-o",root,...)
  output <- suppressWarnings(system2("bin/cellsnake",shQuote(argv),stdout=TRUE,stderr=TRUE))
  code <- attr(output,"status")
  if (is.null(code)) code <- 0L
  if (code!=expected) stop(paste(output,collapse="\n"))
  output
}
if (step("edit")) {
  x <- read(template)[1,,drop=FALSE]
  x$cell_type_manual <- "T <test> & NK"
  write(x)
  previous <- readLines(annotation)
  invisible(invoke("annotate","--labels",file,"--dry-run"))
  stopifnot(identical(previous,readLines(annotation)))
  log <- invoke("annotate","--labels",file)
  stopifnot(any(grepl("0 numerical jobs",log)))
}
if (step("verify")) {
  x <- read(file)
  warm <- invoke("run","--offline")
  stopifnot(any(grepl("All numerical results are up to date",warm)))
  a <- read(annotation)
  page <- readLines(file.path(path,"report.html"))
  stopifnot(any(grepl("Suggested next steps",page,fixed=TRUE)))
  index <- a$cluster==x$cluster
  stopifnot(sum(index)==1L,a$cell_type[index]==x$cell_type_manual,
            a$cell_type_status[index]=="manual",all(a$cell_type[!index]==a$cell_type_auto[!index]),
            any(grepl("T &lt;test&gt; &amp; NK",readLines(file.path(path,"report.html")),fixed=TRUE)))
  suppressPackageStartupMessages(library(SeuratObject))
  obj <- readRDS(file.path(path,"seurat.rds"))
  stopifnot(all(obj$cell_type==a$cell_type[match(as.character(Idents(obj)),a$cluster)]),
            all(as.character(Idents(obj))==as.character(obj$seurat_clusters)))
  composition <- read.delim(file.path(table_dir,"cell_type_composition.tsv"),quote="")
  stopifnot(sum(composition$cells[composition$cell_type==x$cell_type_manual])==as.integer(a$cells[index]),
            all(abs(tapply(composition$percent,composition$sample,sum)-100)<1e-8),
            file.exists(file.path(path,"figures/umap_cell_types.png")))
  x$partition <- "old"
  write(x)
  bad <- invoke("annotate","--labels",file,expected=1L)
  stopifnot(any(grepl("different analysis",bad)),identical(a,read(annotation)))
}
if (step("clear")) {
  invisible(invoke("annotate","--clear"))
  a <- read(annotation)
  composition <- read(file.path(table_dir,"cell_type_composition.tsv"))
  stopifnot(all(a$cell_type==a$cell_type_auto),all(read(template)$cell_type_manual==""),
            !any(composition$cell_type=="T <test> & NK"))
}
cat("Manual annotation CLI",which_step,"passed\n")
