# Rscript --vanilla tests/integration.R qc|joint|formats|rerun|multisample|wilcox|doublets PROJECT
args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]
root <- args[2]
if (length(args)!=2L || !mode %in% c("qc","joint","formats","rerun","multisample","wilcox","doublets"))
  stop("Usage: Rscript --vanilla tests/integration.R qc|joint|formats|rerun|multisample|wilcox|doublets PROJECT")
fixture <- normalizePath("examples/two_samples")
invoke <- function(..., expected=0L, verbose=TRUE) {
  args <- c(...)
  details <- verbose && args[1]=="run" && !("--dry-run" %in% args)
  output <- system2("bin/cellsnake",shQuote(c(args,if (details) "--verbose","-o",root)),stdout=TRUE,stderr=TRUE)
  status <- attr(output,"status")
  if (is.null(status)) status <- 0L
  if (status != expected) stop(paste(output,collapse="\n"))
  cat(paste(grep("cached,|^Results ",output,value=TRUE),collapse="\n"),"\n")
  output
}
if (!mode %in% c("rerun","wilcox") && dir.exists(root)) stop("Supply a fresh test project")
if (mode %in% c("qc","formats")) {
  data <- fixture
  if (mode=="formats") {
    data <- paste0(root,"-inputs")
    stopifnot(dir.create(data,recursive=TRUE))
    stopifnot(system2("Rscript",c("--vanilla","tests/fixtures/formats.R",
                               shQuote(file.path(fixture,"S1")),shQuote(data)))==0L)
  }
  fixed <- c("--until","qc","--qc","fixed","--min-features","2","--max-mito","30","-j","2")
  invisible(invoke("run",data,fixed,"--dry-run"))
  stopifnot(!dir.exists(root))
  invisible(invoke("init",data,"--full"))
  first <- invoke("run",fixed,verbose=FALSE)
  stopifnot(any(grepl("QC complete",first)),any(grepl("report.html",first,fixed=TRUE)),
            any(grepl("Reading counts",first)),any(grepl("Filtering cells",first)),
            !any(grepl("Snakemake profile|scheduled|Building DAG|^Job [0-9]+:",first)))
  logs <- list.files(file.path(root,".cellsnake/history"),"^snakemake[.]log$",recursive=TRUE,full.names=TRUE)
  stopifnot(any(file.size(logs)>0))
  qc <- file.path(root,"results/qc")
  info <- read.delim(file.path(qc,"summary.tsv"))
  stopifnot(all(info$retained==if (mode=="formats") c(2L,2L) else c(2L,3L)))
  unchanged <- invoke("run","--until","qc","--verify")
  stopifnot(sum(grepl("2 cached, 0 scheduled",unchanged))==3L)
  if (mode=="qc") {
    sheet <- file.path(root,"samples.csv")
    samples <- read.csv(sheet)
    samples$qc_max_mito <- c("", "15")
    write.csv(samples,sheet,row.names=FALSE)
    changed <- invoke("run","--until","qc")
    stopifnot(any(grepl("decide: 1 cached, 1 scheduled",changed)))
    ledger <- read.delim(file.path(qc,"S2/cells.tsv.gz"))
    stopifnot(!ledger$qc_pass[4])
    # An invalid matrix must fail and mention the detailed log, never report success.
    bad <- file.path(paste0(root,"-invalid"),"broken")
    stopifnot(dir.create(bad,recursive=TRUE),all(file.copy(list.files(file.path(fixture,"S1"),full.names=TRUE),bad)))
    writeLines("invalid matrix",file.path(bad,"matrix.mtx"))
    broken <- paste0(root,"-failed")
    failed <- suppressWarnings(system2("bin/cellsnake",shQuote(c("run",bad,"--until","qc","-o",broken)),
                                       stdout=TRUE,stderr=TRUE))
    stopifnot(identical(attr(failed,"status"),1L),any(grepl("snakemake.log",failed,fixed=TRUE)),
              !any(grepl("QC complete",failed)),!file.exists(file.path(broken,".cellsnake/pending.rds")))
  }
} else if (mode=="wilcox") {
  changed <- invoke("run","--name","wilcoxon","--from","default","--markers","wilcox")
  info <- yaml::read_yaml(file.path(root,"results/wilcoxon/parameters.yaml"))
  backend <- info$effective$wilcox$backend
  stopifnot(any(grepl(paste("Wilcoxon backend:",backend),changed,fixed=TRUE)),
            any(grepl("base R Wilcoxon testing can be slow",changed,fixed=TRUE))==(backend=="stats"))
  stopifnot(any(grepl("wilcox: 0 cached, 1 scheduled",changed)),
            sum(grepl("[1-9] scheduled",changed))==1L)
  stopifnot(system2("Rscript",c("--vanilla","tests/verify_wilcox.R",
                               shQuote(file.path(root,"results/wilcoxon"))))==0L)
  stopifnot(!any(grepl("[1-9] scheduled",invoke("run","--name","wilcoxon","--dry-run","--verify"))))
} else if (mode=="doublets") {
  data <- paste0(root,"-inputs")
  stopifnot(!file.exists(data),
            system2("Rscript",c("--vanilla","tests/fixtures/doublets.R",shQuote(data)))==0L)
  first <- invoke("run",data,"--name","flagged","--qc","none","--doublets","scdblfinder",
                  "--doublet-rate","0.09","--until","qc","--nfeatures","100","--npcs","20",
                  "--dims","10","--resolution","0.5","-j","2")
  stopifnot(any(grepl("doublets: 0 cached, 2 scheduled",first)))
  invisible(invoke("run","--name","flagged","-j","2"))
  changed <- invoke("run","--name","removed","--from","flagged","--doublet-action","remove","-j","2")
  stopifnot(any(grepl("doublets: 2 cached, 0 scheduled",changed)),
            any(grepl("doublet_qc: 0 cached, 2 scheduled",changed)))
  stopifnot(system2("Rscript",c("--vanilla","tests/verify_doublets.R",
                               shQuote(file.path(root,"results"))))==0L)
} else if (mode=="multisample") {
  data <- paste0(root,"-inputs")
  stopifnot(!file.exists(data))
  stopifnot(system2("bin/cellsnake",c("example","-o",shQuote(data)))==0L)
  output <- invoke("run",data,"--config","tests/fixtures/multisample.yaml","--all-analyses","--cores","2")
  stopifnot(any(grepl("preprocess: 0 cached, 3 scheduled",output)),
            any(grepl("integration: 0 cached, 2 scheduled",output)),
            any(grepl("cluster: 0 cached, 7 scheduled",output)),
            any(grepl("markers: 0 cached, 5 scheduled",output)))
  stopifnot(system2("Rscript",c("--vanilla","tests/verify_multisample.R",shQuote(file.path(root,"results"))))==0L)
  stopifnot(all(!grepl("[1-9] scheduled",invoke("run","--all-analyses","--dry-run","--verify"))))
  promoted <- invoke("run","--name","baseline","--resolution","1.1","--dry-run")
  stopifnot(any(grepl("cluster: 3 cached, 0 scheduled",promoted)),
            any(grepl("markers: 0 cached, 1 scheduled",promoted)))
} else if (mode=="joint") {
  data <- paste0(root,"-inputs")
  stopifnot(system2("bin/cellsnake",c("example","-o",shQuote(data)))==0L)
  invisible(invoke("init",data,"--full"))
  sheet <- file.path(root,"samples.csv")
  samples <- read.csv(sheet)
  samples$donor <- c("001","002")
  samples$condition <- c("control","treated")
  write.csv(samples,sheet,row.names=FALSE)
  invisible(invoke("run","--until","qc","--qc","none","--nfeatures","100",
                   "--npcs","20","--dims","10","--resolution","0.5","-j","2"))
  finished <- invoke("run","-j","2",verbose=FALSE)
  stopifnot(any(grepl("120 cells",finished)),any(grepl("seurat.rds",finished,fixed=TRUE)),
            any(grepl("index.html",finished,fixed=TRUE)),any(grepl("Analysis complete",finished)))
  stopifnot(system2("Rscript", c("--vanilla","tests/verify_joint.R",
                   shQuote(file.path(root,"results/default")),shQuote(data)))==0L)
} else {
  changed <- invoke("run","--name","alternate","--from","default","--resolution","1.1","--no-export")
  stopifnot(any(grepl("cluster: 0 cached, 1 scheduled",changed)),
            any(grepl("markers: 0 cached, 1 scheduled",changed)),
            sum(grepl("1 scheduled",changed))==2L,
            !file.exists(file.path(root,"results/alternate/seurat.rds")),
            file.exists(file.path(root,"results/default/seurat.rds")))
  stopifnot(all(!grepl("[1-9] scheduled",invoke("run","--all-analyses","--dry-run"))))
}
cat(mode,"integration checks passed\n")
