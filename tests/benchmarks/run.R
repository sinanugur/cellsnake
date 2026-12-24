# Run one bounded measurement at a time, from the root of the extracted source.
# Usage: Rscript tests/benchmarks/run.R ROOT REPLICATE SCENARIO
args <- commandArgs(TRUE)
scenarios <- c("cold","rerun","resolution","wilcox","defer","export","combined",
               "separate1","separate2","separate3","add_sample")
stopifnot(length(args)==3L,grepl("^[1-9][0-9]*$",args[2]),args[3] %in% scenarios)
root <- file.path(args[1],args[2])
scenario <- args[3]
dir.create(root,recursive=TRUE,showWarnings=FALSE)
data <- file.path(root,"inputs")
project <- file.path(root,"project")
cli <- normalizePath("bin/cellsnake",mustWork=TRUE)
if (scenario=="cold") {
  if (dir.exists(data) || dir.exists(project)) stop("Choose a fresh replicate")
  stopifnot(system2("Rscript",c("--vanilla","tests/fixtures/joint.R",shQuote(data)))==0L)
} else if (!file.exists(file.path(project,"results/default/seurat.rds"))) stop("Run cold first")
if (scenario=="add_sample") {
  dest <- file.path(data,"C")
  stopifnot(dir.create(dest),all(file.copy(list.files(file.path(data,"A"),full.names=TRUE),dest)))
}
# Separate names let both strategies start with warm numerical caches and no publication.
if (scenario=="combined") {
  cfg <- yaml::read_yaml(file.path(project,"cellsnake.yaml"),eval.expr=FALSE)
  for (name in c("a","b","c","x","y","z")) cfg$analyses[[name]] <- list(extends="default")
  yaml::write_yaml(cfg,file.path(project,"cellsnake.yaml"))
}
options <- switch(scenario,
  cold=c(data,"--qc","none","--nfeatures","100","--npcs","20","--dims","10","--resolution","0.5"),
  rerun=c("--name","default"),
  resolution=c("--name","fine","--from","default","--resolution","1.1"),
  wilcox=c("--name","tested","--from","default","--markers","wilcox"),
  defer=c("--name","later","--from","default","--no-export"),
  export=c("--name","later"),
  combined=c("--analyses","a,b,c"),
  separate1=c("--name","x"),separate2=c("--name","y"),separate3=c("--name","z"),
  add_sample=c("--name","default","--until","qc"))
cmd <- if (scenario=="export") "export" else "run"
argv <- c(cmd,"-o",project,options,if(cmd=="run") c("--profile","local","--cores","2"))
log <- file.path(root,paste0(scenario,".log"))
time <- file.path(root,paste0(scenario,".time"))
stopifnot(file.exists("/usr/bin/time"),!file.exists(log))
status <- system2("/usr/bin/time",shQuote(c("-f","%e %M %I %O","-o",time,cli,argv)),stdout=log,stderr=log)
if (status!=0L) stop(paste(tail(readLines(log),10),collapse="\n"))
timing <- scan(time,quiet=TRUE)
record <- tail(list.dirs(file.path(project,".cellsnake/history"),recursive=FALSE),1)
scheduled <- file.path(record,"schedule.rds")
jobs <- integer()
if (file.exists(scheduled)) {
  valid <- readRDS(scheduled)
  plan <- readRDS(file.path(record,"plan.rds"))
  jobs <- table(vapply(plan$jobs[!valid],"[[","","stage"))
}
size <- function(path) sum(file.size(list.files(file.path(project,path),recursive=TRUE,
                                               all.files=TRUE,full.names=TRUE)))
row <- data.frame(replicate=as.integer(args[2]),scenario=scenario,elapsed_s=timing[1],
                  peak_kib=timing[2],in_blocks=timing[3],out_blocks=timing[4],
                  cache_bytes=size(".cellsnake/cache"),result_bytes=size("results"),
                  scheduled=sum(jobs),stages=paste(names(jobs),jobs,collapse=" "))
print(row)
write.csv(row,file.path(root,paste0(scenario,".csv")),row.names=FALSE)
