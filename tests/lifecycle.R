# Offline journal, cache reachability and command validation tests.
home <- normalizePath("cellsnake")
for (m in c("config","cache","lifecycle")) source(file.path(home,"R",paste0(m,".R")))
source("tests/cli.R")
bad <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
bad(parse_cli(c("config","--diff","only")))
bad(parse_cli(c("plot","--genes","A,,B")))
bad(parse_cli(c("cache","clear")))
bad(parse_cli(c("export","--resolution","1")))
bad(parse_cli(c("run","--genes","A")))
stopifnot(identical(parse_cli(c("plot","--genes","A,B,A"))$genes,c("A","B")))
tmp <- tempfile()
dir.create(tmp)
setwd(tmp)
dir.create("results")
writeLines("old","results/a")
writeLines("old","cellsnake.yaml")
writeLines("old",".state")
# Simulate losing the process at each rename boundary. The previous file,
# newly created file and deletions must all recover, including after a retry.
for (step in 0:3) {
  tx <- begin_run(list(command="run"))
  stage <- file.path(tx$run,"a")
  writeLines("new",stage)
  install_product(tx,stage,"results/a")
  backup <- tx$moves[[1]]$backup
  if (step<2L) move_path("results/a",stage)
  if (step==0L) move_path(backup,"results/a")
  if (step==3L) {
    install_product(tx,NULL,".state")
    stage <- file.path(tx$run,"b")
    writeLines("new",stage)
    install_product(tx,stage,"results/b")
    config <- file.path(tx$run,"yaml")
    writeLines("new",config)
    install_product(tx,config,"cellsnake.yaml",TRUE)
  }
  rollback()
  rollback()
  stopifnot(readLines("results/a")=="old",readLines(".state")=="old",
            !file.exists("results/b"),readLines("cellsnake.yaml")=="old",!file.exists(pending))
}
tx <- begin_run(list(command="run"))
stage <- file.path(tx$run,"config")
writeLines("new",stage)
install_product(tx,stage,"cellsnake.yaml",TRUE)
writeLines("external edit","cellsnake.yaml")
rollback("failed")
stopifnot(readLines("cellsnake.yaml")=="external edit")
tx <- begin_run(list(command="run"))
stage <- file.path(tx$run,"a")
writeLines("new",stage)
install_product(tx,stage,"results/a")
commit_run(tx)
rollback()
stopifnot(readLines("results/a")=="new")

artifact <- function(stage,id) {
  path <- file.path(".cellsnake/cache",stage,hash(id))
  dir.create(path,recursive=TRUE)
  writeLines(id,file.path(path,"x"))
  saveRDS(list(x=identify(file.path(path,"x"))),file.path(path,"complete.rds"))
  path
}
# Invalid or partial receipts must never authorize reuse or removal.
broken <- artifact("import","broken")
receipt <- file.path(broken,"complete.rds")
record <- readRDS(receipt)
stopifnot(current(broken,TRUE))
for (bad_record in list(unname(record),list(x=NULL),setNames(record,"../x"),
                        c(record,record),list(x=list(sha="bad",stat=1:3)))) {
  saveRDS(bad_record,receipt)
  stopifnot(!current(broken,FALSE),!current(broken,TRUE))
}
truncated <- artifact("import","truncated")
writeLines("changed",file.path(truncated,"x"))
stopifnot(!current(truncated,TRUE),!current(truncated,FALSE))
unlink(file.path(truncated,"x"))
shared <- artifact("import","shared")
one <- artifact("decide","one")
two <- artifact("decide","two")
snapshot <- artifact("markers","published")
garbage <- artifact("markers","orphan")
extra <- artifact("markers","user")
writeLines("keep",file.path(extra,"unknown"))
foreign <- file.path(".cellsnake/cache/markers",hash("link"))
stopifnot(file.symlink(normalizePath(extra),foreign))
jobs <- setNames(list(list(stage="import"),list(stage="decide",inputs=shared),
                      list(stage="decide",inputs=shared)),basename(c(shared,one,two)))
plan <- list(jobs=jobs,branches=list(x=list(qc=one),y=list(qc=two)))
dir.create("results/saved")
saveRDS(list(artifacts=snapshot),file.path("results/saved/.summary.rds"))
preview <- capture.output(cache_usage(plan,list(),TRUE,TRUE))
stopifnot(dir.exists(garbage),sum(startsWith(preview,"Would remove"))==1L,
          any(grepl("shared [1-9]",preview)))
invisible(capture.output(cache_usage(plan,list(),TRUE,FALSE)))
stopifnot(!dir.exists(garbage),all(dir.exists(c(shared,one,two,snapshot,extra,foreign,broken,truncated))))
cat("Lifecycle validation, rollback, commit and shared cache checks passed\n")
