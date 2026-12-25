# Resolution selection and cache planning without a scheduler or large matrices.
home <- normalizePath("cellsnake")
for (m in c("config","inputs","cache","resolution")) source(file.path(home,"R",paste0(m,".R")))
source("tests/cli.R")
source(file.path(home,"workflow/scripts/stability.R"))
bad <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
doc <- list(version=2L,analyses=list(base=mapping()))
opts <- function(...) select_analyses(doc,parse_cli(c("run",...)),"base")$configs$base
manual <- opts()
auto <- opts("--resolution","auto")
grid <- opts("--resolution","auto","--resolutions","1.1,0.8,0.8")
stopifnot(manual$clustering$resolution==0.8,auto$clustering$resolution=="auto",
          identical(grid$clustering$resolutions,c(.8,1.1)))
bad(opts("--resolution","automatic"))
bad(opts("--resolutions","auto,0.5"))
for (patch in list(list(fraction=1),list(fraction=0),list(repetitions=1),list(tolerance=-.1),
                   list(repetitions=2.5),list(adaptive="on"),list(method="unknown"),list(typo=1)))
  bad(overlay(auto,list(clustering=list(auto=patch))))
doc$clustering <- list(auto=list(fraction=.7))
doc$analyses$child <- list(extends="base",clustering=list(auto=list(repetitions=4L)))
inherited <- resolve(doc)$child$clustering$auto
stopifnot(inherited$fraction==.7,inherited$repetitions==4L,inherited$tolerance==.05)

ref <- factor(rep(1:2,each=4),levels=1:3)
stopifnot(identical(best_jaccard(ref,rep(c("z","a"),each=4)),c(1,1,NA_real_)),
          identical(best_jaccard(ref,rep("a",8)),c(.5,.5,NA_real_)),
          identical(best_jaccard(ref,c(rep("a",3),NA,rep("z",4))),c(.75,1,NA_real_)),
          all(is.na(best_jaccard(ref,rep(NA_character_,8)))))
groups <- list(1:10,11:15,16L)
picked <- sample_cells(groups,.8,17L)
stopifnot(identical(picked,sample_cells(groups,.8,17L)),sum(picked<=10)==8L,
          length(picked)==13L,16L %in% picked,!anyDuplicated(picked))

mock <- function(values) {
  runs <- rep(list(list(scores=values,isolated=0L,sampled=24L)),10)
  list(sizes=table(rep(seq_along(values),each=10)),runs=runs)
}
scores <- function(r,values) summarize_stability(mock(values),r)
choices <- list(scores(.2,1),scores(.4,c(.91,.91)),scores(.6,c(.87,.87,.87)),
                scores(.8,c(.99,.99,.99,NA)),scores(1,c(.87,.87,.87)))
pick <- choose_resolution(choices,.05)
stopifnot(pick$resolution==.6,choose_resolution(choices,.01)$resolution==.4,
          identical(pick$summary$eligible,c(FALSE,TRUE,TRUE,FALSE,TRUE)),
          length(pick$warnings)>0L,identical(refine_grid(.2),c(.2,.3,.4,.5,.8,1.1,1.4)))
fallback_choice <- choose_resolution(list(scores(.2,1),scores(.9,c(NA_real_,.2))),.05)
stopifnot(fallback_choice$resolution==.9,any(grepl("fallback",fallback_choice$warnings)))

root <- tempfile()
dir.create(root)
samples <- read_samples(file.path(root,"samples.csv"),normalizePath("examples/two_samples"))
runtime <- versions()
plan <- function(...) make_plan(samples,list(...),NULL,TRUE,runtime,root,TRUE)
first <- plan(manual=manual,auto=auto,grid=grid)
b <- first$branches
stopifnot(first$pending_selection,length(b$auto$stability)==5L,length(b$grid$stability)==2L,
          identical(b$auto$neighbors,b$manual$neighbors),is.null(b$auto$markers),
          identical(b$auto$partitions[["0.8"]],b$manual$cluster),
          identical(b$auto$stability[["0.8"]],b$grid$stability[["0.8"]]))
fill <- function(paths) {
  for (r in names(paths)) {
    dir <- file.path(root,paths[[r]])
    if (dir.exists(dir)) next
    dir.create(dir,recursive=TRUE)
    file <- file.path(dir,"scores.rds")
    saveRDS(mock(if (r=="0.8") c(.9,.9,.9) else c(.9,.9)),file)
    saveRDS(list(scores.rds=identify(file)),file.path(dir,"complete.rds"))
  }
}
fill(b$auto$stability)
second <- plan(auto=auto)
stopifnot(second$pending_selection,length(second$branches$auto$stability)==9L)
fill(second$branches$auto$stability)
last <- plan(auto=auto,grid=grid)
stopifnot(!last$pending_selection,identical(last$branches$auto$markers,b$manual$markers),
          identical(last$branches$grid$markers,b$manual$markers))
grid$clustering$auto$tolerance <- .02
stopifnot(identical(plan(grid=grid)$branches$grid$stability,b$grid$stability))
grid$clustering$auto$repetitions <- 12L
more <- plan(grid=grid)
for (r in names(b$grid$stability)) {
  job <- more$jobs[[basename(more$branches$grid$stability[[r]])]]
  stopifnot(identical(job$settings$reuse,b$grid$stability[[r]]))
}
auto$analysis$mode <- "independent"
grid$integration$method <- "rpca"
units <- plan(separate=auto,integrated=grid)$branches
stopifnot(length(units$separate$units)==2L,
          length(unique(unlist(lapply(units$separate$units,"[[","stability"))))==10L,
          !identical(units$integrated$neighbors,b$grid$neighbors))
cat("Automatic resolution scoring, selection and cache planning passed\n")
