home <- normalizePath("cellsnake")
for (m in c("config","cache","labels","publish","inputs")) source(file.path(home,"R",paste0(m,".R")))
source("tests/cli.R")
bad <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
tmp <- tempfile()
dir.create(tmp)
panel_file <- file.path(tmp,"panel.tsv")
writeLines(c("cell_type\tpositive\tnegative","A\tx,y,absent\tveto","B\tu,v\t"),panel_file)
options <- parse_cli(c("run","--marker-panel",panel_file,"--markers","none"))
doc <- list(version=2L,analyses=list(base=mapping()))
selection <- select_analyses(doc,options,"base")
cfg <- selection$configs$base
stopifnot(cfg$annotation$method=="markers",cfg$markers$method=="none",
          identical(resolve(yaml::yaml.load(yaml::as.yaml(selection$doc)))$base,cfg))
panel <- marker_panel(cfg)
bad(check_panel(list(A=list(positive="x,x"))))
bad(check_panel(list(A=list(positive="x,y",negative="x"))))
bad(check_panel(list()))
bad(parse_cli(c("annotate","--clear","--labels","bad")))
bad(select_analyses(doc,parse_cli(c("run","--annotation","markers","--reference","hpca")),"base"))
samples <- read_samples(file.path(tmp,"samples.csv"),normalizePath("examples/two_samples"))
rt <- versions()
rt["SingleR"] <- "missing"
p <- make_plan(samples,list(markers=cfg),NULL,TRUE,rt)
stopifnot(is.null(p$branches$markers$annotation),is.null(p$branches$markers$markers))
# Pure, separated, co-expressed, vetoed, insufficient and tiny groups.
ids <- setNames(rep(c("0","10","2","3","4","5"),c(10,10,10,10,10,2)),paste0("c",1:52))
x <- matrix(0,5,length(ids),dimnames=list(c("x","y","u","v","veto"),names(ids)))
x[1:2,c(1:17,21:40,51:52)] <- 1
x[3:4,18:30] <- 1
x[5,31:40] <- 1
x[1,41:50] <- 1
counts <- Matrix::Matrix(x,sparse=TRUE)
m <- marker_evidence(counts,ids,panel)
bad(marker_evidence(counts,rev(ids),panel))
stopifnot(sum(m$summary$mixed_cluster)==1L,m$summary$cluster[m$summary$mixed_cluster]=="10",
          all(m$evidence$missing[m$evidence$lineage=="A"]=="absent"),
          sum(m$evidence$support[m$evidence$cluster=="2"])==0L)
rows <- data.frame(cluster=unique(ids),cell_type="Unassigned",cell_type_status="unassigned")
only <- validate_calls(rows,m,panel,TRUE,FALSE)
stopifnot(identical(only$cell_type,c("A",rep("Unassigned",5))),only$marker_status[2]=="mixed")
rows$cell_type <- "B"
rows$cell_type_status <- "predicted"
v <- validate_calls(rows,m,panel,FALSE,FALSE)
stopifnot(v$marker_status[1]=="conflict",v$cell_type[1]=="Unassigned")
missing <- marker_evidence(counts[-3,],ids,panel)
weak <- validate_calls(rows,missing,panel,FALSE,FALSE)
stopifnot(weak$marker_status[1]=="insufficient",weak$cell_type[1]=="B")
# A T-cell subtype conflict requires detectable CD4 and CD8B in the feature space.
t <- counts[1:4,1:10]
rownames(t) <- c("CD3D","TRAC","CD4","CD8B")
t[4,] <- 1
human <- marker_panel(defaults)
calls <- data.frame(cluster="0",cell_type="CD4+ T cells",cell_type_status="predicted")
test <- function(x) validate_calls(calls,marker_evidence(x,ids[1:10],human),human)
stopifnot(test(t)$marker_status=="subtype_conflict",test(t[-3,])$marker_status=="supported")
# The same numerical partition must never transfer edits to another sample or name.
branch <- list(cluster=tmp)
saveRDS(ids,file.path(tmp,"clusters.rds"))
token <- partition_id("base","A",branch,ids)
units <- list(units=list(A=branch,B=branch))
write <- function(clusters,values,partition=token) {
  f <- tempfile()
  tsv(data.frame(cluster=clusters,partition=partition,cell_type_manual=values),f)
  f
}
edit <- function(state,path) update_overrides(state,"base",units,list(sample="A",labels=path))
state <- edit(list(),write(c("0","10"),c("Manual","Mix")))
b <- bind_overrides(units,"base",state$manual$base)
stopifnot(is.null(attr(b$units$B,"manual")),is.null(attr(bind_overrides(units,"copy",state$manual$base)$units$A,"manual")))
edited <- apply_labels(only,attr(b$units$A,"manual"))
stopifnot(edited$cell_type[2]=="Mix",edited$mixed_cluster[2],edited$cell_type_auto[1]=="A")
bad(edit(state,write("99","bad")))
bad(edit(state,write(c("0","0"),c("a","b"))))
bad(edit(state,write("0","bad","stale")))
bad(update_overrides(state,"base",units,list(clear=TRUE)))
state <- edit(state,write("0",""))
stopifnot(identical(state$manual$base[[token]],c("10"="Mix")))
saveRDS(rev(ids),file.path(tmp,"clusters.rds"))
stopifnot(is.null(attr(bind_overrides(units,"base",state$manual$base)$units$A,"manual")))
cat("Marker evidence, mixed populations and partition-specific overrides passed\n")
