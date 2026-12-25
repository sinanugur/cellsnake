home <- normalizePath("cellsnake")
for (m in c("config","compare","lifecycle","publish","suggestions"))
  source(file.path(home,"R",paste0(m,".R")))
source("tests/cli.R")
has <- function(page,text) any(grepl(text,page,fixed=TRUE))
metadata <- data.frame(sample=c("D1","D2"),donor=c("a","b"),condition=c("A","B"))
counts <- matrix(c(3,7,6,4),2,dimnames=list(c("T <test>","Unassigned"),metadata$sample))
map <- data.frame(id=paste0("id",1:7),symbol=c("CD4","CD8B","T1","T2","N1","dup","dup"),
                  feature=c("CD4","CD8B","T1","T2","N1","dup","dup.1"))
stopifnot(identical(plot_candidates(c("dup","NO","T1","T1","bad;cmd","--flag","id6"),map),
                    c("T1","id6")))
a <- list(rows=data.frame(cluster=c("1","3","7"),cells=c(5,6,9),
                          cell_type=c("Unassigned","Unassigned","T <test>"),
                          cell_type_status=c("review","review","manual"),
                          marker_status=c("mixed","subtype_conflict","mixed")),
          evidence=data.frame(cluster="1",positive=c("T1,T2","N1,dup"),support=3L,fraction=.5))
ranked <- data.frame(feature=c("T1","T2","dup"),rank=c(1L,2L,1L))
render <- function(cfg=defaults,annotation=a,sample="",scores=NULL,table=counts,markers=ranked)
  downstream_report(cfg,"baseline",sample,metadata,table,annotation,map,markers,scores,3L,FALSE)
page <- render()
stopifnot(has(page,"Review 11 unassigned cells in clusters 1, 3"),!has(page,"1, 3, 7"),
          has(page,"--genes CD4,CD8B,T1,N1,T2"),has(page,"only one donor"),
          has(page,"T &lt;test&gt;"),!has(page,"T <test>"),has(page,"30.0%"),has(page,"60.0%"))
# Check each rendered command against the real CLI and selection rules.
commands <- sub("</code></pre>","",sub("<pre><code>cellsnake ","",grep("<pre>",page,value=TRUE)))
stopifnot(length(commands)==5L)
doc <- list(version=2L,analyses=list(baseline=mapping()))
root <- tempfile()
dir.create(root)
stopifnot(file.create(file.path(root,"labels.tsv")))
for (line in commands) {
  args <- strsplit(line," ",fixed=TRUE)[[1]]
  args[args=="labels.tsv"] <- file.path(root,"labels.tsv")
  opt <- parse_cli(args)
  if (opt$command!="plot") stopifnot(isTRUE(opt[["dry-run"]]))
  if (opt$command=="run") {
    selected <- select_analyses(doc,opt,"baseline")
    stopifnot(identical(opt$from,"baseline"),opt$name!="baseline",length(selected$configs)==1L)
  }
}
manual <- a
manual$rows$cell_type <- "Edited"
manual$rows$cell_type_status <- "manual"
corrected <- render(annotation=manual)
stopifnot(!has(corrected,"unassigned cells"),has(corrected,"--genes T1"),!has(corrected,"--labels"))
ind <- render(sample="D1",table=counts[,1,drop=FALSE])
stopifnot(has(ind,"--sample D1"),!has(ind,"cellsnake plot"),!has(ind,"cellsnake run"),
          !has(ind,"#cell-types"))
cfg <- defaults
cfg$annotation$method <- "none"
cfg$markers$method <- "none"
cfg$clustering$resolutions <- c(.4,1.2)
off <- render(cfg,NULL,table=NULL,markers=NULL)
stopifnot(!has(off,"#annotation"),!has(off,"#cell-types"),!has(off,"--genes"),
          has(off,"--markers fast"),has(off,"resolution_overlap.tsv"))
cfg$markers$method <- "wilcox"
choice <- list(resolution=.4,clusters=data.frame(resolution=c(.4,1.2),weak=c(TRUE,FALSE)))
auto <- render(cfg,NULL,scores=choice,table=NULL)
stopifnot(has(auto,"cluster_stability.tsv"),!has(auto,"--resolution auto"),
          !has(auto,"--markers wilcox"),has(auto,"wilcox_markers.tsv"))
stopifnot(is.null(sample_step(counts*0+1,metadata)),is.null(sample_step(NULL,metadata)))
skipped <- list(rows=data.frame(cluster="2",cell_type="Unassigned",cell_type_status="unassigned",cells=9))
stopifnot(has(render(annotation=skipped),"Review 9 unassigned cells in cluster 2"))
cat("Contextual suggestions, sample scope, feature selection and CLI previews passed\n")
