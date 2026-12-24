# Offline numerical and planning checks, runnable from the checkout.
home <- normalizePath("cellsnake")
for (m in c("config","inputs","cache","compare")) source(file.path(home,"R",paste0(m,".R")))
source(file.path(home,"workflow/scripts/markers.R"))
source(file.path(home,"workflow/scripts/decide.R"))
bad <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
doc <- list(version=2L,analyses=list(base=mapping(),child=list(extends="base")))
new <- select_analyses(doc,parse_cli(c("run","--name","copy","--from","base","--min-counts","0")),"base")$doc
new$analyses$base$qc <- list(max_mito=24)
configs <- resolve(new)
stopifnot(configs$child$qc$max_mito==24,configs$copy$qc$max_mito=="auto",configs$copy$qc$min_counts==0)
bad(resolve(list(version=2L,analyses=list(one=list(extends="one")))))
bad(resolve(list(version=2L,analyses=list(one=list(qc=list(max_mito=-1))))))
bad(resolve(list(version=2L,analyses=list(one=list(reduction=list(dims=99L))))))
bad(resolve(list(version=2L,analyses=list(one=list(typo=1)))))
bad(select_analyses(doc,parse_cli(c("run","--all-analyses","--resolution","0.5")),"base"))
bad(select_analyses(doc,parse_cli(c("run","--name","../bad")),"base"))
tmp <- tempfile()
dir.create(tmp)
fixture <- normalizePath("tests/fixtures/two_samples")
sheet <- file.path(tmp,"samples.csv")
samples <- read_samples(sheet,fixture)
stopifnot(identical(samples$added,c("S1","S2")))
write.csv(samples$table,sheet,row.names=FALSE)
reread <- read_samples(sheet,fixture)
stopifnot(!length(reread$added),identical(hash(samples$metadata),hash(reread$metadata)))
duplicate <- samples$table
duplicate$path[2] <- duplicate$path[1]
write.csv(duplicate,sheet,row.names=FALSE)
bad(read_samples(sheet,NULL))
cfg <- resolve(doc)
cfg$child$clustering$resolution <- 1.2
plan <- make_plan(samples,cfg,NULL,TRUE,versions())
stopifnot(length(plan$jobs)==13L,identical(plan$branches$base$embedding,plan$branches$child$embedding),
          !identical(plan$branches$base$cluster,plan$branches$child$cluster))
# Export preferences affect delivery only, including after YAML round-trip.
plain <- select_analyses(doc,parse_cli(c("run","--name","base","--rds-compression","none")),"base")
saved <- resolve(yaml::yaml.load(yaml::as.yaml(plain$doc),eval.expr=FALSE))
stopifnot(defaults$output$rds_compression=="gzip",saved$base$output$rds_compression=="none",
          saved$child$output$rds_compression=="none",
          identical(make_plan(samples,resolve(doc),NULL,TRUE,versions()),
                    make_plan(samples,saved,NULL,TRUE,versions())))
bad(select_analyses(doc,parse_cli(c("run","--rds-compression","invalid")),"base"))
bad(parse_cli(c("export","--rds-compression","none")))
samples$metadata$donor <- c("001","002")
stopifnot(identical(plan,make_plan(samples,cfg,NULL,TRUE,versions())))
samples$rows[[1]]$overrides$max_mito <- 10
changed <- make_plan(samples,cfg,NULL,TRUE,versions())
stopifnot(sum(!names(changed$jobs)%in%names(plan$jobs))==8L)
# Adaptive boundaries, empty cells, absent mitochondrial features and multiple reasons.
m <- data.frame(nCount_RNA=c(0,100+seq_len(59)%%9),nFeature_RNA=2,
                percent.mt=c(rep(3:7,length.out=59),90),percent.ribo=0,percent.hb=0,sample="one")
saveRDS(list(metrics=m,matches=list(mito=1)),file.path(tmp,"metrics.rds"))
decide(tmp,defaults$qc,tmp)
x <- readRDS(file.path(tmp,"cells.rds"))
stopifnot(sum(x$qc_pass)==58L,x$qc_reason[1]=="empty",x$qc_reason[60]=="high_mito")
q <- list(mode="fixed",min_features=3L,max_mito=90,nmads=3)
decide(tmp,q,tmp)
stopifnot(readRDS(file.path(tmp,"cells.rds"))$qc_reason[60]=="low_features")
q$max_mito <- 30
decide(tmp,q,tmp)
stopifnot(readRDS(file.path(tmp,"cells.rds"))$qc_reason[60]=="low_features,high_mito")
saveRDS(list(metrics=m,matches=list(mito=0)),file.path(tmp,"metrics.rds"))
bad(decide(tmp,q,tmp))
# Exact blockwise fold changes, prevalence, ties, duplicate symbols, signed effects and no contrast.
x <- rbind(a=c(4,0,0,0),b=c(4,0,0,0),c=rep(1,4),d=c(0,0,0,2))
colnames(x) <- letters[1:4]
data <- Matrix::Matrix(log1p(x),sparse=TRUE)
features <- data.frame(id=c("2","1","3","4"),symbol=c("X","X","C","D"),feature=rownames(x),row.names=rownames(x))
groups <- setNames(c("0","0","1","1"),colnames(x))
tab <- rank_markers(data,groups,features,defaults$markers,1L)
stopifnot(identical(tab$id,c("1","2","4")),tab$delta_pct[1]==.5,
          isTRUE(all.equal(tab$log2_fc[1],log2(3))),all(tab$rank==c(1,2,1)))
stopifnot(nrow(rank_markers(data,groups,features,modifyList(defaults$markers,list(only_positive=FALSE))))==6L)
bad(rank_markers(data,rev(groups),features,defaults$markers))
groups[] <- "same"
stopifnot(!nrow(rank_markers(data,groups,features,defaults$markers)))
cat("Configuration, discovery, caching, QC and sparse marker checks passed\n")

# Phase 4: grouped integration, named branches and resolution exploration.
four <- yaml::read_yaml("tests/fixtures/phase4.yaml",eval.expr=FALSE)
samples <- read_samples(file.path(tmp,"new.csv"),fixture)
configs <- resolve(four)
p <- make_plan(samples,configs,NULL,TRUE,versions())
counts <- table(vapply(p$jobs,"[[","","stage"))
stopifnot(counts["preprocess"]==3L, counts["integration"]==2L, counts["neighbors"]==5L,
          counts["embedding"]==5L, counts["cluster"]==7L,counts["markers"]==5L,
          identical(p$branches$baseline$preprocess,p$branches$rpca$preprocess),
          identical(p$branches$cca$uncorrected,p$branches$baseline$embedding),
          length(p$branches$independent$units)==2L)
opts <- function(...) parse_cli(c("run",...))
opt <- opts("--name","other","--from","base","--integrate","rpca","--batch","donor",
            "--resolutions","1.1,0.3,0.3","--resolution","0.5")
selected <- select_analyses(doc,opt,"base")
cfg <- selected$configs$other
stopifnot(identical(cfg$clustering$resolutions,c(.3,1.1)),cfg$integration$method=="rpca",
          cfg$integration$batch=="donor")
bad(integration_groups(cfg,samples$metadata))
bad(integration_groups(cfg,data.frame(sample=c("A","B"),donor=c("D1",""))))
bad(integration_groups(cfg,data.frame(sample=c("A","B"),donor=c("D1","D1"))))
# Export preferences affect delivery only, including after YAML round-trip.
plain <- select_analyses(doc,parse_cli(c("run","--name","base","--rds-compression","none")),"base")
saved <- resolve(yaml::yaml.load(yaml::as.yaml(plain$doc),eval.expr=FALSE))
stopifnot(defaults$output$rds_compression=="gzip",saved$base$output$rds_compression=="none",
          saved$child$output$rds_compression=="none",
          identical(make_plan(samples,resolve(doc),NULL,TRUE,versions()),
                    make_plan(samples,saved,NULL,TRUE,versions())))
bad(select_analyses(doc,parse_cli(c("run","--rds-compression","invalid")),"base"))
bad(parse_cli(c("export","--rds-compression","none")))
samples$metadata$donor <- c("D1","D2")
cfg <- configs$rpca
cfg$integration$batch <- "donor"
cfg$clustering$resolutions <- c(.3,1.1)
rpca <- make_plan(samples,list(other=cfg),NULL,TRUE,versions())
stopifnot(identical(p$branches$rpca$integration,rpca$branches$other$integration))
# Three captures with a repeated batch. Only the partition of samples matters.
groups <- data.frame(sample=c("S1","S2","S3"),donor=c("a","a","b"))
stopifnot(identical(unname(integration_groups(cfg,groups)),c(1L,1L,2L)))
groups$donor <- c("a","b","a")
stopifnot(identical(unname(integration_groups(cfg,groups)),c(1L,2L,1L)))
cfg$clustering$resolution <- 1.1
promoted <- make_plan(samples,list(other=cfg),NULL,TRUE,versions())
new_jobs <- setdiff(names(promoted$jobs),names(rpca$jobs))
stopifnot(length(new_jobs)==1L,promoted$jobs[[new_jobs]]$stage=="markers")
bad(opts("--independent","--joint"))
bad(select_analyses(doc,opts("--independent","--integrate","cca"),"base"))
bad(select_analyses(doc,opts("--resolutions","0.2,x"),"base"))
bad(select_analyses(doc,opts("--resolutions","0.2,-1"),"base"))
bad(select_analyses(doc,opts("--all-analyses","--independent"),"base"))
ind <- select_analyses(doc,opts("--independent"),"base")
stopifnot(ind$configs$base$analysis$mode=="independent")
joint <- select_analyses(ind$doc,opts("--joint"),"base")
stopifnot(joint$configs$base$analysis$mode=="joint")
groups <- c("1","1","2","2")
stopifnot(adjusted_rand(groups,rev(groups))==1,abs(adjusted_rand(groups,c(0,1,0,1))+.5)<1e-12,
          adjusted_rand(rep(1,4),rep(2,4))==1)
cat("Phase 4 planning, grouping, selection, cache sharing and agreement checks passed\n")

# Optional stages have distinct dependencies and selective invalidation.
source(file.path(home,"workflow/scripts/doublet_qc.R"))
cfg <- configs$baseline
flag <- select_analyses(four,opts("--name","baseline","--doublets","scdblfinder",
                                 "--doublet-rate","0.08"),"baseline")$configs$baseline
remove <- modifyList(flag,list(doublets=list(action="remove")))
wil <- modifyList(cfg,list(markers=list(method="wilcox")))
without <- versions()
without[c(doublet_packages,"presto","limma")] <- "missing"
bad(make_plan(samples,list(flag=flag),NULL,FALSE,without))
bad(select_analyses(doc,opts("--doublet-action","remove"),"base"))
core <- make_plan(samples,list(base=cfg,wil=wil),NULL,TRUE,without)
stopifnot(identical(core$branches$base$cluster,core$branches$wil$cluster),
          !identical(core$branches$base$markers,core$branches$wil$markers))
runtime <- without
runtime[c(doublet_packages,"presto")] <- "installed"
ambiguous <- samples
ambiguous$metadata$capture_id <- c("same","same")
bad(make_plan(ambiguous,list(flag=flag),NULL,FALSE,runtime))
optional <- make_plan(samples,list(flag=flag,remove=remove,wil=wil),NULL,TRUE,runtime)
b <- optional$branches
stages <- table(vapply(optional$jobs,"[[","","stage"))
stopifnot(stages["doublets"]==2L,stages["doublet_qc"]==4L,stages["wilcox"]==1L,
          identical(b$flag$preprocess,core$branches$base$preprocess),
          identical(b$flag$markers,core$branches$base$markers),
          !identical(b$flag$preprocess,b$remove$preprocess),
          !identical(b$wil$markers,core$branches$wil$markers),
          identical(b$wil$cluster,core$branches$wil$cluster))
for (rate in c("-1","0","1","10%","Inf"))
  bad(select_analyses(doc,opts("--doublets","scdblfinder","--doublet-rate",rate),"base"))
bad(select_analyses(doc,opts("--doublets","scdblfinder","--doublet-action","ignore"),"base"))

# Calls arrive in a different order. One doublet already fails the mitochondrial limit.
m$cell_id <- paste0("cell",seq_len(nrow(m)))
saveRDS(list(metrics=m,matches=list(mito=1)),file.path(tmp,"metrics.rds"))
decide(tmp,defaults$qc,tmp)
calls <- data.frame(cell_id=rev(m$cell_id[-1]), doublet_score=c(.9,rep(.1,57),.8),
                    doublet_class=c("doublet",rep("singlet",57),"doublet"))
decision <- file.path(tmp,"combined")
dir.create(decision)
save_calls <- function(calls)
  saveRDS(list(calls=calls,info=list(sample="one"),warnings="small capture"),file.path(tmp,"calls.rds"))
save_calls(calls)
doublet_qc(c(tmp,tmp),list(action="flag"),decision)
ledger <- readRDS(file.path(decision,"cells.rds"))
stopifnot(sum(ledger$qc_pass)==58L,is.na(ledger$doublet_score[1]),ledger$doublet_score[2]==.8)
doublet_qc(c(tmp,tmp),list(action="remove"),decision)
ledger <- readRDS(file.path(decision,"cells.rds"))
info <- readRDS(file.path(decision,"summary.rds"))
stopifnot("small capture" %in% info$warnings,info$retained==57L,info$doublets$additional_removed==1L,info$failures$doublet==2L,
          ledger$qc_reason[2]=="doublet",ledger$qc_reason[60]=="high_mito,doublet")
save_calls(calls[-1,])
bad(doublet_qc(c(tmp,tmp),list(action="remove"),decision))
cat("Optional marker planning, detection caching and filtering checks passed\n")
