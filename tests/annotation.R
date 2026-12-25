# No external data, user cache or network access required.
home <- normalizePath("cellsnake")
root <- tempfile("annotation tests ")
Sys.setenv(CELLSNAKE_REF_CACHE=root)
for (m in c("config","inputs","cache","resolution")) source(file.path(home,"R",paste0(m,".R")))
source("tests/cli.R")
source(file.path(home,"workflow/scripts/annotation.R"))
bad <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
doc <- list(version=2L,analyses=list(base=mapping()))
config <- function(...) {
  opt <- parse_cli(c("run",...))
  if (!is.null(opt$species)) doc$project$species <- opt$species
  select_analyses(doc,opt,"base")$configs$base
}
rt <- versions()
rt["SingleR"] <- "2.4.0"
samples <- read_samples(file.path(root,"samples.csv"),normalizePath("examples/two_samples"))
plan <- function(...) make_plan(samples,list(...),NULL,TRUE,rt)
base <- config("--annotation","singler")
immune <- config("--tissue","pbmc")
stopifnot(reference_id("human")=="hpca",reference_id("mouse")=="mouse_rnaseq",
          annotation_spec(base,rt,samples$rows)$id=="hpca",
          annotation_spec(immune,rt,samples$rows)$id=="monaco",
          annotation_spec(config("--species","mouse","--tissue","pbmc"),rt,samples$rows)$id=="immgen",
          is.null(plan(demo=config())$branches$demo$annotation))
bad(config("--no-annotation","--reference","hpca"))
bad(config("--reference","../bad"))
bad(plan(config("--reference","immgen")))
absent <- rt
absent["SingleR"] <- "missing"
bad(make_plan(samples,list(base),NULL,TRUE,absent))
stopifnot(!is.null(annotation_spec(config(),absent,samples$rows)$skip))
qc <- make_plan(samples,list(base),NULL,FALSE,absent)
stopifnot(is.null(qc$branches[[1]]$annotation))
p <- plan(a=base,b=immune,c=config("--reference","monaco","--markers","none"),
          d=config("--no-annotation"),e=config("--tissue","pbmc","--independent"))
b <- p$branches
stopifnot(identical(b$a$cluster,b$b$cluster),identical(b$a$markers,b$b$markers),
          b$a$annotation!=b$b$annotation,b$b$annotation==b$c$annotation,
          is.null(b$d$annotation),length(unique(vapply(b$e$units,"[[","","annotation")))==2L)
auto <- plan(automatic=config("--annotation","singler","--resolution","auto"))
stopifnot(is.null(auto$branches$automatic$annotation),identical(auto$pending_references,"hpca"))

# Substitute a deterministic transport. Bad downloads cannot replace verified files.
spec <- references$hpca
sample_parts <- setNames(lapply(names(reference_files),charToRaw),names(reference_files))
spec$sha256 <- vapply(sample_parts,digest::digest,"",algo="sha256",serialize=FALSE)
references$hpca <- spec
paths <- reference_paths(spec)
calls <- 0L
download.file <- function(url,destfile,...) {
  calls <<- calls+1L
  key <- URLdecode(sub("^https://gypsum.artifactdb.com/file/","",url))
  label <- match(key,paste0("celldex/hpca/2024-02-26/",reference_files))
  writeBin(sample_parts[[label]],destfile)
  0L
}
stopifnot(reference_status(spec)=="missing")
bad(fetch_reference("hpca",TRUE))
stopifnot(!file.exists(root),calls==0L)
fetch_reference("hpca",FALSE)
fetch_reference("hpca",TRUE)
stopifnot(calls==3L,reference_status(spec,TRUE)=="verified")
writeBin(as.raw(1),paths[1])
bad(fetch_reference("hpca",TRUE))
stopifnot(reference_status(spec,TRUE)=="invalid",calls==3L)
fetch_reference("hpca",FALSE)
stopifnot(calls==4L,reference_status(spec,TRUE)=="verified")
references$hpca$sha256[1] <- paste(rep("0",64),collapse="")
bad(fetch_reference("hpca",FALSE))
stopifnot(reference_status(spec,TRUE)=="verified")
cat("Reference selection, offline access, repair and cache keys passed\n")

# Exercise the same HDF5 layout as celldex, with synthetic labels and profiles.
set.seed(111)
genes <- paste0("G",1:400)
labels <- rep(c("Alpha","Beta"),each=4)
x <- matrix(runif(400*8),nrow=400)
x[1:100,1:4] <- x[1:100,1:4]+4
x[101:200,5:8] <- x[101:200,5:8]+4
write_part <- function(path,group,values) {
  file <- hdf5r::H5File$new(path,mode="w")
  on.exit(file$close_all())
  g <- file$create_group(group)
  if ("data/0" %in% names(values)) g$create_group("data")
  for (key in names(values)) g[[key]] <- values[[key]]
}
write_part(paths["genes"],"data_frame",list(row_names=genes))
write_part(paths["labels"],"data_frame",list(column_names="label.main","data/0"=labels))
write_part(paths["expression"],"dense_array",list(data=x))
spec$paths <- paths
spec$sha256 <- vapply(paths,function(p) identify(p)$sha,"")
spec$min_shared <- 200L
ref <- read_reference(spec,genes)
profiles <- cbind("10"=x[,1],"2"=x[,7],"3"=0)
rownames(profiles) <- genes
ids <- rep(colnames(profiles),each=3)
short <- classify_profiles(profiles,ids,read_reference(spec,genes[1:90]),200L)
stopifnot(all(short$cell_type=="Unassigned"),all(short$cell_type_status=="insufficient_overlap"))
if (versions()["SingleR"]!="missing") {
  pred <- classify_profiles(profiles,ids,ref,200L)
  stopifnot(identical(pred$cell_type,c("Alpha","Beta","Unassigned")),
            pred$cell_type_status[3]=="insufficient_expression")
  # Match the Seurat v5 feature metadata and first-stage cluster ordering.
  suppressPackageStartupMessages(library(SeuratObject))
  counts <- Matrix::Matrix(ceiling(profiles[,rep(1:3,each=3)]*10),sparse=TRUE)
  colnames(counts) <- paste0("cell",seq_along(ids))
  object <- CreateSeuratObject(counts=counts)
  LayerData(object,assay="RNA",layer="data") <- log1p(counts)
  features <- data.frame(id=genes,symbol=genes,row.names=genes)
  features$symbol[2] <- genes[1]
  object[["RNA"]] <- AddMetaData(object[["RNA"]],features)
  names(ids) <- colnames(counts)
  saveRDS(object,file.path(root,"object.rds"))
  saveRDS(ids,file.path(root,"clusters.rds"))
  annotation(c(root,root),spec,root)
  result <- readRDS(file.path(root,"annotation.rds"))
  stopifnot(result$info$shared_genes==398L,is.null(result$info$paths),
            identical(result$rows$cell_type,pred$cell_type))
  cat("SingleR classification and abstention passed\n")
}
