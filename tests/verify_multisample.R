# Rscript --vanilla tests/verify_multisample.R <results>
# Requires only the published synthetic comparison and Seurat, without project state.
suppressPackageStartupMessages(library(Seurat))
root <- normalizePath(commandArgs(trailingOnly=TRUE)[1],mustWork=TRUE)
read_table <- function(...) read.delim(file.path(root,...),stringsAsFactors=FALSE)
get_obj <- function(...) {
  obj <- readRDS(file.path(root,...,"seurat.rds"))
  stopifnot(validObject(obj),inherits(obj[["RNA"]],"Assay5"),
            identical(colnames(obj),rownames(Embeddings(obj,"umap"))),
            identical(colnames(obj),rownames(obj[["RNA_snn"]])),
            all(as.character(obj$seurat_clusters)==as.character(Idents(obj))))
  obj
}
baseline <- get_obj("baseline")
summary <- read_table("baseline/tables/resolution_summary.tsv")
overlap <- read_table("baseline/tables/resolution_overlap.tsv")
composition <- read_table("baseline/tables/resolution_composition.tsv")
stopifnot(ncol(baseline)==120L,identical(summary$resolution,c(.3,.5,1.1)),
          identical(summary$primary,c(FALSE,TRUE,FALSE)),
          all(baseline$RNA_snn_res.0.5==Idents(baseline)),
          all(tapply(overlap$cells,overlap$from_resolution,sum)==ncol(baseline)),
          all(tapply(composition$cells,composition$resolution,sum)==ncol(baseline)))
for (i in seq_len(nrow(summary))) {
  ids <- baseline[[paste0("RNA_snn_res.",summary$resolution[i]),drop=TRUE]]
  stopifnot(length(unique(ids))==summary$clusters[i])
}
for (method in c("rpca","cca")) {
  obj <- get_obj(method)
  corrected <- Embeddings(obj,paste0("integrated.",method))
  stopifnot(identical(colnames(baseline),colnames(obj)),
            identical(Embeddings(obj,"pca"),Embeddings(baseline,"pca")),
            identical(rownames(corrected),colnames(obj)),
            isTRUE(all.equal(unname(Embeddings(obj,"umap.unintegrated")),
                             unname(Embeddings(baseline,"umap")))),
            all(is.finite(corrected)),ncol(corrected)==10L,
            any(abs(corrected - Embeddings(obj,"pca")[,1:10]) > 1e-6),
            !identical(obj[["RNA_snn"]],baseline[["RNA_snn"]]))
  for (layer in c("counts","data")) {
    stopifnot(identical(LayerData(obj, layer=layer),LayerData(baseline,layer=layer)))
  }
  # Recompute the SNN from stored corrected coordinates, independently of the cache.
  set.seed(42)
  graph <- FindNeighbors(corrected,k.param=20,nn.method="annoy",verbose=FALSE)$snn
  stopifnot(all(graph==obj[["RNA_snn"]]))
  markers <- read_table(method,"tables/ranked_markers.tsv")
  groups <- as.character(Idents(obj))
  expression <- expm1(as.matrix(LayerData(baseline,layer="data")))
  for (i in seq_len(nrow(markers))) {
    x <- expression[markers$feature[i],]
    member <- groups==markers$cluster[i]
    stopifnot(abs(markers$log2_fc[i]-log2((mean(x[member])+1)/(mean(x[!member])+1)))<1e-10)
  }
  if (method=="rpca") rpca <- corrected else stopifnot(any(abs(corrected-rpca)>1e-6))
}
for (id in c("A","B")) {
  obj <- get_obj("independent","samples",id)
  stopifnot(ncol(obj)==60L, all(obj$sample==id),
            setequal(colnames(obj),colnames(baseline)[baseline$sample==id]),
            all(LayerData(obj,layer="counts")==LayerData(baseline,layer="counts")[rownames(obj),colnames(obj)]),
            !any(grepl("integrated",Reductions(obj))))
}
independent <- read_table("independent/tables/cell_type_composition.tsv")
stopifnot(any(grepl('href="independent/report.html"',readLines(file.path(root,"index.html")),fixed=TRUE)),
          all(tapply(independent$cells,independent$sample,sum)==60L),
          setequal(independent$sample,c("A","B")),
          !file.exists(file.path(root,"independent/figures/umap_cell_types_by_sample.png")))
rows <- read_table("comparison.tsv")
scores <- read_table("agreement.tsv")
stopifnot(nrow(rows)==5L,all(rows$status=="current"),nrow(scores)==3L,
          !any(grepl("independent",scores$first)), !any(grepl("independent",scores$second)),
          file.exists(file.path(root,"index.html")))
pages <- list.files(root,pattern="\\.html$",recursive=TRUE,full.names=TRUE)
for (page in pages) {
  text <- paste(readLines(page), collapse="\n")
  tags <- regmatches(text,gregexpr('(href|src)="[^"]+"',text))[[1]]
  links <- sub('"$','',sub('^[^"]+"','',tags))
  anchors <- startsWith(links,"#")
  for (anchor in links[anchors])
    stopifnot(grepl(sprintf('id="%s"',substring(anchor,2)),text,fixed=TRUE))
  stopifnot(all(file.exists(file.path(dirname(page),links[!anchors]))))
}
cat("Validated both integrations, raw RNA markers, two independent objects, three resolutions,",
    nrow(scores),"matched comparisons and links in",length(pages),"HTML reports\n")
