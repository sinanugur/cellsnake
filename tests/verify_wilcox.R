suppressPackageStartupMessages(library(Seurat))
path <- commandArgs(trailingOnly=TRUE)[1]
object <- readRDS(file.path(path,"seurat.rds"))
table <- read.delim(file.path(path,"tables/wilcox_markers.tsv"),colClasses=c(cluster="character"))
reference <- FindAllMarkers(object,assay="RNA",slot="data",test.use="wilcox",densify=FALSE,
                            min.pct=.1,logfc.threshold=.25,only.pos=TRUE,verbose=FALSE)
key <- function(x) paste(x$cluster,x$gene,sep=":")
idx <- match(key(table),key(reference))
stopifnot(nrow(table)>0L,nrow(table)==nrow(reference),!anyNA(idx),!anyDuplicated(idx),
          !file.exists(file.path(path,"tables/ranked_markers.tsv")),
          object@misc$cellsnake$effective$wilcox$backend %in% c("presto","limma","stats"))
for (column in c("p_val","p_val_adj","avg_log2FC","pct.1","pct.2"))
  stopifnot(isTRUE(all.equal(table[[column]],reference[[column]][idx],tolerance=1e-12)))
cat(nrow(table),"Wilcoxon rows match Seurat on joined RNA\n")
