home <- normalizePath("cellsnake")
for (m in c("config","compare","publish","composition")) source(file.path(home,"R",paste0(m,".R")))
tmp <- tempfile()
dir.create(tmp)
prepare <- function(path) {
  for (folder in c("tables","figures")) dir.create(file.path(path,folder),recursive=TRUE)
  path
}
# Unequal sample sizes, sample-sheet order, zero entries and a manual label.
samples <- data.frame(sample=c("B","A","C"),condition=c("x","x","y"))
meta <- data.frame(sample=c(rep("A",4),"B","C"),
                   cell_type=c("T <test>","T <test>","T <test>","Unassigned","B","B"))
xy <- cbind(1:6,c(0,1,4,3,2,1))
rownames(xy) <- rownames(meta)
counts <- type_counts(meta)
tab <- composition_tables(counts,samples)
stopifnot(identical(colnames(tab$counts),samples$sample),nrow(tab$by_sample)==9,
          all(colSums(tab$pct)==100),tab$pct["T <test>","A"]==75,
          tab$pct["Unassigned","A"]==25,tab$counts["B","A"]==0,
          with(tab$conditions,mean_percent[cell_type=="T <test>" & condition=="x"]==37.5))
samples$condition[2] <- ""
stopifnot(is.null(composition_tables(counts,samples)$conditions))
samples$condition[2] <- "x"
out <- prepare(file.path(tmp,"joint"))
page <- composition_report(counts,samples,out,"pdf",TRUE,meta,xy)
stopifnot(any(grepl("T &lt;test&gt;",page,fixed=TRUE)),!any(grepl("T <test>",page,fixed=TRUE)),
          all(file.exists(file.path(out,"tables",c("cell_type_composition.tsv","cell_type_by_condition.tsv")))),
          all(file.size(file.path(out,"figures",c("umap_cell_types.png","umap_cell_types.pdf",
                  "cell_type_composition.png","umap_cell_types_by_sample.png")))>0),
          inherits(try(type_maps(xy[6:1,],meta,type_view(tab$counts),out,"png",FALSE),silent=TRUE),"try-error"))
# A sample by itself has no split panels. Independent aggregation must align
# type names even when labels are absent in individual samples.
for (id in samples$sample) {
  dest <- prepare(file.path(tmp,id))
  cells <- meta[meta$sample==id,]
  answer <- composition_report(type_counts(cells),samples[samples$sample==id,],dest,"svg",FALSE,
                               cells,xy[meta$sample==id,,drop=FALSE])
  stopifnot(is.null(answer),!any(grepl("by_sample|png",list.files(file.path(dest,"figures")))))
}
independent <- independent_counts(tmp,samples$sample)
stopifnot(all(independent[rownames(counts),colnames(counts)]==counts))
parent <- prepare(file.path(tmp,"independent"))
panel <- composition_report(independent,samples,parent,"png",TRUE)
stopifnot(!any(grepl("UMAP",panel)),any(grepl("cell_type_composition.png",panel)))
empty <- prepare(file.path(tmp,"empty"))
all_unknown <- type_counts(transform(meta,cell_type="Unassigned"))
empty_page <- composition_report(all_unknown,samples,empty,"png",TRUE)
stopifnot(any(grepl("All cells are unassigned",empty_page)),!length(list.files(file.path(empty,"figures"))),
          file.exists(file.path(empty,"tables/cell_type_composition.tsv")))
# More than one page of samples and the long tail of types stay in the TSV.
many <- matrix(1L,19,31,dimnames=list(c(paste("type",1:17),"Other types","Unassigned"),paste0("S",1:31)))
view <- type_view(many)
stopifnot(all(abs(colSums(view$pct)-100)<1e-8),length(view$colors)==16L,
          identical(names(view$colors),rownames(view$pct)))
large <- prepare(file.path(tmp,"many"))
invisible(composition_report(many,data.frame(sample=colnames(many)),large,"png",TRUE))
stopifnot(file.exists(file.path(large,"figures/cell_type_composition_2.png")),
          nrow(read.delim(file.path(large,"tables/cell_type_composition.tsv")))==length(many))
cat("Composition, condition averages, joint maps, pagination and independent summaries passed\n")

# Exercise independent publication and manifest checks without starting Snakemake. The
# fixture replaces only the per-sample Seurat assembly with its saved tables.
release <- readLines(file.path(home,"VERSION"))
source(file.path(home,"R/cache.R"))
assemble <- function(b,labels,cfg,name,path,runtime,export,report,sample) {
  prepare(path)
  cells <- meta[meta$sample==sample,]
  composition_report(type_counts(cells),labels,path,"png",FALSE)
  data.frame(sample=sample,cells=nrow(cells))
}
branch <- list(units=setNames(rep(list(list()),3),samples$sample))
stage <- file.path(tmp,"stage")
ind <- independent_outputs(branch,samples,defaults,"analysis",file.path(tmp,"old"),stage,
                           NULL,FALSE,FALSE,"version")
stopifnot(sum(ind$cells)==6L,products_complete(stage,required=TRUE))
writeLines("incomplete",file.path(stage,"tables/cell_type_composition.tsv"))
stopifnot(!products_complete(stage,required=TRUE))
