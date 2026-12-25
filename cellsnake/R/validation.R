# Small, broad blood lineage panels. Use species-specific symbols and the
# original counts, independently of which differential markers were requested.
blood_panel <- function(species) {
  if (species=="human") return(list(
    "T cells"="CD3D,CD3E,CD3G,TRAC,TRBC1,TRBC2",
    "B cells"="MS4A1,CD79A,CD79B,CD19,BANK1",
    "NK cells"="KLRD1,KLRF1,GNLY,FGFBP2,NCR1",
    Monocytes="CD14,FCN1,VCAN,S100A8,S100A9,MS4A7,FCGR3A,CDKN1C",
    "Dendritic cells"="CD1C,FCER1A,CLEC10A,CLEC4C,LILRA4,TCF4,IL3RA,CLEC9A,XCR1,FLT3",
    Platelets="PF4,PPBP,GP9,GP1BB,TUBB1",
    Progenitors="CD34,SPINK2,PROM1,KIT,AVP,PRSS57"))
  if (species=="mouse") return(list(
    "T cells"="Cd3d,Cd3e,Cd3g,Trac,Trbc1,Trbc2",
    "B cells"="Ms4a1,Cd79a,Cd79b,Cd19,Bank1",
    "NK cells"="Klrd1,Klrk1,Ncr1,Klrb1c",
    Monocytes="Cd14,Ly6c2,Ccr2,S100a8,S100a9,Ms4a7,Fcgr3",
    "Dendritic cells"="Flt3,Clec9a,Xcr1,Siglech,Itgax,Zbtb46",
    Platelets="Pf4,Ppbp,Gp9,Gp1bb,Tubb1",
    Progenitors="Cd34,Spink2,Prom1,Kit,Prss57"))
  fail("Supply a --marker-panel for custom species.")
}

read_panel <- function(path) {
  x <- read.delim(path,colClasses="character",na.strings=character(),check.names=FALSE,
                  comment.char="",fileEncoding="UTF-8-BOM",row.names=NULL)
  if (!all(c("cell_type","positive") %in% names(x)) || anyDuplicated(names(x)) ||
      length(setdiff(names(x),c("cell_type","positive","negative"))))
    fail("Expected a TSV with cell_type, positive and optional negative columns.")
  if (!nrow(x)) fail("Empty marker panel.")
  fields <- setdiff(names(x),"cell_type")
  check_panel(setNames(lapply(seq_len(nrow(x)),function(i) as.list(x[i,fields,drop=FALSE])),x$cell_type))
}

panel_genes <- function(x) unique(trimws(strsplit(fallback(x,""),",",fixed=TRUE)[[1]]))

check_panel <- function(panel) {
  if (identical(panel,"auto")) return(panel)
  if (!is.list(panel) || !length(panel) || is.null(names(panel)) || anyDuplicated(names(panel)) ||
      any(!nzchar(trimws(names(panel))) | names(panel)!=trimws(names(panel)) |
          grepl("[[:cntrl:]]",names(panel))) || "Unassigned" %in% names(panel))
    fail("Expected distinct, nonempty marker panel names.")
  for (key in names(panel)) {
    z <- panel[[key]]
    if (!is.list(z) || !"positive" %in% names(z) ||
        length(setdiff(names(z),c("positive","negative"))) ||
        !all(vapply(z,function(x) scalar(x) && is.character(x) && !grepl("[[:cntrl:]]",x),logical(1))))
      fail("Invalid panel for ",key)
    pos <- panel_genes(z$positive)
    neg <- panel_genes(z$negative)
    if (length(pos)<2L || any(!nzchar(c(pos,neg))) || length(intersect(pos,neg)))
      fail("Use at least two different positive genes and disjoint negative genes for ",key)
  }
  panel
}

marker_panel <- function(cfg) {
  panel <- cfg$annotation$marker_panel
  if (identical(panel,"auto")) panel <- lapply(blood_panel(cfg$project$species),function(x) list(positive=x))
  lapply(panel,function(z) list(positive=panel_genes(z$positive),negative=panel_genes(z$negative)))
}

lineage_name <- function(x) {
  x[x %in% c("T_cells","CD4+ T cells","CD8+ T cells","CD4+ T-cells","CD8+ T-cells","Tgd")] <- "T cells"
  x[x %in% c("B_cell","B-cells")] <- "B cells"
  x[x=="NK_cell"] <- "NK cells"
  x[x=="Monocyte"] <- "Monocytes"
  x[x=="DC"] <- "Dendritic cells"
  x[x %in% c("HSC","CMP","HSC_CD34+","Stem cells")] <- "Progenitors"
  x
}

# Keep only unambiguous symbols. Subset the sparse layer before any arithmetic.
panel_counts <- function(object,genes) {
  rna <- object[["RNA"]]
  f <- rna[[]]
  symbols <- f$symbol
  missing <- is.na(symbols) | !nzchar(symbols)
  symbols[missing] <- f$id[missing]
  keep <- symbols %in% genes & !duplicated(symbols) & !duplicated(symbols,fromLast=TRUE)
  x <- SeuratObject::LayerData(rna,layer="counts")
  stopifnot(identical(rownames(x),rownames(f)))
  x <- x[keep,,drop=FALSE]
  rownames(x) <- symbols[keep]
  x
}

# Count cells supporting a single lineage. A cell with evidence for multiple
# lineages cannot create two populations. The denominator includes all cells.
marker_evidence <- function(counts,ids,panel) {
  stopifnot(identical(colnames(counts),names(ids)),!anyNA(ids),!anyDuplicated(rownames(counts)))
  groups <- factor(ids)
  clusters <- levels(groups)
  sizes <- tabulate(groups)
  detected <- counts>0
  hits <- function(genes) {
    idx <- intersect(genes,rownames(counts))
    if (!length(idx)) return(integer(length(ids)))
    Matrix::colSums(detected[idx,,drop=FALSE])
  }
  # Keep only two scores per cell, independent of the number of panels.
  best <- second <- numeric(length(ids))
  winner <- integer(length(ids))
  for (i in seq_along(panel)) {
    z <- panel[[i]]
    positive <- hits(z$positive)
    score <- positive / max(1L,sum(z$positive %in% rownames(counts)))
    score[positive<2 | hits(z$negative)>0] <- 0
    better <- score>best
    winner[better] <- i
    second <- pmax(second,pmin(best,score))
    best <- pmax(best,score)
  }
  winner[best-second<.15-1e-12] <- 0L
  summarize <- function(flag) tabulate(groups[flag],nbins=length(clusters))
  evidence <- lapply(names(panel),function(key) {
    genes <- panel[[key]]$positive
    found <- intersect(genes,rownames(counts))
    supported <- summarize(winner==match(key,names(panel)))
    data.frame(cluster=clusters,lineage=key,support=supported,cells=sizes,
               fraction=supported/sizes,positive=paste(found,collapse=","),
               negative=paste(intersect(panel[[key]]$negative,rownames(counts)),collapse=","),
               missing_negative=paste(setdiff(panel[[key]]$negative,rownames(counts)),collapse=","),
               available=length(found),total=length(genes),
               missing=paste(setdiff(genes,found),collapse=","))
  })
  tab <- do.call(rbind,evidence)
  tcell <- hits(c("CD3D","CD3E","CD3G","TRAC","TRBC1","TRBC2"))>=2
  cd4 <- summarize(tcell & hits("CD4")>0 & hits("CD8B")==0)
  cd8 <- summarize(tcell & hits("CD8B")>0 & hits("CD4")==0)
  enough <- all(c("CD4","CD8B") %in% rownames(counts))
  subtype <- function(a,b) enough & a>=pmax(3,.15*sizes) & a>=3*b
  subtype_call <- ifelse(subtype(cd4,cd8),"CD4",ifelse(subtype(cd8,cd4),"CD8",""))
  by_cluster <- split(seq_len(nrow(tab)),tab$cluster)
  summary <- do.call(rbind,lapply(seq_along(clusters),function(i) {
    z <- tab[by_cluster[[clusters[i]]],]
    z <- z[order(-z$support,z$lineage),]
    strong <- z$support>=max(3,.20*sizes[i])
    mixed <- sum(strong)>=2L
    leader <- if (strong[1] && !mixed) z$lineage[1] else NA_character_
    data.frame(cluster=clusters[i],cell_type_marker=leader,marker_cells=z$support[1],
               marker_fraction=z$fraction[1],mixed_cluster=mixed,
               mixed_lineages=if (mixed) paste(z$lineage[strong],collapse=" + ") else "",
               cd4_cells=cd4[i],cd8b_cells=cd8[i],
               t_subtype=subtype_call[i])
  }))
  list(summary=summary,evidence=tab)
}

validate_calls <- function(rows,markers,panel,only=FALSE,builtin=TRUE) {
  z <- markers$summary
  stopifnot(setequal(rows$cluster,z$cluster),!anyDuplicated(z$cluster))
  z <- z[match(rows$cluster,z$cluster),,drop=FALSE]
  predicted <- rows$cell_type
  expected <- if (builtin) lineage_name(predicted) else predicted
  known <- expected %in% names(panel)
  observed <- !is.na(z$cell_type_marker)
  status <- ifelse(known,"insufficient","untested")
  if (only) {
    status[] <- "insufficient"
    accept <- observed & z$marker_fraction>=.30
    status[accept] <- "marker_only"
    rows$cell_type[accept] <- z$cell_type_marker[accept]
    rows$cell_type_status[accept] <- "marker_only"
  } else {
    # Don't reject a prediction if its own lineage could never receive a vote.
    usable <- with(markers$evidence,unique(lineage[available>=2L]))
    comparable <- known & observed & expected %in% usable
    status[comparable] <- "conflict"
    status[comparable & expected==z$cell_type_marker] <- "supported"
    if (builtin) {
      conflict <- (startsWith(predicted,"CD4+") & z$t_subtype=="CD8") |
                  (startsWith(predicted,"CD8+") & z$t_subtype=="CD4")
      status[conflict] <- "subtype_conflict"
    }
  }
  status[z$mixed_cluster] <- "mixed"
  review <- status %in% c("conflict","mixed","subtype_conflict")
  rows$cell_type_status[review] <- "review"
  rows$cell_type[review] <- "Unassigned"
  cbind(rows,marker_status=status,z[setdiff(names(z),"cluster")])
}
