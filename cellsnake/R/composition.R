# All summaries use final, per-cell assignments from the primary partition.
# Keep zeroes and Unassigned in the denominator, including after manual edits.
type_counts <- function(meta) {
  stopifnot(!anyNA(meta$cell_type),!anyNA(meta$sample))
  table(cell_type=as.character(meta$cell_type),sample=as.character(meta$sample))
}

# Independent cluster IDs are unrelated. Combine only named types, reading
# small published tables so unchanged samples need no Seurat object.
independent_counts <- function(parent,samples) {
  units <- lapply(samples,function(id) {
    x <- read.delim(file.path(parent,id,"tables/cell_type_composition.tsv"),
                    quote="",na.strings=character(),colClasses="character")
    stopifnot(all(x$sample==id),!anyDuplicated(x$cell_type))
    setNames(as.integer(x$cells),x$cell_type)
  })
  types <- unique(unlist(lapply(units,names),use.names=FALSE))
  counts <- matrix(0L,length(types),length(samples),dimnames=list(types,samples))
  for (i in seq_along(units)) counts[names(units[[i]]),i] <- units[[i]]
  counts
}

composition_tables <- function(counts,metadata) {
  stopifnot(setequal(colnames(counts),metadata$sample),all(colSums(counts)>0))
  totals <- rowSums(counts)
  counts <- counts[order(names(totals)=="Unassigned",-totals,names(totals),method="radix"),
                   metadata$sample,drop=FALSE]
  sizes <- colSums(counts)
  pct <- sweep(counts,2,sizes,"/")*100
  by_sample <- data.frame(sample=rep(colnames(counts),each=nrow(counts)),
                          cell_type=rownames(counts),cells=as.vector(counts),
                          sample_cells=rep(unname(sizes),each=nrow(counts)),
                          percent=as.vector(pct))
  conditions <- NULL
  if ("condition" %in% names(metadata)) {
    group <- metadata$condition
    by_sample$condition <- rep(group,each=nrow(counts))
    if (all(!is.na(group) & nzchar(trimws(group)))) {
      conditions <- do.call(rbind,lapply(unique(group),function(id) {
        idx <- group==id
        data.frame(condition=id,cell_type=rownames(counts),samples=sum(idx),
                   mean_percent=unname(rowMeans(pct[,idx,drop=FALSE])))
      }))
    }
  }
  list(counts=counts,pct=pct,by_sample=by_sample,conditions=conditions)
}

# Keep plots legible on large panels. Preserve every label in both tables.
type_view <- function(counts) {
  types <- rownames(counts)
  named <- setdiff(types,"Unassigned")
  key <- setNames(types,types)
  other <- NULL
  if (length(named)>14L) {
    other <- tail(make.unique(c(types,"Other types")),1)
    key[named[-seq_len(14)]] <- other
    named <- head(named,14)
  }
  colors <- c("#166e80","#cf5b38","#6b58a5","#329460","#bb8020","#3977c5","#b83b72",
              "#6b843b","#79462b","#20a8af","#783980","#9f9b22","#e2809a","#324561")
  palette <- setNames(colors[seq_along(named)],named)
  if (length(other)) palette[other] <- "#b6c6cb"
  if ("Unassigned" %in% types) palette["Unassigned"] <- "#737984"
  grouped <- rowsum(as.matrix(counts),key,reorder=FALSE)
  list(key=key,colors=palette,pct=sweep(grouped,2,colSums(grouped),"/")*100,other=other)
}

short_label <- function(x,n) ifelse(nchar(x)>n,paste0(substr(x,1,n-3),"..."),x)

# Reserve a separate legend area so it never obscures cells or small bars.
type_figure <- function(colors,draw,height,panels=matrix(1L)) {
  legend_height <- .24*ceiling(length(colors)/2)+.30
  render <- function() {
    layout(rbind(panels,max(panels)+1L),heights=c(rep(height/nrow(panels),nrow(panels)),legend_height))
    draw()
    par(mar=rep(0,4))
    plot.new()
    legend("center",legend=short_label(names(colors),24),fill=colors,border=NA,
           ncol=min(2,length(colors)),bty="n",cex=.83,x.intersp=.6)
  }
  attr(render,"height") <- height+legend_height
  render
}

type_maps <- function(xy,meta,view,dest,format,report) {
  stopifnot(identical(rownames(xy),rownames(meta)))
  colors <- view$colors[view$key[as.character(meta$cell_type)]]
  limits <- apply(xy[,1:2,drop=FALSE],2,range)
  map <- function(idx,title,scale) {
    plot(xy[idx,1],xy[idx,2],col=colors[idx],pch=16,
         cex=scale*max(.2,min(.85,43/sqrt(length(idx)))),
         xlim=limits[,1],ylim=limits[,2],asp=1,axes=FALSE,xlab="",ylab="",main=title)
  }
  full <- type_figure(view$colors,function() {
    par(mar=c(.2,.2,2,.2),col.main="#153349")
    map(seq_len(nrow(xy)),"Cell types on UMAP",1)
  },4.6)
  overview <- draw_preview(dest,"figures/umap_cell_types",format,full,report,"Cell types on UMAP")
  samples <- colnames(view$pct)
  detail <- NULL
  if (length(samples)>=2L && length(samples)<=12L) {
    panels <- split(seq_len(nrow(meta)),factor(meta$sample,levels=samples))
    ncols <- if (length(samples)<=4L) 2L else 3L
    nrows <- ceiling(length(samples)/ncols)
    grid <- matrix(c(seq_along(samples),rep(0,nrows*ncols-length(samples))),ncol=ncols,byrow=TRUE)
    facets <- type_figure(view$colors,function() {
      par(mar=c(.1,.1,1.6,.1),col.main="#153349")
      for (id in samples) map(panels[[id]],short_label(id,22),.72)
    },nrows*5/ncols,grid)
    detail <- draw_preview(dest,"figures/umap_cell_types_by_sample",format,facets,report,
                           "Cell types in each sample on the shared UMAP")
  }
  list(overview=overview,split=detail)
}

composition_bars <- function(view,dest,format,report) {
  pages <- split(seq_len(ncol(view$pct)),ceiling(seq_len(ncol(view$pct))/30))
  unlist(lapply(seq_along(pages),function(i) {
    pct <- view$pct[,rev(pages[[i]]),drop=FALSE]
    labels <- short_label(colnames(pct),18)
    bars <- type_figure(view$colors,function() {
      par(mar=c(3.7,min(12,1+max(nchar(labels))*.56),2.5,1),col.main="#153349",las=1)
      barplot(pct,horiz=TRUE,col=view$colors,border=NA,space=.38,xlim=c(0,100),
              names.arg=labels,cex.names=.82,axes=FALSE,main="Cell types by sample")
      axis(1,at=seq(0,100,25),labels=paste0(seq(0,100,25),"%"),tick=FALSE)
    },max(2.5,1.6+.45*ncol(pct)))
    stem <- paste0("figures/cell_type_composition",if (i>1L) paste0("_",i) else "")
    draw_preview(dest,stem,format,bars,report,"Percentages of retained cells by type and sample")
  }))
}

composition_grid <- function(tab,view) {
  counts <- tab$counts
  samples <- colnames(counts)
  header <- sprintf('<th scope="col">%s<br><small>n = %s</small></th>',
                    esc(samples),format(colSums(counts),big.mark=",",trim=TRUE))
  rows <- lapply(seq_len(nrow(counts)),function(i) {
    type <- rownames(counts)[i]
    pct <- tab$pct[i,]
    cells <- counts[i,]
    text <- ifelse(pct>0 & pct<.1,"&lt;0.1%",sprintf("%.1f%%",pct))
    paste0('<tr><th scope="row"><span style="color:',view$colors[view$key[type]],'">&#9679;</span> ',
           esc(type),'</th>',paste(sprintf(
             '<td style="background:rgba(12,130,117,%.3f)"><span class="percent">%s</span><span class="count">%s</span></td>',
             .55*sqrt(pct/100),text,format(cells,big.mark=",",trim=TRUE)),collapse=""),
           '<td>',format(sum(cells),big.mark=","),'</td></tr>')
  })
  c('<div class="composition">',
    '<input id="counts" type="checkbox"> <label for="counts">Show cell counts instead of percentages</label>',
    '<table><thead><tr><th>Cell type</th>',header,'<th>Total cells</th></tr></thead><tbody>',
    unlist(rows),'</tbody></table></div>')
}

composition_report <- function(counts,metadata,dest,format,report,meta=NULL,xy=NULL) {
  tab <- composition_tables(counts,metadata)
  tsv(tab$by_sample,file.path(dest,"tables/cell_type_composition.tsv"))
  if (!is.null(tab$conditions)) tsv(tab$conditions,file.path(dest,"tables/cell_type_by_condition.tsv"))
  if (identical(rownames(counts),"Unassigned")) {
    if (!report) return(NULL)
    return(c('<section id="cell-types"><h2>Cell type composition</h2>',
             '<p>All cells are unassigned. Review the annotation results and add labels before comparing cell types.</p>',
             '<a href="tables/cell_type_composition.tsv">Download sample counts</a>',
             if (!is.null(tab$conditions)) ' · <a href="tables/cell_type_by_condition.tsv">Download condition means</a>',
             '</section>'))
  }
  view <- type_view(tab$counts)
  maps <- if (!is.null(xy)) type_maps(xy,meta,view,dest,format,report)
  bars <- composition_bars(view,dest,format,report)
  if (!report) return(NULL)
  unresolved <- sum(tab$counts[rownames(tab$counts)=="Unassigned",])
  n <- sum(counts)
  c('<section id="cell-types"><h2>Cell type composition</h2>',
    sprintf('<p><strong>%s of %s cells assigned (%.1f%%)</strong> · %d cell types · %s unassigned</p>',
            format(n-unresolved,big.mark=","),format(n,big.mark=","),100*(1-unresolved/n),
            sum(rownames(counts)!="Unassigned"),format(unresolved,big.mark=",")),
    '<p>Each percentage uses all retained cells in that sample, including unassigned cells. Manual labels take precedence. These comparisons are descriptive.</p>',
    if (length(view$other)) sprintf("<aside>Plots group less abundant labels as %s. The table retains every type.</aside>",esc(view$other)),
    '<div class="type-figures">',maps$overview,bars,'</div>',
    '<p><a href="tables/cell_type_composition.tsv" download>Download sample counts and percentages</a></p>',
    composition_grid(tab,view),
    if (!is.null(tab$conditions)) c(
      '<details><summary>Mean percentages by condition</summary>',
      '<p>Each sample has equal weight. Check the number of independent donors before interpreting differences.</p>',
      '<a href="tables/cell_type_by_condition.tsv">Download condition means</a>',
      html_table(transform(tab$conditions,mean_percent=round(mean_percent,2))),'</details>'),
    if (length(maps$split)) c('<details open><summary>Compare samples on the same UMAP</summary>',
       '<p>All panels use the joint coordinates and cell type colors above.</p>',
       '<div class="type-split">',maps$split,'</div></details>'),'</section>')
}
