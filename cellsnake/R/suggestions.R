# Report-only guidance. Use small summaries, never expression values or new jobs.
next_step <- function(title,text,command=NULL,href=NULL,link=NULL) {
  c(paste0("<details><summary>",esc(title),"</summary><p>",esc(text),"</p>"),
    if (!is.null(href)) sprintf('<a href="%s">%s</a>',href,esc(link)),
    if (!is.null(command)) sprintf("<pre><code>%s</code></pre>",esc(command)),
    "</details>")
}

sample_step <- function(counts,metadata) {
  if (is.null(counts) || ncol(counts)<2L) return(NULL)
  types <- setdiff(rownames(counts),"Unassigned")
  if (!length(types)) return(NULL)
  sizes <- colSums(counts)
  pct <- sweep(counts[types,,drop=FALSE],2,sizes,"/")*100
  spread <- apply(pct,1,function(x) diff(range(x)))
  if (max(spread)<.1) return(NULL)
  type <- types[which.max(spread)]
  low <- which.min(pct[type,])
  high <- which.max(pct[type,])
  describe <- function(i) sprintf("%s (%.1f%%, %d of %d cells)",colnames(counts)[i],
                                  pct[type,i],counts[type,i],sizes[i])
  group <- metadata[["condition"]]
  donor <- metadata[["donor"]]
  note <- "Check sample quality and label consistency before interpreting this descriptive difference."
  if (length(group) && all(!is.na(group) & nzchar(trimws(group))) && length(unique(group))>1L) {
    if (!length(donor) || anyNA(donor) || any(!nzchar(trimws(donor))))
      note <- "Check donor replication before comparing conditions. Samples can be repeat captures of one donor."
    else if (any(vapply(split(donor,group),function(x) length(unique(x)),integer(1))<2L))
      note <- "At least one condition has only one donor. Cell counts cannot substitute for donor replication."
    else note <- "Review the condition means and account for repeated donors before testing differences. For expression comparisons, consider aggregating raw counts by donor, condition and cell type."
  }
  next_step(sprintf('Compare the "%s" label across samples',type),
            paste("This label has the widest range in sample percentages, from",describe(low),
                  "to",paste0(describe(high),"."),note),
            href="#cell-types",link="Check counts and percentages")
}

# Match the plot command's ID and symbol lookup. Never insert arbitrary feature
# names into a shell command. Limit both the number of lookups and plot files.
plot_candidates <- function(genes,map) {
  genes <- unique(genes[!is.na(genes) & grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$",genes)])
  genes <- head(genes,12L)
  head(genes[vapply(genes,function(g) length(gene_index(map,g))==1L,logical(1))],8L)
}

review_steps <- function(annotation,name,sample,map) {
  if (is.null(annotation)) return(NULL)
  rows <- annotation$rows
  pending <- rows$cell_type=="Unassigned" & rows$cell_type_status!="manual"
  if (!any(pending)) return(NULL)
  ids <- rows$cluster[pending]
  describe <- function(x) {
    paste0(if (length(x)==1L) "cluster " else "clusters ",paste(head(x,8),collapse=", "),
           if (length(x)>8L) paste0(" and ",length(x)-8L," more") else "")
  }
  evidence <- annotation$evidence
  flagged <- function(status) rows$cluster[pending & rows$marker_status==status]
  mixed <- flagged("mixed")
  subtype <- flagged("subtype_conflict")
  conflict <- flagged("conflict")
  genes <- notes <- character()
  if (length(subtype)) {
    genes <- c("CD4","CD8B")
    notes <- paste0("CD4 and CD8B evidence conflicts with the proposed T cell subtype in ",
                    describe(subtype),".")
  }
  if (length(mixed) || length(conflict)) {
    signals <- evidence[evidence$cluster %in% c(mixed,conflict) &
                        evidence$support>=3 & evidence$fraction>=.20,]
    # Include one representative of each lineage before suggesting second genes.
    pairs <- lapply(head(unique(signals$positive),6L),function(x) panel_genes(x)[1:2])
    genes <- c(genes,unlist(lapply(pairs,`[`,1)),unlist(lapply(pairs,`[`,2)))
    if (length(mixed))
      notes <- c(notes,paste0("Check for distinct populations in ",describe(mixed),"."))
    if (length(conflict))
      notes <- c(notes,"Compare the proposed labels with the competing marker signals.")
  }
  command <- NULL
  if (!nzchar(sample)) {
    genes <- plot_candidates(genes,map)
    if (length(genes)) command <- paste("cellsnake plot -n",name,"--genes",paste(genes,collapse=","))
  }
  scope <- if (nzchar(sample)) paste0(" --sample ",sample) else ""
  html <- c(next_step(sprintf("Review %d unassigned cells in %s",sum(rows$cells[pending]),describe(ids)),
              paste(c(notes,"Inspect the evidence for each cluster before editing its label."),collapse=" "),
              command,
              "#annotation","Review cluster labels and evidence"),
    next_step("Apply reviewed labels",
              "Save the template as labels.tsv in the project directory. Edit cell_type_manual only. Blank entries clear existing overrides.",
              sprintf("cellsnake annotate -n %s%s --labels labels.tsv --dry-run",name,scope),
              "tables/annotation_template.tsv","Download the label template"))
  list(html=html,plot=command)
}

suggestion_panel <- function(steps) {
  if (!length(steps)) return(NULL)
  c('<section class="suggestions"><h2>Suggested next steps</h2>',
    '<p>Expand a suggestion for details. Run commands from the project directory. Nothing runs when you open this report.</p>',
    steps,
    if (any(grepl("--dry-run",steps,fixed=TRUE)))
      '<p>Remove <code>--dry-run</code> after checking the preview.</p>',
    if (any(grepl("--from ",steps,fixed=TRUE)))
      '<p>Use a fresh analysis name with <code>--from</code>. Manual overrides stay with the original analysis.</p>',
    '</section>')
}

downstream_report <- function(cfg,name,sample,metadata,counts,annotation,map,ranked,choice,clusters,export) {
  # Independent reports describe a single sample. The plot command currently
  # targets every sample, so never infer that a gene occurs in all of them.
  joint <- !nzchar(sample)
  review <- review_steps(annotation,name,sample,map)
  steps <- c(review$html,sample_step(counts,metadata))
  preview <- function(suffix,flags)
    sprintf("cellsnake run -n %s-%s --from %s %s --dry-run",name,suffix,name,flags)
  if (joint && is.null(review$plot) && NROW(ranked)>0L) {
    genes <- plot_candidates(ranked$feature[ranked$rank==1],map)
    if (length(genes))
      steps <- c(steps,next_step("Inspect leading markers on UMAP",
                  "Check whether top-ranked markers concentrate in a cluster or extend across its neighbors.",
                  paste("cellsnake plot -n",name,"--genes",paste(head(genes,4L),collapse=",")),
                  marker_file(cfg$markers$method),"View the ranked genes"))
  }
  if (!joint && NROW(ranked)>0L)
    steps <- c(steps,next_step("Check markers within this sample",
                "Compare the leading genes with the same cell type in other samples. Cluster numbers are local to this sample.",
                href=marker_file(cfg$markers$method),link="Inspect sample markers"))
  if (!is.null(choice)) {
    weak <- choice$clusters[choice$clusters$resolution==choice$resolution & choice$clusters$weak,]
    if (nrow(weak))
      steps <- c(steps,next_step("Review weakly supported clusters",
                  sprintf("%d clusters at the selected resolution have low stability or insufficient support. Inspect their markers before interpreting small populations.",nrow(weak)),
                  href="tables/cluster_stability.tsv",link="Inspect stability scores"))
  } else if (length(setdiff(cfg$clustering$resolutions,cfg$clustering$resolution))) {
    steps <- c(steps,next_step("Trace cluster splits across resolutions",
                "Use shared cells to follow a population as the resolution changes. Cluster numbers belong to individual partitions.",
                href="tables/resolution_overlap.tsv",link="Compare adjacent partitions"))
  } else if (joint && clusters>1L) {
    steps <- c(steps,next_step("Check clustering stability",
                "Compare candidate resolutions on the saved neighbor graph. A stable partition can still contain mixed populations.",
                preview("stability","--resolution auto")))
  }
  if (joint && clusters>1L && cfg$markers$method=="none")
    steps <- c(steps,next_step("Find descriptive markers",
                "Rank genes by their expression and detection differences across clusters.",
                preview("markers","--markers fast")))
  if (joint && cfg$markers$method=="fast" && NROW(ranked)>0L)
    steps <- c(steps,next_step("Test cluster markers with Wilcoxon",
                "Compare each cluster with the remaining cells. These exploratory tests cannot establish differences between conditions.",
                preview("wilcox","--markers wilcox")))
  if (joint && !export)
    steps <- c(steps,next_step("Continue in Seurat",
                "Export the complete Seurat object from saved checkpoints for custom analyses in R.",
                paste("cellsnake export -n",name,"--dry-run")))
  suggestion_panel(steps)
}
