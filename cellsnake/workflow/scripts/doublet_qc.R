# Reconcile the independently cached QC decisions and detector calls by cell ID.
doublet_qc <- function(inputs, settings, dest) {
  cells <- readRDS(file.path(inputs[1],"cells.rds"))
  summary <- readRDS(file.path(inputs[1],"summary.rds"))
  predictions <- readRDS(file.path(inputs[2],"calls.rds"))
  calls <- predictions$calls
  summary$warnings <- I(unique(c(summary$warnings,predictions$warnings)))
  stopifnot(identical(summary$sample,predictions$info$sample),
            all(c("cell_id","doublet_score","doublet_class") %in% names(calls)),
            !anyDuplicated(calls$cell_id),
            setequal(calls$cell_id,cells$cell_id[cells$nCount_RNA>0]),
            all(is.finite(calls$doublet_score)),
            all(calls$doublet_class %in% c("singlet","doublet")))
  idx <- match(cells$cell_id,calls$cell_id)
  cells$doublet_score <- calls$doublet_score[idx]
  cells$doublet_class <- calls$doublet_class[idx]
  hit <- cells$doublet_class %in% "doublet"
  exclude <- hit & settings$action=="remove"
  summary$doublets <- c(predictions$info,settings,list(scored=nrow(calls),predicted=sum(hit),
                        additional_removed=sum(exclude & cells$qc_pass)))
  if (settings$action=="remove") {
    cells$qc_reason[exclude] <- ifelse(cells$qc_pass[exclude],"doublet",
                                       paste0(cells$qc_reason[exclude],",doublet"))
    cells$qc_pass[exclude] <- FALSE
    summary$failures$doublet <- sum(hit)
    summary$retained <- sum(cells$qc_pass)
    summary$removed <- sum(!cells$qc_pass)
    for (field in names(summary$medians))
      summary$medians[[field]][2] <- median(cells[[field]][cells$qc_pass],na.rm=TRUE)
    summary$warnings <- I(unique(c(summary$warnings,
      if (mean(!cells$qc_pass)>0.30) "More than 30% of input cells were removed.",
      if (!any(cells$qc_pass)) "No usable cells. Review filtering before downstream analysis.")))
  }
  out <- gzfile(file.path(dest,"cells.tsv.gz"),"wt")
  on.exit(close(out))
  write.table(cells,out,sep="\t",row.names=FALSE,quote=FALSE)
  jsonlite::write_json(summary,file.path(dest,"summary.json"),auto_unbox=TRUE,na="null",digits=NA,pretty=TRUE)
  saveRDS(cells,file.path(dest,"cells.rds"))
  saveRDS(summary,file.path(dest,"summary.rds"))
}
