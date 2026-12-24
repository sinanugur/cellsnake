# Aggregate isolated repetitions. Paths and sample metadata are excluded.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
files <- list.files(args[1],pattern="[.]csv$",full.names=TRUE,recursive=TRUE)
files <- files[grepl("^[0-9]+$",basename(dirname(files)))]
rows <- do.call(rbind,lapply(files,read.csv))
stopifnot(!anyDuplicated(rows[c("scenario","replicate")]))
write.csv(rows,args[2],row.names=FALSE)
separate <- subset(rows,scenario %in% paste0("separate",1:3))
if (nrow(separate)) {
  stopifnot(all(table(separate$replicate)==3L))
  summed <- do.call(rbind,lapply(split(separate,separate$replicate),function(x) {
    out <- x[1,]
    out$scenario <- "separate"
    out$elapsed_s <- sum(x$elapsed_s)
    out$peak_kib <- max(x$peak_kib)
    out$scheduled <- sum(x$scheduled)
    out
  }))
  rows <- rbind(rows,summed)
}
for (scenario in unique(rows$scenario)) {
  r <- rows[rows$scenario==scenario,]
  cat(sprintf("| %s | %d | %.2f | %.2f–%.2f | %.1f | %d |\n",scenario,nrow(r),
              median(r$elapsed_s),min(r$elapsed_s),max(r$elapsed_s),
              median(r$peak_kib)/1024,median(r$scheduled)))
}
