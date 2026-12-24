args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "",grep("^--file=",commandArgs(),value=TRUE)[1])
scripts <- dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE),mustWork=TRUE))
source(file.path(scripts,"../../R/cache.R"))
job <- readRDS(args[1])$jobs[[args[2]]]
stopifnot(identical(job$dest,args[3]))
source(file.path(scripts,paste0(job$script,".R")))
dest <- job$dest
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
get(job$stage,mode="function")(job$inputs,job$settings,dest)
files <- list.files(dest)
stopifnot(length(files)>0)
receipt <- setNames(lapply(file.path(dest,files),identify),files)
write_atomic(file.path(dest,"complete.rds"),function(tmp) saveRDS(receipt,tmp))
