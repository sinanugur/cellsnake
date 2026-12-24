# Fetch four public 10x Genomics PBMC captures. See docs/v2/benchmarks.md for attribution.
args <- commandArgs(TRUE)
if (length(args)!=1L) stop("Usage: Rscript --vanilla tools/pbmc22k.R OUTPUT_DIRECTORY")
dir.create(args[1],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[1],mustWork=TRUE)
sums <- c(
  D1="6c46fc939ed9d39d8cc228c29f2e6e6b0af0771a1a2c2bf1abc71e6788b122d5",
  D2="dbeb85c62cc14389c31bc7713fde032c78c6c3882f4a157caccdee8130ba1f28",
  D3="c3f45154a23810da224d884954efc229e5b26c5d88bdb6943a9d099a400ffd10",
  D4="ed8ec6a78506cf59dad57b17fad57008fd41faa70a1b37d39de853017690889f")
samples <- data.frame(sample=names(sums),path=paste0(names(sums),".h5"),donor=names(sums))
sheet <- file.path(out,"samples.csv")
if (file.exists(sheet) && !identical(read.csv(sheet,colClasses="character"),samples))
  stop("Choose a directory without a different samples.csv")
options(timeout=max(600,getOption("timeout")))
fetch <- function(i) {
  dest <- file.path(out,samples$path[i])
  existing <- file.exists(dest)
  if (existing) path <- dest else {
    path <- tempfile("matrix-",out)
    on.exit(unlink(path))
    id <- sprintf("5k_Human_Donor%d_PBMC_3p_gem-x",i)
    key <- paste(id,id,sep="_")
    url <- paste0("https://cf.10xgenomics.com/samples/cell-exp/9.0.0/",key,"/",
                  key,"_count_sample_filtered_feature_bc_matrix.h5")
    if (download.file(url,path,mode="wb")!=0L) stop("Download failed for ",id)
  }
  if (!identical(digest::digest(file=path,algo="sha256"),sums[[i]]))
    stop("SHA-256 mismatch for ",dest,". Check the source before replacing any files.")
  if (!existing && (file.exists(dest) || !file.rename(path,dest))) stop("Cannot install ",dest)
  message("Verified ",dest)
}
for (i in seq_along(sums)) fetch(i)
if (!file.exists(sheet)) write.csv(samples,sheet,row.names=FALSE)
message("Sample sheet at ",sheet)
