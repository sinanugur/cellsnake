# Linux source distribution and installation. No package manager runs here.
args <- commandArgs(TRUE)
if (length(args)!=2L || !args[1] %in% c("pack","install"))
  stop("Usage: Rscript --vanilla tools/release.R pack OUTPUT_DIR | install PREFIX")
version <- readLines("cellsnake/VERSION",n=1L)
stopifnot(grepl("^2[.]0[.][0-9]+(rc[0-9]+)?$",version))
name <- paste0("cellsnake-",version)
dest <- path.expand(args[2])
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
dest <- normalizePath(dest,mustWork=TRUE)
runtime <- c("bin/cellsnake","cellsnake/VERSION","cellsnake/defaults.yaml","cellsnake/profiles",
             "cellsnake/workflow","cellsnake/R","LICENSE")
copy_tree <- function(files,target) {
  for (from in files) {
    to <- file.path(target,dirname(from))
    dir.create(to,recursive=TRUE,showWarnings=FALSE)
    if (!file.copy(from,to,recursive=dir.exists(from),copy.mode=TRUE)) stop("Cannot copy ",from)
  }
  # Shared filesystems can mark every new file executable. Normalize the copy.
  paths <- list.files(target,recursive=TRUE,all.files=TRUE,full.names=TRUE)
  if (!all(Sys.chmod(paths,"0644")) ||
      !all(Sys.chmod(file.path(target,intersect(files,c("bin/cellsnake","install"))),"0755")))
    stop("Could not set distribution permissions")
}
if (args[1]=="install") {
  path <- file.path(dest,"share",name)
  link <- file.path(dest,"bin/cellsnake")
  if (file.exists(path) || isTRUE(nzchar(Sys.readlink(path),keepNA=TRUE)) ||
      file.exists(link) || isTRUE(nzchar(Sys.readlink(link),keepNA=TRUE)))
    stop("Destination already exists. Use a fresh prefix.")
  dir.create(dirname(link),showWarnings=FALSE)
  copy_tree(runtime,path)
  # A relative link also works after a package manager relocates the prefix.
  stopifnot(file.symlink(file.path("..","share",name,"bin/cellsnake"),link))
  cat("Installed",link,"\n")
} else {
  # Ship the buildable manual, excluding generated sites and previous archives.
  manual <- c(".readthedocs.yaml","docs/conf.py","docs/index.rst","docs/requirements.txt",
              "docs/Makefile","docs/make.bat","docs/_static","docs/_templates","docs/v2")
  files <- c(runtime,"README.md","CITATION.cff","CHANGELOG.md","install","examples",
             "Dockerfile",".dockerignore","environment.yml","locks","tools","tests",manual)
  stage <- file.path(tempdir(),name)
  copy_tree(files,stage)
  path <- file.path(dest,paste0(name,".tar.gz"))
  # Normalize owners, order and dates so the same inputs produce a stable archive.
  status <- system2("tar",shQuote(c("--sort=name","--mtime=@0","--owner=0","--group=0",
                    "--numeric-owner","--mode=u+rwX,go+rX,go-w","-czf",path,"-C",tempdir(),name)))
  stopifnot(status==0L)
  sha <- digest::digest(file=path,algo="sha256")
  writeLines(paste0(sha,"  ",basename(path)),paste0(path,".sha256"))
  # Build a candidate recipe alongside the archive, outside the source tree.
  # Its source checksum must never be included in the archive it describes.
  repo <- "https://github.com/sinanugur/cellsnake"
  deps <- sub("="," ",unlist(yaml::read_yaml("environment.yml")$dependencies),fixed=TRUE)
  recipe <- list(
    package=list(name="cellsnake",version=version),
    source=list(url=paste0(repo,"/releases/download/v",version,"/",basename(path)),sha256=sha),
    build=list(number=0L,noarch="generic",script='Rscript --vanilla tools/release.R install "$PREFIX"'),
    requirements=list(host=list("r-base"),run=as.list(sub("^r-base 4[.]3$","r-base 4.3.*",deps))),
    test=list(commands=list(paste0("cellsnake --version | grep -Fx ",shQuote(version)),"cellsnake doctor")),
    about=list(home=repo,license="MIT",license_file="LICENSE",
               summary="Single-cell RNA analysis with Seurat v5 and Snakemake"))
  dir.create(file.path(dest,"bioconda"),showWarnings=FALSE)
  yaml::write_yaml(recipe,file.path(dest,"bioconda","meta.yaml"))
  cat(path,sha,"\n")
}
