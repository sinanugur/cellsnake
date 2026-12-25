# Pin the three celldex HDF5 objects for each logcounts / label.main reference.
# The original files remain portable between machines and R versions.
reference_files <- c(genes="row_data/basic_columns.h5",labels="column_data/basic_columns.h5",
                     expression="assays/0/array.h5")
celldex <- function(species, asset, version, genes, labels, expression) {
  list(species=species,asset=asset,version=version,
       sha256=c(genes=genes,labels=labels,expression=expression))
}
references <- list(
  hpca=celldex("human","hpca","2024-02-26",
    "c0e942cc94e170f326a917c4fe8e06e28785778219df49dbcb44629d8c79b0d1",
    "338ec1fa3394e07359d82cb894b2fb7623ccfea3b40080f6d4e06ca167e17b20",
    "699c86f1243905762d0de8f8dbb08e2253b1c48e453cb230ea96966ced2e05e0"),
  blueprint=celldex("human","blueprint_encode","2024-02-26",
    "4eaecb6fe27963c25e7be1f059b9533fdda9c867ccc8e8a56ff668653aaebbee",
    "2b60e81f482269f2b05796c1afd625e5da43632c885c8e81ea31536a2a89043e",
    "474c2232abb36bb0a48ef93fb0ca686cdd1631a8ac39828f0b79669eb7847208"),
  monaco=celldex("human","monaco_immune","2024-02-26",
    "54e49fa66896ed1e84525eae2712277b0b3d3f50455450329d5766a73760a607",
    "87121649770b8180ed8f8726ed9b5e3c2430817ed9b775ef250721cc68225125",
    "33cbaf494af3867f53b4558a4f605a35c6978a4c5b33e502ab645c0a6c593c6e"),
  mouse_rnaseq=celldex("mouse","mouse_rnaseq","2024-02-26",
    "3907d891860859bf6c893c7585976058024fd6a37a98d81031d32a26c824e3bd",
    "fc7cccfb890594e295f2ed03935784267e4c748900e4d4688b0ab43c396891db",
    "a8ddea536decb2859de608f72b3c25de7b5581f668b8e3e3db3fa178e48ad045"),
  immgen=celldex("mouse","immgen","2024-02-26",
    "a336435fefd67bb4475c94679437d798d482d4c15e890df64b651f7246b9db08",
    "24511637ed0d63447f0c283e4b5ce9163ae6e232839c18ff1a05509c50fc09ec",
    "a183cb3e26f5096d75a35354485eba7c14bdb8e9f18c7a66141125fc435af842")
)

reference_aliases <- c(human="hpca",mouse="mouse_rnaseq",monaco_immune="monaco",blueprint_encode="blueprint")
reference_id <- function(id) {
  if (id %in% names(reference_aliases)) id <- reference_aliases[[id]]
  if (!id %in% names(references)) fail("Unknown reference ",id,". Try cellsnake refs list.")
  id
}

# Resolve before entering the project. The path is deliberately outside the job key.
reference_root <- path.expand(Sys.getenv("CELLSNAKE_REF_CACHE",
  file.path(tools::R_user_dir("cellsnake","cache"),"references")))
if (!startsWith(reference_root,"/")) reference_root <- file.path(getwd(),reference_root)
offline_mode <- function() tolower(Sys.getenv("CELLSNAKE_OFFLINE")) %in% c("1","true","yes")
reference_paths <- function(spec) {
  setNames(file.path(reference_root,spec$asset,spec$version,paste0(names(spec$sha256),".h5")),
           names(spec$sha256))
}

reference_status <- function(spec, verify=FALSE) {
  paths <- reference_paths(spec)
  if (!all(file.exists(paths))) return("missing")
  if (any(is.na(file.size(paths)) | file.size(paths)==0)) return("invalid")
  if (!verify) return("cached")
  if (all(vapply(paths,function(p) identify(p)$sha,"")==spec$sha256)) "verified" else "invalid"
}

fetch_reference <- function(id, offline=offline_mode()) {
  spec <- references[[id]]
  paths <- reference_paths(spec)
  if (reference_status(spec,TRUE)=="verified") return(invisible(paths))
  hint <- paste0("Run cellsnake refs download ",id," with network access or use --no-annotation.")
  if (offline) fail("Offline reference ",id," is missing or invalid in ",reference_root,". ",hint)
  dir.create(dirname(paths[1]),recursive=TRUE,showWarnings=FALSE)
  lock <- filelock::lock(file.path(dirname(paths[1]),"download.lock"),timeout=300000)
  if (is.null(lock)) fail("Timed out waiting for reference ",id)
  on.exit(filelock::unlock(lock))
  old <- options(timeout=max(300,getOption("timeout")))
  on.exit(options(old),add=TRUE)
  for (part in names(paths)) {
    path <- paths[[part]]
    expected <- spec$sha256[[part]]
    if (file.exists(path) && identify(path)$sha==expected) next
    key <- paste("celldex",spec$asset,spec$version,reference_files[[part]],sep="/")
    url <- paste0("https://gypsum.artifactdb.com/file/",URLencode(key,reserved=TRUE))
    message("Downloading celldex ",spec$asset," ",spec$version," · ",part)
    write_atomic(path,function(tmp) {
      status <- tryCatch(download.file(url,tmp,mode="wb",quiet=TRUE,method="libcurl"),
                         error=function(e) fail(conditionMessage(e),". ",hint))
      if (status!=0L || identify(tmp)$sha!=expected) fail("Invalid download for ",key,". ",hint)
    })
  }
  invisible(paths)
}

reference_command <- function(opt) {
  ids <- if (is.null(opt$reference)) names(references) else reference_id(opt$reference)
  if (opt$action=="path") {
    cat(if (is.null(opt$reference)) reference_root else dirname(reference_paths(references[[ids]])[1]),"\n",sep="")
    return(invisible(NULL))
  }
  cat("Reference cache ·",reference_root,"\n")
  if (opt$action=="download") {
    if (is.null(opt$reference)) fail("Choose a reference, e.g. cellsnake refs download human")
    fetch_reference(ids)
  }
  status <- vapply(references[ids],reference_status,"",verify=opt$action!="list")
  cat("reference\tspecies\tversion\tstatus\n")
  for (id in ids) cat(paste(id,references[[id]]$species,references[[id]]$version,status[[id]],sep="\t"),"\n",sep="")
  if (opt$action=="verify" && any(status!="verified"))
    fail("Missing or damaged reference. Run cellsnake refs download ",ids[which(status!="verified")[1]])
}

doctor_references <- function(runtime,verbose) {
  cat("SingleR",runtime["SingleR"],"· cluster annotation\n")
  if (runtime["SingleR"]=="missing") cat("  Install bioconductor-singler to enable automatic annotation.\n")
  if (verbose) reference_command(list(action="list"))
  else {
    cat("Reference cache ·",reference_root,"\n")
    for (species in c("human","mouse")) {
      id <- reference_id(species)
      state <- reference_status(references[[id]])
      cat(" ",species," · ",id," ",state,
          if (state!="cached") paste0(" · cellsnake refs download ",species),"\n",sep="")
    }
  }
  cat("Check other references with cellsnake refs list or cellsnake refs verify NAME.\n")
}

# Skip tiny Matrix Market panels (including the offline demo) without downloading.
# A bounded prefix of feature IDs per sample suffices to rule out enough overlap.
min_shared_genes <- 200L
small_panel <- function(rows) {
  ids <- character()
  for (row in rows) {
    if (row$kind!="mtx") return(FALSE)
    lines <- readLines(row$files[2],n=min_shared_genes,warn=FALSE)
    ids <- union(ids,sub("\t.*","",lines))
    if (length(ids)>=min_shared_genes) return(FALSE)
  }
  TRUE
}

annotation_spec <- function(cfg, runtime, rows) {
  a <- cfg$annotation
  if (a$method %in% c("none","markers")) return(NULL)
  strict <- a$method=="singler" || a$reference!="auto" || a$tissue!="general"
  species <- cfg$project$species
  skip <- function(reason) {
    if (strict) fail(reason," Use --no-annotation to skip.")
    list(skip=reason)
  }
  if (species=="custom") return(skip("No built-in reference for custom species."))
  id <- if (a$reference!="auto") reference_id(a$reference) else if (a$tissue=="pbmc")
    switch(species,human="monaco",mouse="immgen") else reference_id(species)
  spec <- references[[id]]
  if (spec$species!=species) fail("Reference ",id," is for ",spec$species,". Check --species.")
  if (runtime["SingleR"]=="missing") return(skip("Install bioconductor-singler for cluster annotation."))
  if (!strict && small_panel(rows)) return(list(skip="Too few RNA features for automatic annotation."))
  c(list(id=id,min_shared=min_shared_genes),spec)
}
