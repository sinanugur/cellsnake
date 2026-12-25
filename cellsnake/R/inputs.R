# Samples and feature matrices. Metadata columns, including numeric-looking IDs, stay strings.
bundle <- function(path) {
  if (!file.exists(path)) return(NULL)
  if (!dir.exists(path)) {
    if (startsWith(basename(path),"raw_feature_bc_matrix")) fail("Expected cell-called input, got ", path)
    kind <- tolower(tools::file_ext(path))
    if (kind %in% c("rds","h5")) return(list(kind = kind, files = path))
    return(NULL)
  }
  if (basename(path) == "raw_feature_bc_matrix") return(NULL)
  for (base in c(path, file.path(path, "outs"))) {
    h5 <- file.path(base, "filtered_feature_bc_matrix.h5")
    if (file.exists(h5)) return(list(kind = "h5", files = h5))
    for (dir in c(file.path(base,"filtered_feature_bc_matrix"),base)) {
      files <- character()
      for (names in list("matrix.mtx", c("features.tsv","genes.tsv"), "barcodes.tsv")) {
        paths <- file.path(dir,c(names,paste0(names,".gz")))
        found <- paths[file.exists(paths)]
        if (length(found) > 1) fail("Ambiguous matrix files in ",dir)
        files <- c(files,found)
      }
      if (length(files) == 3) return(list(kind = "mtx", files = files))
      if (length(files)) fail("Incomplete Matrix Market bundle in ",dir)
    }
  }
  NULL
}

discover <- function(path) {
  found <- character()
  single <- !is.null(bundle(path))
  candidates <- if (single) path else list.files(path,full.names = TRUE)
  for (p in candidates) {
    if (!single && basename(p) %in% c("results","analyses","analyses_integrated")) next
    if (!is.null(bundle(p))) {
      id <- label(if (dir.exists(p)) basename(p) else tools::file_path_sans_ext(basename(p)))
      if (id %in% names(found)) fail("Duplicate sample ",id)
      found[id] <- normalizePath(p)
    } else if (any(file.exists(file.path(c(p,file.path(p,"outs")),"raw_feature_bc_matrix"))))
      fail("Raw droplets found. Supply cell-called matrices for ",p)
  }
  if (!length(found)) fail("No supported cell-called RNA inputs in ",path)
  found
}

absolute <- function(path, base) {
  path <- path.expand(path)
  if (startsWith(path, "/")) path else file.path(base,path)
}

read_samples <- function(sheet, source, verbose=FALSE) {
  if (file.exists(sheet)) {
    tab <- read.csv(sheet, check.names = FALSE, colClasses = "character", na.strings = character(),
                    fill = FALSE, row.names = NULL, fileEncoding = "UTF-8-BOM")
  } else tab <- data.frame(sample = character(), path = character())
  reserved <- c("cell_id","barcode","nCount_RNA","nFeature_RNA","percent.mt","percent.ribo",
                "percent.hb","complexity","qc_pass","qc_reason","seurat_clusters","orig.ident",
                "high_count_outlier","high_feature_outlier","doublet_class","doublet_score",
                "cell_type","cell_type_singler","cell_type_status","cell_type_manual",
                "cell_type_auto","cell_type_marker","marker_status","mixed_cluster")
  qc_columns <- grep("^qc_",names(tab),value=TRUE)
  if (!all(c("sample","path") %in% names(tab)) || anyDuplicated(names(tab)) ||
      any(names(tab) %in% reserved) || !all(qc_columns %in% paste0("qc_",limits)) ||
      any(!nzchar(trimws(names(tab)))) || anyDuplicated(tab$sample) || any(!nzchar(tab$path)))
    fail("Invalid or duplicate samples or reserved column names in ", sheet)
  added <- character()
  if (!is.null(source)) {
    paths <- discover(source)
    for (i in seq_len(nrow(tab))) {
      id <- tab$sample[i]
      if (!id %in% names(paths) || paths[[id]] != normalizePath(absolute(tab$path[i], dirname(sheet)), mustWork=TRUE))
        fail("Missing or changed path for ",id)
    }
    added <- setdiff(names(paths),tab$sample)
    for (id in added) {
      i <- nrow(tab)+1L
      tab[i,] <- ""
      tab$sample[i] <- id
      tab$path[i] <- paths[[id]]
    }
  }
  if (!nrow(tab)) fail("Missing or empty sample sheet: ",sheet,
                       ". Start with cellsnake run data/ -o study.")
  metadata <- tab[setdiff(names(tab), c("path",qc_columns))]
  # Appending discoveries and rereading CSV encode automatic row names differently.
  # Normalize before hashing to keep the first rerun and deferred exports stable.
  rownames(metadata) <- NULL
  if (any(vapply(metadata, function(x) any(grepl("[\t\r\n]",x)), logical(1))))
    fail("Line breaks and tabs are unsupported in metadata")
  rows <- lapply(seq_len(nrow(tab)), function(i) {
    id <- label(tab$sample[i])
    path <- absolute(tab$path[i],dirname(sheet))
    input <- bundle(path)
    if (is.null(input)) fail("Missing or unsupported matrix ", path)
    input$files <- normalizePath(input$files,mustWork=TRUE)
    if (verbose) message(id, if (id %in% added) " (new)" else "", ": ", input$files[1])
    override <- list()
    for (col in qc_columns) {
      field <- substring(col,4)
      if (nzchar(tab[[col]][i])) override[field] <- list(threshold(tab[[col]][i],field))
    }
    c(list(sample = id, overrides = override), input)
  })
  if (anyDuplicated(vapply(rows,function(row) row$files[1],""))) fail("Duplicate matrix path")
  list(rows=rows, table=tab, metadata=metadata, added=added)
}
