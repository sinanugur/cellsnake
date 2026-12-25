# YAML validation, inheritance and CLI arguments.
fail <- function(...) stop(..., call. = FALSE)
fallback <- function(x, default) if (is.null(x)) default else x
mapping <- function() setNames(list(), character())
scalar <- function(x) length(x) == 1L && is.atomic(x) && !is.na(x)
label <- function(x) {
  if (!scalar(x) || !is.character(x) || !grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", x))
    fail("Invalid sample or analysis name: ",x,
         ". Start with a letter or digit. Use letters, digits, dots, underscores or hyphens.")
  x
}
source(file.path(home,"R/references.R"))
source(file.path(home,"R/validation.R"))
limits <- c("min_features", "min_counts", "max_features", "max_counts", "max_mito")
defaults <- yaml::read_yaml(file.path(home, "defaults.yaml"), eval.expr = FALSE)

# Convert the explicit CLI overrides into the same types used by YAML.
normalize_options <- function(opt) {
  cmd <- opt$command
  if (!is.null(opt$labels)) opt$labels <- normalizePath(opt$labels,mustWork=TRUE)
  panel <- opt[["marker-panel"]]
  if (!is.null(panel) && panel!="auto") {
    opt[["marker-panel"]] <- read_panel(panel)
    if (is.null(opt$annotation) && is.null(opt$reference)) opt$annotation <- "markers"
  }
  if (cmd=="plot") {
    if (grepl(",[[:space:]]*$",opt$genes)) fail("Supply --genes GENE1,GENE2")
    opt$genes <- unique(trimws(strsplit(opt$genes,",",fixed=TRUE)[[1]]))
    if (!length(opt$genes) || any(!nzchar(opt$genes))) fail("Missing gene name")
  }
  if (!is.null(opt$resolutions)) {
    text <- opt$resolutions
    if (!nzchar(trimws(text)) || grepl(",[[:space:]]*$",text)) fail("Missing resolution")
    opt$resolutions <- if (text == "none") list() else
      suppressWarnings(as.numeric(strsplit(text,",",fixed=TRUE)[[1]]))
  }
  if (!is.null(opt$jobs)) opt$jobs <- number(opt$jobs,"jobs")
  if (cmd=="run") {
    opt$profile <- fallback(opt$profile,"local")
    if (!is.null(opt$cores) || opt$profile=="local")
      opt$cores <- number(fallback(opt$cores,"1"),"cores")
  }
  opt
}

number <- function(x, key, lower = 1, upper = .Machine$integer.max, integer = TRUE) {
  n <- suppressWarnings(as.numeric(x))
  if (is.logical(x) || !scalar(n) || !is.finite(n) || n < lower || n > upper ||
      (integer && n != floor(n))) fail("Invalid ", key, ": ", x)
  if (integer) as.integer(n) else n
}

threshold <- function(value, key) {
  if (is.null(value) || identical(value, "null")) return(NULL)
  if (identical(value, "auto") && key %in% c("min_counts","min_features","max_mito")) return(value)
  if (key == "max_mito") number(value, key, 0, 100, FALSE) else number(value, key, 0)
}

check_qc <- function(qc) {
  if (qc$mode == "fixed" && !any(vapply(qc[limits], is.numeric, logical(1))))
    fail("Fixed QC requires at least one numeric threshold")
  for (field in c("counts","features")) {
    lo <- qc[[paste0("min_", field)]]
    hi <- qc[[paste0("max_", field)]]
    if (is.numeric(lo) && is.numeric(hi) && lo > hi) fail("Minimum exceeds maximum for ", field)
  }
}

choices <- list(project.species = c("human","mouse","custom"), qc.mode = c("auto","fixed","none"),
                annotation.method = c("auto","singler","markers","none"), annotation.tissue = c("general","pbmc"),
                annotation.reference = c("auto",names(references),names(reference_aliases)),
                markers.method = c("fast","none","wilcox"), output.format = c("pdf","png","svg"),
                output.rds_compression = c("gzip","none"),
                analysis.mode = c("joint","independent"), integration.method = c("none","rpca","cca"),
                doublets.method = c("none","scdblfinder"), doublets.action = c("flag","remove"))

checked <- function(section, key, value) {
  field <- paste(section, key, sep = ".")
  if (!key %in% names(defaults[[section]])) fail("Unknown setting ", field)
  ref <- defaults[[section]][[key]]
  if (field == "annotation.marker_panel") return(check_panel(value))
  if (field == "clustering.resolution" && identical(value,"auto")) return(value)
  if (section == "qc" && key %in% limits) return(threshold(value, key))
  if (is.null(ref) && is.null(value)) return(NULL)
  if (field == "clustering.resolutions") {
    if (is.list(value) && !length(value)) return(list())
    if (is.list(value) && is.null(names(value)) && all(vapply(value,is.numeric,logical(1))))
      value <- unlist(value)
    if (!is.numeric(value) || !length(value) || any(!is.finite(value) | value <= 0))
      fail("Invalid ", field)
    return(sort(unique(as.numeric(value))))
  }
  if (!scalar(value)) fail("Invalid ", field)
  if (is.numeric(ref)) {
    if (field %in% c("umap.min_dist","markers.min_pct")) return(number(value,field,0,1,FALSE))
    if (field == "markers.logfc_threshold") return(number(value,field,0,Inf,FALSE))
    if (field %in% c("clustering.resolution","qc.nmads","normalization.scale_factor"))
      return(number(value,field,.Machine$double.eps,Inf,FALSE))
    return(number(value,field, as.integer(field != "analysis.seed")))
  }
  if (field == "doublets.expected_rate" && !identical(value, "auto"))
    return(number(value,field,.Machine$double.eps,1-.Machine$double.eps,FALSE))
  if (field %in% names(choices)) ok <- value %in% choices[[field]]
  else if (is.logical(ref)) ok <- is.logical(value)
  else if (is.null(ref) || field %in% c("project.samples","integration.batch"))
    ok <- is.character(value) && nzchar(value)
  else ok <- identical(ref, value)
  if (!ok) fail("Invalid ", field, ": ", value)
  value
}

auto_options <- function(base, patch) {
  if (!is.list(patch) || (length(patch) && is.null(names(patch))))
    fail("Expected mapping for clustering.auto")
  for (key in names(patch)) {
    field <- paste0("clustering.auto.",key)
    x <- patch[[key]]
    if (!scalar(x)) fail("Invalid ",field)
    base[[key]] <- switch(key,
      method = if (identical(x,"jaccard")) x else fail("Invalid ",field),
      fraction = number(x,field,.Machine$double.eps,1-.Machine$double.eps,FALSE),
      repetitions = number(x,field,2,1000),
      tolerance = number(x,field,0,1,FALSE),
      adaptive = if (is.logical(x)) x else fail("Invalid ",field),
      fail("Unknown setting ",field))
  }
  base
}

overlay <- function(base, patch, shared = FALSE) {
  if (!is.list(patch) || (length(patch) && is.null(names(patch)))) fail("Expected a YAML mapping")
  for (section in names(patch)) {
    if (section %in% (if (shared) c("version","analyses") else "extends")) next
    if (!section %in% names(defaults) || section == "version" || (!shared && section == "project"))
      fail("Unexpected configuration section: ", section)
    fields <- patch[[section]]
    if (!is.list(fields) || (length(fields) && is.null(names(fields)))) fail("Expected mapping for ", section)
    for (key in names(fields)) {
      if (section=="clustering" && key=="auto")
        base$clustering$auto <- auto_options(base$clustering$auto,fields$auto)
      else base[[section]][key] <- list(checked(section, key, fields[[key]]))
    }
  }
  base
}

resolve <- function(doc) {
  if (!identical(doc$version, 2L) || !length(names(doc$analyses))) fail("Expected version 2 and named analyses")
  shared <- overlay(overlay(defaults, defaults, TRUE), doc, TRUE)
  visit <- function(name, chain = character()) {
    label(name)
    if (name %in% c("qc","index.html","comparison.tsv","agreement.tsv")) fail("Reserved analysis name: ",name)
    if (name %in% chain || !name %in% names(doc$analyses)) fail("Missing or cyclic analysis: ", name)
    spec <- doc$analyses[[name]]
    if (!is.list(spec)) fail("Expected a mapping for ", name)
    parent <- if (is.null(spec$extends)) shared else visit(spec$extends, c(chain, name))
    cfg <- overlay(parent, spec)
    check_qc(cfg$qc)
    if (cfg$annotation$method=="markers" && cfg$project$species=="custom" &&
        identical(cfg$annotation$marker_panel,"auto")) fail("Custom species need --marker-panel for marker annotation.")
    if (cfg$reduction$dims > cfg$reduction$npcs) fail("dims cannot exceed npcs")
    if (cfg$analysis$mode == "independent" && cfg$integration$method != "none")
      fail("Independent mode cannot use integration")
    cfg
  }
  setNames(lapply(names(doc$analyses), visit), names(doc$analyses))
}

select_analyses <- function(doc, opt, active) {
  all <- resolve(doc)
  if (!active %in% names(all)) active <- ""
  paths <- c("rds-compression"="output.rds_compression",mode="analysis.mode",integrate="integration.method",batch="integration.batch",
             doublets="doublets.method","doublet-action"="doublets.action","doublet-rate"="doublets.expected_rate",
             resolutions="clustering.resolutions",qc="qc.mode", nmads="qc.nmads", nfeatures="normalization.nfeatures",
             annotation="annotation.method","marker-panel"="annotation.marker_panel",
             reference="annotation.reference",tissue="annotation.tissue",
             seed="analysis.seed", npcs="reduction.npcs", dims="reduction.dims",
             resolution="clustering.resolution", markers="markers.method", format="output.format",
             setNames(paste0("qc.", limits), gsub("_","-",limits)))
  overrides <- intersect(names(paths), names(opt))
  if (isTRUE(opt[["all-analyses"]]) || !is.null(opt$analyses)) {
    if (length(overrides) || !is.null(opt$from) || !is.null(opt$species))
      fail("Analytical overrides require a single analysis")
    selected <- if (is.null(opt$analyses)) names(all) else unique(strsplit(opt$analyses,",",fixed=TRUE)[[1]])
    if (!length(selected) || !all(selected %in% names(all))) fail("Unknown analysis selection")
  } else {
    selected <- opt$name
    if (is.null(selected)) selected <- if (nzchar(active)) active else if ("default" %in% names(all))
      "default" else if (length(all) == 1L) names(all) else fail("Select --name or --all-analyses")
    label(selected)
    if (!selected %in% names(all) && opt$command!="run") fail("Unknown analysis: ",selected)
    if (!is.null(opt$from) && (is.null(opt$name) || selected %in% names(all) || !opt$from %in% names(all)))
      fail("--from requires an existing parent and a new --name")
    if (!selected %in% names(all)) {
      parent <- fallback(opt$from, active)
      doc$analyses[[selected]] <- if (nzchar(parent))
        all[[parent]][setdiff(names(defaults),c("version","project"))] else mapping()
    }
    if ("marker-panel" %in% overrides && identical(opt$annotation,"none"))
      fail("Cannot select a panel while disabling annotation.")
    if (identical(opt$annotation,"markers") && !is.null(opt$reference))
      fail("Marker-only annotation does not use a reference.")
    if (any(c("reference","tissue") %in% overrides)) {
      if (identical(opt$annotation,"none")) fail("Cannot select a reference while disabling annotation.")
      if (is.null(opt$annotation)) doc$analyses[[selected]]$annotation$method <- "auto"
      if (!is.null(opt$tissue) && is.null(opt$reference)) doc$analyses[[selected]]$annotation$reference <- "auto"
    }
    for (option in overrides) {
      parts <- strsplit(paths[[option]], ".", fixed = TRUE)[[1]]
      doc$analyses[[selected]][[parts[1]]][parts[2]] <- list(checked(parts[1],parts[2],opt[[option]]))
    }
    if (any(c("doublet-action","doublet-rate") %in% overrides) &&
        resolve(doc)[[selected]]$doublets$method=="none")
      fail("Enable --doublets scdblfinder before setting its action or rate")
    active <- selected
  }
  list(doc = doc, configs = resolve(doc)[selected], active = active)
}
