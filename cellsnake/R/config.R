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
limits <- c("min_features", "min_counts", "max_features", "max_counts", "max_mito")
defaults <- yaml::read_yaml(file.path(home, "defaults.yaml"), eval.expr = FALSE)

help <- function(command = NULL) {
  if (identical(command,"example")) return(cat(
"cellsnake example [demo|pbmc] [-o DIR]

  demo   Create two synthetic samples offline in demo-input/ (default)
  pbmc   Download and verify four PBMC samples in pbmc-input/ (102 MiB)
"))
  if (!identical(command, "run")) return(cat(
"CellSnake | Single-cell RNA analysis with Seurat v5

  cellsnake run data/ -o study    Analyze one or more filtered samples
  cellsnake run -o study          Resume with saved inputs and settings
  cellsnake run --help            See all analysis options
  cellsnake example               Create a small offline dataset in demo-input/

Each sample gets its own QC. By default, CellSnake clusters cells together.
Open study/results/index.html for the report and study/results/default/seurat.rds
for the Seurat object.

Project commands accept -o PROJECT (default: current directory)
  init [INPUT] [--full]          Prepare a project without running it
  list | status [--verify]       Show analyses or check results
  history [--name NAME]          Show past runs
  config [--name NAME | --diff A B]
  export | report | plot --genes GENE1,GENE2 [--format pdf|png|svg]
  cache info | cache clean [--dry-run]

  cellsnake doctor [--verbose]   Check the installation
  cellsnake --version            Show the installed version
"))
  cat(
"cellsnake run [INPUT] [-o PROJECT] [-c YAML] [-j CORES] [OPTIONS]

  cellsnake run data/ -o study
  cellsnake run -o study --name integrated --integrate rpca
  cellsnake run -o study --name default --resolution 1.2

Omit INPUT to reuse the project's saved inputs. Use a new name to keep the
original results. A new analysis copies the active settings unless you use --from.

INPUT    Sample sheet, cell-called 10x directory, Matrix Market, HDF5 or Seurat RDS
Project  --name NAME [--from NAME] | --all-analyses | --analyses NAME,NAME
QC       --qc auto|fixed|none --nmads N --max-mito PERCENT --species human|mouse|custom
         --min-features N --max-features N --min-counts N --max-counts N
         --doublets none|scdblfinder --doublet-action flag|remove --doublet-rate auto|FRACTION
Analysis --joint | --independent    --integrate none|rpca|cca   --batch COLUMN
         --nfeatures N --npcs N --dims N --seed N --markers fast|wilcox|none
Clusters --resolution R    --resolutions R1,R2,... (or none to clear)
Run      --until qc    --profile local|slurm|DIRECTORY --jobs N --cores N
         --dry-run --verify --verbose --no-export --no-report --rds-compression gzip|none
         --format pdf|png|svg
")
}

parse_cli <- function(argv) {
  if (!length(argv) || any(argv %in% c("-h","--help")))
    return(list(command = "help", topic = if (length(argv)) argv[1]))
  cmd <- argv[1]
  if (!cmd %in% c("--version","version","doctor","example","init","run","list","config","history","status","export","report","plot","cache"))
    fail("Unknown command: ", cmd, ". Try cellsnake --help.")
  flags <- c("independent","joint","all-analyses","full","no-export","no-report","verify","dry-run","verbose")
  values <- c("rds-compression","profile","jobs","genes","integrate","batch","resolutions","outdir","config","cores","name","from","analyses","until","species","format",
              "doublets","doublet-action","doublet-rate","qc","nmads", gsub("_", "-", limits),"nfeatures","npcs","dims","resolution","seed","markers")
  short <- c("-o"="--outdir","-c"="--config","-n"="--name","-j"="--cores")
  opt <- list(command = cmd)
  argv <- argv[-1]
  if (cmd=="cache") {
    if (!length(argv) || !argv[1] %in% c("info","clean")) fail("Choose cache info or cache clean")
    opt$action <- argv[1]
    argv <- argv[-1]
  }
  while (length(argv)) {
    arg <- argv[1]
    argv <- argv[-1]
    if (arg %in% names(short)) arg <- short[[arg]]
    if (!startsWith(arg, "-")) {
      if (!is.null(opt$input)) fail("Expected just one input")
      opt$input <- arg
      next
    }
    key <- sub("^--", "", arg)
    if (key=="diff" && length(argv)>=2L) {
      opt$diff <- argv[1:2]
      argv <- argv[-c(1,2)]
    } else if (key %in% flags) opt[[key]] <- TRUE
    else if (key %in% values && length(argv) && !startsWith(argv[1], "--")) {
      opt[[key]] <- argv[1]
      argv <- argv[-1]
    } else fail("Unknown option or missing value: ", arg, ". Try cellsnake ",cmd," --help.")
  }
  if (cmd=="run" && any(c("genes","diff") %in% names(opt))) fail("Unsupported run option")
  if (cmd != "run") {
    targets <- c("name","analyses","all-analyses","dry-run","verify")
    allowed <- switch(cmd, doctor="verbose", example="input", init=c("input","config","full"), config=c("name","diff"),
                      history="name",status="verify",cache=c("action","dry-run"),
                      export=,report=targets,plot=c(targets,"genes","format"),NULL)
    if (!is.null(opt$diff) && !is.null(opt$name)) fail("Choose --name or --diff")
    if (cmd=="plot") {
      if (is.null(opt$genes) || grepl(",[[:space:]]*$",opt$genes)) fail("Supply --genes GENE1,GENE2")
      opt$genes <- unique(trimws(strsplit(opt$genes,",",fixed=TRUE)[[1]]))
      if (any(!nzchar(opt$genes))) fail("Missing gene name")
      if (!is.null(opt$format)) checked("output","format",opt$format)
    }
    extra <- setdiff(names(opt), c("command","outdir",allowed))
    if (length(extra)) fail("Unsupported option for ", cmd, ": ", extra[1])
  }
  if (!is.null(opt$until) && opt$until != "qc") fail("Only --until qc is supported")
  if (sum(c("name","analyses","all-analyses") %in% names(opt)) > 1) fail("Select analyses once")
  if (!is.null(opt$full) && cmd != "init") fail("--full belongs to init")
  if (isTRUE(opt$joint) && isTRUE(opt$independent)) fail("Choose --joint or --independent")
  if (isTRUE(opt$independent)) opt$mode <- "independent"
  if (isTRUE(opt$joint)) opt$mode <- "joint"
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
                markers.method = c("fast","none","wilcox"), output.format = c("pdf","png","svg"),
                output.rds_compression = c("gzip","none"),
                analysis.mode = c("joint","independent"), integration.method = c("none","rpca","cca"),
                doublets.method = c("none","scdblfinder"), doublets.action = c("flag","remove"))

checked <- function(section, key, value) {
  field <- paste(section, key, sep = ".")
  if (!key %in% names(defaults[[section]])) fail("Unknown setting ", field)
  ref <- defaults[[section]][[key]]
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

overlay <- function(base, patch, shared = FALSE) {
  if (!is.list(patch) || (length(patch) && is.null(names(patch)))) fail("Expected a YAML mapping")
  for (section in names(patch)) {
    if (section %in% (if (shared) c("version","analyses") else "extends")) next
    if (!section %in% names(defaults) || section == "version" || (!shared && section == "project"))
      fail("Unexpected configuration section: ", section)
    fields <- patch[[section]]
    if (!is.list(fields) || (length(fields) && is.null(names(fields)))) fail("Expected mapping for ", section)
    for (key in names(fields))
      base[[section]][key] <- list(checked(section, key, fields[[key]]))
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
