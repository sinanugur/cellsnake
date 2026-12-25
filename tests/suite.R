# Offline regression suite. Run from the extracted archive in the locked environment.
args <- commandArgs(TRUE)
if (length(args)!=1L || !args %in% c("core","doublets"))
  stop("Usage: Rscript --vanilla tests/suite.R core|doublets")
root <- tempfile("cellsnake tests ")
stopifnot(dir.create(root))
test <- function(script,...) {
  argv <- c("--vanilla",file.path("tests",paste0(script,".R")),...)
  cat("\nRunning",paste(argv,collapse=" "),"\n")
  status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(argv))
  if (status!=0L) stop("Failure in ",script," (exit ",status,")")
}
project <- function(name) file.path(root,name)
if (args=="core") {
  for (name in c("release","unit","resolution","annotation","validation","composition","suggestions","lifecycle")) test(name)
  for (mode in c("qc","formats","joint","rerun","multisample","wilcox","auto"))
    test("integration",mode,project(if (mode %in% c("rerun","wilcox","auto")) "joint" else mode))
  test("labels_cli",project("joint"))
  test("lifecycle_cli","prepare",project("life"),project("multisample"))
  for (mode in c("deliver","recover","stale")) test("lifecycle_cli",mode,project("life"))
} else test("integration","doublets",project("doublets"))
cat("\ncellsnake",args,"suite passed\n")
