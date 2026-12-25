# Exercise the actual parser and its R boundary without starting the workflow.
parse_cli <- function(argv) {
  code <- paste("import json, sys; from cellsnake.command_line import parse_args;",
                "print(json.dumps(parse_args(sys.argv[1:])))")
  output <- suppressWarnings(system2("python3",shQuote(c("-c",code,argv)),stdout=TRUE,stderr=TRUE))
  if (!is.null(attr(output,"status"))) stop(paste(output,collapse="\n"))
  normalize_options(jsonlite::fromJSON(output))
}
