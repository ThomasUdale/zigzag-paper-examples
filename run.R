#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
examples <- c("cox", "mixture", "survival", "volatility", "scaling")
usage <- paste(
  "Rscript run.R replay [all|cox|mixture|survival|volatility|scaling] [output-directory]",
  "Rscript run.R fit [all|cox|mixture|survival|volatility|scaling] [output-directory]",
  "Rscript run.R smoke [all|cox|mixture|survival|volatility|scaling] [output-directory]",
  "Set ZIGZAG_STOCK_CSV to the path to 10_dim_daily_return.csv for a fresh volatility fit.",
  sep = "\n"
)
if (!length(args) || args[1L] %in% c("-h", "--help")) {
  cat(usage, "\n")
  quit(save = "no")
}
mode <- args[1L]
example <- if (length(args) >= 2L) args[2L] else "all"
if (length(args) > 3L || !mode %in% c("replay", "fit", "smoke") ||
    !example %in% c("all", examples)) {
  stop(usage, call. = FALSE)
}
output <- if (length(args) == 3L) args[3L] else file.path(root, "results", mode)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
output <- normalizePath(output, mustWork = TRUE)
if (mode != "replay") {
  # Keep independent chains from competing for threaded BLAS workers.
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
}

for (name in if (example == "all") examples else example) {
  directory <- file.path(root, name)
  destination <- file.path(output, name)
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  analysis <- new.env(parent = globalenv())
  sys.source(file.path(root, "R", "common.R"), envir = analysis)
  if (mode != "replay") analysis$prepare_compiler()
  sys.source(file.path(directory, "run.R"), envir = analysis)
  cat(sprintf("%s %s in %s\n", mode, name, destination))
  analysis$run_example(directory, destination, mode)
}
