# Conditional Gaussian Cox benchmark. The fixed-parameter copies of the
# manuscript kernels differ in the schedule and suppression of parameter moves.
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args)) as.integer(args[1L]) else 4L
out <- if (length(args) >= 2L) args[2L] else "results"
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
directory <- dirname(normalizePath(script, mustWork = TRUE))
root <- dirname(dirname(directory))
source(file.path(root, "R", "common.R"))
prepare_compiler()
if (length(args) < 2L) out <- file.path(root, "results", "fit", "cox-pilot")
stopifnot(!is.na(cores), cores >= 1L)
if (.Platform$OS.type == "windows") cores <- 1L
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "cache"), showWarnings = FALSE)
for (name in "diffusion_mh.cpp") {
  Rcpp::sourceCpp(file.path(root, "cox", "src", name), cacheDir = file.path(out, "cache"), showOutput = FALSE)
}
cat("Compiled all kernels.\n")
flush.console()

records <- readRDS(file.path(out, "records.rds"))
base <- read.csv(file.path(out, "record-metrics.csv"))
ids <- c(1L, 6L)
chains <- 4L
mesh <- if (length(args) >= 3L) as.integer(args[3L]) else 5L
stopifnot(is.finite(mesh), mesh >= 4L)
name <- if (mesh == 5L) 'sensitivity' else paste0('sensitivity-m', mesh)
n_steps <- 26000L
cpu <- function() unname(sum(proc.time()[c("user.self", "sys.self")]))
z <- vector("list", length(ids))
sensitivity_draws <- vector("list", length(ids))
for (i in seq_along(ids)) {
  id <- ids[[i]]
  rec <- records[[id]]
  g <- seq(0, 64, by = .5)
  stopifnot(rec$replicate == 1)
  f <- function(chain) {
    set.seed(931000L + 10L * id + chain)
    start <- cpu()
    fit <- SampleCoxDiffusion("ou", 64, rec$train, g, c(0, .05),
                              n_steps, mesh, fixed_parameters = TRUE, intensity_interval = 5L)
    sec <- cpu() - start
    mat <- fit$intensity_draws
    stopifnot(nrow(mat) == 4800L, ncol(mat) == length(g))
    integral <- drop(mat %*% c(.25, rep(.5, length(g) - 2L), .25))
    list(draws = integral, cpu = sec, acceptance =
           fit$diagnostics[["block_accepted"]] / fit$diagnostics[["block_updates"]])
  }
  runs <- parallel::mclapply(1:chains, f, mc.cores = cores, mc.set.seed = FALSE)
  stopifnot(!any(vapply(runs, inherits, logical(1), "try-error")))
  m <- vapply(runs, "[[", numeric(4800L), "draws")
  z[[i]] <- data.frame(
    dgp = rec$dgp, replicate = rec$replicate, fit = "diffusion",
    mesh = mesh, warmup = 2000L, retained.sweeps = n_steps - 2000L,
    intensity.integral.mean = mean(m), cpu.seconds = sum(vapply(runs, "[[", 0., "cpu")),
    acceptance = mean(vapply(runs, "[[", 0., "acceptance")),
    mcse = posterior::mcse_mean(m), ess.mean = posterior::ess_mean(m),
    rhat = posterior::rhat(m)
  )
  print(z[[i]])
  flush.console()
  sensitivity_draws[[i]] <- data.frame(
    dgp = rec$dgp, replicate = rec$replicate, chain = rep(1:chains, each = nrow(m)),
    draw = rep(seq_len(nrow(m)), times = chains), integral = c(m)
  )
}
write.csv(do.call(rbind, z), file.path(out, paste0(name, ".csv")), row.names = FALSE)
write.csv(do.call(rbind, sensitivity_draws),
          gzfile(file.path(out, paste0(name, "-integral-draws.csv.gz"))), row.names = FALSE)
