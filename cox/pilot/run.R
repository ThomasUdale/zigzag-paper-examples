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
for (name in c("zigzag.cpp", "diffusion_mh.cpp", "simulate_data.cpp")) {
  Rcpp::sourceCpp(file.path(root, "cox", "src", name), cacheDir = file.path(out, "cache"), showOutput = FALSE)
}
cat("Compiled all kernels.\n")
flush.console()

Tmax <- 64
grid <- seq(0, Tmax, by = .5)
cutoffs <- seq(0, Tmax, length.out = 5L)
settings <- data.frame(
  T = Tmax, spacing = .5, paths.per.family = 5L, chains = 4L,
  warmup = 2000L, retained.sweeps = 6000L, thin = 5L,
  mu = 0, rho = .05, slope = .2, speed = 1, refresh = 1,
  zigzag.mesh = 5L, diffusion.mesh = 14L
)
print(settings)
write.csv(settings, file.path(out, "settings.csv"), row.names = FALSE)

simulate_zz <- function(T, grid, rho, slope) {
  x <- rnorm(1, sd = sqrt(1 / (2 * rho)))
  v <- sample(c(-1, 1), 1)
  t <- 0
  positions <- numeric(length(grid))
  all_events <- numeric()
  while (t < T) {
    p <- v * x
    inactive <- max(0, -p)
    e <- rexp(1)
    delta <- e
    if (e > inactive) {
      lin <- 1 + 2 * rho * max(p, 0)
      residual <- e - inactive
      delta <- inactive + 2 * residual / (lin + sqrt(lin^2 + 4 * rho * residual))
    }
    h <- min(delta, T - t)
    right <- min(t + h, T)
    pick <- which(grid >= t & grid <= right)
    positions[pick] <- x + v * (grid[pick] - t)
    k <- rpois(1, 2 * exp(slope * x) * expm1(slope * v * h) / (slope * v))
    all_events <- c(all_events, t + log1p(runif(k) * expm1(slope * v * h)) / (slope * v))
    x <- x + v * h
    t <- right
    v <- -v
  }
  stopifnot(all(is.finite(positions)), length(positions) == length(grid))
  list(grid = grid, intensity = exp(slope * positions), events = sort(all_events))
}

make_record <- function(dgp, replicate) {
  set.seed(910000 + 1000L * match(dgp, c("diffusion", "zigzag")) + replicate)
  sim <- if (dgp == "diffusion") {
    SimulateCoxData("ou", Tmax, c(settings$mu, settings$rho), grid,
                   event_multiplier = 2)
  } else {
    simulate_zz(Tmax, grid, settings$rho, settings$slope)
  }
  label <- rbinom(length(sim$events), 1, .5) == 1L
  list(dgp = dgp, replicate = replicate, truth = sim$intensity,
       train = sim$events[label], test = sim$events[!label])
}

records <- unname(mapply(make_record, rep(c("diffusion", "zigzag"), each = 5L),
                         rep(1:5, times = 2L), SIMPLIFY = FALSE))
saveRDS(records, file.path(out, "records.rds"))
records_info <- do.call(rbind, lapply(records, function(r) {
  data.frame(dgp = r$dgp, replicate = r$replicate,
             train.events = length(r$train), test.events = length(r$test))
}))
print(records_info)
write.csv(records_info, file.path(out, "records.csv"), row.names = FALSE)
jobs <- expand.grid(record_id = seq_along(records), fit = c("diffusion", "zigzag"),
                    chain = seq_len(settings$chains), stringsAsFactors = FALSE)

cpu <- function() unname(sum(proc.time()[c("user.self", "sys.self")]))
sweep_total <- settings$warmup + settings$retained.sweeps
run_chain <- function(i) {
  j <- jobs[i, ]
  record <- records[[j$record_id]]
  set.seed(930000 + 1000L * match(j$fit, c("diffusion", "zigzag")) +
             10L * j$record_id + j$chain)
  elapsed0 <- proc.time()[["elapsed"]]
  cpu0 <- cpu()
  if (j$fit == "zigzag") {
    fit <- SampleCoxZigZag(record$train, Tmax, TRUE,
                           c(mu = settings$mu, rho = settings$rho, sigma = settings$slope),
                           grid, sweep_total, settings$zigzag.mesh, fixed_parameters = TRUE,
                           intensity_interval = settings$thin)
  } else {
    fit <- SampleCoxDiffusion("ou", Tmax, record$train, grid,
                              c(settings$mu, settings$rho),
                              sweep_total, settings$diffusion.mesh, fixed_parameters = TRUE,
                              intensity_interval = settings$thin)
  }
  ss <- cpu() - cpu0
  elapsed <- proc.time()[["elapsed"]] - elapsed0
  d <- fit$intensity_draws
  stopifnot(nrow(d) == settings$retained.sweeps / settings$thin,
            ncol(d) == length(grid), all(fit$draws[, 1L] == settings$mu),
            all(fit$draws[, 2L] == settings$rho))
  aa <- if (j$fit == "zigzag") {
    fit$diagnostics$accepted / fit$diagnostics$attempts
  } else {
    fit$diagnostics[["block_accepted"]] / fit$diagnostics[["block_updates"]]
  }
  cat(sprintf("%s DGP=%s replication=%d chain=%d: %.2fs CPU, %.1fs elapsed\n",
              j$fit, record$dgp, record$replicate, j$chain, ss, elapsed))
  flush.console()
  list(draws = d, cpu = ss, elapsed = elapsed, accept = aa)
}

fit_jobs <- parallel::mclapply(seq_len(nrow(jobs)), run_chain, mc.cores = cores,
                               mc.set.seed = FALSE)
if (any(vapply(fit_jobs, inherits, logical(1), "try-error"))) {
  stop("Replicated fit failed.")
}
jobs$cpu.seconds <- vapply(fit_jobs, "[[", numeric(1), "cpu")
jobs$elapsed.seconds <- vapply(fit_jobs, "[[", numeric(1), "elapsed")
jobs$acceptance <- vapply(fit_jobs, "[[", numeric(1), "accept")
write.csv(jobs, file.path(out, "chains.csv"), row.names = FALSE)
stopifnot(all(jobs$cpu.seconds > 0), all(is.finite(jobs$acceptance)))

quad <- function(mat, l, r) {
  ii <- which(grid >= l & grid <= r)
  dx <- diff(grid[ii])
  drop((mat[, head(ii, -1L), drop = FALSE] + mat[, tail(ii, -1L), drop = FALSE]) %*% (dx / 2))
}
logmeanexp <- function(log_values) {
  m <- max(log_values)
  if (!is.finite(m)) m else m + log(mean(exp(log_values - m)))
}
metric_runs <- list()
long_draws <- list()
for (record_id in seq_along(records)) {
  r <- records[[record_id]]
  yy <- tabulate(findInterval(r$test, cutoffs, rightmost.closed = TRUE), nbins = 4L)
  for (method in c("diffusion", "zigzag")) {
    ids <- which(jobs$record_id == record_id & jobs$fit == method)
    draws <- lapply(fit_jobs[ids], "[[", "draws")
    pooled <- do.call(rbind, draws)
    totals <- vapply(draws, quad, numeric(nrow(draws[[1L]])), l = 0, r = Tmax)
    ci <- apply(pooled, 2L, quantile, c(.025, .975), names = FALSE)
    es <- posterior::ess_mean(totals)
    mcse <- posterior::mcse_mean(totals)
    rh <- posterior::rhat(totals)
    log_score <- sum(vapply(seq_len(4L), function(k) {
      lam <- quad(pooled, cutoffs[k], cutoffs[k + 1L])
      logmeanexp(dpois(yy[k], lam, log = TRUE))
    }, numeric(1)))
    cpu_sec <- sum(jobs$cpu.seconds[ids])
    dd <- data.frame(
      dgp = r$dgp, replicate = r$replicate, fit = method,
      train.events = length(r$train), test.events = length(r$test),
      cpu.seconds = cpu_sec, intensity.integral.mean = mean(totals),
      rhat = rh, ess.mean = es, mcse = mcse, ess.per.cpu.second = es / cpu_sec,
      grid.rmse = sqrt(mean((colMeans(pooled) - r$truth)^2)),
      grid.coverage = mean(ci[1L, ] <= r$truth & r$truth <= ci[2L, ]),
      test.log.score = log_score
    )
    metric_runs[[length(metric_runs) + 1L]] <- dd
    long_draws[[length(long_draws) + 1L]] <- data.frame(
      dgp = r$dgp, replicate = r$replicate, fit = method,
      chain = rep(seq_len(ncol(totals)), each = nrow(totals)),
      draw = rep(seq_len(nrow(totals)), times = ncol(totals)),
      integral = c(totals)
    )
  }
}
results <- do.call(rbind, metric_runs)
write.csv(results, file.path(out, "record-metrics.csv"), row.names = FALSE)
write.csv(do.call(rbind, long_draws), gzfile(file.path(out, "integral-draws.csv.gz")), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
print(results)
