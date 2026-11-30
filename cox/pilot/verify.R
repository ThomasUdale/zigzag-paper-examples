# Recalculate the recorded functional diagnostics from the distributed
# integrated-intensity draws, without refitting any posterior.
args <- commandArgs(trailingOnly = TRUE)
folder <- if (length(args)) args[1L] else "results"
stopifnot(requireNamespace("posterior", quietly = TRUE))
check <- function(metrics, draws, expected_draws) {
  m <- read.csv(file.path(folder, metrics))
  x <- read.csv(gzfile(file.path(folder, draws)))
  close <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-9))
  for (i in seq_len(nrow(m))) {
    z <- x[x$dgp == m$dgp[i] & x$replicate == m$replicate[i], ]
    if ("fit" %in% names(x)) z <- z[z$fit == m$fit[i], ]
    stopifnot(nrow(z) == 4 * expected_draws,
              identical(sort(unique(z$chain)), 1:4))
    d <- vapply(1:4, function(c) {
      k <- z[z$chain == c, ]
      stopifnot(identical(k$draw, seq_len(expected_draws)))
      k$integral
    }, numeric(expected_draws))
    # CSV rounding can tie values a few ulps apart and change their ranks.
    stopifnot(close(mean(d), m$intensity.integral.mean[i]),
              abs(posterior::rhat(d) - m$rhat[i]) < 1e-6,
              close(posterior::ess_mean(d), m$ess.mean[i]),
              close(posterior::mcse_mean(d), m$mcse[i]))
  }
  cat("Verified", nrow(m), "fit diagnostics from", draws, "\n")
}
check("record-metrics.csv", "integral-draws.csv.gz", 1200L)
check("sensitivity.csv", "sensitivity-integral-draws.csv.gz", 4800L)
if (file.exists(file.path(folder, "sensitivity-m14.csv"))) {
  check("sensitivity-m14.csv", "sensitivity-m14-integral-draws.csv.gz", 4800L)
}
