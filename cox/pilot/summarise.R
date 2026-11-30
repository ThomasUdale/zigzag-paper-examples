args <- commandArgs(trailingOnly = TRUE)
folder <- if (length(args)) args[1L] else "results"
d <- read.csv(file.path(folder, "record-metrics.csv"))
stopifnot(nrow(d) == 20L, all(is.finite(as.matrix(d[, 3:14][, -1L]))))
key <- c("dgp", "replicate")
zz <- d[d$fit == "zigzag", ]
di <- d[d$fit == "diffusion", ]
p <- merge(zz, di, by = key, suffixes = c(".zz", ".diff"))
stopifnot(nrow(p) == 10L, all(p$train.events.zz == p$train.events.diff),
          all(p$test.events.zz == p$test.events.diff))
p$cpu.ratio.diff.over.zz <- p$cpu.seconds.diff / p$cpu.seconds.zz
p$ess.rate.ratio.zz.over.diff <- p$ess.per.cpu.second.zz / p$ess.per.cpu.second.diff
p$mcse.cpu.ratio.diff.over.zz <-
  (p$mcse.diff^2 * p$cpu.seconds.diff) / (p$mcse.zz^2 * p$cpu.seconds.zz)
p$rmse.delta.zz.minus.diff <- p$grid.rmse.zz - p$grid.rmse.diff
p$score.delta.zz.minus.diff <- p$test.log.score.zz - p$test.log.score.diff
p$coverage.delta.zz.minus.diff <- p$grid.coverage.zz - p$grid.coverage.diff
write.csv(p, file.path(folder, "paired-results.csv"), row.names = FALSE)
by_model <- list()
by_family <- list()
for (family in unique(d$dgp)) {
  pp <- p[p$dgp == family, ]
  for (model in c("diffusion", "zigzag")) {
    x <- d[d$dgp == family & d$fit == model, ]
    by_model[[length(by_model) + 1L]] <- data.frame(
      dgp = family, fit = model, n = nrow(x),
      cpu.median = median(x$cpu.seconds),
      ess.rate.median = median(x$ess.per.cpu.second),
      mcse.median = median(x$mcse), max.rhat = max(x$rhat),
      min.ess.mean = min(x$ess.mean),
      rmse.median = median(x$grid.rmse), coverage.mean = mean(x$grid.coverage),
      score.mean = mean(x$test.log.score)
    )
  }
  for (quantity in c("cpu.ratio.diff.over.zz", "ess.rate.ratio.zz.over.diff",
                      "mcse.cpu.ratio.diff.over.zz", "rmse.delta.zz.minus.diff",
                      "score.delta.zz.minus.diff", "coverage.delta.zz.minus.diff")) {
    x <- pp[[quantity]]
    by_family[[length(by_family) + 1L]] <- data.frame(
      dgp = family, quantity = quantity, n = length(x),
      median = median(x), min = min(x), max = max(x)
    )
  }
}
b <- do.call(rbind, by_model)
f <- do.call(rbind, by_family)
write.csv(b, file.path(folder, "model-summary.csv"), row.names = FALSE)
write.csv(f, file.path(folder, "paired-summary.csv"), row.names = FALSE)
print(b, row.names = FALSE, digits = 4)
print(f, row.names = FALSE, digits = 4)
