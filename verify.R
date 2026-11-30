# Verify the numerical summaries produced by run.R replay.
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
replay <- if (length(args)) args[1L] else file.path(root, "results", "replay")
if (!dir.exists(replay)) stop("Run Rscript run.R replay all first.", call. = FALSE)

compare <- function(actual, expected, label) {
  result <- all.equal(actual, expected, tolerance = 1e-10, check.attributes = FALSE)
  if (!isTRUE(result)) stop(label, " differs: ", paste(result, collapse = "; "), call. = FALSE)
}

cox <- file.path(root, "cox", "reference")
cox_fit <- read.csv(file.path(replay, "cox", "posterior_summary.csv"))
compare(cox_fit, read.csv(file.path(cox, "posterior_summary.csv")), "Cox table")
chains <- readRDS(file.path(cox, "parameter_draws.rds"))
for (group in names(chains)) {
  trace <- chains[[group]]
  history <- read.csv(file.path(cox, paste0(group, "_checks.csv")))
  for (iteration in unique(history$iteration)) {
    ess <- Reduce("+", lapply(trace, function(chain) {
      retained <- chain$draws[chain$iterations <= iteration, , drop = FALSE]
      coda::effectiveSize(coda::mcmc(retained))
    }))
    expected <- history[history$iteration == iteration, ]
    compare(unname(ess[expected$parameter]), expected$coda.ess.sum, paste(group, iteration, "ESS"))
  }
  model <- sub("_zigzag$", "", group)
  rows <- cox_fit[cox_fit$model == model & cox_fit$method == "zigzag", ]
  pooled <- do.call(rbind, lapply(trace, `[[`, "draws"))
  compare(unname(colMeans(pooled)[rows$parameter]), rows$mean, paste(model, "Cox means"))
}
cat("Verified the Cox table and scheduled CODA ESS values.\n")

mixture <- file.path(replay, "mixture")
for (table in c("parameter-rows.tex", "rmse-rows.tex")) {
  compare(readLines(file.path(mixture, table)),
          readLines(file.path(root, "mixture", "reference", table)), table)
}
by_start <- read.csv(file.path(mixture, "forecasts-by-start.csv"))
stopifnot(length(unique(by_start$start)) == 40L, nrow(by_start) == 240L)
squared <- aggregate(cbind(probability_squared_error, endpoint_squared_error) ~ horizon + model,
                     by_start, mean)
rmse <- read.csv(file.path(mixture, "rmse.csv"))
compare(100 * sqrt(squared$probability_squared_error), rmse$left_rmse_pp, "Left-well probability RMSE")
compare(sqrt(squared$endpoint_squared_error), rmse$endpoint_rmse, "Mean endpoint RMSE")
cat("Verified both bivariate mixture tables and recalculated forecast errors.\n")

for (filename in c("survival_parameters.csv", "survival_curves.csv")) {
  compare(read.csv(file.path(replay, "survival", filename)),
          read.csv(file.path(root, "survival", "reference", filename)), filename)
}
for (filename in c("posterior_parameters.csv", "volatility_components.csv")) {
  compare(read.csv(file.path(replay, "volatility", filename)),
          read.csv(file.path(root, "volatility", "reference", filename)), filename)
}
holdout <- file.path(replay, "volatility", "holdout")
published <- read.csv(file.path(holdout, "model-summary.csv"))
for (name in published$model) {
  score_tag <- if (name %in% c("factor_sv", "c10_g50")) "_extended" else ""
  score_csv <- if (nzchar(score_tag)) "predictive-scores_extended.csv" else "predictive-scores.csv"
  replicates <- subset(read.csv(file.path(holdout, score_csv)), model == name)
  stopifnot(nrow(replicates) == 3L)
  row <- subset(published, model == name)
  compare(mean(replicates$dss), row$dss, paste(name, "Dawid–Sebastiani score"))
  compare(mean(replicates$logpred), row$logpred, paste(name, "log predictive density"))
}
cat("Verified the survival and volatility summaries and recalculated held-out stock scores.\n")

scaling <- file.path(replay, "scaling")
budget <- read.csv(file.path(scaling, "time", "timings.csv"))
by_case <- split(budget, list(budget$method, budget$T), drop = TRUE)
stopifnot(length(by_case) == 18L,
          all(vapply(by_case, function(case) identical(sort(case$timed_sweeps), c(7L, 7L, 8L, 8L)),
                     logical(1))))
time <- read.csv(file.path(scaling, "time", "slopes.csv"))
order <- match(c("diagonal_joint", "full_joint", "full_coordinate"), time$method)
compare(round(time$elapsed_slope_all[order], 2), c(1.08, 1.06, 1.05), "Horizon timing slopes")
dimension <- read.csv(file.path(scaling, "dimension-three-way", "slopes.csv"))
order <- match(c("diagonal_joint", "full_joint", "full_coordinate"), dimension$method)
compare(round(dimension$work_slope_largest_four[order], 2), c(1, 1.99, 2.98),
        "Dimension work-count slopes")
figures <- c("cox/cox-intensity.pdf", "mixture/forecast-saddle-contours.pdf",
             "survival/survival.pdf", "survival/survival-two-panels.pdf",
             "volatility/volatility.pdf", "scaling/cox-scaling-T.pdf",
             "scaling/cox-scaling-D.pdf", "scaling/cox-scaling-D-three-way.pdf")
stopifnot(all(file.size(file.path(replay, figures)) > 0))
cat("Verified the archived scaling budgets, slopes and figure outputs.\n")
