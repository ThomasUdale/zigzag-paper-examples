TestSurvival <- function(example.dir,
                         output.dir = tempfile("survival-test-"),
                         inference = FALSE) {
  # Checks exact risk-set exposure and optionally all historical summaries.
  observations <- ReadSurvivalData()
  native <- CompileSurvivalKernel(example.dir, output.dir)
  checks <- 0L
  roundtrip.found <- FALSE
  for (mesh in c(8L, 32L, 36L)) {
    for (block in 0:(mesh - 2L)) {
      offset <- block * 17.99 / mesh
      duration <- 2 * 17.99 / mesh
      path <- list(x0 = -1.1, v0 = 1L, T = duration, switches = numeric())
      actual <- native$EvaluateSurvivalExposure(
        path, observations$time, observations$event, c(-1, 0.8, 0.3),
        offset, 17.99)
      endpoint <- min(offset + duration, 17.99)
      times <- observations$time
      eligible <- times >= offset &
        (times < endpoint | (endpoint == 17.99 & times <= endpoint)) &
        observations$event == 1L
      event.sum <- sum(-1.1 + times[eligible] - offset)
      durations <- pmax(0, pmin(times, endpoint) - offset)
      exposure <- sum(exp(-1.1) * expm1(durations))
      error <- max(abs(actual$event.sum - event.sum),
                   abs(exp(actual$log.exposure) - exposure),
                   abs(actual$log.likelihood - (event.sum - exposure)))
      stopifnot(error < 1e-9)
      roundtrip.found <- roundtrip.found ||
        any(offset + (times - offset) < times &
              times > offset & times < endpoint)
      checks <- checks + 1L
    }
  }
  stopifnot(roundtrip.found)
  if (inference) {
    actual <- RunSurvival(example.dir, output.dir, inference = TRUE)
    expected.parameters <- read.csv(file.path(
      example.dir, "reference", "survival_parameters.csv"))
    expected.curves <- read.csv(file.path(
      example.dir, "reference", "survival_curves.csv"))
    stopifnot(isTRUE(all.equal(actual$parameters, expected.parameters,
                              tolerance = 1e-12)))
    stopifnot(isTRUE(all.equal(actual$curves, expected.curves,
                              tolerance = 1e-12)))
    fit <- readRDS(file.path(output.dir, "fit.rds"))
    for (chain in 1:4) {
      state <- fit$states[[chain]]
      stopifnot(nrow(state$draws) == 20000,
                nrow(state$intensity) == 400,
                state$checkpoint$iteration == 30000,
                state$checkpoint$M == c(8L, 8L, 10L, 8L)[chain])
    }
  }
  cat(sprintf("Survival: %d risk-set exposure checks passed.\n", checks))
  return(invisible(list(exposure.checks = checks,
                        historical.inference = inference)))
}
