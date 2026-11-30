ReadSurvivalData <- function() {
  cohort <- survival::jasa
  observations <- data.frame(days = cohort$futime, event = as.integer(cohort$fustat))
  observations$time <- observations$days / 100
  stopifnot(nrow(observations) == 103, sum(observations$event) == 75)
  stopifnot(max(observations$days) == 1799, !anyNA(observations))
  return(observations)
}

ReadSurvivalSettings <- function(example.dir) {
  settings <- jsonlite::read_json(file.path(example.dir, "config.json"),
                                 simplifyVector = TRUE)
  stopifnot(settings$iterations == 30000, settings$warmup == 10000)
  stopifnot(identical(as.integer(settings$seeds), 2026101800L + 1:4))
  stopifnot(settings[["path_update"]][["initial_M"]] == 36, settings$speed == 1)
  settings$grid <- sort(unique(c(seq(0, 17.95, by = 0.05), 17.99,
                                1, 3, 5, 10, 3.65)))
  return(settings)
}

CompileSurvivalKernel <- function(example.dir, output.dir) {
  native <- new.env(parent = globalenv())
  cache.dir <- file.path(output.dir, "native-cache")
  dir.create(cache.dir, recursive = TRUE, showWarnings = FALSE)
  Rcpp::sourceCpp(file.path(example.dir, "src", "survival.cpp"),
                  env = native, cacheDir = cache.dir)
  return(native)
}

RunSurvivalChain <- function(chain, observations, settings, native,
                             output.dir) {
  initial <- unlist(settings[["initial_parameters"]][c("mu", "rho", "gamma")])
  initial <- matrix(initial, nrow = 4)[chain, ]
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(settings$seeds[chain])
  state <- list(draws = matrix(numeric(), 0, 3),
                intensity = matrix(numeric(), 0, length(settings$grid)),
                cumulative = matrix(numeric(), 0, length(settings$grid)),
                switches = integer(), checkpoint = NULL)
  started <- proc.time()
  for (chunk in 1:3) {
    result <- native$SampleSurvivalChunk(
      observations$time, observations$event, initial, settings$grid,
      10000L, state$checkpoint)
    state$draws <- rbind(state$draws, result$draws)
    state$intensity <- rbind(state$intensity, result[["intensity_draws"]])
    state$cumulative <- rbind(state$cumulative, result[["cumulative_draws"]])
    state$switches <- c(state$switches, result[["switch_count"]])
    state$checkpoint <- result$checkpoint
    if (chunk == 1) {
      state$warmup <- state$checkpoint
    }
    if (chunk > 1) {
      stopifnot(state$checkpoint$M == state$warmup$M)
      stopifnot(state$checkpoint[["mu_sd"]] == state$warmup[["mu_sd"]])
    }
    cat(sprintf("Survival chain %d: %d sweeps, M = %d\n", chain,
                state$checkpoint$iteration, state$checkpoint$M))
    flush.console()
  }
  state$rng <- get(".Random.seed", envir = .GlobalEnv)
  elapsed <- proc.time() - started
  state$seconds <- unname(elapsed[["elapsed"]])
  saveRDS(state, file.path(output.dir, sprintf("chain%02d.rds", chain)))
  return(state)
}

CalculateSurvivalDiagnostics <- function(states) {
  draws <- array(NA_real_, c(20000, 4, 4),
                 dimnames = list(NULL, NULL,
                                 c("mu", "rho", "gamma", "switch_count")))
  for (chain in 1:4) {
    draws[, chain, ] <- cbind(states[[chain]]$draws,
                              states[[chain]]$switches)
  }
  diagnostics <- as.data.frame(posterior::summarise_draws(
    posterior::as_draws_array(draws), "mean", "sd", "rhat", "ess_bulk",
    "ess_tail", "mcse_mean"))
  diagnostics$coda.ess <- numeric(4)
  for (parameter in 1:4) {
    for (chain in 1:4) {
      diagnostics$coda.ess[parameter] <- diagnostics$coda.ess[parameter] +
        as.numeric(coda::effectiveSize(coda::mcmc(draws[, chain, parameter])))
    }
  }
  return(diagnostics[1:3, ])
}

CalculateSurvivalSummaries <- function(values) {
  summary <- matrix(NA_real_, ncol(values), 5,
                   dimnames = list(NULL,
                                   c("mean", "sd", "median", "lower", "upper")))
  for (column in seq_len(ncol(values))) {
    draws <- values[, column]
    summary[column, ] <- c(mean(draws), sd(draws), median(draws),
                            quantile(draws, c(0.025, 0.975), names = FALSE))
  }
  return(summary)
}

SummariseSurvivalFit <- function(states, settings) {
  draws <- do.call(rbind, lapply(states, `[[`, "draws"))
  hazard <- do.call(rbind, lapply(states, `[[`, "intensity")) / 100
  cumulative <- do.call(rbind, lapply(states, `[[`, "cumulative"))
  parameters <- data.frame(parameter = c("mu", "rho", "gamma"),
                           CalculateSurvivalSummaries(draws))
  diagnostics <- CalculateSurvivalDiagnostics(states)
  parameters$rhat <- diagnostics$rhat
  parameters[["ess_bulk"]] <- diagnostics[["ess_bulk"]]
  parameters[["ess_tail"]] <- diagnostics[["ess_tail"]]
  parameters[["coda_ess"]] <- diagnostics$coda.ess
  parameters[["mcse_mean"]] <- diagnostics[["mcse_mean"]]
  curves <- data.frame(days = settings$grid * 100,
                       hazard = CalculateSurvivalSummaries(hazard),
                       survival = CalculateSurvivalSummaries(exp(-cumulative)),
                       cumulative = CalculateSurvivalSummaries(cumulative),
                       check.names = FALSE)
  return(list(parameters = parameters, curves = curves))
}

WriteSurvivalTable <- function(parameters, output.dir) {
  tex <- c("\\begin{tabular}{lrrrrr}", "\\toprule",
           paste("Parameter & Mean & SD & 95\\% credible interval &",
                 "$\\widehat R$ & CODA ESS \\\\"), "\\midrule")
  labels <- c("$\\mu$", "$\\rho$", "$\\gamma$")
  for (row in 1:3) {
    value <- parameters[row, ]
    tex <- c(tex, sprintf(
      "%s & %.3f & %.3f & [%.3f, %.3f] & %.4f & %.0f \\\\",
      labels[row], value$mean, value$sd, value$lower, value$upper,
      value$rhat, value[["coda_ess"]]))
  }
  path <- file.path(output.dir, "survival_parameters.tex")
  writeLines(c(tex, "\\bottomrule", "\\end{tabular}"), path)
  return(invisible(path))
}

DrawSurvival <- function(curves, observations, two_panels = FALSE) {
  if (two_panels) {
    layout(matrix(1:2, 2, 1), heights = c(188.981, 220.008))
    par(oma = c(.35, 0, .30, 0), mgp = c(2.65, .65, 0),
        tcl = -.25, las = 1, cex = .92, xaxs = "i", yaxs = "i")
  } else {
    layout(matrix(1:3, 3, 1), heights = c(1, 1, .63))
    paper_axes()
  }
  km <- survival::survfit(survival::Surv(days, event) ~ 1, data = observations)
  for (panel in 1:2) {
    variable <- c("hazard", "survival")[panel]
    values <- function(part) {
      curves[[paste(variable, part, sep = ".")]] * c(100, 1)[panel]
    }
    bottom <- two_panels && panel == 2
    margins <- if (two_panels) c(if (bottom) 3.9 else 1.2, 4.6, 1.2, 1.35) else
      c(1.15, 4.6, 1.4, 1.35)
    par(mar = margins)
    limit <- c(max(curves$hazard.upper * 100) * 1.055, 1.02)[panel]
    plot(curves$days, values("median"), type = "n", xlim = c(0, 1800),
         ylim = c(0, limit), xaxt = "n", bty = "l",
         xlab = if (bottom) "Days since acceptance into the programme" else "",
         ylab = c("Hazard per 100 days", "Survival probability")[panel])
    band_width <- if (two_panels) 1.15 else 1.1
    median_width <- if (two_panels) 1.65 else 1.5
    paper_line(curves$days, values("lower"), 2, "grey45", band_width)
    paper_line(curves$days, values("upper"), 2, "grey45", band_width)
    paper_line(curves$days, values("median"), lwd = median_width)
    if (panel == 2) {
      km_width <- if (two_panels) 1.25 else 1.15
      lines(km, conf.int = FALSE, mark.time = TRUE, lty = 2, lwd = km_width, pch = 3)
    }
    if (two_panels) {
      mtext(LETTERS[panel], side = 3, adj = 0, line = .12, cex = .92)
      axis(1, at = seq(0, 1800, 300), labels = bottom)
    } else {
      axis(1, at = seq(0, 1800, 300), labels = FALSE)
      paper_panel(LETTERS[panel])
    }
  }
  if (two_panels) return(invisible(NULL))
  par(mar = c(3.65, 4.6, 1.4, 1.35))
  exits <- sort(unique(observations$days))
  risks <- vapply(exits, function(day) sum(observations$days > day), numeric(1))
  plot(c(0, exits), c(nrow(observations), risks), type = "s",
       xlim = c(0, 1800), ylim = c(0, 105), xaxt = "n",
       xlab = "Days since acceptance into the programme", ylab = "At risk",
       lwd = 1.4, bty = "l")
  axis(1, at = seq(0, 1800, 300))
  paper_panel("C")
}

RunSurvival <- function(directory, output, inference = FALSE) {
  observations <- ReadSurvivalData()
  if (inference) {
    lock <- file.path(output, ".running")
    if (!dir.create(lock, showWarnings = FALSE)) stop("Survival output is locked.")
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)
    settings <- ReadSurvivalSettings(directory)
    native <- CompileSurvivalKernel(directory, output)
    states <- run_chains(seq_len(settings$chains), RunSurvivalChain,
                         observations = observations, settings = settings,
                         native = native, output.dir = output)
    summaries <- SummariseSurvivalFit(states, settings)
    saveRDS(list(states = states, settings = settings), file.path(output, "fit.rds"))
  } else {
    summaries <- list(
      parameters = read.csv(file.path(directory, "reference", "survival_parameters.csv")),
      curves = read.csv(file.path(directory, "reference", "survival_curves.csv"))
    )
  }
  write.csv(summaries$parameters, file.path(output, "survival_parameters.csv"), row.names = FALSE)
  write.csv(summaries$curves, file.path(output, "survival_curves.csv"), row.names = FALSE)
  WriteSurvivalTable(summaries$parameters, output)
  write_pdf(file.path(output, "survival.pdf"),
            function() DrawSurvival(summaries$curves, observations), height = 7)
  write_pdf(file.path(output, "survival-two-panels.pdf"),
            function() DrawSurvival(summaries$curves, observations, TRUE), height = 5.8, colormodel = "gray")
  invisible(summaries)
}

run_example <- function(directory, output, mode) {
  if (mode == "smoke") {
    sys.source(file.path(directory, "check.R"), envir = environment(run_example))
    TestSurvival(directory, output, inference = FALSE)
  } else {
    RunSurvival(directory, output, inference = mode == "fit")
  }
}
