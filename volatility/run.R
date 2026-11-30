SaveStockState <- function(value, file) {
  # Saves a checkpoint atomically so a reader never sees half a file.
  temporary <- paste0(file, ".tmp")
  saveRDS(value, temporary, compress = FALSE)
  if (!file.rename(temporary, file)) {
    stop("Could not save checkpoint: ", file)
  }
  return(invisible(file))
}

ExtendStockChain <- function(chain, endpoint, configuration, data,
                             initial.paths, output.dir, input_id) {
  # Continues one chain to an assessment point, retaining its frozen tuning.
  file <- file.path(output.dir, sprintf("chain%02d.rds", chain))
  initial <- CreateStockInitialState(configuration, initial.paths, chain)
  state <- if (file.exists(file)) readRDS(file) else NULL
  if (is.null(state)) {
    checkpoint <- NULL
    mesh <- as.integer(configuration$initial.mesh)
    frozen <- NULL
    history <- list()
    old.cpu <- 0
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(configuration$seeds[chain])
  } else {
    stopifnot(identical(state$configuration, configuration), identical(state$input_id, input_id),
              state$checkpoint$iteration <= endpoint)
    checkpoint <- state$checkpoint
    mesh <- state$mesh
    frozen <- state$frozen
    history <- state$history
    old.cpu <- state$worker.cpu.seconds
  }
  chunks <- list()
  started <- proc.time()
  fields <- c("draws", "integral.draws", "saved.iterations", "path.iterations")
  Collect <- function(name) {
    pieces <- lapply(chunks, "[[", name)
    if (!is.null(state)) pieces <- c(list(state[[name]]), pieces)
    pieces <- Filter(function(x) length(x) > 0L, pieces)
    if (!length(pieces)) {
      if (name == "draws") return(matrix(numeric(), 0L, 14L))
      if (name == "integral.draws") {
        return(matrix(numeric(), 0L, 5L * nrow(data$y)))
      }
      return(integer())
    }
    if (is.matrix(pieces[[1]])) return(do.call(rbind, pieces))
    return(unlist(pieces, use.names = FALSE))
  }
  Save <- function() {
    elapsed <- proc.time() - started
    result <- list(
      chain = chain, configuration = configuration, checkpoint = checkpoint,
      input_id = input_id,
      mesh = mesh, frozen = frozen, history = history,
      worker.cpu.seconds = old.cpu +
        unname(elapsed["user.self"] + elapsed["sys.self"])
    )
    for (field in fields) result[[field]] <- Collect(field)
    SaveStockState(result, file)
    return(invisible(NULL))
  }
  repeat {
    iteration <- if (is.null(checkpoint)) 0L else checkpoint$iteration
    if (iteration >= endpoint) break
    adapt.mesh <- iteration >= configuration$mesh.adapt.start &&
      iteration < configuration$mesh.adapt.stop
    boundary <- if (iteration < configuration$mesh.adapt.start) {
      configuration$mesh.adapt.start
    } else if (adapt.mesh) {
      configuration$mesh.adapt.stop
    } else if (iteration < configuration$warmup) {
      configuration$warmup
    } else {
      endpoint
    }
    chunk.size <- if (adapt.mesh) configuration$mesh.adapt.batch else 250L
    count <- as.integer(min(chunk.size, boundary - iteration,
                             endpoint - iteration))
    before <- if (is.null(checkpoint)) NULL else checkpoint$counters
    result <- RunStockChunk(
      data$y, data$times, data$times, count,
      as.integer(configuration$warmup),
      as.integer(configuration$parameter.every),
      as.integer(configuration$path.every), as.integer(2L * mesh),
      initial, checkpoint, configuration$speed, configuration$refresh.rate
    )
    checkpoint <- result$checkpoint
    increment <- checkpoint$counters
    if (!is.null(before)) {
      increment <- Map(function(x, y) x - y, increment, before)
    }
    acceptance <- increment$path.yes / increment$path.n
    if (adapt.mesh && checkpoint$iteration < configuration$mesh.adapt.stop) {
      change <- ifelse(acceptance < configuration$mesh.acceptance.lower, 1L,
                       ifelse(acceptance > configuration$mesh.acceptance.upper,
                              -1L, 0L))
      mesh <- as.integer(pmin(configuration$mesh.maximum,
                              pmax(configuration$mesh.minimum, mesh + change)))
    }
    history[[length(history) + 1L]] <- list(
      iteration = checkpoint$iteration, mesh.used = checkpoint$mesh.count / 2L,
      mesh.next = mesh, local.acceptance = acceptance,
      counters = increment, scales = checkpoint$scales
    )
    chunks[[length(chunks) + 1L]] <- result[fields]
    if (checkpoint$iteration == configuration$warmup) {
      frozen <- list(mesh = mesh, scales = checkpoint$scales,
                     counters = checkpoint$counters)
      SaveStockState(frozen, file.path(output.dir,
                      sprintf("adaptation_chain%02d.rds", chain)))
      cat(sprintf("ADAPTATION COMPLETE chain %d: M = %s\n", chain,
                  paste(mesh, collapse = "/")))
      print(frozen$scales)
      for (type in c("mu", "rho", "loading", "path")) {
        rates <- checkpoint$counters[[paste0(type, ".yes")]] /
          checkpoint$counters[[paste0(type, ".n")]]
        cat(type, "warmup acceptance:",
            paste(sprintf("%.3f", rates), collapse = "/"), "\n")
      }
    }
    if (checkpoint$iteration > configuration$warmup) {
      stopifnot(identical(mesh, frozen$mesh),
                identical(checkpoint$scales, frozen$scales))
    }
    if (checkpoint$iteration %% 1000L == 0L ||
        checkpoint$iteration == endpoint) {
      Save()
      cat(sprintf("%s chain %d: %d sweeps; M=%s; local acceptance=%s\n",
                  format(Sys.time(), "%H:%M:%S"), chain,
                  checkpoint$iteration, paste(mesh, collapse = "/"),
                  paste(sprintf("%.3f", acceptance), collapse = "/")))
      flush.console()
    }
  }
  return(file)
}


stock_fit_data <- function(directory, output, mode) {
  assets <- c("BAC", "JPM", "AXP", "GE")
  csv <- Sys.getenv("ZIGZAG_STOCK_CSV")
  if (mode == "smoke" && !nzchar(csv)) {
    # This fixture tests the sampler in an offline checkout.
    set.seed(20261101L, kind = "Mersenne-Twister", normal.kind = "Inversion")
    y <- matrix(rnorm(448L * 4L, sd = .02), 448L, dimnames = list(NULL, assets))
    return(list(y = y, times = seq(0, 448) * (5 / 252), input_id = "synthetic"))
  }
  if (!nzchar(csv)) {
    csv <- file.path(output, "10_dim_daily_return.csv")
    if (!file.exists(csv)) {
      temporary <- tempfile(tmpdir = output, fileext = ".csv")
      on.exit(unlink(temporary), add = TRUE)
      message("Downloading 10_dim_daily_return.csv from the ZBW archive.")
      status <- tryCatch(download.file(stock_archive_url, temporary, mode = "wb"),
                         error = function(error) 1L)
      if (status != 0L || !file.exists(temporary)) {
        stop("Stock CSV unavailable. Set ZIGZAG_STOCK_CSV to a local copy from the ZBW archive.",
             call. = FALSE)
      }
      weekly_stock_returns(temporary)
      stopifnot(file.rename(temporary, csv))
    }
  }
  data <- weekly_stock_returns(csv)
  data$y <- data$y[, assets, drop = FALSE]
  data$times <- seq(0, nrow(data$y)) * data$dt
  data$input_id <- stock_archive_md5
  data
}

stock_parameter_table <- function(chains, assets) {
  draws <- lapply(chains, function(chain) {
    values <- chain$draws
    colnames(values) <- sub("^(mu|rho|b)[._]?([0-9]+)$", "\\1_\\2", colnames(values))
    scale <- 1 / sqrt(values[, paste0("rho_", 1:5), drop = FALSE])
    colnames(scale) <- paste0("sigma_", 1:5)
    cbind(values[, paste0("mu_", 1:5)], scale, values[, paste0("b_", 1:4)])
  })
  variables <- colnames(draws[[1L]])
  labels <- c("Common", assets)
  components <- c(labels, labels, assets)
  do.call(rbind, lapply(seq_along(variables), function(index) {
    values <- do.call(cbind, lapply(draws, function(chain) chain[, index]))
    interval <- quantile(values, c(.025, .5, .975), names = FALSE)
    data.frame(model = "Generalised Gaussian", variable = variables[index],
               lower = interval[1L], median = interval[2L], upper = interval[3L],
               coda_ess = sum(apply(values, 2L, coda::effectiveSize)),
               rhat = posterior::rhat(values), ess_bulk = posterior::ess_bulk(values),
               ess_tail = posterior::ess_tail(values), mcse_mean = posterior::mcse_mean(values),
               saved_per_chain = nrow(values), component = components[index])
  }))
}

stock_volatility_curves <- function(chains, data) {
  integrals <- do.call(rbind, lapply(chains, `[[`, "integral.draws"))
  n <- nrow(data$y)
  labels <- c("Common", colnames(data$y))
  stopifnot(ncol(integrals) == 5L * n, all(integrals > 0), all(is.finite(integrals)))
  do.call(rbind, lapply(0:4, function(coordinate) {
    columns <- coordinate * n + seq_len(n)
    annualized <- 100 * sqrt(sweep(integrals[, columns], 2L, diff(data$times), "/"))
    interval <- apply(annualized, 2L, quantile, c(.025, .5, .975), names = FALSE)
    data.frame(model = "Generalised Gaussian", component = labels[coordinate + 1L],
               date = data$dates, lower = interval[1L, ], median = interval[2L, ],
               upper = interval[3L, ])
  }))
}

draw_stock_volatility <- function(curves) {
  layout(matrix(1:2, 2, 1))
  paper_axes()
  curves$date <- as.Date(curves$date)
  common <- subset(curves, component == "Common")
  specific <- subset(curves, component != "Common")
  assets <- c("BAC", "JPM", "AXP", "GE")
  span <- range(curves$date)
  ticks <- as.Date(paste0(seq(2002, 2008, 2), "-01-01"))
  for (panel in 1:2) {
    limit <- c(max(common$upper), max(specific$median))[panel] * 1.055
    plot(common$date, common$median, type = "n", xlim = span, ylim = c(0, limit),
         xaxt = "n", xlab = "", ylab = "Annualised volatility (%)", bty = "l")
    axis(1, at = ticks, labels = format(ticks, "%Y"))
    if (panel == 1) {
      paper_line(common$date, common$lower, 2, "grey45", 1.1)
      paper_line(common$date, common$upper, 2, "grey45", 1.1)
      paper_line(common$date, common$median)
    } else {
      for (index in seq_along(assets)) {
        stock <- specific[specific$component == assets[index], ]
        paper_line(stock$date, stock$median, c(1, 5, 4, 3)[index])
      }
    }
    paper_panel(LETTERS[panel])
  }
}

write_stock_results <- function(parameters, curves, output) {
  write.csv(parameters, file.path(output, "posterior_parameters.csv"), row.names = FALSE)
  write.csv(curves, file.path(output, "volatility_components.csv"), row.names = FALSE)
  names <- c(paste0("\\mu_{", 0:4, "}"), paste0("\\sigma_{", 0:4, "}"),
             paste0("b_{\\mathrm{", c("BAC", "JPM", "AXP", "GE"), "}}"))
  rows <- sprintf("$%s$ & %s & $%.3f$ & $[%.3f,\\,%.3f]$ & %.0f & %.3f \\\\",
                  names, parameters$component, parameters$median,
                  parameters$lower, parameters$upper, parameters$coda_ess, parameters$rhat)
  table <- c("\\begin{tabular}{llrrrr}", "\\toprule",
             paste("Parameter & Component & Median & 95\\% credible interval",
                   "& CODA ESS & $\\widehat R$ \\\\"), "\\midrule",
             rows, "\\bottomrule", "\\end{tabular}")
  writeLines(table, file.path(output, "posterior_parameters.tex"))
  write_pdf(file.path(output, "volatility.pdf"), function() draw_stock_volatility(curves),
            height = 5.6)
}

check_stock_refresh <- function(data) {
  times <- data$times[1:21]
  horizon <- tail(times, 1)
  mu <- log(c(.4, rep(.04, 4)))
  rho <- rep(1, 5)
  paths <- lapply(mu, function(location) {
    list(x0 = location + .2, T = horizon, v0 = 1L, speed = 10, switches = horizon / 3)
  })
  # On this fixture every switch has the same positive canonical rate.
  canonical <- 1.5 * 10 * sqrt(.2 + 10 * horizon / 3)
  delta <- 5 * (log((50 + canonical) / (25 + canonical)) - 25 * horizon)
  prior <- function(rate) EvaluateStockPathPrior(paths, mu, rho, rate)
  stopifnot(abs(prior(50) - prior(25) - delta) < 1e-11)

  start <- list(mu = mu, rho = rho, b = rep(.5, 4), paths = paths)
  set.seed(20261102L)
  advance <- function(checkpoint = NULL) {
    RunStockChunk(data$y[1:20, , drop = FALSE], times, times, 5L, 0L, 5L, 5L,
                  rep(4L, 5L), start, checkpoint, gamma = 50)$checkpoint
  }
  fit <- advance()
  stopifnot(fit[["parameter.refresh.rate"]] == 50, all(fit$counters$mu.n == 1),
            all(fit$counters$rho.n == 1), advance(fit)$iteration == 10L)
  fit[["parameter.refresh.rate"]] <- NULL
  rejected <- tryCatch(advance(fit), error = conditionMessage)
  stopifnot(is.character(rejected), startsWith(rejected, "Refit this chain"))
}

check_stock_forecasts <- function(directory, output, data, checkpoint) {
  native <- new.env(parent = globalenv())
  cache <- file.path(output, "cache")
  for (name in c("factor_sv.cpp", "forecast.cpp")) {
    Rcpp::sourceCpp(file.path(directory, "holdout", "code", name), cacheDir = cache, env = native)
  }
  dt <- 5 / 252
  training <- data$y[1:20, , drop = FALSE]
  testing <- data$y[21:24, , drop = FALSE]
  set.seed(2026190121L)
  gaussian <- native$FitFactorSv(training, dt, 12L, 4L, log(c(.4, rep(.04, 4))),
                                 rep(.85, 5), rep(.5, 5), rep(.5, 4))
  gaussian_forecast <- native$ForecastStock(testing, gaussian$draws, 16L, dt, FALSE)
  endpoints <- vapply(checkpoint$paths, function(path) {
    durations <- diff(c(0, path$switches, path$T))
    velocities <- path$v0 * (-1)^(seq_along(durations) - 1L)
    c(path$x0 + path$speed * sum(durations * velocities), tail(velocities, 1L))
  }, numeric(2))
  states <- matrix(c(checkpoint$mu, checkpoint$rho, checkpoint$b,
                     endpoints[1L, ], endpoints[2L, ]), nrow = 1L)
  zigzag_forecast <- native$ForecastStock(testing, states, 16L, dt, TRUE)
  for (fit in list(gaussian_forecast, zigzag_forecast)) {
    stopifnot(length(fit$logpred) == nrow(testing), all(is.finite(fit$logpred)),
              all(is.finite(fit$cov)))
  }
}

run_example <- function(directory, output, mode) {
  if (mode == "replay") {
    reference <- file.path(directory, "reference")
    parameters <- read.csv(file.path(reference, "posterior_parameters.csv"))
    curves <- read.csv(file.path(reference, "volatility_components.csv"))
    write_stock_results(parameters, curves, output)
    stopifnot(all(file.copy(file.path(reference, c("frozen_mesh.csv", "sampling.json")),
                            output, overwrite = TRUE)))
    holdout <- file.path(output, "holdout")
    dir.create(holdout, showWarnings = FALSE)
    comparisons <- list.files(file.path(directory, "holdout", "reference"),
                               pattern = "[.]csv$", full.names = TRUE)
    stopifnot(all(file.copy(comparisons, holdout, overwrite = TRUE)))
    return(invisible(NULL))
  }
  analysis <- environment(run_example)
  sys.source(file.path(directory, "stocks.R"), envir = analysis)
  sys.source(file.path(directory, "holdout", "code", "input.R"), envir = analysis)
  lock <- file.path(output, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Stock fit output is locked.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  config <- ReadStockConfiguration(directory)
  data <- stock_fit_data(directory, output, mode)
  paths <- readRDS(file.path(directory, "data", "initial_paths.rds"))
  CompileStockSampler(directory, output)

  if (mode == "smoke") {
    advance <- function(iterations) {
      file <- ExtendStockChain(1L, iterations, config, data, paths, output, data$input_id)
      readRDS(file)$checkpoint
    }
    checkpoint <- file.path(output, "chain01.rds")
    if (!file.exists(checkpoint) || readRDS(checkpoint)$checkpoint$iteration <= 10L) {
      stopifnot(advance(10L)$iteration == 10L)
    }
    continued <- advance(20L)
    stopifnot(continued$iteration == 20L)
    check_stock_refresh(data)
    check_stock_forecasts(directory, output, data, continued)
    cat("Stock path updates, rate-50 prior and checkpoint checks, and both forecasters passed.\n")
    if (data$input_id == "synthetic") cat("The stock smoke run used synthetic returns.\n")
    return(invisible(NULL))
  }

  started <- proc.time()[["elapsed"]]
  files <- run_chains(1:4, ExtendStockChain, endpoint = 60000L, configuration = config,
                     data = data, initial.paths = paths, output.dir = output, input_id = data$input_id)
  chains <- lapply(files, readRDS)
  stopifnot(all(vapply(chains, function(chain) {
    chain$checkpoint$iteration == 60000L && nrow(chain$draws) == 10000L &&
      nrow(chain$integral.draws) == 200L
  }, logical(1))))
  parameters <- stock_parameter_table(chains, colnames(data$y))
  curves <- stock_volatility_curves(chains, data)
  write_stock_results(parameters, curves, output)
  meshes <- do.call(cbind, lapply(chains, `[[`, "mesh"))
  write.csv(data.frame(component = config$latent.labels, meshes),
            file.path(output, "frozen_mesh.csv"), row.names = FALSE)
  jsonlite::write_json(list(warmup = config$warmup, sweeps_per_chain = 60000L,
                            wall_seconds = proc.time()[["elapsed"]] - started,
                            cpu_seconds = sum(vapply(chains, `[[`, numeric(1), "worker.cpu.seconds"))),
                       file.path(output, "sampling.json"), auto_unbox = TRUE, pretty = TRUE)
}
