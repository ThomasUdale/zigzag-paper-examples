# Gaussian-invariant marked Cox benchmark at fixed bridge duration.
make_precision <- function(dimension, covariance) {
  if (covariance == "diagonal") return(diag(dimension))
  set.seed(28031000L + dimension)
  rotation <- qr.Q(qr(matrix(rnorm(dimension * dimension), dimension, dimension)))
  spectrum <- seq(.55, 1.45, length.out = dimension)
  precision <- tcrossprod(sweep(rotation, 2L, sqrt(spectrum), "*"))
  precision <- precision / tcrossprod(sqrt(diag(precision)))
  diag(precision) <- 1
  precision
}

read_scaling_plan <- function(directory, study) {
  recorded <- read.csv(file.path(directory, "reference", paste0(study, ".csv")),
                       colClasses = c(scenario = "character"))
  if (study == "dimension-joint") {
    recorded <- subset(recorded, scenario == "D")
    recorded$method <- ifelse(recorded$covariance == "diagonal", "diagonal_joint", "full_joint")
  }
  recorded
}

time_sweep <- function(setting, precision, warmup) {
  dimension <- setting$D
  horizon <- setting$T
  gamma <- setting$gamma
  beta <- setting$beta
  duration <- setting$block_duration
  factor <- chol(precision)
  log_scale <- log(setting$mean_cox_rate) - .5 * beta^2 * diag(chol2inv(factor))

  set.seed(setting$data_seed)
  initial <- drop(backsolve(factor, rnorm(dimension)))
  data <- cox_generate_data(initial, precision, log_scale, beta, gamma, horizon)
  coordinate <- setting$method == "full_coordinate"
  sweeps <- setting$timed_sweeps
  set.seed(setting$data_seed + 20000L)
  result <- cox_timed_sweeps(data$initial, data$switches, data$observations,
                             precision, log_scale, beta, gamma, horizon, duration,
                             sweeps = sweeps, warmup = warmup, coordinate_updates = coordinate)
  cells <- round(horizon / (duration / 2))
  proposals <- (cells + 1) * if (coordinate) dimension else 1
  stopifnot(result$timed_sweeps == sweeps, result$proposed == proposals * sweeps,
            result$elapsed_seconds > 0, result$accepted <= result$proposed,
            result$moved <= result$accepted, result$endpoint_error < 1e-8,
            result$observations == sum(lengths(data$observations)), result$rate_terms > 0,
            result$diagonal == (setting$covariance == "diagonal"),
            result$coordinate_updates == coordinate)

  exposure <- dimension * horizon
  data.frame(
    setting, elapsed_seconds = result$elapsed_seconds, wall_seconds = result$wall_seconds,
    seconds_per_sweep = result$elapsed_seconds / sweeps, proposals_per_sweep = proposals,
    rate_terms_per_sweep = result$rate_terms / sweeps, acceptance = result$accepted / result$proposed,
    move_rate = result$moved / result$proposed,
    observed_events_per_time_and_coordinate = result$observations / exposure,
    initial_switches_per_time_and_coordinate = result$switches_initial / exposure,
    final_switches_per_time_and_coordinate = result$switches_final / exposure,
    maximum_endpoint_error = result$endpoint_error
  )
}

benchmark_scaling <- function(reference, study) {
  keys <- c("scenario", "covariance", "T", "D", "repeat_id", "data_seed", "method",
            "timed_sweeps", "block_duration", "gamma", "beta", "mean_cox_rate")
  settings <- reference[keys]
  warmup <- if (study == "dimension-joint") 2L else 1L
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  models <- unique(settings[c("D", "covariance")])
  model_key <- function(dimension, covariance) paste(dimension, covariance)
  precision <- Map(make_precision, models$D, models$covariance)
  names(precision) <- model_key(models$D, models$covariance)

  # One process, in random order. Use the recorded sweep count for each
  # replicate so work counts can be compared directly with the draft.
  set.seed(27310000L)
  order <- sample.int(nrow(settings))
  rows <- vector("list", length(order))
  for (index in order) {
    setting <- settings[index, ]
    key <- model_key(setting$D, setting$covariance)
    rows[[index]] <- time_sweep(setting, precision[[key]], warmup)
    cat(sprintf("%s: %s T=%d D=%d replicate %d, %.3f ms/sweep\n",
                study, setting$method, setting$T, setting$D, setting$repeat_id,
                1000 * rows[[index]]$seconds_per_sweep))
    flush.console()
  }
  do.call(rbind, rows)
}

summarize_scaling <- function(timings, output) {
  medians <- aggregate(
    cbind(seconds_per_sweep, rate_terms_per_sweep, acceptance, move_rate) ~
      scenario + covariance + method + D + T, timings, median
  )
  slopes <- do.call(rbind, lapply(split(medians, medians$method), function(data) {
    axis <- data$scenario[1L]
    size <- data[[axis]]
    data$size <- size
    largest <- size %in% tail(sort(size), 4L)
    reference <- c(diagonal_joint = 1, full_joint = 2, full_coordinate = 3)
    slope <- function(fit) unname(coef(fit)[2L])
    data.frame(
      scenario = axis, covariance = data$covariance[1L], method = data$method[1L],
      order_reference = if (axis == "T") 1 else unname(reference[data$method[1L]]),
      elapsed_slope_all = slope(lm(log(seconds_per_sweep) ~ log(size), data)),
      elapsed_slope_largest_four = slope(lm(log(seconds_per_sweep) ~ log(size), data[largest, ])),
      work_slope_largest_four = slope(lm(log(rate_terms_per_sweep) ~ log(size), data[largest, ]))
    )
  }))
  write.csv(medians, file.path(output, "medians.csv"), row.names = FALSE)
  write.csv(slopes, file.path(output, "slopes.csv"), row.names = FALSE)
}

run_example <- function(directory, output, mode) {
  studies <- c("time", "dimension-joint", "dimension-three-way")
  analysis <- environment(run_example)
  if (mode != "replay") {
    cache <- file.path(output, "cache")
    dir.create(cache, showWarnings = FALSE)
    for (file in c("cox-data.cpp", "cox-kernel.cpp")) {
      Rcpp::sourceCpp(file.path(directory, file), cacheDir = cache, env = analysis)
    }
    lock <- file.path(output, ".running")
    if (!dir.create(lock, showWarnings = FALSE)) stop("Scaling output is locked.")
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  }
  if (mode != "smoke") {
    sys.source(file.path(directory, "plot-scaling.R"), envir = analysis)
    sys.source(file.path(directory, "plot-scaling-D-three-way.R"), envir = analysis)
  }
  for (study in studies) {
    reference <- read_scaling_plan(directory, study)
    if (mode == "smoke") {
      reference <- subset(reference, repeat_id == 1 & T == min(T) & D == min(D))
    }
    timings <- if (mode == "replay") reference else benchmark_scaling(reference, study)
    destination <- file.path(output, study)
    dir.create(destination, showWarnings = FALSE)
    write.csv(timings, file.path(destination, "timings.csv"), row.names = FALSE)
    if (mode == "smoke") {
      stopifnot(isTRUE(all.equal(reference$rate_terms_per_sweep, timings$rate_terms_per_sweep,
                                 tolerance = 1e-12)))
      cat("Work counts match the archived", study, "settings.\n")
      next
    }
    summarize_scaling(timings, destination)
    if (study == "dimension-joint") {
      draw_joint_dimension(timings, output)
    } else {
      draw_three_way(timings, output)
    }
  }
}
