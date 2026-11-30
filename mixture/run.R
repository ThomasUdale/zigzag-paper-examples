# The ordered two-component mixture model and Algorithm 2 coordinate sweeps.
mixture_settings <- list(
  horizon = 1000, observation_interval = 1, generator_interval = .25,
  generator_step = .005, noise = .14, speed = 5, reference_rate = 25,
  warmup = 1200L, retained = 8000L, chains = 4L, cell_length = .25,
  mesh_target = .44, parameter_target = .234,
  refresh_prior = list(shape = 0.81138861271839025, rate = 0.039097787434124252)
)

generate_mixture_data <- function(settings) {
  means <- rbind(c(-1.40, -.85), c(1.50, .95))
  covariances <- list(matrix(c(.62, .26, .26, .50), 2L),
                      matrix(c(.54, -.21, -.21, .60), 2L))
  weight <- .64
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(36931001L)
  component <- if (runif(1L) < weight) 1L else 2L
  start <- matrix(means[component, ], 1L) +
    matrix(rnorm(2L), 1L) %*% chol(covariances[[component]])

  # Generate the entire original trajectory before selecting observations so
  # the random numbers for both measurement-noise columns stay in order.
  simulation <- simulate_langevin(start, means, covariances, weight, .5,
                                  settings$generator_interval, 7200L,
                                  settings$generator_step)
  latent <- cbind(c(simulation$x), c(simulation$y))
  observed <- latent + matrix(rnorm(length(latent), sd = settings$noise), ncol = 2L)
  times <- seq(0, settings$horizon, by = settings$observation_interval)
  index <- 1L + as.integer(round(times / settings$generator_interval))
  list(y = observed[index, , drop = FALSE], times = times)
}

initial_mixture_parameters <- function(y, noise) {
  set.seed(36937999L)
  clusters <- kmeans(y, 2L, nstart = 12L)
  covariances <- lapply(1:2, function(component) {
    covariance <- cov(y[clusters$cluster == component, , drop = FALSE])
    eig <- eigen(covariance, symmetric = TRUE)
    eig$vectors %*% diag(pmax(eig$values - noise^2, .05), 2L) %*% t(eig$vectors)
  })
  algorithm2_parameter_init(list(means = clusters$centers, covariances = covariances,
                                 weight = mean(clusters$cluster == 1L)), refresh = 20)
}

fit_mixture_chain <- function(chain, data, initial, settings, iterations, checkpoint_file = NULL) {
  set.seed(36938000L + chain)
  prior <- algorithm2_parameter_prior()
  refresh_index <- match("log_refresh", names(initial))
  indices <- setdiff(seq_along(initial), refresh_index)
  log_prior <- function(z) {
    sum(dnorm(z[indices], prior$mean[indices], prior$sd[indices], log = TRUE))
  }
  initial_chol <- algorithm2_parameter_chol(scale = sqrt(1800 / settings$horizon))
  initial_chol[refresh_index, refresh_index] <- .0075 * sqrt(1800 / settings$horizon)
  parameters <- initial + drop(rnorm(length(initial), sd = 2) %*% initial_chol)
  model <- algorithm2_parameter_decode(parameters)
  initial_chol <- initial_chol[indices, indices, drop = FALSE]
  proposal_chol <- initial_chol
  proposal_log_scale <- 0
  log_cell_length <- log(settings$cell_length)
  mesh_pairs <- as.integer(round(settings$horizon / (2 * settings$cell_length)))
  path <- algorithm2_initialize(data$y, data$times, settings$speed, settings$reference_rate)
  parameter_names <- names(algorithm2_parameter_trace(model))
  natural <- matrix(NA_real_, iterations, length(parameter_names),
                    dimnames = list(NULL, parameter_names))
  transformed <- matrix(NA_real_, iterations, length(initial))
  trace <- data.frame(
    chain = chain, iteration = seq_len(iterations), warmup = seq_len(iterations) <= settings$warmup,
    parameter_accepted = FALSE, path_proposed = 0, path_accepted = 0, path_moved = 0,
    mesh_pairs = 0L, refresh_events = 0, total_events = 0
  )
  first <- 1L
  first_audited <- 1L
  zero <- algorithm2_quadrature_audit(reset = TRUE)
  prior_audit <- rbind(warmup = zero, retained = zero)
  warmup_audit <- zero
  if (!is.null(checkpoint_file) && file.exists(checkpoint_file)) {
    saved <- readRDS(checkpoint_file)
    stopifnot(identical(saved$settings, settings), identical(saved$iterations, iterations))
    done <- seq_len(saved$iteration)
    first <- saved$iteration + 1L
    # Older checkpoints lack counters. Record the coverage of the resumed audit.
    if (is.null(saved$quadrature_audit)) {
      first_audited <- first
    } else {
      first_audited <- saved$first_audited
      prior_audit <- saved$quadrature_audit
    }
    trace[done, ] <- saved$trace
    natural[done, ] <- saved$natural
    transformed[done, ] <- saved$transformed
    parameters <- saved$parameters
    model <- algorithm2_parameter_decode(parameters)
    model$refresh <- natural[saved$iteration, "refresh"]
    path <- algorithm2_path_restore(saved$path)
    proposal_chol <- saved$proposal_chol
    proposal_log_scale <- saved$proposal_log_scale
    log_cell_length <- saved$log_cell_length
    mesh_pairs <- saved$mesh_pairs
    assign(".Random.seed", saved$rng, envir = .GlobalEnv)
  }
  current_prior <- log_prior(parameters)
  audit <- prior_audit

  for (iteration in seq_len(iterations)[seq_len(iterations) >= first]) {
    # A checkerboard sweep proposes one coordinate at a time. The native
    # acceptance step scores both switching rates along each affected block.
    update <- algorithm2_sweep(path, data$y, data$times, model$means, model$covariances,
                               model$weight, model$refresh, settings$reference_rate,
                               mesh_pairs, settings$noise)
    path <- update$path
    trace$path_proposed[iteration] <- sum(update$proposed)
    trace$path_accepted[iteration] <- sum(update$accepted)
    trace$path_moved[iteration] <- sum(update$moved)
    trace$mesh_pairs[iteration] <- mesh_pairs

    proposal <- parameters
    proposal[indices] <- proposal[indices] + drop(crossprod(proposal_chol, rnorm(length(indices))))
    candidate <- algorithm2_parameter_decode(proposal)
    candidate_prior <- log_prior(proposal)
    if (!is.null(candidate) && is.finite(candidate_prior) &&
        algorithm2_parameter_accept(path, model, candidate, candidate_prior - current_prior,
                                    log(runif(1L)))) {
      parameters <- proposal
      model <- candidate
      current_prior <- candidate_prior
      trace$parameter_accepted[iteration] <- TRUE
    }

    # At each flip, allocate its source to refreshment or the restoring rate.
    # The total exposure to the common refreshment rate is 2 * horizon.
    labels <- algorithm2_refresh_label_count(path, model)
    model$refresh <- rgamma(1L, shape = settings$refresh_prior$shape + labels$refresh,
                            rate = settings$refresh_prior$rate + 2 * settings$horizon)
    parameters[refresh_index] <- log(model$refresh)
    trace$refresh_events[iteration] <- labels$refresh
    trace$total_events[iteration] <- labels$total
    natural[iteration, ] <- algorithm2_parameter_trace(model)
    transformed[iteration, ] <- parameters

    if (iteration <= settings$warmup && iteration %% 50L == 0L) {
      recent <- seq.int(iteration - 49L, iteration)
      gain <- (iteration / 50L)^(-.6)
      proposal_log_scale <- max(-3, min(3, proposal_log_scale +
        gain * (mean(trace$parameter_accepted[recent]) - settings$parameter_target)))
      covariance <- crossprod(initial_chol)
      if (iteration >= 200L) {
        history <- transformed[seq.int(iteration %/% 2L, iteration), indices, drop = FALSE]
        covariance <- .3 * covariance + .7 * (2.38^2 / ncol(history)) * cov(history)
      }
      proposal_chol <- exp(proposal_log_scale) * chol(covariance)
      block_acceptance <- sum(trace$path_accepted[recent]) / sum(trace$path_proposed[recent])
      log_cell_length <- max(log(settings$cell_length / 16), min(log(settings$horizon / 2),
        log_cell_length + 2 * gain * (block_acceptance - settings$mesh_target)))
      mesh_pairs <- max(1L, as.integer(round(settings$horizon / (2 * exp(log_cell_length)))))
    }

    if (iteration == settings$warmup) warmup_audit <- algorithm2_quadrature_audit()
    if (iteration %% 200L == 0L || iteration == iterations) {
      observed <- algorithm2_quadrature_audit()
      warmup <- if (iteration <= settings$warmup) observed else warmup_audit
      audit <- prior_audit + rbind(warmup = warmup, retained = observed - warmup)
      if (!is.null(checkpoint_file)) {
        done <- seq_len(iteration)
        state <- list(settings = settings, iterations = iterations, iteration = iteration,
                      trace = trace[done, ], natural = natural[done, , drop = FALSE],
                      transformed = transformed[done, , drop = FALSE], parameters = parameters,
                      path = algorithm2_path_snapshot(path), proposal_chol = proposal_chol,
                      proposal_log_scale = proposal_log_scale, log_cell_length = log_cell_length,
                      mesh_pairs = mesh_pairs, rng = .Random.seed,
                      first_audited = first_audited, quadrature_audit = audit)
        temporary <- paste0(checkpoint_file, ".tmp")
        saveRDS(state, temporary)
        stopifnot(file.rename(temporary, checkpoint_file))
      }
      cat(sprintf("Mixture chain %d: %d / %d sweeps\n", chain, iteration, iterations))
      flush.console()
    }
  }
  phase_start <- c(1L, settings$warmup + 1L)
  phase_end <- c(min(iterations, settings$warmup), iterations)
  sweeps <- pmax(0L, phase_end - phase_start + 1L)
  audited_sweeps <- pmax(0L, phase_end - pmax(phase_start, first_audited) + 1L)
  audit[audited_sweeps == 0L & sweeps > 0L, ] <- NA_real_
  audit <- data.frame(chain = chain, phase = rownames(audit), sweeps, audited_sweeps,
                      audit, row.names = NULL)
  list(trace = cbind(trace[1:3], natural, trace[-(1:3)]), quadrature_audit = audit)
}

mixture_summaries <- function(traces, settings) {
  parameters <- mixture_parameter_names
  post <- lapply(traces, function(trace) trace[!trace$warmup, parameters])
  draws <- array(NA_real_, dim = c(settings$retained, settings$chains, length(parameters)),
                 dimnames = list(NULL, NULL, parameters))
  for (chain in seq_along(post)) draws[, chain, ] <- as.matrix(post[[chain]])
  diagnostics <- as.data.frame(posterior::summarise_draws(
    posterior::as_draws_array(draws), "mean", "sd", "rhat", "ess_bulk", "ess_tail", "mcse_mean"
  ))
  ess <- coda::effectiveSize(coda::mcmc.list(lapply(post, coda::mcmc)))
  list(posterior = do.call(rbind, post), diagnostics = diagnostics, ess = ess)
}

write_mixture_results <- function(forecast, diagnostics, ess, output) {
  write.csv(forecast$rmse, file.path(output, "rmse.csv"), row.names = FALSE)
  write.csv(forecast$by_start, file.path(output, "forecasts-by-start.csv"), row.names = FALSE)
  write.csv(diagnostics, file.path(output, "diagnostics.csv"), row.names = FALSE)
  write.csv(data.frame(parameter = names(ess), coda_ess = unname(ess),
                       draws_per_chain = mixture_settings$retained),
            file.path(output, "coda-ess.csv"), row.names = FALSE)
  saveRDS(forecast, file.path(output, "forecasts.rds"))
  algorithm2_plot_saddle(forecast$saddle, file.path(output, "forecast-saddle-contours"))
  write_mixture_tables(forecast, diagnostics, ess, output)
}

write_mixture_tables <- function(forecast, diagnostics, ess, output) {
  order <- c(11L, 1:10, 12L)
  means <- diagnostics$mean[order]
  sds <- diagnostics$sd[order]
  coda_ess <- ess[diagnostics$variable[order]]
  true_values <- c(.64, -1.4, -.85, 1.5, .95, .62, .26, .50, .54, -.21, .60)
  labels <- c("w", "(\\mu_1)_1", "(\\mu_1)_2", "(\\mu_2)_1", "(\\mu_2)_2",
              "(\\Sigma_1)_{11}", "(\\Sigma_1)_{12}", "(\\Sigma_1)_{22}",
              "(\\Sigma_2)_{11}", "(\\Sigma_2)_{12}", "(\\Sigma_2)_{22}", "\\gamma")
  gp <- forecast$gp_fit
  gp_labels <- c("m_1", "m_2", "\\ell_1", "\\ell_2",
                 "(B_1)_{11}", "(B_1)_{12}", "(B_1)_{22}",
                 "(B_2)_{11}", "(B_2)_{12}", "(B_2)_{22}")
  gp_values <- c(gp$mean, gp$range, gp$covariance$fast[c(1L, 2L, 4L)],
                   gp$covariance$slow[c(1L, 2L, 4L)])
  gp_rows <- paste0("$", gp_labels, "$ & $",
                    c(sprintf("%.3f", gp_values[1:2]), sprintf("%.2f", gp_values[3:4]),
                      sprintf("%.3f", gp_values[5:10])), "$")
  mean_sd <- c(sprintf("%.3f (%.3f)", head(means, -1), head(sds, -1)),
               sprintf("%.2f (%.2f)", tail(means, 1), tail(sds, 1)))
  rows <- sprintf("        $%s$ & %s & $%s$ & %.2f & %s \\\\",
                  labels, c(sprintf("$%.3f$", true_values), "--"),
                  mean_sd, coda_ess, c(gp_rows, " & ", " & "))
  writeLines(rows, file.path(output, "parameter-rows.tex"))
  zz <- subset(forecast$rmse, model == "Algorithm 2 Zig-Zag")
  gp <- subset(forecast$rmse, model == "Single GP")
  stopifnot(identical(zz$horizon, gp$horizon))
  rows <- sprintf("        %d & %.2f & %.2f & %.3f & %.3f \\\\", zz$horizon,
                  zz$left_rmse_pp, gp$left_rmse_pp, zz$endpoint_rmse, gp$endpoint_rmse)
  writeLines(rows, file.path(output, "rmse-rows.tex"))
}

run_example <- function(directory, output, mode) {
  analysis <- environment(run_example)
  sys.source(file.path(directory, "plot.R"), envir = analysis)
  reference <- file.path(directory, "reference")
  if (mode == "replay") {
    forecast <- readRDS(file.path(reference, "forecasts.rds"))
    diagnostics <- read.csv(file.path(reference, "diagnostics.csv"))
    ess <- read.csv(file.path(reference, "coda-ess.csv"))
    write_mixture_results(forecast, diagnostics, setNames(ess[[2L]], ess[[1L]]), output)
    names <- c("mesh-summary.csv", "coda-ess-history.csv")
    stopifnot(all(file.copy(file.path(reference, names), output, overwrite = TRUE)))
    return(invisible(NULL))
  }

  for (name in c("algorithm2-parameters.R", "algorithm2-forecast.R", "gp.R")) {
    sys.source(file.path(directory, name), envir = analysis)
  }
  cache <- file.path(output, "cache")
  dir.create(cache, showWarnings = FALSE)
  for (name in c("paths.cpp", "bridge.cpp", "gp.cpp")) {
    Rcpp::sourceCpp(file.path(directory, name), cacheDir = cache, env = analysis)
  }
  lock <- file.path(output, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Bivariate mixture output is locked.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  settings <- mixture_settings
  data <- generate_mixture_data(settings)
  observations <- data.frame(time = data$times, y1 = data$y[, 1L], y2 = data$y[, 2L])
  write.csv(observations, file.path(output, "observations.csv"), row.names = FALSE)
  initial <- initial_mixture_parameters(data$y, settings$noise)
  iterations <- if (mode == "smoke") 20L else settings$warmup + settings$retained
  chains <- if (mode == "smoke") 1L else seq_len(settings$chains)
  fits <- run_chains(chains, function(chain) {
    file <- if (mode == "fit") file.path(output, sprintf("chain-%02d.rds", chain)) else NULL
    fit_mixture_chain(chain, data, initial, settings, iterations, file)
  })
  traces <- lapply(fits, `[[`, "trace")
  audit <- do.call(rbind, lapply(fits, `[[`, "quadrature_audit"))
  write.csv(audit, file.path(output, "quadrature-audit.csv"), row.names = FALSE)
  gp <- fit_bivariate_gp(data$y, settings$observation_interval, settings$noise)
  stopifnot(gp$convergence == 0L)
  if (mode == "smoke") {
    expected <- read.csv(file.path(reference, "warmup-chain-01.csv"))
    stopifnot(isTRUE(all.equal(traces[[1L]], expected, tolerance = 1e-11)),
              sum(audit$audited_sweeps) == iterations,
              audit$path_decisions[1L] > 0L, audit$parameter_decisions[1L] == iterations,
              all(audit$integration_calls == 2 * (audit$path_fallbacks + audit$parameter_fallbacks)))
    comparison <- algorithm2_forecast(traces[[1L]], directory, gp, n_paths = 12L,
                                      n_saddle = 0L, max_parameter_draws = 6L)
    stopifnot(nrow(comparison$by_start) == 240L, all(is.finite(comparison$rmse$endpoint_rmse)))
    cat("First 20 bivariate Zig-Zag sweeps match the published chain. GP fit and forecasts passed.\n")
    return(invisible(NULL))
  }

  summary <- mixture_summaries(traces, settings)
  write.csv(do.call(rbind, traces), file.path(output, "trace.csv"), row.names = FALSE)
  forecast <- algorithm2_forecast(summary$posterior, directory, gp)
  forecast$gp_fit <- gp
  write_mixture_results(forecast, summary$diagnostics, summary$ess, output)
}
