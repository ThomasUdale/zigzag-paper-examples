mixture_parameter_names <- c(
  "left_mean_x", "left_mean_y", "right_mean_x", "right_mean_y",
  "left_cov_xx", "left_cov_xy", "left_cov_yy",
  "right_cov_xx", "right_cov_xy", "right_cov_yy", "left_weight", "refresh"
)

algorithm2_forecast <- function(
    posterior, directory, gp_fit, n_paths = 4000L, n_saddle = 10000L,
    seed = 36937001L, max_parameter_draws = 200L) {
  parameter_names <- mixture_parameter_names
  posterior <- as.data.frame(posterior)
  if (!nrow(posterior) || !all(parameter_names %in% names(posterior))) {
    stop("Supply post-warmup draws with columns: ", paste(parameter_names, collapse = ", "))
  }
  stopifnot(all(vapply(posterior[parameter_names], is.numeric, logical(1))),
            all(is.finite(as.matrix(posterior[parameter_names]))),
            all(posterior$left_weight > 0 & posterior$left_weight < 1),
            all(posterior$refresh > 0))
  valid_count <- function(x, minimum) {
    length(x) == 1L && is.finite(x) && x >= minimum && x == as.integer(x)
  }
  stopifnot(valid_count(n_paths, 2L), valid_count(n_saddle, 0L),
            valid_count(max_parameter_draws, 1L),
            valid_count(seed, 0L), seed <= .Machine$integer.max - 1000L)
  if (n_saddle == 1L) stop("Use n_saddle = 0 or at least two saddle draws.")

  # Spread the simulator's parameter configurations through the retained chain.
  configs <- min(nrow(posterior), max_parameter_draws, n_paths,
                 if (n_saddle > 0L) n_saddle else Inf)
  selected <- floor((seq_len(configs) - .5) * nrow(posterior) / configs) + 1L
  covariance <- function(xx, xy, yy) matrix(c(xx, xy, xy, yy), 2L)
  draw_parameters <- lapply(selected, function(j) {
    p <- posterior[j, ]
    covariances <- list(covariance(p$left_cov_xx, p$left_cov_xy, p$left_cov_yy),
                        covariance(p$right_cov_xx, p$right_cov_xy, p$right_cov_yy))
    invisible(lapply(covariances, chol))
    list(means = rbind(c(p$left_mean_x, p$left_mean_y), c(p$right_mean_x, p$right_mean_y)),
         covariances = covariances, weight = p$left_weight, refresh = p$refresh)
  })

  stopifnot(length(gp_fit$mean) == 2L, all(is.finite(gp_fit$mean)),
            length(gp_fit$range) == 2L, all(is.finite(gp_fit$range)),
            all(gp_fit$range > 0), length(gp_fit$covariance) == 2L)
  invisible(lapply(gp_fit$covariance, chol))

  starts <- readRDS(file.path(directory, "data", "forecast-starts.rds"))
  reference <- readRDS(file.path(directory, "data", "diffusion-reference.rds"))
  horizons <- c(1L, 3L, 5L)
  statistics <- c("probability", "mean_x", "mean_y")
  stopifnot(identical(starts$id, seq_len(40L)), length(reference) == nrow(starts),
            all(vapply(reference, function(x) {
              identical(dim(x), c(length(horizons), length(statistics))) &&
                identical(colnames(x), statistics) && all(is.finite(x))
            }, logical(1))))

  true_means <- rbind(c(-1.40, -.85), c(1.50, .95))
  true_cov <- list(covariance(.62, .26, .50), covariance(.54, -.21, .60))
  true_weight <- .64
  diffusivity <- .5
  simulation_step <- .005
  dt <- .25
  speed <- 5
  positions <- as.matrix(starts[c("x0", "y0")])
  initial_matrix <- function(x, n) matrix(rep(x, each = n), ncol = 2L)
  precision <- lapply(true_cov, solve)
  factors <- lapply(true_cov, chol)
  log_normal <- function(x, component) {
    residual <- forwardsolve(t(factors[[component]]), t(sweep(x, 2L, true_means[component, ], "-")))
    -.5 * colSums(residual^2) - sum(log(diag(factors[[component]])))
  }
  left_log_odds <- function(x) {
    qlogis(true_weight) + log_normal(x, 1L) - log_normal(x, 2L)
  }
  gg_stats <- function(x) c(probability = mean(left_log_odds(x) > 0),
                           mean_x = mean(x[, 1L]), mean_y = mean(x[, 2L]))
  sim_zz <- function(start, n, param) {
    simulate_zigzag(initial_matrix(start, n), param$means, param$covariances,
      param$weight, param$refresh, speed, dt, as.integer(max(horizons) / dt))
  }
  zz_counts <- function(n) {
    count <- rep(n %/% configs, configs)
    if (n %% configs) {
      extra <- sample.int(configs, n %% configs)
      count[extra] <- count[extra] + 1L
    }
    count
  }

  # Keep this helper reproducible without changing the caller's RNG state.
  rng_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) rng_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(rng_kind))
    if (had_seed) {
      assign(".Random.seed", rng_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set_seed <- function(offset) set.seed(seed + offset, kind = "Mersenne-Twister",
                                        normal.kind = "Inversion", sample.kind = "Rejection")

  forecast_one <- function(j) {
    x0 <- positions[j, ]
    set_seed(j)
    counts <- zz_counts(n_paths)
    zz_at_horizon <- as.integer(horizons / dt) + 1L
    posterior_component_stats <- lapply(seq_len(configs), function(k) {
      curve <- sim_zz(x0, counts[k], draw_parameters[[k]])
      t(vapply(zz_at_horizon, function(h) {
        gg_stats(cbind(curve$x[, h], curve$y[, h]))
      }, setNames(numeric(3L), statistics)))
    })
    # Equal posterior weight per selected draw, even when path counts differ.
    zz <- Reduce("+", posterior_component_stats) / configs
    set_seed(100L + j)
    curve <- bivariate_gp_draw(gp_fit, x0, max(horizons), n_paths,
                                       interval = 1, noise = 0)
    gp <- t(vapply(horizons + 1L, function(h) {
      gg_stats(cbind(curve$x[, h], curve$y[, h]))
    }, setNames(numeric(3L), statistics)))
    data <- do.call(rbind, Map(function(f, name) {
      error <- f - reference[[j]]
      data.frame(
        start = starts$id[j], x0 = x0[1], y0 = x0[2], group = starts$group[j],
        horizon = horizons, model = name,
        probability = f[, "probability"], mean_x = f[, "mean_x"], mean_y = f[, "mean_y"],
        reference_probability = reference[[j]][, "probability"],
        reference_mean_x = reference[[j]][, "mean_x"], reference_mean_y = reference[[j]][, "mean_y"],
        probability_squared_error = error[, "probability"]^2,
        endpoint_squared_error = rowSums(error[, c("mean_x", "mean_y"), drop = FALSE]^2)
      )
    }, list(zz, gp), c("Algorithm 2 Zig-Zag", "Single GP")))
    data
  }
  forecasts <- run_chains(seq_len(nrow(starts)), forecast_one)
  by_start <- do.call(rbind, forecasts)
  rmse <- aggregate(cbind(probability_squared_error, endpoint_squared_error) ~ horizon + model,
                    by_start, mean)
  rmse$left_rmse_pp <- 100 * sqrt(rmse$probability_squared_error)
  rmse$endpoint_rmse <- sqrt(rmse$endpoint_squared_error)
  rmse$n_starts <- nrow(starts)

  saddle <- NULL
  if (n_saddle > 0L) {
    stationary <- function(p) {
      drop(solve(p * precision[[1L]] + (1 - p) * precision[[2L]],
                 p * precision[[1L]] %*% true_means[1L, ] +
                   (1 - p) * precision[[2L]] %*% true_means[2L, ]))
    }
    p <- uniroot(function(p) left_log_odds(matrix(stationary(p), nrow = 1L)) - qlogis(p),
                 c(.1, .9), tol = 1e-12)$root
    x0 <- stationary(p)
    g1 <- drop(precision[[1L]] %*% (true_means[1L, ] - x0))
    g2 <- drop(precision[[2L]] %*% (true_means[2L, ] - x0))
    hessian <- -p * precision[[1L]] - (1 - p) * precision[[2L]] + p * (1 - p) * tcrossprod(g1 - g2)
    eigenvalues <- eigen(hessian, symmetric = TRUE, only.values = TRUE)$values
    stopifnot(max(abs(p * g1 + (1 - p) * g2)) < 1e-9,
              min(eigenvalues) < 0, max(eigenvalues) > 0)
    set_seed(301L)
    d <- simulate_langevin(initial_matrix(x0, n_saddle), true_means, true_cov, true_weight,
                                   diffusivity, max(horizons), 1L, simulation_step)
    set_seed(302L)
    counts <- zz_counts(n_saddle)
    zz <- do.call(rbind, lapply(seq_len(configs), function(k) {
      f <- sim_zz(x0, counts[k], draw_parameters[[k]])
      cbind(x = f$x[, ncol(f$x)], y = f$y[, ncol(f$y)])
    }))
    saddle <- list(position = x0, horizon = max(horizons),
        diffusion = cbind(x = d$x[, 2L], y = d$y[, 2L]),
        zigzag = zz, zigzag_weights = rep(1 / (counts * configs), counts),
        gp = bivariate_gp_moments(gp_fit, x0, max(horizons)))
  }
  list(by_start = by_start, rmse = rmse, saddle = saddle,
       settings = list(horizons = horizons, starts = starts, paths_per_model_and_start = n_paths,
          posterior_rows = selected, diffusion_paths_per_start = 10000L, seed = seed))
}
