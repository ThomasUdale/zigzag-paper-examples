TestCoxIntensitySchedule <- function(config) {
  data <- list(T = 8, events = c(.7, 2.3, 5.1, 7.6), grid = seq(0, 8, by = .125))
  interval <- config$intensity_save_interval
  expected <- config$warmup + interval * 1:2
  for (method in c("zigzag", "diffusion")) {
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    set.seed(199601L)
    theta <- GetCoxInitialTheta("ou", 1L)
    warm <- AdvanceCoxChunk(data, "ou", method, theta, config$warmup, 4L,
                            output.rng = parallel::nextRNGStream(.Random.seed),
                            intensity.interval = interval)
    stopifnot(nrow(warm$intensity_draws) == 0L)
    sampling.rng <- .Random.seed
    sparse <- AdvanceCoxChunk(data, "ou", method, theta, 2L * interval, 4L,
                              warm$checkpoint, intensity.interval = interval)
    final.rng <- .Random.seed
    assign(".Random.seed", sampling.rng, envir = .GlobalEnv)
    dense <- AdvanceCoxChunk(data, "ou", method, theta, 2L * interval, 4L,
                             warm$checkpoint, intensity.interval = config$parameter_save_interval)
    state <- if (method == "zigzag") "path" else "state"
    stopifnot(identical(sparse$draws, dense$draws),
              identical(sparse$saved_iterations, dense$saved_iterations),
              identical(sparse$checkpoint[[state]], dense$checkpoint[[state]]),
              identical(.Random.seed, final.rng),
              identical(as.integer(sparse$intensity_iterations), as.integer(expected)),
              nrow(sparse$intensity_draws) == 2L,
              nrow(dense$intensity_draws) == nrow(dense$draws),
              all(is.finite(sparse$intensity_draws)))
    assign(".Random.seed", sampling.rng, envir = .GlobalEnv)
    first <- AdvanceCoxChunk(data, "ou", method, theta, interval - 3L, 4L,
                             warm$checkpoint, intensity.interval = interval)
    second <- AdvanceCoxChunk(data, "ou", method, theta, interval + 3L, 4L,
                               first$checkpoint, intensity.interval = interval)
    stopifnot(nrow(first$intensity_draws) == 0L,
              identical(second$intensity_iterations, sparse$intensity_iterations),
              identical(second$intensity_draws, sparse$intensity_draws),
              identical(second$checkpoint, sparse$checkpoint),
              identical(.Random.seed, final.rng))
  }
  cat("Cox: intensity output follows its own schedule and preserves the inference RNG.\n")
}

TestCox <- function(directory) {
  # Check fixed inputs and exact continuation of native transitions.
  config <- ReadCoxConfig(directory)
  for (index in seq_len(nrow(config$fits))) {
    group <- config$fits[index, , drop = FALSE]
    data <- readRDS(file.path(directory, "data",
                              paste0(group$model, "_diffusion_data.rds")))
    expected <- if (group$model == "ou") {
      561L
    } else {
      187L
    }
    stopifnot(data$T == 400, length(data$events) == expected,
              length(data$grid) == 3201L, all(diff(data$events) > 0),
              all(data$events > 0 & data$events < 400))
    theta <- GetCoxInitialTheta(group$model, 1L)
    RNGkind("L'Ecuyer-CMRG")
    set.seed(as.integer(group$seed.base + 1L))
    sampling.rng <- .Random.seed
    output.rng <- parallel::nextRNGStream(sampling.rng)
    whole <- AdvanceCoxChunk(data, group$model, group$method, theta, 20L,
                             group$initial.mesh, output.rng = output.rng)
    whole.rng <- .Random.seed
    assign(".Random.seed", sampling.rng, envir = .GlobalEnv)
    first <- AdvanceCoxChunk(data, group$model, group$method, theta, 7L,
                             group$initial.mesh, output.rng = output.rng)
    second <- AdvanceCoxChunk(data, group$model, group$method, theta, 13L,
                              group$initial.mesh,
                              checkpoint = first$checkpoint)
    stopifnot(identical(whole$checkpoint, second$checkpoint),
              identical(.Random.seed, whole.rng),
              all(is.finite(whole$checkpoint$theta)))
    counts <- GetCoxCounts(whole$diagnostics, group$method)
    stopifnot(counts[1] > 0, counts[2] >= 0, counts[2] <= counts[1])
  }
  gamma <- -1.61
  sigma <- .4
  position <- c(-2, -.5, 0, 1, 3)
  shift <- .73
  original <- exp(gamma + sigma * position)
  translated <- exp(gamma - sigma * shift + sigma * (position + shift))
  stopifnot(max(abs(original - translated)) < 1e-14)
  cat("Cox: fixed inputs and all four continuation checks passed.\n")
  TestCoxIntensitySchedule(config)
  invisible(TRUE)
}
