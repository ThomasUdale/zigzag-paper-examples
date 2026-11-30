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
  invisible(TRUE)
}
