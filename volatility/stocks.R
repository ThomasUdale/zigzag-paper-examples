ReadStockConfiguration <- function(example.dir) {
  configuration <- jsonlite::fromJSON(
    file.path(example.dir, "configuration.json"), simplifyMatrix = FALSE
  )
  stopifnot(configuration$invariant.power == 1.5,
            configuration$invariant.family == "exponential_power",
            configuration$speed == 10, configuration$refresh.rate == 25,
            configuration$target.acceptance == .44,
            configuration$parameter.every == 5,
            identical(configuration$prior.mu.levels, c(.4, rep(.04, 4))),
            all(configuration$prior.mu.sd == 2),
            configuration$prior.rho.shape == 2,
            configuration$prior.rho.rate == 2,
            configuration$initial.mu.proposal.sd == .15,
            configuration$initial.log.rho.proposal.sd == .05,
            configuration$initial.loading.proposal.sd == .08)
  return(configuration)
}

CompileStockSampler <- function(example.dir, output.dir) {
  cache <- file.path(output.dir, "cache")
  dir.create(cache, showWarnings = FALSE)
  Rcpp::sourceCpp(file.path(example.dir, "src", "stocks.cpp"),
                  cacheDir = cache,
                  env = environment(CompileStockSampler),
                  showOutput = FALSE, verbose = FALSE)
  return(invisible(NULL))
}

CreateStockInitialState <- function(configuration, initial.paths, chain) {
  loadings <- configuration$initial.loadings[[chain]]
  loadings <- loadings / sqrt(sum(loadings * loadings))
  if (loadings[1] < 0) {
    loadings <- -loadings
  }
  return(list(
    mu = log(configuration$initial.mu.levels[[chain]]) +
      configuration$initial.mu.offsets[chain],
    rho = configuration$initial.rho[[chain]],
    b = loadings,
    paths = initial.paths[[chain]]
  ))
}
