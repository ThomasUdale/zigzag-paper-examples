LoadCoxKernels <- function(directory, output) {
  # Compile the fixed native kernels into the caller's R session.
  cache <- file.path(output, "cache")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  for (name in c("zigzag.cpp", "diffusion_mh.cpp", "simulate_data.cpp")) {
    Rcpp::sourceCpp(file.path(directory, "src", name), cacheDir = cache,
                    env = environment(LoadCoxKernels),
                    showOutput = FALSE, verbose = FALSE)
  }
  invisible(NULL)
}

ReadCoxConfig <- function(directory) {
  # Read the single configuration that produced the manuscript results.
  jsonlite::fromJSON(file.path(directory, "configuration.json"))
}

WriteCoxCheckpoint <- function(value, path) {
  # Replace a checkpoint only after the complete new file is saved.
  temporary <- paste0(path, ".tmp")
  saveRDS(value, temporary, compress = FALSE)
  if (!file.rename(temporary, path)) {
    stop("Cannot replace checkpoint: ", path)
  }
  invisible(NULL)
}

GetCoxInitialTheta <- function(model, chain) {
  # Return the original independently dispersed parameter starts.
  if (model == "ou") {
    return(c(mu = c(-1.5, 1.5, -.5, .5)[chain],
             rho = c(.03, .12, .08, .2)[chain], sigma = .2))
  }
  c(gamma = c(-2, -.5, -2.5, -1.2)[chain],
    sigma = c(.25, .6, .8, .4)[chain])
}

GetCoxCounts <- function(diagnostics, method) {
  # Extract cumulative path proposal and acceptance counts.
  if (is.null(diagnostics)) {
    return(c(0, 0))
  }
  if (method == "zigzag") {
    return(c(diagnostics$attempts, diagnostics$accepted))
  }
  c(diagnostics[["block_updates"]], diagnostics[["block_accepted"]])
}

AdvanceCoxChunk <- function(data, model, method, theta, steps, mesh,
                            checkpoint = NULL, output.rng = NULL, intensity.interval = 250L) {
  # Apply the reported native sampler for a single fixed-schedule chunk.
  if (method == "zigzag") {
    return(SampleCoxZigZag(data$events, data$T, model == "ou", theta,
                        data$grid, as.integer(steps), as.integer(mesh),
                        checkpoint, intensity_interval = intensity.interval))
  }
  parameters <- if (model == "ou") {
    theta[c("mu", "rho")]
  } else {
    theta
  }
  SampleCoxDiffusion(model, data$T, data$events, data$grid,
                         unname(parameters), as.integer(steps),
                         as.integer(mesh), checkpoint, output.rng,
                         intensity_interval = intensity.interval)
}

RunCoxChain <- function(directory, output, group, chain, config) {
  # Resume one of the original chains through its published cutoff.
  model <- group$model
  method <- group$method
  folder <- file.path(output, paste0(group$name, "_chain", chain))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  file <- file.path(folder, "checkpoint.rds")
  data.file <- file.path(directory, "data",
                         paste0(model, "_diffusion_data.rds"))
  data <- readRDS(data.file)
  if (file.exists(file)) {
    run <- readRDS(file)
    if (!identical(run$config$schema, config$schema)) {
      stop("Use a fresh output directory for Cox timings with the new intensity schedule.")
    }
    stopifnot(identical(run$config, config), run$group == group$name,
              run$chain == chain, run$iteration <= group$sweeps,
              run$data.md5 == unname(tools::md5sum(data.file)))
    assign(".Random.seed", run$rng, envir = .GlobalEnv)
  } else {
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    set.seed(as.integer(group$seed.base + chain))
    parameters <- if (model == "ou") {
      c("mu", "rho")
    } else {
      c("gamma", "sigma")
    }
    maximum.mesh <- if (method == "zigzag") {
      400L
    } else {
      NA_integer_
    }
    run <- list(config = config, group = group$name, chain = chain,
                iteration = 0L, engine = NULL, diagnostics = NULL,
                rng = .Random.seed, mesh = group$initial.mesh,
                maximum.mesh = maximum.mesh,
                output.rng = parallel::nextRNGStream(.Random.seed),
                draws = matrix(numeric(), 0, 2,
                               dimnames = list(NULL, parameters)),
                iterations = integer(), intensity.iterations = integer(),
                mesh.history = data.frame(), chunks = character(),
                cpu.seconds = 0, elapsed.seconds = 0,
                data.md5 = unname(tools::md5sum(data.file)))
  }
  theta <- GetCoxInitialTheta(model, chain)
  while (run$iteration < group$sweeps) {
    begin <- run$iteration
    adapting <- begin >= 3000L && begin < 10000L
    boundaries <- c(group$sweeps, 3000L, 5000L, 7500L, 10000L)
    boundary <- min(boundaries[boundaries > begin])
    step <- if (adapting) {
      25L
    } else if (begin < 10000L) {
      250L
    } else {
      5000L
    }
    steps <- as.integer(min(step, boundary - begin))
    before <- GetCoxCounts(run$diagnostics, method)
    mesh <- run$mesh
    output.rng <- if (is.null(run$engine)) {
      run$output.rng
    } else {
      NULL
    }
    tick <- proc.time()
    fit <- AdvanceCoxChunk(data, model, method, theta, steps, mesh,
                           run$engine, output.rng, config$intensity_save_interval)
    used <- proc.time() - tick
    run$cpu.seconds <- run$cpu.seconds +
        unname(used["user.self"] + used["sys.self"])
    run$elapsed.seconds <- run$elapsed.seconds + unname(used["elapsed"])
    end <- as.integer(fit$checkpoint$iteration)
    stopifnot(end == begin + steps, all(is.finite(fit$draws)),
              all(is.finite(fit[["intensity_draws"]])))
    if (method == "diffusion" && is.na(run$maximum.mesh)) {
      run$maximum.mesh <- floor((length(fit$checkpoint$state$tau) - 1) / 2)
    }
    delta <- GetCoxCounts(fit$diagnostics, method) - before
    acceptance <- delta[2] / delta[1]
    stopifnot(is.finite(acceptance))
    if (adapting && end < 10000L) {
      if (acceptance > .46) {
        run$mesh <- max(4L, mesh - 1L)
      } else if (acceptance < .42) {
        run$mesh <- min(run$maximum.mesh, mesh + 1L)
      }
    }
    run$mesh.history <- rbind(run$mesh.history,
        data.frame(begin = begin, end = end, mesh = mesh,
                   next.mesh = run$mesh, acceptance = acceptance))
    run$iteration <- end
    run$engine <- fit$checkpoint
    run$diagnostics <- fit$diagnostics
    run$rng <- .Random.seed
    if (nrow(fit$draws) > 0L) {
      stopifnot(all(fit[["saved_iterations"]] > 10000L))
      run$draws <- rbind(run$draws, fit$draws)
      run$iterations <- c(run$iterations, fit[["saved_iterations"]])
    }
    if (nrow(fit[["intensity_draws"]]) > 0L) {
      saved <- as.integer(fit[["intensity_iterations"]])
      stopifnot(length(saved) == nrow(fit[["intensity_draws"]]),
                all(saved > config$warmup),
                all((saved - config$warmup) %% config$intensity_save_interval == 0L))
      run$intensity.iterations <- c(run$intensity.iterations, saved)
      chunk <- sprintf("chunk_%010d.rds", end)
      WriteCoxCheckpoint(list(iterations = saved,
          intensity = fit[["intensity_draws"]]),
          file.path(folder, chunk))
      run$chunks <- c(run$chunks, chunk)
    }
    if (!adapting || end %% 250L == 0L || end == group$sweeps) {
      WriteCoxCheckpoint(run, file)
    }
    if (end %% 5000L == 0L || end == group$sweeps) {
      cat(group$name, "chain", chain, "sweeps", end, "M", run$mesh,
          "path acceptance", round(acceptance, 3), "\n")
      flush.console()
    }
  }
  run
}

RunCox <- function(directory, output) {
  lock <- file.path(output, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Cox output is locked.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  config <- ReadCoxConfig(directory)
  LoadCoxKernels(directory, output)
  for (index in seq_len(nrow(config$fits))) {
    run_chains(seq_len(config$chains), function(chain) {
      RunCoxChain(directory, output, config$fits[index, , drop = FALSE], chain, config)
    })
  }
  capture.output(sessionInfo(), file = file.path(output, "sessionInfo.txt"))
}

DrawCox <- function(directory, intensity) {
  layout(matrix(1:2, 2, 1))
  paper_axes()
  for (panel in 1:2) {
    model <- c("ou", "cauchy")[panel]
    read_curve <- function(method) {
      read.csv(file.path(intensity, paste0(model, "_", method, "_intensity.csv")))
    }
    zigzag <- read_curve("zigzag")
    diffusion <- read_curve("diffusion")
    data <- readRDS(file.path(directory, "data", paste0(model, "_diffusion_data.rds")))
    stopifnot(identical(zigzag$time, diffusion$time),
              length(data$events) == c(561L, 187L)[panel],
              max(abs(zigzag$truth - diffusion$truth)) < 1e-12)
    upper <- 1.055 * max(zigzag$q975, diffusion$q975, zigzag$truth)
    plot(zigzag$time, zigzag$mean, type = "n", xlab = "Time", ylab = "Cox intensity",
         ylim = c(0, upper), bty = "l")
    for (column in c("q025", "q975")) {
      paper_line(zigzag$time, zigzag[[column]], 1, "grey55", .9)
      paper_line(diffusion$time, diffusion[[column]], 2, "grey55", .9)
    }
    paper_line(zigzag$time, zigzag$mean)
    paper_line(diffusion$time, diffusion$mean, 2)
    paper_line(zigzag$time, zigzag$truth, 3, "grey20")
    rug(data$events, ticksize = .025, col = "grey40")
    paper_panel(LETTERS[panel])
  }
}

run_example <- function(directory, output, mode) {
  analysis <- environment(run_example)
  sys.source(file.path(directory, "render.R"), envir = analysis)
  if (mode == "smoke") {
    LoadCoxKernels(directory, output)
    sys.source(file.path(directory, "check.R"), envir = analysis)
    sys.source(file.path(directory, "generate_data.R"), envir = analysis)
    TestCox(directory)
    GenerateCoxData(directory, file.path(output, "generated-data"))
    cat("Both published Cox event records regenerated.\n")
    return(invisible(NULL))
  }

  if (mode == "replay") {
    summary <- read.csv(file.path(directory, "reference", "posterior_summary.csv"))
    input <- file.path(directory, "reference", "intensity")
    diagnostics <- c(list.files(file.path(directory, "reference"), pattern = "_checks[.]csv$",
                              full.names = TRUE),
                     file.path(directory, "reference", "chain_diagnostics.csv"))
    stopifnot(all(file.copy(diagnostics, output, overwrite = TRUE)))
    intensity <- file.path(output, "intensity")
    dir.create(intensity, showWarnings = FALSE)
    stopifnot(all(file.copy(list.files(input, full.names = TRUE), intensity, overwrite = TRUE)))
    pilot <- file.path(output, "fixed-parameter-comparison")
    dir.create(pilot, showWarnings = FALSE)
    tables <- list.files(file.path(directory, "pilot", "reference"), "[.]csv$", full.names = TRUE)
    stopifnot(all(file.copy(tables, pilot, overwrite = TRUE)))
  } else {
    RunCox(directory, output)
    summary <- SummarizeCox(directory, output)
    intensity <- file.path(output, "summary", "intensity")
  }
  write.csv(summary, file.path(output, "posterior_summary.csv"), row.names = FALSE)
  WriteCoxTable(summary, file.path(output, "simulation_univariate_table.tex"),
                archived = mode == "replay")
  write_pdf(file.path(output, "cox-intensity.pdf"),
            function() DrawCox(directory, intensity), height = 6.2)
}
