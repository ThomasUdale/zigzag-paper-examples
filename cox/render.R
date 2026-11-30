SummarizeCox <- function(example, output) {
  # Compute the paper summaries from a completed fresh production run.
  config <- ReadCoxConfig(example)
  directory <- file.path(output, "summary")
  dir.create(file.path(directory, "intensity"), recursive = TRUE,
             showWarnings = FALSE)
  summaries <- list()
  for (index in seq_len(nrow(config$fits))) {
    group <- config$fits[index, , drop = FALSE]
    folders <- file.path(output, paste0(group$name, "_chain", 1:4))
    runs <- lapply(file.path(folders, "checkpoint.rds"), readRDS)
    stopifnot(all(vapply(runs, function(run) {
      # Check completion at the historical cutoff.
      # Args:
      #   run: A stored chain checkpoint.
      # Returns:
      #   TRUE if the exact configuration completed.
      identical(run$config, config) && run$iteration == group$sweeps
    }, logical(1))))
    data <- readRDS(file.path(example, "data",
                              paste0(group$model, "_diffusion_data.rds")))
    pooled <- do.call(rbind, lapply(runs, `[[`, "draws"))
    draws <- array(NA_real_, c(nrow(runs[[1]]$draws), 4L, 2L),
                   dimnames = list(NULL, NULL, colnames(pooled)))
    for (chain in 1:4) {
      draws[, chain, ] <- runs[[chain]]$draws
    }
    diagnostics <- as.data.frame(posterior::summarise_draws(
        posterior::as_draws_array(draws), "rhat", "ess_bulk", "ess_tail"))
    cpu <- sum(vapply(runs, `[[`, numeric(1), "cpu.seconds"))
    for (parameter in seq_len(ncol(pooled))) {
      values <- pooled[, parameter]
      ess <- sum(vapply(1:4, function(chain) {
        # Compute CODA ESS separately before summing over chains.
        # Args:
        #   chain: Chain number from one to four.
        # Returns:
        #   This parameter's CODA ESS in this chain.
        as.numeric(coda::effectiveSize(coda::mcmc(draws[, chain, parameter])))
      }, numeric(1)))
      interval <- quantile(values, c(.025, .975))
      summaries[[length(summaries) + 1L]] <- data.frame(
          model = group$model, method = group$method,
          parameter = colnames(pooled)[parameter], mean = mean(values),
          sd = sd(values), q025 = interval[1], q975 = interval[2],
          coda.ess.sum = ess, sampler.cpu.seconds = cpu,
          ess.per.cpu.second = ess / cpu, rhat = diagnostics$rhat[parameter],
          ess.bulk = diagnostics[["ess_bulk"]][parameter],
          ess.tail = diagnostics[["ess_tail"]][parameter])
    }
    counts <- vapply(runs, function(run) {
      # Count only the explicitly saved intensity draws.
      # Args:
      #   run: A stored chain checkpoint.
      # Returns:
      #   Number of saved intensity curves.
      length(run$intensity.iterations)
    }, integer(1))
    total <- sum(counts)
    selected <- unique(as.integer(round(seq(1L, total,
                                            length.out = min(total, 4000L)))))
    curves <- matrix(NA_real_, length(selected), length(data$grid))
    intensity.sum <- numeric(length(data$grid))
    offset <- 0L
    for (chain in 1:4) {
      for (filename in runs[[chain]]$chunks) {
        chunk <- readRDS(file.path(folders[chain], filename))
        values <- chunk$intensity
        count <- nrow(values)
        stopifnot(ncol(values) == length(data$grid),
                  all(is.finite(values)), all(values > 0))
        intensity.sum <- intensity.sum + colSums(values)
        chosen <- which(selected > offset & selected <= offset + count)
        if (length(chosen) > 0L) {
          curves[chosen, ] <- values[selected[chosen] - offset, , drop = FALSE]
        }
        offset <- offset + count
      }
    }
    stopifnot(offset == total, all(is.finite(curves)))
    interval <- apply(curves, 2, quantile, c(.025, .975))
    intensity <- data.frame(time = data$grid, mean = intensity.sum / total,
                            q025 = interval[1, ], q975 = interval[2, ],
                            truth = data$intensity, mean.draws = total,
                            interval.draws = nrow(curves))
    write.csv(intensity, file.path(directory, "intensity",
                                   paste0(group$name, "_intensity.csv")),
               row.names = FALSE)
  }
  result <- do.call(rbind, summaries)
  write.csv(result, file.path(directory, "posterior_summary.csv"),
             row.names = FALSE)
  result
}

WriteCoxTable <- function(summary, filename, archived = FALSE) {
  # Write the manuscript's seven-column editable LaTeX benchmark table.
  names(summary) <- gsub("_", ".", names(summary), fixed = TRUE)
  lines <- c("\\begin{table}[tbp]", "\\centering\\small",
             "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{llrrrrr}",
             "\\toprule", paste0("Parameter & Process & Mean (SD) & ",
             "95\\% interval & CODA ESS & ESS/CPU-s & $\\widehat R$\\\\"),
             "\\midrule")
  for (model in c("ou", "cauchy")) {
    title <- if (model == "ou") {
      "Gaussian invariant"
    } else {
      "Cauchy invariant"
    }
    lines <- c(lines, paste0("\\multicolumn{7}{l}{", title, "}\\\\"))
    parameters <- if (model == "ou") {
      c("mu", "rho")
    } else {
      c("gamma", "sigma")
    }
    for (parameter in parameters) {
      for (method in c("zigzag", "diffusion")) {
        row <- summary[summary$model == model & summary$method == method &
                         summary$parameter == parameter, , drop = FALSE]
        stopifnot(nrow(row) == 1L)
        name <- if (method == "zigzag") {
          paste0("$\\", parameter, "$")
        } else {
          ""
        }
        process <- if (method == "zigzag") {
          "Zig-Zag"
        } else {
          "Diffusion"
        }
        values <- sprintf(paste0("%s & %s & %.3f (%.3f) & ",
                                 "$[%.3f,%.3f]$ & %.1f & %.3f & %.4f\\\\"),
                          name, process, row$mean, row$sd, row$q025, row$q975,
                          row$coda.ess.sum, row$ess.per.cpu.second, row$rhat)
        lines <- c(lines, values)
      }
    }
    if (model == "ou") {
      lines <- c(lines, "\\addlinespace")
    }
  }
  caption <- paste0("\\caption{Posterior summaries for the shared ",
      "diffusion-generated Cox records. Generating parameters are ",
      "$(\\mu,\\rho)=(0,0.05)$ for the Gaussian case and ",
      "$(\\gamma,\\sigma)=(-1.61,0.4)$ for the Cauchy case. ",
      "CODA ESS is summed across four chains for each parameter. ",
      "ESS/CPU-s divides this sum by aggregate sampler CPU time, ",
      "including warm-up. ",
      if (archived) "The historical timings charged for intensity curves discarded before reporting. ",
      "$\\widehat R$ is rank-normalised ",
      "split/folded R-hat.}")
  writeLines(c(lines, "\\bottomrule", "\\end{tabular}", caption,
               "\\label{tab:benchmark-results}", "\\end{table}"), filename)
  invisible(NULL)
}
