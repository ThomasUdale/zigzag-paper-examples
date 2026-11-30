args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
root <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))
args[1L] <- normalizePath(args[1L], mustWork = TRUE)
source(file.path(root, "..", "..", "R", "common.R"))
prepare_compiler()
setwd(root)
dir.create("results", showWarnings = FALSE)
source("code/input.R")
d <- ReadInput(args[1L], Sys.getenv("ZZ_RETURN_ENCODING","log"))
y <- unname(d$y[-seq_len(d$n_train), , drop=FALSE])
Rcpp::sourceCpp("code/forecast.cpp", cacheDir="results/forecast_cache")
fit_names <- c("c05_g25","c10_g25","c20_g25","c10_g50","factor_sv")
n_draws <- as.integer(Sys.getenv("ZZ_PRED_N_DRAWS","96"))
n_particles <- as.integer(Sys.getenv("ZZ_PRED_N_PARTICLES","128"))
seeds <- 19062026L+c(12,23,34)[seq_len(as.integer(Sys.getenv("ZZ_PRED_REPS","3")))]
fit_tag <- Sys.getenv("ZZ_PRED_FIT_TAG","")
score_tag <- Sys.getenv("ZZ_PRED_SCORE_TAG","")
stopifnot(n_draws>=4L,n_draws%%4L==0L,n_particles>1L,!anyNA(seeds))
GetDraws <- function(m) {
  chosen <- as.integer(Sys.getenv("ZZ_PRED_ONE_CHAIN","0"))
  chains <- if(chosen==0L) 1:4 else chosen
  pick <- function(N) round(seq(1,N,length.out=n_draws/length(chains)))
  if(m!="factor_sv") {
    fit <- lapply(1:4, function(i) readRDS(sprintf("results/%s%s-chain%d.rds",m,fit_tag,i)))
    f <- fit[[1]]
    for (chain in fit) {
      # Older training files used rate 25 for parameter updates.
      parameter_rate <- chain$parameter_refresh_rate
      if (is.null(parameter_rate)) parameter_rate <- 25
      if (chain$gamma != f$gamma || parameter_rate != chain$gamma) {
        stop("Refit ", m, " before scoring it with the configured refreshment rate.")
      }
    }
    arr <- simplify2array(lapply(fit, function(f) f$draws))
    arr <- aperm(arr,c(1L,3L,2L))
    range <- lapply(fit[chains],function(r) r$endpoints[pick(nrow(r$endpoints)),,drop=FALSE])
    list(draws=do.call(rbind,range),chain_pars=arr, c=f$c, gamma=f$gamma,
         parameter_refresh_rate=f$gamma,sampler=list())
  } else {
    fits <- lapply(1:4,function(i) readRDS(sprintf("results/factor_sv-final%s-chain%d.rds",fit_tag,i)))
    vars <- function(p,n) paste0(p,"[",seq_len(n),"]")
    names <- c(vars("mu",5),vars("stationary_sd",5),vars("b",4),vars("h_end",5),vars("phi",5))
    a <- aperm(simplify2array(lapply(fits,function(f) {
      x <- f$draws; colnames(x) <- names; x
    })), c(1L,3L,2L))
    draws <- do.call(rbind,lapply(chains,function(j) a[pick(dim(a)[1]),j,names]))
    list(draws=draws,chain_pars=a[,,setdiff(names,vars("h_end",5)),drop=FALSE],
         c=NA_real_, gamma=NA_real_,parameter_refresh_rate=NA_real_,sampler=list())
  }
}
ScoreOne <- function(m) {
  r <- GetDraws(m)
  diag <- posterior::summarise_draws(posterior::as_draws_array(r$chain_pars),
                                    "rhat","ess_bulk","ess_tail")
  write.csv(diag,sprintf("results/%s%s-diagnostics.csv",m,score_tag),row.names=FALSE)
  summary <- list()
  for (i in seq_along(seeds)) {
    set.seed(seeds[i])
    f <- ForecastStock(y,r$draws,n_particles,d$dt,m!="factor_sv",r$c,r$gamma)
    dss <- vapply(seq_len(nrow(y)),function(t) {
      cov <- matrix(f$cov[t,],4L,4L)
      e <- y[t,]-f$means[t,]
      C <- chol(cov)
      2*sum(log(diag(C))) + sum(forwardsolve(t(C),e)^2)
    },0.)
    summary[[i]] <- data.frame(model=m,c=r$c,gamma=r$gamma,seed=seeds[i],
                parameter_refresh_rate=r$parameter_refresh_rate,
                n_draws=n_draws,n_particles=n_particles,
                dss=mean(dss),logpred=mean(f$logpred),
                median_particle_ess=median(f$ess), p05_particle_ess=unname(quantile(f$ess,.05)),
                max_rhat=max(diag$rhat),min_bulk_ess=min(diag$ess_bulk),min_tail_ess=min(diag$ess_tail),
                divergences=if(length(r$sampler)) r$sampler$divergences else NA,
                treedepth_hits=if(length(r$sampler)) r$sampler$treedepth_hits else NA)
    write.csv(data.frame(date=d$dates[-seq_len(d$n_train)], model=m,
                  seed=seeds[i],dss=dss,logpred=f$logpred),
              sprintf("results/%s%s-scores-%d.csv",m,score_tag,i),row.names=FALSE)
    saveRDS(f,sprintf("results/%s%s-moments-%d.rds",m,score_tag,i))
  }
  do.call(rbind,summary)
}
selected <- if(length(args)>1L) intersect(fit_names,args[-1L]) else fit_names
fits <- parallel::mclapply(selected,ScoreOne,mc.cores=min(length(selected), paper_workers()),mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(all(vapply(fits,is.data.frame,FALSE)))
out <- do.call(rbind,fits)
write.csv(out,paste0("results/predictive-scores",score_tag,".csv"),row.names=FALSE)
print(out)
