args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
root <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))))
args[1L] <- normalizePath(args[1L], mustWork = TRUE)
source(file.path(root, "..", "..", "R", "common.R"))
prepare_compiler()
setwd(root)
dir.create("results", showWarnings = FALSE)
source("code/input.R")
d <- ReadInput(args[1L])
train <- unname(d$y[seq_len(d$n_train),,drop=FALSE])
Rcpp::sourceCpp("code/factor_sv.cpp",cacheDir="results/sv_validated_cache")
iter <- if (length(args)>=2) as.integer(args[2L]) else 10000L
warm <- if (length(args)>=3) as.integer(args[3L]) else 4000L
tag <- if(length(args)>=4L) args[4L] else ""
seed <- 2026190120L
fit <- function(i) {
  set.seed(seed+i)
  b <- switch(i, c(1,1,1,1),c(1.3,1.2,.8,.7),c(1,1,-.5,1),c(.7,.7,1,1))
  ret <- FitFactorSv(train,d$dt,iter,warm,c(log(.4),rep(log(.04),4)) +
      c(-.8,.65,-.34,.24)[i] + rnorm(5,0,.25), rep(c(.85,.9,.95,.75)[i],5),
      rep(c(.5,.9,1.1,.6)[i],5),b/sqrt(sum(b^2)))
  saveRDS(ret,sprintf("results/factor_sv-final%s-chain%d.rds",tag,i))
  TRUE
}
RNGkind("Mersenne-Twister","Inversion","Rejection")
res <- parallel::mclapply(1:4,fit,mc.cores=paper_workers(),mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(all(vapply(res,identical,logical(1L),TRUE)))
