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
workers <- if (length(args) >= 2L) as.integer(args[2L]) else paper_workers()
steps <- if (length(args) >= 3L) as.integer(args[3L]) else 10000L
warm <- if (length(args) >= 4L) as.integer(args[4L]) else 4000L
stopifnot(warm %% 500L == 0L, steps %% 500L == 0L, steps > warm)
Rcpp::sourceCpp("../src/stocks.cpp", cacheDir = "results/zz_cache")
train <- unname(d$y[seq_len(d$n_train), ])
times <- seq(0, d$n_train) * d$dt
setups <- data.frame(c = c(5,10,20,10), gamma = c(25,25,25,50),
                     name = c("c05_g25","c10_g25","c20_g25","c10_g50"))
RNGkind("Mersenne-Twister","Inversion","Rejection")
p0 <- c(log(.4),rep(log(.04),4))
loadings <- list(c(1,1,1,1), c(1.3,1.2,.8,.7), c(1,1,-.5,1), c(.7,.7,1,1))
# Independent stationary simulation under each dispersed initial parameter.
init_path <- function(mu, rho, c, gamma, times) {
  x0 <- mu + sample(c(-1,1),1) * rgamma(1, 2/3)^(2/3) / sqrt(rho)
  v0 <- sample(c(-1L,1L),1)
  x <- x0; v <- v0; t <- 0; jumps <- numeric()
  for (end in times[-1L]) {
    maxdist <- abs(x - mu) + c * (end-t)
    bound <- gamma + 1.5*c * rho^(.75) * sqrt(maxdist)
    repeat {
      step <- rexp(1, bound)
      if (t+step >= end) { x <- x + c*v*(end-t); t <- end; break }
      x <- x+c*v*step; t <- t+step
      rate <- gamma + 1.5*c * rho^(.75) * sqrt(max(0,v*(x-mu)))
      if (runif(1)*bound < rate) { v <- -v; jumps <- c(jumps,t) }
    }
  }
  list(x0=x0, v0=v0, T=tail(times,1), switches=jumps, speed=c)
}
tail_state <- function(p) {
  lens <- diff(c(0,p$switches,p$T))
  v <- p$v0 * (-1)^(seq_along(lens)-1L)
  c(x=p$x0 + p$speed*sum(lens*v), v=tail(v,1))
}
which_setup <- if(length(args)>=5L) match(args[5L],setups$name) else seq_len(nrow(setups))
stopifnot(!anyNA(which_setup))
tag <- if(length(args)>=6L) args[6L] else ""
jobs <- expand.grid(chain=1:4,setup=which_setup)
fit <- function(i) {
  job <- jobs[i,]; s <- setups[job$setup,]
  seed <- 2026190000L + 100L*job$setup + job$chain
  set.seed(seed)
  mu <- p0 + c(-.8,.65,-.34,.24)[job$chain] + rnorm(5,0,.25)
  rho <- rep(c(.6,2,.9,1.75)[job$chain],5)
  b <- loadings[[job$chain]]
  initial <- list(mu=mu,rho=rho,b=b/sqrt(sum(b^2)),
                  paths=lapply(1:5,function(j) init_path(mu[j],rho[j],s$c,s$gamma,times)))
  mesh <- as.integer(c(19,17,16,20,19))
  cp <- NULL; stored <- list(); state <- list(); accs <- list()
  begin <- Sys.time()
  for (at in seq(0L, steps-500L, by=500L)) {
    # During sampling export an endpoint every 50 sweeps. Within warmup, allow
    # mesh adjustment between 500-sweep chunks, then fix the mesh thereafter.
    chunk <- if(at < warm) 500L else 50L
    old <- if (is.null(cp)) NULL else cp$counters
    for (t in seq.int(at+chunk,at+500L,by=chunk)) {
      res <- RunStockChunk(train,times,times,chunk,warm,5L,steps+1L,
                  2L*mesh,initial,cp,s$c,s$gamma)
      cp <- res$checkpoint
      if (nrow(res$draws)) stored[[length(stored)+1L]] <- res$draws
      if (t > warm) {
        endpoint <- vapply(cp$paths,tail_state,numeric(2L))
        state[[length(state)+1L]] <- c(cp$mu,cp$rho,cp$b,endpoint[1L,],endpoint[2L,])
      }
    }
    inc <- if(is.null(old)) cp$counters else Map(function(new,old) new-old,cp$counters,old)
    acc <- inc$path.yes / inc$path.n
    accs[[length(accs)+1L]] <- c(at=at+500L, acc, mesh)
    if(at+500L<warm) mesh <- as.integer(pmax(3,pmin(100,mesh + (acc<.41) - (acc>.47))))
    if ((at+500L) %% 2000L == 0L) cat(sprintf("%s chain %d sweep %d\n",s$name,job$chain,at+500L))
  }
  result <- list(draws=do.call(rbind,stored),endpoints=do.call(rbind,state),
                 seed=seed, warmup=warm, steps=steps, mesh=mesh, c=s$c, gamma=s$gamma,
                 parameter_refresh_rate=cp[["parameter.refresh.rate"]],
                 time=as.numeric(difftime(Sys.time(),begin,units="secs")),
                 accepts=do.call(rbind,accs))
  saveRDS(result,sprintf("results/%s%s-chain%d.rds",s$name,tag,job$chain))
  cat(sprintf("%s chain %d done (%.1fs)\n",s$name,job$chain,result$time)); TRUE
}
# Run the chains of a given model spread over independent processes.
res <- parallel::mclapply(seq_len(nrow(jobs)),fit,mc.cores=if (.Platform$OS.type == "windows") 1L else workers,mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(all(vapply(res,identical,logical(1L),TRUE)))
