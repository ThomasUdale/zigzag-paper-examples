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
simple <- ReadInput(args[1L],"simple")
stopifnot(identical(colnames(d$y),colnames(simple$y)))
encoding <- data.frame(
  subset=c("training","test","all"),
  do.call(rbind,lapply(list(seq_len(d$n_train),-seq_len(d$n_train),seq_len(nrow(d$y))),function(i){
    x <- (simple$y-d$y)[i,,drop=FALSE]*100
    c(rms_percentage_points=sqrt(mean(x^2)),max_percentage_points=max(abs(x)),mean_percentage_points=mean(x))
  })))
write.csv(encoding,"results/encoding.csv",row.names=FALSE)
split <- data.frame(
  training=nrow(d$y[seq_len(d$n_train),]),test=nrow(d$y[-seq_len(d$n_train),]),
  train_first=min(d$dates[seq_len(d$n_train)]),train_last=d$dates[d$n_train],
  test_first=d$dates[d$n_train+1],test_last=max(d$dates),
  names=paste(colnames(d$y),collapse=" "),mean_pairwise_train_correlation=d$corr)
write.csv(split,"results/train-test-split.csv",row.names=FALSE)
r <- ReadHoldoutScores("results/predictive-scores.csv")
r <- r[!r$model %in% c("factor_sv","c10_g50"),]
r <- rbind(r, ReadHoldoutScores("results/predictive-scores_extended.csv"))
m <- aggregate(cbind(dss,logpred,median_particle_ess,p05_particle_ess,max_rhat,min_bulk_ess,min_tail_ess)~model,r,mean)
m$dss_replicate_sd <- unname(tapply(r$dss,r$model,sd)[m$model])
m$logpred_replicate_sd <- unname(tapply(r$logpred,r$model,sd)[m$model])
write.csv(m,"results/model-summary.csv",row.names=FALSE)
x <- lapply(m$model,function(g) {
  matrices <- lapply(1:3,function(i) {
    a <- read.csv(sprintf("results/%s%s-scores-%d.csv",g,if(g %in% c("factor_sv","c10_g50")) "_extended" else "",i))
    unname(as.matrix(a[,c("dss","logpred")]))
  })
  Reduce("+",matrices)/3
})
names(x) <- m$model
set.seed(2026199901L)
T <- nrow(x[[1]])
length_block <- 8L
B <- 10000L
positions <- replicate(B, {
  starts <- sample.int(T,ceiling(T/length_block),replace=TRUE)
  as.integer(head(as.vector(sapply(starts,function(a) (a+0:(length_block-1)-1)%%T+1)),T))
})
getCI <- function(a,b,k,score) {
  d <- x[[a]][,k]-x[[b]][,k]
  q <- quantile(colMeans(matrix(d[positions],T,B)),c(.025,.975))
  data.frame(model=a,reference=b,metric=score,mean=mean(d),lower=q[1],upper=q[2],
             row.names=NULL)
}
pairs <- list(c("c10_g25","c05_g25"),c("c10_g25","c20_g25"),c("c10_g25","factor_sv"))
comparisons <- do.call(rbind,lapply(pairs,function(p) rbind(getCI(p[1],p[2],1L,"DSS"),
                                                           getCI(p[1],p[2],2L,"log_density"))))
write.csv(comparisons,"results/paired-block-bootstrap.csv",row.names=FALSE)
print(encoding); print(m); print(comparisons)
