# Paired comparison of predicted covariances across preprocessing conventions.
# Both input series are treated as five-day log returns after preprocessing.
# This script compares moments in the same units, not scoring outcomes at
# different observed return values.
argv <- commandArgs(FALSE)
script <- sub("^--file=", "", argv[startsWith(argv,"--file=")][1L])
root <- dirname(dirname(normalizePath(script)))
setwd(root)
covs <- function(tag) {
  matrices <- lapply(1:3,function(i)
    readRDS(sprintf("results/c10_g25%s-moments-%d.rds",tag,i))$cov)
  array(Reduce("+",matrices)/length(matrices), c(nrow(matrices[[1]]),4,4))
}
a <- covs("")
b <- covs("_simple")
vol <- function(C) 100 * sqrt(vapply(1:4,function(j) C[,j,j],numeric(dim(C)[1]))/(5/252))
corr <- function(C) {
  apply(combn(4L,2L),2L,function(pair) {
    a <- pair[1]; b <- pair[2]; C[,a,b]/sqrt(C[,a,a]*C[,b,b])
  })
}
error_summary <- function(a,b) data.frame(rms=sqrt(mean((a-b)^2)),mean_abs=mean(abs(a-b)),max_abs=max(abs(a-b)))
out <- rbind(cbind(metric="annualised_volatility_percentage_points",error_summary(vol(a),vol(b))),
      cbind(metric="correlation",error_summary(corr(a),corr(b))))
write.csv(out,"results/encoding-covariance-sensitivity.csv",row.names=FALSE)
print(out)
