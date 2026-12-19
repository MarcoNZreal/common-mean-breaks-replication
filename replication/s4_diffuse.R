# Diffuse sparse design for the supplement. Run from the replication directory.
source("common.R")
set.seed(20261204)
n <- 600L
N <- 4096L
s <- 512L
b <- 240L
R <- 200L
lambda <- 0.25
alpha <- 0.05
ell <- floor(lambda * n / 2)
ks <- Kset(n, lambda)
dat <- matrix(NA_real_, R, 4L, dimnames=list(NULL, c("pooled","known","screened","selected")))
for (i in seq_len(R)) {
  active <- sample.int(N, s)
  Y <- matrix(rnorm(n*N), n)
  post <- (b+1L):n
  Y[post,active] <- sweep(Y[post,active],2,sample(c(-1,1),s,TRUE)/sqrt(s),"+")
  D <- (colMeans(Y[(n-ell+1L):n,])-colMeans(Y[seq_len(ell),])) / sqrt(2/ell)
  sel <- which(abs(D)>sqrt(2*log(2*N/alpha)))
  screened <- n %/% 2L
  if (length(sel)) {
    V <- vint(cumfull(Y[,sel,drop=FALSE]),ell,n-ell,ks)
    screened <- ks[which.max(V)]
  }
  dat[i,] <- c(pooled(Y,lambda)$k,pooled(Y[,active],lambda)$k,screened,length(sel))
}
write.csv(dat,"s4_diffuse.csv",row.names=FALSE)
loss <- abs(dat[,1:3]-b)
print(rbind(MAE=colMeans(loss),MCSE=apply(loss,2,sd)/sqrt(R)))
print(table(dat[,4]))

hybrid <- ifelse(dat[, "selected"] == 0, dat[, "pooled"], dat[, "screened"])
cat("Mean absolute error with dense fallback:", mean(abs(hybrid-b)), "\n")
