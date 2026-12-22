# Independent checks of the implementation and supporting calculations.
# No contributed packages or external data are needed.
source("soft_scan.R")
set.seed(160217)
err <- numeric(4)
# Direct time-domain means and Gaussian quadrature for the benchmark.
for (N in c(1L, 2L, 9L, 31L, 81L, 512L)) {
  J <- 0:ceiling(2*sqrt(1+log(N)))
  b <- sqrt(2*N*vapply(J,function(j)
       integrate(function(y)(y-j)^2*dnorm(y),j,Inf,
                 abs.tol=1e-18,rel.tol=1e-10)$value,numeric(1)))
  for(rep in 1:10) {
    TT <- sample(10:50,1)
    X <- matrix(rnorm(TT*N),TT,N)
    X[(floor(TT/2)+1):TT,1] <- X[(floor(TT/2)+1):TT,1]+rep/3
    lam <- c(.2,.25,.34)[1+(rep%%3)]
    sd0 <- .7+.07*rep
    ans <- soft_scan(X,sd0,lam,TRUE)
    K <- which((1:(TT-1)) >= lam*TT & (1:(TT-1)) <= (1-lam)*TT)
    byhand <- vapply(K,function(k){
       u <- (colMeans(X[(k+1):TT,,drop=FALSE])-colMeans(X[1:k,,drop=FALSE]))*
          sqrt(k*(TT-k)/TT)/sd0
       g <- vapply(J,function(j) sqrt(sum(pmax(0,abs(u)-j)^2)),0.0)
       max(0,g-b-log(1+J)/4)
    },0.0)
    err[1] <- max(err[1],abs(byhand-ans$score))
    stopifnot(ans$date==K[which.max(byhand)],all(K==ans$dates))
    XX <- sweep(X,2,rnorm(N),"+")[,rev(seq_len(N)),drop=FALSE]
    a <- soft_scan(-3*XX,3*sd0,lam,TRUE)
    err[2] <- max(err[2],abs(a$score-ans$score))
    est <- sqrt(sum((X[2:TT,,drop=FALSE]-X[1:(TT-1),,drop=FALSE])^2)/(2*N*(TT-1)))
    stopifnot(soft_scan(X,NULL,lam)==soft_scan(X,est,lam))
  }
}
stopifnot(soft_scan(matrix(0,20,4))==5)
for(TT in c(8L,29L,128L,257L)){
 k <- seq_len(TT-1)
 steps <- sapply(k,function(l){
    a <- as.numeric(seq_len(TT)>l)
    a <- a-mean(a)
    a/sqrt(sum(a^2))
 })
 i <- outer(k,k,pmin)
 j <- outer(k,k,pmax)
 rho <- sqrt(i*(TT-j)/(j*(TT-i)))
 err[3] <- max(err[3],abs(crossprod(steps)-rho),
               abs(1-rho-TT*(j-i)/(j*(TT-i)*(1+rho))))
}
for(s in c(1,2,5,20,100))for(rep in 1:1000){
  t <- runif(1,.5,6)
  z <- runif(1,.65,1)
  eta <- rnorm(s)
  eta <- eta*sqrt(s)*t*runif(1,1.001,3)/(z*sqrt(sum(eta^2)))
  y <- sign(eta)*pmax(0,abs(z*eta)-t)
  h <- y/sqrt(sum(y*y))
  slope <- sum(eta*h)
  a <- z*eta-y
  residual <- (sum(a*a)-sum(h*a)^2)/z^2
  stopifnot(slope>0, slope^2 >= sum(eta^2)-(s-1)*t^2/z^2-1e-8)
  err[4] <- max(err[4],abs(sum(eta^2)-residual-slope^2)/sum(eta^2))
}
stopifnot(max(err)<1e-8)
names(err) <- c("direct score","invariance","geometry","slope relative")
print(err)
cat("All checks passed.\n")

