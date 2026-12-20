# Check the full procedure against observations generated one at a time.
# Execute in a new R session. This does not change the archived outputs.
Sys.setenv(CHECK="yes")
source("adaptive.R")
set.seed(191275L)
theta <- signal(2,"equal")
Y <- matrix(rnorm(TT*N),TT)
Y[(b+1):TT,] <- sweep(Y[(b+1):TT,],2,theta,"+")
CS <- rbind(0,apply(Y,2,cumsum))
P <- t(CS[cuts+1L,])
aug <- t(CS[cuts.all+1L,])
Z <- matrix(0,N,length(extra))
for (j in seq_along(extra)) {
  k <- match(extra[j],cuts.all)
  i <- k-1
  u <- match(min(cuts[cuts>extra[j]]),cuts.all)
  x <- cuts.all[k]-cuts.all[i]
  y <- cuts.all[u]-cuts.all[k]
  Z[,j] <- (aug[,k]-(y*aug[,i]+x*aug[,u])/(x+y))/sqrt(x*y/(x+y))
}
stopifnot(max(abs(augment(P,Z)-aug))<1e-10)
a <- estimate(P,theta,Z,TRUE)
scan1 <- function(x,k) {
  m <- length(x)
  cs <- cumsum(x)
  score <- k*(m-k)/m*(cs[k]/k-(cs[m]-cs[k])/(m-k))^2
  k[which.max(score)]
}
test1 <- function(y,h) {
  v <- vapply(dates,function(k) {
    u <- sqrt(k*(TT-k)/TT)*(colMeans(y[(k+1):TT,,drop=FALSE])-colMeans(y[1:k,,drop=FALSE]))
    c(max(train(u)$score[1:2]),sum(u*u))
  },numeric(2))
  pre <- dates[which.max(v[1,])]
  grid <- seq(0,TT+h,by=h)
  cc <- grid[which.min(abs(pre-grid))]
  l <- cc-3*h
  u <- cc+3*h
  contrast <- (colMeans(y[(u+1):TT,])-colMeans(y[1:l,]))/sqrt(1/l+1/(TT-u))
  f <- train(contrast)
  candidates <- intersect(dates,ceiling(l+1.5*h):floor(u-1.5*h))
  fit <- scan1(drop(y[(l+1):u,]%*%f$dir),candidates-l)+l
  c(pre,cc,fit,dates[which.max(v[2,])],scan1(drop(y%*%theta),dates))
}
for (h in c(H,Hshort)) {
  x <- test1(Y,h)
  sel <- if (h==H) c("pre","centre","adaptive","pooled","oracle") else
                    c("pre","centre.short","adaptive.short","pooled","oracle")
  stopifnot(all(a[sel]==x))
}
message("Direct and block-based estimators agree for both windows.")
