# Rows are times and columns are series. Returns the last pre-break index.
# Use a known common SD for the theorem. sigma=NULL is an empirical option.
soft_scan <- function(Y,sigma=1,lambda=0.25,details=FALSE) {
 stopifnot(is.matrix(Y),is.numeric(Y),all(is.finite(Y)),nrow(Y)>=2,
           ncol(Y)>=1,length(lambda)==1,lambda>0,lambda<0.5)
 if(is.null(sigma)) sigma <- sqrt(mean(diff(Y)^2)/2)
 stopifnot(length(sigma)==1,is.finite(sigma),sigma>0)
 Tn <- nrow(Y); N <- ncol(Y)
 lo <- ceiling(lambda*Tn); hi <- floor((1-lambda)*Tn)
 stopifnot(lo<=hi)
 k <- lo:hi
 cs <- matrix(apply(Y/sigma,2,cumsum),Tn,N)
 x <- abs(sweep(tcrossprod(k/Tn,cs[Tn,])-cs[k,,drop=FALSE],1,sqrt(k*(1-k/Tn)),"/"))
 j <- 0:ceiling(2*sqrt(log(exp(1)*N)))
 b <- sqrt(pmax(0,2*N*((1+j^2)*pnorm(-j)-j*dnorm(j))))
 val <- rep(0,length(k)); ix <- rep(NA_integer_,length(k))
 for(i in seq_along(j)){
   h <- sqrt(rowSums(pmax(x-j[i],0)^2))-b[i]-.25*log1p(j[i])
   take <- h>val
   val[take] <- h[take]; ix[take] <- j[i]
 }
 win <- which.max(val)
 if(details) list(date=k[win],threshold=ix[win],dates=k,score=val,sigma=sigma) else k[win]
}
