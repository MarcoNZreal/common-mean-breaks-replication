source("soft_scan.R")
RNGkind("Mersenne-Twister","Inversion","Rejection")
N=96L; TT=256L; dates=64:192; w=3/16
grid=expand.grid(b=c(64,80,128,192),s=c(3,12,32),r=c(.5,1,2,4),profile=c("E","G"),stringsAsFactors=FALSE)
grid=rbind(grid,expand.grid(b=c(64,80,128,192),s=c(3,12,32),r=c(2,4),profile="U",stringsAsFactors=FALSE))
run=function(i){
 set.seed(6271000+i)
 j=(i-1)%%nrow(grid)+1;d=grid[j,]
 s=d$s;r=d$r;b=d$b
 e=switch(d$profile,E=rep(r,s),U=c(r*s-.9*(s-1),rep(.9,s-1)),G={h=rnorm(s)^2;r*h/mean(h)})
 theta=numeric(N);theta[sample.int(N,s)]=sample(c(-1,1),s,TRUE)*sqrt(2*log(N/s)*e/(TT*w))
 X=matrix(rnorm(N*TT),N)+tcrossprod(theta,as.numeric(1:TT>b))
 sig=sqrt(mean((X[,2:TT]-X[,1:(TT-1)])^2)/2)
 out=soft_scan(t(X),1,.25,TRUE)
 plug=soft_scan(t(X),sig,.25,TRUE)
 data.frame(i=i,d,sig=sig,soft=out$date,softE=plug$date,threshold=out$threshold,thresholdE=plug$threshold)
}
cores=if(.Platform$OS.type=="windows")1L else as.integer(Sys.getenv("CORES","5"))
out=parallel::mclapply(1:12000,run,mc.cores=cores,mc.set.seed=FALSE)
stopifnot(all(vapply(out,is.data.frame,TRUE)))
write.csv(do.call(rbind,out),"soft.csv",row.names=FALSE)
