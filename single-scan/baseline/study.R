# Run from extracted folder with Rscript study.R after compiling scores.cpp
dirWS=Sys.getenv("WS_DIR","InspectChangepoint-master")
if(dir.exists(dirWS)){
 for(f in list.files(file.path(dirWS,"R"),full.names=TRUE))source(f)
}else{
 library(InspectChangepoint)
 stopifnot(as.character(packageVersion("InspectChangepoint"))=="1.2")
}
dyn.load(paste0("./scores",.Platform$dynlib.ext))
RNGkind("Mersenne-Twister","Inversion","Rejection")
N=96L; TT=256L; dates=64:192; w=3/16
grid=expand.grid(b=c(64,80,128,192),s=c(3,12,32),r=c(.5,1,2,4),profile=c("E","G"),stringsAsFactors=FALSE)
grid=rbind(grid,expand.grid(b=c(64,80,128,192),s=c(3,12,32),r=c(2,4),profile="U",stringsAsFactors=FALSE))
estimate=function(X){
 raw=suppressMessages(locate.change(X))
 U=cusum.transform(X)[,dates]
 full=dates[which.max(abs(crossprod(raw$vector.proj,U)))]
 th=min(sqrt(log(N*log(TT))/2),max(abs(U))-1e-10)
 v=suppressMessages(sparse.svd(U,th,schatten=2))
 tr=dates[which.max(abs(crossprod(v,U)))]
 ll=.C("evidence",as.double(U),as.integer(c(N,length(dates),ceiling(log2(N)))),out=double(length(dates)))$out
 wt=exp(ll-max(ll))
 c(raw=raw$changepoint,full=full,trim=tr,mode=dates[which.max(ll)],med=dates[which(cumsum(wt)>=sum(wt)/2)[1]])
}
run=function(i){
 set.seed(6271000+i)
 j=(i-1)%%nrow(grid)+1;d=grid[j,]
 s=d$s;r=d$r;b=d$b
 e=switch(d$profile,E=rep(r,s),U=c(r*s-.9*(s-1),rep(.9,s-1)),G={h=rnorm(s)^2;r*h/mean(h)})
 theta=numeric(N);theta[sample.int(N,s)]=sample(c(-1,1),s,TRUE)*sqrt(2*log(N/s)*e/(TT*w))
 X=matrix(rnorm(N*TT),N)+tcrossprod(theta,as.numeric(1:TT>b))
 sig=sqrt(mean((X[,2:TT]-X[,1:(TT-1)])^2)/2)
 q=estimate(X/sig)
 data.frame(i=i,d,sig=sig,t(estimate(X)),t(setNames(q,paste0(names(q),"E"))))
}
n=as.integer(Sys.getenv("REPS","100"))
out=parallel::mclapply(seq_len(n*nrow(grid)),run,mc.cores=if(.Platform$OS.type=="windows")1L else as.integer(Sys.getenv("CORES","5")),mc.set.seed=FALSE)
stopifnot(all(sapply(out,is.data.frame)))
write.csv(do.call(rbind,out),"fixed.csv",row.names=FALSE)
