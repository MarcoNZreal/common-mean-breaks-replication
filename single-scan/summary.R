x=read.csv('fixed.csv');a=read.csv('soft.csv')
stopifnot(identical(x[,1:6],a[,1:6]),nrow(x)==12000)
x=cbind(x,a[,-(1:6)])
ms=c('full','mode','soft')
ms=c(ms,paste0(ms,'E'))
s1=function(x){
 e=abs(as.matrix(x[,ms])-x$b)
 hit=100*(e==0)
 ref=c(rep(1,3),rep(4,3))
 d=e-e[,ref];h=hit-hit[,ref]
 data.frame(method=ms,mae=colMeans(e),exact=colMeans(hit),diff=colMeans(d),gain=colMeans(h),se=apply(d,2,sd)/10,seh=apply(h,2,sd)/10)
}
cells=do.call(rbind,lapply(split(x,list(x$b,x$s,x$r,x$profile),drop=TRUE),function(z){
 stopifnot(nrow(z)==100)
 data.frame(b=z$b[1],s=z$s[1],r=z$r[1],profile=z$profile[1],s1(z))
}))
write.csv(cells,"cells.csv",row.names=FALSE)
avg=function(a)do.call(rbind,lapply(ms,function(m){
 z=a[a$method==m,];n=nrow(z)
 data.frame(method=m,t(colMeans(z[6:9])),se=sqrt(sum(z$se^2))/n,seh=sqrt(sum(z$seh^2))/n)
}))
groups=c(list(All=cells,Edge=subset(cells,b!=80 & b!=128),Near=subset(cells,b==80),Centre=subset(cells,b==128)),split(cells,paste0("s=",cells$s)),split(cells,paste0("r=",cells$r)),split(cells,cells$profile))
res=do.call(rbind,lapply(names(groups),function(g)data.frame(group=g,avg(groups[[g]]))))
write.csv(res,'summary.csv',row.names=FALSE)
print(subset(res,group=='All' | method=='softE'),digits=4)
print(table(x$thresholdE,useNA="always"))

tails=do.call(rbind,lapply(ms,function(m){
 e=abs(x[[m]]-x$b)
 data.frame(method=m,miss_distance=mean(e[e>0]),p10=100*mean(e>=10),p20=100*mean(e>=20),mae20=mean(e*(e>=20)))
}))
print(tails)
write.csv(tails,"errors.csv",row.names=FALSE)
