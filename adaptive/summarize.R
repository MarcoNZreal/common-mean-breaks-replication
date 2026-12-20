d <- read.csv("adaptive-panels.csv")
b <- 768L
stopifnot(all(d$retained>=0 & d$retained<=1+1e-12),all(d$centre %in% c(740,925)))
out <- do.call(rbind,lapply(split(d,list(d$profile,d$r),drop=TRUE),function(x){
  a <- as.numeric(x$adaptive==b)
  a2 <- as.numeric(x$adaptive.short==b)
  p <- as.numeric(x$pooled==b)
  o <- as.numeric(x$oracle==b)
  v <- x$retained
  se <- function(z) sd(z)/sqrt(length(z))
  data.frame(profile=x$profile[1],r=x$r[1],reps=nrow(x),slope=mean(x$slope),
             retained=mean(v),retained.se=se(v),adaptive=mean(a),adaptive.se=se(a),
             pooled=mean(p),pooled.se=se(p),oracle=mean(o),oracle.se=se(o),
             gain=mean(a-p),gain.se=se(a-p),short=mean(a2),short.se=se(a2),
             change=mean(a2-a),change.se=se(a2-a),gain.short=mean(a2-p),gain.short.se=se(a2-p),
             retained.short=mean(x$retained.short),retained.short.se=se(x$retained.short),
             inside.short=mean(x$inside.short),MAE=mean(abs(x$adaptive-b)))
}))
out <- out[order(out$profile,out$r),]
write.csv(out,"adaptive-summary.csv",row.names=FALSE)
print(out,digits=4)
