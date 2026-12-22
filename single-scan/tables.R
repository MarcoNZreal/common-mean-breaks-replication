# Run in the root of the extracted replication archive.
# Produces the numeric columns of Tables 2 and 3 from individual panel results.
build <- function(dir) {
  wd <- getwd()
  on.exit(setwd(wd))
  setwd(dir)
  invisible(capture.output(source("summary.R", local=TRUE)))
  read.csv("summary.csv",stringsAsFactors=FALSE)
}
A <- build(".")
B <- build("fresh")
row <- function(r,m,group="All") {
  z <- r[r$method==m & r$group==group,,drop=FALSE]
  stopifnot(nrow(z)==1)
  z
}
tab2 <- function(r,lab,ms,methods) do.call(rbind,lapply(seq_along(ms),function(k){
   m <- ms[k]
   me <- if(m %in% c("pool","oracle")) m else paste0(m,"E")
   z <- row(r,m); y <- row(r,me)
   data.frame(experiment=lab,rule=methods[k],mae=z$mae,exact=z$exact,
              estimated_mae=y$mae,estimated_exact=y$exact)
}))
nm <- c("Wang--Samworth","Reference mixture","Soft-threshold scan")
t2 <- rbind(tab2(A,"A",c("full","mode","soft"),nm),
            tab2(B,"B",c("ws","ref","soft","pool","oracle"),c(nm,"Pooling","Known direction")))
tab3 <- function(r,lab,gs) do.call(rbind,lapply(c(paste0("s=",gs),"All"),function(g){
   z <- row(r,"softE",g)
   data.frame(experiment=lab,group=g,exact_gain_pp=z$gain,se_pp=z$seh,
              mae_difference=z$diff,se_dates=z$se)
}))
t3 <- rbind(tab3(A,"A",c(3,12,32)),tab3(B,"B",c(4,16,64)))
write.csv(t2,"table2.csv",row.names=FALSE)
write.csv(t3,"table3.csv",row.names=FALSE)
print(t2,digits=6,row.names=FALSE)
print(t3,digits=6,row.names=FALSE)
print(subset(read.csv("fresh/errors.csv"),method %in% c("wsE","softE")),digits=5,row.names=FALSE)

