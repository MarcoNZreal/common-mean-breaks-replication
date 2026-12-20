# Finite-panel illustration of Proposition 4.3.
# Run with Rscript adaptive.R in this folder. No add-on packages are required.
options(warn=1)
RNGkind("Mersenne-Twister","Inversion","Rejection")
so <- paste0("scores",.Platform$dynlib.ext)
if (!file.exists(so)) {
  status <- system2(file.path(R.home("bin"), "R"), c("CMD","SHLIB","scores.cpp"))
  if (status != 0 || !file.exists(so)) stop("Compile scores.cpp as described in README.txt")
}
dyn.load(file.path(".",so))
TT <- 1536L
N <- 4096L
s <- 128L
lambda <- 7/16
b <- TT%/%2
w <- lambda*(1-lambda)
L <- log(N/s)
H <- ceiling(TT/log(exp(1)*TT))
dates <- ceiling(lambda*TT):floor((1-lambda)*TT)
Hshort <- ceiling(TT/(4*log(exp(1)*TT)))
round.centre <- function(k,h=H) h*ceiling(k/h-0.5)
centres <- unique(round.centre(dates))
stopifnot(min(centres)-3*H>0,max(centres)+3*H<TT,
          all(abs(centres-b)<=1.5*H))
weights <- sqrt(2*log(exp(1)*N/seq_len(N)))
grid <- 0:ceiling(2*sqrt(log(exp(1)*N)))
null <- sqrt(2*N*((1+grid^2)*pnorm(-grid)-grid*dnorm(grid)))
scores <- function(U) {
  K <- ncol(U)
  m <- .C("score_columns",as.double(U),as.integer(c(N,K,max(grid))),
          weights,null,out=double(3*K))$out
  matrix(m,nrow=3)
}
# Independent R implementation of the two scores, also used for training.
train <- function(v) {
  a <- abs(v)
  ord <- order(a,decreasing=TRUE)
  p <- numeric(N)
  p[ord] <- pmax(0,-isoreg(weights-a[ord])$yf)
  sl <- sqrt(sum(p^2))
  sc <- vapply(grid,function(j) sqrt(sum(pmax(a-j,0)^2)),numeric(1))-null-grid
  best <- which.max(sc)
  soft <- max(0,sc)
  F <- max(sl,soft)
  B <- 2+log1p(N/(1+F^2))
  take.sl <- sl >= F/B
  h <- sign(v)*if (take.sl) p else pmax(a-grid[best],0)
  if (!any(h!=0)) h[1L] <- 1
  list(dir=h/sqrt(sum(h^2)),slope=take.sl,score=c(sl,soft,sqrt(sum(a^2))))
}
# Simulate sums on disjoint blocks between all required endpoints.
# Every possible candidate date, training and refinement endpoint is retained.
cuts <- sort(unique(c(0,centres-3*H,dates,b,centres+3*H,TT)))
lens <- diff(cuts)
id <- match(dates,cuts)
small.centres <- unique(round.centre(dates,Hshort))
extra <- sort(setdiff(c(small.centres-3*Hshort,small.centres+3*Hshort),cuts))
stopifnot(min(extra)>0,max(extra)<TT)
cuts.all <- sort(c(cuts,extra))
# Insert additional endpoints by conditional Gaussian bridges in the two
# constant-mean outer stretches. This keeps the same panels for both choices.
augment <- function(P,z.extra) {
  all <- matrix(0,N,length(cuts.all))
  all[,match(cuts,cuts.all)] <- P
  for (j in seq_along(extra)) {
    k <- match(extra[j],cuts.all)
    l <- k-1L
    u <- match(min(cuts[cuts>extra[j]]),cuts.all)
    x <- cuts.all[k]-cuts.all[l]
    y <- cuts.all[u]-cuts.all[k]
    all[,k] <- (y*all[,l]+x*all[,u])/(x+y)+sqrt(x*y/(x+y))*z.extra[,j]
  }
  all
}
get.paths <- function(z,theta) {
  sums <- sweep(z,2,sqrt(lens),"*") + tcrossprod(theta,diff(pmax(cuts-b,0)))
  P <- matrix(0,N,length(cuts))
  for (k in seq_along(lens)) P[,k+1] <- P[,k]+sums[,k]
  P
}
estimate <- function(P,theta,z.extra,check=FALSE) {
  total <- P[,ncol(P)]
  U <- sweep(tcrossprod(total,dates/TT)-P[,id],2,sqrt(dates*(TT-dates)/TT),"/")
  vals <- scores(U)
  if (check) {
    ref <- apply(U,2,function(col) train(col)$score)
    stopifnot(max(abs(ref-vals))<1e-8)
  }
  pre <- dates[which.max(pmax(vals[1,],vals[2,]))]
  unit <- theta/sqrt(sum(theta^2))
  refine <- function(H,P,cuts) {
    cc <- round.centre(pre,H)
    lo <- cc-3*H
    hi <- cc+3*H
    left <- P[,match(lo,cuts)]
    right <- P[,match(hi,cuts)]
    V <- sqrt(lo*(TT-hi)/(lo+TT-hi))*((total-right)/(TT-hi)-left/lo)
    fit <- train(V)
    k <- dates[abs(dates-cc)<=1.5*H]
    j <- k-lo
    n <- hi-lo
    Q <- as.vector(crossprod(fit$dir,P[,match(k,cuts)]-left))
    Q <- (Q-(j/n)*sum(fit$dir*(right-left)))/sqrt(j*(n-j)/n)
    c(centre=cc,slope=as.integer(fit$slope),retained=sum(unit*fit$dir)^2,
      adaptive=k[which.max(Q^2)],inside=as.integer(b %in% k))
  }
  original <- refine(H,P,cuts)
  short <- refine(Hshort,augment(P,z.extra),cuts.all)
  oracle <- as.vector(crossprod(unit,U))
  c(pre=pre,original,setNames(short,paste0(names(short),".short")),
    pooled=dates[which.max(vals[3,])],oracle=dates[which.max(oracle^2)])
}
design <- data.frame(r=c(0.5,1,2,4,2,4),profile=c(rep("equal",4),rep("unequal",2)))
signal <- function(r,profile) {
  # Randomize support and signs to cover the zero-direction convention as well.
  energy <- rep(2*r*L/(w*TT),s)
  if (profile=="unequal") {
    energy[-1] <- 2*0.9*L/(w*TT)
    energy[1] <- 2*s*r*L/(w*TT)-sum(energy[-1])
  }
  v <- numeric(N)
  v[sample.int(N,s)] <- sqrt(energy)*sample(c(-1,1),s,replace=TRUE)
  stopifnot(abs(w*TT*sum(v^2)/(2*s*L)-r)<1e-10)
  v
}
one <- function(i,check=FALSE) {
  set.seed(20261221L+i)
  z <- matrix(rnorm(N*length(lens)),N)
  support <- sample.int(100000000L,1L)
  z.extra <- matrix(rnorm(N*length(extra)),N)
  t(vapply(seq_len(nrow(design)),function(g){
    set.seed(support)
    theta <- signal(design$r[g],design$profile[g])
    estimate(get.paths(z,theta),theta,z.extra,check=check && g==3L)
  },numeric(13)))
}
if (Sys.getenv("CHECK")=="yes") {
  print(one(1L,TRUE))
  set.seed(75)
  xx <- cbind(rep(0,N),rnorm(N),rnorm(N,1),rep(5,N),rep(c(-2,4),N/2))
  stopifnot(max(abs(scores(xx)-apply(xx,2,function(u)train(u)$score)))<1e-8)
  cat("All candidate scores checked with R.\n")
} else {
  reps <- as.integer(Sys.getenv("REPS","500"))
  cores <- if (.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("CORES","2"))
  rows <- parallel::mclapply(seq_len(reps),one,mc.cores=cores,mc.set.seed=FALSE)
  stopifnot(all(vapply(rows,is.matrix,logical(1))))
  dat <- data.frame(replication=rep(seq_len(reps),each=nrow(design)),design,
                    do.call(rbind,rows),row.names=NULL)
  write.csv(dat,"adaptive-panels.csv",row.names=FALSE)
  source("summarize.R")
  source("tabulate.R")
}
