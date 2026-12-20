# Run from the repository root. All generated files stay in a temporary directory.
check_tables <- function() {
  root <- getwd()
  reference <- file.path(root, "reference")
  expected <- list.files(reference, pattern = "[.]tex$", recursive = TRUE)
  stopifnot(length(expected) == 11L)
  tmp <- tempfile("panel-breaks-")
  work <- file.path(tmp, "replication")
  stopifnot(dir.create(work, recursive = TRUE))
  on.exit({setwd(root); unlink(tmp, recursive = TRUE)}, add = TRUE)
  inputs <- list.files("replication", pattern = "[.](R|csv|txt)$", full.names = TRUE)
  stopifnot(all(file.copy(inputs, work)))
  setwd(work)
  source("check_refinement.R", local = TRUE)
  source("make_tables.R", local = TRUE)
  matches <- vapply(expected, function(f) {
    actual <- file.path(tmp, f)
    file.exists(actual) && identical(readLines(actual), readLines(file.path(reference, f)))
  }, logical(1))
  if (!all(matches)) stop("Different or missing tables: ", paste(expected[!matches], collapse = ", "))
  message("All 11 archived fragments for Tables 3 to 12 match.")
}
check_tables()

check_adaptive <- function() {
  root <- getwd()
  tmp <- tempfile("direction-")
  stopifnot(dir.create(tmp))
  on.exit({setwd(root); unlink(tmp, recursive=TRUE)}, add=TRUE)
  files <- file.path("adaptive",c("summarize.R","tabulate.R","adaptive-panels.csv"))
  stopifnot(all(file.copy(files,tmp)))
  setwd(tmp)
  source("summarize.R",local=TRUE)
  source("tabulate.R",local=TRUE)
  stopifnot(nrow(d)==3000,all(out$reps==500),!anyDuplicated(d[c("profile","r","replication")]),
            sum(d$inside.short[d$r==0.5]==0)==37,
            all(d$inside==1),max(out$retained.se,out$retained.short.se)<.003,
            max(out$adaptive.se,out$pooled.se,out$oracle.se,out$short.se)<.023,
            identical(readLines("tab_adaptive.tex"),readLines(file.path(root,"adaptive","tab_adaptive.tex"))),
            identical(readLines("tab_adaptive.tex"),readLines(file.path(root,"table2-reference.tex"))),
            isTRUE(all.equal(read.csv("adaptive-summary.csv"),read.csv(file.path(root,"adaptive","adaptive-summary.csv")),tolerance=1e-10)))
  message("The archived adaptive estimates reproduce Table 2 and its summary.")
}
check_adaptive()
