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
  message("All 11 LaTeX fragments match the 10 numbered tables in the paper.")
}
check_tables()
