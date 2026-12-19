## Run in the replication directory with Rscript check_refinement.R.
source("common.R")
tt <- 64L
base_panel <- matrix(c(seq_len(tt) %% 5, seq_len(tt) %% 7), ncol = 2)
panel <- base_panel
panel[17:32, ] <- panel[17:32, ] + 100
cs <- cumfull(panel)
for (fn in list(repartition, grid_repartition)) {
  stopifnot(length(fn(cs, integer(0), tt)) == 0L,
            all(fn(cs, c(63, 1), tt) == c(1, 63)),
            all(fn(cs, c(33, 15), tt) == c(16, 32)))
}
## A selected split at 1 on the first length-four seed must be retained.
spike <- matrix(0, nrow = tt, ncol = 2)
spike[1, 1] <- 1000
fam <- seeded_family(tt)
sf <- cumfull(spike)
fits <- seeded_not(seeded_scan(sf, fam, 2L), fam, 100)
stopifnot(length(fits) == 1L, fits[1] == 1L, repartition(sf, fits, tt) == 1L)
## On a flat criterion the leftmost split reveals how a centre tie was broken.
## At date 17, step 2 gives centre 16, window (8,24], first admissible date 10.
stopifnot(grid_repartition(cumfull(0 * panel), 17L, tt) == 10L)
## The window has length L: with a preliminary date at 17 it is (8,24], so a step at 28 lies
## outside it and the criterion stays flat, returning the first admissible date.
far_step <- 0 * panel
far_step[29:tt, ] <- 100
stopifnot(grid_repartition(cumfull(far_step), 17L, tt) == 10L)
## Paired differences ignore shifts at even dates. Only one coordinate
## of the pair (17,18) changes when a single series jumps at date 17.
pdiffs <- function(y) y[seq(2, tt, 2), , drop = FALSE] - y[seq(1, tt, 2), , drop = FALSE]
odd_panel <- base_panel
odd_panel[18:tt, 1] <- odd_panel[18:tt, 1] + 100
stopifnot(identical(pdiffs(panel), pdiffs(base_panel)),
          sum(pdiffs(odd_panel) != pdiffs(base_panel)) == 1L,
          sig_hat(panel) == sig_hat(base_panel),
          isTRUE(all.equal(sig_hat(3 * panel), 3 * sig_hat(panel))))
cat("Refinement and paired-difference checks passed.\n")

