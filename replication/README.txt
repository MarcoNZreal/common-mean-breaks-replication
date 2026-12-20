Pooling, screening and segmentation in the EJS manuscript. These studies use base R only.


Run these commands from the replication directory. See ../README.md for the table map and safe validation procedure.
    Rscript make_tables.R       # rebuild the tables from the CSV files
    Rscript check_refinement.R  # check window refinement and the scale estimate
    sh run_all.sh               # rerun the simulations and verification scripts, then rebuild all tables
The full run overwrites output files. Tables are written to the parent directory and its verify subdirectory.

  s1_rate.R, s1c_dscale.R   two localization scales and the out-of-sample 1/d test
  s2_detect.R               detection boundary
  s3_mask.R                 masking, seeded NOT and repartition
  s4_sparse.R               sparse changes: endpoint-block screening, parity splitting, dense pooling
                            (one cell per call: Rscript s4_sparse.R A 8; then Rscript s4_sparse.R combine)
  s5_local.R                local versus global spacing for seeded NOT
  s6_exact.R                exact recovery (one cell per call: Rscript s6_exact.R direction-exponent 4;
                            then Rscript s6_exact.R combine)
  verify_part1.R, verify_part2.R   additional numerical checks of the population margin and related identities

The original replication snapshot is commit eaad761051794f2a450a294dd89e4be63caaf2d7
at https://github.com/MarcoNZreal/common-mean-breaks-replication .
This revision adds s4_diffuse.R and its panel-level output s4_diffuse.csv.
s3_mask.R averages both break errors within each successful panel before
calculating Monte Carlo standard errors, including the paired after-minus-before
difference. Its seeds and definitions of successful recovery are unchanged.

The sparse study also records empty-selection counts and mean absolute errors
conditional on a nonempty screen for Table 7. Counts are out of all panels;
conditional errors are omitted when the subset is empty.

In common.R, repartition() sorts the input dates and retains a date if the
symmetric window has zero half-width. The optional grid_repartition()
implements the grid rule described in Section 6.1. Both take the output of
cumfull(Y), a vector of preliminary dates and T. Study 3 continues to use
the symmetric rule. Its successful panels never invoke the fallback.
The short refinement check does not modify simulation output.

The grid window in Section 6.1 is (u - L/2, u + L/2]. An earlier version
used u + L as its right endpoint. This did not affect the reported results,
which use symmetric repartition. The test in check_refinement.R checks that
a shift beyond the grid window cannot change the selected date.
