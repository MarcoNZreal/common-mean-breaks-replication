Finite-panel experiment for Section 8.1 and Table 2

Run the following commands in this directory. Use an empty working copy
of the supplied files for a fresh run. The simulation writes its results
here, replacing the working CSVs. The reference table is kept separately.

Rscript summarize.R
Rscript tabulate.R

These two commands rebuild the summary and LaTeX fragment from archived
panel estimates. No compiled code is needed for this step.

To simulate all panels with R and a C++ compiler, run

Rscript validate.R
Rscript adaptive.R

The scripts use R CMD SHLIB to compile scores.cpp into a shared library
if none is present. A current R installation with its development tools
(e.g. Rtools on Windows) suffices. Alternatively, on Linux with GCC run

g++ -std=c++11 -O3 -shared -fPIC scores.cpp -o scores.so

before the two commands. This latter route was tested with R 4.5.0.
No external R packages are needed. The default is 500 replications and
two processes on Unix, one on Windows. The CORES environment variable
allows a different number of Unix workers. REPS can be used for a small
test. Leave it unset to reproduce the paper. Each replication uses its
own seed, independent of the number of workers.

validate.R checks all 193 candidate scores against an R implementation.
It also compares the two window choices with direct calculations from a
fully generated panel. adaptive.R simulates Gaussian block sums rather
than storing the full panel. Conditional Gaussian bridges supply exactly
the additional endpoints needed for the shorter refinement window.
The candidate set is fixed for this design. This is a replication script,
not a general-purpose estimator for arbitrary dimensions and trimming.

Within each replicate the six rows reuse the same noise, support and
signs. The standard and shorter windows use the same data, as do the
oracle and pooled estimators. The shorter window was examined after the
first experiment as a sensitivity check. The true date is 768 throughout.
No result here estimates an asymptotic minimax exponent.

adaptive-panels.csv contains the replicate index, design, coarse date
(pre), the rounded centre, the SLOPE switch (1 selects SLOPE), projected
energy fraction, adaptive date and an indicator that the true date is in
the final search. The suffix .short marks the shorter window. The final
two columns are the pooled and known-direction dates.
adaptive-summary.csv contains row means, standard errors, paired changes
and gains over pooling. change is short minus standard exact recovery.
An .se suffix indicates the standard error of the mean across panels.
tab_adaptive.tex is the LaTeX fragment for Table 2.
