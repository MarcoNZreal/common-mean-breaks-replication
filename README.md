# Common Mean Breaks in Panels

Replication materials for **Common Mean Breaks in Panels: Non-asymptotic Localization, Exact Recovery and the Cost of an Unknown Sparse Support** by Marco Reale, Chris Price and Blair Robertson, University of Canterbury.

The repository contains the R simulation scripts, fixed seeds, archived numerical results and LaTeX table fragments for the main text and Appendices S1 and S2. All data are simulated. No external data, contributed R packages or LaTeX installation are needed for the checks.

## Check the archived results

From the repository root, run

~~~sh
Rscript check.R
~~~

The check runs the refinement and paired-difference tests, regenerates tables from the archived CSV files in a temporary directory and compares them line by line with the fragments in [reference](reference/). The expected final message is

> All 11 LaTeX fragments match the 10 numbered tables in the paper.

Table S2 contains two fragments. This check verifies table generation and selected numerical procedures. To regenerate the underlying Monte Carlo samples, use the full run below.

## Rebuild the tables on disk

~~~sh
cd replication
Rscript make_tables.R
~~~

This writes tab_*.tex files to the repository root and verify/ and updates replication/rate_fit.txt. The extra tab_v*.tex files report numerical checks. The reference directory remains unchanged. To compare with the combined arXiv source, look for the matching filename between the % BEGIN and % END comments in the manuscript.

## Reproduce the simulations

Use a fresh checkout or working copy. **The full run overwrites the working CSV files** and may take considerable time. It requires Rscript and a POSIX shell. From the repository root run

~~~sh
(cd replication && sh run_all.sh)
Rscript check.R
~~~

The driver runs the design cells, combines the results, performs the numerical checks and rebuilds the tables. The last command compares the regenerated tables with the archived paper. The scripts set their own seeds. Software versions, numerical libraries and rounding can affect exact comparisons. Record your R environment with `Rscript -e 'sessionInfo()'` when investigating differences.

## Match results to the paper

All scripts below are in [replication](replication/). The common estimation routines are in [common.R](replication/common.R).

| Table | Study | R script | LaTeX fragment |
| --- | --- | --- | --- |
| 1 | Two localization scales | s1_rate.R | tab_rate.tex |
| 2 | Exact recovery | s6_exact.R | tab_exact.tex |
| 3 | Masking and seeded segmentation | s3_mask.R | tab_mask.tex |
| S1 | Dependence on distance to the endpoint | s1c_dscale.R | tab_dscale.tex |
| S2 | Sparse changes and screening | s4_sparse.R | tab_sparse.tex and tab_screening.tex |
| S3 | Local spacing | s5_local.R | tab_local.tex |
| S4 | Null calibration | s2_detect.R | verify/tab_s2crit.tex |
| S5 | Detection power | s2_detect.R | tab_detect.tex |
| S6 | Medians and error ratios | s1_rate.R | verify/tab_s1extra.tex |
| S7 | Refinement after successful detection | s3_mask.R | tab_repart.tex |

The diffuse sparse experiment in Appendix S1.3 uses s4_diffuse.R and s4_diffuse.csv. Its results appear in the text. The two verify_part scripts produce eight verification CSV files. See [run_all.sh](replication/run_all.sh) for the complete order of execution and [simulation notes](replication/README.txt) for the individual studies. Run all cells in a design before combining them.

## Version and license

The paper cites [the original simulation snapshot](https://github.com/MarcoNZreal/common-mean-breaks-replication/tree/eaad761051794f2a450a294dd89e4be63caaf2d7). This version includes the diffuse sparse design, screening diagnostics, paired standard errors and grid refinement. The simulation scripts and archived output match the replication archive accompanying the combined manuscript.

The code is distributed under the [MIT License](LICENSE).
