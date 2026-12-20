# Sharp sparsity transitions for dating common mean breaks in panels

Replication materials for the EJS manuscript by Marco Reale, Chris Price and Blair Robertson. All observations are simulated. The complete numerical tables can be regenerated from the supplied results with R alone.

## Versions

- **EJS manuscript (v2.0)** includes the adaptive estimator, the window sensitivity study and scripts for all simulation tables.
- [Original replication snapshot](https://github.com/MarcoNZreal/common-mean-breaks-replication/tree/eaad761051794f2a450a294dd89e4be63caaf2d7) is the version cited in the earlier arXiv manuscript.

The optional grid refinement keeps the corrected window of length L and its regression test. The simulations of multiple breaks use symmetric repartition.

## Check the tables

Run this from the top-level directory.

~~~sh
Rscript check.R
~~~

This rebuilds Tables 2–12 in temporary directories from the saved results and compares their LaTeX fragments with the manuscript references. It also checks the grid refinement, paired differences, sample counts and summary statistics. It leaves the archived files intact. Table 1 and Figure 1 are theoretical and are defined in the manuscript.

## Repeat the simulations

Use a working copy. A full rerun replaces working CSVs and can take considerable time. The two groups of experiments can be run separately.

~~~sh
(cd adaptive && Rscript validate.R && Rscript adaptive.R)
(cd replication && sh run_all.sh)
Rscript check.R
~~~

For Table 2 use R with its C++ development tools. See [the adaptive study instructions](adaptive/README.txt). For Tables 3–12 use R and a POSIX shell. See [the other simulation instructions](replication/README.txt). All seeds are fixed. Software and numerical libraries can affect last-digit rounding. The original study designs are unchanged. The EJS table numbering and horizontal padding of Table 7 differ from the earlier paper.

| Table | Study | Script | Fragment |
|---|---|---|---|
| 2 | Direction estimation and choice of window | adaptive/adaptive.R | tab_adaptive.tex |
| 3 | Two localization scales | s1_rate.R | tab_rate.tex |
| 4 | Exact recovery | s6_exact.R | tab_exact.tex |
| 5 | Masking and seeded segmentation | s3_mask.R | tab_mask.tex |
| 6 | Distance to the endpoint | s1c_dscale.R | tab_dscale.tex |
| 7 | Sparse changes and screening | s4_sparse.R | tab_sparse.tex and tab_screening.tex |
| 8 | Local spacing | s5_local.R | tab_local.tex |
| 9 | Null calibration | s2_detect.R | verify/tab_s2crit.tex |
| 10 | Detection power | s2_detect.R | tab_detect.tex |
| 11 | Medians and error ratios | s1_rate.R | verify/tab_s1extra.tex |
| 12 | Refinement after successful detection | s3_mask.R | tab_repart.tex |

The scripts for Tables 3–12 are in replication/. The diffuse sparse experiment in Appendix C.3 uses s4_diffuse.R and s4_diffuse.csv. Its results appear in the text. Individual LaTeX fragments are identified in the manuscript by BEGIN and END comments.

The code is distributed under the [MIT License](LICENSE).
