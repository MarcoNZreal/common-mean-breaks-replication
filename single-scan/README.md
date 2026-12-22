# Sharp sparsity transitions for dating common mean breaks in panels

Replication files for the single-scan study by Marco Reale, Chris Price and Blair Robertson.
All observations are simulated. The scripts and tables in this directory form a self-contained study.

- [Soft-threshold estimator](soft_scan.R)
- [Table 2, exact recovery and mean absolute error](table2.csv)
- [Table 3, paired differences and Monte Carlo standard errors](table3.csv)

## Quick start

Run the following commands from the single-scan directory. The estimator, numerical
checks and reproduction of the two simulation tables from stored draws need only base R
and its standard packages. No internet connection is required for these steps.

~~~sh
Rscript check.R
Rscript tables.R
~~~

The first command compares scores with direct differences of means and
numerical integration, tests invariance, and checks the correlation and
slope identities. The second prints the two simulation tables and writes
table2.csv and table3.csv at full precision. The fixed-s table in Section 2
is obtained directly from Proposition 2.5. Tables use nearest rounding,
with half values rounded away from zero. Percentages are on a 0 to 100 scale.

## Using the estimator

Rows are times and columns are series. The result is the last pre-break index.
The default sigma is the known common standard deviation 1.

~~~r
source("soft_scan.R")
set.seed(105)
Y <- matrix(rnorm(160*50),160,50)
Y[81:160,1:6] <- Y[81:160,1:6]+1.5
soft_scan(Y,sigma=1,lambda=.25)
out <- soft_scan(Y,sigma=1,lambda=.25,details=TRUE)
out$date
out$threshold
soft_scan(Y,sigma=NULL,lambda=.25)
~~~

The last call uses a first-difference estimate and is outside the theory.
If all scores vanish, the first admissible date wins and the threshold is
NA. There is one scan over all dates. The penalty is 0.25 times the natural logarithm of one plus the threshold. It requires neither a threshold tuning step nor a guess
for the support size.

## What is stored

A uses the original 12,000 Gaussian panels, generated from seed 6271000+i.
The file fixed.csv contains the prior benchmark estimates. Its full and mode
columns denote Wang--Samworth with all columns for projection and restricted
dates for location, and the diffuse reference mixture. Extra raw, trim and
med columns are retained for traceability and do not enter the paper.
soft.csv contains the single-scan dates for exactly those panels. summary.R
checks agreement on identifiers, model parameters and estimated scales.

B uses 4,320 new panels, seed 23081000+i. In fresh/fresh.csv, pool and
oracle denote pooling and the true-direction reference. ws, ref and soft
denote Wang--Samworth, the diffuse reference mixture and the proposed scan.
The mixture uses the Gaussian component described in Section 6.

Both designs use one row per panel. b is the true date, s the number of
affected series, r the quantity r_T^star, sig the plug-in scale and i the
panel ID. E, G and U in profile denote equal energies, rescaled squared
normal energies and the unequal design. A suffix E on an estimate means
estimated scale. threshold and j record the winning soft threshold.
Each summary.R writes cells.csv, summary.csv and errors.csv. The paired
differences subtract Wang--Samworth at the same scale. MAE uses all draws.
miss_distance conditions on an incorrect estimate and mae20 is the average of absolute errors after replacing errors smaller than 20 dates by zero. Experiment B includes date randomization within each design cell.
The empirical comparisons give equal weight to cells within each design.

## Regenerating the draws

Use R 4.x, C++11, a single BLAS thread and InspectChangepoint version 1.2.
The original runs sourced its R files without the optional RSpectra package,
so the leading singular vector came from base svd. Version 1.2 prints
repeated missing-RSpectra notices when it falls back to base svd.
An installed copy of InspectChangepoint 1.2 is also supported. Alternatively
extract the version 1.2 sources as InspectChangepoint-master inside baseline/
and fresh/ or point WS_DIR to the absolute path of the extracted source tree.
The [original source archive](https://codeload.github.com/cran/InspectChangepoint/tar.gz/refs/heads/master) had SHA256 checksum

`5238568726507347a30a4c083ded4d290ae6026b4483f77eb808b317952bd535`

If the development branch changes, obtain version 1.2 from CRAN.
The external package is not bundled. Differences in SVD routines can
affect finite-precision ties. Use CORES=1 on Windows. The Unix default
is five workers. Each seed is set independently of worker order.

Run these commands from the single-scan directory in a working copy. They replace the saved
draws in that copy. Keep REPS at its default of 100 in baseline/.

~~~sh
Rscript study.R
cd baseline
R CMD SHLIB scores.cpp
Rscript study.R
cd ..
Rscript -e 'file.copy("baseline/fixed.csv","fixed.csv",overwrite=TRUE)'
cd fresh
R CMD SHLIB scores.cpp
Rscript fresh.R
cd ..
Rscript tables.R
~~~

On Linux the equivalent build command for each scores.cpp is
~~~sh
g++ -O3 -std=c++11 -fPIC -shared scores.cpp -o scores.so
~~~

The shared library is used only to accelerate the diffuse reference mixture.
It interpolates coordinate log factors at spacing 1/32. The new estimator
itself uses the same base R function in both designs.

