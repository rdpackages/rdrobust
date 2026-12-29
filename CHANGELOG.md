# Changelog

## Unreleased

- R, Python and Stata: `cr2` and `cr3` standard errors no longer depend on the
  units of the running variable. The leverage adjustment was computed in those
  units and was lost, or replaced by rounding error, for large or small
  bandwidths.
  - `cr3` in R and Stata: the robust standard error was too small once `b`
    passed about 4,000 units of x with `p = 1`, 200 with `p = 2` and 35 with
    `p = 3`, and likewise for small `b`. On simulated data with 12 clusters it
    fell from 0.389 to 0.314. Conventional standard errors were affected from
    one order of the polynomial higher.
  - `cr2` in the three languages: the robust standard error could be off by
    orders of magnitude, with `p = 2` from about 1,000 units of x. In R and
    Python only when `h` differs from `b`.
- R, Python and Stata: with `h` larger than `b`, the `cr2` robust standard
  error was wrong in any units for clusters with few observations inside `b`.
  On the Senate data (clusters by state, `h = 25`, `b = 18`, `p = 2`) it was
  3.891 in R and is now 3.702.
- R, Python and Stata: a cluster without which the fit is not identified
  (leverage 1) now enters through a generalized inverse. `cr3` could return
  rounding error in that case.
- Stata: with `p = 0`, `cr2` and `cr3` returned the CR1 conventional standard
  error, also when selecting the bandwidth.
- These changes do not affect point estimates at given bandwidths or the other
  `vce` options. Bandwidths selected with `cr2` or `cr3` use the same
  variances: they can change with `stdvars` off and in Stata with `p = 0`, and
  by little otherwise.
- Python (PR #35): with `q` above `p + 1`, the automatic bandwidth `h` used the
  wrong coefficient of the pilot polynomial and, with `stdvars=False`, depended
  on the units of the running variable. It now agrees with R and Stata. On the
  Senate data with `q = 3` it was 12.106 and is now 11.417. Results with the
  default `q` are unchanged. Thanks to M-Colley for the fix.
- Python (PR #36): with an empty bin, `rdplot` reported wrong average and
  median bin lengths (`bin_avg`, `bin_med`). On the Senate data with
  `binselect="qsmv"` the average on the right was 2.083 and is now 2.040, as
  in R. The plot does not change. Thanks to M-Colley for the fix.
- R (PR #37): `rdplot` could leave observations out of the plot without a
  message.
  - With evenly spaced bins, rounding could put the largest score in an extra
    bin that was not plotted. Thanks to M-Colley for the fix.
  - With quantile-spaced bins the last bin on a side could be lost, for
    example with 49, 98 or 103 bins, or `rdplot` stopped with an error.
  - When `scale` or `nbins` gave a fraction, the last bin on each side was not
    plotted. On the Senate data with `scale=0.5` this left out 216 of 1,297
    observations. The number of bins is now rounded, as in Stata.
- Python: when `scale` or `nbins` gives a fraction, `rdplot` now rounds the
  number of bins too. It cut the fraction off, so a side could have one bin
  fewer than in Stata, and it stopped with an error when less than one bin was
  left. It also stopped with `binselect="es"` or `"qs"` when the outcome was
  constant on one side. That side now has one bin, as in R.
- R, Python and Stata: `rdplot` selected a wrong number of bins when the scores
  were far from 0 compared with their range, as with years. The polynomials
  behind the selection were fitted in powers of the running variable, which is
  inaccurate there. They are now fitted in the scores of each side less their
  mean, scaled to [-1, 1].
  - With simulated scores from 1960 to 2020 and the cutoff at 1990, the default
    call gave 28, 6 and 94 bins on the right in R, Python and Stata. It now
    gives 131 in the three languages.
  - In Stata the number of bins was also wrong, with any cutoff, when the
    scores went beyond about 10,000 or stayed below about 0.001.
- Stata: `rdplot` drew no polynomial fit, without a message, when scores were
  more than about 10,000 from the cutoff or all within about 0.001 of it. With
  `covs()`, the covariate coefficients were then wrong, and so was the fit on
  the other side of the cutoff if it was drawn.
- Python: `rdplot` could draw a wrong polynomial fit and select a wrong number
  of bins, without a message, when the scores or the outcome were stored as
  integers, as in many files read with `pandas.read_stata`. Their powers
  overflowed. Integers are now converted to floats.
- R, Python and Stata: the units of the covariates no longer matter in
  `rdrobust`, `rdbwselect` and `rdplot`. A covariate was left out, without a
  message, when another one was tens of millions of times larger, such as a
  share next to a population. The test for collinearity compared covariates in
  their own units. Each one is now divided by its size, the root mean square of
  its values other than 0, and the test uses its residuals from the polynomial.
  - With two simulated covariates, multiplying one by 1e8 moved the default
    estimate from 0.563 (0.079) to 0.666 (0.191). It now stays at 0.563 (0.079).
  - Automatic bandwidths could be rounding error when covariates were collinear
    within a pilot fit but not in all the data: for example a set of dummies
    whose omitted category only appears far from the cutoff. They differed
    between languages and, with repeated scores, with the order of the rows.
    They no longer do.
  - When the data do not determine the coefficients of the covariates, as with
    shares that add up to 1, or with more covariates than observations within
    `h`, results can change: the solution with the smallest coefficients is now
    found in those sizes. Other results change only by rounding error.
  - R: `ginv.tol` is now compared with the mean square of those residuals. The
    default is still 1e-15.
  - Python: covariates with small values were dropped as collinear, or stopped
    `rdrobust` with an error, when their norm was below 1e-5. When covariates
    are collinear, the last one is now left out, as in R. Which one it was
    depended on their units, and collinear covariates stored as `float32`,
    `bool` or small integers could all be kept.
  - Stata: `covs_drop(invsym)` and `covs_drop(off)` have not changed. Covariates
    with values below about 1e-11 are still dropped, with a message, by Stata's
    `_rmcoll`.
- R and Python: with clusters, `b` equal to `h` and `q` above `p + 1`, the robust
  standard error was wrong, almost always too small, and so were its p-value and
  interval. `b` equals `h` when only `h` is given and with `rho = 1`. The default
  `q` is not affected. The standard error was the one of the fit of order `q`,
  whose estimate is the bias-corrected one only when `q` is `p + 1`.
  - On the Senate data (clusters by state, `h = 18`, `q = 3`) it was 2.598 and is
    now 5.908, as in Stata.
  - It had been so since R 4.0.0 and Python 2.0.0. Estimates, conventional
    standard errors and all other calls do not change. `V_rb_l` and `V_rb_r` now
    have `p + 1` rows and columns in that case, as in Stata.
- Stata: four numerical faults in the compiled library, `lrdrobust.mlib`, which
  was built again.
  - Stata 16, `cr2` and `cr3`: when all clusters have the same scores, as in a
    balanced panel with time as the score, a routine of Mata can return missing
    values without an error. The conventional `cr2` standard error was then
    missing. After the changes to `cr2` and `cr3` above, which have been on
    GitHub since December 28, those clusters were left out without a message
    instead: `cr2` and `cr3` standard errors were too small, some of them 0, and
    automatic bandwidths were wrong. That happened in 99 of 648 simulated panels,
    and in 104 of 188 calls that also had weights, covariates, a fuzzy design,
    another `b` or `q`, or an automatic bandwidth. It happened rarely with
    clusters of one observation. StataNow 19.5 has not shown the fault.
  - Stata 16, many covariates: when many of them are the same inside `h`, such as
    category by date dummies, another routine of Mata can return wrong numbers.
    The coefficients of the covariates and the estimates were then wrong, without
    a message. In simulated calls with 47 to 98 such dummies and `h` given this
    happened in 4 of 987, with estimates like 1.2e9 instead of 0.70. StataNow 19.5
    has not shown this fault either.
  - `rdrobust` stopped with "Invertibility problem" when scores were in large
    units, such as population or sales, or in very small ones: by default from
    about 50,000,000 from the cutoff, with `p(2)` from about 300,000 and with
    `p(3)` from about 30,000. With `stdvars(off)` the automatic bandwidth was
    wrong, without a message, from about 18,000, 3,000 and 1,000 in turn.
    Results no longer depend on the units of the scores.
  - The automatic bandwidth had rounding error when the mean of a covariate was
    many times its standard deviation, or when a covariate was almost a
    polynomial in the score. With a mean of 1,000,000 standard deviations and
    `p(2)`, `h` was 0.330 in Stata 16.1, 0.473 in StataNow 19.5, 0.468 in R and
    0.346 in Python on the same simulated data. It is now 0.383 in all of them:
    the change to covariates above corrected R and Python. `covs_drop(invsym)`
    and `covs_drop(off)` do not change.
  - Other results do not change. With covariates, automatic bandwidths move by
    rounding error.

## December 22, 2026 update: R 4.1.5, Python 2.1.4

- R and Python (PR #33): `rdrobust` and `rdbwselect` now exclude zero-weight
  observations before counting observations and distinct scores, selecting
  bandwidths and fitting the model. With tied scores, nearest-neighbor
  inference could give incorrect standard errors in R or cause an indexing
  error or unstable bandwidths in Python. Thanks to Auxes1s for the
  reproduction and the fix to how the nearest-neighbor search counts ties.
- Python: `rdbwselect` now uses the distinct scores needed by `bwcheck`
  even with `masspoints="off"`.

## December 21, 2026 update: R 4.1.4, Python 2.1.3, Stata 11.1.3

- R and Python (PR #31): `rdplot` with covariates now handles one occupied
  bin on either side. It uses observed bin means directly and keeps the
  covariate adjustment for the polynomial curves. Thanks to soodoku for
  the R fix and charlescoverdale for identifying the Python equivalent.
- R, Python and Stata (PR #29): conventional HC1 and CR1 corrections now
  count only observations and clusters with positive estimation weight on
  each side, including in fuzzy first stages. A wider bias bandwidth could
  previously reduce conventional standard errors. Robust bias-corrected
  inference is unchanged. Thanks to Auxes1s for the R and Python fix.
- Stata: long covariate lists no longer trigger r(130) during sample
  selection. The estimation sample and generated plot variables now use
  the same complete cases as the fitted model.

## December 7, 2026 update: R 4.1.3, Python 2.1.2, Stata 11.1.2

- Fuzzy RD with `scalepar` different from 1: standard errors, confidence
  intervals and p-values were wrong (R, Python, Stata). The delta-method
  weights used the reduced-form estimate already multiplied by `scalepar`,
  while the variance is multiplied by `scalepar^2` afterwards, so the
  first-stage term was scaled twice. `scalepar = s` now gives the same
  inference as multiplying the outcome by `s`: on a simulated fuzzy design
  with `scalepar = -1` the robust standard error was 2.258 and is now 0.602.
  Point estimates, sharp designs and all results with `scalepar = 1` are
  unchanged. Present in all earlier versions. Reported and fixed in R and
  Python by Chen-Yang Su (PR #30).

## November 16, 2026 update: R 4.1.2

R only. Python `2.1.1` and Stata `11.1.1` already computed the floor below
correctly and are unchanged.

- R: with `bwcheck` set, `masspoints = "off"` and a variance other than
  `vce = "nn"`, the data are not sorted by `x`, and the bandwidth floor on the
  right of the cutoff was read from the distinct values of `x` in data order
  instead of the `bwcheck`-th closest one. The selected bandwidths, and so every
  estimate, depended on the row order of the data. On the Senate data with
  `vce = "hc1"` and `bwcheck = 20`, six random row orders gave point estimates
  from 7.20 to 7.42; every order now gives 7.4175, as sorted data and the
  Python port do. Affects `rdrobust()` and `rdbwselect()` in R 4.0.0 to 4.1.1
  (R 3.0.0 stopped with an error in this configuration).

## October 1, 2026 update: R 4.1.1, Python 2.1.1, Stata 11.1.1

Fixes from a three-language audit. R `4.1.1` replaces the unreleased GitHub
`4.1.0` as the next CRAN version; Python `2.1.1` and Stata `11.1.1` carry the
same fixes.

Changes in results:

- Sharp RD with covariates and `deriv >= 2`: apply the missing
  `factorial(deriv)` to the point estimate (R, Python, Stata). With
  `deriv = 2` the estimate was half its correct value.
- Python: `deriv >= 2` no longer crashes.
- `rdbwselect()` with `stdvars = TRUE` (the default) reports the effective
  sample size and the cutoff on the original scale (R, Python).
- R: fuzzy designs with `sharpbw = TRUE` and a nonzero cutoff no longer crash.
- `rdplot()`: bin edges stay with their own bins when a side has empty bins
  (R, Python); Stata `genvars` describe the estimation sample, and Stata's
  per-bin confidence intervals use `N - 1` degrees of freedom, as R and Python.
- Bandwidth selection: the `bwcheck` floor and the first pilot bandwidth are
  padded by a factor `1 + sqrt(eps)`, so the observation that sets them keeps a
  positive kernel weight (R, Python, Stata). Selected bandwidths and the
  resulting estimates change slightly: by less than `1e-6` in relative terms on
  the Senate test grids, and by about `2e-6` in a cost-sharing replication
  (`rdrobust(op_n_per, week)`). Fits with a fixed bandwidth are unchanged.
- R: the default `ginv.tol` is `1e-15` (was `1e-20`), as in Python and Stata.
  With a covariate that is nearly collinear on one side of the cutoff, the
  selected bandwidth depended on row order (2e-3 relative on the Kuo data,
  default options); it no longer does there. With `vce = "hc0"` to `"hc3"` and
  `masspoints = "off"` a smaller dependence (about 1e-3) remains in such
  near-collinear designs; it is also in 4.0.0.

Errors and warnings:

- When the bandwidth-selection pilots are not identified (fewer distinct values
  of `x` in a pilot window than polynomial coefficients, as with a running
  variable that takes a few values), all three languages stop with "Not enough
  variability". Before, R returned a bandwidth from a generalized inverse, NaN
  or an unrelated error; Python raised a linear-algebra error; and Stata printed
  a message and continued, usually with the full range as bandwidth.
- A side of the cutoff with fewer than `q + 1` distinct values of `x`
  (`p + 1` in `rdbwselect()`) stops with an informative error (R, Python,
  Stata; `ValueError` in Python). A cutoff outside the range of `x` still
  reports that first.
- With clustered standard errors, a warning when either side has fewer than 10
  clusters with positive weight within the bandwidth, and a stronger one with
  `p + 1` or fewer: inference may be unreliable and the estimated variance may
  be degenerate (R, Python, Stata; Stata respects `nowarnings`). The cluster
  count alone does not establish that the scalar RD variance is unidentified.
- Input validation:
  - R and Python: `rdbwselect()` accepts the same option casing as
    `rdrobust()`, and both functions reject negative weights and an `nnmatch`
    that is not a positive integer (`ValueError` in Python).
  - R: `rdplot()` validates `binselect`; `rdrobust()` explains rank-deficient
    covariates with `covs_drop = FALSE` (Python still raises a linear-algebra
    error there).
  - Stata keeps dropping observations with nonpositive weights, as before.
  - Stata: a non-numeric `nnmatch` in `vce(nn ...)`, such as a variable name
    where the cluster variable would go for other types, is rejected with
    `vce() incorrectly specified` (it used to fail inside Mata).
  - Python: with a single cluster on a side the standard errors are `NaN`, as
    in R, instead of a `ZeroDivisionError`.
- Stata: `e(sample)` is set, user matrices and tempvars are no longer
  overwritten, `rdrobustplot` accepts twoway options and now honours `noci` and
  `nochecks`. `rdplot` and `rdrobustplot` still accept options they do not use
  (and `col_dots()`/`col_lines()`), now with a note that they are ignored.

Tests: R has a `testthat` suite; Python has a pytest suite. Both include the
examples from the PR #25 review.

## September 27, 2026 update

Python `2.1.0` is published on PyPI. The corresponding R fixes are available
in GitHub version `4.1.0`; CRAN submission is pending. Stata fixes are available
from GitHub.

- Python `2.1.0` also includes the earlier changes enabling standardization by
  default during automatic bandwidth selection and improving scale stability
  for nearest-neighbor ties and mass-point bandwidth floors.
- Respect supplied estimation and bias bandwidths for samples with fewer than
  20 observations, and honor `rho` consistently in R, Python, and Stata.
- Align automatic small-sample bandwidths across implementations using the
  maximum distance from the cutoff. Fix Python's scalar-maximum error and
  preserve original running-variable units in R when standardization is enabled.
- Reject local polynomial fits without enough distinct, positively weighted
  running-variable values on each side. R now stops when polynomial inversion
  fails, preventing misleading inference from a generalized inverse.
- Accept Python list and tuple bandwidths with `rho`, validate bandwidth inputs,
  and correctly apply integer-valued floating-point subset indices.

## Modernization Summary: May 11-17, 2026

- Prepared the `rdrobust` 4.0 release materials across the repository, including refreshed package metadata, public README content, examples, and bundled replication data.
- Modernized the Python package by cleaning generated build and editor artifacts, refreshing package metadata, bundling the Senate dataset with a loader, adding `plot_rdrobust`, and adding focused numerical contract tests.
- Modernized the R package metadata, namespace, documentation, bundled data, and package build configuration, including support files for the 4.0 release.
- Refreshed Stata release artifacts, including ado files, help files, PDFs, package metadata, compiled Mata modules, the Senate dataset, updated illustrations, and the `rdrobustplot` postestimation diagnostic plot.
- Added GitHub-facing project infrastructure: CI for repository layout, Python package checks, and R package checks; Python publishing workflow; Dependabot configuration; issue and pull request templates; and a security reporting policy.
