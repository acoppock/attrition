# Changelog

## attrition (development version)

- [`estimator_ds_sens()`](https://alexandercoppock.com/attrition/reference/estimator_ds_sens.md)
  and
  [`sensitivity_ds()`](https://alexandercoppock.com/attrition/reference/sensitivity_ds.md)
  report corrected standard errors for `delta` below 1. Footnote 13 of
  Coppock, Gerber, Green, and Kern (2017), which version 1.0.0
  implements, uses the variance of the filled-in outcomes, as if the
  outcomes assigned to ignorable nonrespondents had been observed. The
  correct variance is that of the estimate, which rests on the follow-up
  respondents alone. At `delta = 0` the old standard errors were too
  small, by more the lower the follow-up response rate; in between they
  could be too small or too large. Estimates are unchanged, and so is
  everything at `delta = 1`, including
  [`estimator_ds()`](https://alexandercoppock.com/attrition/reference/estimator_ds.md).
  For the Levendusky and Malhotra data the standard error at `delta = 0`
  goes from 0.087 to 0.098, the 90 percent interval now includes zero
  there, and the delta\* of 0.07 reported in the paper no longer exists.

- New dataset `simulated_double_sampling`, a simulated experiment with
  the paper’s design whose delta\* is strictly between 0 and 1. The
  vignette and the
  [`sensitivity_ds()`](https://alexandercoppock.com/attrition/reference/sensitivity_ds.md)
  help page use it, since the paper’s application has no delta\* under
  the corrected variance.

- [`sensitivity_ds()`](https://alexandercoppock.com/attrition/reference/sensitivity_ds.md)
  reports delta\* only when the interval excludes zero at `delta = 0`,
  and takes the first value at which it includes zero. It used to take
  the first change of sign in either limit, which could name a value at
  which the interval stopped including zero.
  [`print()`](https://rdrr.io/r/base/print.html) now says why there is
  no delta\*.

- The help page for
  [`estimator_trim()`](https://alexandercoppock.com/attrition/reference/estimator_trim.md)
  says that assignment and follow-up probabilities must be constant
  within arm. Its message about response rates that run against the
  assumed direction no longer says monotonicity is violated, since
  sampling variability alone can produce them.

- [`estimator_trim()`](https://alexandercoppock.com/attrition/reference/estimator_trim.md)
  now trims exactly the share the bounds call for. It kept or dropped
  whole respondents at the cutoff, so the share retained missed its
  target, and the lower side also dropped a respondent sitting exactly
  on the cutoff. Bounds could change when every row of the data was
  duplicated. The respondent at the cutoff is now kept in part. The
  error shrinks as the sample grows: for the Levendusky and Malhotra
  data with double sampling and no monotonicity assumption, the bounds
  move from \[-0.268, 0.568\] to \[-0.273, 0.569\]. Trimming a group too
  small to give up a whole respondent now returns bounds, where it had
  been an error.

## attrition 1.0.0

CRAN release: 2026-09-18

First release. The package implements the estimators of Coppock, Gerber,
Green, and Kern (2017) for randomized experiments with nonignorable
missing outcomes.

### Estimators

- [`estimator_ev()`](https://alexandercoppock.com/attrition/reference/estimator_ev.md):
  worst-case (Manski 1990) bounds from a single round of data
  collection, with a joint Imbens-Manski (2004) confidence interval.

- [`estimator_ds()`](https://alexandercoppock.com/attrition/reference/estimator_ds.md):
  the double-sampling bounds of the paper, with its analytic variance. A
  random sample of the initial nonrespondents is pursued a second time,
  and only the subjects who refuse twice get worst-case treatment.

- [`estimator_ds_sens()`](https://alexandercoppock.com/attrition/reference/estimator_ds_sens.md)
  and
  [`sensitivity_ds()`](https://alexandercoppock.com/attrition/reference/sensitivity_ds.md):
  the interpolation between worst-case bounds and ignorability, indexed
  by `delta`, the share of follow-up nonrespondents left unmodeled, and
  a sweep over `delta` for delta\*, the smallest value at which the
  confidence interval reaches zero.

- [`estimator_trim()`](https://alexandercoppock.com/attrition/reference/estimator_trim.md):
  trimming bounds on the effect among always-reporters. The design and
  the selection assumption are separate choices. Which response
  arguments are supplied picks the design, single sample (`R`) or double
  sampling (`R1`, `Attempt`, `R2`); `monotonicity` picks the assumption,
  `"treatment_increases_response"` (Lee 2009),
  `"treatment_decreases_response"`, or `"none"`, which gives the sharp
  bounds of Imai (2008, Proposition 1) under random assignment alone.
  All four combinations estimate. Standard errors come from Lee (2009,
  Proposition 3) where that derivation applies, which is the
  single-sample, one-group-trimmed case, and from a bootstrap resampled
  within treatment arm everywhere else; asking for analytic standard
  errors where they do not apply is an error rather than a silent
  substitution.

- [`estimator_ev()`](https://alexandercoppock.com/attrition/reference/estimator_ev.md),
  [`estimator_ds()`](https://alexandercoppock.com/attrition/reference/estimator_ds.md),
  [`estimator_ds_sens()`](https://alexandercoppock.com/attrition/reference/estimator_ds_sens.md)
  and
  [`sensitivity_ds()`](https://alexandercoppock.com/attrition/reference/sensitivity_ds.md)
  take a `strata` argument for poststratification on a discrete
  covariate, which targets the same identification region and estimates
  it more precisely.

### Output

- Every estimator returns the same six named elements in the same order,
  under broom’s names: `estimate_lower` and `estimate_upper`, the two
  ends of the identification region; `std.error_lower` and
  `std.error_upper`, their standard errors; and `conf.low` and
  `conf.high`, the joint Imbens-Manski interval.
  [`estimator_trim()`](https://alexandercoppock.com/attrition/reference/estimator_trim.md)
  follows them with the intermediate quantities of the path taken.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) methods for
  every result. [`summary()`](https://rdrr.io/r/base/summary.html) names
  the estimand and the assumptions that produced the numbers; for
  trimming bounds that includes the design, the direction assumed, how
  much of which group was trimmed, and where the standard errors came
  from. [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
  returns a three-row tibble, a `bounds` row carrying the whole vector
  and a row per endpoint, so `DeclareDesign::declare_estimator()` can
  select an endpoint with `term`.
  [`sensitivity_ds()`](https://alexandercoppock.com/attrition/reference/sensitivity_ds.md)
  returns a classed list whose
  [`print()`](https://rdrr.io/r/base/print.html) reports delta\* and
  whose [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
  returns the bounds at every value of `delta`.

- A formula interface on every estimator,
  `estimator_ds(Y ~ Z, R1 = "R1", Attempt = "Attempt", R2 = "R2", ...)`,
  which is what `declare_estimator(.method = ...)` expects. Response,
  attempt and stratification arguments accept an unquoted column name, a
  quoted string, or a one-sided formula.

### Guards

- The assumed support of the outcome must cover the observed outcomes,
  `alpha` and `delta` must lie in their ranges, and every treatment
  group needs at least one respondent, one follow-up attempt and one
  follow-up respondent (within every stratum, when strata are supplied).
  Each of these is an error naming the problem rather than a `NaN` or a
  bound that is not a bound.

- A monotonicity violation in the direction assumed returns `NA` bounds
  with a warning naming the direction the response rates do admit. A
  zero trimming proportion warns that Lee’s interior-point condition
  fails. Missingness rates summing to one or more, or a trimming
  proportion that leaves one side of a group empty, are errors, and the
  bootstrap drops the replicates in which they occur and reports how
  many survived.

### Data

- `levendusky_replication`: the replication study reported in the paper,
  a two-wave survey experiment in which 536 of 1,980 subjects did not
  answer the second wave and 100 of them were followed up at a higher
  incentive. The tibble holds the polarized-versus-moderate contrast the
  paper analyzes, with columns named for the roles they play.
  `data-raw/levendusky_replication.R` rebuilds it from the Harvard
  Dataverse deposit.

- [`vignette("attrition")`](https://alexandercoppock.com/attrition/articles/attrition.md)
  works through the design and all five estimators on those data,
  reproduces Table 3 of the paper, draws the imputation the worst-case
  bounds average over, and closes with every estimator on one axis,
  grouped by the population each one describes.

### Changes from the development version on GitHub

For anyone who installed the pre-release package from GitHub:

- Output names changed. The bounding estimators returned `low_est`,
  `upp_est`, `low_var`, `upp_var`, `ci_lower` and `ci_upper`, and
  [`estimator_trim()`](https://alexandercoppock.com/attrition/reference/estimator_trim.md)
  returned `lower_bound`, `upper_bound`, `lower_se` and `upper_se`. The
  third pair of the old names held variances; the new `std.error_lower`
  and `std.error_upper` are standard errors.

- The dataset was `levendusky` and held all three experimental
  conditions with the archive’s column names. It is now
  `levendusky_replication`, the analyzed contrast alone.

- [`sensitivity_ds()`](https://alexandercoppock.com/attrition/reference/sensitivity_ds.md)
  returns `delta_star`, a single number or `NA`, in place of `p_star`,
  and its `sims_df` has a `delta` column in place of `p`.

- The Imbens-Manski critical value was found by a bounded optimizer
  whose search interval only covered `alpha` near 0.05, so confidence
  intervals at other levels were wrong: at `alpha = 0.01` it returned
  2.000 against a correct 2.326. The root is now found with
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html) on a bracket
  derived from `alpha`. Bound estimates and variances are unaffected.

- [`estimator_trim()`](https://alexandercoppock.com/attrition/reference/estimator_trim.md)
  with `R1`, `Attempt` and `R2` previously trimmed both groups without a
  way to assume monotonicity, and with `R` assumed monotonicity in one
  fixed direction. Both defaults are unchanged, and the `monotonicity`
  argument now reaches the other combinations.
