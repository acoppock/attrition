# Sensitivity Analysis

Searches over `delta`, the sensitivity parameter of
[`estimator_ds_sens`](https://alexandercoppock.com/attrition/reference/estimator_ds_sens.md),
for delta\*: the first value on the grid at which the confidence
interval includes zero, having excluded it at `delta = 0`. A delta\*
near zero means the finding rests on assuming away nearly all of the
missingness; a delta\* near one means it survives almost any amount.
Returns the search, a plot of it, and delta\* itself, which is `NA` when
the interval already includes zero under ignorability. The intervals are
pointwise in `delta`.

## Usage

``` r
sensitivity_ds(
  Y,
  Z,
  R1,
  Attempt,
  R2,
  minY,
  maxY,
  sims = 100,
  strata = NULL,
  alpha = 0.05,
  data
)
```

## Arguments

- Y:

  The (unquoted) outcome variable, or a formula `outcome ~ treatment`.
  Must be numeric.

- Z:

  The (unquoted) assignment indicator variable. Must be numeric and take
  values 0 or 1. Ignored when `Y` is a formula.

- R1:

  The initial sample response indicator: unquoted column name, or a
  quoted string column name when using the formula interface. Must be
  numeric and take values 0 or 1.

- Attempt:

  The follow-up attempt indicator: unquoted column name, or quoted
  string. Must be numeric and take values 0 or 1.

- R2:

  The follow-up response indicator: unquoted column name, or quoted
  string. Must be numeric and take values 0 or 1.

- minY:

  The minimum possible value of the outcome (Y) variable.

- maxY:

  The maximum possible value of the outcome (Y) variable.

- sims:

  Number of values of delta at which to evaluate the bounds. Defaults to
  100.

- strata:

  Stratification variable: unquoted column name or a quoted string
  column name.

- alpha:

  The desired significance level. 0.05 by default.

- data:

  A dataframe. Must be given by name: `data` is the last argument, so
  passing it positionally assigns it to another argument.

## Value

An object of class `"attrition_sensitivity"`: a list with three
elements, `sensitivity_plot`, a ggplot object; `sims_df`, a data frame
of bounds and confidence intervals at each value of `delta`; and
`delta_star`, a single number giving delta\*, or `NA` when no delta\*
exists, which happens when the confidence interval already contains zero
at delta = 0 and when it excludes zero throughout. Printing reports
delta\*;
[`tidy()`](https://alexandercoppock.com/attrition/reference/tidy.attrition_sensitivity.md)
returns `sims_df`.

## References

Coppock, Alexander, Alan S. Gerber, Donald P. Green, and Holger L. Kern
(2017). Combining Double Sampling and Bounds to Address Nonignorable
Missing Outcomes in Randomized Experiments. *Political Analysis*
25(2):188-206.
[doi:10.1017/pan.2016.6](https://doi.org/10.1017/pan.2016.6)

## Examples

``` r
sens <- sensitivity_ds(Y, Z, R1, Attempt, R2, minY = 0, maxY = 6,
                       sims = 20, data = simulated_double_sampling)
sens
#> Sensitivity analysis on Y
#> delta* = 0.632: the 95% confidence interval first includes zero when
#>   ignorability is dropped for 63.2% of the follow-up nonrespondents.
#> Components: sensitivity_plot, sims_df (20 values of delta), delta_star
sens$sensitivity_plot

sens$delta_star
#> [1] 0.6315789
```
