# Simulated double sampling

A simulated two-arm experiment for which the sensitivity analysis of
Coppock, Gerber, Green, and Kern (2017) has a delta\* strictly between 0
and 1. The paper's own application does not have one (see
[`levendusky_replication`](https://alexandercoppock.com/attrition/reference/levendusky_replication.md)
and the package vignette).

## Usage

``` r
simulated_double_sampling
```

## Format

A tibble with 2,000 rows and 5 columns:

- Z:

  Treatment (1) versus control (0).

- R1:

  Responded to the first attempt.

- Attempt:

  Drawn into the follow-up sample.

- R2:

  Responded to the follow-up attempt.

- Y:

  The outcome, an integer from 0 to 6, `NA` for subjects who never
  responded.

## Details

The design follows the paper's. Half of 2,000 subjects are assigned to
treatment. The outcome runs from 0 to 6, and subjects with lower
outcomes are less likely to respond to the first attempt, so initial
nonresponse is nonignorable. A random sample of 100 initial
nonrespondents in each arm is then pursued a second time. Each responds
with probability 0.75, regardless of the outcome. The average treatment
effect among the 2,000 subjects is 0.385.
`data-raw/simulated_double_sampling.R` generates the data.

## References

Coppock, Alexander, Alan S. Gerber, Donald P. Green, and Holger L. Kern
(2017). Combining Double Sampling and Bounds to Address Nonignorable
Missing Outcomes in Randomized Experiments. *Political Analysis*
25(2):188-206.
[doi:10.1017/pan.2016.6](https://doi.org/10.1017/pan.2016.6)

## Examples

``` r
sensitivity_ds(Y, Z, R1, Attempt, R2, minY = 0, maxY = 6,
               data = simulated_double_sampling)
#> Sensitivity analysis on Y
#> delta* = 0.586: the 95% confidence interval first includes zero when
#>   ignorability is dropped for 58.6% of the follow-up nonrespondents.
#> Components: sensitivity_plot, sims_df (100 values of delta), delta_star
```
