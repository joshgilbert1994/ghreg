# Sensitivity of conditional persistence to the sampling correlation

Refits
[`gh_reg()`](https://joshgilbert1994.github.io/ghreg/reference/gh_reg.md)
over a grid of sampling correlations `rho`, the approach recommended by
Gilbert and Himmelsbach (2026) when the correlation of the outcome
across time is unknown. The Stan model is compiled once and reused.

## Usage

``` r
gh_sensitivity(
  ...,
  rho = seq(0, 0.9, by = 0.1),
  parameters = "beta",
  ci.level = 0.95
)
```

## Arguments

- ...:

  Arguments to
  [`gh_reg()`](https://joshgilbert1994.github.io/ghreg/reference/gh_reg.md),
  other than `rho`.

- rho:

  Values of the sampling correlation to try. Each value is applied to
  every pair of effect sizes.

- parameters:

  Parameters to report: any of `"beta"`, `"alpha"`, `"mu"`,
  `"study_sd1"`, `"study_sd2"`, and, for the three-level model,
  `"es_sd1"` and `"es_sd2"`, and, with moderators, their `"beta:"`,
  `"alpha:"`, and `"mu:"` terms, such as `"beta:peer_review"`. Every fit
  estimates all parameters; this only chooses which rows are kept.
  Unknown names are an error.

- ci.level:

  Probability mass of the credible intervals.

## Value

A tibble of class `gh_sensitivity`, with one row per value of `rho` and
parameter. The columns are `rho`, the columns of `summary(fit)` (see
[`summary.gh_reg()`](https://joshgilbert1994.github.io/ghreg/reference/gh_reg-methods.md)),
and the number of divergent transitions. Plot it with
[`plot.gh_sensitivity()`](https://joshgilbert1994.github.io/ghreg/reference/plot.gh_sensitivity.md).

## Examples

``` r
sens <- gh_sensitivity(persist_sim, es1, se1, es2, se2, study = study,
                       rho = seq(0, 0.9, by = 0.3), seed = 1)
sens
#> # A tibble: 4 × 10
#>     rho term  estimate std.error ci.lower ci.upper  rhat ess_bulk ess_tail
#>   <dbl> <chr>    <dbl>     <dbl>    <dbl>    <dbl> <dbl>    <dbl>    <dbl>
#> 1   0   beta     0.678    0.0835  0.527      0.844  1.00    2009.    2236.
#> 2   0.3 beta     0.612    0.0835  0.451      0.782  1.00    1825.    1821.
#> 3   0.6 beta     0.455    0.0898  0.275      0.626  1.00    1343.    1134.
#> 4   0.9 beta     0.206    0.0968  0.00253    0.390  1.00    1325.    1518.
#> # ℹ 1 more variable: divergences <int>
plot(sens)
```
