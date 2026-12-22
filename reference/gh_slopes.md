# Conditional persistence at chosen moderator values

With moderators that interact with the endline effect (`interact` in
[`gh_reg()`](https://joshgilbert1994.github.io/ghreg/reference/gh_reg.md)),
each pair of effect sizes has its own conditional persistence, \\\beta +
z'\lambda\\. `gh_slopes()` summarizes its posterior at the moderator
values in `newdata`.

## Usage

``` r
gh_slopes(fit, newdata = NULL, ci.level = 0.95)
```

## Arguments

- fit:

  A
  [`gh_reg()`](https://joshgilbert1994.github.io/ghreg/reference/gh_reg.md)
  fit with interacting moderators.

- newdata:

  A data frame of moderator values, with a column for every variable in
  `interact`. By default, every combination of values in the data, when
  there are at most 20 (for example, the two groups of a dummy
  moderator).

- ci.level:

  Probability mass of the credible intervals.

## Value

A tibble with the columns of `newdata` and `estimate`, `std.error`,
`ci.lower`, and `ci.upper`: the posterior mean, SD, and equal-tailed
credible interval of the conditional persistence at those values.

## Examples

``` r
set.seed(2)
d <- gh_simulate(n_studies = 150, n = 200, rho = 0.6,
                 x = rbinom(150, 1, 0.5), mu_x = 0.2, beta_x = -0.2)
fit <- gh_reg(d, es1, se1, es2, se2, rho = 0.6, mods = ~ x,
              interact = TRUE, seed = 1)
gh_slopes(fit)
#> # A tibble: 2 × 5
#>       x estimate std.error ci.lower ci.upper
#>   <int>    <dbl>     <dbl>    <dbl>    <dbl>
#> 1     0    0.517    0.0556    0.408    0.628
#> 2     1    0.411    0.0626    0.287    0.535
gh_slopes(fit, newdata = data.frame(x = 0.5))
#> # A tibble: 1 × 5
#>       x estimate std.error ci.lower ci.upper
#>   <dbl>    <dbl>     <dbl>    <dbl>    <dbl>
#> 1   0.5    0.464    0.0421    0.380    0.545
```
