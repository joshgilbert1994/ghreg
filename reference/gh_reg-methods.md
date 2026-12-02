# Methods for gh_reg fits

[`summary()`](https://rdrr.io/r/base/summary.html) gives the posterior
summary of each parameter as a tibble: `estimate` and `std.error` are
the posterior mean and standard deviation, `ci.lower` and `ci.upper` are
equal-tailed credible interval limits, and `rhat`, `ess_bulk`, and
`ess_tail` are convergence diagnostics. The same tibble, at the 95%
level, is stored in `fit$summary`.

## Usage

``` r
# S3 method for class 'gh_reg'
print(x, ...)

# S3 method for class 'gh_reg'
summary(object, ci.level = 0.95, diagnostics = TRUE, ...)

# S3 method for class 'gh_reg'
coef(object, ...)

# S3 method for class 'gh_reg'
nobs(object, ...)

# S3 method for class 'gh_reg'
as_draws(x, ...)

# S3 method for class 'gh_reg'
as_draws_array(x, ...)

# S3 method for class 'gh_reg'
as_draws_df(x, ...)
```

## Arguments

- x, object:

  A
  [`gh_reg()`](https://joshgilbert1994.github.io/ghreg/reference/gh_reg.md)
  fit.

- ...:

  Passed to the tibble print method by
  [`print()`](https://rdrr.io/r/base/print.html); unused otherwise.

- ci.level:

  Probability mass of the credible interval.

- diagnostics:

  Include the convergence diagnostics?

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns a tibble with
one row per parameter; [`coef()`](https://rdrr.io/r/stats/coef.html)
returns posterior means; [`nobs()`](https://rdrr.io/r/stats/nobs.html)
returns the number of effect-size pairs;
[`as_draws()`](https://mc-stan.org/posterior/reference/draws.html),
[`as_draws_array()`](https://mc-stan.org/posterior/reference/draws_array.html),
and
[`as_draws_df()`](https://mc-stan.org/posterior/reference/draws_df.html)
return the draws.

## Examples

``` r
fit <- gh_reg(persist_sim, es1, se1, es2, se2, study = study, rho = 0.6,
              seed = 1)
#> Compiling the Stan model (once per machine; about a minute)...
summary(fit)
#> # A tibble: 7 × 8
#>   term      estimate std.error ci.lower ci.upper  rhat ess_bulk ess_tail
#>   <chr>        <dbl>     <dbl>    <dbl>    <dbl> <dbl>    <dbl>    <dbl>
#> 1 beta        0.456     0.0943  0.268     0.638   1.00    1320.    1823.
#> 2 alpha      -0.0395    0.0446 -0.125     0.0497  1.00    1354.    1981.
#> 3 mu          0.444     0.0261  0.391     0.495   1.00    3672.    2401.
#> 4 study_sd1   0.129     0.0330  0.0565    0.189   1.00     979.     274.
#> 5 study_sd2   0.0583    0.0218  0.00966   0.0989  1.00    1047.     457.
#> 6 es_sd1      0.161     0.0264  0.112     0.215   1.00    1585.     971.
#> 7 es_sd2      0.0384    0.0233  0.00193   0.0867  1.00    1672.    1190.
summary(fit, ci.level = 0.9, diagnostics = FALSE)
#> # A tibble: 7 × 5
#>   term      estimate std.error ci.lower ci.upper
#>   <chr>        <dbl>     <dbl>    <dbl>    <dbl>
#> 1 beta        0.456     0.0943  0.302     0.612 
#> 2 alpha      -0.0395    0.0446 -0.114     0.0320
#> 3 mu          0.444     0.0261  0.400     0.487 
#> 4 study_sd1   0.129     0.0330  0.0752    0.179 
#> 5 study_sd2   0.0583    0.0218  0.0177    0.0919
#> 6 es_sd1      0.161     0.0264  0.120     0.206 
#> 7 es_sd2      0.0384    0.0233  0.00379   0.0790
coef(fit)
#>        beta       alpha          mu   study_sd1   study_sd2      es_sd1 
#>  0.45610651 -0.03947018  0.44384417  0.12878789  0.05826327  0.16097731 
#>      es_sd2 
#>  0.03836720 
```
