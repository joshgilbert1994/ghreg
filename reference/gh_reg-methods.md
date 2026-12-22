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
#> 1 beta        0.455     0.0898  0.275     0.626   1.00    1343.    1134.
#> 2 alpha      -0.0386    0.0431 -0.122     0.0484  1.00    1370.    1114.
#> 3 mu          0.444     0.0256  0.393     0.494   1.00    3475.    2520.
#> 4 study_sd1   0.128     0.0304  0.0638    0.185   1.00    2241.    1101.
#> 5 study_sd2   0.0584    0.0215  0.0119    0.0994  1.01     959.     420.
#> 6 es_sd1      0.161     0.0256  0.111     0.213   1.00    2017.    1961.
#> 7 es_sd2      0.0383    0.0235  0.00175   0.0860  1.00    1250.     768.
summary(fit, ci.level = 0.9, diagnostics = FALSE)
#> # A tibble: 7 × 5
#>   term      estimate std.error ci.lower ci.upper
#>   <chr>        <dbl>     <dbl>    <dbl>    <dbl>
#> 1 beta        0.455     0.0898  0.304     0.597 
#> 2 alpha      -0.0386    0.0431 -0.106     0.0325
#> 3 mu          0.444     0.0256  0.402     0.485 
#> 4 study_sd1   0.128     0.0304  0.0777    0.175 
#> 5 study_sd2   0.0584    0.0215  0.0198    0.0923
#> 6 es_sd1      0.161     0.0256  0.120     0.203 
#> 7 es_sd2      0.0383    0.0235  0.00370   0.0797
coef(fit)
#>        beta       alpha          mu   study_sd1   study_sd2      es_sd1 
#>  0.45505544 -0.03862604  0.44357281  0.12839166  0.05835960  0.16132593 
#>      es_sd2 
#>  0.03825907 
```
