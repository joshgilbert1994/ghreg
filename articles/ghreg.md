# Persistence meta-regression with ghreg

Meta-analyses often ask how much of an intervention’s effect persists by
regressing effect sizes at follow-up on effect sizes at endline. The
slope, the *conditional persistence*, is the expected follow-up effect
per unit of endline effect: 1 means effects fully persist and 0 means
they fully fade.

The endline and follow-up effect sizes usually come from the same
participants measured with the same outcome, so their sampling errors
are correlated. If a trial’s endline estimate is too high by chance, its
follow-up estimate probably is too. Gilbert and Himmelsbach (2026) show
that this correlation inflates the naive slope, while sampling error in
the endline effect size attenuates it, so the naive slope can understate
or overstate persistence. ghreg fits their correction.

``` r

library(ghreg)
```

## Why the naive slope is biased

Write the observed effect sizes as true effects plus sampling error,
\delta\_{t} = \theta\_{t} + e\_{t}, with true effects related by
\theta_2 = \alpha + \beta\theta_1 + \eta. If the sampling errors are
correlated \rho, the least-squares slope of \delta_2 on \delta_1
converges to \beta plus

\underbrace{\frac{\rho\sqrt{\mathrm{Var}(e_1)\mathrm{Var}(e_2)}}{\mathrm{Var}(\theta_1) +
\mathrm{Var}(e_1)}}\_{\text{correlation-driven bias}} \\ - \\
\underbrace{\frac{\beta\\\mathrm{Var}(e_1)}{\mathrm{Var}(\theta_1) +
\mathrm{Var}(e_1)}}\_{\text{attenuation bias}}.

With \rho = 0 this is the familiar attenuation from measurement error in
a predictor. For a difference in means with a constant treatment effect,
\rho equals the correlation of the outcome across time (its test-retest
reliability), which is typically well above zero. When \rho \> \beta and
the two sampling variances are similar, the correlation term wins and
the naive slope overstates persistence. A standard errors-in-variables
correction, which assumes \rho = 0, makes things worse.

## The data

`persist_sim` is a simulated meta-analysis of 60 studies, each reporting
1 to 5 pairs of effect sizes. Each pair comes from a simulated
randomized trial of 40 to 200 participants, analyzed by a difference in
means, as in the paper’s simulations. The true conditional persistence
is 0.4, and each outcome’s test-retest correlation `rho` varies between
pairs (mean 0.67).

``` r

head(persist_sim)
#>   study es_id   n  rho        es1       se1        es2       se2     theta1      theta2
#> 1     1     1 122 0.94 1.04003591 0.1832851  0.5698169 0.1804904 1.11611689  0.54392255
#> 2     1     2 185 0.79 0.94793789 0.1516928  0.3572056 0.1446045 0.75868717  0.28065970
#> 3     1     3 157 0.68 0.47234900 0.1416333  0.3927445 0.1516318 0.60945632  0.21829911
#> 4     2     4 134 0.48 0.46517414 0.1703457  0.1052195 0.1843777 0.22041278  0.04238971
#> 5     2     5  40 0.40 0.07979173 0.2734992  0.1326023 0.3323364 0.41117555  0.03616169
#> 6     2     6 162 0.69 0.02113377 0.1563018 -0.1415028 0.1491964 0.09026829 -0.03972559
```

The naive meta-regression, the ordinary least-squares slope used in the
paper’s simulations, overstates persistence here, because the sampling
correlations (mean 0.67) are well above the true slope of 0.4:

``` r

naive <- lm(es2 ~ es1, data = persist_sim)
coef(naive)
#> (Intercept)         es1 
#> -0.07439222  0.53506611
```

``` r

library(ggplot2)
lines <- data.frame(line = c("Naive fit", "True relation"),
                    intercept = c(coef(naive)[[1]], 0),
                    slope = c(coef(naive)[[2]], 0.4))
ggplot(persist_sim, aes(es1, es2)) +
  geom_point(alpha = 0.5) +
  geom_abline(aes(intercept = intercept, slope = slope, colour = line,
                  linetype = line), data = lines, linewidth = 1) +
  scale_colour_manual(values = c("Naive fit" = "#D55E00",
                                 "True relation" = "black")) +
  scale_linetype_manual(values = c("Naive fit" = "solid",
                                   "True relation" = "dashed")) +
  labs(x = "Endline effect size", y = "Follow-up effect size",
       colour = NULL, linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")
```

![Observed effect sizes, with the naive fit and the true relation (slope
0.4).](figures/scatter-1.png)

Observed effect sizes, with the naive fit and the true relation (slope
0.4).

## Fitting the model

[`gh_reg()`](https://joshgilbert1994.github.io/ghreg/reference/gh_reg.md)
takes the endline and follow-up effect sizes and standard errors, an
optional study identifier, and the sampling correlation `rho`. Here
`rho` is known because the data are simulated, so we pass the column:

``` r

fit <- gh_reg(persist_sim, es1, se1, es2, se2, study = study, rho = rho,
              seed = 2027)
fit
#> Gilbert-Himmelsbach persistence meta-regression
#> 3-level model: 174 pairs of effect sizes in 60 studies
#> Sampling correlation (rho): varies, 0.23 to 0.94 (mean 0.67)
#> Backend: cmdstanr, 4 chains x 1000 draws; 0 divergent transitions
#> 
#> # A tibble: 7 × 8
#>   term      estimate std.error ci.lower ci.upper  rhat ess_bulk ess_tail
#>   <chr>        <dbl>     <dbl>    <dbl>    <dbl> <dbl>    <dbl>    <dbl>
#> 1 beta        0.336     0.0899  0.157     0.511   1.00    1461.    2052.
#> 2 alpha       0.0122    0.0430 -0.0724    0.0971  1.00    1449.    2213.
#> 3 mu          0.444     0.0265  0.393     0.498   1.00    3014.    2199.
#> 4 study_sd1   0.139     0.0277  0.0844    0.194   1.00    3203.    2005.
#> 5 study_sd2   0.0605    0.0233  0.00604   0.102   1.01     667.     258.
#> 6 es_sd1      0.162     0.0247  0.116     0.212   1.00    2395.    2792.
#> 7 es_sd2      0.0599    0.0245  0.00957   0.104   1.00    1271.    1055.
```

The posterior mean of `beta` is well below the naive slope, and its 95%
interval covers the true value of 0.4. The other parameters are

- `alpha`: mean true follow-up effect when the true endline effect is 0;
- `mu`: mean true endline effect;
- `study_sd1`: between-study SD of the true endline effects;
- `study_sd2`: between-study *residual* SD of the true follow-up
  effects, given the true endline effects;
- `es_sd1`, `es_sd2`: the same two SDs across effect-size pairs within a
  study (three-level model only).

The SDs ending in 2 are residual SDs: they measure how much the true
follow-up effects vary beyond what the true endline effects predict, so
the total SD of the true follow-up effects is at least as large (larger
whenever `beta` is not 0).

Because the data have several pairs per study,
[`gh_reg()`](https://joshgilbert1994.github.io/ghreg/reference/gh_reg.md)
fit the three-level model. With `study = NULL`, or one pair per study,
it fits the two-level model in the paper, which treats each pair as its
own study. Only the total variance across pairs is identified there, so
a two-level fit reports it as `study_sd1` and `study_sd2`, with no
`es_sd1` or `es_sd2`.

### Summaries as tibbles

The summary printed with the fit is a tibble, stored in `fit$summary`.
Its columns follow broom’s naming style: `estimate` and `std.error` are
the posterior mean and SD, `ci.lower` and `ci.upper` bound an
equal-tailed credible interval, and `rhat`, `ess_bulk`, and `ess_tail`
are convergence diagnostics.
[`summary()`](https://rdrr.io/r/base/summary.html) recomputes it at
another interval level:

``` r

summary(fit, ci.level = 0.9, diagnostics = FALSE)
#> # A tibble: 7 × 5
#>   term      estimate std.error ci.lower ci.upper
#>   <chr>        <dbl>     <dbl>    <dbl>    <dbl>
#> 1 beta        0.336     0.0899   0.186    0.484 
#> 2 alpha       0.0122    0.0430  -0.0590   0.0838
#> 3 mu          0.444     0.0265   0.401    0.489 
#> 4 study_sd1   0.139     0.0277   0.0939   0.185 
#> 5 study_sd2   0.0605    0.0233   0.0153   0.0960
#> 6 es_sd1      0.162     0.0247   0.123    0.203 
#> 7 es_sd2      0.0599    0.0245   0.0159   0.0984
```

### Posterior draws

The posterior draws are available in the
[posterior](https://mc-stan.org/posterior/) format, which makes other
summaries easy. For example, the posterior probability that persistence
is below the naive estimate:

``` r

draws <- as_draws_df(fit)
mean(draws$beta < coef(naive)["es1"])
#> [1] 0.9865
```

## Sensitivity analysis when rho is unknown

In real meta-analyses the correlation of outcomes across time is rarely
reported. Gilbert and Himmelsbach recommend treating it as a sensitivity
parameter: refit the model over a range of values and see how the
conclusions change.
[`gh_sensitivity()`](https://joshgilbert1994.github.io/ghreg/reference/gh_sensitivity.md)
does this, reusing the compiled model:

``` r

sens <- gh_sensitivity(persist_sim, es1, se1, es2, se2, study = study,
                       rho = seq(0, 0.9, by = 0.1), seed = 2027)
sens
#> # A tibble: 10 × 10
#>      rho term  estimate std.error ci.lower ci.upper  rhat ess_bulk ess_tail divergences
#>    <dbl> <chr>    <dbl>     <dbl>    <dbl>    <dbl> <dbl>    <dbl>    <dbl>       <int>
#>  1   0   beta     0.681    0.0860  0.523      0.859  1.00    1780.    1790.           0
#>  2   0.1 beta     0.656    0.0804  0.508      0.819  1.00    1798.    2382.           0
#>  3   0.2 beta     0.640    0.0824  0.483      0.808  1.00    2252.    2548.           0
#>  4   0.3 beta     0.610    0.0820  0.454      0.776  1.00    2253.    2246.           0
#>  5   0.4 beta     0.570    0.0831  0.409      0.738  1.00    1794.    1833.           0
#>  6   0.5 beta     0.526    0.0887  0.354      0.696  1.00    1828.    2038.           0
#>  7   0.6 beta     0.458    0.0929  0.272      0.639  1.00    1707.    2233.           0
#>  8   0.7 beta     0.372    0.0948  0.187      0.560  1.00    1652.    2107.           0
#>  9   0.8 beta     0.282    0.0995  0.0816     0.466  1.00    1411.    1815.           0
#> 10   0.9 beta     0.209    0.0978  0.00301    0.389  1.00    1555.    1986.           0
```

``` r

plot(sens, ref = c(Naive = coef(naive)[["es1"]], Truth = 0.4))
```

![Posterior mean and 95% interval for conditional persistence at each
assumed sampling correlation. The dashed lines mark the naive slope and
the true value.](figures/sens-plot-1.png)

Posterior mean and 95% interval for conditional persistence at each
assumed sampling correlation. The dashed lines mark the naive slope and
the true value.

Assuming \rho = 0 corrects only for attenuation, so it gives a *larger*
slope than the naive fit. As the assumed correlation rises, the estimate
falls below the naive slope. For these data, the corrected slope is
smaller than the naive one for any assumed correlation above about 0.5.
Reporting the whole curve lets readers apply their own beliefs about how
stable the outcomes are.

`sens` is a tibble with the same columns as `summary(fit)`, plus `rho`
and the number of divergent transitions, so it’s easy to filter or
tabulate. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
returns a ggplot, so you can restyle it with `+`, for example
`plot(sens) + theme_minimal()`.

## Moderators

Meta-analysts often ask whether persistence differs by study
characteristics, such as whether the study was peer reviewed. `mods`
takes a one-sided formula of moderators, coded as in
[`lm()`](https://rdrr.io/r/stats/lm.html). Each moderator shifts the
true endline and follow-up effects, and `interact` also lets it change
the slope:

\begin{aligned} \theta\_{1jk} &= \mu + x\_{jk}'\gamma_1 + u\_{1k} +
\epsilon\_{1jk}, \\ \theta\_{2jk} &= \alpha + x\_{jk}'\gamma_2 +
(\beta + z\_{jk}'\lambda)\\\theta\_{1jk} + u\_{2k} + \epsilon\_{2jk}.
\end{aligned}

Here we simulate a dummy moderator that raises endline effects by 0.2
and lowers persistence from 0.5 to 0.3:

``` r

set.seed(3)
dm <- gh_simulate(n_studies = 200, n = 150, rho = 0.6,
                  x = rbinom(200, 1, 0.5), mu_x = 0.2, beta_x = -0.2)
names(dm)[names(dm) == "x"] <- "peer_review"
fit_m <- gh_reg(dm, es1, se1, es2, se2, rho = 0.6, mods = ~ peer_review,
                interact = TRUE, seed = 1)
fit_m
#> Gilbert-Himmelsbach persistence meta-regression
#> 2-level model: 200 pairs of effect sizes
#> Sampling correlation (rho): 0.6
#> Moderators: peer_review
#> Interacting with the endline effect: peer_review
#> Backend: cmdstanr, 4 chains x 1000 draws; 0 divergent transitions
#> 
#> # A tibble: 8 × 8
#>   term              estimate std.error ci.lower ci.upper  rhat ess_bulk ess_tail
#>   <chr>                <dbl>     <dbl>    <dbl>    <dbl> <dbl>    <dbl>    <dbl>
#> 1 beta                0.489     0.0601  0.373     0.606   1.00    1561.    2083.
#> 2 beta:peer_review   -0.177     0.0851 -0.348    -0.0103  1.00    1635.    2293.
#> 3 alpha               0.0295    0.0315 -0.0325    0.0917  1.00    1559.    2174.
#> 4 alpha:peer_review  -0.0386    0.0568 -0.147     0.0750  1.00    1864.    2457.
#> 5 mu                  0.470     0.0306  0.411     0.531   1.00    2522.    2551.
#> 6 mu:peer_review      0.267     0.0441  0.181     0.352   1.00    2546.    2748.
#> 7 study_sd1           0.264     0.0187  0.229     0.303   1.00    3297.    2598.
#> 8 study_sd2           0.0301    0.0186  0.00141   0.0670  1.00    1221.     871.
```

With a dummy moderator, `beta` is the conditional persistence when
`peer_review` is 0 and `beta:peer_review` is the difference for
peer-reviewed studies.
[`gh_slopes()`](https://joshgilbert1994.github.io/ghreg/reference/gh_slopes.md)
gives the slope in each group, or at any moderator values passed as
`newdata`:

``` r

gh_slopes(fit_m)
#> # A tibble: 2 × 5
#>   peer_review estimate std.error ci.lower ci.upper
#>         <int>    <dbl>     <dbl>    <dbl>    <dbl>
#> 1           0    0.489    0.0601    0.373    0.606
#> 2           1    0.312    0.0628    0.185    0.433
```

`alpha:peer_review` is the difference in true follow-up effects between
peer-reviewed and other studies with the same true endline effect.
`mu:peer_review` is the difference in true endline effects. It is there
so that the other moderator terms are unbiased: without it, the model
would shrink every study’s endline effect toward one common mean, and
the moderator’s follow-up coefficient would absorb the same mix of
attenuation and correlated-sampling-error bias that affects the naive
slope.

With several moderators, `interact = TRUE` interacts all of them with
the endline effect, and a formula interacts only some, for example
`mods = ~ peer_review + design, interact = ~ peer_review`. Numeric
moderators enter as they are, so `beta` is the slope where they are 0;
center them first if 0 is not a meaningful value. Moderators also work
in
[`gh_sensitivity()`](https://joshgilbert1994.github.io/ghreg/reference/gh_sensitivity.md),
which can report their terms:

``` r

gh_sensitivity(dm, es1, se1, es2, se2, mods = ~ peer_review, interact = TRUE,
               parameters = c("beta", "beta:peer_review"))
```

## Options

**Study-specific correlations.** If reliabilities are known for some
outcomes, pass a column (or vector) with one value per pair, as in the
first fit above.

**Priors.** The defaults are the paper’s: normal(0, 1) for `mu`,
`alpha`, and `beta`, and half-Cauchy(0, 0.5) for all SDs. Moderator
coefficients also get normal(0, 1) priors, set with `gh_prior(mods = )`.
Change them with
[`gh_prior()`](https://joshgilbert1994.github.io/ghreg/reference/gh_prior.md):

``` r

gh_prior(beta = c(0.5, 0.5), sd_scale = 0.25)
#> Priors for gh_reg():
#>   mu    ~ normal(0, 1)
#>   alpha ~ normal(0, 1)
#>   beta  ~ normal(0.5, 0.5)
#>   moderator coefficients ~ normal(0, 1)
#>   study_sd1, study_sd2, es_sd1, es_sd2 ~ half-Cauchy(0, 0.25)
```

**Backends.** Models are fit in Stan through rstan or cmdstanr. By
default ghreg uses cmdstanr when it and CmdStan are installed, and rstan
otherwise; choose with `backend = "rstan"` or
`options(ghreg.backend = "rstan")`. The model compiles once per machine
and is cached, so later fits take seconds. Arguments such as `chains`,
`iter_sampling`, and `seed` are passed to Stan, and `...` passes others
(for example `adapt_delta` with cmdstanr).

**Simulation.**
[`gh_simulate()`](https://joshgilbert1994.github.io/ghreg/reference/gh_simulate.md)
generates data like `persist_sim`, which is useful for checking the
method under designs that resemble your own:

``` r

set.seed(1)
d <- gh_simulate(n_studies = 200, n = 100, rho = 0.8, beta = 0.3)
coef(lm(es2 ~ es1, d))["es1"]
#>       es1 
#> 0.5403474
coef(gh_reg(d, es1, se1, es2, se2, rho = 0.8, seed = 1))["beta"]
#>      beta 
#> 0.3683608
```

By default each simulated study contributes one pair, so the data follow
the two-level model, with the heterogeneity at the study level
(`study_sd1 = 0.25`), as a two-level fit reports it. To simulate
three-level data, give studies several pairs and set the pair-level SDs
`es_sd1` and `es_sd2` as well:

``` r

set.seed(2)
d3 <- gh_simulate(n_studies = 80, pairs_per_study = 3, n = 150, rho = 0.7,
                  beta = 0.5, es_sd1 = 0.15, es_sd2 = 0.05,
                  study_sd1 = 0.2, study_sd2 = 0.1)
fit3 <- gh_reg(d3, es1, se1, es2, se2, study = study, rho = 0.7, seed = 1)
summary(fit3, diagnostics = FALSE)
#> # A tibble: 7 × 5
#>   term      estimate std.error ci.lower ci.upper
#>   <chr>        <dbl>     <dbl>    <dbl>    <dbl>
#> 1 beta        0.426     0.0592  0.308     0.539 
#> 2 alpha       0.0431    0.0340 -0.0236    0.110 
#> 3 mu          0.520     0.0283  0.464     0.578 
#> 4 study_sd1   0.214     0.0232  0.170     0.262 
#> 5 study_sd2   0.120     0.0137  0.0944    0.147 
#> 6 es_sd1      0.148     0.0176  0.114     0.183 
#> 7 es_sd2      0.0368    0.0201  0.00184   0.0753
```

## How the model is fit

For pair j in study k,

\begin{aligned} \theta\_{1jk} &= \mu + u\_{1k} + \epsilon\_{1jk}, \\
\theta\_{2jk} &= \alpha + \beta\\\theta\_{1jk} + u\_{2k} +
\epsilon\_{2jk}, \\ \begin{pmatrix}\delta\_{1jk} \\
\delta\_{2jk}\end{pmatrix} &\sim N\\\left(\begin{pmatrix}\theta\_{1jk}
\\ \theta\_{2jk}\end{pmatrix}, \begin{pmatrix}\mathrm{se}\_{1jk}^2 &
\rho\_{jk}\\\mathrm{se}\_{1jk}\\\mathrm{se}\_{2jk} \\
\rho\_{jk}\\\mathrm{se}\_{1jk}\\\mathrm{se}\_{2jk} &
\mathrm{se}\_{2jk}^2\end{pmatrix}\right), \end{aligned}

with u\_{1k} \sim N(0, \sigma\_{S1}^2), u\_{2k} \sim N(0,
\sigma\_{S2}^2), \epsilon\_{1jk} \sim N(0, \sigma\_{E1}^2), and
\epsilon\_{2jk} \sim N(0, \sigma\_{E2}^2). These four SDs are reported
as `study_sd1`, `study_sd2`, `es_sd1`, and `es_sd2`: S (study) is the
between-study level and E (effect size) the level of effect-size pairs
within studies. The two-level model has only one level of heterogeneity,
reported as `study_sd1` and `study_sd2`: the paper’s \tau_1 and \tau_2.
The same \beta links true effects within and between studies.

The study effects u\_{1k} and u\_{2k} capture clustering of the *true*
effects within studies. The sampling errors of different pairs are
assumed independent, even within a study. When a study reports several
effect sizes from the same participants, their sampling errors are
likely correlated as well, which the model does not account for.

Rather than sampling every latent effect, the Stan program integrates
\theta, \epsilon, and u out analytically. Each pair contributes a 2
\times 2 block and each study a rank-2 correction, handled with the
Woodbury identity. Stan therefore samples only the hyperparameters: \mu,
\alpha, \beta, and the SDs (seven in the three-level model, five in the
two-level model), plus any moderator coefficients. That makes fits fast
and avoids the funnel geometry that causes divergent transitions when
sampling error is large relative to the heterogeneity. Without
moderators, the posterior is the same as that of the latent-variable
program in the paper’s appendix. With moderators that interact with the
endline effect, each pair has its own slope, so the study effects enter
each pair through its own loading; the Woodbury step handles this in the
same way.

## Reference

Gilbert, J. B., & Himmelsbach, Z. (2026). *Is effect fadeout worse than
we think? Adjusting for correlated sampling error in meta-analyses of
behavioral interventions* (EdWorkingPaper No. 26-1394). Annenberg
Institute at Brown University. <https://doi.org/10.26300/87r9-qm15>
