# Persistence meta-regression adjusted for correlated sampling error

Fits the Gilbert and Himmelsbach (2026) meta-regression of follow-up
effect sizes on endline effect sizes, accounting for the sampling error
in both and for the correlation between them. The slope `beta` is the
*conditional persistence* of effects: 1 means effects fully persist, 0
means they fully fade out.

## Usage

``` r
gh_reg(
  data,
  es1,
  se1,
  es2,
  se2,
  study = NULL,
  rho,
  mods = NULL,
  interact = FALSE,
  prior = gh_prior(),
  backend = gh_backend(),
  chains = 4,
  cores = chains,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = NULL,
  refresh = 0,
  ...
)
```

## Arguments

- data:

  A data frame with one row per pair of effect sizes, or `NULL` to take
  the variables from the calling environment.

- es1, se1:

  Endline effect sizes and their standard errors.

- es2, se2:

  Follow-up effect sizes and their standard errors.

- study:

  Optional study identifier, for data with more than one pair of effect
  sizes per study.

- rho:

  The correlation between the sampling errors of `es1` and `es2`: a
  single number, or a vector or column with one value per pair, each in
  (-1, 1).

- mods:

  Optional one-sided formula of moderators, such as `~ peer_review` or
  `~ peer_review + design`, evaluated in `data`. Each moderator needs
  one value per pair; study-level moderators repeat the study's value on
  each of its pairs. See the Moderators section.

- interact:

  Which moderators also change the slope `beta`: `FALSE` (none, the
  default), `TRUE` (all of `mods`), or a one-sided formula with a subset
  of the terms in `mods`, such as `~ peer_review`.

- prior:

  Priors, from
  [`gh_prior()`](https://joshgilbert1994.github.io/ghreg/reference/gh_prior.md).

- backend:

  `"cmdstanr"` or `"rstan"`; see
  [`gh_backend()`](https://joshgilbert1994.github.io/ghreg/reference/gh_backend.md).

- chains:

  Number of Markov chains.

- cores:

  Number of chains to run in parallel.

- iter_warmup, iter_sampling:

  Warmup and sampling iterations per chain.

- seed:

  Random seed for Stan.

- refresh:

  How often Stan reports progress; 0 is silent.

- ...:

  Further arguments to `$sample()` (cmdstanr) or
  [`rstan::sampling()`](https://mc-stan.org/rstan/reference/stanmodel-method-sampling.html),
  such as `adapt_delta` (cmdstanr) or
  `control = list(adapt_delta = .99)` (rstan).

## Value

An object of class `gh_reg` with elements

- `summary`:

  posterior summary of the parameters, a tibble with columns `term`,
  `estimate`, `std.error`, `ci.lower`, `ci.upper`, `rhat`, `ess_bulk`,
  and `ess_tail`; see
  [`summary.gh_reg()`](https://joshgilbert1994.github.io/ghreg/reference/gh_reg-methods.md)

- `draws`:

  posterior draws, a
  [`posterior::draws_array`](https://mc-stan.org/posterior/reference/draws_array.html)

- `fit`:

  the `CmdStanMCMC` or `stanfit` object, which keeps the Stan program's
  names (`es_sd1` and `es_sd2` in the two-level model)

- `levels`:

  2 or 3

- `n_pairs`, `n_studies`:

  sample sizes

- `rho`:

  the sampling correlations used, one per pair

- `mods`:

  `NULL` without moderators; otherwise the moderator formulas and
  coding, used by
  [`gh_slopes()`](https://joshgilbert1994.github.io/ghreg/reference/gh_slopes.md)

- `divergences`, `max_treedepth`:

  sampler diagnostics

The parameters are

- `beta`:

  conditional persistence (with interactions, at moderator values of 0)

- `beta:<moderator>`:

  difference in conditional persistence per unit of the moderator (with
  `interact`)

- `alpha`:

  mean true follow-up effect when the true endline effect is 0

- `alpha:<moderator>`:

  difference in the true follow-up effect per unit of the moderator,
  holding the true endline effect fixed

- `mu`:

  mean true endline effect

- `mu:<moderator>`:

  difference in the mean true endline effect per unit of the moderator

- `study_sd1`:

  between-study SD of the true endline effects

- `study_sd2`:

  between-study residual SD of the true follow-up effects, given the
  true endline effects

- `es_sd1`:

  SD of the true endline effects across effect-size pairs within a study
  (three-level model only)

- `es_sd2`:

  residual SD of the true follow-up effects across effect-size pairs
  within a study, given the true endline effects (three-level model
  only)

## Details

`es1`, `se1`, `es2`, `se2`, `study`, and `rho` are evaluated in `data`,
so they can be bare column names, expressions such as `sqrt(var1)`, or
column names as strings.

## Model

For effect-size pair \\j\\ in study \\k\\, with observed endline and
follow-up effect sizes \\\delta\_{1jk}\\ and \\\delta\_{2jk}\\,
\$\$\theta\_{1jk} = \mu + u\_{1k} + \epsilon\_{1jk}\$\$
\$\$\theta\_{2jk} = \alpha + \beta \theta\_{1jk} + u\_{2k} +
\epsilon\_{2jk}\$\$ \$\$(\delta\_{1jk}, \delta\_{2jk}) \sim
N\left((\theta\_{1jk}, \theta\_{2jk}), \Sigma\_{jk}\right),\$\$ where
\\\Sigma\_{jk}\\ has variances `se1^2` and `se2^2` and correlation
`rho`, and \\u\_{1k} \sim N(0, \sigma\_{S1}^2)\\, \\u\_{2k} \sim N(0,
\sigma\_{S2}^2)\\, \\\epsilon\_{1jk} \sim N(0, \sigma\_{E1}^2)\\, and
\\\epsilon\_{2jk} \sim N(0, \sigma\_{E2}^2)\\. The same `beta` links the
true effects within and between studies.

The four standard deviations \\\sigma\_{S1}\\, \\\sigma\_{S2}\\,
\\\sigma\_{E1}\\, and \\\sigma\_{E2}\\ are reported as `study_sd1`,
`study_sd2`, `es_sd1`, and `es_sd2`: S (study) is the between-study
level and E (effect size) the level of effect-size pairs within studies.
The "1" SDs describe the true endline effects. The "2" SDs are
*residual*: they describe the true follow-up effects after conditioning
on the true endline effects, so the total SD of the true follow-up
effects is at least as large (larger whenever `beta` is not 0).

With `study = NULL`, or when every study contributes one pair, the model
has a single level of heterogeneity: the two-level model in the paper,
which treats each pair as its own study. Only the total variance across
pairs is identified, so the output reports it as the between-study SDs
`study_sd1` and `study_sd2` (the paper's \\\tau_1\\ and \\\tau_2\\), and
there are no `es_sd1` or `es_sd2`. If studies do contribute several
pairs, pass `study` to fit the three-level model.

The study effects \\u\_{1k}\\ and \\u\_{2k}\\ capture clustering of the
*true* effects within studies. The sampling errors of different pairs
are assumed independent, even within a study. When a study reports
several effect sizes from the same participants, their sampling errors
are likely correlated as well, which the model does not account for.

The latent \\\theta\\, \\\epsilon\\, and \\u\\ are integrated out
analytically, so Stan samples only the hyperparameters and any moderator
coefficients. That makes sampling fast and free of the funnel geometry
that causes divergent transitions when sampling error is large relative
to the heterogeneity. Without moderators, the posterior is the same as
that of the latent-variable program in the paper's appendix.

## Moderators

`mods` adds study or effect-size characteristics \\x\_{jk}\\, such as
whether a study was peer reviewed, to both equations: \$\$\theta\_{1jk}
= \mu + x\_{jk}'\gamma_1 + u\_{1k} + \epsilon\_{1jk}\$\$
\$\$\theta\_{2jk} = \alpha + x\_{jk}'\gamma_2 + (\beta +
z\_{jk}'\lambda)\\\theta\_{1jk} + u\_{2k} + \epsilon\_{2jk},\$\$ where
\\z\_{jk}\\ holds the moderators chosen by `interact` (none by default).

- \\\gamma_2\\, reported as `alpha:<moderator>`, is the moderator's
  association with the true follow-up effect, holding the true endline
  effect fixed.

- \\\lambda\\, reported as `beta:<moderator>`, is the difference in
  conditional persistence per unit of the moderator. With interactions,
  `beta` is the conditional persistence when every interacting moderator
  is 0;
  [`gh_slopes()`](https://joshgilbert1994.github.io/ghreg/reference/gh_slopes.md)
  gives the slope at chosen moderator values.

- \\\gamma_1\\, reported as `mu:<moderator>`, is the moderator's
  association with the true endline effect. It is there so that `alpha:`
  and `beta:` terms are unbiased, rather than to be interpreted: if the
  moderator is related to the endline effects and \\\gamma_1\\ were left
  out, the model would shrink every endline effect toward one common
  mean, and the moderator's follow-up coefficient would pick up the same
  mix of attenuation and correlated-sampling-error bias that affects the
  naive slope.

Moderators are coded as in
[`stats::lm()`](https://rdrr.io/r/stats/lm.html): factors become dummy
variables and numeric moderators enter as they are, so `mu`, `alpha`,
and `beta` describe effects with every moderator at 0. Center numeric
moderators first if 0 is not a meaningful value. Moderators are assumed
to be measured without error, and the heterogeneity SDs are the same at
every value of the moderators.

## The sampling correlation `rho`

For a difference in means with a constant treatment effect, the
correlation between the endline and follow-up effect sizes equals the
correlation of the outcome across time (its test-retest reliability). It
is rarely reported, so the paper treats it as a sensitivity parameter:
fit the model over a grid of values with
[`gh_sensitivity()`](https://joshgilbert1994.github.io/ghreg/reference/gh_sensitivity.md).
`rho` can also be a column of study-specific values.

## References

Gilbert, J. B., & Himmelsbach, Z. (2026). *Is effect fadeout worse than
we think? Adjusting for correlated sampling error in meta-analyses of
behavioral interventions* (EdWorkingPaper No. 26-1394). Annenberg
Institute at Brown University.
[doi:10.26300/87r9-qm15](https://doi.org/10.26300/87r9-qm15)

## See also

[`gh_sensitivity()`](https://joshgilbert1994.github.io/ghreg/reference/gh_sensitivity.md)
to vary `rho`,
[`gh_slopes()`](https://joshgilbert1994.github.io/ghreg/reference/gh_slopes.md)
for slopes at chosen moderator values,
[`gh_prior()`](https://joshgilbert1994.github.io/ghreg/reference/gh_prior.md),
[`gh_simulate()`](https://joshgilbert1994.github.io/ghreg/reference/gh_simulate.md).

## Examples

``` r
fit <- gh_reg(persist_sim, es1, se1, es2, se2, study = study, rho = 0.6,
              seed = 1)
fit
#> Gilbert-Himmelsbach persistence meta-regression
#> 3-level model: 174 pairs of effect sizes in 60 studies
#> Sampling correlation (rho): 0.6
#> Backend: rstan, 4 chains x 1000 draws; 0 divergent transitions
#> 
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
coef(fit)
#>        beta       alpha          mu   study_sd1   study_sd2      es_sd1 
#>  0.45505544 -0.03862604  0.44357281  0.12839166  0.05835960  0.16132593 
#>      es_sd2 
#>  0.03825907 

# study-specific sampling correlations
gh_reg(persist_sim, es1, se1, es2, se2, study = study, rho = rho, seed = 1)
#> Gilbert-Himmelsbach persistence meta-regression
#> 3-level model: 174 pairs of effect sizes in 60 studies
#> Sampling correlation (rho): varies, 0.23 to 0.94 (mean 0.67)
#> Backend: rstan, 4 chains x 1000 draws; 0 divergent transitions
#> 
#> # A tibble: 7 × 8
#>   term      estimate std.error ci.lower ci.upper  rhat ess_bulk ess_tail
#>   <chr>        <dbl>     <dbl>    <dbl>    <dbl> <dbl>    <dbl>    <dbl>
#> 1 beta        0.336     0.0895  0.150     0.502   1.00    1559.    2274.
#> 2 alpha       0.0130    0.0428 -0.0695    0.101   1.00    1577.    2238.
#> 3 mu          0.444     0.0270  0.391     0.496   1.00    3344.    2633.
#> 4 study_sd1   0.139     0.0283  0.0844    0.196   1.00    2431.    1255.
#> 5 study_sd2   0.0615    0.0212  0.0146    0.0992  1.00    1540.     757.
#> 6 es_sd1      0.161     0.0245  0.115     0.210   1.00    2261.    2529.
#> 7 es_sd2      0.0593    0.0240  0.00762   0.102   1.00    1222.     687.

# a moderator that shifts the effects and changes the slope
set.seed(2)
d <- gh_simulate(n_studies = 150, n = 200, rho = 0.6,
                 x = rbinom(150, 1, 0.5), mu_x = 0.2, beta_x = -0.2)
fit_x <- gh_reg(d, es1, se1, es2, se2, rho = 0.6, mods = ~ x,
                interact = TRUE, seed = 1)
fit_x
#> Gilbert-Himmelsbach persistence meta-regression
#> 2-level model: 150 pairs of effect sizes
#> Sampling correlation (rho): 0.6
#> Moderators: x
#> Interacting with the endline effect: x
#> Backend: rstan, 4 chains x 1000 draws; 0 divergent transitions
#> 
#> # A tibble: 8 × 8
#>   term      estimate std.error ci.lower ci.upper  rhat ess_bulk ess_tail
#>   <chr>        <dbl>     <dbl>    <dbl>    <dbl> <dbl>    <dbl>    <dbl>
#> 1 beta        0.517     0.0556  0.408     0.628   1.00    1632.    1971.
#> 2 beta:x     -0.106     0.0833 -0.270     0.0571  1.00    1513.    2027.
#> 3 alpha      -0.0190    0.0315 -0.0802    0.0434  1.00    1626.    2223.
#> 4 alpha:x    -0.0709    0.0557 -0.181     0.0354  1.00    1619.    2152.
#> 5 mu          0.508     0.0330  0.442     0.570   1.00    2732.    2716.
#> 6 mu:x        0.186     0.0494  0.0896    0.284   1.00    2608.    2698.
#> 7 study_sd1   0.266     0.0196  0.229     0.307   1.00    2826.    2829.
#> 8 study_sd2   0.0309    0.0182  0.00161   0.0674  1.00    1364.     777.
gh_slopes(fit_x)
#> # A tibble: 2 × 5
#>       x estimate std.error ci.lower ci.upper
#>   <int>    <dbl>     <dbl>    <dbl>    <dbl>
#> 1     0    0.517    0.0556    0.408    0.628
#> 2     1    0.411    0.0626    0.287    0.535
```
