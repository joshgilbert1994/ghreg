#' Simulate a persistence meta-analysis
#'
#' Simulates effect sizes the way the simulations in Gilbert and Himmelsbach
#' (2026) do: draw true endline and follow-up effects from the persistence
#' model, then, for each pair, simulate a two-arm randomized trial whose
#' outcomes are correlated `rho` across time, and estimate both effects by a
#' difference in means. The sampling errors of the two estimates are therefore
#' correlated by (approximately) `rho`.
#'
#' Outcomes have unit variance within arm, so the effect sizes are on a
#' standardized scale. Participants are split evenly between arms.
#'
#' The true effects follow the model in [gh_reg()]:
#' \deqn{\theta_{1jk} = \mu + u_{1k} + \epsilon_{1jk}}{theta1_jk = mu + u1_k + eps1_jk}
#' \deqn{\theta_{2jk} = \alpha + \beta \theta_{1jk} + u_{2k} + \epsilon_{2jk}}{theta2_jk = alpha + beta * theta1_jk + u2_k + eps2_jk}
#' with study effects
#' \eqn{u_{1k} \sim N(0, \sigma_{S1}^2)}{u1_k ~ N(0, sigma_S1^2)} and
#' \eqn{u_{2k} \sim N(0, \sigma_{S2}^2)}{u2_k ~ N(0, sigma_S2^2)}
#' shared by every pair in study \eqn{k}, and pair-level deviations
#' \eqn{\epsilon_{1jk} \sim N(0, \sigma_{E1}^2)}{eps1_jk ~ N(0, sigma_E1^2)} and
#' \eqn{\epsilon_{2jk} \sim N(0, \sigma_{E2}^2)}{eps2_jk ~ N(0, sigma_E2^2)}.
#' The arguments `study_sd1`, `study_sd2`, `es_sd1`, and `es_sd2` set
#' \eqn{\sigma_{S1}}{sigma_S1}, \eqn{\sigma_{S2}}{sigma_S2},
#' \eqn{\sigma_{E1}}{sigma_E1}, and \eqn{\sigma_{E2}}{sigma_E2}, and have the
#' same names as in the output of [gh_reg()].
#'
#' By default each study contributes one pair, so the data follow the
#' two-level model, and the heterogeneity is set at the study level
#' (`study_sd1 = 0.25`, `es_sd1 = 0`). That matches [gh_reg()], which reports a
#' two-level model's SDs as `study_sd1` and `study_sd2`: with one pair per
#' study, only the total SD at each time is identified, so a two-level fit
#' estimates \eqn{\sqrt{\sigma_{S1}^2 + \sigma_{E1}^2}}{sqrt(sigma_S1^2 +
#' sigma_E1^2)} whichever level you put the variation in. To simulate data for
#' the three-level model, give studies several pairs (`pairs_per_study` above
#' 1) and set the pair-level SDs `es_sd1` or `es_sd2` above 0.
#'
#' To simulate a moderator, give its values in `x`, one per study or one per
#' pair, and its effects in `mu_x`, `alpha_x`, and `beta_x`:
#' \deqn{\theta_{1jk} = \mu + \mu_x x_{jk} + u_{1k} + \epsilon_{1jk}}{theta1_jk = mu + mu_x * x_jk + u1_k + eps1_jk}
#' \deqn{\theta_{2jk} = \alpha + \alpha_x x_{jk} + (\beta + \beta_x x_{jk})\,\theta_{1jk} + u_{2k} + \epsilon_{2jk}.}{theta2_jk = alpha + alpha_x * x_jk + (beta + beta_x * x_jk) * theta1_jk + u2_k + eps2_jk.}
#' These match the `mu:x`, `alpha:x`, and `beta:x` terms of
#' `gh_reg(mods = ~ x, interact = TRUE)`.
#'
#' Each pair is simulated as its own trial, so sampling errors are independent
#' across pairs, including pairs from the same study. In real meta-analyses,
#' several effect sizes from one study often share participants, so their
#' sampling errors are correlated; neither `gh_simulate()` nor [gh_reg()]
#' models that.
#'
#' @param n_studies Number of studies.
#' @param pairs_per_study Pairs of effect sizes per study: one number, or one
#'   per study.
#' @param n Participants per trial: one number, or one per pair.
#' @param rho Correlation of the outcome across time (the test-retest
#'   reliability): one number, or one per pair.
#' @param mu Mean true endline effect.
#' @param alpha Mean true follow-up effect when the true endline effect is 0.
#' @param beta Conditional persistence: the slope of the true follow-up effect
#'   on the true endline effect.
#' @param es_sd1 SD of the true endline effects across effect-size pairs within
#'   a study.
#' @param es_sd2 Residual SD of the true follow-up effects across effect-size
#'   pairs within a study, given the true endline effects.
#' @param study_sd1 Between-study SD of the true endline effects.
#' @param study_sd2 Between-study residual SD of the true follow-up effects,
#'   given the true endline effects.
#' @param x Optional numeric moderator: one value per study, or one per pair.
#' @param mu_x,alpha_x,beta_x Effects of `x` on the mean true endline effect,
#'   on the true follow-up effect given the true endline effect, and on the
#'   conditional persistence.
#' @return A data frame with one row per pair: `study`, `es_id`, `n`, `rho`,
#'   the moderator `x` (if given), the estimates `es1`, `se1`, `es2`, `se2`,
#'   and the true effects `theta1` and `theta2`.
#' @examples
#' set.seed(1)
#' d <- gh_simulate(n_studies = 100, n = 100, rho = 0.7)
#' head(d)
#' # the naive meta-regression slope is inflated (true beta = 0.5)
#' coef(lm(es2 ~ es1, d))
#'
#' # three-level data: 40 studies with 3 pairs each and study-level variation
#' d3 <- gh_simulate(n_studies = 40, pairs_per_study = 3, rho = 0.7,
#'                   es_sd1 = 0.15, study_sd1 = 0.2, study_sd2 = 0.05)
#' table(table(d3$study))
#'
#' # a study-level dummy moderator that lowers persistence by 0.2
#' dx <- gh_simulate(n_studies = 100, x = rbinom(100, 1, 0.5), beta_x = -0.2)
#' head(dx)
#' @export
gh_simulate <- function(n_studies = 50, pairs_per_study = 1, n = 100, rho = 0.5,
                        mu = 0.5, alpha = 0, beta = 0.5, es_sd1 = 0,
                        es_sd2 = 0, study_sd1 = 0.25, study_sd2 = 0, x = NULL,
                        mu_x = 0, alpha_x = 0, beta_x = 0) {
  pairs_per_study <- rep_len(pairs_per_study, n_studies)
  if (any(pairs_per_study < 1)) stop("`pairs_per_study` must be at least 1.", call. = FALSE)
  study <- rep(seq_len(n_studies), pairs_per_study)
  K <- length(study)
  if (!length(n) %in% c(1, K) || !length(rho) %in% c(1, K))
    stop("`n` and `rho` must be a single number or have one value per pair (",
         K, ").", call. = FALSE)
  n <- rep_len(n, K)
  rho <- rep_len(rho, K)
  if (any(n < 4)) stop("`n` must be at least 4.", call. = FALSE)
  if (any(abs(rho) >= 1)) stop("`rho` must be in (-1, 1).", call. = FALSE)
  sds <- c(es_sd1 = es_sd1, es_sd2 = es_sd2, study_sd1 = study_sd1,
           study_sd2 = study_sd2)
  if (!is.numeric(sds) || length(sds) != 4 || anyNA(sds) || any(sds < 0))
    stop("`es_sd1`, `es_sd2`, `study_sd1`, and `study_sd2` must each be a single ",
         "number >= 0.", call. = FALSE)

  fx <- c(mu_x = mu_x, alpha_x = alpha_x, beta_x = beta_x)
  if (!is.numeric(fx) || length(fx) != 3 || anyNA(fx))
    stop("`mu_x`, `alpha_x`, and `beta_x` must each be a single number.", call. = FALSE)
  if (is.null(x)) {
    if (any(fx != 0)) stop("Give the moderator's values in `x`.", call. = FALSE)
    xk <- rep(0, K)
  } else {
    if (!is.numeric(x) || anyNA(x))
      stop("`x` must be numeric, without missing values.", call. = FALSE)
    if (length(x) == n_studies) xk <- x[study]
    else if (length(x) == K) xk <- x
    else stop("`x` must have one value per study (", n_studies, ") or per pair (",
              K, ").", call. = FALSE)
  }

  u1 <- stats::rnorm(n_studies, 0, study_sd1)[study]
  u2 <- stats::rnorm(n_studies, 0, study_sd2)[study]
  theta1 <- mu + mu_x * xk + u1 + stats::rnorm(K, 0, es_sd1)
  theta2 <- alpha + alpha_x * xk + (beta + beta_x * xk) * theta1 + u2 +
    stats::rnorm(K, 0, es_sd2)

  es <- t(vapply(seq_len(K), function(i)
    .sim_trial(n[i], theta1[i], theta2[i], rho[i]), numeric(4)))

  out <- data.frame(study = study, es_id = seq_len(K), n = n, rho = rho)
  if (!is.null(x)) out$x <- xk
  cbind(out, data.frame(es1 = es[, 1], se1 = es[, 2], es2 = es[, 3], se2 = es[, 4],
                        theta1 = theta1, theta2 = theta2))
}

# One trial: difference in means with its OLS standard error, at both times.
.sim_trial <- function(n, theta1, theta2, rho) {
  treat <- sample(rep_len(0:1, n))
  z1 <- stats::rnorm(n)
  z2 <- rho * z1 + sqrt(1 - rho^2) * stats::rnorm(n)
  est <- function(y) {
    m1 <- mean(y[treat == 1]); m0 <- mean(y[treat == 0])
    n1 <- sum(treat); n0 <- n - n1
    s2 <- (sum((y[treat == 1] - m1)^2) + sum((y[treat == 0] - m0)^2)) / (n - 2)
    c(m1 - m0, sqrt(s2 * (1 / n1 + 1 / n0)))
  }
  c(est(z1 + theta1 * treat), est(z2 + theta2 * treat))
}
