#' Persistence meta-regression adjusted for correlated sampling error
#'
#' Fits the Gilbert and Himmelsbach (2026) meta-regression of follow-up effect
#' sizes on endline effect sizes, accounting for the sampling error in both and
#' for the correlation between them. The slope `beta` is the *conditional
#' persistence* of effects: 1 means effects fully persist, 0 means they fully
#' fade out.
#'
#' @section Model:
#' For effect-size pair \eqn{j} in study \eqn{k}, with observed endline and
#' follow-up effect sizes \eqn{\delta_{1jk}} and \eqn{\delta_{2jk}},
#' \deqn{\theta_{1jk} = \mu + u_{1k} + \epsilon_{1jk}}{theta1_jk = mu + u1_k + eps1_jk}
#' \deqn{\theta_{2jk} = \alpha + \beta \theta_{1jk} + u_{2k} + \epsilon_{2jk}}{theta2_jk = alpha + beta * theta1_jk + u2_k + eps2_jk}
#' \deqn{(\delta_{1jk}, \delta_{2jk}) \sim N\left((\theta_{1jk}, \theta_{2jk}),
#'   \Sigma_{jk}\right),}{(es1_jk, es2_jk) ~ N((theta1_jk, theta2_jk), Sigma_jk),}
#' where \eqn{\Sigma_{jk}} has variances `se1^2` and `se2^2` and correlation
#' `rho`, and
#' \eqn{u_{1k} \sim N(0, \sigma_{S1}^2)}{u1_k ~ N(0, sigma_S1^2)},
#' \eqn{u_{2k} \sim N(0, \sigma_{S2}^2)}{u2_k ~ N(0, sigma_S2^2)},
#' \eqn{\epsilon_{1jk} \sim N(0, \sigma_{E1}^2)}{eps1_jk ~ N(0, sigma_E1^2)},
#' and \eqn{\epsilon_{2jk} \sim N(0, \sigma_{E2}^2)}{eps2_jk ~ N(0, sigma_E2^2)}.
#' The same `beta` links the true effects within and between studies.
#'
#' The four standard deviations \eqn{\sigma_{S1}}{sigma_S1},
#' \eqn{\sigma_{S2}}{sigma_S2}, \eqn{\sigma_{E1}}{sigma_E1}, and
#' \eqn{\sigma_{E2}}{sigma_E2} are reported as `study_sd1`, `study_sd2`,
#' `es_sd1`, and `es_sd2`: S (study) is the between-study level and E (effect
#' size) the level of effect-size pairs within studies. The "1" SDs describe
#' the true endline effects. The "2" SDs are *residual*: they describe the
#' true follow-up effects after conditioning on the true endline effects, so
#' the total SD of the true follow-up effects is at least as large (larger
#' whenever `beta` is not 0).
#'
#' With `study = NULL`, or when every study contributes one pair, the model
#' has a single level of heterogeneity: the two-level model in the paper,
#' which treats each pair as its own study. Only the total variance across
#' pairs is identified, so the output reports it as the between-study SDs
#' `study_sd1` and `study_sd2` (the paper's \eqn{\tau_1}{tau_1} and
#' \eqn{\tau_2}{tau_2}), and there are no `es_sd1` or `es_sd2`. If studies do
#' contribute several pairs, pass `study` to fit the three-level model.
#'
#' The study effects \eqn{u_{1k}} and \eqn{u_{2k}} capture clustering of the
#' *true* effects within studies. The sampling errors of different pairs are
#' assumed independent, even within a study. When a study reports several
#' effect sizes from the same participants, their sampling errors are likely
#' correlated as well, which the model does not account for.
#'
#' The latent \eqn{\theta}, \eqn{\epsilon}, and \eqn{u} are integrated out
#' analytically, so Stan samples only the hyperparameters and any moderator
#' coefficients. That makes sampling fast and free of the funnel geometry that
#' causes divergent transitions when sampling error is large relative to the
#' heterogeneity. Without moderators, the posterior is the same as that of the
#' latent-variable program in the paper's appendix.
#'
#' @section Moderators:
#' `mods` adds study or effect-size characteristics \eqn{x_{jk}}{x_jk}, such as
#' whether a study was peer reviewed, to both equations:
#' \deqn{\theta_{1jk} = \mu + x_{jk}'\gamma_1 + u_{1k} + \epsilon_{1jk}}{theta1_jk = mu + x_jk' gamma1 + u1_k + eps1_jk}
#' \deqn{\theta_{2jk} = \alpha + x_{jk}'\gamma_2 + (\beta + z_{jk}'\lambda)\,\theta_{1jk} + u_{2k} + \epsilon_{2jk},}{theta2_jk = alpha + x_jk' gamma2 + (beta + z_jk' lambda) * theta1_jk + u2_k + eps2_jk,}
#' where \eqn{z_{jk}}{z_jk} holds the moderators chosen by `interact` (none by
#' default).
#'
#' * \eqn{\gamma_2}{gamma2}, reported as `alpha:<moderator>`, is the
#'   moderator's association with the true follow-up effect, holding the true
#'   endline effect fixed.
#' * \eqn{\lambda}{lambda}, reported as `beta:<moderator>`, is the difference
#'   in conditional persistence per unit of the moderator. With interactions,
#'   `beta` is the conditional persistence when every interacting moderator is
#'   0; [gh_slopes()] gives the slope at chosen moderator values.
#' * \eqn{\gamma_1}{gamma1}, reported as `mu:<moderator>`, is the moderator's
#'   association with the true endline effect. It is there so that `alpha:`
#'   and `beta:` terms are unbiased, rather than to be interpreted: if the
#'   moderator is related to the endline effects and \eqn{\gamma_1}{gamma1}
#'   were left out, the model would shrink every endline effect toward one
#'   common mean, and the moderator's follow-up coefficient would pick up the
#'   same mix of attenuation and correlated-sampling-error bias that affects
#'   the naive slope.
#'
#' Moderators are coded as in [stats::lm()]: factors become dummy variables
#' and numeric moderators enter as they are, so `mu`, `alpha`, and `beta`
#' describe effects with every moderator at 0. Center numeric moderators
#' first if 0 is not a meaningful value. Moderators are assumed to be measured
#' without error, and the heterogeneity SDs are the same at every value of the
#' moderators.
#'
#' @section The sampling correlation `rho`:
#' For a difference in means with a constant treatment effect, the correlation
#' between the endline and follow-up effect sizes equals the correlation of the
#' outcome across time (its test-retest reliability). It is rarely reported, so
#' the paper treats it as a sensitivity parameter: fit the model over a grid of
#' values with [gh_sensitivity()]. `rho` can also be a column of
#' study-specific values.
#'
#' @param data A data frame with one row per pair of effect sizes, or `NULL`
#'   to take the variables from the calling environment.
#' @param es1,se1 Endline effect sizes and their standard errors.
#' @param es2,se2 Follow-up effect sizes and their standard errors.
#' @param study Optional study identifier, for data with more than one pair of
#'   effect sizes per study.
#' @param rho The correlation between the sampling errors of `es1` and `es2`:
#'   a single number, or a vector or column with one value per pair, each in
#'   (-1, 1).
#' @param mods Optional one-sided formula of moderators, such as
#'   `~ peer_review` or `~ peer_review + design`, evaluated in `data`. Each
#'   moderator needs one value per pair; study-level moderators repeat the
#'   study's value on each of its pairs. See the Moderators section.
#' @param interact Which moderators also change the slope `beta`: `FALSE`
#'   (none, the default), `TRUE` (all of `mods`), or a one-sided formula with
#'   a subset of the terms in `mods`, such as `~ peer_review`.
#' @param prior Priors, from [gh_prior()].
#' @param backend `"cmdstanr"` or `"rstan"`; see [gh_backend()].
#' @param chains Number of Markov chains.
#' @param cores Number of chains to run in parallel.
#' @param iter_warmup,iter_sampling Warmup and sampling iterations per chain.
#' @param seed Random seed for Stan.
#' @param refresh How often Stan reports progress; 0 is silent.
#' @param ... Further arguments to `$sample()` (cmdstanr) or
#'   [rstan::sampling()], such as `adapt_delta`
#'   (cmdstanr) or `control = list(adapt_delta = .99)` (rstan).
#'
#' @details `es1`, `se1`, `es2`, `se2`, `study`, and `rho` are evaluated in
#'   `data`, so they can be bare column names, expressions such as
#'   `sqrt(var1)`, or column names as strings.
#'
#' @return An object of class `gh_reg` with elements
#'   \describe{
#'     \item{`summary`}{posterior summary of the parameters, a tibble with
#'       columns `term`, `estimate`, `std.error`, `ci.lower`, `ci.upper`,
#'       `rhat`, `ess_bulk`, and `ess_tail`; see [summary.gh_reg()]}
#'     \item{`draws`}{posterior draws, a `posterior::draws_array`}
#'     \item{`fit`}{the `CmdStanMCMC` or `stanfit` object, which keeps the
#'       Stan program's names (`es_sd1` and `es_sd2` in the two-level model)}
#'     \item{`levels`}{2 or 3}
#'     \item{`n_pairs`, `n_studies`}{sample sizes}
#'     \item{`rho`}{the sampling correlations used, one per pair}
#'     \item{`mods`}{`NULL` without moderators; otherwise the moderator
#'       formulas and coding, used by [gh_slopes()]}
#'     \item{`divergences`, `max_treedepth`}{sampler diagnostics}}
#'   The parameters are
#'   \describe{
#'     \item{`beta`}{conditional persistence (with interactions, at moderator
#'       values of 0)}
#'     \item{`beta:<moderator>`}{difference in conditional persistence per unit
#'       of the moderator (with `interact`)}
#'     \item{`alpha`}{mean true follow-up effect when the true endline effect
#'       is 0}
#'     \item{`alpha:<moderator>`}{difference in the true follow-up effect per
#'       unit of the moderator, holding the true endline effect fixed}
#'     \item{`mu`}{mean true endline effect}
#'     \item{`mu:<moderator>`}{difference in the mean true endline effect per
#'       unit of the moderator}
#'     \item{`study_sd1`}{between-study SD of the true endline effects}
#'     \item{`study_sd2`}{between-study residual SD of the true follow-up
#'       effects, given the true endline effects}
#'     \item{`es_sd1`}{SD of the true endline effects across effect-size pairs
#'       within a study (three-level model only)}
#'     \item{`es_sd2`}{residual SD of the true follow-up effects across
#'       effect-size pairs within a study, given the true endline effects
#'       (three-level model only)}}
#'
#' @references Gilbert, J. B., & Himmelsbach, Z. (2026). *Is effect fadeout
#'   worse than we think? Adjusting for correlated sampling error in
#'   meta-analyses of behavioral interventions* (EdWorkingPaper No. 26-1394).
#'   Annenberg Institute at Brown University. \doi{10.26300/87r9-qm15}
#'
#' @seealso [gh_sensitivity()] to vary `rho`, [gh_slopes()] for slopes at
#'   chosen moderator values, [gh_prior()], [gh_simulate()].
#' @examplesIf interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")
#' fit <- gh_reg(persist_sim, es1, se1, es2, se2, study = study, rho = 0.6,
#'               seed = 1)
#' fit
#' coef(fit)
#'
#' # study-specific sampling correlations
#' gh_reg(persist_sim, es1, se1, es2, se2, study = study, rho = rho, seed = 1)
#'
#' # a moderator that shifts the effects and changes the slope
#' set.seed(2)
#' d <- gh_simulate(n_studies = 150, n = 200, rho = 0.6,
#'                  x = rbinom(150, 1, 0.5), mu_x = 0.2, beta_x = -0.2)
#' fit_x <- gh_reg(d, es1, se1, es2, se2, rho = 0.6, mods = ~ x,
#'                 interact = TRUE, seed = 1)
#' fit_x
#' gh_slopes(fit_x)
#' @export
gh_reg <- function(data, es1, se1, es2, se2, study = NULL, rho, mods = NULL,
                   interact = FALSE, prior = gh_prior(), backend = gh_backend(),
                   chains = 4, cores = chains, iter_warmup = 1000,
                   iter_sampling = 1000, seed = NULL, refresh = 0, ...) {
  call <- match.call()
  if (missing(rho))
    stop("`rho`, the sampling correlation between `es1` and `es2`, is required.\n",
         "It is usually unknown: see ?gh_sensitivity to fit a range of values.",
         call. = FALSE)
  d <- .gh_data(data, rlang::enquo(es1), rlang::enquo(se1), rlang::enquo(es2),
                rlang::enquo(se2), rlang::enquo(study), rlang::enquo(rho))
  m <- .gh_mods(mods, interact, data, d$sdata$K)
  if (!inherits(prior, "gh_prior")) stop("`prior` must come from gh_prior().", call. = FALSE)
  # priors made by ghreg < 0.3.0 have no moderator prior
  if (is.null(prior$p_mods)) prior$p_mods <- c(0, 1)
  backend <- match.arg(backend, c("cmdstanr", "rstan"))

  P <- ncol(m$xm); Q <- ncol(m$xi)
  pars <- c("beta", if (Q) "lam", "alpha", if (P) "g2", "mu", if (P) "g1",
            if (d$sdata$has_study) c("study_sd1[1]", "study_sd2[1]"),
            "es_sd1", "es_sd2")
  sdata <- c(d$sdata, list(P = P, xm = m$xm, Q = Q, xi = m$xi), unclass(prior))
  s <- .gh_sample(backend, sdata, pars, chains = chains,
                  cores = cores, iter_warmup = iter_warmup,
                  iter_sampling = iter_sampling, seed = seed, refresh = refresh, ...)
  v <- posterior::variables(s$draws)
  # With one level of heterogeneity, its SDs are between-study SDs, as in a
  # standard random-effects meta-analysis (in the Stan program they are the
  # pair-level SDs, since that level is always present).
  if (!d$sdata$has_study) v <- sub("^es_sd", "study_sd", v)
  # moderator coefficients are named after the equation they belong to
  for (p in list(c("lam", "beta"), c("g2", "alpha"), c("g1", "mu"))) {
    cols <- if (p[1] == "lam") colnames(m$xi) else colnames(m$xm)
    at <- grep(paste0("^", p[1], "\\["), v)
    v[at] <- paste0(p[2], ":", cols[as.integer(sub(".*\\[(\\d+)\\]$", "\\1", v[at]))])
  }
  posterior::variables(s$draws) <- v

  out <- structure(
    list(summary = .summarise(s$draws), draws = s$draws, fit = s$fit,
         levels = if (d$sdata$has_study) 3L else 2L, n_pairs = d$sdata$K,
         n_studies = d$sdata$J, rho = d$rho, mods = m$info, prior = prior,
         backend = backend, divergences = s$divergences,
         max_treedepth = s$treedepth, call = call),
    class = "gh_reg")
  .check_fit(out)
  out
}

# Evaluate the inputs in `data` and build the Stan data list.
.gh_data <- function(data, es1, se1, es2, se2, study, rho) {
  if (!is.null(data) && !is.data.frame(data))
    stop("`data` must be a data frame or NULL.", call. = FALSE)
  get <- function(q, what) {
    x <- rlang::eval_tidy(q, data)
    if (is.character(x) && length(x) == 1 && !is.null(data) && x %in% names(data))
      x <- data[[x]]
    if (is.null(x)) stop("`", what, "` is missing.", call. = FALSE)
    x
  }
  num <- function(q, what) {
    x <- get(q, what)
    if (!is.numeric(x)) stop("`", what, "` must be numeric.", call. = FALSE)
    as.numeric(x)
  }
  y1 <- num(es1, "es1"); s1 <- num(se1, "se1")
  y2 <- num(es2, "es2"); s2 <- num(se2, "se2")
  r <- num(rho, "rho")
  K <- length(y1)
  g <- if (rlang::quo_is_null(study)) seq_len(K) else get(study, "study")

  lens <- c(se1 = length(s1), es2 = length(y2), se2 = length(s2), study = length(g))
  if (K < 2) stop("At least two pairs of effect sizes are needed.", call. = FALSE)
  if (any(lens != K))
    stop("`es1`, `se1`, `es2`, `se2`, and `study` must have the same length.", call. = FALSE)
  if (!length(r) %in% c(1, K))
    stop("`rho` must be a single number or have one value per pair.", call. = FALSE)
  r <- rep_len(r, K)
  if (anyNA(c(y1, y2, s1, s2, r)) || anyNA(g))
    stop("Missing values are not supported; drop incomplete pairs first.", call. = FALSE)
  if (any(s1 <= 0 | s2 <= 0)) stop("Standard errors must be positive.", call. = FALSE)
  if (any(abs(r) >= 1)) stop("`rho` must be in (-1, 1).", call. = FALSE)

  gi <- match(g, unique(g))
  has_study <- as.integer(any(tabulate(gi) > 1))
  if (!rlang::quo_is_null(study) && !has_study)
    message("Every study has one pair of effect sizes: fitting the two-level model.")

  list(sdata = list(K = K, J = max(gi), g = gi, has_study = has_study,
                    y1 = y1, y2 = y2, v1 = s1^2, v2 = s2^2, c12 = r * s1 * s2),
       rho = r)
}

# Build the moderator design matrices: xm for `mods` and xi for the columns of
# xm that interact with the endline effect. `info` keeps what gh_slopes()
# needs to code new moderator values the same way.
.gh_mods <- function(mods, interact, data, K) {
  if (is.null(mods)) {
    if (!isFALSE(interact))
      stop("`interact` needs moderators: give them in `mods`.", call. = FALSE)
    return(list(xm = matrix(0, K, 0), xi = matrix(0, K, 0), info = NULL))
  }
  .check_formula(mods, "mods")
  if (!(isTRUE(interact) || isFALSE(interact) || inherits(interact, "formula")))
    stop("`interact` must be TRUE, FALSE, or a one-sided formula such as ",
         "~ peer_review.", call. = FALSE)
  if (inherits(interact, "formula")) .check_formula(interact, "interact")

  m <- .gh_design(mods, "mods", data, K)
  if (qr(cbind(1, m$X))$rank < ncol(m$X) + 1)
    stop("The moderators in `mods` are collinear, or one of them doesn't vary. ",
         "Drop or combine moderators.", call. = FALSE)
  info <- list(mods = mods, terms = m$terms, xlev = m$xlev,
               contrasts = m$contrasts, columns = colnames(m$X), interact = NULL)
  if (isFALSE(interact))
    return(list(xm = m$X, xi = matrix(0, K, 0), info = info))

  f <- if (isTRUE(interact)) mods else interact
  z <- if (isTRUE(interact)) m else .gh_design(f, "interact", data, K, m$contrasts)
  extra <- setdiff(colnames(z$X), colnames(m$X))
  if (length(extra))
    stop("Every term in `interact` must also be in `mods`; not in `mods`: ",
         paste(extra, collapse = ", "), ".", call. = FALSE)
  # the raw moderator values, as default `newdata` for gh_slopes()
  vars <- unique(stats::get_all_vars(f, if (is.null(data)) environment(f) else data))
  rownames(vars) <- NULL
  info$interact <- list(formula = f, terms = z$terms, xlev = z$xlev,
                        contrasts = z$contrasts, columns = colnames(z$X),
                        grid = if (nrow(vars) <= 20) vars)
  list(xm = m$X, xi = m$X[, colnames(z$X), drop = FALSE], info = info)
}

.check_formula <- function(f, what) {
  if (!inherits(f, "formula") || length(f) != 2)
    stop("`", what, "` must be a one-sided formula, such as ~ peer_review.",
         call. = FALSE)
  if (!length(attr(stats::terms(f), "term.labels")))
    stop("`", what, "` has no moderators.", call. = FALSE)
}

# The model matrix of a one-sided formula, without its intercept column.
.gh_design <- function(f, what, data, K, contrasts = NULL) {
  tt <- stats::terms(f, data = data)
  if (attr(tt, "intercept") == 0)
    stop("`", what, "` can't drop the intercept (`- 1` or `+ 0`): the model ",
         "already has one.", call. = FALSE)
  mf <- stats::model.frame(tt, data = if (is.null(data)) environment(f) else data,
                           na.action = stats::na.pass)
  if (nrow(mf) != K)
    stop("The moderators in `", what, "` must have one value per pair (", K, ").",
         call. = FALSE)
  if (anyNA(mf))
    stop("Missing values in `", what, "` are not supported; drop incomplete ",
         "pairs first.", call. = FALSE)
  # contrasts of factors in `mods` that also appear here
  contrasts <- contrasts[intersect(names(contrasts), names(mf))]
  X <- stats::model.matrix(tt, mf, contrasts.arg = if (length(contrasts)) contrasts)
  list(X = X[, colnames(X) != "(Intercept)", drop = FALSE],
       terms = stats::delete.response(tt), xlev = stats::.getXlevels(tt, mf),
       contrasts = attr(X, "contrasts"))
}

#' Conditional persistence at chosen moderator values
#'
#' With moderators that interact with the endline effect (`interact` in
#' [gh_reg()]), each pair of effect sizes has its own conditional persistence,
#' \eqn{\beta + z'\lambda}{beta + z' lambda}. `gh_slopes()` summarizes its
#' posterior at the moderator values in `newdata`.
#'
#' @param fit A [gh_reg()] fit with interacting moderators.
#' @param newdata A data frame of moderator values, with a column for every
#'   variable in `interact`. By default, every combination of values in the
#'   data, when there are at most 20 (for example, the two groups of a dummy
#'   moderator).
#' @param ci.level Probability mass of the credible intervals.
#' @return A tibble with the columns of `newdata` and `estimate`, `std.error`,
#'   `ci.lower`, and `ci.upper`: the posterior mean, SD, and equal-tailed
#'   credible interval of the conditional persistence at those values.
#' @examplesIf interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")
#' set.seed(2)
#' d <- gh_simulate(n_studies = 150, n = 200, rho = 0.6,
#'                  x = rbinom(150, 1, 0.5), mu_x = 0.2, beta_x = -0.2)
#' fit <- gh_reg(d, es1, se1, es2, se2, rho = 0.6, mods = ~ x,
#'               interact = TRUE, seed = 1)
#' gh_slopes(fit)
#' gh_slopes(fit, newdata = data.frame(x = 0.5))
#' @export
gh_slopes <- function(fit, newdata = NULL, ci.level = 0.95) {
  if (!inherits(fit, "gh_reg")) stop("`fit` must come from gh_reg().", call. = FALSE)
  int <- fit$mods$interact
  if (is.null(int))
    stop("This model has no moderators interacting with the endline effect, ",
         "so every pair has the same conditional persistence, `beta`.", call. = FALSE)
  if (!is.numeric(ci.level) || length(ci.level) != 1 || ci.level <= 0 || ci.level >= 1)
    stop("`ci.level` must be a number between 0 and 1.", call. = FALSE)
  if (is.null(newdata)) {
    newdata <- int$grid
    if (is.null(newdata))
      stop("The interacting moderators take more than 20 combinations of ",
           "values in the data: give the values you want in `newdata`.", call. = FALSE)
  }
  if (!is.data.frame(newdata)) stop("`newdata` must be a data frame.", call. = FALSE)
  mf <- stats::model.frame(int$terms, newdata, xlev = int$xlev,
                           na.action = stats::na.fail)
  Z <- stats::model.matrix(int$terms, mf, contrasts.arg = int$contrasts)
  Z <- Z[, int$columns, drop = FALSE]
  dm <- posterior::as_draws_matrix(fit$draws)
  b <- as.numeric(dm[, "beta"]) +
    unclass(dm[, paste0("beta:", int$columns), drop = FALSE]) %*% t(Z)
  a <- (1 - ci.level) / 2
  tibble::as_tibble(cbind(
    as.data.frame(newdata),
    estimate = colMeans(b), std.error = apply(b, 2, stats::sd),
    ci.lower = apply(b, 2, stats::quantile, a, names = FALSE),
    ci.upper = apply(b, 2, stats::quantile, 1 - a, names = FALSE)))
}

# Posterior summary as a tibble with broom-like column names: estimate and
# std.error are the posterior mean and SD, ci.lower and ci.upper are
# equal-tailed quantiles.
.summarise <- function(draws, ci.level = 0.95) {
  if (!is.numeric(ci.level) || length(ci.level) != 1 || ci.level <= 0 ||
      ci.level >= 1)
    stop("`ci.level` must be a number between 0 and 1.", call. = FALSE)
  a <- (1 - ci.level) / 2
  s <- posterior::summarise_draws(
    draws, estimate = mean, std.error = stats::sd,
    ci.lower = ~ unname(stats::quantile(.x, a)),
    ci.upper = ~ unname(stats::quantile(.x, 1 - a)),
    rhat = posterior::rhat, ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail)
  names(s)[names(s) == "variable"] <- "term"
  tibble::as_tibble(as.data.frame(s))
}

.check_fit <- function(x) {
  if (x$divergences > 0)
    warning(x$divergences, " divergent transitions after warmup; consider raising ",
            "adapt_delta or checking the priors.", call. = FALSE)
  if (any(x$summary$rhat > 1.01, na.rm = TRUE))
    warning("Some R-hat values exceed 1.01; run longer chains.", call. = FALSE)
  # 100 effective draws per chain (Vehtari et al., 2021): 400 with 4 chains
  min_ess <- 100 * posterior::nchains(x$draws)
  low <- x$summary$term[x$summary$ess_bulk < min_ess]
  if (length(low))
    warning("Bulk effective sample size is below ", min_ess, " (100 per chain) ",
            "for ", paste(low, collapse = ", "), "; run longer chains.",
            call. = FALSE)
  invisible(x)
}
