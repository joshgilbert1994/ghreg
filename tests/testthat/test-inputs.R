d <- data.frame(study = c(1, 1, 2, 3), es1 = c(.2, .4, .1, .5), se1 = .1,
                es2 = c(.1, .3, 0, .2), se2 = .12, r = c(.5, .6, .7, .8))
q <- function(x) rlang::quo(!!rlang::enexpr(x))
prep <- function(..., study = NULL, rho = 0.5) {
  ghreg:::.gh_data(d, q(es1), q(se1), q(es2), q(se2), rlang::enquo(study),
                   rlang::enquo(rho))
}

test_that("inputs are evaluated in the data", {
  x <- prep(study = study, rho = r)
  expect_equal(x$sdata$K, 4)
  expect_equal(x$sdata$J, 3)
  expect_equal(x$sdata$g, c(1, 1, 2, 3))
  expect_equal(x$sdata$has_study, 1L)
  expect_equal(x$sdata$c12, d$r * .1 * .12)
  expect_equal(prep(study = "study", rho = "r")$sdata, x$sdata)
})

test_that("rho is recycled from a single value", {
  expect_equal(prep(rho = 0.3)$rho, rep(0.3, 4))
})

test_that("one pair per study gives the two-level model", {
  expect_equal(prep()$sdata$has_study, 0L)
  expect_message(x <- prep(study = es_id <- 1:4), "two-level")
  expect_equal(x$sdata$has_study, 0L)
})

test_that("bad inputs are caught before sampling", {
  expect_error(prep(rho = 1), "\\(-1, 1\\)")
  expect_error(prep(rho = c(.1, .2)), "one value per pair")
  expect_error(prep(rho = "nope"), "numeric")
  expect_error(prep(study = c(1, 2)), "same length")
  expect_error(ghreg:::.gh_data(transform(d, se1 = -1), q(es1), q(se1), q(es2),
                                q(se2), q(NULL), q(.5)), "positive")
  expect_error(ghreg:::.gh_data(transform(d, es2 = c(NA, .3, 0, .2)), q(es1), q(se1), q(es2),
                                q(se2), q(NULL), q(.5)), "Missing")
  expect_error(gh_reg(d, es1, se1, es2, se2), "`rho`")
  expect_error(gh_reg(d, es1, se1, es2, se2, rho = .5, prior = list()), "gh_prior")
})

test_that("priors are validated", {
  p <- gh_prior(beta = c(.5, .25))
  expect_s3_class(p, "gh_prior")
  expect_equal(p$p_beta, c(.5, .25))
  expect_equal(gh_prior()$sd_scale, .5)
  expect_error(gh_prior(beta = c(0, -1)), "sd > 0")
  expect_error(gh_prior(sd_scale = 0), "positive")
  expect_output(print(p), "normal\\(0.5, 0.25\\)")
})

test_that("gh_backend() respects the option", {
  withr::local_options(ghreg.backend = "rstan")
  expect_equal(gh_backend(), "rstan")
})

test_that("the ESS warning scales with the number of chains", {
  mock <- function(chains, ess) {
    draws <- posterior::subset_draws(posterior::example_draws(), chain = seq_len(chains))
    list(divergences = 0L, draws = draws,
         summary = tibble::tibble(term = c("beta", "es_sd2"), rhat = 1,
                                  ess_bulk = c(1000, ess)))
  }
  # 300 is enough for 2 chains (threshold 200) but not for 4 (threshold 400)
  expect_no_warning(ghreg:::.check_fit(mock(2, 300)))
  expect_warning(ghreg:::.check_fit(mock(4, 300)), "below 400 .* for es_sd2;")
})

test_that("moderators are coded like lm()", {
  dm <- data.frame(pr = c(0, 1, 0, 1), grp = factor(c("a", "b", "c", "a")),
                   n = c(10, 20, 30, 45))
  m <- ghreg:::.gh_mods(~ pr + grp, FALSE, dm, 4)
  expect_equal(colnames(m$xm), c("pr", "grpb", "grpc"))
  expect_equal(ncol(m$xi), 0)
  expect_null(m$info$interact)
  m <- ghreg:::.gh_mods(~ pr + grp, TRUE, dm, 4)
  expect_identical(m$xi, m$xm)
  m <- ghreg:::.gh_mods(~ pr + log(n), ~ log(n), dm, 4)
  expect_equal(colnames(m$xi), "log(n)")
  expect_equal(unname(m$xi[, 1]), log(dm$n))
  # raw values for gh_slopes(), not the transformed ones
  expect_named(m$info$interact$grid, "n")
  # without moderators, empty design matrices
  m <- ghreg:::.gh_mods(NULL, FALSE, dm, 4)
  expect_equal(dim(m$xm), c(4, 0))
  expect_null(m$info)
})

test_that("bad moderators are caught before sampling", {
  dm <- data.frame(pr = c(0, 1, 1, 0), pr2 = c(0, 2, 2, 0), k = 1, s = c(1, 2, 3, NA),
                   w = c(3, 1, 4, 1))
  mods <- function(...) ghreg:::.gh_mods(..., data = dm, K = 4)
  expect_error(mods(NULL, TRUE), "needs moderators")
  expect_error(mods("pr", FALSE), "one-sided formula")
  expect_error(mods(y ~ pr, FALSE), "one-sided formula")
  expect_error(mods(~ 1, FALSE), "no moderators")
  expect_error(mods(~ pr - 1, FALSE), "intercept")
  expect_error(mods(~ pr, "pr"), "TRUE, FALSE, or a one-sided formula")
  expect_error(mods(~ pr, ~ w), "must also be in `mods`")
  expect_error(mods(~ pr + pr2, FALSE), "collinear")
  expect_error(mods(~ k, FALSE), "collinear")
  expect_error(mods(~ s, FALSE), "Missing")
  v <- 1:3
  expect_error(ghreg:::.gh_mods(~ v, FALSE, NULL, 4), "one value per pair")
  expect_error(gh_reg(d, es1, se1, es2, se2, rho = .5, interact = TRUE), "needs moderators")
})

test_that("moderators can come from the calling environment", {
  f <- function() {
    v <- c(1, 0, 0, 1)
    ghreg:::.gh_mods(~ v, TRUE, NULL, 4)
  }
  m <- f()
  expect_equal(unname(m$xm[, "v"]), c(1, 0, 0, 1))
  expect_equal(m$info$interact$grid$v, c(1, 0))
})

test_that("the moderator prior is validated", {
  expect_equal(gh_prior()$p_mods, c(0, 1))
  expect_equal(gh_prior(mods = c(0, 0.5))$p_mods, c(0, 0.5))
  expect_error(gh_prior(mods = 1), "c\\(mean, sd\\)")
  expect_output(print(gh_prior()), "moderator coefficients ~ normal\\(0, 1\\)")
})
