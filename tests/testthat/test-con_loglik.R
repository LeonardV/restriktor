# =============================================================================
# Tests: con_loglik_lm and con_loglik_glm — log-likelihood computations
# =============================================================================

# --- Shared test data ---

set.seed(42)
n <- 100
x <- rnorm(n)
y <- 2 + 0.5 * x + rnorm(n, sd = 0.8)
df <- data.frame(y = y, x = x)
fit_lm <- lm(y ~ x, data = df)


# =============================================================================
# con_loglik_lm: linear model
# =============================================================================

test_that("con_loglik_lm: returns a numeric value", {
  ll <- restriktor:::con_loglik_lm(fit_lm)
  expect_true(is.numeric(ll))
  expect_true(is.finite(ll))
})

test_that("con_loglik_lm: loglik is negative", {
  ll <- restriktor:::con_loglik_lm(fit_lm)
  expect_true(ll < 0)
})

test_that("con_loglik_lm: comparable to stats::logLik (ML estimator)", {
  ll_restr  <- restriktor:::con_loglik_lm(fit_lm)
  ll_stats  <- as.numeric(logLik(fit_lm))

  # con_loglik_lm() is the maximized log-likelihood: the residual variance is
  # the ML estimate (divisor n), as in stats::logLik() with REML = FALSE (the
  # default). So the two are equal, not just of the same order of magnitude.
  expect_equal(ll_restr, ll_stats, tolerance = 1e-10)
  # the closed form: -n/2 * (log(2 * pi) + log(RSS / n) + 1)
  rss <- sum(residuals(fit_lm)^2)
  expect_equal(ll_restr, -n / 2 * (log(2 * pi) + log(rss / n) + 1), tolerance = 1e-10)
})

test_that("con_loglik_lm: the better model has a higher loglik", {
  # Good model
  fit_good <- lm(y ~ x, data = df)
  # Poor model (intercept only)
  fit_bad  <- lm(y ~ 1, data = df)

  ll_good <- restriktor:::con_loglik_lm(fit_good)
  ll_bad  <- restriktor:::con_loglik_lm(fit_bad)

  expect_true(ll_good > ll_bad)
})


# =============================================================================
# con_loglik_lm: weighted regression
# =============================================================================

test_that("con_loglik_lm: works with weighted regression", {
  w <- runif(n, 0.5, 2)
  fit_wlm <- lm(y ~ x, data = df, weights = w)

  ll <- restriktor:::con_loglik_lm(fit_wlm)
  expect_true(is.numeric(ll))
  expect_true(is.finite(ll))
})

test_that("con_loglik_lm: zero weights are handled correctly", {
  w <- rep(1, n)
  w[1:5] <- 0  # Five observations with weight 0
  fit_wlm <- lm(y ~ x, data = df, weights = w)

  ll <- restriktor:::con_loglik_lm(fit_wlm)
  expect_true(is.numeric(ll))
  expect_true(is.finite(ll))
})


# =============================================================================
# con_loglik_lm: multivariate lm (mlm)
# =============================================================================

test_that("con_loglik_lm: works with mlm (multivariate response)", {
  y2 <- 1 + 0.3 * x + rnorm(n)
  fit_mlm <- lm(cbind(y, y2) ~ x, data = data.frame(y = y, y2 = y2, x = x))

  ll <- restriktor:::con_loglik_lm(fit_mlm)
  expect_true(is.numeric(ll))
  expect_true(is.finite(ll))
})


# =============================================================================
# con_loglik_glm: generalized linear model
# =============================================================================

test_that("con_loglik_glm: returns a numeric value (Poisson)", {
  y_count <- rpois(n, lambda = exp(0.5 + 0.3 * x))
  fit_glm <- glm(y_count ~ x, family = poisson, data = data.frame(y_count, x))

  ll <- restriktor:::con_loglik_glm(fit_glm)
  expect_true(is.numeric(ll))
  expect_true(is.finite(ll))
})

test_that("con_loglik_glm: returns a numeric value (Gaussian GLM)", {
  fit_glm_g <- glm(y ~ x, family = gaussian, data = df)

  ll <- restriktor:::con_loglik_glm(fit_glm_g)
  expect_true(is.numeric(ll))
  expect_true(is.finite(ll))
})

test_that("con_loglik_glm: comparable to stats::logLik", {
  y_count <- rpois(n, lambda = exp(0.5 + 0.3 * x))
  fit_glm <- glm(y_count ~ x, family = poisson, data = data.frame(y_count, x))

  ll_restr <- restriktor:::con_loglik_glm(fit_glm)
  ll_stats <- as.numeric(logLik(fit_glm))

  # con_loglik_glm() is p - aic / 2, and the AIC of a glm is -2 * logLik + 2 * p
  # (p: the number of estimated parameters), so the two are equal.
  expect_equal(ll_restr, ll_stats, tolerance = 1e-10)
  # the Poisson log-likelihood, computed directly
  expect_equal(ll_restr, sum(dpois(y_count, fitted(fit_glm), log = TRUE)), tolerance = 1e-10)
})

test_that("con_loglik_glm: the better model gives a higher loglik (Poisson)", {
  y_count <- rpois(n, lambda = exp(0.5 + 0.3 * x))
  df_p <- data.frame(y_count = y_count, x = x)
  fit_good <- glm(y_count ~ x, family = poisson, data = df_p)
  fit_bad  <- glm(y_count ~ 1, family = poisson, data = df_p)

  ll_good <- restriktor:::con_loglik_glm(fit_good)
  ll_bad  <- restriktor:::con_loglik_glm(fit_bad)

  expect_true(ll_good >= ll_bad)
})
