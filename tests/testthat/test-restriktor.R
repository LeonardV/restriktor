# =============================================================================
# Tests: restriktor() / conLM / conGLM / conRLM / conMLM
# =============================================================================

# --- Shared test data ---

set.seed(42)
n <- 60
group <- factor(rep(1:3, each = n / 3))
x1 <- rnorm(n)
x2 <- rnorm(n)
y <- 2 + 1.5 * (group == "2") + 3 * (group == "3") + 0.5 * x1 + rnorm(n)

df_test <- data.frame(y = y, group = group, x1 = x1, x2 = x2)

# --- lm fits ---
fit_lm   <- lm(y ~ -1 + group, data = df_test)
fit_lm2  <- lm(y ~ x1 + x2, data = df_test)

# --- glm fit (Poisson) ---
y_count <- rpois(n, lambda = exp(0.5 + 0.3 * x1))
fit_glm <- glm(y_count ~ x1 + x2, family = poisson, data = df_test)

# --- rlm fit ---
fit_rlm <- MASS::rlm(y ~ -1 + group, data = df_test, method = "MM")

# --- mlm fit ---
y2 <- 1 + 0.8 * (group == "2") + 2 * (group == "3") + rnorm(n)
Y_mat <- cbind(y, y2)
fit_mlm <- lm(Y_mat ~ -1 + group, data = df_test)


# =============================================================================
# conLM.lm: basic behaviour
# =============================================================================

test_that("conLM.lm: string restriction gives a restriktor object", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3")
  expect_s3_class(result, "restriktor")
  expect_true("conLM" %in% class(result))
})

test_that("conLM.lm: restricted estimates satisfy the inequalities", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3")
  b <- coef(result)
  expect_true(b["group1"] <= b["group2"] + 1e-6)
  expect_true(b["group2"] <= b["group3"] + 1e-6)
})

test_that("conLM.lm: equality restriction is satisfied", {
  result <- restriktor(fit_lm, constraints = "group1 = group2")
  b <- coef(result)
  expect_equal(unname(b["group1"]), unname(b["group2"]), tolerance = 1e-5)
})

test_that("conLM.lm: matrix restrictions work", {
  Amat <- rbind(c(-1, 1, 0), c(0, -1, 1))
  result <- restriktor(fit_lm, constraints = Amat)
  b <- coef(result)
  expect_true(b["group1"] <= b["group2"] + 1e-6)
  expect_true(b["group2"] <= b["group3"] + 1e-6)
})

test_that("conLM.lm: matrix restriction with rhs and neq", {
  Amat <- rbind(c(1, -1, 0), c(0, 1, -1))
  result <- restriktor(fit_lm, constraints = Amat, rhs = c(0, 0), neq = 1)
  b <- coef(result)
  # The first restriction is an equality: group1 = group2
  expect_equal(unname(b["group1"]), unname(b["group2"]), tolerance = 1e-4)
})


# =============================================================================
# conLM.lm: output structure
# =============================================================================

test_that("conLM.lm: output contains all expected elements", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3")

  expect_true(!is.null(result$b.restr))
  expect_true(!is.null(result$b.unrestr))
  expect_true(!is.null(result$constraints))
  expect_true(!is.null(result$neq))
  expect_true(!is.null(result$rhs))
  expect_true(!is.null(result$wt.bar))
  expect_true(!is.null(result$model.org))
  expect_true(!is.null(result$residuals))
  expect_true(!is.null(result$fitted))
})

test_that("conLM.lm: wt.bar weights sum to 1", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3")
  expect_equal(sum(result$wt.bar), 1, tolerance = 1e-4)
})

test_that("conLM.lm: logLik method works", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3")
  ll <- logLik(result)
  expect_true(is.numeric(ll))
  expect_true(is.finite(ll))
})

test_that("conLM.lm: coef method gives a named vector", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3")
  b <- coef(result)
  expect_true(is.numeric(b))
  expect_true(!is.null(names(b)))
  expect_equal(length(b), length(coef(fit_lm)))
})

test_that("conLM.lm: model.matrix method works", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3")
  mm <- model.matrix(result)
  expect_true(is.matrix(mm))
  expect_equal(nrow(mm), nrow(model.matrix(fit_lm)))
})


# =============================================================================
# conLM.lm: summary
# =============================================================================

test_that("conLM.lm: summary gives the expected object", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3")
  s <- summary(result)
  expect_true(!is.null(s$coefficients))
  expect_true(is.matrix(s$coefficients))
  expect_equal(nrow(s$coefficients), length(coef(fit_lm)))
  # the group means are in the order of the restriction, so the restriction is
  # not active: the coefficient table is that of the lm
  expect_true(all(diff(coef(fit_lm)) > 0))
  expect_equal(s$coefficients, summary(fit_lm)$coefficients, tolerance = 1e-8)
})

test_that("conLM.lm: summary with goric = 'none' works", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3")
  s <- summary(result, goric = "none")
  expect_true(!is.null(s$coefficients))
  # no information criterion is computed, the rest of the summary is unchanged
  expect_null(s$goric)
  s_default <- summary(result)
  expect_equal(s$coefficients, s_default$coefficients)
  # the default is the GORIC = -2 * loglik + 2 * penalty. The restriction is
  # not active, so the log-likelihood is that of the lm. The penalty is 1 (the
  # residual variance) + the expected number of distinct group means under a
  # simple order of 3 groups of equal size, with the level probabilities
  # 1/3, 1/2 and 1/6 for 1, 2 and 3 levels: 1/3 + 2/2 + 3/6 = 11/6.
  expect_equal(attr(s_default$goric, "penalty"), 1 + 11 / 6, tolerance = 1e-6)
  expect_equal(as.numeric(s_default$goric),
               -2 * as.numeric(logLik(fit_lm)) + 2 * (1 + 11 / 6), tolerance = 1e-6)
})


# =============================================================================
# conLM.lm: se options
# =============================================================================

test_that("conLM.lm: se = 'none' gives no standard errors", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3",
                       se = "none")
  s <- summary(result)
  # With se = none: no standard errors
  expect_true(is.null(s$coefficients) || ncol(s$coefficients) <= 1 ||
              all(is.na(s$coefficients[, "Std. Error"])) ||
              !("Std. Error" %in% colnames(s$coefficients)))
})

test_that("conLM.lm: se = 'standard' gives standard errors", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3",
                       se = "standard")
  s <- summary(result)
  expect_true("Std. Error" %in% colnames(s$coefficients))
  expect_true(all(s$coefficients[, "Std. Error"] >= 0))
})

test_that("conLM.lm: HC standard errors work", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3",
                       se = "HC0")
  s <- summary(result)
  expect_true("Std. Error" %in% colnames(s$coefficients))
})


# =============================================================================
# conLM.lm: mix_weights options
# =============================================================================

test_that("conLM.lm: mix_weights = 'pmvnorm' works", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3",
                       mix_weights = "pmvnorm")
  expect_equal(attr(result$wt.bar, "method"), "pmvnorm")
})

test_that("conLM.lm: mix_weights = 'boot' works", {
  skip_on_cran()   # takes more than a second
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3",
                       mix_weights = "boot", seed = 42)
  expect_equal(attr(result$wt.bar, "method"), "boot")
})

test_that("conLM.lm: mix_weights = 'none' skips the weights", {
  result <- restriktor(fit_lm, constraints = "group1 < group2 < group3",
                       mix_weights = "none")
  # With 'none': wt.bar is NA or NULL
  expect_true(is.null(result$wt.bar) || all(is.na(result$wt.bar)))
})


# =============================================================================
# conLM.lm: regression model (with predictors, not only group means)
# =============================================================================

test_that("conLM.lm: restrictions on regression coefficients", {
  result <- restriktor(fit_lm2, constraints = "x1 > 0; x2 > 0")
  b <- coef(result)
  expect_true(b["x1"] >= -1e-6)
  expect_true(b["x2"] >= -1e-6)
})

test_that("conLM.lm: equality on regression coefficients", {
  result <- restriktor(fit_lm2, constraints = "x1 = x2")
  b <- coef(result)
  expect_equal(unname(b["x1"]), unname(b["x2"]), tolerance = 1e-6)
})


# =============================================================================
# conGLM.glm
# =============================================================================

test_that("conGLM.glm: Poisson with inequality restrictions", {
  result <- restriktor(fit_glm, constraints = "x1 > 0")
  expect_s3_class(result, "restriktor")
  expect_true("conGLM" %in% class(result))
  b <- coef(result)
  expect_true(b["x1"] >= -1e-6)
})

test_that("conGLM.glm: equality restriction", {
  result <- restriktor(fit_glm, constraints = "x1 = x2")
  b <- coef(result)
  expect_equal(unname(b["x1"]), unname(b["x2"]), tolerance = 1e-4)
})

test_that("conGLM.glm: output has class restriktor", {
  result <- restriktor(fit_glm, constraints = "x1 > 0")
  expect_true(inherits(result, "restriktor"))
  expect_true(!is.null(result$b.restr))
  expect_true(!is.null(result$wt.bar))
})

test_that("conGLM.glm: summary works", {
  result <- restriktor(fit_glm, constraints = "x1 > 0")
  s <- summary(result)
  expect_true(!is.null(s$coefficients))
})


# =============================================================================
# conRLM.rlm
# =============================================================================

test_that("conRLM.rlm: robust lm with inequality restrictions", {
  result <- restriktor(fit_rlm, constraints = "group1 < group2 < group3")
  expect_s3_class(result, "restriktor")
  expect_true("conRLM" %in% class(result))
  b <- coef(result)
  expect_true(b["group1"] <= b["group2"] + 1e-6)
  expect_true(b["group2"] <= b["group3"] + 1e-6)
})

test_that("conRLM.rlm: equality restriction", {
  result <- restriktor(fit_rlm, constraints = "group1 = group2")
  b <- coef(result)
  expect_equal(unname(b["group1"]), unname(b["group2"]), tolerance = 1e-4)
})

test_that("conRLM.rlm: output contains the expected elements", {
  result <- restriktor(fit_rlm, constraints = "group1 < group2 < group3")
  expect_true(!is.null(result$b.restr))
  expect_true(!is.null(result$b.unrestr))
  expect_true(!is.null(result$constraints))
  expect_true(!is.null(result$wt.bar))
})



# =============================================================================
# conMLM.mlm
# =============================================================================
# Order of the coefficients vec(B): first the 3 coefficients of y, then those of y2.

test_that("conMLM.mlm: matrix restriction gives a restriktor object and satisfies the restrictions", {
  # violated restriction: group1 (y) >= group3 (y)
  Amat <- rbind(c(1, 0, -1, 0, 0, 0))
  result <- restriktor(fit_mlm, constraints = Amat, mix_weights = "none")
  expect_s3_class(result, "restriktor")
  expect_true("conMLM" %in% class(result))
  b <- result$b.restr
  expect_true(b["group1", "y"] >= b["group3", "y"] - 1e-6)
})

test_that("conMLM.mlm: equality restriction is satisfied", {
  Amat <- rbind(c(1, -1, 0, 0, 0, 0))
  result <- restriktor(fit_mlm, constraints = Amat, neq = 1, mix_weights = "none")
  b <- result$b.restr
  expect_equal(unname(b["group1", "y"]), unname(b["group2", "y"]), tolerance = 1e-5)
})

test_that("conMLM.mlm: R2.reduced agrees with a manual computation per response", {
  Amat <- rbind(c(1, 0, -1, 0, 0, 0))
  result <- restriktor(fit_mlm, constraints = Amat, mix_weights = "none")
  fitted <- result$fitted
  resid  <- result$residuals
  # fit_mlm has no intercept, so mss = colSums(fitted^2)
  mss <- colSums(fitted^2)
  rss <- colSums(resid^2)
  expect_equal(unname(result$R2.reduced), unname(mss / (mss + rss)), tolerance = 1e-8)
})

test_that("conMLM.mlm: R2.reduced is correct for a model with intercept and responses on different scales", {
  # regression test for the recycling bug in the centred sum of squares
  y2_scaled <- 100 + df_test$y + rnorm(n)
  fit_mlm_int <- lm(cbind(y, y2_scaled) ~ x1, data = cbind(df_test, y2_scaled = y2_scaled))
  # violated restriction on the slope of y: b_x1 (y) >= 1
  Amat <- rbind(c(0, 1, 0, 0))
  result <- restriktor(fit_mlm_int, constraints = Amat, rhs = 1, mix_weights = "none")
  fitted <- result$fitted
  resid  <- result$residuals
  mss <- colSums(sweep(fitted, 2, colMeans(fitted))^2)
  rss <- colSums(resid^2)
  expect_equal(unname(result$R2.reduced), unname(mss / (mss + rss)), tolerance = 1e-8)
  expect_true(all(result$R2.reduced < 1))
})

test_that("conMLM.mlm: loglik does not increase due to restrictions", {
  Amat <- rbind(c(1, 0, -1, 0, 0, 0))
  result <- restriktor(fit_mlm, constraints = Amat, mix_weights = "none")
  ll.unrestr <- restriktor(fit_mlm, mix_weights = "none")$loglik
  expect_true(result$loglik <= ll.unrestr + 1e-8)
})

test_that("conMLM.mlm: se = 'standard' without restrictions reproduces vcov(mlm)", {
  result <- restriktor(fit_mlm, se = "standard", mix_weights = "none")
  s <- summary(result)
  se.restr <- s$coefficients[, "Std. Error"]
  se.vcov  <- sqrt(diag(vcov(fit_mlm)))
  expect_equal(unname(se.restr), unname(se.vcov), tolerance = 1e-6)
})

test_that("conMLM.mlm: se = 'standard' with an active restriction gives a usable summary", {
  Amat <- rbind(c(1, 0, -1, 0, 0, 0))
  result <- restriktor(fit_mlm, constraints = Amat, se = "standard",
                       mix_weights = "none")
  s <- summary(result)
  coefs <- s$coefficients
  expect_equal(nrow(coefs), length(coef(fit_mlm)))
  expect_true(all(c("Estimate", "Std. Error", "t value", "Pr(>|t|)")
                  %in% colnames(coefs)))
  expect_true(all(is.finite(coefs[, "Std. Error"])))
})

test_that("conMLM.mlm: summary with se = 'none' keeps the coefficient matrix", {
  Amat <- rbind(c(1, 0, -1, 0, 0, 0))
  result <- restriktor(fit_mlm, constraints = Amat, mix_weights = "none")
  s <- summary(result)
  expect_equal(ncol(s$coefficients), ncol(coef(fit_mlm)))
})

test_that("conMLM.mlm: error for an unsupported se method", {
  expect_error(
    restriktor(fit_mlm, constraints = rbind(c(1, 0, -1, 0, 0, 0)),
               se = "boot.standard"),
    "not \\(yet\\) available"
  )
})

test_that("conMLM.mlm: error for a weighted mlm fit", {
  w <- runif(n, 0.5, 1.5)
  fit_mlm_w <- lm(Y_mat ~ -1 + group, data = df_test, weights = w)
  expect_error(
    restriktor(fit_mlm_w, constraints = rbind(c(1, 0, -1, 0, 0, 0))),
    "weighted mlm"
  )
})


# =============================================================================
# Error handling
# =============================================================================

test_that("conLM error for a wrong object class", {
  expect_error(conLM.lm(list()), "class lm")
})

test_that("conGLM error for a wrong object class", {
  expect_error(conGLM.glm(fit_lm), "class glm")
})

test_that("conRLM error for a wrong object class", {
  expect_error(conRLM.rlm(fit_lm), "class rlm")
})

test_that("conMLM error for a wrong object class", {
  expect_error(conMLM.mlm(fit_lm), "class mlm")
})

test_that("restriktor error for an invalid se method", {
  expect_error(
    restriktor(fit_lm, constraints = "group1 < group2", se = "nonexistent"),
    "unknown"
  )
})

test_that("restriktor error for invalid mix_weights", {
  expect_error(
    restriktor(fit_lm, constraints = "group1 < group2", mix_weights = "xyz"),
    "unknown"
  )
})
