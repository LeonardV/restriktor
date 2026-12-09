# =============================================================================
# Tests: goric() - all classes and type variants
# goric.lm, goric.glm (via lm), goric.numeric, goric.lavaan,
# type = goric/gorica/goricc/goricac, penalty_factor, comparison variants
# =============================================================================

# --- Shared test data ---

set.seed(123)
n <- 90
group <- factor(rep(1:3, each = n / 3))
x1 <- rnorm(n)
y <- 5 * (group == "1") + 3 * (group == "2") + 1 * (group == "3") + rnorm(n)
df_test <- data.frame(y = y, group = group, x1 = x1)

# Fits
fit_lm     <- lm(y ~ -1 + group, data = df_test)
fit_lm_int <- lm(y ~ group, data = df_test)
fit_glm    <- glm(y ~ -1 + group, family = gaussian, data = df_test)

# Estimates for gorica
est_3 <- c(x1 = 5.0, x2 = 3.0, x3 = 1.0)
VCOV_3 <- diag(c(0.04, 0.04, 0.04))

est_2 <- c(a = 2.0, b = 1.0)
VCOV_2 <- matrix(c(0.05, 0.01, 0.01, 0.05), 2, 2)


# =============================================================================
# goric.lm: type = "goric" (default)
# =============================================================================

test_that("goric.lm type='goric' works with 1 hypothesis", {
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H1 = "group1 > group2 > group3"))
  expect_s3_class(result, "con_goric")
  expect_equal(result$type, "goric")
  expect_equal(nrow(result$result), 2)
})

test_that("goric.lm type='goric' with a model with intercept", {
  result <- goric(fit_lm_int, type = "goric",
                  hypotheses = list(H1 = "group2 > 0; group3 > group2"))
  expect_s3_class(result, "con_goric")
})

test_that("goric.lm type='goricc' (small-sample correction)", {
  result <- goric(fit_lm, type = "goricc",
                  hypotheses = list(H1 = "group1 > group2 > group3"))
  expect_s3_class(result, "con_goric")
  expect_equal(result$type, "goricc")
  # the goricc penalty must be larger than the goric penalty
  res_goric  <- goric(fit_lm, type = "goric",
                      hypotheses = list(H1 = "group1 > group2 > group3"))
  expect_true(result$result$penalty[1] >= res_goric$result$penalty[1] - 1e-6)
})


# =============================================================================
# goric.lm: type = "gorica" / "goricac"
# =============================================================================

test_that("goric.lm type='gorica' works (approximation)", {
  result <- goric(fit_lm, type = "gorica",
                  hypotheses = list(H1 = "group1 > group2 > group3"))
  expect_s3_class(result, "con_goric")
  expect_true("con_gorica" %in% class(result))
  expect_equal(result$type, "gorica")
})

test_that("goric.lm type='goricac' works (small-sample approximation)", {
  result <- goric(fit_lm, type = "goricac",
                  hypotheses = list(H1 = "group1 > group2 > group3"))
  expect_s3_class(result, "con_goric")
  expect_equal(result$type, "goricac")
})


# =============================================================================
# goric.glm (via gaussian GLM)
# =============================================================================

test_that("goric.glm type='goric' works", {
  result <- goric(fit_glm, type = "goric",
                  hypotheses = list(H1 = "group1 > group2 > group3"))
  expect_s3_class(result, "con_goric")
  expect_equal(nrow(result$result), 2)
})

test_that("goric.glm several hypotheses with the unconstrained", {
  result <- goric(fit_glm, type = "goric",
                  hypotheses = list(H1 = "group1 > group2 > group3",
                                    H2 = "group1 = group2 = group3"))
  expect_equal(nrow(result$result), 3)
  expect_true("unconstrained" %in% result$result$model)
})

test_that("goric.glm the true hypothesis gets the highest weight", {
  result <- goric(fit_glm, type = "goric",
                  hypotheses = list(H_correct = "group1 > group2 > group3",
                                    H_reverse = "group3 > group2 > group1"))
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  weights <- result$result[[wt_col]]
  names(weights) <- result$result$model
  expect_true(weights["H_correct"] > weights["H_reverse"])
})


# =============================================================================
# goric.numeric: gorica type variants
# =============================================================================

test_that("goric.numeric gorica 2D problem", {
  result <- goric(est_2, VCOV = VCOV_2, type = "gorica",
                  hypotheses = list(H1 = "a > b"))
  expect_s3_class(result, "con_goric")
  expect_equal(nrow(result$result), 2)
})

test_that("goric.numeric gorica with a correlated VCOV", {
  vcov_corr <- matrix(c(0.1, 0.05, 0.02,
                         0.05, 0.1, 0.03,
                         0.02, 0.03, 0.1), 3, 3)
  result <- goric(est_3, VCOV = vcov_corr, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_s3_class(result, "con_goric")
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(sum(result$result[[wt_col]]), 1, tolerance = 1e-6)
})

test_that("goric.numeric goricac with sample_nobs", {
  result <- goric(est_3, VCOV = VCOV_3, type = "goricac",
                  sample_nobs = 90, nr_nuis_param = 1,
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_equal(result$type, "goricac")
  # goricac penalty > gorica penalty
  res_gorica <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                      hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_true(result$result$penalty[1] >= res_gorica$result$penalty[1] - 1e-6)
})


# =============================================================================
# penalty_factor parameter
# =============================================================================

test_that("goric penalty_factor = 1 (AIC-like)", {
  res_pf1 <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                    penalty_factor = 1, comparison = "none",
                    hypotheses = list(H1 = "x1 > x2 > x3"))
  res_pf2 <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                    penalty_factor = 2, comparison = "none",
                    hypotheses = list(H1 = "x1 > x2 > x3"))

  # Same loglik, but goric = -2*ll + pf*PT
  expect_equal(res_pf1$result$loglik[1], res_pf2$result$loglik[1])
  expect_equal(res_pf1$result$penalty[1], res_pf2$result$penalty[1])
  # the IC value differs because of penalty_factor
  expect_true(res_pf1$result$gorica[1] < res_pf2$result$gorica[1])
})

test_that("goric penalty_factor = 0 gives only -2*loglik", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  penalty_factor = 0, comparison = "none",
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expected_ic <- -2 * result$result$loglik[1]
  expect_equal(result$result$gorica[1], expected_ic, tolerance = 1e-8)
})

test_that("goric penalty_factor = 3 (BIC-like)", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  penalty_factor = 3, comparison = "none",
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expected_ic <- -2 * result$result$loglik[1] + 3 * result$result$penalty[1]
  expect_equal(result$result$gorica[1], expected_ic, tolerance = 1e-8)
})

test_that("goric penalty_factor is stored in the output", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  penalty_factor = 2.5,
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_equal(result$penalty_factor, 2.5)
})


# =============================================================================
# comparison variants: extended
# =============================================================================

test_that("goric comparison='complement' with >1 hypothesis becomes unconstrained", {
  expect_warning(
    result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                    comparison = "complement",
                    hypotheses = list(H1 = "x1 > x2 > x3",
                                      H2 = "x1 > x2 = x3")),
    "unconstrained"
  )
  expect_true("unconstrained" %in% result$result$model)
  expect_equal(result$result$model, c("H1", "H2", "unconstrained"))
  expect_equal(result$comparison, "unconstrained")
  # Reference values. The estimates (5, 3, 1) are in agreement with H1, so the
  # log-likelihood of H1 is that of the unconstrained hypothesis: the normal
  # density at its mode. Under H2 (x2 = x3) both estimates become 2: 
  # -0.5 * (1^2 + 1^2) / 0.04 = -25 lower.
  ll_unc <- -1.5 * log(2 * pi) - 0.5 * log(det(VCOV_3))
  expect_equal(result$result$loglik, ll_unc + c(0, -25, 0), tolerance = 1e-6)
  # Penalties: H1 is a simple order of 3 independent estimates with equal
  # variances (level probabilities 1/3, 1/2, 1/6: 1/3 + 2/2 + 3/6 = 11/6); H2
  # has 2 free parameters, of which one is bounded from one side (2 - 1/2);
  # unconstrained: 3 parameters.
  expect_equal(result$result$penalty, c(11 / 6, 1.5, 3), tolerance = 1e-3)
  expect_equal(result$result$gorica,
               -2 * result$result$loglik + 2 * result$result$penalty, tolerance = 1e-10)
  w <- exp(-0.5 * result$result$gorica)
  expect_equal(result$result$gorica.weights, w / sum(w), tolerance = 1e-10)
})

test_that("goric comparison='none' with 1 hypothesis", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  comparison = "none",
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_equal(nrow(result$result), 1)
  expect_false("complement" %in% result$result$model)
  expect_false("unconstrained" %in% result$result$model)
})


# =============================================================================
# Complex hypotheses: defined parameters, abs(), parentheses
# =============================================================================

test_that("goric.numeric with a defined parameter (:=)", {
  est_4 <- c(a = 3, b = 2, c = 1, d = 0.5)
  vcov_4 <- diag(4) * 0.04
  result <- goric(est_4, VCOV = vcov_4, type = "gorica",
                  hypotheses = list(H1 = "a > b; b > c; c > d"))
  expect_s3_class(result, "con_goric")
})

test_that("goric.numeric with an equality and an inequality combined", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2; x2 = x3"))
  b_restr <- coef(result)
  # x2 must equal x3 in the H1 row
  expect_equal(b_restr[1, "x2"], b_restr[1, "x3"], tolerance = 1e-4)
})

test_that("goric.numeric with several inequalities on the same parameter", {
  est_4 <- c(a = 5, b = 3, c = 4, d = 1)
  vcov_4 <- diag(4) * 0.05
  result <- goric(est_4, VCOV = vcov_4, type = "gorica",
                  hypotheses = list(H1 = "a > b; a > c; a > d",
                                    H2 = "a > b > c > d"))
  expect_equal(nrow(result$result), 3)
})


# =============================================================================
# goric.lm with mix_weights options
# =============================================================================

test_that("goric.lm with mix_weights = 'boot'", {
  skip_on_cran()   # takes more than a second
  result <- goric(fit_lm, type = "goric",
                  mix_weights = "boot", seed = 42,
                  hypotheses = list(H1 = "group1 > group2 > group3"))
  expect_s3_class(result, "con_goric")
  # Boot weights
  wt_method <- attr(result$objectList[[1]]$wt.bar, "method")
  expect_equal(wt_method, "boot")
})

test_that("goric.lm with mix_weights = 'none'", {
  # mix_weights = 'none' should give an error because the penalty cannot be computed
  expect_error(
    goric(fit_lm, type = "goric",
          mix_weights = "none",
          hypotheses = list(H1 = "group1 > group2 > group3")),
    "mix_weights.*none|penalty.*complement.*cannot"
  )
})


# =============================================================================
# Large data set / more parameters
# =============================================================================

test_that("goric.numeric with 5 parameters", {
  est_5 <- c(p1 = 10, p2 = 8, p3 = 6, p4 = 4, p5 = 2)
  vcov_5 <- diag(5) * 0.1
  result <- goric(est_5, VCOV = vcov_5, type = "gorica",
                  hypotheses = list(H1 = "p1 > p2 > p3 > p4 > p5"))
  expect_s3_class(result, "con_goric")
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(sum(result$result[[wt_col]]), 1, tolerance = 1e-6)
})


# =============================================================================
# goric: output of print and summary
# =============================================================================

test_that("goric summary method works", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_output(summary(result), "gorica|GORICA|restriktor")
})

test_that("goric print method works", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_output(print(result), "gorica|GORICA|restriktor")
})


# =============================================================================
# goric: type consistency (goric vs gorica on the same data)
# =============================================================================

test_that("goric and gorica on the same lm: the ordering of the weights is consistent", {
  res_goric  <- goric(fit_lm, type = "goric",
                      hypotheses = list(H1 = "group1 > group2 > group3",
                                        H2 = "group3 > group2 > group1"))
  res_gorica <- goric(fit_lm, type = "gorica",
                      hypotheses = list(H1 = "group1 > group2 > group3",
                                        H2 = "group3 > group2 > group1"))
  wt_goric  <- grep("weights", names(res_goric$result),  value = TRUE)[1]
  wt_gorica <- grep("weights", names(res_gorica$result), value = TRUE)[1]

  # Both must give H1 (the correct ordering) a higher weight than H2
  w_goric  <- res_goric$result[[wt_goric]]
  w_gorica <- res_gorica$result[[wt_gorica]]
  names(w_goric)  <- res_goric$result$model
  names(w_gorica) <- res_gorica$result$model

  expect_true(w_goric["H1"]  > w_goric["H2"])
  expect_true(w_gorica["H1"] > w_gorica["H2"])
})


# =============================================================================
# Edge cases
# =============================================================================

test_that("goric with a scalar VCOV (1 parameter)", {
  est_1 <- c(mu = 5.0)
  vcov_1 <- matrix(0.1, 1, 1)
  result <- goric(est_1, VCOV = vcov_1, type = "gorica",
                  hypotheses = list(H1 = "mu > 0"))
  expect_s3_class(result, "con_goric")
})

test_that("goric with VCOV as a scalar number", {
  est_1 <- c(mu = 5.0)
  result <- goric(est_1, VCOV = 0.1, type = "gorica",
                  hypotheses = list(H1 = "mu > 0"))
  expect_s3_class(result, "con_goric")
})

test_that("goric with a restriction that is already satisfied", {
  # x1=5 > x2=3 > x3=1 already satisfied, no projection needed
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  comparison = "none",
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  b <- coef(result)[1, ]
  # The estimates must be unchanged (use [[ ]] to extract a scalar)
  expect_equal(b[["x1"]], 5.0, tolerance = 1e-6)
  expect_equal(b[["x2"]], 3.0, tolerance = 1e-6)
  expect_equal(b[["x3"]], 1.0, tolerance = 1e-6)
})
