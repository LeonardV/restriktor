# =============================================================================
# Tests: conTest(), conTestF, conTestLRT, conTestScore, conTest_ceq
#
# Speed optimisation:
#   - restriktor() with mix_weights = "pmvnorm" such that wt.bar is computed once and
#     cached in the object. All conTest() calls reuse it.
#   - At most 1 conTest summary call per (object, test) combination.
#   - All assertions on cached results.
# =============================================================================

# --- Shared test data ---
set.seed(42)
n <- 60
group <- factor(rep(1:3, each = n / 3))
x1 <- rnorm(n)
y <- 2 + 1.5 * (group == "2") + 3 * (group == "3") + rnorm(n)
df_test <- data.frame(y = y, group = group, x1 = x1)

fit_lm  <- lm(y ~ -1 + group, data = df_test)
fit_glm <- glm(y ~ -1 + group, family = gaussian, data = df_test)
fit_rlm <- MASS::rlm(y ~ -1 + group, data = df_test, method = "MM")

# mix_weights = "pmvnorm" computes wt.bar once and caches it in the object.
# All following conTest() calls reuse the cached weights.
con_lm  <- restriktor(fit_lm,  constraints = "group1 < group2 < group3")
con_glm <- restriktor(fit_glm, constraints = "group1 < group2 < group3")
con_rlm <- restriktor(fit_rlm, constraints = "group1 < group2 < group3")
con_lm_ceq <- restriktor(fit_lm, constraints = "group1 = group2; group2 = group3")


# =============================================================================
# conTest on conLM: F test (1 summary call, all types)
# =============================================================================

ct_lm_F <- conTest(con_lm, type = "summary", test = "F")

test_that("conTest conLM F test: summary, type A, B, global", {
  expect_s3_class(ct_lm_F, "conTest")
  # Type A
  expect_true(ct_lm_F$A$Ts >= -1e-10)
  expect_true(ct_lm_F$A$pvalue >= 0 & ct_lm_F$A$pvalue <= 1)
  # Type B
  expect_true(ct_lm_F$B$pvalue >= 0 & ct_lm_F$B$pvalue <= 1)
  # Global
  expect_true(ct_lm_F$global$pvalue >= 0 & ct_lm_F$global$pvalue <= 1)
})


# =============================================================================
# conTest on conLM: LRT (1 summary call)
# =============================================================================

ct_lm_LRT <- conTest(con_lm, type = "summary", test = "LRT")

test_that("conTest conLM LRT: type A, B, global", {
  expect_true(ct_lm_LRT$A$Ts >= -1e-10)
  expect_true(ct_lm_LRT$A$pvalue >= 0 & ct_lm_LRT$A$pvalue <= 1)
  expect_true(ct_lm_LRT$B$pvalue >= 0 & ct_lm_LRT$B$pvalue <= 1)
  expect_true(!is.null(ct_lm_LRT$global$pvalue))
})


# =============================================================================
# conTest on conLM: score test (1 call)
# =============================================================================

ct_lm_score <- conTest(con_lm, type = "A", test = "score")

test_that("conTest conLM Score: type A", {
  expect_true(ct_lm_score$Ts >= -1e-10)
  expect_true(ct_lm_score$pvalue >= 0 & ct_lm_score$pvalue <= 1)
})


# =============================================================================
# conTest on conGLM (1 summary call)
# =============================================================================

ct_glm_F <- conTest(con_glm, type = "summary", test = "F")

test_that("conTest conGLM F test: summary", {
  expect_s3_class(ct_glm_F, "conTest")
  expect_true(ct_glm_F$A$pvalue >= 0 & ct_glm_F$A$pvalue <= 1)
})


# =============================================================================
# conTest on conRLM (1 summary call)
# =============================================================================

ct_rlm_F <- conTest(con_rlm, type = "summary", test = "F")

test_that("conTest conRLM F test", {
  expect_true(ct_rlm_F$A$pvalue >= 0 & ct_rlm_F$A$pvalue <= 1)
})


# =============================================================================
# conTest_ceq: equality restrictions
# =============================================================================

test_that("conTest_ceq conLM gives a test result", {
  result <- conTest_ceq(con_lm_ceq)
  expect_true(!is.null(result))
})


# =============================================================================
# iht() alias (reuses the cached weights)
# =============================================================================

test_that("iht() is an alias of conTest()", {
  r2 <- iht(con_lm, type = "A", test = "F")
  expect_equal(ct_lm_F$A$Ts, r2$Ts, tolerance = 1e-10)
  expect_equal(ct_lm_F$A$pvalue, r2$pvalue, tolerance = 1e-10)
})


# =============================================================================
# Mathematical consistency (reuse)
# =============================================================================

test_that("conTest: test statistic non-negative, p-values in [0,1]", {
  expect_true(ct_lm_F$A$Ts >= -1e-10)
  expect_true(ct_lm_LRT$A$Ts >= -1e-10)
  expect_true(ct_lm_score$Ts >= -1e-10)
  expect_true(ct_lm_F$A$pvalue >= 0 & ct_lm_F$A$pvalue <= 1)
  expect_true(ct_lm_F$B$pvalue >= 0 & ct_lm_F$B$pvalue <= 1)
})


# =============================================================================
# Error handling
# =============================================================================

test_that("conTest error for an object without restrictions", {
  expect_error(conTest(fit_lm), "restriktor")
})

test_that("conTest error for an unknown test method", {
  expect_error(conTest(con_lm, type = "A", test = "nonexistent"), "unknown")
})

test_that("conTest error for an invalid type", {
  expect_error(conTest(con_lm, type = "xyz", test = "F"), "type must be one of")
})

test_that("conTest conRLM error for LRT (not available)", {
  expect_error(conTest(con_rlm, type = "A", test = "LRT"), "unknown")
})


test_that("iht p-values with mix_weights = 'boot' agree with 'pmvnorm'", {
  skip_on_cran()   # takes more than a second
  # regression test: the boot engine stores level probabilities for the
  # dimensions 0:p (p + 1 weights), while the F-bar mixture needs the
  # window that corresponds to k = 0 ... q - meq. Before the fix in
  # con_pvalue_Fbar the weights were recycled, yielding wrong p-values.
  set.seed(3)
  n <- 150
  x1 <- rnorm(n); x2 <- rnorm(n); x3 <- rnorm(n)
  y <- 1 + 0.3*x1 + 0.2*x2 + rnorm(n)
  fit <- lm(y ~ x1 + x2 + x3, data = data.frame(y, x1, x2, x3))

  for (constr in c("x1 > 0; x2 > 0; x3 > 0", "x1 == 0.3; x2 > 0; x3 > 0")) {
    r_pmv  <- restriktor(fit, constraints = constr)
    r_boot <- restriktor(fit, constraints = constr, mix_weights = "boot",
                         seed = 7)
    # the simulated level probabilities themselves: the non-zero ones are the
    # exact (pmvnorm) weights, within 4 Monte Carlo standard errors
    w_pmv  <- as.numeric(r_pmv$wt.bar)
    w_boot <- as.numeric(r_boot$wt.bar)
    mc_se  <- attr(r_boot$wt.bar, "mc_se")
    expect_equal(sum(w_boot > 0), length(w_pmv), info = constr)
    expect_true(all(abs(w_boot[w_boot > 0] - w_pmv) < 4 * mc_se[w_boot > 0]), info = constr)
    for (tp in c("A", "B")) {
      t_pmv  <- iht(r_pmv,  type = tp)
      t_boot <- expect_no_warning(iht(r_boot, type = tp))
      p_pmv  <- t_pmv$pvalue
      p_boot <- t_boot$pvalue
      # the statistic does not depend on the weights
      expect_equal(t_boot$Ts, t_pmv$Ts, tolerance = 1e-12)
      # boot weights carry Monte Carlo error; the p-values agree within 1%
      # (relative; the p-value is a sum of tail probabilities times the weights)
      expect_equal(as.numeric(p_boot), as.numeric(p_pmv), tolerance = 1e-2)
    }
  }
})
