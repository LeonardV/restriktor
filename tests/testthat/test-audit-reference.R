# Reference tests of the audit (T-1, T-2, T-3): test statistics and p-values
# against values that are computed independently of restriktor (stats::anova(),
# closed forms, lavaan).
#
# The regression and reference tests that were prepared during the audit
# (F-bar, LRT, anova, type C, score test with weights, conTestD type B, range
# restrictions, boot.model.based, evSyn names, coefficient names with '>', the
# scale invariance of the GORICA, lavaan with fixed.x = FALSE) are in
# test-audit-A.R, -B.R, -D.R and -E.R. This file holds the ones that were not
# covered there, and reference values for the test methods that had no tests at
# all: conTestLRT.conMLM and conTest_ceq() for glm, rlm and mlm objects.

set.seed(11)
n_r <- 60
d_r <- data.frame(g = factor(rep(1:3, each = n_r / 3)), x = rnorm(n_r))
d_r$y1 <- c(0, .5, .3)[d_r$g] + .4 * d_r$x + rnorm(n_r)
d_r$y2 <- c(0, .2, .6)[d_r$g] + rnorm(n_r)
set.seed(5)
d_r$yp <- rpois(n_r, exp(.2 + .3 * d_r$x + c(0, .2, .4)[d_r$g]))
set.seed(6)
d_r$yr <- 1 + .5 * d_r$x + c(0, .3, .1)[d_r$g] + rnorm(n_r)


# --- bootstrapD, type A (audit: test-audit-gaps.R) ------------------------------
test_that("bootstrapD: p-value = (1 + #{D* >= D}) / (1 + R); observed D; reproducible with seed", {
  skip_on_cran()   # 2 x 60 bootstrap draws of a lavaan model (about 4 seconds)
  set.seed(42); n <- 200
  x <- rnorm(n); m <- 0.5 * x + rnorm(n, sd = 0.8); y <- 0.4 * m - 0.05 * x + rnorm(n, sd = 0.7)
  d <- data.frame(x, m, y)
  z <- conTestD("m ~ a*x\n y ~ b*m + c*x", data = d, constraints = "a > 0; c > 0", type = "A",
                R = 60, double.bootstrap = "no", seed = 3)
  D0 <- attr(z$bootA, "D.original"); D <- attr(z$bootA, "D")
  expect_equal(as.numeric(z$bootA), (1 + sum(D >= D0)) / (1 + length(D)), tolerance = 1e-12)
  # observed D: Wald-type distance, positive here since 'a' is clearly > 0
  expect_gt(D0, qchisq(.999, 2))
  expect_lt(as.numeric(z$bootA), .05)
  z2 <- conTestD("m ~ a*x\n y ~ b*m + c*x", data = d, constraints = "a > 0; c > 0", type = "A",
                 R = 60, double.bootstrap = "no", seed = 3)
  expect_identical(z$bootA, z2$bootA)                             # reproducible with 'seed'
})


# --- multivariate lm: conTest_ceq.conMLM and conTestLRT.conMLM (T-3) ------------
test_that("mlm, equality restrictions only: the likelihood ratio test (Wilks)", {
  fm <- lm(cbind(y1, y2) ~ -1 + g, d_r)
  r_eq <- restriktor(fm, "y1.g1 == y1.g2; y1.g2 == y1.g3; y2.g1 == y2.g2; y2.g2 == y2.g3")
  out <- conTest(r_eq)
  expect_s3_class(out, "conTest")
  expect_equal(out$test, "LRT")
  # equal group means for both responses is the intercept-only model, and the
  # LRT of two multivariate normal models is N * log(|SSCP_0| / |SSCP_1|)
  f0 <- lm(cbind(y1, y2) ~ 1, d_r)
  wilks <- n_r * log(det(crossprod(resid(f0))) / det(crossprod(resid(fm))))
  expect_equal(out$Ts, wilks, tolerance = 1e-8)
  expect_equal(out$df, 4)
  expect_equal(as.numeric(out$pvalue), pchisq(wilks, df = 4, lower.tail = FALSE), tolerance = 1e-10)
  # only the LRT is available, without bootstrap
  expect_error(conTest_ceq(r_eq, test = "F"), "Only LRT available")
  expect_error(conTest_ceq(r_eq, boot = "parametric"), "not available \\(yet\\) for")
})

test_that("mlm, order restrictions that hold in the sample: LRT type A and B", {
  fm <- lm(cbind(y1, y2) ~ -1 + g, d_r)
  # the group means are in this order for both responses, so the restricted
  # estimates are the unrestricted ones
  expect_true(all(apply(coef(fm), 2, diff) > 0))
  r_in <- restriktor(fm, "y1.g1 < y1.g2 < y1.g3; y2.g1 < y2.g2 < y2.g3")
  expect_equal(unname(coef(r_in)), unname(coef(fm)), tolerance = 1e-8)
  A <- conTest(r_in, type = "A")
  B <- conTest(r_in, type = "B")
  expect_equal(A$test, "LRT")
  # type A: all restrictions as equalities (the intercept-only model) versus the
  # order-restricted (here: unrestricted) model: the Wilks statistic
  f0 <- lm(cbind(y1, y2) ~ 1, d_r)
  wilks <- n_r * log(det(crossprod(resid(f0))) / det(crossprod(resid(fm))))
  expect_equal(A$Ts, wilks, tolerance = 1e-6)
  # the null distribution is a mixture of chi-square distributions with at
  # most 4 degrees of freedom (and at least 0), so the p-value is below that
  # of the chi-square distribution with 4 degrees of freedom
  expect_lt(as.numeric(A$pvalue), pchisq(wilks, df = 4, lower.tail = FALSE))
  expect_gt(as.numeric(A$pvalue), 0)
  # type B: the order-restricted versus the unrestricted model: no difference,
  # so no evidence against the restrictions. (The p-value is 1 minus the
  # weight of the chi-square distribution with 0 degrees of freedom when the
  # statistic is not exactly 0 but, e.g., 1e-14.)
  expect_equal(B$Ts, 0, tolerance = 1e-8)
  expect_gt(as.numeric(B$pvalue), 0.9)
  # equality restrictions only are for conTest_ceq()
  r_eq <- restriktor(fm, "y1.g1 == y1.g2")
  expect_error(conTestLRT(r_eq), "not applicable for object with equality restrictions only")
})


# --- glm: conTest_ceq.conGLM (T-3) ----------------------------------------------
test_that("glm, equality restrictions only: Wald, F, score (Rao) and LRT as in stats", {
  gp <- glm(yp ~ g + x, poisson, d_r)
  g0 <- glm(yp ~ x, poisson, d_r)
  r_eq <- restriktor(gp, "g2 == 0; g3 == 0")
  # the restricted estimates are those of the model without 'g'
  expect_equal(unname(coef(r_eq)[c("(Intercept)", "x")]), unname(coef(g0)), tolerance = 1e-6)
  b <- coef(gp)[c("g2", "g3")]
  V <- vcov(gp)[c("g2", "g3"), c("g2", "g3")]
  wald <- c(b %*% solve(V) %*% b)
  out_W <- conTest(r_eq, test = "Wald")
  expect_equal(out_W$Ts, wald, tolerance = 1e-6)
  expect_equal(out_W$df, 2)
  expect_equal(as.numeric(out_W$pvalue), pchisq(wald, 2, lower.tail = FALSE), tolerance = 1e-6)
  out_F <- conTest(r_eq, test = "F")
  expect_equal(out_F$Ts, wald / 2, tolerance = 1e-6)
  expect_equal(as.numeric(out_F$pvalue), pf(wald / 2, 2, df.residual(gp), lower.tail = FALSE),
               tolerance = 1e-6)
  out_S <- conTest(r_eq, test = "score")
  rao <- anova(g0, gp, test = "Rao")
  # (the restricted estimates are found iteratively: a wider tolerance)
  expect_equal(as.numeric(out_S$Ts), rao$Rao[2], tolerance = 1e-4)
  expect_equal(as.numeric(out_S$pvalue), rao$`Pr(>Chi)`[2], tolerance = 1e-4)
  out_L <- conTest(r_eq, test = "LRT")
  lrt <- anova(g0, gp, test = "LRT")
  expect_equal(as.numeric(out_L$Ts), lrt$Deviance[2], tolerance = 1e-6)
  expect_equal(as.numeric(out_L$pvalue), lrt$`Pr(>Chi)`[2], tolerance = 1e-6)
})


# --- rlm: conTest_ceq.conRLM (T-3) ----------------------------------------------
test_that("rlm, equality restrictions only: robust Wald, F and score tests", {
  fr <- MASS::rlm(yr ~ g + x, data = d_r, method = "MM")
  r_eq <- restriktor(fr, "g2 == 0; g3 == 0")
  # Wald: the distance between the unrestricted and the restricted estimates
  # in the metric of X'X / tau^2, with tau^2 = s^2 * mean(psi^2) / mean(psi')^2
  # the asymptotic variance factor of the MM-estimator (Yohai, 1987), here
  # computed with the bisquare psi function of MASS (c = 4.685, the default
  # of the MM-estimator)
  r    <- residuals(fr) / fr$s
  psi  <- r * MASS::psi.bisquare(r, c = 4.685061)
  dpsi <- MASS::psi.bisquare(r, c = 4.685061, deriv = 1)
  tau2 <- fr$s^2 * mean(psi^2) / mean(dpsi)^2
  d <- coef(fr) - coef(r_eq)
  X <- model.matrix(fr)
  wald <- c(d %*% crossprod(X) %*% d) / tau2
  out_W <- conTest(r_eq, test = "Wald")
  expect_s3_class(out_W, "conTest")
  expect_equal(as.numeric(out_W$Ts), wald, tolerance = 1e-6)
  expect_equal(out_W$df, 2)
  expect_equal(as.numeric(out_W$pvalue), pchisq(out_W$Ts, 2, lower.tail = FALSE), tolerance = 1e-8)
  # the F and the score test: no evidence against the (nearly true) null
  # hypothesis here, as for the Wald test and the classical F test
  p_lm <- anova(lm(yr ~ x, d_r), lm(yr ~ g + x, d_r))$`Pr(>F)`[2]
  for (te in c("F", "score")) {
    out <- conTest(r_eq, test = te)
    expect_gt(out$Ts, 0)
    expect_equal(out$df, 2, info = te)
    expect_lt(abs(as.numeric(out$pvalue) - p_lm), 0.15, label = te)
  }
  expect_error(conTest(r_eq, test = "LRT"), "unknown")
})
