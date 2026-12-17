# Regression tests for the audit findings of batch D (hypothesis tests:
# conTest / iht / conTestD / bootstrapD / iht_joint).

set.seed(42)
n_g <- 60
d_g <- data.frame(g = factor(rep(1:3, each = n_g / 3)), x = rnorm(n_g))
d_g$y <- 2 + c(0, .4, .3)[d_g$g] + .5 * d_g$x + rnorm(n_g)     # g2 > g3: order partly violated
fit_g  <- lm(y ~ -1 + g + x, d_g)
r_in <- restriktor(fit_g, "g1 < g2 < g3")
r_eq <- restriktor(fit_g, "g1 == g2; g2 == g3")

set.seed(4)
n_d <- 40
d_d <- data.frame(x1 = rnorm(n_d), x2 = rnorm(n_d))
d_d$y <- 1 + .3 * d_d$x1 - .1 * d_d$x2 + rnorm(n_d)
d_d$w <- runif(n_d, .2, 3)
fit_d <- lm(y ~ x1 + x2, d_d)
con_d <- "x1 > 0; x2 > 0"
r_d   <- restriktor(fit_d, con_d)


# --- reference values (T-1) ----------------------------------------------------
test_that("F-bar statistics equal the differences in residual sums of squares / s2", {
  rss <- function(r) sum(residuals(r)^2)
  s2  <- sum(residuals(fit_g)^2) / df.residual(fit_g)
  expect_gt(rss(r_in), sum(residuals(fit_g)^2) + 1e-6)          # the restriction is active
  A <- conTest(r_in, type = "A", test = "F")
  B <- conTest(r_in, type = "B", test = "F")
  expect_equal(A$Ts, (rss(r_eq) - rss(r_in)) / s2, tolerance = 1e-8)
  expect_equal(B$Ts, (rss(r_in) - sum(residuals(fit_g)^2)) / s2, tolerance = 1e-8)
  # p-values: mixture of F distributions with the stored weights
  wt <- as.numeric(r_in$wt.bar); q <- nrow(r_in$constraints)
  pA <- sum(wt * c(0, pf(A$Ts / 1:q, 1:q, df.residual(fit_g), lower.tail = FALSE))[seq_along(wt)])
  expect_equal(as.numeric(A$pvalue), pA, tolerance = 1e-6)
})

test_that("LRT type A/B equal -2 x the differences in the log-likelihoods", {
  A <- conTest(r_in, type = "A", test = "LRT")
  B <- conTest(r_in, type = "B", test = "LRT")
  expect_equal(A$Ts, -2 * (as.numeric(logLik(r_eq)) - as.numeric(logLik(r_in))), tolerance = 1e-8)
  expect_equal(B$Ts, -2 * (as.numeric(logLik(r_in)) - as.numeric(logLik(fit_g))), tolerance = 1e-8)
})

test_that("equality restrictions only: the classical F test (anova)", {
  out <- conTest(r_eq, test = "F")
  av  <- anova(lm(y ~ x, d_g), fit_g)
  expect_equal(out$Ts, av$F[2], tolerance = 1e-8)
  expect_equal(as.numeric(out$pvalue), av$`Pr(>F)`[2], tolerance = 1e-8)
})

test_that("conTestC (type = 'C'): t statistic and one-sided p-value", {
  r_c <- restriktor(fit_g, "g1 < g2")
  out <- conTest(r_c, type = "C")
  expect_s3_class(out, "conTest")
  expect_equal(out$Ts, unname((coef(fit_g)["g2"] - coef(fit_g)["g1"]) /
                                sqrt(c(-1, 1, 0, 0) %*% vcov(fit_g) %*% c(-1, 1, 0, 0))[1]), tolerance = 1e-8)
  expect_equal(as.numeric(out$pvalue), pt(out$Ts, df.residual(fit_g), lower.tail = FALSE), tolerance = 1e-8)
})


# --- D-3: score test for a weighted lm -----------------------------------------
test_that("conTest(test = 'score') for a weighted lm does not depend on the scale of the weights", {
  d <- d_d; d$w1 <- 1; d$w2 <- 2
  f1 <- lm(y ~ x1 + x2, d, weights = w1)
  f2 <- lm(y ~ x1 + x2, d, weights = w2)
  for (ty in c("A", "B", "global")) {
    t0 <- conTest(fit_d, con_d, type = ty, test = "score")
    t1 <- conTest(f1, con_d, type = ty, test = "score")
    t2 <- conTest(f2, con_d, type = ty, test = "score")
    expect_equal(t1$Ts, t0$Ts, tolerance = 1e-8, info = ty)
    expect_equal(t2$Ts, t0$Ts, tolerance = 1e-8, info = ty)
    expect_equal(as.numeric(t2$pvalue), as.numeric(t0$pvalue), tolerance = 1e-8, info = ty)
    # the F test is the reference: it is invariant
    expect_equal(conTest(f2, con_d, type = ty, test = "F")$Ts,
                 conTest(fit_d, con_d, type = ty, test = "F")$Ts, tolerance = 1e-8, info = ty)
  }
})

test_that("score test of a weighted lm equals the score test of the transformed (unweighted) model", {
  # y_i = x_i'b + e_i, var(e_i) = s2 / w_i  <=>  sqrt(w_i) y_i = sqrt(w_i) x_i'b + u_i
  d <- d_d
  d$ys <- sqrt(d$w) * d$y; d$i0 <- sqrt(d$w); d$z1 <- sqrt(d$w) * d$x1; d$z2 <- sqrt(d$w) * d$x2
  fw <- lm(y ~ x1 + x2, d, weights = w)
  ft <- lm(ys ~ -1 + i0 + z1 + z2, d)
  for (con in list(c("x1 > 0; x2 < 0", "z1 > 0; z2 < 0"), c("x1 == 0; x2 < 0", "z1 == 0; z2 < 0"))) {
    for (ty in c("A", "B")) {
      tw <- conTest(fw, con[1], type = ty, test = "score")
      tt <- conTest(ft, con[2], type = ty, test = "score")
      expect_equal(tw$Ts, tt$Ts, tolerance = 1e-8, info = paste(con[1], ty))
    }
  }
  # the first restriction is violated in the sample: the statistic is not zero
  expect_gt(conTest(fw, "x1 > 0; x2 < 0", type = "A", test = "score")$Ts, 0.1)
})


# --- D-4: dispersion in the score test for glm ---------------------------------
test_that("glm score test uses the Pearson dispersion (Gamma, inverse link)", {
  set.seed(6); n <- 150
  d <- data.frame(x1 = runif(n), x2 = runif(n))
  mu <- 1 / (0.5 + .4 * d$x2); d$y <- rgamma(n, shape = 4, rate = 4 / mu)
  f1 <- glm(y ~ x1 + x2, family = Gamma(link = "inverse"), data = d)
  f0 <- glm(y ~ x2, family = Gamma(link = "inverse"), data = d)
  # one restriction that is not active: the restricted fit is the glm fit
  r <- restriktor(f1, if (coef(f1)["x1"] < 0) "x1 < 0" else "x1 > 0")
  expect_equal(unname(coef(r)), unname(coef(f1)), tolerance = 1e-6)
  S <- conTest(r, type = "A", test = "score")
  rao      <- anova(f0, f1, test = "Rao")$Rao[2]
  pearson0 <- sum(residuals(f0, "pearson")^2) / df.residual(f0)
  expect_equal(S$Ts, rao / pearson0, tolerance = 1e-4)
})


# --- D-2: conTestD type B -------------------------------------------------------
test_that("conTestD type B rejects when an equality constraint is clearly violated", {
  skip_on_cran()   # takes more than a second
  skip_if_not_installed("lavaan")
  set.seed(13); n <- 100
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$y <- 1 * d$x1 + .3 * d$x2 + rnorm(n)
  rng0 <- .Random.seed
  z <- conTestD("y ~ b1*x1 + b2*x2", data = d, constraints = "b1 == 0; b2 > 0",
                type = "B", R = 40, double.bootstrap = "no", seed = 1)
  # D-16: with a seed, the RNG state of the user is not changed
  expect_identical(.Random.seed, rng0)
  ref <- conTest(lm(y ~ x1 + x2, d), "x1 == 0; x2 > 0", type = "B")
  expect_lt(as.numeric(ref$pvalue), 0.001)               # the lm version rejects
  D <- attr(z$bootB, "D.original")
  expect_gt(D, qchisq(.999, df = 2))                     # b1 is about 10 SE from 0
  expect_lt(as.numeric(z$bootB), 0.05)
  # p-value = (1 + #{D* >= D}) / (1 + R)
  Db <- attr(z$bootB, "D")
  expect_equal(as.numeric(z$bootB), (1 + sum(Db >= D)) / (1 + length(Db)), tolerance = 1e-12)
  # reproducible with 'seed'
  z2 <- conTestD("y ~ b1*x1 + b2*x2", data = d, constraints = "b1 == 0; b2 > 0",
                 type = "B", R = 40, double.bootstrap = "no", seed = 1)
  expect_identical(z$bootB, z2$bootB)
  # the print method returns its argument invisibly
  out <- utils::capture.output(v <- withVisible(print(z)))
  expect_false(v$visible)
  expect_error(bootstrapD(z$fit.h0, z$fit.h2, constraints = "b1 == 0; b2 > 0", R = 0), "R")
})


# --- D-1: bootstrap type B p-value with a range restriction ---------------------
test_that("type B bootstrap with a range restriction: draws under the least favourable null", {
  skip_on_cran()   # takes more than a second
  set.seed(12); n <- 40
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$y <- 1 + 1 * d$x2 + rnorm(n)  # x2 on the bound
  r <- restriktor(lm(y ~ x1 + x2, d), "x2 > -1; x2 < 1", se = "none")
  for (bt in c("parametric", "model.based")) {
    p  <- conTest(r, type = "B", boot = bt, R = 199, seed = 1)
    tb <- attr(p$pvalue, "Ts.boot")
    # under the least favourable null (x2 on a bound), about half of the draws
    # violate the restriction; a null distribution that is (almost) only 0 
    # rejects for any Ts > 0
    expect_gt(mean(tb > 1e-8), 0.25, label = paste(bt, ": share of positive bootstrap statistics"))
  }
  # type A is not defined for a range restriction
  expect_error(conTest(r, type = "A", boot = "parametric", R = 9), "not available")
})

test_that("type B bootstrap with a range restriction keeps its level (simulation)", {
  skip_on_cran()
  set.seed(12); n <- 40; x1 <- rnorm(n); x2 <- rnorm(n); nsim <- 60
  p <- vapply(seq_len(nsim), function(i) {
    d <- data.frame(x1, x2, y = 1 + 1 * x2 + rnorm(n))
    r <- restriktor(lm(y ~ x1 + x2, d), "x2 > -1; x2 < 1", se = "none")
    as.numeric(conTest(r, type = "B", boot = "parametric", R = 59, seed = 1000 + i)$pvalue)
  }, 0)
  # H0 is true: nominal 10%; binomial(60, .10) exceeds 14 with probability 
  # < .001 (before the fix about half of the samples were rejected)
  expect_lte(sum(p < .10), 14)
})

test_that("parametric bootstrap with rhs != 0 (all restrictions can be active) is unchanged", {
  skip_on_cran()
  # the vertex of the cone is relocated; the statistic is location invariant
  r1 <- restriktor(fit_d, "x1 > 0; x2 > 0")
  d2 <- d_d; d2$y <- d2$y + .5 * d2$x1 - .2 * d2$x2
  r2 <- restriktor(lm(y ~ x1 + x2, d2), "x1 > .5; x2 > -.2")
  for (ty in c("A", "B")) {
    p1 <- conTest(r1, type = ty, boot = "parametric", R = 30, seed = 5)
    p2 <- conTest(r2, type = ty, boot = "parametric", R = 30, seed = 5)
    expect_equal(p1$Ts, p2$Ts, tolerance = 1e-6)
    expect_equal(attr(p1$pvalue, "Ts.boot"), attr(p2$pvalue, "Ts.boot"), tolerance = 1e-6)
  }
})


# --- D-5 / D-13 / D-16: bootstrap p-value, warnings, options and RNG -------------
test_that("bootstrap: p-value definition, own warning is shown, options and RNG are restored", {
  set.seed(8)
  rng0 <- .Random.seed
  old.warn <- getOption("warn"); old.digits <- getOption("digits")
  for (bt in c("parametric", "model.based")) {
    z <- conTest(r_d, type = "A", boot = bt, R = 30, seed = 100)
    tb <- attr(z$pvalue, "Ts.boot")
    expect_length(tb, 30)
    expect_equal(attr(z$pvalue, "R"), 30)
    # (1 + s) / (1 + R), as in bootstrapD()
    expect_equal(as.numeric(z$pvalue), (1 + sum(tb >= z$Ts)) / (1 + 30), tolerance = 1e-12)
    expect_identical(.Random.seed, rng0)
  }
  # about half of the draws fail (a response with only missing values: the
  # model cannot be fitted): the warning about it must reach the user
  badgen <- function(n) if (runif(1) < .5) rep(NA_real_, n) else rnorm(n)
  expect_warning(z <- conTest(r_d, type = "A", boot = "parametric", R = 20, 
                              p.distr = badgen, seed = 100),
                 "of the 20 bootstrap draws were successful")
  expect_lt(attr(z$pvalue, "R"), 20)
  expect_gt(attr(z$pvalue, "R"), 0)
  # no successful draw at all: an error
  expect_error(conTest(r_d, type = "A", boot = "parametric", R = 5, seed = 100,
                       p.distr = function(n) rep(NA_real_, n)), 
               "none of the 5 bootstrap draws")
  expect_identical(getOption("warn"), old.warn)
  expect_identical(getOption("digits"), old.digits)
  expect_identical(.Random.seed, rng0)
})


# --- D-6 / D-7: rlm ----------------------------------------------------------------
test_that("rlm: tests work when the model is fitted inside a function with local variables", {
  set.seed(10); n <- 60
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$y <- 1 + .25 * d$x1 + .1 * d$x2 + rt(n, 3)
  f <- function() {
    mymaxit.local <- 50; mymethod.local <- "MM"
    fv <- MASS::rlm(y ~ x1 + x2, d, method = mymethod.local, maxit = mymaxit.local)
    r <- restriktor(fv, "x1 > 0; x2 > 0")
    vapply(c("F", "Wald", "score"), function(tst) conTest(r, type = "A", test = tst)$Ts, 0)
  }
  ts <- f()
  ref <- restriktor(MASS::rlm(y ~ x1 + x2, d, method = "MM", maxit = 50), "x1 > 0; x2 > 0")
  # (the MM-estimates depend slightly on the random subsamples of the S-estimator)
  expect_equal(unname(ts), vapply(c("F", "Wald", "score"), function(tst) 
    conTest(ref, type = "A", test = tst)$Ts, 0, USE.NAMES = FALSE), tolerance = 1e-3)
})

test_that("rlm: the robust test statistics take the prior weights into account", {
  set.seed(10); n <- 60
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$y <- 1 + .25 * d$x1 + .1 * d$x2 + rt(n, 3)
  d$w3 <- 3; d$k <- rep(1:3, 20)
  con <- "x1 > 0; x2 > 0"
  # inverse-variance weights: a constant weight does not change the statistics
  f1 <- MASS::rlm(y ~ x1 + x2, d, method = "MM")
  f3 <- MASS::rlm(y ~ x1 + x2, d, method = "MM", weights = w3)
  expect_equal(coef(f3), coef(f1), tolerance = 1e-4)
  for (tst in c("F", "Wald", "score")) {
    expect_equal(conTest(f3, con, type = "A", test = tst)$Ts,
                 conTest(f1, con, type = "A", test = tst)$Ts, tolerance = 1e-3, info = tst)
    expect_equal(conTest(f3, "x1 == 0", test = tst)$Ts,
                 conTest(f1, "x1 == 0", test = tst)$Ts, tolerance = 1e-3, info = tst)
  }
  # case weights: the same as replicating the rows
  dd <- d[rep(seq_len(n), d$k), ]
  fc <- MASS::rlm(y ~ x1 + x2, d, psi = MASS::psi.bisquare, weights = k, wt.method = "case")
  fd <- MASS::rlm(y ~ x1 + x2, dd, psi = MASS::psi.bisquare)
  expect_equal(coef(fc), coef(fd), tolerance = 1e-6)
  for (tst in c("F", "Wald", "score")) {
    expect_equal(conTest(fc, con, type = "A", test = tst)$Ts,
                 conTest(fd, con, type = "A", test = tst)$Ts, tolerance = 1e-5, info = tst)
  }
})


# --- D-8: equality restrictions only, 'boot' ------------------------------------------
test_that("conTest_ceq: boot is validated and 'residual' is an alias for 'model.based'", {
  e1 <- conTest(fit_d, "x1 == 0; x2 == 0", boot = "residual", R = 20, seed = 3)
  e2 <- conTest(fit_d, "x1 == 0; x2 == 0", boot = "model.based", R = 20, seed = 3)
  e3 <- conTest(fit_d, "x1 == 0; x2 == 0")
  expect_identical(e1$boot, "model.based")
  expect_equal(as.numeric(e1$pvalue), as.numeric(e2$pvalue))
  expect_equal(attr(e1$pvalue, "R"), 20)
  expect_null(attr(e3$pvalue, "R"))
  expect_error(conTest(fit_d, "x1 == 0; x2 == 0", boot = "nonsense"), "boot method unknown")
  expect_error(conTest(fit_d, "x1 == 0; x2 == 0", boot = "parametric", R = 0), "R ")
  expect_error(conTest(fit_d, con_d, type = "A", boot = "yes"), "boot method unknown")
})


# --- D-9: control ----------------------------------------------------------------------
test_that("control lists are merged by name; the entries of the user take precedence", {
  ctl <- restriktor:::con_test_control(list(tol = 1e-4, absval = 1e-9), list(tol = 1e-12))
  expect_identical(ctl, list(tol = 1e-12, absval = 1e-9))
  # entries with equal values are not dropped
  ctl <- restriktor:::con_test_control(list(tol = 1e-9, absval = 1e-9, maxit = 500), NULL)
  expect_named(ctl, c("tol", "absval", "maxit"))
  ctl <- restriktor:::con_test_control(NULL, list(absval = 1e-9, tol = 1e-9))
  expect_named(ctl, c("absval", "tol"))
  expect_error(conTest(r_d, type = "A", control = list(1e-4)), "named list")
  # a (too) large tolerance of the user sets the equality restricted estimates to zero
  r <- restriktor(fit_d, con_d, control = list(tol = 1e-10))
  z <- conTest(r, type = "A", control = list(tol = 10))
  expect_true(all(z$b.eqrestr == 0))
})


# --- D-10: glm bootstrap ------------------------------------------------------------------
test_that("glm bootstrap: clear errors instead of failing refits", {
  set.seed(7); n <- 80
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$yb <- rbinom(n, 1, plogis(-.5 + .4 * d$x1 + .3 * d$x2))
  d$yp <- rpois(n, exp(.5 + .2 * d$x1)); d$yg <- rgamma(n, 3, 3 / exp(.3 * d$x1))
  rb <- restriktor(glm(yb ~ x1 + x2, binomial, d), con_d)
  rp <- restriktor(glm(yp ~ x1 + x2, poisson, d), con_d)
  rg <- restriktor(glm(yg ~ x1 + x2, Gamma("log"), d), con_d)
  expect_error(conTest(rb, type = "A", boot = "parametric", R = 5), "p.distr")
  expect_error(conTest(rg, type = "A", test = "LRT", boot = "parametric", R = 5), "p.distr")
  expect_error(conTest(rg, type = "A", boot = "model.based", R = 5), "gaussian")
  expect_error(conTest(rb, type = "A", test = "LRT", boot = "model.based", R = 5), "gaussian")
  z <- conTest(rp, type = "A", boot = "parametric", R = 10, p.distr = rpois, lambda = 1)
  expect_equal(attr(z$pvalue, "R"), 10)
  expect_true(z$pvalue >= 0 && z$pvalue <= 1)
})


# --- D-11 / D-12: input validation and dispatch ----------------------------------------------
test_that("conTest validates its input", {
  expect_error(conTest(1:10, constraints = "x1 > 0"), "object must be of class")
  expect_error(conTest(fit_d), "no constraints")
  expect_error(conTest(conTest(r_d, type = "A")), "already of class conTest")
  expect_error(conTest(fit_d, con_d, type = "D"), "type must be")
  expect_error(conTest(fit_d, con_d, type = c("A", "B")), "type must be")
  expect_error(conTest(r_d, type = "A", test = "wald"), "unknown")
  expect_error(conTest(fit_d, "x1 == 0; x2 > 0", type = "B", neq.alt = 0.5), "neq.alt")
  expect_error(conTest(fit_d, "x1 == 0; x2 > 0", type = "B", neq.alt = -1), "neq.alt")
  expect_error(conTest(fit_d, "x1 == 0; x2 > 0", type = "B", neq.alt = 2), "neq.alt")
  expect_error(conTest(r_d, type = "A", boot = "parametric", R = 0), "R ")
  expect_error(conTest(r_d, type = "A", boot = "parametric", R = 2.5), "R ")
  # unknown arguments: one warning
  expect_warning(z <- conTest(r_d, type = "A", foo = 1), "unknown argument\\(s\\) 'foo'")
  w <- NULL
  z <- withCallingHandlers(conTest(r_d, Boot = "parametric"), 
                           warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  expect_length(w, 1L)
  expect_match(w, "'Boot'")
  expect_warning(conTest(fit_d, con_d, type = "A", mix_weigths = "boot"), "'mix_weigths'")
  # known arguments (also those of p.distr) do not give a warning
  expect_silent(z <- conTest(fit_d, con_d, type = "A", boot = "parametric", R = 5, 
                             p.distr = rt, df = 5, seed = 1, verbose = FALSE, se = "none"))
})

test_that("iht() dispatches on the argument names", {
  a <- iht(fit_d, con_d, type = "A")
  b <- iht(constraints = con_d, object = fit_d, type = "A")
  expect_s3_class(b, "conTest")
  expect_equal(b$Ts, a$Ts)
  expect_error(iht(), "no arguments")
})


# --- D-14 / D-19: joint test ------------------------------------------------------------------
test_that("robust score test: the joint p-value uses the weights of the marginal tests", {
  set.seed(10); n <- 60
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$y <- 1 + .25 * d$x1 + .1 * d$x2 + rt(n, 3)
  r <- restriktor(MASS::rlm(y ~ x1 + x2, d, method = "MM"), "x1 > 0; x2 > 0")
  j <- iht_joint(r, test = "score")
  expect_equal(pfbar_joint(0, j$Ts.A, 2, r$df.residual, j$wt.bar), as.numeric(j$pvalue.A),
               tolerance = 1e-6)
  expect_equal(pfbar_joint(j$Ts.B, 0, 2, r$df.residual, j$wt.bar), as.numeric(j$pvalue.B),
               tolerance = 1e-6)
  s <- conTest(r, test = "score")
  expect_equal(s$joint$pvalue, j$pvalue.joint, tolerance = 1e-8)
  expect_warning(iht_joint(r, type = "B"), "unknown argument\\(s\\) 'type'")
})

test_that("pchibar_joint() and pfbar_joint() check their input", {
  wt <- c(.25, .5, .25)
  expect_equal(pfbar_joint(1, 1, 2, Inf, wt), pchibar_joint(1, 1, 2, wt))
  expect_error(pchibar_joint(1, 1, 1, wt), "df_total")          # more weights than constraints
  expect_error(pchibar_joint(c(1, 2), 1, 2, wt), "single numbers")
  expect_error(pchibar_joint(1, 1, 2, c(.5, NA, .5)), "wt.bar")
  expect_error(pchibar_joint(1, 1, 2, c(1.5, -.5, 0)), "wt.bar")
  expect_error(pfbar_joint(1, 1, 2, -3, wt), "df2")
  expect_error(pfbar_joint(1, 1, 2.5, 10, wt), "df_total")
  expect_warning(pchibar_joint(1, 1, 2, c(.2, .2, .2)), "do not sum to 1")
})


# --- D-15: print -------------------------------------------------------------------------------
test_that("print.conTest returns its argument invisibly and reports the bootstrap", {
  z <- conTest(r_d, type = "B", test = "LRT")
  out <- utils::capture.output(v <- withVisible(print(z)))
  expect_false(v$visible)
  expect_identical(v$value, z)
  expect_false(any(grepl("-0.0000", out, fixed = TRUE)))
  expect_identical(restriktor:::con_fmt_Ts(c(-1e-14, 0, 1.23456, -0.5)), 
                   c("0.0000", "0.0000", "1.2346", "-0.5000"))
  s <- conTest(r_d, boot = "parametric", R = 10)
  out <- utils::capture.output(v <- withVisible(print(s)))
  expect_false(v$visible)
  expect_true(any(grepl("Number of successful bootstrap draws: 10", out, fixed = TRUE)))
  expect_true(any(grepl("parametric bootstrap", out, fixed = TRUE)))
  expect_false(any(grepl("mixture of F-distributions", out, fixed = TRUE)))
  out <- utils::capture.output(print(conTest(r_d)))
  expect_true(any(grepl("mixture of F-distributions", out, fixed = TRUE)))
})


# --- D-17: global test -----------------------------------------------------------------------------
test_that("global test: one-parameter model without intercept, and the global constraints", {
  z <- conTest(lm(y ~ -1 + x1, d_d), "x1 > 0", type = "global")
  a <- conTest(lm(y ~ -1 + x1, d_d), "x1 > 0", type = "A")
  expect_identical(z$type, "global")
  expect_equal(z$Ts, a$Ts)
  expect_equal(as.numeric(z$pvalue), as.numeric(a$pvalue))
  # with an intercept: all slopes are zero under the global null
  g <- conTest(restriktor(lm(y ~ x1 + x2 + I(x1 * x2), d_d), "x1 > 0"), type = "global")
  expect_equal(unname(g$b.eqrestr[-1]), c(0, 0, 0))
  expect_equal(unname(g$b.eqrestr[1]), mean(d_d$y), tolerance = 1e-8)
  # without an intercept: all coefficients are equal under the global null
  g0 <- conTest(r_in, type = "global")
  expect_equal(unname(g0$b.eqrestr[1:3]), rep(unname(g0$b.eqrestr[1]), 3), tolerance = 1e-8)
})
