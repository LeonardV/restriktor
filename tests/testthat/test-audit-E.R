# Regression tests for the audit findings of the model fitting core
# (restriktor(), conLM/conGLM/conRLM/conMLM, bootstrap, constraints, utilities).

set.seed(1)
n_e <- 60
d_e <- data.frame(x1 = rnorm(n_e), x2 = rnorm(n_e), x3 = rnorm(n_e))
d_e$y <- 1 + .3 * d_e$x1 - .2 * d_e$x2 + .1 * d_e$x3 + rnorm(n_e)
fit_e <- lm(y ~ x1 + x2 + x3, d_e)

# the state of the RNG after 'expr', starting from set.seed(seed)
rng_after <- function(expr, seed = 5) {
  set.seed(seed)
  force(expr)
  runif(1)
}
rng_ref <- function(seed = 5) { set.seed(seed); runif(1) }


# --- E-1 ----------------------------------------------------------------------
test_that("E-1: se = 'boot.model.based' does not depend on the names of the predictors", {
  se_of <- function(nm) {
    dd <- d_e; names(dd)[2] <- nm
    f <- lm(stats::reformulate(c("x1", nm, "x3"), "y"), dd)
    r <- restriktor(f, paste(nm, "< 0"), se = "boot.model.based", B = 30, seed = 1,
                    mix_weights = "none")
    unname(summary(r, bootCIs = FALSE)$coefficients[, "Std. Error"])
  }
  ref <- se_of("x2")
  expect_true(all(ref > 0))
  for (nm in c("fit", "res")) {
    se <- se_of(nm)
    expect_true(all(se > 0), info = nm)
    expect_equal(se, ref, tolerance = 1e-8, info = nm)
  }
})


# --- E-2 ----------------------------------------------------------------------
test_that("E-2: the residual bootstrap of a weighted lm resamples the weighted residuals", {
  skip_on_cran()
  set.seed(9); n <- 200
  dw <- data.frame(x = rnorm(n))
  dw$w <- ifelse(seq_len(n) <= 100, 100, 0.01)
  dw$y <- 1 + dw$x + rnorm(n) / sqrt(dw$w)
  fw <- lm(y ~ x, dw, weights = w)
  rb <- restriktor(fw, "x > 0", se = "boot.model.based", B = 100, seed = 1,
                   mix_weights = "none")
  se_boot <- summary(rb, bootCIs = FALSE)$coefficients[, "Std. Error"]
  se_lm   <- summary(fw)$coefficients[, "Std. Error"]
  # (was about 65 times too large)
  expect_true(all(se_boot / se_lm > 0.6 & se_boot / se_lm < 1.6))
  # a glm (gaussian) with prior weights gives the same bootstrap
  fg <- glm(y ~ x, data = dw, weights = w)
  rg <- restriktor(fg, "x > 0", se = "boot.model.based", B = 100, seed = 1,
                   mix_weights = "none")
  expect_equal(unname(summary(rg, bootCIs = FALSE)$coefficients[, "Std. Error"]),
               unname(se_boot), tolerance = 1e-6)
  # observations with a zero weight are left out
  dw$w0 <- dw$w; dw$w0[1:3] <- 0
  f0 <- lm(y ~ x, dw, weights = w0)
  r0 <- restriktor(f0, "x > 0", se = "boot.model.based", B = 20, seed = 1,
                   mix_weights = "none")
  expect_true(all(is.finite(r0$bootout$t)))
  # rlm with case weights: not available
  fr <- MASS::rlm(y ~ x1 + x2 + x3, d_e, weights = rep(1:2, 30), wt.method = "case",
                  psi = MASS::psi.bisquare)
  expect_error(restriktor(fr, "x2 < 0", se = "boot.model.based", B = 5,
                          mix_weights = "none"), "case weights")
})


# --- E-3 ----------------------------------------------------------------------
test_that("E-3: coefficient names with '>' or '<' do not make text constraints fail", {
  set.seed(1); n <- 90
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$y <- 1 - .3 * d$x1 - .2 * d$x2 + rnorm(n)
  d$pos <- d$x2 > 0
  f_ref <- lm(y ~ x1 + pos, d)
  f_gt  <- lm(y ~ x1 + I(x2 > 0), d)
  expect_true(any(grepl(">", names(coef(f_gt)), fixed = TRUE)))
  r_ref <- restriktor(f_ref, "x1 > 0", se = "none", mix_weights = "none")
  r_gt  <- restriktor(f_gt,  "x1 > 0", se = "none", mix_weights = "none")
  expect_equal(unname(coef(r_gt)), unname(coef(r_ref)), tolerance = 1e-8)
  # a factor with such level names
  d$age <- factor(rep(c("<30", "30-50", ">50"), 30))
  expect_no_error(restriktor(lm(y ~ x1 + age, d), "x1 > 0", se = "none", mix_weights = "none"))
  # in the name of the response
  g <- glm(I(y > 1) ~ x1 + x2, binomial, d)
  expect_no_error(restriktor(g, "x1 > 0", se = "none", mix_weights = "none"))
  # the matrix interface must agree
  r_m <- restriktor(f_gt, rbind(c(0, 1, 0)), se = "none", mix_weights = "none")
  expect_equal(unname(coef(r_m)), unname(coef(r_ref)), tolerance = 1e-8)
})


# --- E-4 ----------------------------------------------------------------------
test_that("E-4: summary() works when all bootstrap values of a coefficient are equal", {
  r <- restriktor(fit_e, "x2 > 0.5", se = "boot.standard", B = 30, seed = 1,
                  mix_weights = "none")
  expect_true(diff(range(r$bootout$t[, 3])) < 1e-12)
  for (bty in c("perc", "norm", "basic")) {
    s <- suppressWarnings(summary(r, bty = bty))
    expect_equal(unname(s$coefficients["x2", c("Lower", "Upper")]), c(0.5, 0.5),
                 tolerance = 1e-10, info = bty)
    expect_true(all(is.finite(s$coefficients)))
  }
  # also for an equality restriction
  r2 <- restriktor(fit_e, "x2 == 0", se = "boot.standard", B = 30, seed = 1,
                   mix_weights = "none")
  s2 <- suppressWarnings(summary(r2))
  expect_equal(unname(s2$coefficients["x2", ]), c(0, 0, 0, 0))
})


# --- E-5 ----------------------------------------------------------------------
test_that("E-5: na.action = na.exclude gives the same results as na.omit (weighted lm, glm, rlm)", {
  d2 <- d_e; d2$x1[3] <- NA; d2$w <- seq(0.5, 2, length.out = n_e)
  cmp <- function(f1, f0) {
    r1 <- restriktor(f1, "x2 > 0", mix_weights = "none")
    r0 <- restriktor(f0, "x2 > 0", mix_weights = "none")
    expect_equal(coef(r1), coef(r0), tolerance = 1e-10)
    expect_equal(as.numeric(logLik(r1)), as.numeric(logLik(r0)), tolerance = 1e-10)
    expect_equal(summary(r1)$coefficients, summary(r0)$coefficients, tolerance = 1e-8)
    expect_length(r1$residuals, n_e - 1L)
  }
  cmp(lm(y ~ x1 + x2 + x3, d2, weights = w, na.action = na.exclude),
      lm(y ~ x1 + x2 + x3, d2, weights = w))
  cmp(glm(y ~ x1 + x2 + x3, data = d2, weights = w, na.action = na.exclude),
      glm(y ~ x1 + x2 + x3, data = d2, weights = w))
  cmp(glm(y ~ x1 + x2 + x3, data = d2, na.action = na.exclude),
      glm(y ~ x1 + x2 + x3, data = d2))
  cmp(MASS::rlm(y ~ x1 + x2 + x3, d2, weights = w, psi = MASS::psi.bisquare,
                na.action = na.exclude),
      MASS::rlm(y ~ x1 + x2 + x3, d2, weights = w, psi = MASS::psi.bisquare))
  # restrictions in line with the data (no optimization)
  fx <- glm(y ~ x1 + x2 + x3, data = d2, weights = w, na.action = na.exclude)
  expect_length(restriktor(fx, "x1 > 0", mix_weights = "none")$residuals, n_e - 1L)
})


# --- E-6 / E-7 ----------------------------------------------------------------
test_that("E-6: the control arguments of the glm/rlm call are those of the fitted model", {
  set.seed(2)
  d <- d_e; d$yb <- rbinom(n_e, 1, plogis(.5 * d$x1))
  # a local variable that is not visible inside restriktor
  f1 <- function() {
    ctl <- glm.control(maxit = 50)
    g <- glm(yb ~ x1 + x2 + x3, binomial, d, control = ctl)
    restriktor(g, "x1 < 0", se = "none", mix_weights = "none")
  }
  expect_no_error(r1 <- f1())
  # a variable called 'control' was confused with restriktor's own 'control'
  f2 <- function() {
    control <- glm.control(maxit = 1)
    g <- suppressWarnings(glm(yb ~ x1 + x2 + x3, binomial, d, control = control))
    r <- suppressWarnings(restriktor(g, "x1 < 0", se = "none", mix_weights = "none"))
    c(g$iter, r$iter)
  }
  expect_equal(f2(), c(1, 1))
  # rlm: maxit = B used restriktor's B (999); a local variable was not found
  h <- function(mi) {
    fr <- suppressWarnings(MASS::rlm(y ~ x1 + x2 + x3, d, maxit = mi, 
                                     psi = MASS::psi.bisquare))
    suppressWarnings(restriktor(fr, "x2 > 0", se = "none", mix_weights = "none"))
  }
  expect_no_error(r20 <- h(20))
  expect_equal(coef(r20), coef(restriktor(MASS::rlm(y ~ x1 + x2 + x3, d, psi = MASS::psi.bisquare),
                                         "x2 > 0", se = "none", mix_weights = "none")))
  B <- 1
  fr1 <- suppressWarnings(MASS::rlm(y ~ x1 + x2 + x3, d, maxit = B, psi = MASS::psi.bisquare))
  # (maxit = 1: one iteration, with convergence warnings)
  r1 <- suppressWarnings(restriktor(fr1, "x2 > 0", se = "none", mix_weights = "none"))
  expect_length(r1$iter, 1L)
})

test_that("E-7: an rlm fitted with 'contrasts' (partial matching of $c)", {
  d <- d_e; d$g <- factor(rep(c("a", "b", "c"), 20))
  f1 <- MASS::rlm(y ~ x1 + x2 + g, d, psi = MASS::psi.bisquare, 
                  contrasts = list(g = "contr.sum"))
  d0 <- d; contrasts(d0$g) <- "contr.sum"
  f0 <- MASS::rlm(y ~ x1 + x2 + g, d0, psi = MASS::psi.bisquare)
  r1 <- restriktor(f1, "x2 > 0", mix_weights = "none")
  r0 <- restriktor(f0, "x2 > 0", mix_weights = "none")
  expect_equal(r1$stddev, r0$stddev, tolerance = 1e-10)
  expect_equal(unname(coef(r1)), unname(coef(r0)), tolerance = 1e-10)
})


# --- E-8 ----------------------------------------------------------------------
test_that("E-8: iact of a restricted rlm is the set of active restrictions", {
  fr <- MASS::rlm(y ~ x1 + x2 + x3, d_e, method = "MM")
  # x1 is positive in the unrestricted fit: the equality is active, but was not
  # 'violated in the wrong direction'
  expect_gt(coef(fr)[["x1"]], 0)
  r <- restriktor(fr, "x1 == 0; x3 > 0", mix_weights = "none")
  expect_identical(as.integer(r$iact), 1L)
  r2 <- restriktor(fr, "x2 > 0; x3 > 0", mix_weights = "none")
  expect_identical(as.integer(r2$iact), 1L)
  expect_equal(unname(coef(r2)["x2"]), 0)
})


# --- E-9 ----------------------------------------------------------------------
test_that("E-9: se = 'boot.standard' for an intercept-only model; failed replicates", {
  f1 <- lm(y ~ 1, d_e)
  r1 <- restriktor(f1, ".Intercept. < 2", se = "boot.standard", B = 20, seed = 1,
                   mix_weights = "none")
  se <- summary(r1, bootCIs = FALSE)$coefficients[, "Std. Error"]
  expect_true(is.finite(se) && se > 0)
  
  # small groups: some resamples lose a factor level
  set.seed(3)
  da <- data.frame(g = factor(rep(1:3, each = 3)), y = rnorm(9))
  fa <- lm(y ~ -1 + g, da)
  wrn <- character(0)
  ra <- withCallingHandlers(
    restriktor(fa, "g1 < g2 < g3", se = "boot.standard", B = 60, seed = 1, 
               mix_weights = "none"),
    warning = function(w) {
      wrn <<- c(wrn, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("could not be fitted in [0-9]+ of the 60 bootstrap samples", wrn)))
  expect_equal(dim(ra$bootout$t), c(60L, 3L))
  nfail <- sum(!stats::complete.cases(ra$bootout$t))
  expect_gt(nfail, 0L)
  expect_identical(ra$bootout$con_nfail, nfail)
  s <- suppressWarnings(summary(ra))
  expect_true(all(is.finite(s$coefficients)))
})


# --- E-10 ---------------------------------------------------------------------
test_that("E-10: binomial and poisson glm: z-tests, as summary.glm()", {
  set.seed(4)
  d <- d_e; d$yb <- rbinom(n_e, 1, plogis(.5 * d$x1)); d$yp <- rpois(n_e, exp(.2 * d$x1))
  for (g in list(glm(yb ~ x1 + x2, binomial, d), glm(yp ~ x1 + x2, poisson, d))) {
    s <- summary(restriktor(g, mix_weights = "none"))
    expect_identical(colnames(s$coefficients), 
                     c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))
    expect_equal(unname(s$coefficients), unname(summary(g)$coefficients), tolerance = 1e-6)
  }
  # with a dispersion parameter: t-tests
  gg <- glm(exp(y) ~ x1 + x2, Gamma("log"), d)
  s <- summary(restriktor(gg, mix_weights = "none"))
  expect_identical(colnames(s$coefficients)[3:4], c("t value", "Pr(>|t|)"))
  expect_equal(unname(s$coefficients), unname(summary(gg)$coefficients), tolerance = 1e-6)
  # label of the residuals
  out <- capture.output(print(summary(restriktor(g, "x2 > 0"))))
  expect_true(any(grepl("^Working Residuals:", out)))
  expect_false(any(grepl("Weighted Residuals", out)))
  expect_equal(unname(summary(restriktor(g, mix_weights = "none"))$residuals),
               unname(residuals(g, "working")), tolerance = 1e-6)
})


# --- E-11 / E-20 --------------------------------------------------------------
test_that("E-11: weighted lm: restricted estimates equal those of the reduced weighted lm", {
  d <- d_e; d$w <- seq(0.2, 3, length.out = n_e)
  fw <- lm(y ~ x1 + x2 + x3, d, weights = w)
  expect_gt(coef(fw)[["x2"]], 0)
  r <- restriktor(fw, "x2 < 0", mix_weights = "none")
  f0 <- lm(y ~ x1 + x3, d, weights = w)
  expect_equal(unname(coef(r)[-3]), unname(coef(f0)), tolerance = 1e-8)
  expect_equal(as.numeric(logLik(r)), as.numeric(logLik(f0)), tolerance = 1e-8)
  # the information matrix of a glm, without the n x n weight matrix
  g <- glm(y ~ x1 + x2 + x3, data = d, weights = w)
  rg <- restriktor(g, mix_weights = "none")
  expect_equal(unname(solve(rg$information)), unname(vcov(g)), tolerance = 1e-8,
               ignore_attr = TRUE)
})

test_that("E-20: the restricted lm does not depend on the scale of the response", {
  r1 <- restriktor(fit_e, "x2 > 0; x1 < 0.1", se = "none", mix_weights = "none")
  for (k in c(1e-8, 1e6)) {
    dk <- d_e; dk$y <- dk$y * k
    rk <- restriktor(lm(y ~ x1 + x2 + x3, dk), paste("x2 > 0; x1 <", 0.1 * k), 
                     se = "none", mix_weights = "none", control = list(tol = 0))
    expect_equal(unname(coef(rk)) / k, unname(coef(r1)), tolerance = 1e-7)
  }
  # a perfect fit was reported as 'conflicting constraints'
  dp <- data.frame(x = 1:10, x2 = c(1, 3, 2, 5, 4, 7, 6, 9, 8, 10))
  dp$y <- 1 + 2 * dp$x - dp$x2
  fp <- lm(y ~ x + x2, dp)
  rp <- suppressWarnings(restriktor(fp, "x2 > 0", se = "none", mix_weights = "none"))
  expect_equal(unname(coef(rp)), unname(c(coef(lm(y ~ x, dp)), 0)), tolerance = 1e-8)
})


# --- E-12 / G-7 ---------------------------------------------------------------
test_that("E-12 / G-7: restriktor() does not change the RNG state of the user", {
  ref <- rng_ref()
  # parsing of text constraints
  expect_identical(rng_after(restriktor(fit_e, "x2 > 0", se = "none", mix_weights = "none")), ref)
  # chi-bar-square weights: pmvnorm (Monte Carlo for > 3 restrictions) and boot
  d <- d_e; d$x4 <- rnorm(n_e); d$x5 <- rnorm(n_e)
  f5 <- lm(y ~ x1 + x2 + x3 + x4 + x5, d)
  expect_identical(rng_after(restriktor(f5, "x1 > 0; x2 > 0; x3 > 0; x4 > 0; x5 > 0")), ref)
  ctrl <- list(mix_weights_bootstrap_limit = 2000, chunk_size = 1000)
  expect_identical(rng_after(restriktor(fit_e, "x2 > 0; x3 > 0", mix_weights = "boot",
                                        control = ctrl)), ref)
  expect_identical(rng_after(restriktor(fit_e, "x2 > 0; x3 > 0", mix_weights = "boot",
                                        seed = 3, control = ctrl)), ref)
  A <- rbind(c(0, 1), c(1, 1))
  expect_identical(rng_after(con_weights_boot(diag(2), A, 0L, R = 1000, seed = 1)), ref)
  expect_identical(rng_after(con_weights_boot(diag(2), A, 0L, R = 1000)), ref)
  # bootstrap standard errors with a seed: reproducible, RNG state untouched
  bs <- function() restriktor(fit_e, "x2 > 0", se = "boot.standard", B = 10, seed = 7,
                              mix_weights = "none")
  expect_identical(rng_after(r1 <- bs()), ref)
  set.seed(99); r2 <- bs()
  expect_identical(r1$bootout$t, r2$bootout$t)
  # ... and the same draws as set.seed(7) followed by a call without seed
  set.seed(7)
  r3 <- restriktor(fit_e, "x2 > 0", se = "boot.standard", B = 10, mix_weights = "none")
  expect_identical(r1$bootout$t, r3$bootout$t)
  # without a seed the bootstrap uses (and advances) the RNG of the user
  expect_false(identical(rng_after(restriktor(fit_e, "x2 > 0", se = "boot.standard", B = 10,
                                              mix_weights = "none")), ref))
  # no .Random.seed is left behind when there was none
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    rm(".Random.seed", envir = globalenv())
  }
  restriktor(fit_e, "x2 > 0", se = "none", mix_weights = "none")
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})


# --- E-13 ---------------------------------------------------------------------
test_that("E-13: no restrictions on the intercept for se = 'boot.model.based'", {
  msg <- "no restrictions on intercept"
  for (con in c(".Intercept. > 0", "2*.Intercept. > 0", ".Intercept. < 5", 
                "x1 > .Intercept.")) {
    expect_error(restriktor(fit_e, con, se = "boot.model.based", B = 5, 
                            mix_weights = "none"), msg, info = con)
  }
  fr <- MASS::rlm(y ~ x1 + x2 + x3, d_e, psi = MASS::psi.bisquare)
  expect_error(restriktor(fr, ".Intercept. > 0", se = "boot.model.based", B = 5, 
                          mix_weights = "none"), msg)
  # other restrictions, and models without an intercept, are fine
  expect_no_error(restriktor(fit_e, "x1 > 0", se = "boot.model.based", B = 5, 
                             mix_weights = "none"))
  f0 <- lm(y ~ -1 + x1 + x2, d_e)
  expect_no_error(restriktor(f0, "x1 > 0", se = "boot.model.based", B = 5, 
                             mix_weights = "none"))
})


# --- E-14 ---------------------------------------------------------------------
test_that("E-14: 'missing' and 'auxiliary' are checked for glm, rlm and mlm objects", {
  g <- glm(y ~ x1 + x2, data = d_e)
  fr <- MASS::rlm(y ~ x1 + x2, d_e, psi = MASS::psi.bisquare)
  fm <- lm(cbind(y, x3) ~ x1 + x2, d_e)
  for (f in list(g, fr, fm)) {
    expect_error(restriktor(f, missing = "bogus", mix_weights = "none"), "unknown")
    expect_error(restriktor(f, missing = "fiml", mix_weights = "none"), "only available")
    expect_error(restriktor(f, auxiliary = "x3", mix_weights = "none"), "auxiliary")
  }
  # the valid value is accepted (and not passed on)
  r0 <- restriktor(g, "x1 > 0", mix_weights = "none")
  r1 <- restriktor(g, "x1 > 0", mix_weights = "none", missing = "none")
  r2 <- restriktor(g, "x1 > 0", mix_weights = "none", missing = "listwise")
  expect_equal(coef(r1), coef(r0)); expect_equal(coef(r2), coef(r0))
  # unsupported classes: a readable message
  nb <- suppressWarnings(MASS::glm.nb(round(exp(y)) ~ x1, d_e))
  expect_error(restriktor(nb, "x1 > 0"), "objects of class .negbin. are not supported")
})


# --- E-15 ---------------------------------------------------------------------
test_that("E-15: the restrictions are kept in the order in which they were specified", {
  A <- rbind(c(0, 1, 0, 0), c(0, 0, 1, 0), c(0, 0, 0, 1))
  r <- restriktor(fit_e, A, rhs = c(-1, 0, 1), mix_weights = "none")
  expect_equal(r$constraints, A, ignore_attr = TRUE)
  expect_equal(r$rhs, c(-1, 0, 1))
  # duplicated rows: the one with the largest rhs is kept, in its place
  rrc <- remove_redundant_constraints(rbind(c(1, 0), c(0, 1), c(1, 0), c(1, 1)), 
                                      rhs = c(0, 5, 2, 1), meq = 0L)
  expect_equal(rrc$constraints, rbind(c(0, 1), c(1, 0), c(1, 1)))
  expect_equal(rrc$rhs, c(5, 2, 1))
  # equalities stay first
  rrc2 <- remove_redundant_constraints(rbind(c(1, 0), c(0, 1), c(1, 1)), 
                                       rhs = c(0, 1, 2), meq = 1L)
  expect_equal(rrc2$rhs, c(0, 1, 2)); expect_equal(rrc2$meq, 1L)
})


# --- E-16 ---------------------------------------------------------------------
test_that("E-16: logLik() is a 'logLik' object; coef() and model.matrix()", {
  r0 <- restriktor(fit_e, "x1 > -10")
  ll <- logLik(r0)
  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(ll), as.numeric(logLik(fit_e)), tolerance = 1e-10)
  expect_equal(attr(ll, "df"), attr(logLik(fit_e), "df"))
  expect_equal(attr(ll, "nobs"), n_e)
  expect_equal(AIC(r0), AIC(fit_e), tolerance = 1e-10)
  expect_equal(BIC(r0), BIC(fit_e), tolerance = 1e-10)
  expect_equal(coef(r0), coef(fit_e), tolerance = 1e-10)
  expect_identical(unname(model.matrix(r0)), unname(model.matrix(fit_e)))
  # an equality restriction is one parameter less
  re <- restriktor(fit_e, "x2 == 0")
  f0 <- lm(y ~ x1 + x3, d_e)
  expect_equal(attr(logLik(re), "df"), attr(logLik(f0), "df"))
  expect_equal(AIC(re), AIC(f0), tolerance = 1e-8)
  # glm without a dispersion parameter
  set.seed(4); d <- d_e; d$yp <- rpois(n_e, exp(.2 * d$x1))
  gp <- glm(yp ~ x1 + x2, poisson, d)
  expect_equal(AIC(restriktor(gp)), AIC(gp), tolerance = 1e-8)
})


# --- E-17 / E-18 --------------------------------------------------------------
test_that("E-17 / E-18: messages", {
  r <- restriktor(fit_e, "x2 > 0")
  # no empty message on print
  expect_silent(invisible(capture.output(print(r))))
  expect_silent(invisible(capture.output(print(summary(r)))))
  expect_error(summary(r, goric = "bic"), "'goric' must be one of")
  # the message about the bootstrapped weights is still shown
  rr <- restriktor(fit_e, "-1 < x1 < 1; x2 < 0", se = "none", 
                   control = list(mix_weights_bootstrap_limit = 1000, chunk_size = 500))
  expect_message(invisible(capture.output(print(rr))), "not full row-rank")
  # english error messages of coef()
  r$b.unrestr <- NULL
  expect_error(coef(r, which = "unrestr"), "has no element")
  out <- capture.output(print(summary(restriktor(fit_e, "x2 > 0"), goric = "gorica")))
  expect_true(any(grepl("criterion approximation", out)))
})


# --- E-19 ---------------------------------------------------------------------
test_that("E-19: 'se', 'neq', 'rhs' and the constraint matrix are validated", {
  A <- rbind(c(0, 1, 0, 0), c(0, 0, 1, 0), c(0, 0, 0, 1))
  expect_error(restriktor(fit_e, A, neq = -1), "'neq' must be")
  expect_error(restriktor(fit_e, A, neq = 1.5), "'neq' must be")
  expect_error(restriktor(fit_e, A, neq = c(1, 2)), "'neq' must be")
  expect_error(restriktor(fit_e, A, rhs = c(0, 0)), "'rhs' must be")
  expect_error(restriktor(fit_e, A, rhs = c(0, NA, 0)), "'rhs' must be")
  expect_error(restriktor(fit_e, rbind(c(0, NA, 0, 0))), "missing values")
  expect_error(restriktor(fit_e, A, se = c("HC0", "HC1")), "'se' must be a single")
  expect_error(restriktor(fit_e, A, se = TRUE), "'se' must be a single")
  expect_error(restriktor(fit_e, A, neq = 4), "cannot exceed")
  expect_no_error(restriktor(fit_e, A, neq = 1, rhs = c(0, -1, -1), mix_weights = "none"))
})


# --- E-21 ---------------------------------------------------------------------
test_that("E-21: missing = 'fiml' detects that the data have changed since the fit", {
  dm <- d_e; dm$x1[c(2, 9, 17)] <- NA
  f <- lm(y ~ x1 + x2 + x3, dm)
  expect_no_error(restriktor(f, "x2 < 0", missing = "fiml", mix_weights = "none"))
  dm$y <- dm$y * 100
  expect_error(restriktor(f, "x2 < 0", missing = "fiml", mix_weights = "none"),
               "changed since the model was fitted")
})


# --- E-24 / E-25 --------------------------------------------------------------
test_that("E-24: all timings are stored", {
  r <- restriktor(fit_e, "x2 > 0")
  expect_true(all(c("preparation", "constraints", "optim", "standard.error", 
                    "mix_weights", "total") %in% names(r$timing)))
})

test_that("E-25: coef() of an mlm with defined parameters", {
  d <- d_e; d$y2 <- .5 * d$y + d$x3
  fm <- lm(cbind(y1 = y, y2 = y2) ~ x1 + x2, d)
  rm1 <- restriktor(fm, "d := y1.x1 - y2.x1; d > 0", mix_weights = "none")
  cf <- coef(rm1)
  expect_equal(dim(cf), c(3L, 2L))
  expect_equal(unclass(cf)[, ], rm1$b.restr[, ], ignore_attr = TRUE)
  expect_equal(unname(attr(cf, "defined")), cf["x1", "y1"] - cf["x1", "y2"], 
               tolerance = 1e-10, ignore_attr = TRUE)
  expect_output(print(rm1), "Coefficients")
  # without defined parameters: the plain matrix
  expect_null(attr(coef(restriktor(fm, "y1.x1 > 0", mix_weights = "none")), "defined"))
})
