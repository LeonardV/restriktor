# Regression tests for the second round of changes after the December 2026
# audit (decisions of the package owner after the fix report).

quiet_R2 <- function(expr) suppressWarnings(suppressMessages(expr))

set.seed(101)
d_R2 <- data.frame(x1 = rnorm(60), x2 = rnorm(60), g = gl(3, 20))
d_R2$y <- 1 + 0.3 * d_R2$x1 + 0.1 * d_R2$x2 + rnorm(60)
fit_R2 <- lm(y ~ x1 + x2, d_R2)


# --- bootstrap p-value of conTest(): (1 + s) / (1 + R) ---------------------------
test_that("conTest() bootstrap p-values are (1 + s) / (1 + R), as in bootstrapD(), and never zero", {
  skip_on_cran()
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  r <- restriktor(fit_R2, "x1 > 0; x2 > 0")
  for (bt in c("parametric", "model.based")) {
    for (tp in c("A", "B", "global")) {
      z <- conTest(r, type = tp, boot = bt, R = 9, seed = 3)
      tb <- attr(z$pvalue, "Ts.boot")
      expect_equal(as.numeric(z$pvalue), (1 + sum(tb >= z$Ts)) / (1 + length(tb)),
                   tolerance = 1e-12, info = paste(bt, tp))
      expect_gte(as.numeric(z$pvalue), 1 / 10)
    }
  }
  # a statistic that is larger than all bootstrap statistics: 1 / (1 + R), not 0
  d2 <- d_R2; d2$y <- 1 + 3 * d2$x1 + rnorm(60, sd = 0.1)
  r2 <- restriktor(lm(y ~ x1 + x2, d2), "x1 > 0")
  z <- conTest(r2, type = "A", boot = "parametric", R = 19, seed = 3)
  expect_equal(as.numeric(z$pvalue), 1 / 20, tolerance = 1e-12)
  # equality restrictions only (conTest_ceq)
  e <- conTest(fit_R2, "x1 == 0; x2 == 0", boot = "parametric", R = 19, seed = 3)
  tb <- attr(e$pvalue, "Ts.boot")
  expect_equal(as.numeric(e$pvalue), (1 + sum(tb >= e$Ts)) / (1 + length(tb)), tolerance = 1e-12)
  # failed draws: R is the number of successful draws
  badgen <- function(n) if (runif(1) < .5) rep(NA_real_, n) else rnorm(n)
  expect_warning(z <- conTest(r, type = "A", boot = "parametric", R = 20,
                              p.distr = badgen, seed = 100), "bootstrap draws were successful")
  tb <- attr(z$pvalue, "Ts.boot")
  expect_lt(length(tb), 20)
  expect_equal(attr(z$pvalue, "R"), length(tb))
  expect_equal(as.numeric(z$pvalue), (1 + sum(tb >= z$Ts)) / (1 + length(tb)), tolerance = 1e-12)
})


# --- goric() does not change the RNG stream of the user ---------------------------
test_that("goric() leaves the RNG state of the user unchanged (all types of input)", {
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  fit <- lm(y ~ 0 + g, d_R2)
  est <- coef(fit); V <- vcov(fit)
  H <- list(H1 = "g1 < g2 < g3")
  frlm <- MASS::rlm(y ~ 0 + g, d_R2, method = "MM")
  set.seed(9); yts <- arima.sim(list(ar = c(0.5, 0.2)), 120)
  calls <- list(
    lm_pmvnorm   = quote(goric(fit, hypotheses = H)),
    lm_boot      = quote(goric(fit, hypotheses = H, mix_weights = "boot",
                               control = list(mix_weights_bootstrap_limit = 500))),
    lm_CI        = quote(goric(fit, hypotheses = H, CI = TRUE, CI_B = 30)),
    est_pmvnorm  = quote(goric(est, VCOV = V, hypotheses = H, type = "gorica")),
    est_boot     = quote(goric(est, VCOV = V, hypotheses = H, type = "gorica", mix_weights = "boot",
                               control = list(mix_weights_bootstrap_limit = 500))),
    est_boot_CI  = quote(goric(est, VCOV = V, hypotheses = H, type = "gorica", mix_weights = "boot",
                               control = list(mix_weights_bootstrap_limit = 500), CI = TRUE, CI_B = 30)),
    # rlm: the starting values of the MM-estimator are based on random subsamples
    rlm          = quote(goric(frlm, hypotheses = H)),
    glm          = quote(goric(glm(y ~ 0 + g, data = d_R2), hypotheses = H)),
    arima        = quote(goric(arima(yts, c(2, 0, 0)), hypotheses = list(H1 = "ar1 > ar2 > 0")))
  )
  for (nm in names(calls)) {
    set.seed(123); s0 <- .Random.seed
    r1 <- quiet_R2(eval(calls[[nm]]))
    expect_identical(.Random.seed, s0, info = nm)
    # the next random number of the user does not depend on the goric() call
    expect_identical(runif(1), {set.seed(123); runif(1)}, info = nm)
  }
  # also after an error
  set.seed(123); s0 <- .Random.seed
  expect_error(quiet_R2(goric(frlm, hypotheses = list(H1 = "nonexistent > 0"))))
  expect_identical(.Random.seed, s0)
  # also when there is no .Random.seed yet
  if (exists(".Random.seed", envir = globalenv())) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    rm(".Random.seed", envir = globalenv())
  }
  quiet_R2(goric(frlm, hypotheses = H))
  expect_false(exists(".Random.seed", envir = globalenv()))
  set.seed(1)
})

test_that("goric.lavaan() called directly leaves the RNG state of the user unchanged", {
  skip_if_not_installed("lavaan")
  m <- lavaan::sem("y ~ b1*x1 + b2*x2", d_R2)
  set.seed(123); s0 <- .Random.seed
  r <- quiet_R2(goric.lavaan(m, hypotheses = list(H1 = "b1 > b2"), mix_weights = "boot",
                             control = list(mix_weights_bootstrap_limit = 500)))
  expect_s3_class(r, "con_goric")
  expect_identical(.Random.seed, s0)
})

test_that("goric(): results depend on the RNG state at entry; repeated calls are identical", {
  fit <- lm(y ~ 0 + g, d_R2)
  H <- list(H1 = "g1 < g2 < g3")
  ctrl <- list(mix_weights_bootstrap_limit = 500)
  set.seed(1)
  a1 <- quiet_R2(goric(fit, hypotheses = H, mix_weights = "boot", control = ctrl))
  a2 <- quiet_R2(goric(fit, hypotheses = H, mix_weights = "boot", control = ctrl))
  # (the state is not advanced: the repeated call uses the same random numbers)
  expect_identical(a1$result, a2$result)
  set.seed(2)
  b <- quiet_R2(goric(fit, hypotheses = H, mix_weights = "boot", control = ctrl))
  expect_false(identical(a1$result$penalty, b$result$penalty))
  # with 'seed' the results do not depend on the state
  c1 <- quiet_R2(goric(fit, hypotheses = H, mix_weights = "boot", control = ctrl, seed = 5))
  set.seed(77)
  c2 <- quiet_R2(goric(fit, hypotheses = H, mix_weights = "boot", control = ctrl, seed = 5))
  expect_identical(c1$result, c2$result)
})

test_that("benchmark(seed = ) results are unchanged by the RNG convention of goric()", {
  skip_on_cran()
  # Reference values computed with restriktor 0.7 before goric() restored the
  # RNG state (commit 54638bf). benchmark() calls goric() within its seeded 
  # simulation (via the internal goric_keep_rng()), so its results for a given
  # seed must not depend on that convention.
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  set.seed(1); n <- 20
  d <- data.frame(g = factor(rep(1:5, each = n)))
  d$y <- rnorm(5 * n) + c(0, .2, .4, .6, .8)[d$g]
  g1 <- quiet_R2(goric(lm(y ~ 0 + g, d), hypotheses = list(H1 = "g1 < g2 < g3 < g4 < g5"),
                       comparison = "complement"))
  set.seed(42); s0 <- .Random.seed
  bm <- quiet_R2(benchmark(g1, model_type = "asymp", iter = 15, seed = 123))
  expect_identical(.Random.seed, s0)
  expect_equal(unname(sapply(bm$combined_values$gw_combined, mean)),
               c(0.78944746785239717, 0.89109540895959216), tolerance = 1e-12)
  expect_equal(unname(sapply(bm$combined_values$rlw_combined, mean)),
               c(0.49194799014272661, 0.7081864565949223), tolerance = 1e-12)
})


# --- summary(): label of the residuals of a weighted model -----------------------
test_that("summary.restriktor: residuals of a weighted lm/rlm are labelled 'Residuals:'", {
  d <- d_R2; d$w <- rep(c(1, 2, 4), 20)
  fw <- lm(y ~ x1 + x2, d, weights = w)
  r <- restriktor(fw, "x1 > 0", mix_weights = "none")
  s <- summary(r)
  out <- capture.output(print(s))
  expect_true(any(out == "Residuals:"))
  expect_false(any(grepl("Weighted Residuals", out)))
  # the values are the unweighted residuals of the restricted model
  expect_equal(unname(s$residuals), unname(d$y - as.vector(model.matrix(fw) %*% coef(r))),
               tolerance = 1e-10)
  fr <- MASS::rlm(y ~ x1 + x2, d, weights = w, method = "MM")
  out <- capture.output(print(summary(restriktor(fr, "x1 > 0", mix_weights = "none"))))
  expect_true(any(out == "Residuals:"))
  expect_false(any(grepl("Weighted Residuals", out)))
  # unweighted lm: unchanged
  out <- capture.output(print(summary(restriktor(fit_R2, "x1 > 0", mix_weights = "none"))))
  expect_true(any(out == "Residuals:"))
})


# --- plot.benchmark(): invalid combinations of arguments ----------------------------
test_that("plot(<benchmark>): log_scale = TRUE with output_type = 'ld' gives an informative error", {
  skip_if_not_installed("ggplot2")
  set.seed(1); n <- 20
  d <- data.frame(g = factor(rep(1:3, each = n)))
  d$y <- rnorm(3 * n) + c(0, .3, .6)[d$g]
  g1 <- quiet_R2(goric(lm(y ~ 0 + g, d), hypotheses = list(H1 = "g1 < g2 < g3"),
                       comparison = "complement"))
  bm <- quiet_R2(benchmark(g1, iter = 10, seed = 1))
  expect_error(plot(bm, output_type = "ld", log_scale = TRUE),
               "restriktor ERROR: log_scale = TRUE cannot be used with output_type = \"ld\"")
  expect_s3_class(plot(bm, output_type = "ld"), "benchmark_plot")
  for (ot in c("rgw", "rlw", "gw")) {
    expect_s3_class(plot(bm, output_type = ot, log_scale = TRUE), "benchmark_plot")
  }
  expect_error(plot(bm, log_scale = "yes"), "'log_scale' should be TRUE or FALSE")
  expect_error(plot(bm, log_scale = NA), "'log_scale' should be TRUE or FALSE")
  expect_error(plot(bm, log_scale = c(TRUE, FALSE)), "'log_scale' should be TRUE or FALSE")
  expect_error(plot(bm, distr_grid = "yes"), "'distr_grid' should be TRUE or FALSE")
})


# --- rlm with case weights: residual degrees of freedom ----------------------------
test_that("rlm with wt.method = 'case' gives the same tests as the fit on the replicated rows", {
  d <- d_R2; d$w <- rep(1:3, 20)
  drep <- d[rep(seq_len(nrow(d)), d$w), ]
  frep <- MASS::rlm(y ~ x1 + x2, drep, psi = MASS::psi.bisquare)
  wm <- "case"
  fits <- list(
    literal  = MASS::rlm(y ~ x1 + x2, d, weights = w, wt.method = "case", psi = MASS::psi.bisquare),
    # (summary.rlm() does not recognise these two as case weights)
    variable = MASS::rlm(y ~ x1 + x2, d, weights = w, wt.method = wm, psi = MASS::psi.bisquare),
    abbrev   = MASS::rlm(y ~ x1 + x2, d, weights = w, wt.method = "c", psi = MASS::psi.bisquare))
  con <- "x1 > 0; x2 > 0"
  rrep <- restriktor(frep, con)
  expect_equal(rrep$df.residual, sum(d$w) - 3)
  for (nm in names(fits)) {
    rw <- restriktor(fits[[nm]], con)
    expect_equal(rw$df.residual, sum(d$w) - 3, info = nm)
    expect_equal(coef(rw), coef(rrep), tolerance = 1e-8, info = nm)
    expect_equal(unname(summary(rw)$coefficients), unname(summary(rrep)$coefficients),
                 tolerance = 1e-6, info = nm)
    # (all tests for the fit with wt.method via a variable; else the F-test)
    for (ty in c("A", "B", "global")) {
      for (te in if (nm == "variable") c("F", "Wald", "score") else "F") {
        a <- conTest(rw, type = ty, test = te); b <- conTest(rrep, type = ty, test = te)
        expect_equal(a$Ts, b$Ts, tolerance = 1e-6, info = paste(nm, ty, te))
        expect_equal(as.numeric(a$pvalue), as.numeric(b$pvalue), tolerance = 1e-6, info = paste(nm, ty, te))
        expect_equal(a$df.residual, b$df.residual, info = paste(nm, ty, te))
      }
    }
    e1 <- conTest(fits[[nm]], "x1 == 0"); e2 <- conTest(frep, "x1 == 0")
    expect_equal(as.numeric(e1$pvalue), as.numeric(e2$pvalue), tolerance = 1e-6, info = nm)
  }
  # inverse-variance weights (default): n - p
  fi <- MASS::rlm(y ~ x1 + x2, d, weights = w, psi = MASS::psi.bisquare)
  expect_equal(restriktor(fi, con)$df.residual, nrow(d) - 3)
})


# --- rlm without intercept: all parameters equality-constrained in the null model ----
test_that("rlm without intercept: global test and tests with all parameters equality-constrained", {
  set.seed(4)
  f0 <- MASS::rlm(y ~ 0 + x1 + x2, d_R2, method = "MM")
  fl <- lm(y ~ 0 + x1 + x2, d_R2)
  r0 <- restriktor(f0, "x1 > 0; x2 > 0")
  rl <- restriktor(fl, "x1 > 0; x2 > 0")
  for (te in c("F", "Wald", "score")) {
    g <- conTest(r0, type = "global", test = te)
    expect_true(is.finite(g$Ts) && g$Ts >= 0, info = te)
    expect_true(g$pvalue >= 0 && g$pvalue <= 1, info = te)
    a <- conTest(r0, type = "A", test = te)
    expect_equal(a$Ts, g$Ts, tolerance = 1e-8, info = te)   # the same null model here
    e <- conTest(f0, "x1 == 0; x2 == 0", test = te)
    expect_true(is.finite(e$Ts) && e$Ts >= 0, info = te)
    expect_true(is.finite(conTest(restriktor(f0, "x1 == 0; x2 > 0"), type = "A", test = te)$Ts), info = te)
  }
  # normal errors: the robust F-bar statistic is close to that of the lm
  expect_equal(conTest(r0, type = "global", test = "F")$Ts, conTest(rl, type = "global")$Ts,
               tolerance = 0.25)
  # the starting value of the scale solves the S-estimating equation
  y <- d_R2$y
  s <- restriktor:::con_rlm_s_scale(y, k0 = 1.54764)
  u <- pmin((y / s / 1.54764)^2, 1)
  expect_equal(mean(3 * u - 3 * u^2 + u^3), 0.5, tolerance = 1e-8)
  expect_error(restriktor:::con_rlm_s_scale(rep(0, 10)), "scale is zero")
})


# --- con_weights_boot(): missing values in VCOV -----------------------------------------
test_that("con_weights_boot(): missing or infinite values in VCOV or Amat give an informative error", {
  A <- rbind(c(1, -1, 0), c(0, 1, -1))
  for (bad in list(NA_real_, NaN, Inf)) {
    V <- diag(3); V[1, 1] <- bad
    expect_error(con_weights_boot(V, A, 0L, R = 100), "restriktor ERROR: VCOV contains missing")
  }
  A1 <- A; A1[1, 1] <- NA
  expect_error(con_weights_boot(diag(3), A1, 0L, R = 100), "restriktor ERROR: Amat contains missing")
})

test_that("summary(bty = 'bca') with fewer bootstrap draws than observations gives an informative error", {
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  d <- d_R2[1:30, ]
  f <- lm(y ~ x1 + x2, d)
  r <- restriktor(f, "x1 > 0", se = "boot.standard", B = 20, seed = 1, mix_weights = "none")
  expect_error(summary(r, bty = "bca"), "restriktor ERROR: the BCa confidence intervals")
  expect_s3_class(suppressWarnings(summary(r, bty = "perc")), "summary.restriktor")
  r2 <- restriktor(f, "x1 > 0", se = "boot.standard", B = 40, seed = 1, mix_weights = "none")
  expect_s3_class(suppressWarnings(summary(r2, bty = "bca")), "summary.restriktor")
})


# --- mlm: the QP does not depend on the scale of the predictors and responses ---------
test_that("mlm: restricted estimates and tests are invariant to the scale of predictors and responses", {
  set.seed(11); n <- 80
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y1 <- 1 + .3 * d$x1 - .1 * d$x2 + rnorm(n)
  d$y2 <- .5 + .2 * d$x1 + .4 * d$x2 + .5 * d$y1 + rnorm(n)
  con <- "y1.x2 > 0; y2.x1 > y2.x2"
  r <- restriktor(lm(cbind(y1, y2) ~ x1 + x2, d), con)
  # reference values of restriktor 0.7 before the rescaling (commit 54638bf)
  expect_equal(as.numeric(logLik(r)), -221.04693254, tolerance = 1e-9)
  expect_equal(conTest(r, type = "B")$Ts, 8.4110541, tolerance = 1e-7)
  expect_equal(conTest(r, type = "global")$Ts, 21.776528, tolerance = 1e-7)
  tsB <- conTest(r, type = "B")$Ts; tsG <- conTest(r, type = "global")$Ts
  # (type A with restrictions that are not active in the sample)
  conA <- "y1.x1 > 0; y2.x2 > 0"
  tsA <- conTest(restriktor(lm(cbind(y1, y2) ~ x1 + x2, d), conA), type = "A")$Ts
  expect_equal(tsA, 14.702382, tolerance = 1e-7)
  # x1 * kx, y1 * ky: the coefficients change by known factors
  for (kx in c(1e-6, 1e6)) {
    for (ky in c(1e-6, 1e6)) {
      info <- paste("kx", kx, "ky", ky)
      d2 <- d; d2$x1 <- d$x1 * kx; d2$y1 <- d$y1 * ky
      # (before: 'constraints are conflicting' for, e.g., kx = 1e6 or ky = 1e-6)
      con2 <- paste0("y1.x2 > 0; ", format(kx, scientific = TRUE), " * y2.x1 > y2.x2")
      r2 <- restriktor(lm(cbind(y1, y2) ~ x1 + x2, d2), con2)
      fac <- cbind(c(ky, ky / kx, ky), c(1, 1 / kx, 1))
      expect_equal(unname(coef(r2)), unname(coef(r)) * fac, tolerance = 1e-7, info = info)
      expect_equal(conTest(r2, type = "B")$Ts, tsB, tolerance = 1e-6, info = info)
      expect_equal(conTest(r2, type = "global")$Ts, tsG, tolerance = 1e-6, info = info)
      rA <- restriktor(lm(cbind(y1, y2) ~ x1 + x2, d2), conA)
      expect_equal(conTest(rA, type = "A")$Ts, tsA, tolerance = 1e-6, info = info)
    }
  }
})


test_that("lm/mlm tests: a very small coefficient of the null model is not set to zero", {
  # y * k and x2 / k: the coefficient of x2 is of the order k^2. The estimates 
  # of the null model were set to zero when smaller than sqrt(.Machine$double.eps) 
  # in absolute value, which changed the type A statistic (here from 0 to 5.8).
  set.seed(11); n <- 80
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y1 <- 1 + .1 * d$x1 + .4 * d$x2 + rnorm(n)
  d$y2 <- rnorm(n) + .2 * d$x1 + .3 * d$x2
  ref  <- restriktor(lm(y1 ~ x1 + x2, d), "x1 > 0")
  refm <- restriktor(lm(cbind(y1, y2) ~ x1 + x2, d), "y1.x1 > 0; y2.x1 > 0")
  for (k in c(1e-4, 1e-6)) {
    d2 <- d; d2$y1 <- d$y1 * k; d2$y2 <- d$y2 * k; d2$x2 <- d$x2 / k
    r <- restriktor(lm(y1 ~ x1 + x2, d2), "x1 > 0")
    for (ty in c("A", "B", "global")) {
      expect_equal(conTest(r, type = ty)$Ts, conTest(ref, type = ty)$Ts, tolerance = 1e-6,
                   info = paste("lm", k, ty))
    }
    rm <- restriktor(lm(cbind(y1, y2) ~ x1 + x2, d2), "y1.x1 > 0; y2.x1 > 0")
    for (ty in c("A", "B", "global")) {
      expect_equal(conTest(rm, type = ty)$Ts, conTest(refm, type = ty)$Ts, tolerance = 1e-6,
                   info = paste("mlm", k, ty))
    }
  }
})
