# Regression tests for the findings of the external code review of
# restriktor 0.7 (December 2026, master aa253c5).

# --- 1: redundant restrictions and the degrees of freedom ---------------------
set.seed(1)
n_r <- 20
d_r <- data.frame(g = factor(rep(c("g1", "g2", "g3"), each = n_r)))
d_r$y <- rnorm(3 * n_r, mean = c(0, 0.25, 0.55)[d_r$g])
fit_r <- lm(y ~ -1 + g, d_r)

test_that("1: a redundant inequality does not change the type A, type B and joint p-values", {
  skip_on_cran()
  r2 <- restriktor(fit_r, constraints = "gg1 < gg2; gg2 < gg3", seed = 3)
  r3 <- suppressWarnings(
    restriktor(fit_r, constraints = "gg1 < gg2; gg2 < gg3; gg1 < gg3", seed = 3))
  # (equal group sizes: the exact weights are 1/3, 1/2, 1/6)
  for (ty in c("A", "B")) {
    p2 <- conTest(r2, type = ty)$pvalue
    p3 <- conTest(r3, type = ty)$pvalue
    expect_equal(as.numeric(p3), as.numeric(p2), tolerance = 0.01)
  }
  a3 <- conTest(r3, type = "A")$pvalue
  expect_equal(attr(a3, "df.bar"), 0:2)
  j2 <- iht_joint(r2)
  j3 <- iht_joint(r3)
  expect_length(j3$wt.bar, 3L)
  expect_identical(j3$decision, j2$decision)
})

test_that("1: more restrictions than parameters do not give an indexing error", {
  skip_on_cran()
  set.seed(1)
  n <- 40
  dd <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  dd$y <- .3 * dd$x1 + .3 * dd$x2 + rnorm(n)
  f <- lm(y ~ -1 + x1 + x2, dd)
  r4 <- suppressWarnings(
    restriktor(f, constraints = "x1 > 0; x2 > 0; x1 + x2 > 0; x1 + 2*x2 > 0", seed = 1))
  r2 <- restriktor(f, constraints = "x1 > 0; x2 > 0")
  # the two extra restrictions are implied by the first two
  expect_equal(as.numeric(conTest(r4, type = "A")$pvalue),
               as.numeric(conTest(r2, type = "A")$pvalue), tolerance = 0.01)
  expect_no_error(conTest(r4, type = "B"))
  expect_no_error(iht_joint(r4))
})

test_that("1: con_wt_bar_align() uses the rank of Amat", {
  wt <- structure(c(0, 1/3, 1/2, 1/6), method = "boot")
  A3 <- rbind(c(-1, 1, 0), c(0, -1, 1), c(-1, 0, 1))
  out <- restriktor:::con_wt_bar_align(wt, A3, 0L)
  expect_equal(as.numeric(out), c(1/3, 1/2, 1/6))
  expect_equal(attr(out, "rank.Amat"), 2L)
  # full row-rank pmvnorm weights are left as they are
  wt2 <- structure(c(1/3, 1/2, 1/6), method = "pmvnorm")
  out2 <- restriktor:::con_wt_bar_align(wt2, A3[1:2, ], 0L)
  expect_equal(as.numeric(out2), c(1/3, 1/2, 1/6))
})


# --- 2: offset in the parametric bootstrap ------------------------------------
test_that("2: the parametric bootstrap p-value does not depend on an offset", {
  skip_on_cran()
  set.seed(5)
  n <- 40
  x <- rnorm(n)
  y <- 0.15 * x + rnorm(n)
  dd <- data.frame(x, y, y2 = y + 5 * x, o = 5 * x)
  f1 <- lm(y ~ x, dd)
  f2 <- lm(y2 ~ x, dd, offset = o)
  r1 <- restriktor(f1, constraints = "x > 0")
  r2 <- restriktor(f2, constraints = "x > 0")
  for (ty in c("A", "B")) {
    c1 <- conTest(r1, type = ty, boot = "parametric", R = 99, seed = 12)
    c2 <- conTest(r2, type = ty, boot = "parametric", R = 99, seed = 12)
    expect_equal(c2$Ts, c1$Ts)
    expect_equal(as.numeric(c2$pvalue), as.numeric(c1$pvalue))
  }
  # with a non-zero rhs (relocated cone)
  r1 <- restriktor(f1, constraints = "x > 0.1")
  r2 <- restriktor(f2, constraints = "x > 0.1")
  c1 <- conTest(r1, type = "A", boot = "parametric", R = 99, seed = 12)
  c2 <- conTest(r2, type = "A", boot = "parametric", R = 99, seed = 12)
  expect_equal(as.numeric(c2$pvalue), as.numeric(c1$pvalue))
})


# --- 3 and 6: weights in the score test (zero weights, na.exclude) ------------
test_that("3: observations with weight zero do not change the score test", {
  set.seed(7)
  n <- 25
  d1 <- data.frame(x = rnorm(n), w = runif(n, .5, 2))
  d1$y <- 0.3 * d1$x + rnorm(n)
  d2 <- rbind(d1, data.frame(x = rnorm(25), y = rnorm(25), w = 0))
  r1 <- restriktor(lm(y ~ x, d1, weights = w), constraints = "x > 0")
  r2 <- restriktor(lm(y ~ x, d2, weights = w), constraints = "x > 0")
  for (ty in c("A", "B", "global")) {
    expect_equal(conTest(r2, type = ty, test = "score")$Ts,
                 conTest(r1, type = ty, test = "score")$Ts)
  }
})

test_that("6: a weighted lm with na.exclude gives the same tests as with na.omit", {
  set.seed(7)
  dd <- data.frame(x = rnorm(50), w = runif(50, .5, 2))
  dd$y <- .3 * dd$x + rnorm(50)
  dd$y[5] <- NA
  r_om <- restriktor(lm(y ~ x, dd, weights = w, na.action = na.omit), constraints = "x > 0")
  r_ex <- restriktor(lm(y ~ x, dd, weights = w, na.action = na.exclude), constraints = "x > 0")
  for (t in c("F", "LRT", "score")) {
    for (ty in c("A", "B")) {
      c_om <- conTest(r_om, type = ty, test = t)
      c_ex <- expect_silent(conTest(r_ex, type = ty, test = t))
      expect_equal(c_ex$Ts, c_om$Ts)
      expect_equal(as.numeric(c_ex$pvalue), as.numeric(c_om$pvalue))
    }
  }
})


# --- 4: abs() range restriction with a constant expression ---------------------
set.seed(2)
n_a <- 30
d_a <- data.frame(g = factor(rep(c("A", "B"), each = n_a)))
d_a$y <- rnorm(2 * n_a, c(0, .1)[d_a$g])
fit_a <- lm(y ~ g, d_a)

test_that("4: abs() with a constant expression as bound gives two inequalities", {
  ref <- suppressMessages(goric(fit_a, hypotheses = list(H1 = "-0.2*sd < gB < 0.2*sd"),
                                comparison = "complement"))
  b <- 0.2 * sigma(fit_a)
  for (h in c("abs(gB) < 0.2*sd", "0.2*sd > abs(gB)",
              sprintf("abs(gB) < (%.15f)", b), sprintf("abs(gB) < %.15f*1", b))) {
    g <- suppressMessages(goric(fit_a, hypotheses = list(H1 = h), comparison = "complement"))
    expect_equal(g$result$penalty, ref$result$penalty, info = h)
    expect_equal(g$result$goric.weights, ref$result$goric.weights, tolerance = 1e-6, info = h)
  }
  expect_message(goric(fit_a, hypotheses = list(H1 = "abs(gB) < (0.2)"),
                       comparison = "complement"),
                 "range restriction with abs")
})

test_that("4: con_constant_value() only accepts numbers and arithmetic", {
  ccv <- restriktor:::con_constant_value
  expect_equal(ccv("0.2*1.5"), 0.3)
  expect_equal(ccv("(0.2)"), 0.2)
  expect_equal(ccv("-(1+2)/4"), -0.75)
  expect_equal(ccv("2^2"), 4)
  expect_null(ccv("gB"))
  expect_null(ccv("0.2*sd"))
  expect_null(ccv("exp(1)"))
  expect_null(ccv("pi"))
  expect_null(ccv("1/0"))
  expect_null(ccv("0.2*"))
  # a negative bound is not a range restriction
  expect_false(attr(restriktor:::rewrite_abs_range("abs(gB)<(0-0.2)"), "abs_range"))
})


# --- 5: Heq with an abs() range restriction ------------------------------------
test_that("5: Heq = TRUE gives the range error for an abs() range restriction", {
  for (h in c("abs(gB) < 0.2", "abs(gB) < 0.2*sd", "gB > 0; abs(gB) < 0.2")) {
    expect_error(suppressMessages(goric(fit_a, hypotheses = list(H1 = h),
                                        comparison = "complement", Heq = TRUE)),
                 "range restriction", info = h)
  }
  # a one-sided abs() restriction is not a range restriction
  expect_no_error(suppressMessages(goric(fit_a, hypotheses = list(H1 = "abs(gB) > 0.2"),
                                         comparison = "complement", Heq = TRUE)))
})


# --- 8: evSyn() with a zero prior weight and large IC differences --------------
test_that("8: evSyn() gives no NaN with a zero prior weight", {
  IC <- list(c(H1 = 12, H2 = 1012), c(H1 = 12, H2 = 1012))
  e <- evSyn(IC, priorICweights = c(0, 1), hypo_names = c("H1", "H2"))
  cw <- e$Cumulative_GORICA_weights
  expect_false(anyNA(cw))
  expect_equal(unname(cw[nrow(cw), ]), c(0, 1))
  LL <- list(c(H1 = -1, H2 = -501), c(H1 = -1, H2 = -501))
  PT <- list(c(H1 = 2, H2 = 2), c(H1 = 2, H2 = 2))
  e2 <- evSyn(LL, PT = PT, priorICweights = c(0, 1), hypo_names = c("H1", "H2"))
  expect_false(anyNA(e2$Cumulative_GORICA_weights))
})


# --- review of PR #54 -------------------------------------------------------------
test_that("PR54-1: the rank of Amat does not depend on the scale of a restriction", {
  expect_equal(restriktor:::con_rank_Amat(rbind(c(1, 0), c(1e8, 1e8))), 2L)
  expect_equal(restriktor:::con_rank_Amat(rbind(c(1, 0), c(1e-8, 1e-8))), 2L)
  expect_equal(restriktor:::con_rank_Amat(rbind(c(1, 0), c(1e8, 0))), 1L)
  set.seed(4)
  n <- 50
  dd <- data.frame(x = rnorm(n), z = rnorm(n))
  dd$y <- .25 * dd$x + .1 * dd$z + rnorm(n)
  f <- lm(y ~ -1 + x + z, dd)
  r1 <- restriktor(f, constraints = "x > 0; x + z > 0")
  for (h in c("x > 0; 1e8*x + 1e8*z > 0", "x > 0; 1e-8*x + 1e-8*z > 0")) {
    r2 <- expect_silent(restriktor(f, constraints = h))
    for (ty in c("A", "B", "global")) {
      expect_equal(as.numeric(conTest(r2, type = ty)$pvalue),
                   as.numeric(conTest(r1, type = ty)$pvalue), info = paste(h, ty))
    }
  }
})

test_that("PR54-2: redundant restrictions do not change the global test", {
  skip_on_cran()
  set.seed(1)
  n <- 40
  dd <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  dd$y <- .2 * dd$x1 + .2 * dd$x2 + rnorm(n)
  f <- lm(y ~ x1 + x2 + x3, dd)
  r2 <- restriktor(f, constraints = "x1 > 0; x2 > 0")
  for (h in c("x1 > 0; x2 > 0; x1 + x2 > 0", 
              "x1 > 0; x2 > 0; x1 + x2 > 0; x1 + 2*x2 > 0; 2*x1 + x2 > 0")) {
    r3 <- suppressWarnings(restriktor(f, constraints = h, seed = 3))
    for (t in c("F", "LRT", "score")) {
      c2 <- conTest(r2, type = "global", test = t)
      c3 <- conTest(r3, type = "global", test = t)
      expect_equal(c3$Ts, c2$Ts, info = paste(h, t))
      expect_equal(attr(c3$pvalue, "df.bar"), attr(c2$pvalue, "df.bar"), info = paste(h, t))
      expect_equal(as.numeric(c3$pvalue), as.numeric(c2$pvalue), tolerance = 0.01,
                   info = paste(h, t))
    }
  }
})

test_that("PR54-3: Heq does not take a parameter called 'sd' for the residual sd", {
  set.seed(3)
  n <- 60
  dd <- data.frame(sd = rnorm(n), x = rnorm(n))
  dd$y <- .3 * dd$sd + .2 * dd$x + rnorm(n)
  f <- lm(y ~ sd + x, dd)
  g <- suppressMessages(goric(f, hypotheses = list(H1 = "abs(x) < sd"),
                              comparison = "complement", Heq = TRUE))
  expect_equal(g$result$model, c("Heq", "H1", "complement"))
  # a range restriction on the parameter 'sd' itself is still recognised
  expect_error(suppressMessages(goric(f, hypotheses = list(H1 = "abs(sd) < 0.2"),
                                      comparison = "complement", Heq = TRUE)),
               "range restriction")
})

test_that("PR54-4: evSyn() study-specific weights with priorICweights_study = TRUE give no NaN", {
  IC <- list(c(H1 = 12, H2 = 1012), c(H1 = 12, H2 = 1012))
  e <- evSyn(IC, priorICweights = c(0, 1), hypo_names = c("H1", "H2"),
             priorICweights_study = TRUE)
  expect_false(anyNA(e$GORICA_weight_m))
  expect_equal(unname(e$GORICA_weight_m[1, ]), c(0, 1))
  LL <- list(c(H1 = -1, H2 = -501), c(H1 = -1, H2 = -501))
  PT <- list(c(H1 = 2, H2 = 2), c(H1 = 2, H2 = 2))
  e2 <- evSyn(LL, PT = PT, priorICweights = c(0, 1), hypo_names = c("H1", "H2"),
              priorICweights_study = TRUE)
  expect_false(anyNA(e2$GORICA_weight_m))
  # with positive priors, the study-specific weights equal the prior-weighted IC weights
  e3 <- evSyn(list(c(H1 = 2, H2 = 4)), priorICweights = c(.3, .7), 
              hypo_names = c("H1", "H2"), priorICweights_study = TRUE)
  w <- c(.3, .7) * exp(-c(2, 4) / 2)
  expect_equal(unname(e3$GORICA_weight_m[1, ]), w / sum(w))
})


# --- re-review of PR #54: mixed restrictions with a rescaled row ------------------
set.seed(4)
n_m <- 50
d_m <- data.frame(x = rnorm(n_m), z = rnorm(n_m))
d_m$y <- .35 * d_m$x + .1 * d_m$z + rnorm(n_m)
fit_m <- lm(y ~ x + z, d_m)

test_that("PR54-5: mixed restrictions with a rescaled row give the same type A test", {
  ref <- conTest(restriktor(fit_m, constraints = "z == 0; x > 0"), type = "A")
  for (h in c("1e-8*z == 0; x > 0", "1e8*z == 0; x > 0", "z == 0; 1e-8*x > 0")) {
    r <- expect_silent(restriktor(fit_m, constraints = h))
    ct <- conTest(r, type = "A")
    expect_equal(ct$Ts, ref$Ts, info = h)
    expect_equal(as.numeric(ct$pvalue), as.numeric(ref$pvalue), info = h)
  }
})

test_that("PR54-6: the GORIC penalty does not depend on the scale of a restriction", {
  ref <- suppressMessages(goric(fit_m, hypotheses = list(H1 = "z == 0; x > 0"),
                                comparison = "unconstrained"))
  expect_equal(ref$result$penalty[1], 2.5)
  for (h in c("z == 0; 1e-8*x > 0", "1e-8*z == 0; x > 0", "1e8*z == 0; x > 0")) {
    g <- suppressMessages(goric(fit_m, hypotheses = list(H1 = h), 
                                comparison = "unconstrained"))
    expect_equal(g$result$penalty, ref$result$penalty, info = h)
    expect_equal(g$result$goric.weights, ref$result$goric.weights, info = h)
  }
})


# --- range restrictions with rescaled bounds --------------------------------------
test_that("range restrictions are recognised when one bound is rescaled", {
  A <- rbind(c(0, 1, 0), c(0, -2, 0), c(0, 1, 1), c(0, -3, -3))
  rr <- restriktor:::detect_range_restrictions(A)
  expect_equal(unname(rr), rbind(c(1, 2), c(3, 4)))
  # not a positive multiple of the negative
  expect_equal(nrow(restriktor:::detect_range_restrictions(rbind(c(1, 0), c(2, 0)))), 0L)
  ref <- suppressMessages(goric(fit_m, hypotheses = list(H1 = "0 < x < 0.5"),
                                comparison = "complement"))
  for (h in c("x > 0; 2*x < 1", "x > 0; -2*x > -1")) {
    g <- suppressMessages(goric(fit_m, hypotheses = list(H1 = h), comparison = "complement"))
    expect_equal(g$result$penalty, ref$result$penalty, info = h)
    expect_equal(g$result$goric.weights, ref$result$goric.weights, info = h)
    # Heq: the range-restriction error (not an error about conflicting equalities)
    expect_error(suppressMessages(goric(fit_m, hypotheses = list(H1 = h),
                                        comparison = "complement", Heq = TRUE)),
                 "contains a range", info = h)
  }
  H <- list(constraints = rbind(c(0, 1, 0), c(0, -2, 0)), rhs = c(0, -1), neq = 0)
  expect_error(suppressMessages(goric(fit_m, hypotheses = list(H1 = H),
                                      comparison = "complement", Heq = TRUE)),
               "contains a range")
  # a rescaled duplicate inequality: the one with the largest (scaled) bound is kept
  g <- suppressMessages(goric(fit_m, hypotheses = list(H1 = "x > 0.2; 2*x > 0.6"),
                              comparison = "complement", Heq = TRUE))
  expect_equal(g$result$model, c("Heq", "H1", "complement"))
  expect_equal(restriktor:::con_row_key(c(0, 2), 0.6)$key, restriktor:::con_row_key(c(0, 1), 0.3)$key)
  expect_equal(restriktor:::con_row_key(c(0, 2), 0.6)$rhs, 0.3)
})
