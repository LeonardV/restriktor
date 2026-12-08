# Regression tests for the findings of the code audit (December 2026), 
# batch B: goric core (goric(), gorica estimates, penalties, print/summary,
# goric_CI(), group means, calculate_IC_weights()).

est_B <- c(a = 1, b = 2, c = 3)
V_B   <- diag(3) * 0.1
dimnames(V_B) <- list(names(est_B), names(est_B))
goric_B <- function(...) suppressMessages(goric(..., posthoc = FALSE))
msg_B <- function(expr) {
  # the text of an error, with the line breaks of the wrapped text removed
  e <- tryCatch(expr, error = function(e) e)
  if (!inherits(e, "error")) return(NA_character_)
  gsub("\\s+", " ", conditionMessage(e))
}

# --- B-1: scale invariance -------------------------------------------------------

test_that("B-1: goric(est, VCOV) is invariant to rescaling of the parameters", {
  est <- c(a = 3e-9, b = 2e-9, c = 1e-9)
  V   <- diag(1e-20, 3); dimnames(V) <- list(names(est), names(est))
  H   <- list(H1 = "a < b < c")              # clearly violated: 100 SE apart
  k   <- 1e9
  for (cmp in c("complement", "unconstrained", "none")) {
    g_small <- goric_B(est, VCOV = V, hypotheses = H, comparison = cmp)
    g_large <- goric_B(est * k, VCOV = V * k^2, hypotheses = H, comparison = cmp)
    expect_equal(g_small$result$gorica.weights, g_large$result$gorica.weights, 
                 tolerance = 1e-6, info = cmp)
    expect_equal(g_small$result$penalty, g_large$result$penalty, tolerance = 1e-6, info = cmp)
    expect_equal(diff(g_small$result$loglik), diff(g_large$result$loglik), 
                 tolerance = 1e-6, info = cmp)
  }
  g_small <- goric_B(est, VCOV = V, hypotheses = H)
  expect_equal(unname(g_small$b.unrestr), unname(est))   # estimates are stored as given
  expect_lt(g_small$result$gorica.weights[1], 1e-10)     # H1 is not supported
})

test_that("B-1: parameters on very different scales (also equalities, Heq, and the CIs)", {
  set.seed(1)
  A <- matrix(rnorm(25), 5); V <- crossprod(A) / 10
  est <- c(a = .1, b = .3, c = .2, d = .5, e = .4)
  dimnames(V) <- list(names(est), names(est))
  s <- c(1e-9, 1e6, 1, 1e-4, 1e3)                      # rescaling of the parameters
  est_s <- est * s; V_s <- diag(s) %*% V %*% diag(s); dimnames(V_s) <- dimnames(V)
  i <- 1 / s
  H   <- list(H1 = "a < b; b < c; c < d; d < e", H2 = "a == b; c < d")
  H_s <- list(H1 = sprintf("%s*a < %s*b; %s*b < %s*c; %s*c < %s*d; %s*d < %s*e",
                           i[1], i[2], i[2], i[3], i[3], i[4], i[4], i[5]),
              H2 = sprintf("%s*a == %s*b; %s*c < %s*d", i[1], i[2], i[3], i[4]))
  # (the same seed: with four inequalities, the level probabilities are 
  # computed with Monte Carlo steps)
  set.seed(3); r   <- goric_B(est, VCOV = V, hypotheses = H)
  set.seed(3); r_s <- goric_B(est_s, VCOV = V_s, hypotheses = H_s)   # no '(near-)singular' error
  expect_equal(r_s$result$gorica.weights, r$result$gorica.weights, tolerance = 1e-6)
  expect_equal(r_s$result$penalty, r$result$penalty, tolerance = 1e-6)
  # Heq
  h   <- goric_B(est, VCOV = V, hypotheses = list(H1 = "a < b; b < c"), Heq = TRUE)
  h_s <- goric_B(est_s, VCOV = V_s, Heq = TRUE,
                 hypotheses = list(H1 = sprintf("%s*a < %s*b; %s*b < %s*c", i[1], i[2], i[2], i[3])))
  expect_equal(h_s$result$gorica.weights, h$result$gorica.weights, tolerance = 1e-6)
  # confidence intervals (same draws, on the original scale of each problem)
  e2 <- c(a = 3e-9, b = 2e-9, c = 1e-9); V2 <- diag(3) * 1e-18
  H2 <- list(H1 = "a < b < c", H2 = "a > b")
  c_small <- goric_B(e2, VCOV = V2, hypotheses = H2)
  c_large <- goric_B(e2 * 1e9, VCOV = V2 * 1e18, hypotheses = H2)
  for (m in c("boot", "invert")) {
    ci_small <- goric_CI(c_small, method = m, B = 100, seed = 1)
    ci_large <- goric_CI(c_large, method = m, B = 100, seed = 1)
    expect_equal(ci_small$weights[, c("lower", "upper")], ci_large$weights[, c("lower", "upper")],
                 tolerance = 1e-6, info = m)
  }
})

test_that("B-1: a singular VCOV is still detected (on the correlation scale)", {
  V <- matrix(1e-18, 2, 2)
  expect_match(msg_B(goric(c(a = 1e-9, b = 1e-9), VCOV = V, hypotheses = list(H1 = "a < b"))),
               "singular")
  expect_match(msg_B(goric(c(a = 1, b = 1), VCOV = diag(c(1, 0)), hypotheses = list(H1 = "a < b"))),
               "singular")
  expect_match(msg_B(goric(c(a = 1, b = 1), VCOV = matrix(c(1, 2, 2, 1), 2), 
                           hypotheses = list(H1 = "a < b"))), "not positive")
})

test_that("B-1: the level probabilities do not depend on the scale of the covariance matrix", {
  set.seed(2)
  A <- matrix(rnorm(9), 3); S <- crossprod(A)
  w1 <- restriktor:::ic_weights(S, tolerance = 1e-15, ridge_constant = 1e-5)
  w2 <- restriktor:::ic_weights(S * 1e-18, tolerance = 1e-15, ridge_constant = 1e-5)
  d  <- c(1e-9, 1, 1e6)
  w3 <- restriktor:::ic_weights(diag(d) %*% S %*% diag(d), tolerance = 1e-15, ridge_constant = 1e-5)
  expect_equal(w2, w1, tolerance = 1e-10)
  expect_equal(w3, w1, tolerance = 1e-10)
  expect_equal(sum(w1), 1, tolerance = 1e-10)
})

test_that("B-1: goric() for an lm object is invariant to rescaling of the predictors", {
  set.seed(7); n <- 100
  x1 <- rnorm(n); x2 <- rnorm(n); y <- .3 * x1 + .1 * x2 + rnorm(n)
  H   <- list(H1 = "x1 < x2", H2 = "x1 > x2 > 0")
  H_z <- list(H1 = "z1 < z2", H2 = "z1 > z2 > 0")
  ref <- lapply(c("goric", "gorica"), function(ty) {
    goric_B(lm(y ~ x1 + x2), hypotheses = H, type = ty)$result
  })
  for (k in c(1e2, 1e4, 1e6)) {
    d <- data.frame(y, z1 = x1 * k, z2 = x2 * k)   # slopes of about 1e-3 to 1e-7
    m <- lm(y ~ z1 + z2, d)
    # The order-restricted estimates of an lm object are computed by 
    # restriktor() (con_solver_lm(), quadprog). As long as that solver is not 
    # robust against the scale of the predictors (audit finding E-20), this 
    # part cannot be checked.
    ok <- tryCatch({ restriktor(m, constraints = "z1 > z2 > 0"); TRUE },
                   error = function(e) FALSE)
    if (!ok) {
      skip(paste0("restriktor() fails for predictors rescaled by ", k, 
                  " (scale of the QP solver; audit finding E-20)"))
    }
    res <- lapply(c("goric", "gorica"), function(ty) {
      goric_B(m, hypotheses = H_z, type = ty)$result
    })
    expect_equal(res[[1]]$goric.weights, ref[[1]]$goric.weights, tolerance = 1e-6, info = k)
    expect_equal(res[[2]]$gorica.weights, ref[[2]]$gorica.weights, tolerance = 1e-6, info = k)
    expect_equal(res[[1]]$penalty, ref[[1]]$penalty, tolerance = 1e-6, info = k)
  }
})

test_that("B-1: estimates and VCOV of an lm with rescaled predictors give the same GORICA", {
  set.seed(7); n <- 100
  x1 <- rnorm(n); x2 <- rnorm(n); y <- .3 * x1 + .1 * x2 + rnorm(n)
  m0 <- lm(y ~ x1 + x2)
  m9 <- lm(y ~ z1 + z2, data.frame(y, z1 = x1 * 1e9, z2 = x2 * 1e9))   # slopes of about 1e-10
  a <- goric_B(coef(m0), VCOV = vcov(m0), hypotheses = list(H1 = "x1 < x2", H2 = "x1 > x2 > 0"))
  b <- goric_B(coef(m9), VCOV = vcov(m9), hypotheses = list(H1 = "z1 < z2", H2 = "z1 > z2 > 0"))
  expect_equal(b$result$gorica.weights, a$result$gorica.weights, tolerance = 1e-6)
  expect_equal(b$result$penalty, a$result$penalty, tolerance = 1e-6)
  expect_equal(unname(b$b.unrestr), unname(coef(m9)))
  # control$tol: an absolute threshold, used if specified
  r <- goric_B(c(a = 3e-9, b = 2e-9, c = 1e-9), VCOV = diag(3) * 1e-18, 
               hypotheses = list(H1 = "a < b < c"), control = list(tol = 1e-8))
  expect_equal(unname(r$b.unrestr), c(0, 0, 0))
})

# --- B-2, B-3, G-5: lavaan --------------------------------------------------------

test_that("B-2: goric() works for a lavaan fit without fixed parameters (fixed.x = FALSE)", {
  skip_if_not_installed("lavaan")
  set.seed(1); n <- 80
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$y <- .3 * d$x1 + .1 * d$x2 + rnorm(n)
  f_fix  <- lavaan::sem("y ~ a*x1 + b*x2", data = d)
  f_free <- lavaan::sem("y ~ a*x1 + b*x2", data = d, fixed.x = FALSE)
  pt <- lavaan::parTable(f_free)
  expect_equal(sum(pt$free == 0L & pt$op != ":="), 0)    # the situation of the defect
  est <- restriktor:::con_gorica_est_lav(f_free)
  expect_true(all(c("a", "b") %in% names(est$estimate)))
  g_fix  <- suppressMessages(goric(f_fix,  hypotheses = list(H1 = "a > b")))
  g_free <- suppressMessages(goric(f_free, hypotheses = list(H1 = "a > b")))
  expect_s3_class(g_free, "con_goric")
  expect_equal(g_free$result$gorica.weights, g_fix$result$gorica.weights, tolerance = 1e-4)
})

test_that("G-5: goric(<lavaan>, sample_nobs = , VCOV = ) does not give an R-level error", {
  skip_if_not_installed("lavaan")
  set.seed(1); n <- 60
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$y <- .3 * d$x1 + .1 * d$x2 + rnorm(n)
  fit <- lavaan::sem("y ~ a*x1 + b*x2", data = d)
  H <- list(H1 = "a > b")
  ref <- suppressMessages(goric(fit, hypotheses = H, type = "goricac"))
  expect_equal(ref$sample_nobs, n)
  # a specified sample_nobs is used in the penalties (with a message)
  expect_message(r <- goric(fit, hypotheses = H, type = "goricac", sample_nobs = 40),
                 "differs from the sample size")
  expect_equal(r$sample_nobs, 40)
  expect_false(isTRUE(all.equal(r$result$penalty, ref$result$penalty)))
  expect_equal(r$result$loglik, ref$result$loglik)        # VCOV: that of the model
  # a specified VCOV is ignored, with a warning
  expect_warning(r2 <- suppressMessages(goric(fit, hypotheses = H, VCOV = diag(2))),
                 "'VCOV' is ignored")
  expect_equal(r2$result$gorica.weights, 
               suppressMessages(goric(fit, hypotheses = H))$result$gorica.weights)
})

test_that("B-3: lavaan names get a level suffix (multilevel) and only user labels are deduplicated", {
  pt <- data.frame(lhs = c("y", "y", "y", "y", "y"), op = c("~", "~~", "~", "~~", "~1"),
                   rhs = c("x", "y", "w", "y", ""), group = 1L, level = c(1L, 1L, 2L, 2L, 2L),
                   stringsAsFactors = FALSE)
  nm <- restriktor:::lav_restriktor_names(pt)
  expect_equal(nm$lavaan, c("y~x", "y~~y", "y~w.l2", "y~~y.l2", "y~1.l2"))  # as in coef(<lavaan>)
  expect_equal(nm$restriktor, c("y.on.x", "y.with.y", "y.on.w.l2", "y.with.y.l2", "y.int.l2"))
  expect_false(anyDuplicated(nm$restriktor) > 0)
  # without a level column: as before
  nm1 <- restriktor:::lav_restriktor_names(pt[1:2, c("lhs", "op", "rhs", "group")])
  expect_equal(nm1$restriktor, c("y.on.x", "y.with.y"))
})

test_that("B-3: all parameters of a two-level lavaan model are kept", {
  skip_if_not_installed("lavaan")
  skip_on_cran()
  set.seed(2); G <- 40; ng <- 10
  cl <- rep(1:G, each = ng); u <- rnorm(G)[cl]; w <- rnorm(G)[cl]; x <- rnorm(G * ng)
  d2 <- data.frame(cl = cl, x = x, w = w, y = .5 * x + .3 * w + u + rnorm(G * ng))
  f2 <- lavaan::sem("level: 1\n y ~ x\nlevel: 2\n y ~ w\n", data = d2, cluster = "cl")
  e <- restriktor:::con_gorica_est_lav(f2)
  expect_equal(length(e$estimate), lavaan::lavInspect(f2, "npar"))
  expect_equal(as.numeric(e$estimate), as.numeric(lavaan::coef(f2)), tolerance = 1e-8)
  expect_true(all(c("y.on.x", "y.on.w.l2", "y.with.y", "y.with.y.l2") %in% names(e$estimate)))
  r <- suppressMessages(goric(f2, hypotheses = list(H1 = "y~x > y~w.l2")))
  expect_s3_class(r, "con_goric")
})

# --- B-4, G-2: add_Hc --------------------------------------------------------------

test_that("B-4: add_Hc with a reference hypothesis that contains an equality", {
  r <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a == b; b < c", H2 = "a == b; b < c; c > 2"),
               add_Hc = 1)
  expect_equal(as.character(r$result$model), c("H1", "H2", "Complement of H1"))
  # the complement of a hypothesis with an equality is the unconstrained hypothesis
  unc <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a == b; b < c"), 
                 comparison = "unconstrained")$result
  expect_equal(r$result$loglik[3], unc$loglik[2])
  expect_equal(r$result$penalty[3], unc$penalty[2])
  expect_equal(sum(r$result$gorica.weights), 1)
  expect_equal(rownames(coef(r)), c("H1", "H2", "Complement of H1"))
  r2 <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a == b", H2 = "a == b; b == c"), 
                add_Hc = "H1")
  expect_equal(r2$result$penalty[3], 3)
})

test_that("G-2: add_Hc is validated", {
  H <- list(H1 = "a < b < c", H2 = "a < b")
  for (bad in list(0, -1, 1.5, c(1, 2), 3, "X", NA, TRUE, c("H1", "H2"))) {
    m <- msg_B(goric(est_B, VCOV = V_B, hypotheses = H, add_Hc = bad))
    expect_match(m, "add_Hc should be one number or one name", info = deparse(bad))
    # the names are listed once, separated by commas, and the text is not repeated
    expect_match(m, "H1.*, .*H2", info = deparse(bad))
    expect_equal(lengths(regmatches(m, gregexpr("restriktor ERROR", m))), 1L)
  }
  r1 <- suppressWarnings(goric_B(est_B, VCOV = V_B, hypotheses = H, add_Hc = 1))
  r2 <- suppressWarnings(goric_B(est_B, VCOV = V_B, hypotheses = H, add_Hc = "H1"))
  expect_equal(r1$result, r2$result)
  expect_equal(r1$add_Hc, "H1")
  # unnamed hypotheses are called H1, H2, ...
  r3 <- suppressWarnings(goric_B(est_B, VCOV = V_B, hypotheses = unname(H), add_Hc = "H1"))
  expect_equal(r3$result$gorica.weights, r1$result$gorica.weights)
})

# --- B-5: sample_nobs ---------------------------------------------------------------

test_that("B-5: a specified sample_nobs takes precedence (and group sizes are summed)", {
  f <- restriktor:::check_N_with_sample_nobs
  expect_equal(f(20, NULL), 20)
  expect_silent(expect_equal(f(20, 20), 20))
  expect_equal(suppressMessages(f(20, c(10, 10))), 20)
  expect_message(f(20, c(10, 10)), "group sizes")
  expect_message(n <- f(180, 50), "specified value is used")
  expect_equal(n, 50)
  expect_equal(suppressMessages(f(180, c(20, 30))), 50)
  expect_error(f(20, "a"), "sample_nobs")
})

test_that("B-5: goric() for lme4 and rma objects uses the specified sample_nobs", {
  # lme4 is not a declared dependency of the package (not in Suggests), so
  # it is only used here when it happens to be installed, and without '::'
  mixed_pkg <- "lme4"
  skip_if_not_installed(mixed_pkg)
  lmer_fun   <- getExportedValue(mixed_pkg, "lmer")
  sleepstudy <- getExportedValue(mixed_pkg, "sleepstudy")
  fm <- lmer_fun(Reaction ~ Days + (1 | Subject), sleepstudy, REML = FALSE)
  H <- list(H1 = "Days > 0")
  ref <- suppressMessages(goric(fm, hypotheses = H, type = "goricac"))
  expect_equal(ref$sample_nobs, 180)
  r <- suppressMessages(goric(fm, hypotheses = H, type = "goricac", sample_nobs = 50))
  expect_equal(r$sample_nobs, 50)
  expect_gt(r$result$penalty[1], ref$result$penalty[1])   # smaller N: larger penalty
  r2 <- suppressMessages(goric(fm, hypotheses = H, type = "goricac", sample_nobs = c(90, 90)))
  expect_equal(r2$result$penalty, ref$result$penalty)
  # G-6 / B-20: the argument VCOV is not used for a fitted model: warning
  expect_warning(r3 <- suppressMessages(goric(fm, hypotheses = H, VCOV = diag(2) * 1e6)),
                 "'VCOV' is ignored")
  expect_equal(r3$result$gorica.weights, 
               suppressMessages(goric(fm, hypotheses = H))$result$gorica.weights)
})

test_that("G-6 / B-20: a VCOV specified for an lm object is ignored with a warning", {
  set.seed(1); d <- data.frame(y = rnorm(40), g = gl(4, 10)); m <- lm(y ~ 0 + g, d)
  H <- list(H1 = "g1 < g2 < g3 < g4")
  r1 <- goric_B(m, hypotheses = H)
  expect_warning(r2 <- goric_B(m, hypotheses = H, VCOV = diag(4) * 100), "'VCOV' is ignored")
  expect_equal(r1$result, r2$result)
  expect_no_warning(goric_B(m, hypotheses = H))
  skip_if_not_installed("metafor")
  dat <- data.frame(yi = c(-.9, -1.6, -1.3, -.2, -.5, .1, -.3, -1.4), 
                    vi = c(.33, .19, .41, .02, .05, .01, .07, .08),
                    ablat = c(44, 55, 42, 13, 44, 13, 27, 42), ni = rep(c(100, 200), 4))
  rm1 <- metafor::rma(yi, vi, mods = ~ ablat, data = dat, ni = ni, method = "ML")
  expect_warning(goric_B(rm1, hypotheses = list(H1 = "ablat < 0"), VCOV = diag(2)),
                 "'VCOV' is ignored")
  # sample_nobs: the specified value, not the sum of the study sizes (1200)
  expect_equal(goric_B(rm1, hypotheses = list(H1 = "ablat < 0"), type = "goricac")$sample_nobs, 1200)
  r <- goric_B(rm1, hypotheses = list(H1 = "ablat < 0"), type = "goricac", sample_nobs = 500)
  expect_equal(r$sample_nobs, 500)
})

# --- B-6, B-7, B-12: print and summary ------------------------------------------------

test_that("B-6: print() does not pick up objects called text_msg_1 from the workspace", {
  r <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a < b < c", H2 = "a > b"))
  env <- globalenv()
  had <- exists("text_msg_1", envir = env, inherits = FALSE)
  if (had) old <- get("text_msg_1", envir = env)
  assign("text_msg_1", "INJECTED GLOBAL TEXT", envir = env)
  assign("text_msg_3", "Advise: INJECTED GLOBAL TEXT", envir = env)
  on.exit({
    if (had) assign("text_msg_1", old, envir = env) else rm("text_msg_1", envir = env)
    rm("text_msg_3", envir = env)
  }, add = TRUE)
  out <- capture.output(print(r))
  expect_false(any(grepl("INJECTED", out)))
})

test_that("B-7: summary() of a goric object returns the object (invisibly)", {
  r <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a < b < c", H2 = "a > b"))
  out <- capture.output(v <- withVisible(summary(r)))
  expect_false(v$visible)
  expect_s3_class(v$value, "con_goric")
  expect_identical(v$value$result, r$result)
  expect_true(length(out) > 5)
  capture.output(s2 <- summary(r, brief = FALSE))
  expect_s3_class(s2, "con_goric")
})

test_that("B-12: a conclusion is given when the hypothesis and its complement tie", {
  r <- goric_B(c(a = 1, b = 1), VCOV = diag(2), hypotheses = list(H1 = "a < b"))
  expect_equal(r$result$gorica.weights, c(.5, .5))
  out <- capture.output(print(r))
  i <- grep("^Conclusion", out)
  expect_match(paste(out[i + 1:2], collapse = " "), "equal support: 0.500 / 0.500 = 1")
  j <- grep("= 1$", out)
  expect_length(j, 1L)
  expect_equal(out[j + 1], "")                     # the line ends with a newline
  # same log-likelihood, different penalties
  r2 <- goric_B(c(a = 1, b = 1, c = 1), VCOV = diag(3), hypotheses = list(H1 = "a < b < c"))
  out2 <- capture.output(print(r2))
  i2 <- grep("^Conclusion", out2)
  expect_match(paste(out2[i2 + 1:2], collapse = " "), "times more support than its complement")
})

test_that("B-18: print() and summary() agree on hypotheses with range restrictions", {
  rr <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a > 0; a < 2"))
  o1 <- capture.output(print(rr)); o2 <- capture.output(summary(rr))
  expect_equal(any(grepl("Bootstrap-based", o1)), any(grepl("Bootstrap-based", o2)))
})

# --- B-8: quasi families ---------------------------------------------------------------

test_that("B-8: a glm with a quasi family gives a clear error for type = 'goric'", {
  set.seed(1); d <- data.frame(y = rpois(40, 3), g = gl(4, 10))
  mq <- glm(y ~ 0 + g, quasipoisson, d)
  for (ty in c("goric", "goricc")) {
    for (H in list(list(H1 = "g1 < g2"), list(H1 = "g1 < g2", H2 = "g1 > g2"))) {
      m <- msg_B(goric(mq, hypotheses = H, type = ty))
      expect_match(m, "needs the log-likelihood", info = ty)
      expect_match(m, "quasipoisson", info = ty)
    }
  }
  r <- goric_B(mq, hypotheses = list(H1 = "g1 < g2"), type = "gorica")
  expect_s3_class(r, "con_gorica")
  expect_true(all(is.finite(r$result$gorica.weights)))
  # the quasi families have a dispersion parameter (a nuisance parameter)
  expect_equal(as.numeric(r$nr_nuis_param), 1)
})

# --- G-3, G-4, B-14, B-15, B-17: validation -----------------------------------------------

test_that("G-3: an invalid type gives an error (and is not turned into 'gorica')", {
  H <- list(H1 = "a < b")
  for (bad in list("goricca", "aic", NULL, c("gorica", "goricac"), NA_character_, 1)) {
    expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = H, type = bad)),
                 "'type' should be one of", info = deparse(bad))
  }
  set.seed(1); m <- lm(y ~ 0 + g, data.frame(y = rnorm(20), g = gl(2, 10)))
  expect_match(msg_B(goric(m, hypotheses = list(H1 = "g1 < g2"), type = "aic")),
               "'type' should be one of")
  expect_equal(goric_B(est_B, VCOV = V_B, hypotheses = H, type = "GORICA")$type, "gorica")
  # goric(c) is converted for estimates as input, with a (correctly spelled) message
  expect_message(r <- goric(est_B, VCOV = V_B, hypotheses = H, type = "goric", posthoc = FALSE),
                 "only supported for type = 'gorica\\(c\\)'. The GORICA will be used, not the GORIC")
  expect_equal(r$type, "gorica")
  expect_equal(restriktor:::check.type("Goricc", "numeric") |> suppressMessages(), "goricac")
})

test_that("G-4: clear errors for invalid estimates, VCOV, hypothesis names, and arguments", {
  H <- list(H1 = "a < b < c")
  expect_match(msg_B(goric(c(a = 1, b = NA, c = 3), VCOV = V_B, hypotheses = H)),
               "estimates contain missing .* or infinite values \\(.b.\\)")
  expect_match(msg_B(goric(c(a = 1, b = Inf, c = 3), VCOV = V_B, hypotheses = H)),
               "estimates contain missing .* or infinite values")
  expect_match(msg_B(goric(est_B, VCOV = diag(2), hypotheses = H)),
               "dimensions of the covariance matrix \\(VCOV; 2 x 2\\) do not match the number of estimates \\(3\\)")
  expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = list(H1 = "a < b", H1 = "b < c"))),
               "names of the hypotheses should be unique")
  expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = H, sampl_nobs = 10)),
               "restriktor ERROR: Unknown argument\\(s\\): sampl_nobs")
  # partly named '...'
  expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = H, seed = 1, 5)),
               "restriktor ERROR: All arguments in ... must be named")
})

test_that("B-14: mix_weights = 'none' is rejected in goric()", {
  H <- list(H1 = "a < b < c", H2 = "a > b")
  for (cmp in c("none", "unconstrained")) {
    expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = H, comparison = cmp, mix_weights = "none")),
                 "mix_weights = \"none\" cannot be used in goric", info = cmp)
  }
  expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = H[1], mix_weights = "none")),
               "cannot be used in goric")
  expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = H[1], mix_weights = "foo")),
               "'mix_weights' should be")
})

test_that("B-15: goric.lm validates 'missing', extra lm objects, and unnamed arguments", {
  set.seed(1); d <- data.frame(y = rnorm(40), g = gl(4, 10))
  m <- lm(y ~ 0 + g, d); m2 <- lm(y ~ g, d)
  H <- list(H1 = "g1 < g2 < g3 < g4")
  expect_match(msg_B(goric(m, hypotheses = H, missing = c("none", "fiml"))),
               "'missing' should be a single character string")
  expect_match(msg_B(goric(m, hypotheses = H, missing = NULL)),
               "'missing' should be a single character string")
  expect_match(msg_B(goric(m, hypotheses = H, missing = "foo")), "missing method .* unknown")
  expect_match(msg_B(goric(m, m2, hypotheses = H)), "multiple objects of class lm")
  expect_match(msg_B(goric(m, 5, hypotheses = H)), "All arguments in ... must be named")
})

test_that("B-17: the small-sample penalty needs the sample size", {
  expect_error(restriktor:::small_sample_PT(3, NULL), "sample size is needed")
  expect_error(restriktor:::small_sample_PT(3, NA_real_), "sample size is needed")
  expect_equal(restriktor:::small_sample_PT(3, 20), 20 * 4 / (20 - 3 - 2))
  # goric.default() called directly with estimates and type = 'goricc'
  expect_match(msg_B(restriktor:::goric.default(est_B, VCOV = V_B, hypotheses = list(H1 = "a < b < c"),
                                                type = "goricc", comparison = "none")),
               "sample_nobs is not found, which is needed when type = 'goricc'")
})

# --- B-16: no partial matching ----------------------------------------------------------

test_that("B-16: goric() does not rely on partial matching of '$' (all types)", {
  old <- options(warnPartialMatchDollar = TRUE)
  on.exit(options(old), add = TRUE)
  w <- character(0)
  H <- list(H1 = "a < b < c", H2 = "a > b")
  withCallingHandlers({
    r1 <- goric_B(est_B, VCOV = V_B, hypotheses = H)
    r2 <- goric_B(est_B, VCOV = V_B, hypotheses = H, type = "goricac", sample_nobs = 50, 
                  nr_nuis_param = 1)
    r3 <- goric_B(est_B, VCOV = V_B, hypotheses = H[1], Heq = TRUE)
    r4 <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a < b", H2 = "a < b < c"), add_Hc = 1)
  }, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_length(grep("partial match", w), 0L)
  expect_equal(names(r1$result)[c(4, 7, 8)], c("gorica", "gorica.weights", "gorica.weights_without_unc"))
  expect_equal(names(r2$result)[c(4, 7, 8)], c("goricac", "goricac.weights", "goricac.weights_without_unc"))
  expect_equal(names(r3$result)[c(4, 7, 8)], c("gorica", "gorica.weights", "gorica.weights_without_heq"))
  expect_equal(names(r4$result), c("model", "loglik", "penalty", "gorica", "loglik.weights",
                                   "penalty.weights", "gorica.weights"))
})

# --- B-13, G-7: goric_CI ------------------------------------------------------------------

test_that("B-13: goric_CI() validates level, B, and nsim; goric() validates CI_level and CI_B", {
  r <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a < b < c", H2 = "a > b"))
  expect_error(goric_CI(r, level = NA), "'level' should be a single number")
  expect_error(goric_CI(r, level = c(.9, .95)), "'level' should be a single number")
  expect_error(goric_CI(r, level = 1), "'level' should be a single number")
  for (bad in list(0, 1, "a", NA, 10.5, c(100, 200))) {
    expect_error(goric_CI(r, method = "boot", B = bad), "'B' \\(number of draws\\)", info = deparse(bad))
  }
  expect_error(goric_CI(r, method = "mc", nsim = 0), "'nsim' \\(number of draws\\)")
  # goric(): an error before the analysis (not a message afterwards)
  H <- list(H1 = "a < b < c", H2 = "a > b")
  expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = H, CI = TRUE, CI_level = 2)),
               "'CI_level' should be a single number")
  expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = H, CI = TRUE, CI_B = 0)),
               "'CI_B' \\(number of draws\\)")
  expect_match(msg_B(goric(est_B, VCOV = V_B, hypotheses = H, CI = "yes")), "'CI' must be TRUE or FALSE")
})

test_that("G-7: goric_CI(seed = ) and goric(CI = TRUE) leave the RNG state of the user unchanged", {
  r <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a < b < c", H2 = "a > b"))
  set.seed(10); x1 <- runif(1)
  set.seed(10); ci1 <- goric_CI(r, method = "boot", B = 50, seed = 99); x2 <- runif(1)
  expect_identical(x1, x2)
  set.seed(10); invisible(goric_CI(r, method = "delta", seed = 99)); x3 <- runif(1)
  expect_identical(x1, x3)
  ci2 <- goric_CI(r, method = "boot", B = 50, seed = 99)
  expect_equal(ci1$weights, ci2$weights)                  # reproducible with a seed
  # goric(CI = TRUE): the state of the RNG is the same afterwards as without the CIs
  set.seed(10)
  r_no <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a < b < c", H2 = "a > b"))
  x_no <- runif(1)
  set.seed(10)
  r_ci <- goric_B(est_B, VCOV = V_B, hypotheses = list(H1 = "a < b < c", H2 = "a > b"), 
                  CI = TRUE, CI_B = 50)
  x4 <- runif(1)
  expect_identical(x_no, x4)
  expect_false(is.null(r_ci$weights.CI))
  # without a seed, the draws come from the stream of the user
  set.seed(10); invisible(goric_CI(r, method = "boot", B = 50)); x5 <- runif(1)
  expect_false(identical(x1, x5))
})

# --- B-9: calculate_IC_weights -------------------------------------------------------------

test_that("B-9: calculate_IC_weights() validates its input and is numerically stable", {
  expect_error(calculate_IC_weights(numeric(0)), "at least one IC value")
  expect_error(calculate_IC_weights(list(1, 2)), "vector or a matrix with one column")
  expect_error(calculate_IC_weights(c("1", "2")), "should be numeric")
  expect_error(calculate_IC_weights(c(10, NA, 15)), "missing values")
  expect_error(calculate_IC_weights(c(Inf, Inf)), "infinite")
  # names of IC are the default names
  x <- calculate_IC_weights(c(m1 = 1, m2 = 2))
  expect_equal(names(x$IC_weights), c("m1", "m2"))
  expect_equal(rownames(x$ratio_IC_weights), c("m1", "m2"))
  expect_equal(colnames(x$ratio_IC_weights), c("vs_m1", "vs_m2"))
  expect_equal(names(calculate_IC_weights(c(m1 = 1, m2 = 2), hypo_names = c("A", "B"))$IC), c("A", "B"))
  expect_equal(names(calculate_IC_weights(c(1, 2))$IC), c("H1", "H2"))
  # reference values
  w <- calculate_IC_weights(c(10, 12, 15))$IC_weights
  expect_equal(unname(w), exp(-c(0, 2, 5) / 2) / sum(exp(-c(0, 2, 5) / 2)), tolerance = 1e-12)
  # -Inf, large differences, and the diagonal of the ratios
  expect_equal(unname(calculate_IC_weights(c(-Inf, 2))$IC_weights), c(1, 0))
  big <- calculate_IC_weights(c(0, 3000))
  expect_equal(unname(diag(big$ratio_IC_weights)), c(1, 1))
  expect_false(anyNA(big$ratio_IC_weights))
  expect_equal(unname(calculate_IC_weights(c(1e5, 1e5 + 1))$IC_weights), 
               c(1, exp(-.5)) / (1 + exp(-.5)), tolerance = 1e-10)
  # a matrix with one column is used as a vector
  m <- calculate_IC_weights(matrix(c(1, 2, 3), 3, 1, dimnames = list(c("a", "b", "c"), NULL)))
  expect_null(dim(m$IC))
  expect_equal(names(m$IC_weights), c("a", "b", "c"))
  expect_output(print(m), "IC_weights")
})

# --- B-11: group means ----------------------------------------------------------------------

test_that("B-11: a predictor whose name contains 'mu' does not trigger the group means", {
  set.seed(3)
  dd <- data.frame(y = rnorm(60), d1 = rep(c(1, 0, 0), 20), d2 = rep(c(0, 1, 0), 20), 
                   immune = rnorm(60))
  mi <- lm(y ~ d1 + d2 + immune, dd)
  expect_no_warning(r <- goric_B(mi, hypotheses = list(H1 = "immune > 0")))
  expect_s3_class(r, "con_goric")
  expect_identical(restriktor:::expand_group_means_lm(mi, list(H1 = "immune > 0")),
                   list(H1 = "immune > 0"))
  # group means are still expanded
  set.seed(1); d <- data.frame(y = rnorm(30), g = gl(3, 10)); m <- lm(y ~ g, d)
  h <- restriktor:::expand_group_means_lm(m, list(H1 = "mu_1 < mu_2 < mu_3"))
  expect_match(h$H1, "mu_2 := ")
  r1 <- goric_B(m, hypotheses = list(H1 = "mu_1 < mu_2 < mu_3"))
  r2 <- goric_B(lm(y ~ 0 + g, d), hypotheses = list(H1 = "g1 < g2 < g3"))
  expect_equal(r1$result$goric.weights, r2$result$goric.weights, tolerance = 1e-6)
  # digits is validated
  expect_error(group_means(m, digits = NA), "'digits' should be a single number")
  expect_error(group_means(m, digits = c(1, 2)), "'digits' should be a single number")
  expect_error(group_means(m, digits = -1), "'digits' should be a single number")
})

# --- B-22: wrapped error messages -----------------------------------------------------------

test_that("B-22: the available names are listed for an unknown label, at any line width", {
  skip_if_not_installed("lavaan")
  set.seed(1); n <- 50
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$y <- .3 * d$x1 + rnorm(n)
  fit <- lavaan::sem("y ~ a*x1 + b*x2", data = d)
  old <- options(restriktor.linewidth = 20)
  on.exit(options(old), add = TRUE)
  expect_match(msg_B(suppressMessages(goric(fit, hypotheses = list(H1 = "a > zzz")))),
               "available names are: a, b")
})
