# Linearly dependent restrictions and the coefficients of the parser.
# 'ga - gb = 0.2' next to '0.1*ga - 0.1*gb = 0.02' gave 'constraints are
# conflicting': the parser computed the coefficients by a forward numerical
# difference in the estimates (0.0999999996 and -0.1000000006), and
# dependent equality restrictions went to solve.QP() without reduction.
# Mathematically equal hypotheses should give the same results.

set.seed(1)
n <- 60
g <- factor(rep(c("a", "b", "c"), each = 20))
y <- rnorm(n) + as.numeric(g) / 3
dd <- data.frame(y = y, g = g, x = rnorm(n), w = c(0, rep(1, n - 1)))
fit_dep <- lm(y ~ -1 + g, data = dd)

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

test_that("the parser gives exact coefficients (checked with stats::D)", {
  set.seed(2)
  x1 <- rnorm(50); x2 <- rnorm(50)
  yy <- 40 + 30 * x1 + 31 * x2 + rnorm(50)
  fit <- lm(yy ~ x1 + x2)
  hs <- c("0.1*x1 - 0.1*x2 == 0.02", "0.001*x1 == 50*x2",
          "0.01*x1 - 0.01*x2 == 0.005", "1/3*x1 == 7*x2 + 100",
          "1e-6*x1 == x2 - 1e4", "13.7*.Intercept. - 0.3*x2 == 1000")
  for (h in hs) {
    cc <- restriktor:::con_constraints(fit, constraints = h)
    parts <- strsplit(h, "==", fixed = TRUE)[[1]]
    e <- parse(text = sprintf("(%s) - (%s)", parts[1], parts[2]))[[1]]
    sym <- vapply(c(".Intercept.", "x1", "x2"), function(v) {
      eval(D(e, v), list(.Intercept. = 0, x1 = 0, x2 = 0))
    }, numeric(1))
    # (the sign of a row is free: compare up to the sign)
    sgn <- sign(sum(cc$Amat * sym))
    expect_equal(sgn * c(cc$Amat), unname(sym), tolerance = 1e-12, info = h)
  }
})

test_that("restrictions with abs() are linearized at the estimates, as before", {
  cc <- restriktor:::con_constraints(fit_dep, constraints = "abs(ga) > 0.1")
  expect_equal(c(cc$Amat), c(1, 0, 0))
  expect_equal(cc$bvec, 0.1)
  cc <- quiet(restriktor:::con_constraints(fit_dep, constraints = "abs(ga - gb) < 0.2"))
  expect_equal(unname(cc$Amat), rbind(c(-1, 1, 0), c(1, -1, 0)))
})

test_that("dependent equality restrictions give the same fit as one restriction", {
  skip_on_cran() # (check time)
  sets <- list(
    c("ga - gb = 0.2", "0.1*ga - 0.1*gb = 0.02",
      "ga - gb = 0.2; 0.1*ga - 0.1*gb = 0.02",
      "ga - gb = 0.2; 2*ga - 2*gb = 0.4",
      "ga - gb = 0.2; 0.1*ga - 0.1*gb > 0.02",
      "ga - gb = 0.2; 0.3*ga - 0.3*gb = 0.06; 7*gb - 7*ga = -1.4"),
    c("ga = gb; gb = gc", "ga = gb; gb = gc; ga = gc",
      "0.1*ga = 0.1*gb; gb = gc; 0.3*ga = 0.3*gc"),
    c("ga - gb = 0.1; gb - gc = 0.2", "ga - gb = 0.1; gb - gc = 0.2; ga - gc = 0.3"))
  for (s in sets) {
    ref <- restriktor(fit_dep, constraints = s[1])
    ref_w <- restriktor(lm(y ~ -1 + g, data = dd, weights = w), constraints = s[1])
    ref_glm <- restriktor(glm(y ~ -1 + g, data = dd), constraints = s[1])
    ref_g <- quiet(goric(fit_dep, hypotheses = list(H1 = s[1])))$result
    ref_ga <- quiet(goric(coef(fit_dep), VCOV = vcov(fit_dep),
                          hypotheses = list(H1 = s[1])))$result
    for (h in s[-1]) {
      r <- restriktor(fit_dep, constraints = h)
      expect_equal(coef(r), coef(ref), tolerance = 1e-10, info = h)
      expect_equal(r$loglik, ref$loglik, tolerance = 1e-10, info = h)
      expect_equal(summary(r)$coefficients[, "Std. Error"],
                   summary(ref)$coefficients[, "Std. Error"], tolerance = 1e-8, info = h)
      expect_equal(r$neq, ref$neq, info = h)
      rw <- restriktor(lm(y ~ -1 + g, data = dd, weights = w), constraints = h)
      expect_equal(coef(rw), coef(ref_w), tolerance = 1e-10, info = h)
      rg <- restriktor(glm(y ~ -1 + g, data = dd), constraints = h)
      expect_equal(coef(rg), coef(ref_glm), tolerance = 1e-8, info = h)
      og <- quiet(goric(fit_dep, hypotheses = list(H1 = h)))$result
      expect_equal(og$loglik, ref_g$loglik, tolerance = 1e-10, info = h)
      expect_equal(og$penalty, ref_g$penalty, tolerance = 1e-10, info = h)
      oa <- quiet(goric(coef(fit_dep), VCOV = vcov(fit_dep), hypotheses = list(H1 = h)))$result
      expect_equal(oa$loglik, ref_ga$loglik, tolerance = 1e-8, info = h)
      expect_equal(oa$penalty, ref_ga$penalty, tolerance = 1e-10, info = h)
    }
  }
})

test_that("the tests do not depend on dependent rows (also the df of score and LRT)", {
  skip_on_cran() # (check time)
  h1 <- "ga - gb = 0.2"
  for (h in c("ga - gb = 0.2; 2*ga - 2*gb = 0.4", "ga - gb = 0.2; 0.1*ga - 0.1*gb = 0.02")) {
    for (te in c("F", "Wald", "score", "LRT")) {
      a <- conTest(restriktor(fit_dep, constraints = h1), test = te, type = "global")
      b <- conTest(restriktor(fit_dep, constraints = h), test = te, type = "global")
      expect_equal(b$Ts, a$Ts, tolerance = 1e-10, info = paste(h, te))
      expect_equal(b$df, a$df, info = paste(h, te))
    }
  }
  # inequalities whose equality version (type A) is rank deficient
  ref <- "ga - gb < 0.1; gb - gc < 0.2"
  red <- "ga - gb < 0.1; gb - gc < 0.2; ga - gc < 0.3"
  dec <- "ga - gb > 0.2; 0.1*ga - 0.1*gb > 0.02"
  for (ty in c("A", "B", "global")) for (te in c("F", "LRT", "score")) {
    a <- iht(fit_dep, constraints = ref, type = ty, test = te)
    b <- iht(fit_dep, constraints = red, type = ty, test = te)
    expect_equal(b$Ts, a$Ts, tolerance = 1e-8, info = paste(ty, te))
    a <- iht(fit_dep, constraints = "ga - gb > 0.2", type = ty, test = te)
    b <- iht(fit_dep, constraints = dec, type = ty, test = te)
    expect_equal(b$Ts, a$Ts, tolerance = 1e-8, info = paste("dec", ty, te))
  }
})

test_that("rescaled restrictions give the same estimates", {
  set.seed(2)
  x1 <- rnorm(50); x2 <- rnorm(50)
  yy <- 40 + 30 * x1 + 31 * x2 + rnorm(50)
  fit <- lm(yy ~ x1 + x2)
  expect_equal(coef(restriktor(fit, constraints = "0.001*x1 = 50*x2")),
               coef(restriktor(fit, constraints = "x1 = 50000*x2")), tolerance = 1e-10)
  r <- coef(restriktor(fit, constraints = "0.001*x1 = 0.001*x2"))
  expect_equal(unname(r["x1"]), unname(r["x2"]), tolerance = 1e-12)
  # a constraint matrix with dependent rows (exact coefficients)
  a <- restriktor(fit_dep, constraints = rbind(c(1, -1, 0), c(0.3, -0.3, 0)),
                  rhs = c(100, 30), neq = 2)
  b <- restriktor(fit_dep, constraints = rbind(c(1, -1, 0)), rhs = 100, neq = 1)
  expect_equal(coef(a), coef(b), tolerance = 1e-10)
})

test_that("conflicting restrictions still give an error", {
  expect_error(quiet(restriktor(fit_dep, constraints = "ga - gb = 0.2; 0.1*ga - 0.1*gb = 0.03")),
               "conflicting")
  expect_error(quiet(restriktor(fit_dep, constraints = "ga = gb; 2*ga > 2*gb + 1")),
               "conflicting")
  expect_error(quiet(restriktor(fit_dep, constraints = "ga = gb; gb = gc; ga - gc = 0.1")),
               "conflicting")
  expect_error(quiet(goric(fit_dep, hypotheses = list(H1 = "ga - gb = 0.2; 0.1*ga - 0.1*gb = 0.03"))),
               "conflicting")
})

test_that("con_qp_reduce_eq() and solve_QP_restriktor() with dependent equalities", {
  red <- restriktor:::con_qp_reduce_eq
  A <- t(rbind(c(1, -1, 0), c(0.1, -0.1, 0), c(0, 1, -1), c(0, 0, 1)))
  expect_null(red(A[, c(1, 3)], c(0.2, 0), 2))         # full rank
  expect_null(red(A, c(0.2, 0.03, 0, 0), 3))           # conflicting
  r <- red(A, c(0.2, 0.02, 0, 0), 3)
  expect_equal(r$keep, c(1L, 3L, 4L)); expect_equal(r$meq, 2L); expect_equal(r$dropped, 2L)
  D <- diag(3); d <- c(0.7, 0.5, 1.1)
  out <- restriktor:::solve_QP_restriktor(D, d, A, c(0.2, 0.02, 0, 0), meq = 3)
  ref <- quadprog::solve.QP(D, d, A[, c(1, 3, 4)], c(0.2, 0, 0), meq = 2)
  expect_equal(out$solution, ref$solution)
  expect_equal(out$Lagrangian, c(ref$Lagrangian[1], 0, ref$Lagrangian[2:3]))
  expect_true(all(c(1, 2, 3) %in% out$iact))
})

test_that("rounding noise of a zero type A statistic gives p = 1", {
  # (the order is violated: the restricted and the null estimates coincide)
  set.seed(1)
  g4 <- factor(rep(c("a", "b", "c", "d"), each = 15))
  y4 <- rnorm(60) + as.numeric(g4) / 3
  fit4 <- lm(y4 ~ -1 + g4)
  for (h in c("g4a > g4b; g4b > g4c", "g4a > g4b; g4b > g4c; g4a > g4c")) {
    expect_equal(iht(fit4, constraints = h, type = "A")$pvalue[1], 1, info = h)
  }
  expect_equal(restriktor:::pfbar(1e-30, df1 = 0:2, df2 = 50, wt.bar = c(0.3, 0.5, 0.2)), 0)
  expect_equal(restriktor:::pchibar(1e-30, df = 0:2, wt.bar = c(0.3, 0.5, 0.2)), 0)
})

test_that("abs() restrictions with tied estimates are still linearized at the estimates", {
  o <- quiet(restriktor:::con_constraints(c(a = 1, b = 1, c = 1, d = 1),
                                          constraints = "abs(a) + abs(d) > abs(b) + abs(c)"))
  expect_equal(c(o$Amat), c(1, -1, -1, 1))
})

test_that("rows that are only redundant on the scale of the standard errors are kept", {
  # (only the reduction is checked; the fit of this example fails on master
  # as well, through solve.QP() with these extreme scales)
  o <- restriktor:::con_constraints(c(a = 1, b = 0.001), VCOV = diag(c(1, 1e-16)),
                                    constraints = "a = 1000*b; a = 1000.001*b")
  expect_equal(nrow(o$Amat), 2L)
})

test_that("type A test with redundant rows and predictors on different scales", {
  skip_on_cran() # (check time)
  h <- "x1 - x2 < 0; x2 - x3 < 0.2; x1 - x3 < 0.2"
  sc <- c(810, 0.026, 46000)
  for (s in 1:5) {
    set.seed(s)
    X <- sapply(sc, function(z) rnorm(80) * z); colnames(X) <- paste0("x", 1:3)
    yy <- drop(X %*% (runif(3) / sc)) + rnorm(80)
    fit <- lm(yy ~ ., data = data.frame(yy, X))
    expect_no_error(quiet(iht(fit, constraints = h, type = "A")))
  }
  # inequalities equal up to a factor, with different standard errors
  set.seed(1)
  X <- sapply(c(1, 100, 0.01), function(z) rnorm(80) * z); colnames(X) <- paste0("x", 1:3)
  yy <- drop(X %*% c(1, 0.01, 10)) + rnorm(80)
  fit <- lm(yy ~ ., data = data.frame(yy, X))
  a <- restriktor(fit, constraints = "x1 - x2 > 0.1; x3 > 0")
  b <- restriktor(fit, constraints = paste("1000*x1 - 1000*x2 > 100; x3 > 0;",
                                           "1/3*x1 - 1/3*x2 > 1/30"))
  expect_equal(nrow(b$constraints), 2L)
  expect_equal(coef(b), coef(a), tolerance = 1e-10)
})
