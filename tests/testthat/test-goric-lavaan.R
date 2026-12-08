# =============================================================================
# Tests: goric() for lavaan objects -- parameter names and labels, defined
# parameters, standardized estimates, and the VCOV message
# =============================================================================

# --- A5: lavaan, standardized, defined parameters ------------------------------

test_that("A5: standardized lavaan estimates of ':=' parameters are found", {
  skip_if_not_installed("lavaan")
  set.seed(1)
  d_lav <- data.frame(x = rnorm(100))
  d_lav$y <- 0.5 * d_lav$x + rnorm(100)
  d_lav$z <- 0.4 * d_lav$x + rnorm(100)
  # a constraint row before the defined parameter
  fit_lav <- lavaan::sem("y ~ a*x\nz ~ b*x\na == b\ntotal := a + b", data = d_lav)
  g <- suppressMessages(goric(fit_lav, hypotheses = list(H = "total > 0"), standardized = TRUE))
  expect_equal(g$result$model, c("H", "complement"))
  std <- lavaan::standardizedSolution(fit_lav)
  expect_equal(unname(g$b.unrestr["total"]), std$est.std[std$lhs == "total"], tolerance = 1e-6)
})


# --- lavaan: duplicate labels (equality-constrained parameters) ---------------------

test_that("goric() for lavaan with a label used for more than one parameter", {
  set.seed(3)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  d$y <- .3 * d$x1 + .3 * d$x2 + .1 * d$x3 + rnorm(n)
  fit_lav <- lavaan::sem("y ~ a*x1 + a*x2 + c*x3", data = d)
  est <- restriktor:::con_gorica_est_lav(fit_lav)
  expect_false(any(duplicated(names(est$estimate)[names(est$estimate) != ""])))
  expect_equal(nrow(est$VCOV), length(est$estimate))
  fit <- suppressMessages(goric(fit_lav, hypotheses = list(H1 = "a > c")))
  expect_s3_class(fit, "con_goric")
})


# --- lavaan: hypotheses with lavaan's own parameter names ------------------------

test_that("goric() for lavaan: lavaan names (with/without spaces) and restriktor names give the same result as labels", {
  set.seed(3)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  d$y <- .4 * d$x1 + .2 * d$x2 + rnorm(n)
  fit  <- lavaan::sem("y ~ x1 + x2 + x3", data = d)
  fitl <- lavaan::sem("y ~ a*x1 + b*x2 + c*x3", data = d)
  r_lab <- suppressMessages(goric(fitl, hypotheses = list(H1 = "a > b > c")))
  r1 <- suppressMessages(goric(fit, hypotheses = list(H1 = "y~x1 > y~x2 > y~x3")))
  r2 <- suppressMessages(goric(fit, hypotheses = list(H1 = "y ~ x1 > y ~ x2 > y ~ x3")))
  r3 <- suppressMessages(goric(fit, hypotheses = list(H1 = "y.on.x1 > y.on.x2 > y.on.x3")))
  for (r in list(r1, r2, r3)) expect_equal(r$result[, 2:4], r_lab$result[, 2:4])
  # goricac: same number of nuisance parameters as with labels
  ra  <- suppressMessages(goric(fit,  hypotheses = list(H1 = "y~x1 > y~x2"), type = "goricac"))
  ral <- suppressMessages(goric(fitl, hypotheses = list(H1 = "a > b"), type = "goricac"))
  expect_equal(ra$result$penalty, ral$result$penalty)
  # unknown name: informative error with the available names
  expect_error(suppressMessages(goric(fit, hypotheses = list(H1 = "y~x1 > y~x9"))),
               "available names are")
})


test_that("lavaan names for multiple groups and latent variables", {
  set.seed(3)
  d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), g = rep(1:2, each = 100))
  d$y <- .3 * d$x1 + rnorm(200)
  fitg <- lavaan::sem("y ~ x1 + x2", data = d, group = "g")
  est <- restriktor:::con_gorica_est_lav(fitg)
  expect_true(all(c("y.on.x1", "y.on.x1.g2") %in% names(est$estimate)))
  expect_s3_class(suppressMessages(goric(fitg, hypotheses = list(H1 = "y~x1 > y~x1.g2"))),
                  "con_goric")
  fcfa <- lavaan::cfa("visual =~ x1 + x2 + x3", data = lavaan::HolzingerSwineford1939)
  expect_s3_class(suppressMessages(goric(fcfa, hypotheses = list(H1 = "visual=~x2 > visual=~x3"))),
                  "con_goric")
})


# --- lavaan: standardized = TRUE with equality constraints ('==') ------------------

test_that("standardized estimates are matched by parameter (also with '==' rows before ':=')", {
  set.seed(3)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  d$y <- .4 * d$x1 + .2 * d$x2 + .1 * d$x3 + rnorm(n)
  fit <- lavaan::sem("y ~ a*x1 + b*x2 + c*x3\n a == b\n d := a - c", data = d)
  est <- restriktor:::con_gorica_est_lav(fit, standardized = TRUE)
  ss <- lavaan::standardizedSolution(fit)
  expect_true("d" %in% names(est$estimate))
  expect_equal(unname(est$estimate[c("a", "b", "c", "d")]),
               ss$est.std[match(c("a", "b", "c", "d"), ss$label)], tolerance = 1e-8)
  expect_equal(nrow(est$VCOV), length(est$estimate))
  expect_s3_class(suppressMessages(goric(fit, hypotheses = list(H1 = "d > 0"), standardized = TRUE)),
                  "con_goric")
})


# --- message on the covariance matrix from vcov() -------------------------------------

test_that("VCOV message: none for lavaan with ML (normal likelihood), a hint for 'wishart'", {
  set.seed(3)
  d <- data.frame(x1 = rnorm(100), x2 = rnorm(100))
  d$y <- .3 * d$x1 + rnorm(100)
  fit_ml <- lavaan::sem("y ~ a*x1 + b*x2", data = d)
  fit_w  <- lavaan::sem("y ~ a*x1 + b*x2", data = d, likelihood = "wishart")
  g_ml <- goric(fit_ml, hypotheses = list(H1 = "a > b"))
  expect_false(any(grepl("vcov()", g_ml$run_messages, fixed = TRUE)))
  g_w <- suppressMessages(goric(fit_w, hypotheses = list(H1 = "a > b")))
  expect_true(any(grepl("likelihood = 'normal'", gsub("\n", " ", g_w$run_messages))))
  expect_true(any(grepl("VCOV = <covariance matrix>", gsub("\n", " ", g_w$run_messages))))
})


# lavaan, standardized = TRUE, shared labels ---------------------------------

test_that("standardized = TRUE uses all standardized estimates of parameters with a shared label", {
  skip_if_not_installed("lavaan")
  set.seed(2); n <- 200
  x1 <- rnorm(n); x2 <- rnorm(n, sd = 2); m <- .3 * x1 + .3 * x2 + rnorm(n)
  y <- .4 * m + .2 * x1 + rnorm(n)
  d <- data.frame(x1, x2, m, y)
  fit <- lavaan::sem("m ~ a*x1 + a*x2\n y ~ b*m + c*x1\n ind := a*b", data = d)
  # lavaan's warning on the ambiguous standardized value of 'ind' is muffled
  expect_no_warning(est <- restriktor:::con_gorica_est_lav(fit, standardized = TRUE))
  expect_identical(est$shared_defined, list(ind = "a"))
  ss <- suppressWarnings(lavaan::standardizedSolution(fit))
  expect_true(all(c("m.on.x1", "m.on.x2") %in% names(est$estimate)))
  expect_false("a" %in% names(est$estimate))
  expect_equal(unname(est$estimate["m.on.x2"]),
               ss$est.std[ss$lhs == "m" & ss$rhs == "x2" & ss$op == "~"])
  expect_equal(unname(est$estimate["ind"]), ss$est.std[ss$op == ":="])
  # unstandardized: still one 'a'
  est_u <- restriktor:::con_gorica_est_lav(fit, standardized = FALSE)
  expect_true("a" %in% names(est_u$estimate))
  expect_false("m.on.x2" %in% names(est_u$estimate))
  # label 'a' cannot be used; informative error
  expect_error(goric(fit, hypotheses = list(H1 = "a > 0"), standardized = TRUE),
               "cannot be used in the hypotheses")
  # fixed ratio (fixed.x = TRUE): cannot be evaluated jointly
  expect_error(goric(fit, hypotheses = list(H1 = "m.on.x2 > m.on.x1"), standardized = TRUE),
               "cannot be evaluated jointly")
  # one of them, via the lavaan name, is fine
  g <- suppressMessages(goric(fit, hypotheses = list(H1 = "m~x2 > 0.3; b > 0"),
                              standardized = TRUE))
  expect_s3_class(g, "con_goric")
  # fixed.x = FALSE: jointly
  fit2 <- lavaan::sem("m ~ a*x1 + a*x2\n y ~ b*m + c*x1", data = d, fixed.x = FALSE)
  g2 <- suppressMessages(goric(fit2, hypotheses = list(H1 = "m.on.x2 > m.on.x1"),
                               standardized = TRUE))
  expect_s3_class(g2, "con_goric")
})


test_that("no message on shared labels if these are not used in the hypotheses", {
  skip_if_not_installed("lavaan")
  set.seed(2); n <- 200
  x1 <- rnorm(n); x2 <- rnorm(n, sd = 2); m <- .3 * x1 + .3 * x2 + rnorm(n)
  y <- .4 * m + .2 * x1 + rnorm(n)
  d <- data.frame(x1, x2, m, y)
  fit <- lavaan::sem("m ~ a*x1 + a*x2\n y ~ b*m + c*x1", data = d)
  g <- goric(fit, hypotheses = list(H1 = "b > 0; c > 0"), standardized = TRUE)
  expect_false(any(grepl("share", g$run_messages)))
})


test_that("standardized = TRUE: message if a defined parameter with a shared label is used", {
  skip_if_not_installed("lavaan")
  set.seed(2); n <- 200
  x1 <- rnorm(n); x2 <- rnorm(n, sd = 2); m <- .3 * x1 + .3 * x2 + rnorm(n)
  y <- .4 * m + .2 * x1 + rnorm(n)
  d <- data.frame(x1, x2, m, y)
  fit <- lavaan::sem("m ~ a*x1 + a*x2\n y ~ b*m + c*x1\n ind := a*b\n ind2 := 2*ind\n cb := c*b",
                     data = d)
  est <- suppressWarnings(restriktor:::con_gorica_est_lav(fit, standardized = TRUE))
  # also via another defined parameter ('ind2' uses 'ind')
  expect_identical(est$shared_defined, list(ind = "a", ind2 = "a"))
  # used in the hypotheses: restriktor message, no lavaan warning
  expect_no_warning(g <- suppressMessages(
    goric(fit, hypotheses = list(H1 = "ind > 0"), standardized = TRUE)))
  expect_true(any(grepl("defined parameter 'ind' is ambiguous", g$run_messages, fixed = TRUE)))
  # not used: no message on it
  g2 <- suppressMessages(goric(fit, hypotheses = list(H1 = "cb > 0"), standardized = TRUE))
  expect_false(any(grepl("ambiguous", g2$run_messages)))
  # unstandardized: nothing
  est_u <- restriktor:::con_gorica_est_lav(fit, standardized = FALSE)
  expect_null(est_u$shared_defined)
})
