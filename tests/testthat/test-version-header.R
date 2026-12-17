# =============================================================================
# Tests: header line with the version of restriktor in print() and summary()
# output, e.g., "restriktor (0.7): restricted linear model:"
# =============================================================================

hdr <- function(txt) {
  paste0("restriktor (", packageDescription("restriktor", fields = "Version"),
         "): ", txt)
}
has_line <- function(out, line) any(trimws(out) == line)

set.seed(1)
n <- 50
DATA <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
DATA$y <- 0.2 * DATA$x1 + 0.2 * DATA$x2 + rnorm(n)
fit_lm <- lm(y ~ x1 + x2, data = DATA)
con <- "x1 > 0; x2 > 0"

test_that("print and summary of restriktor objects show the version", {
  fits <- list(
    "linear model" = fit_lm,
    "generalized linear model" = glm(I(y > 0) ~ x1 + x2, family = binomial, data = DATA),
    "robust linear model" = MASS::rlm(y ~ x1 + x2, data = DATA, method = "MM"))
  for (type in names(fits)) {
    r <- restriktor(fits[[type]], constraints = con)
    expect_true(has_line(capture.output(print(r)), hdr(paste0("restricted ", type, ":"))))
    expect_true(has_line(capture.output(print(summary(r))), hdr(paste0("restricted ", type, ":"))))
  }
  r_mlm <- restriktor(lm(cbind(y, x1) ~ x2, data = DATA), constraints = "y.x2 > 0")
  expect_true(has_line(capture.output(print(summary(r_mlm))),
                       hdr("restricted multivariate linear model:")))
})

test_that("iht(), iht_joint() and conTestD() show the version", {
  r <- restriktor(fit_lm, constraints = con)
  expect_true(has_line(capture.output(print(iht(r))), hdr("restricted hypothesis tests:")))
  expect_true(has_line(capture.output(print(iht(r, type = "A"))), hdr("restricted hypothesis tests:")))
  expect_true(has_line(capture.output(print(iht_joint(fit_lm, constraints = con))),
                       hdr("joint restricted hypothesis test (Wolak, 1989, Theorem 1):")))
  skip_if_not_installed("lavaan")
  out <- suppressMessages(suppressWarnings(
    conTestD(model = "y ~ b1*x1 + b2*x2", data = DATA, constraints = "b1 > 0; b2 > 0", R = 10,
             double.bootstrap = "no")))
  expect_true(has_line(capture.output(print(out)), hdr("restricted hypothesis tests:")))
})

test_that("no header line starts with 'Restriktor:' anymore", {
  r <- restriktor(fit_lm, constraints = con)
  out <- c(capture.output(print(summary(r))), capture.output(print(iht(r))))
  expect_false(any(grepl("^\\s*Restriktor:", out)))
})
