# goric_CI(): the result should not depend on how a hypothesis is written.
# Redundant rows (a constraint repeated with a factor, an equality implied by
# other equalities, an inequality implied by the equalities) used to switch
# the inversion CI to the bootstrap or to make solve.QP() fail.
skip_on_cran()

set.seed(123)
n <- 90
g <- factor(rep(c("a", "b", "c"), each = n / 3))
y <- rnorm(n, mean = c(0, 0.5, 0.2)[g])
fit_red <- lm(y ~ -1 + g)

ci_red <- function(h, comparison, method = "invert", type = "goric") {
  o <- suppressMessages(goric(fit_red, hypotheses = list(H1 = h),
                              comparison = comparison, type = type))
  goric_CI(o, method = method, B = 200, seed = 1)$difference
}

test_that("redundant rows give the same goric_CI as the reduced hypothesis", {
  sets <- list(
    c("ga < gb", "ga < gb; 2*ga < 2*gb", "ga < gb; 3*ga < 3*gb; ga < gb"),
    c("ga = gb", "ga = gb; 2*ga = 2*gb", "ga = gb; 2*ga > 2*gb"),
    c("ga - gb = 0.2", "ga - gb = 0.2; 2*ga - 2*gb = 0.4"),
    c("ga = gb; gb = gc", "ga = gb; gb = gc; ga = gc"))
  for (s in sets) for (cmp in c("complement", "unconstrained")) {
    ref <- ci_red(s[1], cmp)
    for (h in s[-1]) {
      out <- ci_red(h, cmp)
      expect_identical(out$CI_method, ref$CI_method, info = h)
      expect_equal(out$lower, ref$lower, info = h)
      expect_equal(out$upper, ref$upper, info = h)
    }
  }
  # bootstrap and GORICA
  expect_equal(ci_red("ga - gb = 0.2; 2*ga - 2*gb = 0.4", "unconstrained", "boot")[, c("lower", "upper")],
               ci_red("ga - gb = 0.2", "unconstrained", "boot")[, c("lower", "upper")])
  expect_equal(ci_red("ga = gb; 2*ga = 2*gb", "unconstrained", type = "gorica")[, c("lower", "upper")],
               ci_red("ga = gb", "unconstrained", type = "gorica")[, c("lower", "upper")])
})

test_that("goric_CI_reduce_constraints() keeps a basis and the strictest inequality", {
  red <- restriktor:::goric_CI_reduce_constraints
  r <- red(rbind(c(1, -1, 0), c(0, 1, -1), c(1, 0, -1)), c(0, 0, 0), 3)
  expect_equal(nrow(r$Amat), 2L); expect_equal(r$neq, 2L)
  r <- red(rbind(c(1, -1), c(2, -2), c(1, -1)), c(0, 1, -1), 0) # x >= 0, x >= .5, x >= -1
  expect_equal(nrow(r$Amat), 1L); expect_equal(r$rhs / r$Amat[1, 1], 0.5)
  r <- red(rbind(c(1, -1), c(2, -2)), c(0, 0), 1)               # equality implies the inequality
  expect_equal(nrow(r$Amat), 1L); expect_equal(r$neq, 1L)
  r <- red(rbind(c(1, -1, 0), c(0, 1, -1), c(1, 0, -1)), c(0, 0, 0), 0) # kept (other directions)
  expect_equal(nrow(r$Amat), 3L)
  # nearly (but not exactly) parallel rows are different constraints
  expect_equal(nrow(red(rbind(c(1, 0), c(1, 1e-5)), c(0, 0), 0)$Amat), 2L)
  expect_equal(nrow(red(rbind(c(1, 0), c(1, 1e-5)), c(0, 0), 1)$Amat), 2L)
  # a row on a large scale does not make another row 'zero'
  expect_equal(nrow(red(rbind(c(1e9, 0), c(0, 1)), c(0, 0), 0)$Amat), 2L)
  # conflicting rows are kept (0 >= 1; a = b and 2a = 2b + 1)
  expect_equal(nrow(red(rbind(c(1, -1), c(0, 0)), c(0, 1), 0)$Amat), 2L)
  expect_equal(nrow(red(rbind(c(1, -1), c(2, -2)), c(0, 1), 2)$Amat), 2L)
  expect_equal(nrow(red(rbind(c(1, -1, 0), c(2, -2, 0), c(0, 1, -1)), c(0, 1, 0), 2)$Amat), 3L)
  expect_equal(nrow(red(rbind(c(1, -1), c(1, -1)), c(0, 5), 2, s = c(1e6, 1e6))$Amat), 2L)
})

test_that("goric(CI = TRUE) computes the CIs for redundant equalities", {
  o <- suppressMessages(goric(fit_red, hypotheses = list(H1 = "ga = gb; 2*ga = 2*gb"),
                              CI = TRUE, CI_B = 200))
  expect_false(is.null(o$CI))
})
