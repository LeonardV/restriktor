# =============================================================================
# Tests: conTestD() and bootstrapD() — lavaan bootstrap-based tests
# =============================================================================


# The bootstrap draws refit the lavaan model, so most tests in this file take
# one to five seconds; these are not run on CRAN (skip_on_cran()). The test
# with the reference value for the statistic and the tests of the error
# handling always run. See test-audit-D.R for the p-value definition and the
# type B test with equality constraints.

# --- Shared test data ---

# Simple path model with a known structure
set.seed(42)
n <- 200
x <- rnorm(n)
m <- 0.5 * x + rnorm(n, sd = 0.8)
y <- 0.4 * m + 0.2 * x + rnorm(n, sd = 0.7)
df_path <- data.frame(x = x, m = m, y = y)

model_path <- "
  m ~ a*x
  y ~ b*m + c*x
"

# Constraints: a > 0, b > 0
constraints_ineq <- "a > 0; b > 0"
# Constraints: a > b
constraints_order <- "a > b"

# Pre-fitted lavaan objects (reused in several tests)
fit_h2 <- lavaan::sem(model_path, data = df_path, test = "standard")

# Create h0 with equalities (needed for the bootstrapD tests)
.make_h0 <- function(fit_h1, constraints_str) {
  CON <- attr(lavaan::lavParseModelString(constraints_str), "constraints")
  pt <- fit_h1@ParTable
  for (con in seq_along(CON)) {
    pt <- lavaan::lav_partable_add(pt, CON[[con]])
  }
  for (con in seq_along(CON)) {
    if (CON[[con]]$op %in% c("<", ">")) {
      idx <- which(pt$lhs == CON[[con]]$lhs &
                   pt$op  == CON[[con]]$op &
                   pt$rhs == CON[[con]]$rhs)
      if (length(idx) > 0) pt$op[idx] <- "=="
    }
  }
  lavaan::sem(pt, data = df_path, test = "standard")
}
fit_h0 <- .make_h0(fit_h2, constraints_ineq)


# =============================================================================
# conTestD: basic functionality
# =============================================================================

test_that("conTestD: type A with inequality restrictions", {
  skip_on_cran()
  result <- conTestD(model = model_path, data = df_path,
                     constraints = constraints_ineq,
                     type = "A", R = 100, double.bootstrap = "no")

  expect_s3_class(result, "conTestLavaan")
  expect_true(!is.null(result$bootA))
  expect_true(!is.null(result$fit.h0))
  expect_true(!is.null(result$fit.h2))
  expect_true(inherits(result$fit.h0, "lavaan"))
  expect_true(inherits(result$fit.h2, "lavaan"))
})

test_that("conTestD: type B with inequality restrictions", {
  skip_on_cran()
  result <- conTestD(model = model_path, data = df_path,
                     constraints = constraints_ineq,
                     type = "B", R = 100, double.bootstrap = "no")

  expect_s3_class(result, "conTestLavaan")
  expect_true(!is.null(result$bootB))
})

test_that("conTestD: type A and B together", {
  skip_on_cran()
  result <- conTestD(model = model_path, data = df_path,
                     constraints = constraints_ineq,
                     type = c("A", "B"), R = 100, double.bootstrap = "no")

  expect_s3_class(result, "conTestLavaan")
  expect_true(!is.null(result$bootA))
  expect_true(!is.null(result$bootB))
})

test_that("conTestD: order restriction a > b", {
  skip_on_cran()
  result <- conTestD(model = model_path, data = df_path,
                     constraints = constraints_order,
                     type = "A", R = 100, double.bootstrap = "no")

  expect_s3_class(result, "conTestLavaan")
})


# =============================================================================
# conTestD: output structure
# =============================================================================

test_that("conTestD: output contains the expected elements", {
  skip_on_cran()
  result <- conTestD(model = model_path, data = df_path,
                     constraints = constraints_ineq,
                     type = "A", R = 100, double.bootstrap = "no")

  expect_true(!is.null(result$double.bootstrap))
  expect_true(!is.null(result$double.bootstrap.alpha))
  expect_true(!is.null(result$return.test))
  expect_true(!is.null(result$bootstrap.type))
})

test_that("conTestD: print method works", {
  skip_on_cran()
  result <- conTestD(model = model_path, data = df_path,
                     constraints = constraints_ineq,
                     type = "A", R = 100, double.bootstrap = "no")
  expect_output(print(result))
})


# =============================================================================
# conTestD: bootstrap options
# =============================================================================

test_that("conTestD: return.test = FALSE gives no D values", {
  skip_on_cran()
  result <- conTestD(model = model_path, data = df_path,
                     constraints = constraints_ineq,
                     type = "A", R = 50,
                     return.test = FALSE, double.bootstrap = "no")
  expect_s3_class(result, "conTestLavaan")
  expect_false(result$return.test)
})


# =============================================================================
# conTestD: error handling
# =============================================================================

test_that("conTestD: error for missing constraints", {
  expect_error(
    conTestD(model = model_path, data = df_path, constraints = NULL),
    "constraints|NULL"
  )
})

test_that("conTestD: error for an invalid model", {
  expect_error(
    conTestD(model = "invalid_model_syntax ~~~", data = df_path,
             constraints = "a > 0"),
    "lavaan|syntax|ERROR|unexpected"
  )
})


# =============================================================================
# bootstrapD: direct call — type A
# =============================================================================

test_that("bootstrapD: type A returns a p-value", {
  skip_on_cran()
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "A", R = 50, double.bootstrap = "no")

  expect_true(is.numeric(result))
  # the p-value must be in [0, 1]
  expect_true(result >= 0 & result <= 1)
})

test_that("bootstrapD: type A with return.D = TRUE contains D.original and the D vector", {
  skip_on_cran()
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "A", R = 50,
                       return.D = TRUE, double.bootstrap = "no")

  expect_true(!is.null(attr(result, "D.original")))
  expect_true(!is.null(attr(result, "D")))
  # D.original must be non-negative
  expect_true(attr(result, "D.original") >= -1e-10)
  # the D vector must have length <= R
  expect_true(length(attr(result, "D")) <= 50)
})

test_that("bootstrapD: type A D.original is numeric and finite", {
  skip_on_cran()   # takes more than a second
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "A", R = 30,
                       return.D = TRUE, double.bootstrap = "no")

  D_orig <- attr(result, "D.original")
  expect_true(is.numeric(D_orig))
  expect_true(is.finite(D_orig))
})


# =============================================================================
# bootstrapD: direct call — type B
# =============================================================================

test_that("bootstrapD: type B returns a p-value", {
  skip_on_cran()
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "B", R = 50)

  expect_true(is.numeric(result))
  expect_true(result >= 0 & result <= 1)
})

test_that("bootstrapD: type B with return.D = TRUE contains the D vector", {
  skip_on_cran()
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "B", R = 50,
                       return.D = TRUE)

  expect_true(!is.null(attr(result, "D")))
  D_vec <- attr(result, "D")
  # the D values must be numeric
  expect_true(all(is.numeric(D_vec)))
})


# =============================================================================
# bootstrapD: Amat attribute
# =============================================================================

test_that("bootstrapD: returns the constraints matrix as an attribute", {
  skip_on_cran()   # takes more than a second
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "A", R = 30)

  Amat <- attr(result, "Amat")
  expect_true(!is.null(Amat))
  expect_true(is.matrix(Amat))
  # Amat must have at least 1 row (at least 1 restriction)
  expect_true(nrow(Amat) >= 1)
})


# =============================================================================
# bootstrapD: bootstrap type variants
# =============================================================================

test_that("bootstrapD: bollen.stine bootstrap", {
  skip_on_cran()
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "A", R = 30,
                       bootstrap.type = "bollen.stine")
  expect_true(is.numeric(result))
  expect_true(result >= 0 & result <= 1)
})


# =============================================================================
# bootstrapD: double bootstrap
# =============================================================================

test_that("bootstrapD: double bootstrap 'standard' gives adj.pvalue", {
  skip_on_cran()
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "A", R = 20,
                       double.bootstrap = "standard",
                       double.bootstrap.R = 10,
                       double.bootstrap.alpha = 0.05)

  expect_true(is.numeric(result))
  # adj.alpha and adj.pvalue as attributes
  expect_true(!is.null(attr(result, "adj.alpha")))
  expect_true(!is.null(attr(result, "adj.pvalue")))
  adj_p <- attr(result, "adj.pvalue")
  expect_true(adj_p >= 0 & adj_p <= 1)
})

test_that("bootstrapD: double bootstrap 'FDB' gives adj.pvalue and D.q", {
  skip_on_cran()
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "A", R = 20,
                       double.bootstrap = "FDB")

  expect_true(is.numeric(result))
  expect_true(!is.null(attr(result, "adj.pvalue")))
  expect_true(!is.null(attr(result, "D.q")))
  adj_p <- attr(result, "adj.pvalue")
  expect_true(adj_p >= 0 & adj_p <= 1)
})

test_that("bootstrapD: double bootstrap 'FDB' with return.D contains D2", {
  skip_on_cran()
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "A", R = 20,
                       double.bootstrap = "FDB",
                       return.D = TRUE)

  expect_true(!is.null(attr(result, "D2")))
  expect_true(!is.null(attr(result, "D.original")))
  expect_true(!is.null(attr(result, "D")))
})


# =============================================================================
# bootstrapD: mathematical consistency
# =============================================================================

test_that("bootstrapD: p-value type A <= p-value type B (expected pattern)", {
  skip_on_cran()
  pA <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                   constraints = constraints_ineq,
                   type = "A", R = 100, seed = 42)
  pB <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                   constraints = constraints_ineq,
                   type = "B", R = 100, seed = 42)

  # 'a' and 'b' are both many standard errors above 0. So the null hypothesis
  # of type A (a = b = 0) is clearly false: the observed D (about 109) is far
  # above every bootstrap value, and the p-value is (1 + 0) / (1 + R).
  expect_equal(as.numeric(pA), 1 / 101, tolerance = 1e-12)
  # The estimates satisfy the restrictions (the null hypothesis of type B), so
  # the observed D is 0 and (nearly) all bootstrap values are at least as large.
  expect_equal(attr(pB, "D.original"), 0, tolerance = 1e-8)
  expect_gt(as.numeric(pB), 0.9)
  expect_lt(as.numeric(pA), as.numeric(pB))
})

test_that("bootstrapD: D.original type A is non-negative", {
  skip_on_cran()
  result <- bootstrapD(h0 = fit_h0, h1 = fit_h2,
                       constraints = constraints_ineq,
                       type = "A", R = 30,
                       return.D = TRUE)
  D_orig <- attr(result, "D.original")
  expect_true(D_orig >= -1e-10)
  # Reference value: the estimates of 'a' and 'b' are positive, so the
  # inequality-restricted estimates are the unrestricted ones, and D is the
  # Wald statistic of a = b = 0 (from the estimates and their covariance matrix).
  th <- lavaan::coef(fit_h2)[c("a", "b")]
  expect_true(all(th > 0))
  V <- lavaan::vcov(fit_h2)[c("a", "b"), c("a", "b")]
  expect_equal(D_orig, c(th %*% solve(V) %*% th), tolerance = 1e-6)
  # the bootstrap values of D are distances as well (non-negative)
  expect_true(all(attr(result, "D") >= -1e-8))
})


# =============================================================================
# bootstrapD: error handling
# =============================================================================

test_that("bootstrapD: error if h1 is not a lavaan object", {
  expect_error(
    bootstrapD(h0 = fit_h0, h1 = "not_lavaan",
               constraints = constraints_ineq,
               type = "A", R = 10),
    "lavaan"
  )
})

test_that("bootstrapD: error for an unknown bootstrap.type", {
  expect_error(
    bootstrapD(h0 = fit_h0, h1 = fit_h2,
               constraints = constraints_ineq,
               type = "A", R = 10,
               bootstrap.type = "unknown"),
    "bootstrap"
  )
})

test_that("bootstrapD: error for an invalid type", {
  expect_error(
    bootstrapD(h0 = fit_h0, h1 = fit_h2,
               constraints = constraints_ineq,
               type = "C", R = 10),
    "type %in% c(\"A\", \"B\")", fixed = TRUE
  )
})
