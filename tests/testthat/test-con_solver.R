# =============================================================================
# Tests: con_solver functions (constraint solvers via quadprog)
# =============================================================================

# --- con_solver_gorica ---

test_that("con_solver_gorica finds the unrestricted optimum if the restrictions are inactive", {
  # Estimates already in the feasible region: the restrictions are not binding
  est <- c(3, 2, 1)
  VCOV <- diag(3)
  # Restriction: x1 >= 0, x2 >= 0, x3 >= 0 (already satisfied)
  Amat <- diag(3)
  bvec <- rep(0, 3)
  meq <- 0L
  
  result <- restriktor:::con_solver_gorica(est, VCOV, Amat, bvec, meq)
  
  # The solution must be (almost) equal to the original estimates
  expect_equal(result$solution, est, tolerance = 1e-6)
})

test_that("con_solver_gorica satisfies inequality restrictions", {
  # Estimates: (−1, 2) with VCOV = I
  # Restriction: x1 >= 0
  est <- c(-1, 2)
  VCOV <- diag(2)
  Amat <- matrix(c(1, 0), nrow = 1)
  bvec <- 0
  meq <- 0L
  
  result <- restriktor:::con_solver_gorica(est, VCOV, Amat, bvec, meq)
  
  # x1 must be >= 0 (restriction active)
  expect_true(result$solution[1] >= -1e-10)
  # x2 must be free (unchanged ≈ 2)
  expect_equal(result$solution[2], 2, tolerance = 1e-6)
})

test_that("con_solver_gorica satisfies equality restrictions", {
  # Estimates: (3, 1) with VCOV = I
  # Equality restriction: x1 = x2
  est <- c(3, 1)
  VCOV <- diag(2)
  Amat <- matrix(c(1, -1), nrow = 1)
  bvec <- 0
  meq <- 1L
  
  result <- restriktor:::con_solver_gorica(est, VCOV, Amat, bvec, meq)
  
  # x1 must equal x2
  expect_equal(result$solution[1], result$solution[2], tolerance = 1e-6)
  # The optimal value is the mean: (3+1)/2 = 2
  expect_equal(result$solution[1], 2, tolerance = 1e-6)
})

test_that("con_solver_gorica with the ordering x1 >= x2 >= x3", {
  est <- c(1, 3, 2)  # order violated
  VCOV <- diag(3)
  # x1 - x2 >= 0 and x2 - x3 >= 0
  Amat <- matrix(c(1, -1, 0,
                    0,  1, -1), nrow = 2, byrow = TRUE)
  bvec <- c(0, 0)
  meq <- 0L
  
  result <- restriktor:::con_solver_gorica(est, VCOV, Amat, bvec, meq)
  
  # The solution must be ordered: x1 >= x2 >= x3
  expect_true(result$solution[1] >= result$solution[2] - 1e-10)
  expect_true(result$solution[2] >= result$solution[3] - 1e-10)
})


# --- con_solver_lm ---

test_that("con_solver_lm finds the restricted solution for a simple regression", {
  set.seed(42)
  n <- 50
  X <- cbind(1, rnorm(n), rnorm(n))
  beta_true <- c(1, 0.5, -0.3)
  y <- X %*% beta_true + rnorm(n, sd = 0.5)
  
  # Restriction: beta2 >= 0 (already satisfied in beta_true)
  Amat <- matrix(c(0, 1, 0), nrow = 1)
  bvec <- 0
  meq <- 0L
  
  result <- restriktor:::con_solver_lm(X, y, w = NULL, Amat, bvec, meq)
  
  # Restricted estimate beta2 >= 0
  expect_true(result$qp$solution[2] >= -1e-10)
  
  # s2 must be positive
  expect_true(all(result$s2 > 0))
})

test_that("con_solver_lm converges with equality restrictions", {
  set.seed(123)
  n <- 100
  X <- cbind(1, rnorm(n), rnorm(n))
  y <- X %*% c(2, 1, 1) + rnorm(n)
  
  # Equality: beta2 = beta3
  Amat <- matrix(c(0, 1, -1), nrow = 1)
  bvec <- 0
  meq <- 1L
  
  result <- restriktor:::con_solver_lm(X, y, w = NULL, Amat, bvec, meq)
  
  # beta2 must be (almost) equal to beta3
  expect_equal(result$qp$solution[2], result$qp$solution[3], tolerance = 1e-6)
})

test_that("con_solver_lm gives the same result as OLS without restrictions", {
  set.seed(99)
  n <- 50
  X <- cbind(1, rnorm(n))
  y <- X %*% c(1, 2) + rnorm(n, sd = 0.5)
  
  # Trivial restriction: always satisfied (no real restriction)
  Amat <- matrix(c(0, 1), nrow = 1)
  bvec <- -100  # beta1 >= -100 (always true)
  meq <- 0L
  
  result <- restriktor:::con_solver_lm(X, y, w = NULL, Amat, bvec, meq)
  ols <- lm.fit(X, y)
  
  expect_equal(result$qp$solution, unname(coef(ols)), tolerance = 1e-4)
})
