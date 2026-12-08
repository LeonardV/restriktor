# =============================================================================
# Tests: Helper functions
# make_positive_semi_definite, nchoosek, GaussianElimination
# =============================================================================

# --- make_positive_semi_definite ---

test_that("make_positive_semi_definite keeps a positive definite matrix", {
  mat <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  result <- restriktor:::make_positive_definite(mat)
  
  # The result must be square with the same dimension
  expect_equal(nrow(result$corr), 2)
  expect_equal(ncol(result$corr), 2)
  
  # The eigenvalues must be positive
  ev <- eigen(result$corr)$values
  expect_true(all(ev > 0))
  
  # The result must be close to the original
  expect_equal(result$corr, mat, tolerance = 1e-10)
})

test_that("make_positive_semi_definite corrects a near-singular matrix", {
  # Create a nearly singular matrix
  mat <- matrix(c(1, 0.9999999, 0.9999999, 1), 2, 2)
  result <- restriktor:::make_positive_definite(mat, 
                                                tolerance = 1e-15, 
                                                ridge_constant = 1e-05)
  
  # Must be invertible after the correction
  expect_no_error(solve(result$corr))
  
  # The eigenvalues must be strictly positive
  ev <- eigen(result$corr)$values
  expect_true(all(ev > 0))
})

test_that("make_positive_semi_definite handles the identity matrix correctly", {
  mat <- diag(5)
  result <- restriktor:::make_positive_definite(mat)
  expect_equal(result$corr, mat, tolerance = 1e-12)
})

test_that("make_positive_semi_definite applies ridging to a singular matrix", {
  # Rank-deficient matrix: column 3 = column 1 + column 2
  mat <- matrix(c(1, 0.8, 0.8,
                  0.8, 1, 0.8,
                  0.8, 0.8, 1), 3, 3)
  # Force singularity
  mat[3, ] <- mat[1, ] + mat[2, ] - mat[3, ]
  mat[, 3] <- mat[, 1] + mat[, 2] - mat[, 3]
  mat <- (mat + t(mat)) / 2
  
  result <- restriktor:::make_positive_definite(mat, ridge_constant = 1e-04)
  
  # After the correction the matrix must be invertible
  inv_result <- try(solve(result$corr), silent = TRUE)
  expect_false(inherits(inv_result, "try-error"))
})


# --- nchoosek ---

test_that("nchoosek gives the correct combinations for n=4, k=2", {
  result <- restriktor:::nchoosek(4, 2)
  
  # C(4,2) = 6 combinations, each of length 2
  expect_equal(nrow(result), 2)
  expect_equal(ncol(result), 6)
  
  # Each column must contain unique elements from 1:4
  for (j in 1:ncol(result)) {
    expect_true(all(result[, j] %in% 1:4))
    expect_equal(length(unique(result[, j])), 2)
  }
  
  # All combinations must be unique
  combos <- apply(result, 2, paste, collapse = "-")
  expect_equal(length(unique(combos)), 6)
})

test_that("nchoosek gives the correct combinations for n=5, k=3", {
  result <- restriktor:::nchoosek(5, 3)
  expect_equal(nrow(result), 3)
  expect_equal(ncol(result), choose(5, 3))
})

test_that("nchoosek gives an error for invalid input", {
  expect_error(restriktor:::nchoosek(3, 5), "0 <= k <= n")
  expect_error(restriktor:::nchoosek("a", 2), "non-NA numeric scalars")
  expect_error(restriktor:::nchoosek(NA, 2), "non-NA numeric scalars")
})

test_that("nchoosek works for k=1 (trivial combinations)", {
  result <- restriktor:::nchoosek(5, 1)
  expect_equal(nrow(result), 1)
  expect_equal(ncol(result), 5)
  expect_equal(as.vector(result), 1:5)
})


# --- GaussianElimination ---

test_that("GaussianElimination solves a simple system", {
  # 2x + y = 5, x + 3y = 10 => x = 1, y = 3
  A <- matrix(c(2, 1, 1, 3), 2, 2)
  B <- matrix(c(5, 10), 2, 1)
  result <- restriktor:::GaussianElimination(A, B)
  
  # Check the rank
  expect_equal(result$rank, 2)
  
  # The solution is in the last column of E
  solution <- result$E[, ncol(result$E)]
  expect_equal(solution, c(1, 3), tolerance = 1e-10)
})

test_that("GaussianElimination detects the rank correctly", {
  # Rank-deficient matrix
  A <- matrix(c(1, 2, 2, 4), 2, 2)
  result <- restriktor:::GaussianElimination(A)
  expect_equal(result$rank, 1)
})

test_that("GaussianElimination reduces the identity correctly", {
  A <- diag(3)
  result <- restriktor:::GaussianElimination(A)
  expect_equal(result$rank, 3)
  expect_equal(result$E, diag(3))
})

test_that("GaussianElimination returns the pivot columns", {
  A <- matrix(c(1, 0, 0, 0, 1, 0, 0, 0, 1), 3, 3)
  result <- restriktor:::GaussianElimination(A)
  expect_equal(result$pivot, c(1, 2, 3))
})

test_that("GaussianElimination handles a non-square matrix", {
  # 2 equations, 3 unknowns
  A <- matrix(c(1, 0, 0, 1, 1, 1), 2, 3)
  result <- restriktor:::GaussianElimination(A)
  expect_equal(result$rank, 2)
})
