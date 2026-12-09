# =============================================================================
# Tests: con_constraints (constraint parsing and construction of the matrices)
# =============================================================================


# =============================================================================
# 1. Character constraints with a numeric vector
# =============================================================================

test_that("con_constraints parses a single inequality restriction", {
  est <- c(x1 = 3, x2 = 1, x3 = 2)
  VCOV <- diag(3)
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = "x1 > x2"
  )
  
  # Check the structure of the output
  expect_type(result, "list")
  expect_named(result, c("CON", "parTable", "Amat", "bvec", "meq"))
  
  # No equality restrictions
  expect_equal(result$meq, 0L)
  
  # Amat must have 1 row (1 restriction)
  expect_equal(nrow(result$Amat), 1)
  expect_equal(ncol(result$Amat), 3)
  
  # bvec must have length 1 with value 0
  expect_equal(length(result$bvec), 1)
  expect_equal(result$bvec, 0)
  
  # Amat row: x1 - x2 >= 0 → coefficients (1, -1, 0)
  expect_equal(as.numeric(result$Amat[1, ]), c(1, -1, 0))
  
  # the CON object must exist
  expect_false(is.null(result$CON))
})


test_that("con_constraints parses equality restrictions correctly", {
  est <- c(x1 = 3, x2 = 1)
  VCOV <- diag(2)
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = "x1 == x2"
  )
  
  # One equality restriction
  expect_equal(result$meq, 1L)
  
  # Amat: x1 - x2 = 0 → coefficients (1, -1)
  expect_equal(nrow(result$Amat), 1)
  expect_equal(as.numeric(result$Amat[1, ]), c(1, -1))
  
  # bvec = 0
  expect_equal(result$bvec, 0)
})


test_that("con_constraints parses several inequalities", {
  est <- c(x1 = 3, x2 = 2, x3 = 1)
  VCOV <- diag(3)
  
  # Ordering: x1 > x2 > x3
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = "x1 > x2; x2 > x3"
  )
  
  expect_equal(result$meq, 0L)
  expect_equal(nrow(result$Amat), 2)
  
  # Row 1: x1 - x2 >= 0 → (1, -1, 0)
  # Row 2: x2 - x3 >= 0 → (0, 1, -1)
  expect_equal(as.numeric(result$Amat[1, ]), c(1, -1, 0))
  expect_equal(as.numeric(result$Amat[2, ]), c(0, 1, -1))
  
  expect_equal(result$bvec, c(0, 0))
})


test_that("con_constraints parses a mixed equality and inequality", {
  est <- c(x1 = 3, x2 = 2, x3 = 1)
  VCOV <- diag(3)
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = "x1 == x2; x2 > x3"
  )
  
  # 1 equality + 1 inequality
  expect_equal(result$meq, 1L)
  expect_equal(nrow(result$Amat), 2)
})


test_that("con_constraints parses a constraint with a constant rhs", {
  est <- c(x1 = 5, x2 = 2)
  VCOV <- diag(2)
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = "x1 > 2"
  )
  
  expect_equal(result$meq, 0L)
  expect_equal(nrow(result$Amat), 1)
  
  # bvec must be 2 (x1 >= 2)
  expect_equal(result$bvec, 2)
  
  # Amat: only the x1 coefficient = 1
  expect_equal(as.numeric(result$Amat[1, ]), c(1, 0))
})


test_that("con_constraints keeps the original constraints in CON", {
  est <- c(x1 = 3, x2 = 1)
  VCOV <- diag(2)
  constraints_text <- "x1 > x2"
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = constraints_text
  )
  
  expect_equal(result$CON$constraints, constraints_text)
})


test_that("con_constraints parses compound constraints (x1 > x2 > x3)", {
  est <- c(x1 = 3, x2 = 2, x3 = 1)
  VCOV <- diag(3)
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = "x1 > x2 > x3"
  )
  
  expect_equal(result$meq, 0L)
  # The compound constraint is split into 2 restrictions
  expect_equal(nrow(result$Amat), 2)
  expect_equal(as.numeric(result$Amat[1, ]), c(1, -1, 0))
  expect_equal(as.numeric(result$Amat[2, ]), c(0, 1, -1))
})


# =============================================================================
# 2. Matrix constraints
# =============================================================================

test_that("con_constraints accepts a constraint matrix", {
  est <- c(x1 = 3, x2 = 1, x3 = 2)
  VCOV <- diag(3)
  
  # x1 >= 0, x2 >= 0, x3 >= 0
  Amat <- diag(3)
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = Amat
  )
  
  # CON must be NULL for matrix input
  expect_null(result$CON)
  
  # Amat, bvec, meq must be correct
  expect_equal(nrow(result$Amat), 3)
  expect_equal(result$bvec, rep(0L, 3))
  expect_equal(result$meq, 0L)
})


test_that("con_constraints uses a custom bvec and meq for a matrix", {
  est <- c(x1 = 3, x2 = 1)
  VCOV <- diag(2)
  
  Amat <- matrix(c(1, -1), nrow = 1)
  bvec_custom <- 2  # x1 - x2 >= 2
  meq_custom  <- 0L
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = Amat, bvec = bvec_custom, meq = meq_custom
  )
  
  expect_equal(result$bvec, 2)
  expect_equal(result$meq, 0L)
})


test_that("con_constraints converts a vector to a matrix", {
  est <- c(x1 = 3, x2 = 1)
  VCOV <- diag(2)
  
  # Vector instead of matrix
  constraints_vec <- c(1, 0)
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = constraints_vec
  )
  
  # Must have been converted to a matrix with 1 row
  expect_true(is.matrix(result$Amat))
  expect_equal(nrow(result$Amat), 1)
})


# =============================================================================
# 3. lm model input
# =============================================================================

test_that("con_constraints works with an lm model and character constraints", {
  set.seed(42)
  n <- 50
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 2 + 0.5 * x1 + 0.3 * x2 + rnorm(n, sd = 0.5)
  model <- lm(y ~ x1 + x2)
  
  VCOV <- vcov(model)
  est  <- coef(model)
  
  result <- restriktor:::con_constraints(
    model = model, VCOV = VCOV, est = est,
    constraints = "x1 > x2"
  )
  
  expect_type(result, "list")
  expect_equal(result$meq, 0L)
  expect_equal(nrow(result$Amat), 1)
  # Intercept not involved: the Amat row must have 0 at position 1
  expect_equal(as.numeric(result$Amat[1, 1]), 0)
})


# =============================================================================
# 4. Error handling
# =============================================================================


test_that("con_constraints stops for lavaan operators in the constraints", {
  est <- c(x1 = 1, x2 = 2)
  VCOV <- diag(2)
  
  expect_error(
    restriktor:::con_constraints(
      model = est, VCOV = VCOV, est = est,
      constraints = "x1 =~ x2"
    ),
    "error in constraint syntax"
  )
  
  expect_error(
    restriktor:::con_constraints(
      model = est, VCOV = VCOV, est = est,
      constraints = "x1 ~~ x2"
    ),
    "error in constraint syntax"
  )
})


test_that("con_constraints stops for double operators (>> of <<)", {
  est <- c(x1 = 1, x2 = 2)
  VCOV <- diag(2)
  
  expect_error(
    restriktor:::con_constraints(
      model = est, VCOV = VCOV, est = est,
      constraints = "x1 >> x2"
    ),
    "error in constraint syntax"
  )
})


test_that("con_constraints stops when meq > nrow(Amat)", {
  est <- c(x1 = 1, x2 = 2)
  VCOV <- diag(2)
  Amat <- matrix(c(1, -1), nrow = 1)
  
  expect_error(
    restriktor:::con_constraints(
      model = est, VCOV = VCOV, est = est,
      constraints = Amat, meq = 5L
    ),
    "meq.*cannot exceed.*nrow"
  )
})


# =============================================================================
# 5. Redundant constraints and edge cases
# =============================================================================

test_that("con_constraints removes redundant constraints", {
  est <- c(x1 = 5, x2 = 2)
  VCOV <- diag(2)
  
  # Two restrictions on the same parameter: x1 >= 1 and x1 >= 2
  # After remove_redundant_constraints() only the strictest one is left
  Amat <- matrix(c(1, 0,
                   1, 0), nrow = 2, byrow = TRUE)
  bvec <- c(1, 2)
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = Amat, bvec = bvec
  )
  
  # After deduplication: 1 row left
  expect_equal(nrow(result$Amat), 1)
})


test_that("con_constraints output dimensions are consistent", {
  est <- c(x1 = 3, x2 = 2, x3 = 1)
  VCOV <- diag(3)
  
  result <- restriktor:::con_constraints(
    model = est, VCOV = VCOV, est = est,
    constraints = "x1 > x2; x2 > x3"
  )
  
  # nrow(Amat) must equal length(bvec)
  expect_equal(nrow(result$Amat), length(result$bvec))
  
  # ncol(Amat) must equal the number of parameters
  expect_equal(ncol(result$Amat), length(est))
  
  # meq <= nrow(Amat)
  expect_true(result$meq <= nrow(result$Amat))
})


# --- tests moved here from the former fix-round test files -------------------

set.seed(3)
d_lm_rf   <- data.frame(y = rnorm(50), x1 = rnorm(50), x2 = rnorm(50))
fit_lm_rf <- lm(y ~ x1 + x2, data = d_lm_rf)


# --- A2: conflicting restrictions -----------------------------------------------

test_that("A2: conflicting restrictions give a restriktor error", {
  expect_error(restriktor(fit_lm_rf, constraints = "x1 == 0; x1 > 1"), "conflicting")
  expect_error(restriktor(fit_lm_rf, constraints = "x1 == 0; x1 == 1"), "conflicting")
  # opposite direction ('<' is stored as a row with the opposite sign)
  expect_error(restriktor(fit_lm_rf, constraints = "x1 == 0; x1 < -1"), "restriktor ERROR.*conflicting")
  # not on identical rows: scaled row and empty range
  expect_error(restriktor(fit_lm_rf, constraints = "x1 == 0; 2*x1 > 2", se = "none"), "restriktor ERROR.*conflicting")
  expect_error(restriktor(fit_lm_rf, constraints = "x1 > 2; x1 < 1", se = "none"), "restriktor ERROR.*conflicting")
})


test_that("A2: redundant (non-conflicting) restrictions are still accepted", {
  # x1 > 1 is implied by x1 > 2; x1 > -1 is implied by x1 == 0
  expect_silent(f1 <- restriktor(fit_lm_rf, constraints = "x1 > 1; x1 > 2", se = "none"))
  expect_equal(nrow(f1$constraints), 1L)
  expect_equal(f1$rhs, 2)
  f2 <- restriktor(fit_lm_rf, constraints = "x1 == 0; x1 > -1", se = "none")
  expect_equal(f2$neq, 1L)
  expect_equal(nrow(f2$constraints), 1L)
  # a range restriction is not a conflict
  f3 <- restriktor(fit_lm_rf, constraints = "x1 > -1; x1 < 1", se = "none")
  expect_equal(nrow(f3$constraints), 2L)
})


test_that("A2: remove_redundant_constraints() keeps the equalities first", {
  A <- rbind(c(1, 0), c(0, 1), c(1, 0))
  out <- remove_redundant_constraints(A, rhs = c(0, 1, -2), meq = 1L)
  expect_equal(out$meq, 1L)
  expect_equal(out$constraints, rbind(c(1, 0), c(0, 1)), ignore_attr = TRUE)
  expect_equal(out$rhs, c(0, 1))
})


test_that("a range restriction with abs() becomes two inequalities", {
  est <- c(x1 = 3, x2 = 1, x3 = 2.9)
  VCOV <- diag(3)
  con <- function(x) restriktor:::con_constraints(model = est, VCOV = VCOV, est = est,
                                                  constraints = x)
  expect_message(r_abs <- con("abs(x1 - x3) < 0.2"), "two inequalities")
  r_two <- con("x1 - x3 < 0.2; x1 - x3 > -0.2")
  expect_equal(unname(r_abs$Amat), unname(r_two$Amat))
  expect_equal(r_abs$bvec, r_two$bvec)
  expect_equal(nrow(r_abs$Amat), 2L)
  # the reversed form, also within a set of restrictions
  r_rev <- suppressMessages(con("0.2 > abs(x1 - x3); x1 > x2"))
  expect_equal(nrow(r_rev$Amat), 3L)
  # other uses of abs() are unchanged (linearized at the estimates), without the message
  expect_no_message(r_o <- con("abs(x1) > abs(x2)"))
  expect_equal(nrow(r_o$Amat), 1L)
  expect_no_message(con("abs(x1 - x3) > 0.2"))
  expect_equal(restriktor:::rewrite_abs_range("abs(x1)-abs(x2)<0.2"), 
               structure("abs(x1)-abs(x2)<0.2", abs_range = FALSE))
  expect_false(attr(restriktor:::rewrite_abs_range("abs(x1)<x2"), "abs_range"))
})


test_that("goric(): abs() range restriction equals the two inequalities", {
  set.seed(1)
  g <- factor(rep(1:3, each = 30))
  y <- rnorm(90) + c(0, .5, .5)[g]
  fit <- lm(y ~ g - 1)
  r_abs <- suppressMessages(goric(fit, hypotheses = list(H1 = "abs(g2 - g3) < 0.2"),
                                  comparison = "complement"))
  r_two <- suppressMessages(goric(fit, hypotheses = list(H1 = "-0.2 < g2 - g3 < 0.2"),
                                  comparison = "complement"))
  expect_equal(r_abs$result$penalty, r_two$result$penalty)
  expect_equal(r_abs$result$loglik, r_two$result$loglik)
  expect_equal(r_abs$result$goric.weights, r_two$result$goric.weights)
})
