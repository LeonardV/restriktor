# =============================================================================
# Tests: utility functions
# validate_parentheses, clean_constraints, expand_parentheses,
# process_abs_and_expand, process_constraint_syntax,
# expand_compound_constraints, list_to_df_rows, format_numeric,
# detect_range_restrictions, remove_redundant_constraints,
# check_sample_nobs, check_N_with_sample_nobs, tukeyChi
# =============================================================================


# =============================================================================
# validate_parentheses
# =============================================================================

test_that("validate_parentheses: balanced parentheses", {
  expect_true(restriktor:::validate_parentheses("(a, b)"))
  expect_true(restriktor:::validate_parentheses("((a))"))
  expect_true(restriktor:::validate_parentheses("a + b"))
  expect_true(restriktor:::validate_parentheses(""))
})

test_that("validate_parentheses: unbalanced parentheses", {
  expect_false(restriktor:::validate_parentheses("(a"))
  expect_false(restriktor:::validate_parentheses("a)"))
  expect_false(restriktor:::validate_parentheses(")("))
  expect_false(restriktor:::validate_parentheses("((a)"))
})

test_that("validate_parentheses: nested parentheses", {
  expect_true(restriktor:::validate_parentheses("((a, b), (c, d))"))
  expect_false(restriktor:::validate_parentheses("((a, b), (c, d)"))
})


# =============================================================================
# clean_constraints
# =============================================================================

test_that("clean_constraints: removes comments", {
  result <- restriktor:::clean_constraints("x1>x2 # this is a comment\nx3>x4")
  expect_false(grepl("#", result))
  expect_false(grepl("opmerking", result))
})

test_that("clean_constraints: normalises delimiters", {
  result <- restriktor:::clean_constraints("x1>x2; x3>x4")
  expect_true(grepl("\n", result))
  expect_false(grepl(";", result))

  result2 <- restriktor:::clean_constraints("x1>x2 & x3>x4")
  expect_false(grepl("&", result2))
})

test_that("clean_constraints: removes spaces", {
  result <- restriktor:::clean_constraints("x1 > x2")
  expect_false(grepl(" ", result))
  expect_true(grepl("x1>x2", result))
})

test_that("clean_constraints: a comma outside parentheses becomes a newline", {
  result <- restriktor:::clean_constraints("x1>x2, x3>x4")
  expect_true(grepl("\n", result))
})

test_that("clean_constraints: a comma inside parentheses is kept", {
  result <- restriktor:::clean_constraints("(x1, x2) > x3")
  expect_true(grepl(",", result))
})

test_that("clean_constraints: a comment on the last line is removed", {
  # Regression: (?=\n) does not match at the end of the string.
  # Fix: (?=\n|$)
  result <- restriktor:::clean_constraints("x1>x2 # comment on the last line")
  expect_false(grepl("#", result))
  expect_false(grepl("comment", result))
  expect_true(grepl("x1>x2", result))
})


# =============================================================================
# expand_parentheses
# =============================================================================

test_that("expand_parentheses: expands simple parentheses", {
  result <- restriktor:::expand_parentheses("(x1,x2)>x3")
  expect_equal(length(result), 2)
  expect_true("x1>x3" %in% result)
  expect_true("x2>x3" %in% result)
})

test_that("expand_parentheses: without parentheses returns the original", {
  result <- restriktor:::expand_parentheses("x1>x2")
  expect_equal(result, "x1>x2")
})

test_that("expand_parentheses: error for unbalanced parentheses", {
  expect_error(
    restriktor:::expand_parentheses("(x1,x2>x3"),
    "parenthes"
  )
})

test_that("expand_parentheses: nested parentheses", {
  result <- restriktor:::expand_parentheses("(x1,x2)>(x3,x4)")
  expect_equal(length(result), 4)
})


# --- Regression test: arithmetic parentheses (fix expand_parentheses) -----------
# Bug: (A - B) / 1.516 > 0.2 was wrongly expanded to A - B / 1.516 > 0.2
# such that the division was applied to B only, not to A.
# Fix: parentheses without a comma = arithmetic grouping -> do not expand.

test_that("expand_parentheses: arithmetic parentheses stay intact (regression)", {
  # Core case: a division after parentheses must NOT strip the parentheses
  result <- restriktor:::expand_parentheses("(GroupPassive-GroupActive)/1.516>0.2")
  expect_equal(result, "(GroupPassive-GroupActive)/1.516>0.2")
  expect_equal(length(result), 1)
})

test_that("expand_parentheses: a multiplication after parentheses stays intact", {
  result <- restriktor:::expand_parentheses("2*(x1-x2)>0")
  expect_equal(result, "2*(x1-x2)>0")
})

test_that("expand_parentheses: nested arithmetic parentheses", {
  result <- restriktor:::expand_parentheses("((x1-x2)+(x3-x4))/2>0")
  expect_equal(result, "((x1-x2)+(x3-x4))/2>0")
})

test_that("expand_parentheses: redundant parentheses without an operator", {
  # (x1-x2)>0 is also arithmetic, no comma -> intact
  result <- restriktor:::expand_parentheses("(x1-x2)>0")
  expect_equal(result, "(x1-x2)>0")
})

test_that("expand_parentheses: comma groups with nested parentheses", {
  expect_equal(restriktor:::expand_parentheses("((x1-x2),(x3-x4))>0"),
               c("(x1-x2)>0", "(x3-x4)>0"))
  expect_equal(restriktor:::expand_parentheses("(2*(a+b),c)>d"),
               c("2*(a+b)>d", "c>d"))
  expect_equal(restriktor:::expand_parentheses("(a,(b+c)/2)>d"),
               c("a>d", "(b+c)/2>d"))
  expect_equal(restriktor:::expand_parentheses("(a)>(b,c)"),
               c("(a)>b", "(a)>c"))
  expect_equal(restriktor:::expand_parentheses("(a+b)>(c,d)"),
               c("(a+b)>c", "(a+b)>d"))
  expect_equal(restriktor:::expand_parentheses("(a,b)>(c,d)"),
               c("a>c", "a>d", "b>c", "b>d"))
  expect_error(restriktor:::expand_parentheses("(a,)>d"), "empty element")
})

test_that("expand_parentheses: the comma expansion still works correctly", {
  # Check that the bain style is not broken by the fix
  result <- restriktor:::expand_parentheses("(x1,x2,x3)>0")
  expect_equal(length(result), 3)
  expect_true("x1>0" %in% result)
  expect_true("x2>0" %in% result)
  expect_true("x3>0" %in% result)
})


# =============================================================================
# process_abs_and_expand
# =============================================================================

test_that("process_abs_and_expand: abs() is protected against expansion", {
  result <- restriktor:::process_abs_and_expand("abs(x1-x2)>0")
  expect_true(any(grepl("abs\\(x1-x2\\)", result)))
})

test_that("process_abs_and_expand: without abs() works as usual", {
  result <- restriktor:::process_abs_and_expand("(x1,x2)>x3")
  expect_equal(length(result), 2)
})

test_that("process_abs_and_expand: abs() with expansion of parentheses", {
  result <- restriktor:::process_abs_and_expand("abs(x1-x2)>(x3,x4)")
  expect_equal(length(result), 2)
  expect_true(all(grepl("abs\\(x1-x2\\)", result)))
})

test_that("process_abs_and_expand: abs() with nested parentheses (regression)", {
  # Regression: the regex [^)]+ stops at the first ')' in abs(x1-(x2+x3))
  # Fix: recursive regex for balanced parentheses
  result <- restriktor:::process_abs_and_expand("abs(x1-(x2+x3))>0")
  expect_true(any(grepl("abs\\(x1-\\(x2\\+x3\\)\\)", result)))
  expect_equal(length(result), 1)
})


# =============================================================================
# process_constraint_syntax
# =============================================================================

test_that("process_constraint_syntax: normalises == to =", {
  result <- restriktor:::process_constraint_syntax("x1==x2")
  expect_true(any(grepl("x1=x2", result)))
  expect_false(any(grepl("==", result)))
})

test_that("process_constraint_syntax: normalises <= to <", {
  result <- restriktor:::process_constraint_syntax("x1<=x2")
  expect_true(any(grepl("x1<x2", result)))
  expect_false(any(grepl("<=", result)))
})

test_that("process_constraint_syntax: normalises >= to >", {
  result <- restriktor:::process_constraint_syntax("x1>=x2")
  expect_true(any(grepl("x1>x2", result)))
  expect_false(any(grepl(">=", result)))
})

test_that("process_constraint_syntax: removes empty lines", {
  result <- restriktor:::process_constraint_syntax("x1>x2\n\nx3>x4")
  expect_false(any(result == ""))
  expect_equal(length(result), 2)
})

test_that("process_constraint_syntax: splits at a newline", {
  result <- restriktor:::process_constraint_syntax("x1>x2\nx3=x4\nx5<x6")
  expect_equal(length(result), 3)
})


# =============================================================================
# expand_compound_constraints
# =============================================================================

test_that("expand_compound_constraints: chained comparison x1>x2>x3", {
  result <- restriktor:::expand_compound_constraints(list("x1>x2>x3"))
  expect_true(is.list(result))
  expanded <- result[[1]]
  expect_equal(length(expanded), 2)
  expect_true(any(grepl("x1>x2", expanded)))
  expect_true(any(grepl("x2>x3", expanded)))
})

test_that("expand_compound_constraints: a single comparison stays intact", {
  result <- restriktor:::expand_compound_constraints(list("x1>x2"))
  expect_equal(result[[1]], "x1>x2")
})

test_that("expand_compound_constraints: chain of equalities x1=x2=x3", {
  result <- restriktor:::expand_compound_constraints(list("x1=x2=x3"))
  expanded <- result[[1]]
  expect_equal(length(expanded), 2)
})

test_that("expand_compound_constraints: several hypotheses at once", {
  result <- restriktor:::expand_compound_constraints(list("x1>x2>x3", "a=b"))
  expect_equal(length(result), 2)
  expect_equal(length(result[[1]]), 2)
  expect_equal(result[[2]], "a=b")
})


# =============================================================================
# list_to_df_rows
# =============================================================================

test_that("list_to_df_rows: basic conversion", {
  lst <- list(a = c(x = 1, y = 2), b = c(x = 3, y = 4))
  result <- restriktor:::list_to_df_rows(lst)
  expect_true(is.data.frame(result))
  expect_equal(nrow(result), 2)
  expect_equal(ncol(result), 2)
})

test_that("list_to_df_rows: unequal names are merged", {
  lst <- list(a = c(x = 1), b = c(x = 2, y = 3))
  result <- restriktor:::list_to_df_rows(lst)
  expect_equal(ncol(result), 2)
  expect_true(is.na(result[1, "y"]))
})

test_that("list_to_df_rows: error for an empty list", {
  expect_error(restriktor:::list_to_df_rows(list()), "length(x) > 0", fixed = TRUE)
})


# =============================================================================
# format_numeric
# =============================================================================

test_that("format_numeric: default formatting", {
  result <- restriktor:::format_numeric(3.14159, digits = 3)
  expect_true(grepl("3.142", result))
})

test_that("format_numeric: zero is formatted correctly", {
  result <- restriktor:::format_numeric(0, digits = 3)
  expect_true(grepl("0", result))
})

test_that("format_numeric: very small values in scientific notation", {
  result <- restriktor:::format_numeric(0.00001, digits = 3)
  expect_true(grepl("[eE]", result))
})

test_that("format_numeric: large values in scientific notation", {
  result <- restriktor:::format_numeric(50000, digits = 3)
  expect_true(grepl("[eE]", result))
})

test_that("format_numeric: near-zero becomes 0", {
  result <- restriktor:::format_numeric(1e-10, digits = 3)
  expect_true(grepl("0", result))
})


# =============================================================================
# detect_range_restrictions
# =============================================================================

test_that("detect_range_restrictions: detects a range (row i = -row j)", {
  # x1 >= 0 and x1 <= 1 => row 1 = c(1,0), row 2 = c(-1,0)
  Amat <- rbind(c(1, 0), c(-1, 0))
  result <- restriktor:::detect_range_restrictions(Amat)
  expect_true(nrow(result) > 0)
  expect_equal(result[1, ], c(1, 2))
})

test_that("detect_range_restrictions: no range gives an empty matrix", {
  Amat <- rbind(c(1, 0), c(0, 1))
  result <- restriktor:::detect_range_restrictions(Amat)
  expect_equal(nrow(result), 0)
})

test_that("detect_range_restrictions: several ranges", {
  # x1 in [0,1] and x2 in [0,1]
  Amat <- rbind(c(1, 0), c(-1, 0), c(0, 1), c(0, -1))
  result <- restriktor:::detect_range_restrictions(Amat)
  expect_equal(nrow(result), 2)
})


# =============================================================================
# remove_redundant_constraints
# =============================================================================

test_that("remove_redundant_constraints: removes redundant rows", {
  # x1 >= 1 and x1 >= 2 => only x1 >= 2 is needed (strictest)
  constraints <- rbind(c(1, 0), c(1, 0))
  rhs <- c(1, 2)
  result <- restriktor:::remove_redundant_constraints(constraints, rhs)
  expect_equal(nrow(result$constraints), 1)
  expect_equal(result$rhs, 2)
})

test_that("remove_redundant_constraints: keeps unique restrictions", {
  constraints <- rbind(c(1, 0), c(0, 1))
  rhs <- c(0, 0)
  result <- restriktor:::remove_redundant_constraints(constraints, rhs)
  expect_equal(nrow(result$constraints), 2)
})

test_that("remove_redundant_constraints: three redundant restrictions", {
  constraints <- rbind(c(1, 0), c(1, 0), c(1, 0))
  rhs <- c(1, 2, 3)
  result <- restriktor:::remove_redundant_constraints(constraints, rhs)
  expect_equal(nrow(result$constraints), 1)
  # The highest rhs (the most restrictive one) is kept
  expect_equal(result$rhs, 3)
})

test_that("remove_redundant_constraints: without meq equal to meq = 0", {
  constraints <- rbind(c(1, 0), c(1, 0), c(0, 1))
  rhs <- c(1, 2, 0)
  expect_equal(restriktor:::remove_redundant_constraints(constraints, rhs),
               restriktor:::remove_redundant_constraints(constraints, rhs, meq = 0))
})

test_that("remove_redundant_constraints: equality restrictions stay first (with meq)", {
  # row 1: x1 = x2 (equality, rhs 0); row 2: x3 >= 0.5 (inequality, higher rhs)
  constraints <- rbind(c(1, -1, 0), c(0, 0, 1))
  rhs <- c(0, 0.5)
  result <- restriktor:::remove_redundant_constraints(constraints, rhs, meq = 1)
  expect_equal(result$meq, 1)
  expect_equal(result$constraints[1, ], c(1, -1, 0))
  expect_equal(result$rhs, c(0, 0.5))
})

test_that("remove_redundant_constraints: a row given as equality and as inequality keeps the equality", {
  constraints <- rbind(c(1, 0), c(1, 0), c(0, 1))
  rhs <- c(0, 0, 1)
  result <- restriktor:::remove_redundant_constraints(constraints, rhs, meq = 1)
  expect_equal(nrow(result$constraints), 2)
  expect_equal(result$meq, 1)
  expect_equal(result$constraints[1, ], c(1, 0))
})

test_that("goric: an equality with an inequality with a higher rhs gives the correct or-mle's", {
  # b3 = 1.0 already satisfies b3 > 0.5, so the or-mle of b3 must stay 1.0
  g <- goric(c(b1 = .2, b2 = .6, b3 = 1.0), VCOV = diag(.01, 3),
             hypotheses = list(H1 = "b1 == b2; b3 > 0.5"), comparison = "unconstrained")
  b <- unlist(g$ormle$b.restr["H1", ])
  expect_equal(unname(b[c("b1", "b2")]), c(.4, .4), tolerance = 1e-6)
  expect_equal(unname(b["b3"]), 1.0, tolerance = 1e-6)
})


# =============================================================================
# check_sample_nobs
# =============================================================================

test_that("check_sample_nobs: a scalar is passed on", {
  result <- restriktor:::check_sample_nobs(100)
  expect_equal(result, 100)
})

test_that("check_sample_nobs: a vector is summed", {
  expect_message(
    result <- restriktor:::check_sample_nobs(c(30, 30, 30)),
    "group sizes"
  )
  expect_equal(result, 90)
})

test_that("check_N_with_sample_nobs: equal values return N", {
  result <- restriktor:::check_N_with_sample_nobs(100, 100)
  expect_equal(result, 100)
})

# (audit B-5: a specified sample_nobs takes precedence over the model-based N)
test_that("check_N_with_sample_nobs: unequal values return the specified sample_nobs with a message", {
  expect_message(
    result <- restriktor:::check_N_with_sample_nobs(100, 50),
    "differs"
  )
  expect_equal(result, 50)
})

test_that("check_N_with_sample_nobs: NULL sample_nobs returns N", {
  result <- restriktor:::check_N_with_sample_nobs(100, NULL)
  expect_equal(result, 100)
})


# =============================================================================
# tukeyChi
# =============================================================================

test_that("tukeyChi: rho function (deriv=0) range [0,1]", {
  x <- seq(-10, 10, by = 0.5)
  rho <- restriktor:::tukeyChi(x, deriv = 0)
  expect_true(all(rho >= 0 - 1e-10))
  expect_true(all(rho <= 1 + 1e-10))
})

test_that("tukeyChi: rho=1 for |x| > c", {
  rho <- restriktor:::tukeyChi(10, c = 4.685, deriv = 0)
  expect_equal(rho, 1)
})

test_that("tukeyChi: rho=0 at x=0", {
  rho <- restriktor:::tukeyChi(0, deriv = 0)
  expect_equal(rho, 0)
})

test_that("tukeyChi: psi function (deriv=1) is 0 outside [-c,c]", {
  psi <- restriktor:::tukeyChi(10, c = 4.685, deriv = 1)
  expect_equal(psi, 0)
})

test_that("tukeyChi: error for an invalid deriv", {
  expect_error(restriktor:::tukeyChi(1, deriv = 3), "deriv")
})


# --- tests moved here from the former fix-round test files -------------------

test_that("B4: format_numeric() handles NA, NaN and Inf", {
  expect_equal(sapply(c(NA, NaN, Inf, -Inf), format_numeric), c("NA", "NaN", "Inf", "-Inf"))
  expect_equal(format_numeric(0.5), "0.500")
})


# --- coef_named_vector(): names from VCOV -------------------------------------------

test_that("coef_named_vector() gives an informative error when names are unavailable", {
  fake <- structure(list(coefficients = matrix(1:4, 2)), class = "fakefit")
  coef.fakefit <- function(object, ...) object$coefficients
  vcov.fakefit <- function(object, ...) diag(4)  # no names
  # (removed from the S3 registry again after the test; see helper-s3.R)
  unregister_coef <- register_s3_for_test("coef", "fakefit", coef.fakefit)
  on.exit(unregister_coef(), add = TRUE)
  unregister_vcov <- register_s3_for_test("vcov", "fakefit", vcov.fakefit)
  on.exit(unregister_vcov(), add = TRUE)
  expect_error(restriktor:::coef_named_vector(fake), "cannot be obtained")
  V <- diag(4); rownames(V) <- colnames(V) <- paste0("p", 1:4)
  expect_equal(names(suppressMessages(restriktor:::coef_named_vector(fake, VCOV = V))),
               paste0("p", 1:4))
})
