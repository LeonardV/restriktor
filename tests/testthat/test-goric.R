# =============================================================================
# Tests: goric() end-to-end
# =============================================================================

# --- Shared test data ---

# Group means: mu1 > mu2 > mu3 (true ordering)
set.seed(123)
n_per_group <- 30
group <- factor(rep(1:3, each = n_per_group))
y_ordered <- c(rnorm(n_per_group, mean = 5),
               rnorm(n_per_group, mean = 3),
               rnorm(n_per_group, mean = 1))
df_anova <- data.frame(y = y_ordered, group = group)
fit_lm <- lm(y ~ -1 + group, data = df_anova)

# Estimates and VCOV for the gorica path
est_3 <- c(x1 = 5.0, x2 = 3.0, x3 = 1.0)
VCOV_3 <- diag(c(0.04, 0.04, 0.04))


# =============================================================================
# gorica via numeric (estimates + VCOV)
# =============================================================================

test_that("goric.numeric: gorica with 1 hypothesis and the complement", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  # Output class
  expect_s3_class(result, "con_goric")

  # Structure of the result data.frame
  expect_true(is.data.frame(result$result))
  expect_true("gorica" %in% names(result$result))
  expect_true("loglik" %in% names(result$result))
  expect_true("penalty" %in% names(result$result))

  # With 1 hypothesis: default comparison = complement => 2 rows
  expect_equal(nrow(result$result), 2)
  expect_true("complement" %in% result$result$model)

  # The weights sum to 1
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(sum(result$result[[wt_col]]), 1, tolerance = 1e-6)
})

test_that("goric.numeric: gorica with several hypotheses and the unconstrained", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3",
                                    H2 = "x1 > x2 = x3"))

  # With >1 hypothesis: default comparison = unconstrained => 3 rows
  expect_equal(nrow(result$result), 3)
  expect_true("unconstrained" %in% result$result$model)

  # The weights sum to 1
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(sum(result$result[[wt_col]]), 1, tolerance = 1e-6)
})

test_that("goric.numeric: gorica comparison = 'none'", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  comparison = "none",
                  hypotheses = list(H1 = "x1 > x2 > x3",
                                    H2 = "x1 > x2 = x3"))

  # No unconstrained or complement row
  expect_equal(nrow(result$result), 2)
  expect_false("unconstrained" %in% result$result$model)
  expect_false("complement" %in% result$result$model)
})

test_that("goric.numeric: the true hypothesis gets the highest weight", {
  # The data are generated with x1 > x2 > x3
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H_correct = "x1 > x2 > x3",
                                    H_fout    = "x3 > x2 > x1"))

  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  weights <- result$result[[wt_col]]
  names(weights) <- result$result$model

  # H_correct must get more weight than the wrong hypothesis
  expect_true(weights["H_correct"] > weights["H_fout"])
})


# =============================================================================
# goric via an lm object
# =============================================================================

test_that("goric.lm: goric with 1 hypothesis and the complement", {
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H1 = "group1 > group2 > group3"))

  expect_s3_class(result, "con_goric")
  expect_true(is.data.frame(result$result))
  expect_true("goric" %in% names(result$result))

  # 1 hypothesis => comparison with the complement
  expect_equal(nrow(result$result), 2)
  expect_true("complement" %in% result$result$model)
})

test_that("goric.lm: goric with several hypotheses", {
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H1 = "group1 > group2 > group3",
                                    H2 = "group1 > group2 = group3"))

  # 2 hypotheses => comparison with the unconstrained => 3 rows
  expect_equal(nrow(result$result), 3)
  expect_true("unconstrained" %in% result$result$model)
})

test_that("goric.lm: the true ordering gets the highest weight", {
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H_correct = "group1 > group2 > group3",
                                    H_reverse = "group3 > group2 > group1"))

  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  weights <- result$result[[wt_col]]
  names(weights) <- result$result$model

  expect_true(weights["H_correct"] > weights["H_reverse"])
})


# =============================================================================
# Output structure
# =============================================================================

test_that("goric output contains all expected elements", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  # Core elements
  expect_true(!is.null(result$result))
  expect_true(!is.null(result$ratio.gw))
  expect_true(!is.null(result$ratio.pw))
  expect_true(!is.null(result$ratio.lw))
  expect_true(!is.null(result$objectList))
  expect_true(!is.null(result$objectNames))
  expect_true(!is.null(result$comparison))
  expect_true(!is.null(result$type))
  expect_true(!is.null(result$VCOV))
  expect_true(!is.null(result$b.unrestr))
  expect_true(!is.null(result$ormle))
  expect_true(!is.null(result$constraints))
  expect_true(!is.null(result$rhs))
  expect_true(!is.null(result$neq))
})

test_that("goric ratio.gw matrix is square and named", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3",
                                    H2 = "x1 > x2 = x3"))

  rw <- result$ratio.gw
  n_models <- nrow(result$result)
  expect_equal(nrow(rw), n_models)
  expect_equal(ncol(rw), n_models)
  # Diagonal = 1
  expect_equal(diag(rw), rep(1, n_models), tolerance = 1e-10)
})

test_that("goric ormle contains the restricted estimates", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  coefs <- coef(result)
  expect_true(is.matrix(coefs) || is.data.frame(coefs))
  # Rows = hypotheses + the comparison model
  expect_equal(nrow(coefs), nrow(result$result))
})


# =============================================================================
# type variants
# =============================================================================

test_that("goric type = 'gorica' gives class con_gorica", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_true("con_gorica" %in% class(result))
  expect_equal(result$type, "gorica")
})

test_that("goric type = 'goricac' requires sample_nobs", {
  expect_error(
    goric(est_3, VCOV = VCOV_3, type = "goricac",
          hypotheses = list(H1 = "x1 > x2 > x3")),
    "sample_nobs"
  )
})

test_that("goric type = 'goricac' with sample_nobs works", {
  result <- goric(est_3, VCOV = VCOV_3, type = "goricac",
                  sample_nobs = 90, nr_nuis_param = 1,
                  hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_s3_class(result, "con_goric")
  expect_equal(result$type, "goricac")
  expect_equal(result$sample_nobs, 90)
})


# =============================================================================
# Equality restrictions
# =============================================================================

test_that("goric with equality restrictions only", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 = x2 = x3"))

  expect_s3_class(result, "con_goric")
  # Equalities only + complement => unconstrained instead of complement
  # (complement of a pure equality = unconstrained)
  expect_true("unconstrained" %in% result$result$model)
})


# =============================================================================
# Heq parameter
# =============================================================================

test_that("goric with Heq = TRUE adds the equality version", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  comparison = "complement", Heq = TRUE,
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  # The Heq row must be present
  expect_true("Heq" %in% result$result$model)
  expect_true(result$Heq)
})


# =============================================================================
# Error handling
# =============================================================================

test_that("goric error for missing hypotheses", {
  expect_error(
    goric(est_3, VCOV = VCOV_3, type = "gorica"),
    "hypotheses"
  )
})

test_that("goric error for invalid hypotheses (not a list)", {
  expect_error(
    goric(est_3, VCOV = VCOV_3, type = "gorica",
          hypotheses = "x1 > x2"),
    "hypotheses"
  )
})

test_that("goric error for a VCOV that is not positive definite", {
  bad_vcov <- matrix(c(1, 2, 2, 1), 2, 2)  # negative eigenvalue
  est_2 <- c(x1 = 1, x2 = 2)
  expect_error(
    goric(est_2, VCOV = bad_vcov, type = "gorica",
          hypotheses = list(H1 = "x1 > x2")),
    "positive"
  )
})

test_that("goric error for an invalid penalty_factor", {
  expect_error(
    goric(est_3, VCOV = VCOV_3, type = "gorica",
          penalty_factor = -1,
          hypotheses = list(H1 = "x1 > x2 > x3")),
    "penalty factor"
  )
})


# =============================================================================
# Mathematical consistency
# =============================================================================

test_that("goric: gorica = -2*loglik + 2*penalty", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  comparison = "none",
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  df_row <- result$result[1, ]
  expected_gorica <- -2 * df_row$loglik + 2 * df_row$penalty
  expect_equal(df_row$gorica, expected_gorica, tolerance = 1e-8)
})

test_that("goric: loglik unrestricted model >= loglik restricted model", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3",
                                    H2 = "x1 > x2 = x3"))

  df <- result$result
  ll_unc <- df$loglik[df$model == "unconstrained"]
  ll_models <- df$loglik[df$model != "unconstrained"]

  # The unrestricted loglik must be >= all restricted logliks
  for (ll in ll_models) {
    expect_true(ll_unc >= ll - 1e-6)
  }
})

test_that("goric: penalty unrestricted > penalty restricted (with inequality restrictions)", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  df <- result$result
  pt_unc <- df$penalty[df$model == "unconstrained" | df$model == "complement"]
  pt_h1 <- df$penalty[df$model == "H1"]

  # The restricted model must have a lower penalty than the unrestricted one
  expect_true(all(pt_h1 <= max(pt_unc) + 1e-6))
})

test_that("goric: the weights are consistent with the gorica values", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3",
                                    H2 = "x3 > x2 > x1"))

  df <- result$result
  wt_col <- grep("weights$", names(df), value = TRUE)[1]

  # The model with the lowest gorica must have the highest weight
  min_gorica_idx <- which.min(df$gorica)
  max_weight_idx <- which.max(df[[wt_col]])
  expect_equal(min_gorica_idx, max_weight_idx)
})


# =============================================================================
# Matrix restrictions: goric.lm with list(constraints, rhs, neq)
# =============================================================================

# --- Basic functionality ---

test_that("goric.lm matrix: a single inequality restriction (vector)", {
  # group1 > group2  =>  c(1, -1, 0) %*% beta >= 0
  h1 <- list(constraints = c(1, -1, 0))
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H1 = h1))

  expect_s3_class(result, "con_goric")
  expect_equal(nrow(result$result), 2)  # H1 + complement
  expect_true("goric" %in% names(result$result))
})

test_that("goric.lm matrix: several inequality restrictions (matrix)", {
  # group1 > group2 > group3
  h1 <- list(constraints = rbind(c(1, -1,  0),
                                  c(0,  1, -1)),
             rhs = c(0, 0),
             neq = 0)
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H1 = h1))

  expect_s3_class(result, "con_goric")
  expect_equal(nrow(result$result), 2)

  # The restricted estimates must be ordered
  b_restr <- coef(result)[1, ]
  expect_true(b_restr[1] >= b_restr[2] - 1e-6)
  expect_true(b_restr[2] >= b_restr[3] - 1e-6)
})

test_that("goric.lm matrix: equality restrictions with neq", {
  # group1 = group2 (equality), group2 > group3 (inequality)
  h1 <- list(constraints = rbind(c(1, -1,  0),   # group1 = group2 (first neq rows)
                                  c(0,  1, -1)),   # group2 > group3
             rhs = c(0, 0),
             neq = 1)
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H1 = h1))

  expect_s3_class(result, "con_goric")
  b_restr <- coef(result)[1, ]
  # group1 must be (almost) equal to group2
  expect_equal(unname(b_restr[1]), unname(b_restr[2]), tolerance = 1e-4)
  # group2 >= group3
  expect_true(b_restr[2] >= b_restr[3] - 1e-6)
})

test_that("goric.lm matrix: equality restrictions only", {
  # group1 = group2 = group3
  h1 <- list(constraints = rbind(c(1, -1,  0),
                                  c(0,  1, -1)),
             rhs = c(0, 0),
             neq = 2)
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H1 = h1))

  expect_s3_class(result, "con_goric")
  b_restr <- coef(result)[1, ]
  # All groups equal
  expect_equal(unname(b_restr[1]), unname(b_restr[2]), tolerance = 1e-4)
  expect_equal(unname(b_restr[2]), unname(b_restr[3]), tolerance = 1e-4)
})


# --- Non-zero rhs ---

test_that("goric.lm matrix: rhs unequal to zero", {
  # group1 - group2 >= 0.5  (difference at least 0.5)
  h1 <- list(constraints = c(1, -1, 0),
             rhs = 0.5,
             neq = 0)
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H1 = h1))

  expect_s3_class(result, "con_goric")
  b_restr <- coef(result)[1, ]
  # group1 - group2 >= 0.5
  expect_true(b_restr[1] - b_restr[2] >= 0.5 - 1e-4)
})


# --- Several hypotheses in matrix form ---

test_that("goric.lm matrix: several hypotheses at once", {
  h1 <- list(constraints = rbind(c(1, -1,  0),
                                  c(0,  1, -1)),
             rhs = c(0, 0),
             neq = 0)
  h2 <- list(constraints = rbind(c(-1, 1,  0),
                                  c( 0, -1, 1)),
             rhs = c(0, 0),
             neq = 0)
  result <- goric(fit_lm, type = "goric",
                  hypotheses = list(H_correct = h1, H_reverse = h2))

  expect_equal(nrow(result$result), 3)  # H_correct + H_reverse + unconstrained
  expect_true("unconstrained" %in% result$result$model)

  # The correct hypothesis (group1 > group2 > group3) must get more weight
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  weights <- result$result[[wt_col]]
  names(weights) <- result$result$model
  expect_true(weights["H_correct"] > weights["H_reverse"])
})


# --- Equivalence with string hypotheses ---

test_that("goric.lm matrix: equivalent to the string hypothesis (complement)", {
  # Matrix: group1 > group2 > group3
  h_mat <- list(constraints = rbind(c(1, -1,  0),
                                     c(0,  1, -1)),
                rhs = c(0, 0),
                neq = 0)
  res_mat <- goric(fit_lm, type = "goric",
                   hypotheses = list(H1 = h_mat))

  # String: identical
  res_str <- goric(fit_lm, type = "goric",
                   hypotheses = list(H1 = "group1 > group2 > group3"))

  # Loglik and penalty must be equal
  expect_equal(res_mat$result$loglik[1],  res_str$result$loglik[1],  tolerance = 1e-4)
  expect_equal(res_mat$result$penalty[1], res_str$result$penalty[1], tolerance = 1e-4)
  expect_equal(res_mat$result$goric[1],   res_str$result$goric[1],   tolerance = 1e-4)
})

test_that("goric.lm matrix: equivalent to the string hypothesis (unconstrained)", {
  # Matrix: two hypotheses
  h1_mat <- list(constraints = rbind(c(1, -1,  0),
                                      c(0,  1, -1)),
                 rhs = c(0, 0), neq = 0)
  h2_mat <- list(constraints = c(1, -1, 0),
                 rhs = 0, neq = 1)  # group1 = group2
  res_mat <- goric(fit_lm, type = "goric",
                   hypotheses = list(H1 = h1_mat, H2 = h2_mat))

  # String: identical
  res_str <- goric(fit_lm, type = "goric",
                   hypotheses = list(H1 = "group1 > group2 > group3",
                                     H2 = "group1 = group2"))

  # The weights must be comparable
  wt_col_mat <- grep("weights", names(res_mat$result), value = TRUE)[1]
  wt_col_str <- grep("weights", names(res_str$result), value = TRUE)[1]
  expect_equal(res_mat$result[[wt_col_mat]], res_str$result[[wt_col_str]],
               tolerance = 1e-3)
})


# --- Matrix restrictions via gorica (numeric) ---

test_that("goric.numeric matrix: gorica with matrix restrictions", {
  h1 <- list(constraints = rbind(c(1, -1,  0),
                                  c(0,  1, -1)),
             rhs = c(0, 0),
             neq = 0)
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = h1))

  expect_s3_class(result, "con_goric")
  expect_true("con_gorica" %in% class(result))
  expect_equal(nrow(result$result), 2)  # H1 + complement
})

test_that("goric.numeric matrix: gorica equivalent to the string", {
  h_mat <- list(constraints = rbind(c(1, -1,  0),
                                     c(0,  1, -1)),
                rhs = c(0, 0), neq = 0)
  res_mat <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                   hypotheses = list(H1 = h_mat))
  res_str <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                   hypotheses = list(H1 = "x1 > x2 > x3"))

  expect_equal(res_mat$result$loglik[1],  res_str$result$loglik[1],  tolerance = 1e-6)
  expect_equal(res_mat$result$penalty[1], res_str$result$penalty[1], tolerance = 1e-6)
})

test_that("goric.numeric matrix: gorica with several hypotheses and neq", {
  h1 <- list(constraints = rbind(c(1, -1,  0),
                                  c(0,  1, -1)),
             rhs = c(0, 0), neq = 0)
  h2 <- list(constraints = rbind(c(1, -1,  0),
                                  c(0,  1, -1)),
             rhs = c(0, 0), neq = 2)  # all equalities
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H_order = h1, H_equal = h2))

  expect_equal(nrow(result$result), 3)
  # With the true ordering x1>x2>x3 the order hypothesis must get more weight
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  weights <- result$result[[wt_col]]
  names(weights) <- result$result$model
  expect_true(weights["H_order"] > weights["H_equal"])
})


# --- Error handling for matrix restrictions ---

test_that("goric.lm matrix: error for invalid list names", {
  h_bad <- list(wrong_name = c(1, -1, 0))
  expect_error(
    goric(fit_lm, type = "goric",
          hypotheses = list(H1 = h_bad)),
    "constraints.*rhs.*neq"
  )
})

test_that("goric.numeric matrix: error for invalid list names", {
  h_bad <- list(foo = rbind(c(1, -1, 0)))
  expect_error(
    goric(est_3, VCOV = VCOV_3, type = "gorica",
          hypotheses = list(H1 = h_bad)),
    "constraints.*rhs.*neq"
  )
})


# =============================================================================
# goric.CTmeta: meta-analysis (continuous-time) objects
# =============================================================================

# CTmeta is not on CRAN; therefore a mock object is used that has the same
# interface: coef(), vcov(), and the $N / $NrStudies elements.

# Helper: create a mock CTmeta object
make_mock_CTmeta <- function(est, VCOV, N) {
  obj <- list(
    coefficients = est,
    vcov_matrix  = VCOV,
    N            = N,
    NrStudies    = length(N)
  )
  class(obj) <- "CTmeta"
  obj
}

# S3 methods for the mock CTmeta object (needed for goric.CTmeta)
coef.CTmeta <- function(object, ...) object$coefficients
vcov.CTmeta <- function(object, ...) object$vcov_matrix

# Register the S3 methods such that these are found during dispatch
# in the testthat child environment (UseMethod does not search the test env).
# They are removed from the S3 registry again at the end of this file (see
# helper-s3.R).
unregister_coef_CTmeta <- register_s3_for_test("coef", "CTmeta", coef.CTmeta)
unregister_vcov_CTmeta <- register_s3_for_test("vcov", "CTmeta", vcov.CTmeta)


# --- Shared CTmeta test data ---

# Simulate a meta-analysis with 3 effect sizes
ct_est  <- c(phi1 = 0.5, phi2 = 0.3, phi3 = 0.1)
ct_VCOV <- matrix(c(0.02, 0.005, 0.001,
                     0.005, 0.03, 0.002,
                     0.001, 0.002, 0.025), 3, 3)
ct_N    <- c(50, 60, 45)  # sample sizes per study

ct_obj <- make_mock_CTmeta(ct_est, ct_VCOV, ct_N)


# --- Basic functionality ---

test_that("goric.CTmeta: gorica with 1 hypothesis and the complement", {
  expect_message(
    result <- goric(ct_obj, type = "gorica",
                    hypotheses = list(H1 = "phi1 > phi2 > phi3")),
    "covariance|vb"
  )

  expect_s3_class(result, "con_goric")
  expect_true("con_gorica" %in% class(result))
  expect_equal(nrow(result$result), 2)
  expect_true("complement" %in% result$result$model)
})

test_that("goric.CTmeta: gorica with several hypotheses", {
  expect_message(
    result <- goric(ct_obj, type = "gorica",
                    hypotheses = list(H1 = "phi1 > phi2 > phi3",
                                      H2 = "phi3 > phi2 > phi1")),
    "covariance|vb"
  )

  expect_equal(nrow(result$result), 3)
  expect_true("unconstrained" %in% result$result$model)
})


# --- Type conversion ---

test_that("goric.CTmeta: type='goric' is converted to gorica", {
  expect_message(
    result <- goric(ct_obj, type = "goric",
                    hypotheses = list(H1 = "phi1 > phi2 > phi3")),
    "GORICA"
  )

  # check.type() converts goric -> gorica for CTmeta
  expect_equal(result$type, "gorica")
})

test_that("goric.CTmeta: type='goricc' is converted to goricac", {
  expect_message(
    result <- goric(ct_obj, type = "goricc", nr_nuis_param = 1,
                    hypotheses = list(H1 = "phi1 > phi2 > phi3")),
    "GORICAC"
  )

  expect_equal(result$type, "goricac")
})

test_that("goric.CTmeta: goricac uses sum(N) as sample_nobs", {
  expect_message(
    result <- goric(ct_obj, type = "goricac", nr_nuis_param = 1,
                    hypotheses = list(H1 = "phi1 > phi2 > phi3")),
    "vb|covariance"
  )

  expect_equal(result$type, "goricac")
  # N = sum(ct_N) = 155
  expect_equal(result$sample_nobs, sum(ct_N))
})


# --- Weights and mathematical consistency ---

test_that("goric.CTmeta: weights sum to 1", {
  expect_message(
    result <- goric(ct_obj, type = "gorica",
                    hypotheses = list(H1 = "phi1 > phi2 > phi3")),
    "vb|covariance"
  )

  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(sum(result$result[[wt_col]]), 1, tolerance = 1e-6)
})

test_that("goric.CTmeta: the true hypothesis gets the highest weight", {
  # ct_est: phi1 > phi2 > phi3
  expect_message(
    result <- goric(ct_obj, type = "gorica",
                    hypotheses = list(H_correct = "phi1 > phi2 > phi3",
                                      H_reverse = "phi3 > phi2 > phi1")),
    "vb|covariance"
  )

  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  weights <- result$result[[wt_col]]
  names(weights) <- result$result$model

  expect_true(weights["H_correct"] > weights["H_reverse"])
})

test_that("goric.CTmeta: gorica = -2*loglik + 2*penalty", {
  expect_message(
    result <- goric(ct_obj, type = "gorica", comparison = "none",
                    hypotheses = list(H1 = "phi1 > phi2 > phi3")),
    "vb|covariance"
  )

  row <- result$result[1, ]
  expect_equal(row$gorica, -2 * row$loglik + 2 * row$penalty, tolerance = 1e-8)
})


# --- Comparison variants ---

test_that("goric.CTmeta: comparison = 'none'", {
  expect_message(
    result <- goric(ct_obj, type = "gorica",
                    comparison = "none",
                    hypotheses = list(H1 = "phi1 > phi2 > phi3",
                                      H2 = "phi1 > phi2 = phi3")),
    "vb|covariance"
  )

  expect_equal(nrow(result$result), 2)
  expect_false("unconstrained" %in% result$result$model)
})


# --- Output structure ---

test_that("goric.CTmeta: output contains VCOV and b.unrestr", {
  expect_message(
    result <- goric(ct_obj, type = "gorica",
                    hypotheses = list(H1 = "phi1 > phi2 > phi3")),
    "vb|covariance"
  )

  expect_true(!is.null(result$VCOV))
  expect_true(!is.null(result$b.unrestr))
  expect_equal(length(result$b.unrestr), 3)
  expect_equal(names(result$b.unrestr), names(ct_est))
})


# --- Equivalence with goric.numeric ---

test_that("goric.CTmeta: results identical to goric.numeric with the same input", {
  expect_message(
    res_ct <- goric(ct_obj, type = "gorica", comparison = "none",
                    hypotheses = list(H1 = "phi1 > phi2 > phi3")),
    "vb|covariance"
  )

  res_num <- goric(ct_est, VCOV = ct_VCOV, type = "gorica",
                   comparison = "none",
                   hypotheses = list(H1 = "phi1 > phi2 > phi3"))

  # Loglik, penalty, gorica must be identical
  expect_equal(res_ct$result$loglik,  res_num$result$loglik,  tolerance = 1e-6)
  expect_equal(res_ct$result$penalty, res_num$result$penalty, tolerance = 1e-6)
  expect_equal(res_ct$result$gorica,  res_num$result$gorica,  tolerance = 1e-6)
})


# --- Equality restrictions ---

test_that("goric.CTmeta: equality restrictions work", {
  expect_message(
    result <- goric(ct_obj, type = "gorica",
                    hypotheses = list(H1 = "phi1 = phi2 = phi3")),
    "vb|covariance"
  )

  expect_s3_class(result, "con_goric")
  expect_true("unconstrained" %in% result$result$model)
})


# --- Matrix restrictions ---

test_that("goric.CTmeta: matrix restrictions via list(constraints, rhs, neq)", {
  h_mat <- list(constraints = rbind(c(1, -1,  0),
                                     c(0,  1, -1)),
                rhs = c(0, 0),
                neq = 0)

  expect_message(
    result <- goric(ct_obj, type = "gorica",
                    hypotheses = list(H1 = h_mat)),
    "vb|covariance"
  )

  expect_s3_class(result, "con_goric")
  expect_equal(nrow(result$result), 2)
})


# =============================================================================
# Edge cases: 1D problem (single parameter)
# =============================================================================

test_that("edge: gorica with a single parameter (scalar VCOV)", {
  est_1 <- c(mu = 3.0)
  vcov_1 <- matrix(0.05, 1, 1)
  result <- goric(est_1, VCOV = vcov_1, type = "gorica",
                  hypotheses = list(H1 = "mu > 0"))

  expect_s3_class(result, "con_goric")
  expect_equal(nrow(result$result), 2)
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(sum(result$result[[wt_col]]), 1, tolerance = 1e-6)
})

test_that("edge: gorica with a scalar VCOV (not a matrix)", {
  est_1 <- c(mu = 3.0)
  # VCOV as a scalar instead of a matrix - goric.default converts this
  result <- goric(est_1, VCOV = 0.05, type = "gorica",
                  hypotheses = list(H1 = "mu > 0"))

  expect_s3_class(result, "con_goric")
  expect_equal(nrow(result$result), 2)
})


# =============================================================================
# Edge cases: VCOV validation
# =============================================================================

test_that("edge: error for a non-square VCOV", {
  est_2 <- c(x1 = 1, x2 = 2)
  bad_vcov <- matrix(1:6, nrow = 2, ncol = 3)
  expect_error(
    goric(est_2, VCOV = bad_vcov, type = "gorica",
          hypotheses = list(H1 = "x1 > x2")),
    "square"
  )
})

test_that("edge: error for a VCOV with NA values", {
  est_2 <- c(x1 = 1, x2 = 2)
  na_vcov <- matrix(c(0.1, 0.01, 0.01, NA), 2, 2)
  expect_error(
    goric(est_2, VCOV = na_vcov, type = "gorica",
          hypotheses = list(H1 = "x1 > x2")),
    "NA|NaN"
  )
})

test_that("edge: error for a (nearly) singular VCOV", {
  est_2 <- c(x1 = 1, x2 = 2)
  # Exact singularity: row 2 = row 1
  sing_vcov <- matrix(c(1, 1, 1, 1), 2, 2)
  expect_error(
    goric(est_2, VCOV = sing_vcov, type = "gorica",
          hypotheses = list(H1 = "x1 > x2")),
    "singular"
  )
})


# =============================================================================
# Edge cases: Heq parameter
# =============================================================================

test_that("edge: Heq = TRUE with >1 hypothesis: Heq is ignored (warning)", {
  # With >1 hypothesis the default comparison is 'unconstrained', for which Heq is not 
  # valid: Heq is then ignored (with a warning).
  expect_warning(
    result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                    Heq = TRUE,
                    hypotheses = list(H1 = "x1 > x2", H2 = "x2 > x3")),
    "Heq.*ignored"
  )
  expect_false(result$Heq)
  expect_false("Heq" %in% result$result$model)
})

test_that("edge: Heq = TRUE with >1 hypothesis and comparison = 'complement': two warnings", {
  # comparison = 'complement' becomes 'unconstrained' (several hypotheses) and 
  # therefore Heq is ignored.
  w <- character(0)
  result <- withCallingHandlers(
    goric(est_3, VCOV = VCOV_3, type = "gorica", comparison = "complement", Heq = TRUE,
          hypotheses = list(H1 = "x1 > x2", H2 = "x2 > x3")),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("More than one hypothesis", w)))
  expect_true(any(grepl("Heq.*ignored", w)))
  expect_false(result$Heq)
})

test_that("print: a ratio with equal weights is shown (not 'NULL')", {
  # H1 and H2 overlap (equal log-likelihood and penalty), so the ratio is 1
  g <- goric(est_3, VCOV = VCOV_3, type = "gorica",
             hypotheses = list(H1 = "x1 > x2", H2 = "x2 > x3"))
  out <- capture.output(print(g))
  expect_false(any(grepl("NULL times", out)))
  # equal support is reported as such (not as '1.000 times more supported')
  expect_false(any(grepl("is 1.000 times more supported than", out)))
  expect_true(any(grepl("have \\(rounded to 3 decimals\\) equal support", out)))
})

test_that("edge: Heq = TRUE with comparison='unconstrained' gives a warning", {
  expect_warning(
    result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                    comparison = "unconstrained", Heq = TRUE,
                    hypotheses = list(H1 = "x1 > x2 > x3")),
    "Heq.*ignored|ignored"
  )
  # Heq must be FALSE in the output
  expect_false(result$Heq)
})

test_that("edge: Heq = TRUE with comparison='complement' adds the Heq row", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  comparison = "complement", Heq = TRUE,
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  expect_true("Heq" %in% result$result$model)
  # The Heq row contains the equality version (x1 = x2 = x3)
  expect_equal(nrow(result$result), 3)  # Heq + H1 + complement
})


# =============================================================================
# Edge cases: unnamed and empty hypothesis names
# =============================================================================

test_that("edge: hypotheses without names get automatic names", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  comparison = "none",
                  hypotheses = list("x1 > x2", "x2 > x3"))

  # Automatically named H1, H2
  expect_true("H1" %in% result$result$model)
  expect_true("H2" %in% result$result$model)
})

test_that("edge: hypotheses with empty names get automatic names", {
  hyps <- list("x1 > x2", "x2 > x3")
  names(hyps) <- c("", "")
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  comparison = "none",
                  hypotheses = hyps)

  expect_true("H1" %in% result$result$model)
  expect_true("H2" %in% result$result$model)
})


# =============================================================================
# Edge cases: unknown arguments
# =============================================================================

test_that("edge: an unknown argument in ... gives an error", {
  expect_error(
    goric(est_3, VCOV = VCOV_3, type = "gorica",
          onbekend_arg = 42,
          hypotheses = list(H1 = "x1 > x2 > x3")),
    "Unknown|unknown"
  )
})


# =============================================================================
# Edge cases: penalty_factor variants
# =============================================================================

test_that("edge: penalty_factor = NA gives an error", {
  expect_error(
    goric(est_3, VCOV = VCOV_3, type = "gorica",
          penalty_factor = NA,
          hypotheses = list(H1 = "x1 > x2 > x3")),
    "penalty factor"
  )
})

test_that("edge: penalty_factor = Inf gives large IC values", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  penalty_factor = Inf, comparison = "none",
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  expect_true(is.infinite(result$result$gorica[1]))
})


# =============================================================================
# Edge cases: sample_nobs as a vector (group sizes)
# =============================================================================

test_that("edge: sample_nobs as a vector is summed (goricac)", {
  expect_message(
    result <- goric(est_3, VCOV = VCOV_3, type = "goricac",
                    sample_nobs = c(30, 30, 30), nr_nuis_param = 1,
                    hypotheses = list(H1 = "x1 > x2 > x3")),
    "group sizes|total"
  )

  expect_equal(result$sample_nobs, 90)
})


# =============================================================================
# Edge cases: complement with equality restrictions only
# =============================================================================

test_that("edge: complement + equalities only switches to unconstrained", {
  expect_message(
    result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                    comparison = "complement",
                    hypotheses = list(H1 = "x1 = x2 = x3")),
    "unconstrained"
  )

  # Complement of a pure equality = unconstrained
  expect_true("unconstrained" %in% result$result$model)
  expect_false("complement" %in% result$result$model)
})


# =============================================================================
# Edge cases: large number of hypotheses
# =============================================================================

test_that("edge: 5 hypotheses at once", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(
                    H1 = "x1 > x2 > x3",
                    H2 = "x1 > x2 = x3",
                    H3 = "x1 = x2 > x3",
                    H4 = "x3 > x2 > x1",
                    H5 = "x1 = x2 = x3"
                  ))

  # 5 hypotheses + unconstrained = 6 rows
  expect_equal(nrow(result$result), 6)
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(sum(result$result[[wt_col]]), 1, tolerance = 1e-6)

  # H1 (the true ordering) must have the highest weight
  weights <- result$result[[wt_col]]
  names(weights) <- result$result$model
  expect_true(which.max(weights) == which(result$result$model == "H1"))
})


# =============================================================================
# Edge cases: identical hypotheses (degenerate case)
# =============================================================================

test_that("edge: two identical hypotheses give equal IC values", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  comparison = "none",
                  hypotheses = list(H1 = "x1 > x2 > x3",
                                    H2 = "x1 > x2 > x3"))

  expect_equal(result$result$gorica[1], result$result$gorica[2], tolerance = 1e-8)
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(result$result[[wt_col]][1], result$result[[wt_col]][2], tolerance = 1e-6)
})


# =============================================================================
# Edge cases: 2D problem with a strong correlation
# =============================================================================

test_that("edge: a strongly correlated VCOV works", {
  est_2 <- c(a = 3, b = 1)
  # High correlation (r = 0.9)
  vcov_hc <- matrix(c(0.1, 0.09, 0.09, 0.1), 2, 2)
  result <- goric(est_2, VCOV = vcov_hc, type = "gorica",
                  hypotheses = list(H1 = "a > b"))

  expect_s3_class(result, "con_goric")
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(sum(result$result[[wt_col]]), 1, tolerance = 1e-6)
})


# =============================================================================
# Edge cases: data on the boundary (boundary solution)
# =============================================================================

test_that("edge: estimates exactly on the boundary (x1 = x2)", {
  # x1 == x2, hypothesis x1 > x2 => boundary
  est_boundary <- c(x1 = 3.0, x2 = 3.0, x3 = 1.0)
  result <- goric(est_boundary, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  expect_s3_class(result, "con_goric")
  # The model must still give valid IC values
  expect_true(all(is.finite(result$result$gorica)))
})

test_that("edge: estimates that violate the hypothesis (x3 > x1)", {
  # The estimates violate H1: x1 > x2 > x3
  est_violated <- c(x1 = 1.0, x2 = 2.0, x3 = 3.0)
  result <- goric(est_violated, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2 > x3"))

  expect_s3_class(result, "con_goric")
  # the complement must get more weight
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  weights <- result$result[[wt_col]]
  names(weights) <- result$result$model
  expect_true(weights["complement"] > weights["H1"])
})


# =============================================================================
# Edge cases: specific to goric.lm
# =============================================================================

test_that("edge: goric.lm type='goricc' small-sample correction", {
  result_c  <- goric(fit_lm, type = "goricc",
                     hypotheses = list(H1 = "group1 > group2 > group3"))
  result_nc <- goric(fit_lm, type = "goric",
                     hypotheses = list(H1 = "group1 > group2 > group3"))

  # goricc penalty >= goric penalty (small-sample correction)
  expect_true(result_c$result$penalty[1] >= result_nc$result$penalty[1] - 1e-6)
  expect_equal(result_c$type, "goricc")
})

test_that("edge: goric.lm with a model with intercept", {
  fit_int <- lm(y ~ group, data = df_anova)
  result <- goric(fit_int, type = "goric",
                  hypotheses = list(H1 = "group2 > 0; group3 > group2"))

  expect_s3_class(result, "con_goric")
})

test_that("edge: goric.lm comparison='complement' with >1 hypothesis -> unconstrained", {
  expect_warning(
    result <- goric(fit_lm, type = "goric",
                    comparison = "complement",
                    hypotheses = list(H1 = "group1 > group2 > group3",
                                      H2 = "group1 > group2 = group3")),
    "unconstrained"
  )

  expect_true("unconstrained" %in% result$result$model)
  expect_false("complement" %in% result$result$model)
})


# =============================================================================
# Edge cases: large VCOV (many parameters)
# =============================================================================

test_that("edge: 6 parameters, subset in the hypothesis", {
  est_6 <- c(a = 5, b = 4, c = 3, d = 2, e = 1, f = 0)
  vcov_6 <- diag(6) * 0.05

  # Hypothesis about a subset of the parameters
  result <- goric(est_6, VCOV = vcov_6, type = "gorica",
                  hypotheses = list(H1 = "a > b > c"))

  expect_s3_class(result, "con_goric")
  wt_col <- grep("weights", names(result$result), value = TRUE)[1]
  expect_equal(sum(result$result[[wt_col]]), 1, tolerance = 1e-6)
})


# =============================================================================
# Edge cases: restrictions separated by semicolons
# =============================================================================

test_that("edge: hypothesis with semicolons as separator", {
  result <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                  hypotheses = list(H1 = "x1 > x2; x2 > x3"))

  expect_s3_class(result, "con_goric")
  # Must be equivalent to x1 > x2 > x3
  res_chain <- goric(est_3, VCOV = VCOV_3, type = "gorica",
                     hypotheses = list(H1 = "x1 > x2 > x3"))
  expect_equal(result$result$gorica[1], res_chain$result$gorica[1], tolerance = 1e-6)
})

test_that("VCOV with names that differ from those of the estimates gives a warning", {
  est <- c(a = 0.1, b = 0.4, c = 0.8)
  V <- diag(c(0.04, 0.05, 0.06))
  dimnames(V) <- list(c("a", "b", "d"), c("a", "b", "d"))
  expect_warning(goric(est, VCOV = V, hypotheses = list(H1 = "a < b < c")),
                 "other names than the estimates")
  # without names: used by position
  expect_no_error(goric(est, VCOV = unname(V), hypotheses = list(H1 = "a < b < c")))
  # same names, other order: re-ordered
  V2 <- V; dimnames(V2) <- list(c("c", "a", "b"), c("c", "a", "b"))
  expect_no_error(goric(est, VCOV = V2, hypotheses = list(H1 = "a < b < c")))
})


# remove the S3 methods of the mock CTmeta class from the S3 registry again
unregister_coef_CTmeta()
unregister_vcov_CTmeta()
