# =============================================================================
# Tests: print() and summary() methods for evSyn - all input types
# =============================================================================

# --- Shared test data ---

# Estimates + VCOV for 3 studies
est1 <- c(x1 = 5.0, x2 = 3.0)
est2 <- c(x1 = 4.5, x2 = 2.5)
est3 <- c(x1 = 6.0, x2 = 2.0)
VCOV1 <- diag(c(0.10, 0.10))
VCOV2 <- diag(c(0.15, 0.15))
VCOV3 <- diag(c(0.12, 0.12))

H1 <- list(H1 = "x1 > x2")

# Goric objects (type = "gorica")
g1 <- goric(est1, VCOV = VCOV1, type = "gorica", hypotheses = H1)
g2 <- goric(est2, VCOV = VCOV2, type = "gorica", hypotheses = H1)
g3 <- goric(est3, VCOV = VCOV3, type = "gorica", hypotheses = H1)

# Goric objects (type = "goricac")
g1c <- goric(est1, VCOV = VCOV1, type = "goricac", hypotheses = H1, sample_nobs = 50,
             nr_nuis_param = 1)
g2c <- goric(est2, VCOV = VCOV2, type = "goricac", hypotheses = H1, sample_nobs = 50,
             nr_nuis_param = 1)
g3c <- goric(est3, VCOV = VCOV3, type = "goricac", hypotheses = H1, sample_nobs = 50,
             nr_nuis_param = 1)

# LL and PT from the goric objects
LL_list <- list(g1$result$loglik, g2$result$loglik, g3$result$loglik)
PT_list <- list(g1$result$penalty, g2$result$penalty, g3$result$penalty)

# IC values (gorica values)
IC_list <- list(g1$result$gorica, g2$result$gorica, g3$result$gorica)

# IC weights (gorica weights, sum to 1)
W_list <- list(g1$result$gorica.weights, g2$result$gorica.weights, g3$result$gorica.weights)

# IC ratios (each vector ends with 1 = normalised with respect to the last hypothesis)
R_list <- lapply(W_list, function(w) w / w[length(w)])


# =============================================================================
# 1. evSyn_gorica (input: list of goric objects)
# =============================================================================

test_that("evSyn_gorica: print() works without error", {
  es <- evSyn(object = list(g1, g2, g3))
  expect_output(print(es))
})

test_that("evSyn_gorica: summary() works without error", {
  es <- evSyn(object = list(g1, g2, g3))
  expect_output(print(summary(es)))
})

test_that("evSyn_gorica: print() shows Evidence Synthesis", {
  es <- evSyn(object = list(g1, g2, g3))
  out <- capture.output(print(es))
  expect_true(any(grepl("Evidence Synthesis|evidence synthesis", out)))
})

test_that("evSyn_gorica: summary() shows study-specific and cumulative results", {
  es <- evSyn(object = list(g1, g2, g3))
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Study-specific|study-specific", out)))
  expect_true(any(grepl("Cumulative|cumulative", out)))
  expect_true(any(grepl("Final", out)))
})

test_that("evSyn_gorica: type_ev = 'equal' works with print and summary", {
  es <- evSyn(object = list(g1, g2, g3), type_ev = "equal")
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn_gorica: type_ev = 'average' works with print and summary", {
  es <- evSyn(object = list(g1, g2, g3), type_ev = "average")
  expect_output(print(es))
  expect_output(print(summary(es)))
})


# =============================================================================
# 2. evSyn_est (input: estimates + VCOV)
# =============================================================================

test_that("evSyn_est: print() works without error", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1)
  expect_output(print(es))
})

test_that("evSyn_est: summary() works without error", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1)
  expect_output(print(summary(es)))
})

test_that("evSyn_est: print() shows Evidence Synthesis", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1)
  out <- capture.output(print(es))
  expect_true(any(grepl("Evidence Synthesis|evidence synthesis", out)))
})

test_that("evSyn_est: summary() shows study-specific and cumulative results", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Study-specific|study-specific", out)))
  expect_true(any(grepl("Cumulative|cumulative", out)))
  expect_true(any(grepl("Final", out)))
})

test_that("evSyn_est: type_ev = 'equal' works with print and summary", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1, type_ev = "equal")
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn_est: type_ev = 'average' works with print and summary", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1, type_ev = "average")
  expect_output(print(es))
  expect_output(print(summary(es)))
})


# =============================================================================
# 3. evSyn_LL (input: log-likelihood + penalty)
# =============================================================================

test_that("evSyn_LL: print() works without error", {
  es <- evSyn(object = LL_list, PT = PT_list)
  expect_output(print(es))
})

test_that("evSyn_LL: summary() works without error", {
  es <- evSyn(object = LL_list, PT = PT_list)
  expect_output(print(summary(es)))
})

test_that("evSyn_LL: print() shows Evidence Synthesis", {
  es <- evSyn(object = LL_list, PT = PT_list)
  out <- capture.output(print(es))
  expect_true(any(grepl("Evidence Synthesis|evidence synthesis", out)))
})

test_that("evSyn_LL: summary() shows study-specific and cumulative results", {
  es <- evSyn(object = LL_list, PT = PT_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Study-specific|study-specific", out)))
  expect_true(any(grepl("Cumulative|cumulative", out)))
  expect_true(any(grepl("Final", out)))
})

test_that("evSyn_LL: type_ev = 'equal' works with print and summary", {
  es <- evSyn(object = LL_list, PT = PT_list, type_ev = "equal")
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn_LL: type_ev = 'average' works with print and summary", {
  es <- evSyn(object = LL_list, PT = PT_list, type_ev = "average")
  expect_output(print(es))
  expect_output(print(summary(es)))
})


# =============================================================================
# 4. evSyn_ICvalues (input: IC values)
# =============================================================================

test_that("evSyn_ICvalues: print() works without error", {
  es <- evSyn(object = IC_list)
  expect_output(print(es))
})

test_that("evSyn_ICvalues: summary() works without error", {
  es <- evSyn(object = IC_list)
  expect_output(print(summary(es)))
})

test_that("evSyn_ICvalues: print() shows Evidence Synthesis", {
  es <- evSyn(object = IC_list)
  out <- capture.output(print(es))
  expect_true(any(grepl("Evidence Synthesis|evidence synthesis", out)))
})

test_that("evSyn_ICvalues: summary() shows cumulative results", {
  es <- evSyn(object = IC_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Cumulative|cumulative|Final", out)))
})

test_that("evSyn_ICvalues: type_ev = 'average' works with print and summary", {
  es <- evSyn(object = IC_list, type_ev = "average")
  expect_output(print(es))
  expect_output(print(summary(es)))
})


# =============================================================================
# 5. evSyn_ICweights (input: IC weights, sum to 1)
# =============================================================================

test_that("evSyn_ICweights: print() works without error", {
  es <- evSyn(object = W_list)
  expect_output(print(es))
})

test_that("evSyn_ICweights: summary() works without error", {
  es <- evSyn(object = W_list)
  expect_output(print(summary(es)))
})

test_that("evSyn_ICweights: print() shows Evidence Synthesis", {
  es <- evSyn(object = W_list)
  out <- capture.output(print(es))
  expect_true(any(grepl("Evidence Synthesis|evidence synthesis", out)))
})

test_that("evSyn_ICweights: summary() shows cumulative results", {
  es <- evSyn(object = W_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Cumulative|cumulative|Final", out)))
})

test_that("evSyn_ICweights: type_ev = 'average' works with print and summary", {
  es <- evSyn(object = W_list, type_ev = "average")
  expect_output(print(es))
  expect_output(print(summary(es)))
})


# =============================================================================
# 6. evSyn_ICratios (input: ratios of IC weights, each vector ends with 1)
# =============================================================================

test_that("evSyn_ICratios: print() works without error", {
  es <- evSyn(object = R_list)
  expect_output(print(es))
})

test_that("evSyn_ICratios: summary() works without error", {
  es <- evSyn(object = R_list)
  expect_output(print(summary(es)))
})

test_that("evSyn_ICratios: print() shows Evidence Synthesis", {
  es <- evSyn(object = R_list)
  out <- capture.output(print(es))
  expect_true(any(grepl("Evidence Synthesis|evidence synthesis", out)))
})

test_that("evSyn_ICratios: summary() shows cumulative results", {
  es <- evSyn(object = R_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Cumulative|cumulative|Final", out)))
})

test_that("evSyn_ICratios: type_ev = 'average' works with print and summary", {
  es <- evSyn(object = R_list, type_ev = "average")
  expect_output(print(es))
  expect_output(print(summary(es)))
})


# =============================================================================
# 7. Explicit input_type argument 
# =============================================================================

test_that("evSyn with input_type = 'gorica': print and summary work", {
  es <- evSyn(object = list(g1, g2, g3), input_type = "gorica")
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn with input_type = 'est_vcov': print and summary work", {
  es <- evSyn(object = list(est1, est2, est3), input_type = "est_vcov",
              VCOV = list(VCOV1, VCOV2, VCOV3), hypotheses = H1)
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn with input_type = 'll_pt': print and summary work", {
  es <- evSyn(object = LL_list, input_type = "ll_pt", PT = PT_list)
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn with input_type = 'icvalues': print and summary work", {
  es <- evSyn(object = IC_list, input_type = "icvalues")
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn with input_type = 'icweights': print and summary work", {
  es <- evSyn(object = W_list, input_type = "icweights")
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn with input_type = 'icratios': print and summary work", {
  es <- evSyn(object = R_list, input_type = "icratios")
  expect_output(print(es))
  expect_output(print(summary(es)))
})


# =============================================================================
# 8. Correct class assignment
# =============================================================================

test_that("evSyn_gorica: class contains 'evSyn' and 'evSyn_gorica'", {
  es <- evSyn(object = list(g1, g2, g3))
  expect_true("evSyn" %in% class(es))
  expect_true("evSyn_gorica" %in% class(es))
})

test_that("evSyn_est: class contains 'evSyn' and 'evSyn_est'", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1)
  expect_true("evSyn" %in% class(es))
  expect_true("evSyn_est" %in% class(es))
})

test_that("evSyn_LL: class contains 'evSyn' and 'evSyn_LL'", {
  es <- evSyn(object = LL_list, PT = PT_list)
  expect_true("evSyn" %in% class(es))
  expect_true("evSyn_LL" %in% class(es))
})

test_that("evSyn_ICvalues: class contains 'evSyn' and 'evSyn_ICvalues'", {
  es <- evSyn(object = IC_list)
  expect_true("evSyn" %in% class(es))
  expect_true("evSyn_ICvalues" %in% class(es))
})

test_that("evSyn_ICweights: class contains 'evSyn' and 'evSyn_ICweights'", {
  es <- evSyn(object = W_list)
  expect_true("evSyn" %in% class(es))
  expect_true("evSyn_ICweights" %in% class(es))
})

test_that("evSyn_ICratios: class contains 'evSyn' and 'evSyn_ICratios'", {
  es <- evSyn(object = R_list)
  expect_true("evSyn" %in% class(es))
  expect_true("evSyn_ICratios" %in% class(es))
})


# =============================================================================
# 9. summary returns the correct object
# =============================================================================

test_that("summary.evSyn returns class 'summary.evSyn'", {
  es <- evSyn(object = list(g1, g2, g3))
  s <- summary(es)
  expect_true(inherits(s, "summary.evSyn"))
})

test_that("summary.evSyn contains Final_Cumulative_results", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1)
  s <- summary(es)
  expect_true(!is.null(s$Final_Cumulative_results))
})

test_that("summary.evSyn contains Final_ratio_GORICA_weights", {
  es <- evSyn(object = list(g1, g2, g3))
  s <- summary(es)
  expect_true(!is.null(s$Final_ratio_GORICA_weights))
})


# =============================================================================
# 10. Several hypotheses
# =============================================================================

test_that("evSyn_est: several hypotheses - print and summary work", {
  H2 <- list(H1 = "x1 > x2", H2 = "x1 < x2")
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H2)
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn_gorica: several hypotheses - print and summary work", {
  H2 <- list(H1 = "x1 > x2", H2 = "x1 < x2")
  g1b <- goric(est1, VCOV = VCOV1, type = "gorica", hypotheses = H2)
  g2b <- goric(est2, VCOV = VCOV2, type = "gorica", hypotheses = H2)
  g3b <- goric(est3, VCOV = VCOV3, type = "gorica", hypotheses = H2)
  es <- evSyn(object = list(g1b, g2b, g3b))
  expect_output(print(es))
  expect_output(print(summary(es)))
})


# =============================================================================
# 11. Edge case: 2 studies (minimum)
# =============================================================================

test_that("evSyn_gorica: 2 studies - print and summary work", {
  es <- evSyn(object = list(g1, g2))
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn_LL: 2 studies - print and summary work", {
  es <- evSyn(object = LL_list[1:2], PT = PT_list[1:2])
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn_ICvalues: 2 studies - print and summary work", {
  es <- evSyn(object = IC_list[1:2])
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn_ICweights: 2 studies - print and summary work", {
  es <- evSyn(object = W_list[1:2])
  expect_output(print(es))
  expect_output(print(summary(es)))
})

test_that("evSyn_ICratios: 2 studies - print and summary work", {
  es <- evSyn(object = R_list[1:2])
  expect_output(print(es))
  expect_output(print(summary(es)))
})


# =============================================================================
# 12. study_names and hypo_names arguments
# =============================================================================

test_that("evSyn_gorica: custom study_names work with print and summary", {
  es <- evSyn(object = list(g1, g2, g3), 
              study_names = c("Studie A", "Studie B", "Studie C"))
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Studie A|Studie B|Studie C", out)))
})

test_that("evSyn_LL: custom hypo_names work with print and summary", {
  es <- evSyn(object = LL_list, PT = PT_list, 
              hypo_names = c("Hypothese1", "Unconstrained"))
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Hypothese1", out)))
})


# =============================================================================
# 13. Passing on the type: evSyn_gorica passes on the type correctly
# =============================================================================

test_that("evSyn_gorica: type = 'gorica' is passed on to the result", {
  es <- evSyn(object = list(g1, g2, g3))
  expect_equal(es[["type"]], "gorica")
})

test_that("evSyn_gorica: type = 'goricac' is passed on to the result", {
  es <- evSyn(object = list(g1c, g2c, g3c))
  expect_equal(es[["type"]], "goricac")
})

test_that("evSyn_est: type = 'gorica' is present in the result", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1)
  expect_equal(es[["type"]], "gorica")
})

test_that("evSyn_est: type = 'goricac' is present in the result", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1, type = "goricac", study_sample_nobs = c(50, 50, 50),
              study_nr_nuis_param = 1)
  expect_equal(es[["type"]], "goricac")
})

# test_that("evSyn_LL: type is NULL (not available from LL+PT input)", {
#   es <- evSyn(object = LL_list, PT = PT_list)
#   expect_null(es[["type"]])
# })

# test_that("evSyn_ICvalues: type is NULL (not available from IC values input)", {
#   es <- evSyn(object = IC_list)
#   expect_null(es[["type"]])
# })

# test_that("evSyn_ICweights: type is NULL (not available from IC weights input)", {
#   es <- evSyn(object = W_list)
#   expect_null(es[["type"]])
# })

# test_that("evSyn_ICratios: type is NULL (not available from IC ratios input)", {
#   es <- evSyn(object = R_list)
#   expect_null(es[["type"]])
# })


# =============================================================================
# 14. Type label in the print/summary output: GORICA vs GORICAC
# =============================================================================

test_that("evSyn_gorica (gorica): print shows 'GORICA' label", {
  es <- evSyn(object = list(g1, g2, g3))
  out <- capture.output(print(es))
  expect_true(any(grepl("GORICA", out)))
  # Must not contain GORICAC
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_gorica (goricac): print shows 'GORICAC' label", {
  es <- evSyn(object = list(g1c, g2c, g3c))
  out <- capture.output(print(es))
  expect_true(any(grepl("GORICAC", out)))
})

test_that("evSyn_gorica (gorica): summary shows 'GORICA' label", {
  es <- evSyn(object = list(g1, g2, g3))
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_gorica (goricac): summary shows 'GORICAC' label", {
  es <- evSyn(object = list(g1c, g2c, g3c))
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("GORICAC", out)))
})

test_that("evSyn_est (gorica): print shows 'GORICA' label", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1)
  out <- capture.output(print(es))
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_est (goricac): print shows 'GORICAC' label", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1, type = "goricac", study_sample_nobs = c(50, 50, 50),
              study_nr_nuis_param = 1)
  out <- capture.output(print(es))
  expect_true(any(grepl("GORICAC", out)))
})


# =============================================================================
# 15. Type absent: defaults to the 'GORICA' label (no crash)
# =============================================================================

test_that("evSyn_LL: print uses 'GORICA' as default label (type is NULL)", {
  es <- evSyn(object = LL_list, PT = PT_list)
  out <- capture.output(print(es))
  # Must show GORICA although type is NULL
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_LL: summary uses 'GORICA' as default label (type is NULL)", {
  es <- evSyn(object = LL_list, PT = PT_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_ICvalues: print uses 'GORICA' as default label (type is NULL)", {
  es <- evSyn(object = IC_list)
  out <- capture.output(print(es))
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_ICvalues: summary uses 'GORICA' as default label (type is NULL)", {
  es <- evSyn(object = IC_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_ICweights: print uses 'GORICA' as default label (type is NULL)", {
  es <- evSyn(object = W_list)
  out <- capture.output(print(es))
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_ICweights: summary uses 'GORICA' as default label (type is NULL)", {
  es <- evSyn(object = W_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_ICratios: print uses 'GORICA' as default label (type is NULL)", {
  es <- evSyn(object = R_list)
  out <- capture.output(print(es))
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})

test_that("evSyn_ICratios: summary uses 'GORICA' as default label (type is NULL)", {
  es <- evSyn(object = R_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("GORICA", out)))
  expect_false(any(grepl("GORICAC", out)))
})


# =============================================================================
# 16. Presence of the expected output elements per input type
# =============================================================================

test_that("evSyn_LL: summary shows LL weights, LL values, PT values and GORICA weights", {
  es <- evSyn(object = LL_list, PT = PT_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Log-likelihood weights", out)))
  expect_true(any(grepl("Log-likelihood values", out)))
  expect_true(any(grepl("Penalty term values", out)))
  expect_true(any(grepl("GORICA weights", out)))
})

test_that("evSyn_ICvalues: summary shows GORICA weights and GORICA values, no LL/PT", {
  es <- evSyn(object = IC_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("GORICA weights", out)))
  expect_true(any(grepl("GORICA values", out)))
  # ICvalues has no LL_m or PT_m
  expect_false(any(grepl("Log-likelihood values", out)))
  expect_false(any(grepl("Penalty term values", out)))
})

test_that("evSyn_ICweights: summary shows GORICA weights, no LL/PT/GORICA values", {
  es <- evSyn(object = W_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("GORICA weights", out)))
  # ICweights has no GORICA_m, LL_m or PT_m
  expect_false(any(grepl("GORICA values", out)))
  expect_false(any(grepl("Log-likelihood values", out)))
  expect_false(any(grepl("Penalty term values", out)))
})

test_that("evSyn_ICratios: summary shows GORICA weights and differences in GORICA values, no LL/PT/GORICA values", {
  es <- evSyn(object = R_list)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("GORICA weights", out)))
  # With ratios as input, only differences in GORICA values (relative to the 
  # reference hypothesis) are available, not the GORICA values themselves:
  expect_true(any(grepl("Difference in GORICA values", out)))
  expect_false(any(grepl("GORICA values", out) & !grepl("Diff(erence|\\.) in GORICA values", out)))
  expect_false(any(grepl("Log-likelihood values", out)))
  expect_false(any(grepl("Penalty term values", out)))
})

test_that("evSyn_est: summary shows LL weights, LL values, PT values and GORICA weights", {
  es <- evSyn(object = list(est1, est2, est3), VCOV = list(VCOV1, VCOV2, VCOV3),
              hypotheses = H1)
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Log-likelihood weights", out)))
  expect_true(any(grepl("Log-likelihood values", out)))
  expect_true(any(grepl("Penalty term values", out)))
  expect_true(any(grepl("GORICA weights", out)))
})

test_that("evSyn_gorica: summary shows LL weights, LL values, PT values and GORICA weights", {
  es <- evSyn(object = list(g1, g2, g3))
  out <- capture.output(print(summary(es)))
  expect_true(any(grepl("Log-likelihood weights", out)))
  expect_true(any(grepl("Log-likelihood values", out)))
  expect_true(any(grepl("Penalty term values", out)))
  expect_true(any(grepl("GORICA weights", out)))
})


# --- tests moved here from the former fix-round test files -------------------

# --- leave1studyout(): print with fixed decimals ---------------------------------

test_that("print of leave1studyout() shows weights with fixed decimals (e.g., 1.000)", {
  set.seed(1)
  est <- lapply(1:3, function(i) c(b1 = rnorm(1, 1, .05), b2 = rnorm(1, 0, .05)))
  vc  <- lapply(1:3, function(i) diag(c(.001, .001)))
  r   <- suppressMessages(evSyn(est, VCOV = vc, hypotheses = list(H1 = "b1 > b2")))
  l1  <- leave1studyout(r)
  out <- capture.output(print(l1))
  expect_true(any(grepl("1.000", out, fixed = TRUE)))
  expect_true(any(grepl("Preferred hypothesis", out)))
})


# --- leave1studyout(): order of the output, N_tot, and note ---------------------

test_that("leave1studyout(): IC weights first, N_tot (if available), and a note on the IC values", {
  set.seed(1)
  est <- lapply(1:3, function(i) c(b1 = rnorm(1, .3, .05), b2 = rnorm(1, 0, .05)))
  vc  <- lapply(1:3, function(i) diag(c(.01, .01)))
  r   <- suppressMessages(evSyn(est, VCOV = vc, hypotheses = list(H1 = "b1 > b2"),
                                study_sample_nobs = c(50, 100, 150)))
  l1  <- leave1studyout(r)
  expect_identical(names(l1)[1:3], c("OverallGoricaWeights", "OverallPrefHypo", "N_tot"))
  expect_equal(as.vector(l1$N_tot), c(250, 200, 150))
  out <- capture.output(print(l1))
  expect_true(grep("weights", out)[1] < grep("values", out)[1])
  expect_true(any(grepl("N_tot", out)))
  expect_true(any(grepl("cannot be compared across the", out)))
  # without sample sizes: no N_tot
  r2 <- suppressMessages(evSyn(est, VCOV = vc, hypotheses = list(H1 = "b1 > b2")))
  expect_null(leave1studyout(r2)$N_tot)
})


# --- evSyn(): the same order of the output elements in all evSyn functions -------

test_that("evSyn output: settings, studies, per study, cumulative, final (values before weights)", {
  set.seed(1)
  est <- lapply(1:3, function(i) c(b1 = rnorm(1, .3, .05), b2 = rnorm(1, 0, .05)))
  vc  <- lapply(1:3, function(i) diag(c(.01, .01)))
  r <- suppressMessages(evSyn(est, VCOV = vc, hypotheses = list(H1 = "b1 > b2")))
  nm <- names(r)
  pos <- function(x) match(x, nm)
  expect_true(pos("type") < pos("n_studies"))
  expect_true(pos("n_studies") < pos("LL_m"))
  expect_true(pos("GORICA_m") < pos("LL_weights_m"))
  expect_true(pos("GORICA_weight_m") < pos("Cumulative_LL"))
  expect_true(pos("Cumulative_GORICA") < pos("Cumulative_LL_weights"))
  expect_true(pos("Cumulative_GORICA_weights") < pos("Final_ratio_LL_weights"))
  # the same relative order for other input types (that have fewer elements)
  W <- lapply(asplit(r$GORICA_weight_m, 1), c)
  rw <- suppressMessages(evSyn(W))
  common <- intersect(nm, names(rw))
  expect_identical(names(rw)[names(rw) %in% common], nm[nm %in% common])
})
