# =============================================================================
# Tests for the points of the review 'reproduceer_fouten_Branch_Rebec'
# (A = silently wrong results, B = crashes / unclear errors, C = second round).
# The points A9, B1, B11, B13, C9 and C12 are at the end of this file.
# =============================================================================

est_rf <- c(a = 1, b = 0.5, c = 0.1)
V_rf   <- diag(0.1, 3)
dimnames(V_rf) <- list(names(est_rf), names(est_rf))
H2_rf  <- list(H1 = "a > b > c", H2 = "a < b < c")

set.seed(3)
d_lm_rf   <- data.frame(y = rnorm(50), x1 = rnorm(50), x2 = rnorm(50))
fit_lm_rf <- lm(y ~ x1 + x2, data = d_lm_rf)

set.seed(42)
n_g_rf   <- c(20, 25, 30)
d_bm_rf  <- data.frame(group = factor(rep(1:3, times = n_g_rf)))
d_bm_rf$y <- c(0, 0.4, 0.8)[d_bm_rf$group] + rnorm(sum(n_g_rf))
fit_bm_rf <- lm(y ~ -1 + group, data = d_bm_rf)
h_bm_rf   <- "group1 < group2 < group3"

# benchmark() without its progress output
quiet_bm <- function(...) {
  res <- NULL
  utils::capture.output(res <- suppressMessages(benchmark(...)))
  res
}
final_gw <- function(r) {
  x <- r$Cumulative_GORICA_weights
  unname(x[nrow(x), ])
}


# --- A1: named priorICweights ---------------------------------------------------

test_that("A1: named priorICweights are linked by name, not by position", {
  g_name <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                  priorICweights = c(H2 = 0.9, H1 = 0.1))
  g_pos  <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                  priorICweights = c(0.1, 0.9))
  expect_equal(g_name$result$gorica.weights, g_pos$result$gorica.weights)
  expect_equal(unname(g_name$priorICweights), c(0.1, 0.9))
  # the failsafe can be called 'complement' or 'unconstrained'
  g_u <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf,
               priorICweights = c(unconstrained = 0.2, H2 = 0.5, H1 = 0.3))
  expect_equal(unname(g_u$priorICweights), c(0.3, 0.5, 0.2))
  # names that do not belong to the set
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                     priorICweights = c(H2 = 0.9, Hx = 0.1)),
               "do not match the names")
})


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


# --- A3: small-sample correction ------------------------------------------------

test_that("A3: goricc with a too small sample gives a clear error", {
  set.seed(1)
  d_small   <- data.frame(y = rnorm(6), x1 = rnorm(6), x2 = rnorm(6), x3 = rnorm(6))
  fit_small <- lm(y ~ x1 + x2 + x3, data = d_small) # N = 6, p = 4: N - p - 2 = 0
  expect_error(goric(fit_small, hypotheses = list(H1 = "x1 > 0"), type = "goricc"),
               "restriktor ERROR: The sample size is too small")
  expect_error(summary(restriktor(fit_small, constraints = "x1 > 0"), goric = "goricc"),
               "restriktor ERROR: The sample size is too small")
  # negative denominator (N - p - 2 < 0)
  expect_error(small_sample_PT(4, N = 5), "too small")
  # the general (n_nuis != 1) and the multivariate version
  expect_error(small_sample_PT(3, N = 6, n_nuis = 2), "too small")
  expect_error(small_sample_PT(4, N = 5, n_nuis = 3, n_resp = 2), "too small")
  # large enough: the usual value
  expect_equal(small_sample_PT(2, N = 20), 20 * 3 / 16)
  # the uncorrected versions still work for the small sample
  expect_s3_class(goric(fit_small, hypotheses = list(H1 = "x1 > 0"), type = "goric"), "con_goric")
})


# --- A4: prior weight of 0 ------------------------------------------------------

test_that("A4: a prior weight of 0 gives weight 0, not NaN", {
  g <- goric(c(x = 100), VCOV = matrix(1), hypotheses = list(H = "x > 0"),
             priorICweights = c(0, 1))
  expect_equal(g$result$gorica.weights, c(0, 1))
  expect_equal(ic_weights_log(c(2, 10002), c(0, 1)), c(0, 1))
  expect_equal(ic_weights_log(c(1, 1)), c(0.5, 0.5))
  # same as the direct computation when nothing is extreme
  IC <- c(10, 12, 15); pr <- c(.2, .3, .5)
  w <- pr * exp(-IC / 2); w <- w / sum(w)
  expect_equal(ic_weights_log(IC, pr), w)
})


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


# --- A6, C13, C14: Heq ----------------------------------------------------------

test_that("A6a: Heq = TRUE with a range restriction gives an error", {
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > 0; a < 2"), Heq = TRUE),
               "restriktor ERROR.*range restriction")
})

test_that("A6b: Heq = TRUE is ignored for a hypothesis with only equalities", {
  expect_message(g <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a = b"), Heq = TRUE),
                 "'Heq' argument is ignored")
  expect_false("Heq" %in% g$result$model)
  expect_false(g$Heq)
})

test_that("Heq = TRUE still gives Heq, the hypothesis, and its complement", {
  g <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > b > c"), Heq = TRUE)
  expect_equal(g$result$model, c("Heq", "H1", "complement"))
  # the same as specifying the equality version by hand
  g_eq <- goric(est_rf, VCOV = V_rf, hypotheses = list(Heq0 = "a = b = c"), comparison = "none")
  expect_equal(g$result$loglik[1], g_eq$result$loglik[1])
  expect_equal(g$result$penalty[1], g_eq$result$penalty[1])
})

test_that("C13: Heq = TRUE works for a hypothesis given as a constraint matrix", {
  h <- list(H1 = list(constraints = rbind(c(1, -1, 0), c(0, 1, -1)), rhs = c(0, 0), neq = 0))
  g_mat <- goric(est_rf, VCOV = V_rf, Heq = TRUE, hypotheses = h)
  g_txt <- goric(est_rf, VCOV = V_rf, Heq = TRUE, hypotheses = list(H1 = "a > b > c"))
  expect_equal(g_mat$result$model, c("Heq", "H1", "complement"))
  expect_equal(g_mat$result$gorica.weights, g_txt$result$gorica.weights, tolerance = 1e-6)
})

test_that("C14: an infeasible Heq gives a restriktor error", {
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > 1; b > 2; a < b"), Heq = TRUE),
               "restriktor ERROR.*\\(Heq\\) cannot")
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > 1; a < 0; b > c"), Heq = TRUE),
               "restriktor ERROR")
})


# --- A7, B3: reserved names -----------------------------------------------------

test_that("A7: reserved names cannot be used for the hypotheses", {
  for (nm in c("complement", "unconstrained", "Heq")) {
    h <- stats::setNames(list("a > b > c", "a < b < c"), c(nm, "H2"))
    expect_error(goric(est_rf, VCOV = V_rf, hypotheses = h), "reserved")
  }
  # with add_Hc, also the name of the added complement
  h <- list(H1 = "a > b > c", "Complement of H1" = "a > b", H3 = "a > b; b > c; a > c")
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = h, add_Hc = "H1"), "reserved")
})

test_that("B3: a hypothesis name that contains 'unconstrained' or 'Heq' is fine", {
  g <- goric(est_rf, VCOV = V_rf, comparison = "unconstrained",
             hypotheses = list(unconstrained1 = "a > b > c", H2 = "a < b < c"))
  expect_equal(g$result$model, c("unconstrained1", "H2", "unconstrained"))
  g2 <- goric(est_rf, VCOV = V_rf, hypotheses = list(Heq2 = "a > b > c"), Heq = TRUE)
  expect_equal(g2$result$model, c("Heq", "Heq2", "complement"))
})


# --- B2, B4, B5 -----------------------------------------------------------------

test_that("B2: summary(brief = FALSE) works with ':=' definitions", {
  g <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "d := a - b; d > 0"))
  expect_error(out <- capture.output(summary(g, brief = FALSE)), NA)
  expect_true(any(grepl("Restriction matrices", out)))
})

test_that("B4: format_numeric() handles NA, NaN and Inf", {
  expect_equal(sapply(c(NA, NaN, Inf, -Inf), format_numeric), c("NA", "NaN", "Inf", "-Inf"))
  expect_equal(format_numeric(0.5), "0.500")
})

test_that("B5: mlm versus complement gives one column per coefficient", {
  set.seed(1)
  d_mv <- data.frame(Group = factor(rep(c("Active", "No", "Passive"), c(6, 6, 5))))
  d_mv$Age  <- 30 + 2 * (d_mv$Group == "No") + rnorm(17, sd = 3)
  d_mv$Age2 <- d_mv$Age^2 / 30 + rnorm(17)
  fit_mv <- lm(cbind(Age, Age2) ~ Group, data = d_mv)
  g <- suppressMessages(goric(fit_mv, comparison = "complement",
    # (inequalities only: with an equality, the complement is the unconstrained hypothesis)
    hypotheses = list(H1 = "Age.GroupPassive > 0; Age.GroupPassive < Age.GroupNo")))
  expect_equal(ncol(g$ormle$b.restr), 6L)
  expect_false(anyNA(g$ormle$b.restr))
  expect_equal(rownames(g$ormle$b.restr), c("H1", "complement"))
})


# --- C8: type is not case sensitive --------------------------------------------

test_that("C8: type = 'GORICAC' is 'goricac'", {
  expect_equal(suppressMessages(check.type("GORICAC", "numeric")), "goricac")
  expect_equal(suppressMessages(check.type("Goricc", "numeric")), "goricac")
  g <- suppressMessages(goric(c(a = 1, b = 2), VCOV = diag(2) * .1, hypotheses = list(H1 = "a > b"),
                              type = "GORICAC", sample_nobs = 10, nr_nuis_param = 1))
  expect_equal(g$type, "goricac")
})


# --- C10: sentences in print and summary ----------------------------------------

test_that("C10a: equal support is reported as such", {
  g <- goric(c(a = 0, b = 0), VCOV = diag(2), hypotheses = list(H1 = "a > b", H2 = "a < b"),
             comparison = "none")
  out <- paste(suppressMessages(capture.output(print(g))), collapse = " ")
  expect_false(grepl("1.000 times more supported", out, fixed = TRUE))
  expect_match(out, "have \\(rounded to 3 decimals\\) equal support")
  expect_equal(support_bullet("H1", "H2", "2.500"), paste0(sQuote("H1"), " is 2.500 times more supported than ", sQuote("H2")))
  expect_match(support_bullet("H1", "H2", "1.00"), "rounded to 2 decimals")
})

test_that("C10b: with two hypotheses, the sentence starts from the best one", {
  g <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a < b < c", H2 = "a > b > c"), comparison = "none")
  out <- paste(suppressMessages(capture.output(print(g))), collapse = " ")
  expect_false(grepl("has 0\\.[0-9]+ times more support", out))
  ratio <- sprintf("%.2f", g$ratio.gw[2, 1])
  expect_match(out, paste0("H2. has ", ratio, " times more support than .H1"))
  # unchanged when the first one is the best
  g2 <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none")
  out2 <- paste(suppressMessages(capture.output(print(g2))), collapse = " ")
  expect_match(out2, paste0("H1. has ", sprintf("%.2f", g2$ratio.gw[1, 2]), " times more support than .H2"))
})

test_that("C10c: summary with Heq is about the hypothesis versus the complement of it", {
  g <- goric(c(a = 0, b = 0.01), VCOV = diag(.5, 2), hypotheses = list(H1 = "a > b"), Heq = TRUE)
  out <- paste(suppressMessages(capture.output(summary(g))), collapse = " ")
  out <- gsub("\\s+", " ", out)
  expect_false(grepl("'Heq' has|‘Heq’ has", out))
  expect_match(out, "Heq\\) is the best in the set")
  expect_match(out, paste0("H1. has ", sprintf("%.2f", g$ratio.gw[2, 3]), " times more support than the complement of .H1"))
  # without Heq: as before
  g0 <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > b > c"))
  out0 <- gsub("\\s+", " ", paste(suppressMessages(capture.output(summary(g0))), collapse = " "))
  expect_match(out0, paste0("H1. has ", sprintf("%.2f", g0$ratio.gw[1, 2]), " times more support than its complement"))
})


# --- evSyn: input checks and names ----------------------------------------------

test_that("A8: named input vectors are combined by name", {
  r <- evSyn(list(c(a = 0, b = 2), c(b = 0, a = 2)), input_type = "icvalues")
  expect_equal(final_gw(r), c(0.5, 0.5))
  # unnamed: by position, as before
  r2 <- evSyn(list(c(0, 2), c(0, 2)), input_type = "icvalues")
  expect_true(final_gw(r2)[1] > 0.8)
  # different names
  expect_error(evSyn(list(c(a = 0, b = 2), c(b = 0, d = 2)), input_type = "icvalues"),
               "names in 'object' differ")
})

test_that("A10a: a different number of hypotheses per study gives an error", {
  expect_error(evSyn(list(c(0.6, 0.3, 0.1), c(0.2, 0.8)), input_type = "icweights"),
               "restriktor ERROR: The number of hypotheses must be identical")
})

test_that("A10b: goric objects with a different comparison cannot be combined", {
  g_c <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf[1], comparison = "complement")
  g_u <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf[1], comparison = "unconstrained")
  expect_error(suppressMessages(evSyn(list(g_c, g_u))), "same comparison")
  g_n <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none")
  g_2 <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "unconstrained")
  expect_error(suppressMessages(evSyn(list(g_2, g_n))), "restriktor ERROR")
})

test_that("A11: the names of PT are lined up with those of the log-likelihoods", {
  LL   <- list(c(a = -10, b = -12), c(a = -9, b = -13))
  PT_1 <- list(c(a = 1, b = 2), c(a = 1, b = 2))
  PT_2 <- list(c(b = 2, a = 1), c(a = 1, b = 2))
  expect_equal(final_gw(evSyn(LL, PT = PT_2)), final_gw(evSyn(LL, PT = PT_1)))
  expect_error(evSyn(LL, PT = list(c(a = 1, d = 2), c(a = 1, b = 2))), "names in 'PT' differ")
})

test_that("A12 (unchanged by design): study_weights do not affect the LL weights", {
  est_l <- list(c(a = 1, b = .5, c = .1), c(a = .2, b = .6, c = .4), c(a = .9, b = .1, c = .3))
  V_l   <- list(diag(.1, 3), diag(.2, 3), diag(.05, 3))
  e0 <- evSyn(est_l, VCOV = V_l, hypotheses = H2_rf)
  e1 <- suppressMessages(evSyn(est_l, VCOV = V_l, hypotheses = H2_rf, study_weights = c(.1, .1, .8)))
  n <- nrow(e0$Cumulative_LL_weights)
  expect_equal(e1$Cumulative_LL_weights[n, ], e0$Cumulative_LL_weights[n, ])
  expect_false(isTRUE(all.equal(final_gw(e1), final_gw(e0))))
})

test_that("A14: extreme weights do not underflow to NaN", {
  W <- c(rep(list(c(1e-200, 1)), 3), rep(list(c(1, 1e-200)), 3))
  expect_equal(final_gw(evSyn(W, input_type = "icweights")), c(0.5, 0.5))
  expect_equal(final_gw(evSyn(W, input_type = "icweights", type_ev = "average")), c(0.5, 0.5))
  # ordinary weights: the same as the direct product
  W2 <- list(c(.6, .3, .1), c(.2, .5, .3), c(.3, .3, .4))
  direct <- Reduce(`*`, W2); direct <- direct / sum(direct)
  expect_equal(final_gw(evSyn(W2, input_type = "icweights")), direct)
  # with study weights (as powers), in the average-evidence approach
  sw <- c(.5, .3, .2)
  direct_avg <- W2[[1]]^sw[1] * W2[[2]]^sw[2] * W2[[3]]^sw[3]; direct_avg <- direct_avg / sum(direct_avg)
  expect_equal(final_gw(evSyn(W2, input_type = "icweights", type_ev = "average", study_weights = sw)),
               direct_avg)
  expect_error(evSyn(W, input_type = "icweights", order_studies = "descending"), NA)
})

test_that("B6: NA in the input gives a clear error", {
  expect_error(evSyn(list(c(0.6, NA, 0.1), c(0.2, 0.5, 0.3)), input_type = "icweights"),
               "restriktor ERROR.*NA or NaN values \\(study 1\\)")
  expect_error(evSyn(list(c(1, 2), c(NaN, 2)), input_type = "icvalues"), "study 2")
})

test_that("B7: evSyn with estimates and Heq = TRUE", {
  r <- evSyn(list(est_rf, est_rf), VCOV = list(V_rf, V_rf), hypotheses = H2_rf[1], Heq = TRUE)
  expect_equal(colnames(r$Cumulative_GORICA_weights), c("Heq", "H1", "Complement"))
  expect_equal(sum(final_gw(r)), 1)
  # one study: the same as goric()
  r1 <- evSyn(list(est_rf), VCOV = list(V_rf), hypotheses = H2_rf[1], Heq = TRUE)
  g1 <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf[1], Heq = TRUE)
  expect_equal(final_gw(r1), g1$result$gorica.weights)
  expect_error(out <- capture.output(print(r), print(summary(r))), NA)
  # only for one hypothesis versus its complement
  expect_error(evSyn(list(est_rf, est_rf), VCOV = list(V_rf, V_rf), hypotheses = H2_rf, Heq = TRUE),
               "Heq = TRUE is only possible")
})

test_that("B8: plot(output_type = 'll_weights') needs log-likelihood values", {
  r <- evSyn(list(c(0, 2), c(1, 0)), input_type = "icvalues")
  expect_error(plot(r, output_type = "ll_weights"), "restriktor ERROR.*not available")
})

test_that("C1: named priorICweights in evSyn are linked by name", {
  W <- list(c(.6, .3, .1), c(.2, .5, .3))
  r_n <- evSyn(W, input_type = "icweights", priorICweights = c(H3 = .8, H1 = .1, H2 = .1))
  r_p <- evSyn(W, input_type = "icweights", priorICweights = c(.1, .1, .8))
  expect_equal(final_gw(r_n), final_gw(r_p))
  expect_error(evSyn(W, input_type = "icweights", priorICweights = c(H3 = .8, H1 = .1, Hx = .1)),
               "do not match")
  # estimates: the failsafe by either name
  r_e <- evSyn(list(est_rf, est_rf), VCOV = list(V_rf, V_rf), hypotheses = H2_rf,
               priorICweights = c(unconstrained = .2, H2 = .5, H1 = .3))
  r_e2 <- evSyn(list(est_rf, est_rf), VCOV = list(V_rf, V_rf), hypotheses = H2_rf,
                priorICweights = c(.3, .5, .2))
  expect_equal(final_gw(r_e), final_gw(r_e2))
})

test_that("C2: named study_weights are linked to study_names", {
  W <- list(c(.6, .3, .1), c(.2, .5, .3))
  r_n <- suppressMessages(evSyn(W, input_type = "icweights", study_names = c("A", "B"),
                                study_weights = c(B = .9, A = .1)))
  r_p <- suppressMessages(evSyn(W, input_type = "icweights", study_names = c("A", "B"),
                                study_weights = c(.1, .9)))
  expect_equal(final_gw(r_n), final_gw(r_p))
  expect_error(evSyn(W, input_type = "icweights", study_names = c("A", "B"),
                     study_weights = c(B = .9, C = .1)), "do not match")
})

test_that("C3: hypothesis sets with the same names in another order are re-ordered", {
  expect_warning(
    r_sw <- evSyn(list(est_rf, est_rf), VCOV = list(V_rf, V_rf), hypotheses = list(H2_rf, H2_rf[2:1])),
    NA)
  r_eq <- evSyn(list(est_rf, est_rf), VCOV = list(V_rf, V_rf), hypotheses = list(H2_rf, H2_rf))
  expect_equal(final_gw(r_sw), final_gw(r_eq))
  expect_equal(colnames(r_sw$Cumulative_GORICA_weights), c("H1", "H2", "Unconstrained"))
  # different names: renamed with a warning, as before
  expect_warning(evSyn(list(est_rf, est_rf), VCOV = list(V_rf, V_rf),
                       hypotheses = list(list(Ha = "a > b > c"), list(Hb = "a > b > c"))),
                 "Renaming hypotheses")
})

test_that("C4: differently specified hypotheses with the same name give a message", {
  g_a <- goric(est_rf, VCOV = V_rf, hypotheses = list("a > b > c"))
  g_b <- goric(est_rf, VCOV = V_rf, hypotheses = list("a < b < c"))
  expect_message(r <- evSyn(list(g_a, g_b)), "same underlying theory")
  expect_equal(length(final_gw(r)), 2L)
  # identical hypotheses: no such message
  expect_message(evSyn(list(g_a, g_a)), NA)
})


# --- benchmark ------------------------------------------------------------------

test_that("A15: the error probability uses the penalty factor of the goric object", {
  hyp <- list(H1 = h_bm_rf, H2 = "group1 > group2 > group3")
  g4  <- goric(fit_bm_rf, hypotheses = hyp, penalty_factor = 4)
  b4  <- quiet_bm(g4, iter = 5, seed = 1)
  expected <- goric(fit_bm_rf, hypotheses = hyp[1], type = "gorica", penalty_factor = 4,
                    comparison = "complement")$result$gorica.weights[2]
  expect_equal(unname(b4$error_prob_pref_hypo), expected, tolerance = 1e-6)
})

test_that("A16: benchmark() leaves the global progressr handlers alone", {
  skip_if_not_installed("progressr")
  before <- progressr::handlers()
  on.exit(progressr::handlers(before))
  b <- quiet_bm(goric(fit_bm_rf, hypotheses = list(H1 = h_bm_rf)), iter = 5, seed = 1)
  expect_identical(progressr::handlers(), before)
})

test_that("B9, B10: infinite ratios of weights do not crash benchmark() and plot()", {
  g_inf <- goric(c(a = 0, b = 20), VCOV = diag(2) * .01, hypotheses = list(H = "a < b"))
  expect_error(b <- quiet_bm(g_inf, iter = 10, seed = 2), NA)
  expect_error(out <- capture.output(suppressMessages(print(b))), NA)
  # infinite draws: no error (a few infinite draws are left out; samples that 
  # are entirely infinite are a point mass)
  ov <- compute_overlap(c(1, 2, Inf), c(1, 2, 3))
  expect_true(is.numeric(ov) && length(ov) == 1L && (is.na(ov) || (ov >= 0 && ov <= 1)))
  expect_equal(compute_overlap(c(Inf, Inf), c(1, 2, 3)), 0)
  expect_equal(compute_overlap(c(Inf, Inf), c(Inf, Inf, Inf)), 1)
  e2 <- c(a = 0, b = 60); V2 <- diag(1e-4, 2); dimnames(V2) <- list(names(e2), names(e2))
  g <- goric(e2, VCOV = V2, hypotheses = list(H1 = "a < b"), comparison = "complement")
  b2 <- quiet_bm(g, iter = 10, seed = 1, pop_est = rbind(Big = e2, Null = c(30, 30)))
  skip_if_not_installed("ggplot2")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_error(suppressWarnings(suppressMessages(plot(b2, output_type = "rgw"))), NA)
})

test_that("B12: duplicated population names are made unique", {
  e3 <- c(a = .1, b = .3, c = .6)
  g <- goric(e3, VCOV = diag(.04, 3), hypotheses = list(H1 = "a < b < c"), comparison = "complement")
  b <- quiet_bm(g, iter = 3, seed = 1, pop_est = rbind(A = e3, A = 2 * e3))
  expect_equal(names(b$benchmarks$goric_weights), c("pop_est = A", "pop_est = A.1"))
  expect_message(unique_population_names(c("A", "A")), "not unique")
  expect_equal(unique_population_names(c("A", "B")), c("A", "B"))
})

test_that("C5: the observed Cohen's f is based on the group sizes of the data", {
  g <- goric(fit_bm_rf, hypotheses = list(H1 = h_bm_rf), comparison = "complement")
  b <- quiet_bm(g, model_type = "means", iter = 5, seed = 1, alt_group_size = c(100, 10, 10))
  s2 <- sum(residuals(fit_bm_rf)^2) / nrow(d_bm_rf)
  cohens_f <- function(m, N) { mu <- sum(N * m) / sum(N); unname(sqrt(sum(N * (m - mu)^2) / sum(N)) / sqrt(s2)) }
  expect_equal(unname(b$cohens_f_observed), cohens_f(coef(fit_bm_rf), n_g_rf), tolerance = 1e-6)
  expect_equal(unname(b$cohens_f_alt_group_size), cohens_f(coef(fit_bm_rf), c(100, 10, 10)), tolerance = 1e-6)
  # the default 'Observed' population has the observed group means
  expect_equal(unname(b$pop_es[2]), unname(b$cohens_f_alt_group_size))
  out <- capture.output(suppressMessages(print(b)))
  expect_true(any(grepl("for alt_group_size", out)))
  # without alt_group_size: nothing extra
  b0 <- quiet_bm(g, model_type = "means", iter = 5, seed = 1)
  expect_null(b0$cohens_f_alt_group_size)
  expect_equal(unname(b0$pop_es[2]), unname(b0$cohens_f_observed))
})

test_that("C6: the sample size of the fitted model is used to rescale VCOV", {
  g_n <- suppressMessages(goric(fit_bm_rf, hypotheses = list(H1 = h_bm_rf), comparison = "complement",
                                sample_nobs = 1000))
  expect_message(utils::capture.output(
    b <- benchmark(g_n, model_type = "asymp", iter = 5, seed = 1, alt_sample_size = 150)),
    "differs from the sample size of the fitted model")
  expect_equal(unname(b$pop_VCOV[1, 1] / g_n$VCOV[1, 1]), 0.5) # 75 / 150
})

test_that("C7: an ignored sample_size is reported (message and printed output)", {
  g <- goric(fit_bm_rf, hypotheses = list(H1 = h_bm_rf), comparison = "complement")
  expect_message(utils::capture.output(
    b <- benchmark(g, model_type = "asymp", iter = 5, seed = 1, sample_size = 30, alt_sample_size = 150)),
    "'sample_size' \\(30\\) is ignored")
  expect_equal(unname(b$pop_VCOV[1, 1] / g$VCOV[1, 1]), 0.5) # still based on N = 75
  out <- capture.output(suppressMessages(print(b)))
  expect_true(any(grepl("'sample_size' \\(30\\) is ignored", out)))
  # no note when sample_size is not specified or equals N
  b0 <- quiet_bm(g, model_type = "asymp", iter = 5, seed = 1, sample_size = 75, alt_sample_size = 150)
  expect_null(b0$sample_size_note)
})

test_that("C11: a control list with one option is passed on", {
  g <- goric(fit_bm_rf, hypotheses = list(H1 = h_bm_rf), comparison = "complement")
  seen <- new.env(); seen$n <- 0L
  local_mocked_bindings(
    calculate_error_probability = function(object, hypos, pref_hypo, est, VCOV, control, ...) {
      if (identical(control$mix_weights_bootstrap_limit, 77)) seen$n <- seen$n + 1L
      0.5
    })
  quiet_bm(g, model_type = "asymp", iter = 2, seed = 1, control = list(mix_weights_bootstrap_limit = 77))
  quiet_bm(g, model_type = "means", iter = 2, seed = 1, control = list(mix_weights_bootstrap_limit = 77))
  expect_equal(seen$n, 2L)
})

test_that("C15: iter must be a single whole number >= 1", {
  g <- goric(fit_bm_rf, hypotheses = list(H1 = h_bm_rf), comparison = "complement")
  expect_error(benchmark(g, iter = -5, seed = 1), "restriktor ERROR: The argument 'iter'")
  expect_error(benchmark(g, iter = c(10, 20), seed = 1), "restriktor ERROR: The argument 'iter'")
  expect_error(benchmark(g, model_type = "means", iter = 2.5), "restriktor ERROR: The argument 'iter'")
  expect_error(check_benchmark_iter(NULL), NA)
  expect_error(check_benchmark_iter(10), NA)
})

test_that("C16: pop_est can be a data frame", {
  g  <- goric(fit_bm_rf, hypotheses = list(H1 = h_bm_rf), comparison = "complement")
  pe <- rbind(a = c(0, .5, 1), b = c(0, 0, 0))
  b_m <- quiet_bm(g, model_type = "asymp", iter = 3, seed = 1, pop_est = pe)
  b_d <- quiet_bm(g, model_type = "asymp", iter = 3, seed = 1, pop_est = data.frame(pe))
  expect_equal(b_d$benchmarks, b_m$benchmarks)
  expect_error(benchmark(g, model_type = "asymp", iter = 3, pop_est = data.frame(x = c("a", "b"))),
               "'pop_est' should be numeric")
})


# =============================================================================
# Second round: A9, B1, B11, B13, C9, C12
# =============================================================================

# --- A9: goric objects with the hypotheses in another order ---------------------

test_that("A9: goric objects with the same hypotheses in another order are combined by name", {
  g1 <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf,      comparison = "unconstrained")
  g2 <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf[2:1], comparison = "unconstrained")
  expect_message(r_sw <- evSyn(list(g1, g2)), "combined by name")
  r_eq <- evSyn(list(g1, g1))
  expect_equal(final_gw(r_sw), final_gw(r_eq))
  expect_equal(colnames(r_sw$Cumulative_GORICA_weights), c("H1", "H2", "unconstrained"))
  expect_equal(r_sw$LL_m, r_eq$LL_m)
  expect_equal(r_sw$PT_m, r_eq$PT_m)
  # the stored goric objects are in the same order as well
  expect_equal(as.character(r_sw$goric_studies[[2]]$result$model), c("H1", "H2", "unconstrained"))
  # also with three hypotheses and comparison = "none", and the first study leading
  h3 <- list(Ha = "a > b > c", Hb = "a < b < c", Hc = "a > b; b < c")
  ga <- goric(est_rf, VCOV = V_rf, hypotheses = h3, comparison = "none")
  gb <- goric(est_rf, VCOV = V_rf, hypotheses = h3[c(3, 1, 2)], comparison = "none")
  r3 <- suppressMessages(evSyn(list(gb, ga)))
  expect_equal(colnames(r3$Cumulative_GORICA_weights), c("Hc", "Ha", "Hb"))
  expect_equal(final_gw(r3), final_gw(suppressMessages(evSyn(list(ga, ga))))[c(3, 1, 2)])
})

test_that("A9: a re-ordered goric object is internally consistent", {
  h3 <- list(Ha = "a > b > c", Hb = "a < b < c", Hc = "a > b; b < c")
  ga <- goric(est_rf, VCOV = V_rf, hypotheses = h3)
  gb <- goric(est_rf, VCOV = V_rf, hypotheses = h3[c(3, 1, 2)])
  gr <- .goric_reorder_models(gb, as.character(ga$result$model))
  expect_equal(gr$result, ga$result, tolerance = 1e-6)
  expect_equal(unclass(gr$ratio.gw), unclass(ga$ratio.gw), tolerance = 1e-6)
  expect_equal(gr$objectNames, ga$objectNames)
  expect_equal(names(gr$objectList), names(ga$objectList))
  expect_equal(gr$constraints, ga$constraints)
  expect_equal(gr$rhs, ga$rhs)
  expect_equal(gr$best_hypo, ga$best_hypo)
  expect_equal(rownames(gr$ormle$b.restr), rownames(ga$ormle$b.restr))
  expect_equal(names(gr$rerun_args$hypotheses), names(h3))
  # nothing changes when the order is already the same
  expect_identical(.goric_reorder_models(ga, as.character(ga$result$model)), ga)
})

test_that("A9: CIs and the forest plot use the re-ordered objects", {
  g1 <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf)
  g2 <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf[2:1])
  r_sw <- suppressMessages(evSyn(list(g1, g2)))
  r_eq <- evSyn(list(g1, g1))
  ci_sw <- evSyn_CI(r_sw, B = 50, seed = 1)
  ci_eq <- evSyn_CI(r_eq, B = 50, seed = 1)
  expect_equal(ci_sw$weights, ci_eq$weights, tolerance = 1e-6)
})

test_that("A9: different names are still combined per position, with a message", {
  g1 <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > b > c"))
  g3 <- goric(est_rf, VCOV = V_rf, hypotheses = list(Hx = "a > b > c"))
  expect_message(r <- evSyn(list(g1, g3)), "names of the hypotheses")
  expect_equal(colnames(r$Cumulative_GORICA_weights), c("H1", "complement"))
})


# --- B1: summary() for one hypothesis and comparison = "none" -------------------

test_that("B1: summary() works for one hypothesis with comparison = 'none'", {
  g <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf[1], comparison = "none")
  expect_error(out <- capture.output(summary(g)), NA)
  expect_true(any(grepl("Ratio GORICA-weights", out)))
  expect_error(out2 <- capture.output(summary(g, brief = FALSE)), NA)
  expect_true(any(grepl("Order-restricted coefficients", out2)))
  expect_error(capture.output(print(g)), NA)
  # goric with a fitted model
  g_lm <- goric(fit_lm_rf, hypotheses = list(H1 = "x1 > 0"), comparison = "none")
  expect_error(capture.output(summary(g_lm, brief = FALSE)), NA)
})

test_that("B1: fmt_ratio_matrix() keeps the dimensions and names", {
  m <- matrix(2.34567, 1, 1, dimnames = list("H1 (best)", "vs. H1"))
  expect_equal(fmt_ratio_matrix(m, "%.3f"), matrix(2.346, 1, 1, dimnames = dimnames(m)))
  m2 <- matrix(c(1, 0.5, 2, 1), 2, 2, dimnames = list(c("a", "b"), c("x", "y")))
  expect_equal(fmt_ratio_matrix(m2, "%.3f"), m2)
})


# --- B11: benchmark with one sample size per parameter --------------------------

test_that("B11: VCOV is rescaled per parameter and stays symmetric", {
  V3 <- diag(c(0.3, 0.2, 0.1)); V3[1, 2] <- V3[2, 1] <- 0.05
  N <- c(20, 25, 30)
  r <- rescale_VCOV_sample_size(V3, N, 150)
  D <- diag(sqrt(N / 150))
  expect_equal(r$VCOV, D %*% V3 %*% D)
  expect_true(isSymmetric(r$VCOV))
  expect_equal(r$N, c(150, 150, 150))
  # the variances follow the usual rule (variance x N / N_alt)
  expect_equal(diag(r$VCOV), diag(V3) * N / 150)
  # vectors for both
  r2 <- rescale_VCOV_sample_size(V3, N, c(40, 50, 60))
  expect_equal(r2$VCOV, V3 / 2)
  expect_equal(r2$N, c(40, 50, 60))
  # single numbers: as before
  r1 <- rescale_VCOV_sample_size(V3, 75, 150)
  expect_equal(r1$VCOV, V3 / 2)
  expect_equal(r1$N, 150)
  # a length that does not match the number of parameters
  expect_error(rescale_VCOV_sample_size(V3, c(20, 30), 150), "restriktor ERROR.*'sample_size'")
  expect_error(rescale_VCOV_sample_size(V3, 75, c(100, 150)), "restriktor ERROR.*'alt_sample_size'")
  expect_error(rescale_VCOV_sample_size(V3, 75, -1), "restriktor ERROR")
})

test_that("B11: benchmark() with a vector sample_size and alt_sample_size runs", {
  V3 <- diag(c(0.3, 0.2, 0.1)); V3[1, 2] <- V3[2, 1] <- 0.05
  g <- goric(c(a = 1, b = 2, c = 3), VCOV = V3, hypotheses = list(H = "a < b < c"),
             comparison = "complement", type = "gorica")
  expect_error(b <- quiet_bm(g, model_type = "asymp", iter = 5, seed = 1,
                             sample_size = c(20, 25, 30), alt_sample_size = 150), NA)
  D <- diag(sqrt(c(20, 25, 30) / 150))
  expect_equal(unname(b$pop_VCOV), D %*% V3 %*% D)
  expect_equal(b$sample_size, c(150, 150, 150))
  # with scalars: the same as before
  b1 <- quiet_bm(g, model_type = "asymp", iter = 5, seed = 1, sample_size = 75, alt_sample_size = 150)
  expect_equal(unname(b1$pop_VCOV), V3 / 2)
  # goricac: the total sample size is used
  g_c <- suppressMessages(goric(c(a = 1, b = 2, c = 3), VCOV = V3, hypotheses = list(H = "a < b < c"),
                                type = "goricac", sample_nobs = 75, nr_nuis_param = 1))
  expect_error(quiet_bm(g_c, model_type = "asymp", iter = 3, seed = 1,
                        alt_sample_size = c(40, 50, 60)), NA)
})


# --- B13: benchmark with hypotheses as constraint matrices ----------------------

# the 'Sample' values (first column) of the benchmark tables of the weights 
# and the ratios of weights (which rows are shown in the log-likelihood 
# tables depends on the draws)
sample_values <- function(b) {
  lapply(b$benchmarks[c("goric_weights", "ratio_goric_weights")], 
         function(fam) lapply(fam, function(m) m[, 1]))
}

test_that("B13: benchmark() works for hypotheses specified as constraint matrices", {
  A <- rbind(c(-1, 1, 0), c(0, -1, 1))
  g_mat <- goric(fit_bm_rf, hypotheses = list(H1 = list(constraints = A, rhs = c(0, 0), neq = 0)))
  g_txt <- goric(fit_bm_rf, hypotheses = list(H1 = h_bm_rf))
  b_mat <- quiet_bm(g_mat, iter = 5, seed = 1)
  b_txt <- quiet_bm(g_txt, iter = 5, seed = 1)
  expect_s3_class(b_mat, "benchmark")
  # Everything that does not depend on the random draws is the same as for 
  # the text version (the draws themselves differ, since parsing the text 
  # uses random numbers): the sample values, populations, error probability.
  expect_equal(sample_values(b_mat), sample_values(b_txt), tolerance = 1e-6)
  expect_equal(names(b_mat$benchmarks), names(b_txt$benchmarks))
  expect_equal(b_mat$error_prob_pref_hypo, b_txt$error_prob_pref_hypo, tolerance = 1e-6)
  expect_equal(b_mat$pop_est, b_txt$pop_est, tolerance = 1e-6)
  expect_equal(b_mat$pref_hypo_name, b_txt$pref_hypo_name)
  expect_error(capture.output(suppressMessages(print(b_mat))), NA)
  # model_type = "means"
  b_mat_m <- quiet_bm(g_mat, model_type = "means", iter = 5, seed = 1)
  b_txt_m <- quiet_bm(g_txt, model_type = "means", iter = 5, seed = 1)
  expect_equal(sample_values(b_mat_m), sample_values(b_txt_m), tolerance = 1e-6)
  expect_equal(b_mat_m$pop_es, b_txt_m$pop_es, tolerance = 1e-6)
})

test_that("B13: constraint matrices with estimates, two hypotheses, and Heq", {
  h_mat <- list(H1 = list(constraints = rbind(c(1, -1, 0), c(0, 1, -1))),
                H2 = list(constraints = rbind(c(-1, 1, 0), c(0, -1, 1))))
  g2_mat <- goric(est_rf, VCOV = V_rf, hypotheses = h_mat)
  g2_txt <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf)
  b_mat <- quiet_bm(g2_mat, iter = 5, seed = 1)
  b_txt <- quiet_bm(g2_txt, iter = 5, seed = 1)
  expect_equal(sample_values(b_mat), sample_values(b_txt), tolerance = 1e-6)
  expect_equal(b_mat$error_prob_pref_hypo, b_txt$error_prob_pref_hypo, tolerance = 1e-6)
  expect_equal(b_mat$pop_est, b_txt$pop_est, tolerance = 1e-6)
  # the hypotheses as passed on to goric()
  h <- benchmark_hypotheses(g2_mat)
  expect_equal(names(h), c("H1", "H2"))
  expect_equal(names(h$H1), c("constraints", "rhs", "neq"))
  expect_equal(benchmark_hypotheses(g2_txt), g2_txt$hypotheses_usr)
  # Heq
  gh_mat <- goric(est_rf, VCOV = V_rf, hypotheses = h_mat[1], Heq = TRUE)
  expect_error(bh <- quiet_bm(gh_mat, iter = 5, seed = 1), NA)
  expect_s3_class(bh, "benchmark")
})


# --- C9: rows of the ratio matrices by name, with and without ' (best)' ---------

test_that("C9: ratio.gw can be indexed with and without ' (best)'", {
  g <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf)
  expect_equal(rownames(g$ratio.gw), c("H1 (best)", "H2", "unconstrained"))
  expect_equal(g$ratio.gw["H1", ], g$ratio.gw["H1 (best)", ])
  expect_equal(g$ratio.gw["H1", ], g$ratio.gw[1, ])
  expect_equal(g$ratio.gw["H1", "vs. H2"], unclass(g$ratio.gw)[1, 2])
  expect_equal(g$ratio.gw["H2", ], g$ratio.gw[2, ])
  expect_equal(unname(g$ratio.gw[c("H2", "H1"), 2]), unclass(g$ratio.gw)[c(2, 1), 2], ignore_attr = TRUE)
  expect_equal(g$ratio.lw["H1", ], g$ratio.lw[1, ])
  expect_equal(g$ratio.pw["H1", ], g$ratio.pw[1, ])
  # the same code works whichever hypothesis is the best one
  g_r <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf[2:1])
  expect_equal(rownames(g_r$ratio.gw), c("H2", "H1 (best)", "unconstrained"))
  expect_equal(unname(g_r$ratio.gw["H1", "vs. H2"]), unname(g$ratio.gw["H1", "vs. H2"]))
  # unknown names still give an error
  expect_error(g$ratio.gw["Hx", ], "subscript out of bounds")
})

test_that("C9: the ratio matrices still behave as ordinary matrices", {
  g <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf)
  m <- g$ratio.gw
  expect_true(is.matrix(m))
  expect_true(is.numeric(m))
  expect_equal(dim(m), c(3L, 3L))
  expect_equal(m[2, 3], unclass(m)[2, 3])
  expect_equal(m[, 2], unclass(m)[, 2])
  expect_equal(m[4], unclass(m)[4])
  expect_equal(dim(m[1, , drop = FALSE]), c(1L, 3L))
  expect_equal(dim(m[-1, ]), c(2L, 3L))
  expect_equal(unclass(m[, ]), unclass(m))
  expect_equal(m * 2, unclass(m) * 2, ignore_attr = TRUE)
  expect_equal(apply(m, 1, max), apply(unclass(m), 1, max))
  # printed as a plain matrix (no class attribute shown)
  out <- capture.output(print(m))
  expect_false(any(grepl("attr\\(", out)))
  expect_true(any(grepl("H1 \\(best\\)", out)))
  # with add_Hc and with CIs
  g_hc <- suppressMessages(goric(est_rf, VCOV = V_rf, add_Hc = "H1",
                                 hypotheses = list(H1 = "a > b", H3 = "a > b > c")))
  expect_equal(g_hc$ratio.gw["H1", ], g_hc$ratio.gw[1, ])
  expect_equal(g_hc$ratio.gw["H3", ], g_hc$ratio.gw[2, ])
})


# --- C12: priorICweights as a matrix --------------------------------------------

test_that("C12: priorICweights as a matrix with one row or column", {
  w_vec <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                 priorICweights = c(.3, .7))$result$gorica.weights
  g_row <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                 priorICweights = matrix(c(.3, .7), nrow = 1))
  g_col <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                 priorICweights = matrix(c(.3, .7), ncol = 1))
  expect_equal(g_row$result$gorica.weights, w_vec)
  expect_equal(g_col$result$gorica.weights, w_vec)
  expect_null(dim(g_row$priorICweights))
  # names of the matrix are used
  g_nm <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                priorICweights = matrix(c(.7, .3), nrow = 1, dimnames = list(NULL, c("H2", "H1"))))
  expect_equal(g_nm$result$gorica.weights, w_vec)
  # a data frame with one row
  g_df <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                priorICweights = data.frame(H1 = .3, H2 = .7))
  expect_equal(g_df$result$gorica.weights, w_vec)
  # other matrices are refused
  expect_error(goric(est_rf, VCOV = V_rf, hypotheses = H2_rf, comparison = "none",
                     priorICweights = matrix(.25, 2, 2)), "restriktor ERROR.*2 x 2 matrix")
  expect_equal(priorICweights_as_vector(c(a = 1, b = 2)), c(a = 1, b = 2))
})
