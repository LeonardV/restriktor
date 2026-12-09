# =============================================================================
# Tests: evSyn() input -- type of input, input checks, and how hypotheses,
# studies and weights are matched by name
# =============================================================================

est_rf <- c(a = 1, b = 0.5, c = 0.1)
V_rf   <- diag(0.1, 3)
dimnames(V_rf) <- list(names(est_rf), names(est_rf))
H2_rf  <- list(H1 = "a > b > c", H2 = "a < b < c")

final_gw <- function(r) {
  x <- r$Cumulative_GORICA_weights
  unname(x[nrow(x), ])
}

est_r2 <- c(a = 1, b = 0.5, c = 0.1)
V_r2   <- diag(0.1, 3)
dimnames(V_r2) <- list(names(est_r2), names(est_r2))

final_w2 <- function(r) {
  x <- r$Cumulative_GORICA_weights
  unname(x[nrow(x), ])
}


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


test_that("C2: named study_weights without study_names give a warning (linked by position)", {
  W <- list(c(.6, .3, .1), c(.2, .5, .3))
  expect_warning(r_w <- suppressMessages(evSyn(W, input_type = "icweights",
                                               study_weights = c(B = .9, A = .1))),
                 "names are ignored")
  r_p <- suppressMessages(evSyn(W, input_type = "icweights", study_weights = c(.9, .1)))
  expect_equal(final_gw(r_w), final_gw(r_p))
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


# --- 1. type of input -----------------------------------------------------------

test_that("1: input with a 1 in each study is treated as ratios, but not silently", {
  IC <- list(c(1, 3, 5), c(2, 1, 4))
  expect_message(r <- evSyn(IC), "treated as ratios of IC weights.*input_type = \"icvalues\"")
  expect_s3_class(r, "evSyn_ICratios")
  # with input_type, the intended reading is used (and no such message)
  expect_message(r_val <- evSyn(IC, input_type = "icvalues"), NA)
  w <- exp(-(IC[[1]] + IC[[2]]) / 2); w <- w / sum(w)
  expect_equal(final_w2(r_val), w)
  expect_false(isTRUE(all.equal(final_w2(r), w)))
  # ratios with a common reference hypothesis
  R <- list(c(1, 0.5, 0.2), c(1, 2, 0.4))
  expect_message(r_r <- evSyn(R), "treated as ratios of IC weights")
  expect_equal(final_w2(r_r), final_w2(evSyn(R, input_type = "icratios")))
  expect_message(evSyn(R, input_type = "icratios"), NA)
})


test_that("1: a 1 together with negative values cannot be ratios", {
  IC <- list(c(1, -3, 5), c(-2, 1, 4))
  expect_message(r <- evSyn(IC), "treated as IC values.*negative values")
  expect_s3_class(r, "evSyn_ICvalues")
  expect_equal(final_w2(r), final_w2(evSyn(IC, input_type = "icvalues")))
})


test_that("1: IC weights and IC values are recognized as before, without a message", {
  W <- list(c(.6, .3, .1), c(.2, .5, .3))
  expect_message(r_w <- evSyn(W), NA)
  expect_s3_class(r_w, "evSyn_ICweights")
  IC <- list(c(10, 12, 15), c(20, 21, 26))
  expect_message(r_v <- evSyn(IC), NA)
  expect_s3_class(r_v, "evSyn_ICvalues")
  expect_equal(.evSyn_detect_input_type(W)$type, "icweights")
  expect_equal(.evSyn_detect_input_type(IC)$type, "icvalues")
  # values that sum to about (but not exactly) 1: probably rounded weights
  expect_message(r_a <- evSyn(list(c(.333, .333, .333), c(.5, .3, .1999))), 
                 "sum to approximately.*rounded IC weights")
  expect_s3_class(r_a, "evSyn_ICvalues")
})


# --- 2. former argument name priorWeights ---------------------------------------

test_that("2: 'priorWeights' is used as 'priorICweights', with a warning", {
  W <- list(c(.6, .3, .1), c(.2, .5, .3)); pr <- c(.5, .3, .2)
  expect_warning(r_old <- evSyn(W, priorWeights = pr), "renamed to 'priorICweights'")
  r_new <- evSyn(W, priorICweights = pr)
  expect_equal(final_w2(r_old), final_w2(r_new))
  # and it does have an effect
  expect_false(isTRUE(all.equal(final_w2(r_old), final_w2(evSyn(W)))))
  expect_error(evSyn(W, priorWeights = pr, priorICweights = pr), "please use 'priorICweights' only")
  # other input types
  IC <- list(c(10, 12, 15), c(20, 21, 26))
  expect_warning(r_ic <- evSyn(IC, priorWeights = pr), "renamed")
  expect_equal(final_w2(r_ic), final_w2(evSyn(IC, priorICweights = pr)))
})


# --- 3. NA without input_type ---------------------------------------------------

test_that("3: NA in the input gives a clear error, also without input_type", {
  expect_error(evSyn(list(c(0.6, NA, 0.1), c(0.2, 0.5, 0.3))),
               "restriktor ERROR.*NA or NaN values \\(study 1\\)")
  expect_error(evSyn(list(c(1, 2), c(NaN, 2))), "study 2")
  expect_error(evSyn(list(c(-1, -2), c(-3, NA)), PT = list(c(1, 2), c(1, 2))), "study 2")
})


# --- 4. label with Heq ----------------------------------------------------------

test_that("4: with Heq, the ratio is labelled as the hypothesis versus its complement", {
  r <- evSyn(list(est_r2, est_r2), VCOV = list(V_r2, V_r2), hypotheses = list(Hp = "a > b > c"),
             Heq = TRUE)
  expect_equal(colnames(r$ratio_GORICA_weight_mu), "Hp vs. Complement")
  g <- goric(est_r2, VCOV = V_r2, hypotheses = list(Hp = "a > b > c"), Heq = TRUE)
  expect_equal(unname(r$ratio_GORICA_weight_mu[1, 1]), unname(g$ratio.gw[2, 3]))
  # without Heq: unchanged
  r0 <- evSyn(list(est_r2, est_r2), VCOV = list(V_r2, V_r2), hypotheses = list(Hp = "a > b > c"))
  expect_equal(colnames(r0$ratio_GORICA_weight_mu), "Hp vs. Complement")
})


# --- 8. clear errors ------------------------------------------------------------

test_that("8: invalid order_studies gives a restriktor error", {
  IC <- list(c(1.5, 3, 5), c(2, 1.5, 4))
  expect_error(evSyn(IC, input_type = "icvalues", order_studies = list(1, 2)),
               "restriktor ERROR: The argument 'order_studies'")
  expect_error(evSyn(IC, input_type = "icvalues", order_studies = TRUE), "'order_studies'")
  expect_error(evSyn(IC, input_type = "icvalues", order_studies = "up"), "'order_studies'")
  # valid values still work (also abbreviated, as before)
  expect_equal(evSyn(IC, input_type = "icvalues", order_studies = "desc")$order_studies,
               evSyn(IC, input_type = "icvalues", order_studies = "descending")$order_studies)
  expect_equal(evSyn(IC, input_type = "icvalues", order_studies = c(2, 1))$order_studies, c(2, 1))
})


test_that("8: type_ev = 'equal' with IC input falls back to 'added', with a message", {
  IC <- list(c(1.5, 3, 5), c(2, 1.5, 4))
  expect_message(r <- evSyn(IC, input_type = "icvalues", type_ev = "equal"),
                 "equal-evidence approach is not possible")
  expect_equal(final_w2(r), final_w2(evSyn(IC, input_type = "icvalues")))
  expect_equal(r$type_ev, "added")
  W <- list(c(.6, .3, .1), c(.2, .5, .3))
  expect_message(evSyn(W, input_type = "icweights", type_ev = "equal"), "not possible")
  expect_error(evSyn(IC, input_type = "icvalues", type_ev = "sum"), "restriktor ERROR.*'type_ev'")
  expect_equal(evSyn(IC, input_type = "icvalues", type_ev = "average")$type_ev, "average")
})


# --- evSyn(): checks on VCOV per study and on the goric objects ------------------

test_that("evSyn() reports the study with a non-square or non-matching VCOV", {
  est  <- list(c(a = .3, b = .1), c(a = .2, b = .1))
  vc   <- list(diag(2) * .01, matrix(.01, 2, 3))
  expect_error(evSyn(est, VCOV = vc, hypotheses = list(H1 = "a > b")),
               "study 2 is not a square matrix")
  vc2  <- list(diag(2) * .01, diag(3) * .01)
  expect_error(evSyn(est, VCOV = vc2, hypotheses = list(H1 = "a > b")),
               "study 2 is 3 x 3")
})


test_that("evSyn() with goric objects checks the number of hypotheses", {
  g1 <- goric(c(a = .3, b = .1), VCOV = diag(2) * .01, hypotheses = list(H1 = "a > b"))
  g2 <- goric(c(a = .3, b = .1, c = 0), VCOV = diag(3) * .01,
              hypotheses = list(H1 = "a > b", H2 = "a > c"))
  expect_error(evSyn(list(g1, g2)), "same number of hypotheses")
  g3 <- goric(c(a = .2, b = .1), VCOV = diag(2) * .01, hypotheses = list(Hx = "a > b"))
  expect_message(evSyn(list(g1, g3)), "names of the hypotheses")
})


# --- evSyn(): priorICweights_study ----------------------------------------------------

test_that("priorICweights_study: study-specific weights include the prior; final weights use it once", {
  set.seed(1)
  est <- lapply(1:4, function(i) c(b1 = rnorm(1, .3, .1), b2 = rnorm(1, .1, .1)))
  vc  <- lapply(1:4, function(i) diag(c(.01, .01)))
  H <- list(H1 = "b1 > b2", H2 = "b1 < b2")
  pr <- c(.6, .2, .2)
  r0 <- suppressMessages(evSyn(est, VCOV = vc, hypotheses = H, priorICweights = pr))
  r1 <- suppressMessages(evSyn(est, VCOV = vc, hypotheses = H, priorICweights = pr,
                               priorICweights_study = TRUE))
  expect_false(r0$priorICweights_study)
  expect_true(r1$priorICweights_study)
  # final (and cumulative) weights: the same
  expect_equal(r0$Cumulative_GORICA_weights, r1$Cumulative_GORICA_weights)
  # study-specific weights: with the prior
  chk <- sweep(r0$GORICA_weight_m, 2, pr, "*")
  expect_equal(unname(r1$GORICA_weight_m), unname(chk / rowSums(chk)))
  # other input types
  W <- lapply(asplit(r0$GORICA_weight_m, 1), c)
  a <- suppressMessages(evSyn(W, priorICweights = pr))
  b <- suppressMessages(evSyn(W, priorICweights = pr, priorICweights_study = TRUE))
  expect_equal(a$Cumulative_GORICA_weights["Final", ], b$Cumulative_GORICA_weights["Final", ])
  # print states the choice; plot and helpers work
  expect_true(any(grepl("priorICweights_study = TRUE", capture.output(print(r1)))))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot(r1), "ggplot")
  }
  expect_s3_class(leave1studyout(r1), "leave1studyout.evSyn")
  # cluster: the choice is kept
  rc <- suppressMessages(evSyn(est, VCOV = vc, hypotheses = H, priorICweights = pr,
                               priorICweights_study = TRUE, cluster = c(1, 1, 2, 3)))
  expect_true(rc$priorICweights_study)
  expect_error(evSyn(est, VCOV = vc, hypotheses = H, priorICweights_study = "yes"), "TRUE or FALSE")
})


test_that("evSyn() with goric objects uses the names of the hypotheses of the first object", {
  est <- list(c(b1 = .3, b2 = .1), c(b1 = .2, b2 = .15), c(b1 = .25, b2 = .05))
  gl <- lapply(est, function(e) goric(e, VCOV = diag(2) * .01,
                                      hypotheses = list(H1 = "b1 > b2", H2 = "b1 < b2")))
  g <- suppressMessages(evSyn(gl))
  expect_identical(colnames(g$GORICA_weight_m), c("H1", "H2", "unconstrained"))
  g2 <- suppressMessages(evSyn(gl, hypo_names = c("A", "B", "C")))
  expect_identical(colnames(g2$GORICA_weight_m), c("A", "B", "C"))
})


test_that("C8: the argument 'type' of evSyn() is not case sensitive", {
  est <- list(s1 = c(a = .1, b = .3), s2 = c(a = .2, b = .5))
  V <- lapply(1:2, function(i) { v <- diag(2) * .01; dimnames(v) <- list(c("a", "b"), c("a", "b")); v })
  r_up <- suppressMessages(evSyn(est, VCOV = V, hypotheses = list(H1 = "a < b"), type = "GORICA"))
  r_lo <- suppressMessages(evSyn(est, VCOV = V, hypotheses = list(H1 = "a < b"), type = "gorica"))
  expect_equal(r_up$Final_GORICA_weights, r_lo$Final_GORICA_weights)
  expect_equal(r_up$type, "gorica")
  LL <- list(c(H1 = -1, H2 = -2), c(H1 = -1.5, H2 = -1))
  PT <- list(c(H1 = 1, H2 = 2), c(H1 = 1, H2 = 2))
  r_ll <- suppressMessages(evSyn(LL, PT = PT, type = "GORICA"))
  expect_equal(r_ll$Final_GORICA_weights, 
               suppressMessages(evSyn(LL, PT = PT, type = "gorica"))$Final_GORICA_weights)
})
