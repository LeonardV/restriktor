# Regression tests for the audit findings of batch A (evidence synthesis):
# A-1 to A-16 (see the audit report of December 2026), and tests for evSyn S3 
# methods that had no tests (T-3).

est_A <- list(c(b1 = 0.32, b2 = 0.12, b3 = 0.01),
              c(b1 = 0.25, b2 = 0.15, b3 = 0.04),
              c(b1 = 0.08, b2 = 0.19, b3 = -0.02),
              c(b1 = 0.30, b2 = 0.10, b3 = 0.20))
vc_A <- list(diag(c(0.010, 0.012, 0.011)), diag(c(0.020, 0.012, 0.011)),
             diag(c(0.005, 0.006, 0.004)), diag(0.03, 3))
H_A <- list(H1 = "b1 > b2 > b3", H2 = "b1 > b2 = b3")
fit_A <- function(...) suppressMessages(evSyn(est_A, VCOV = vc_A, hypotheses = H_A, ...))
final_w <- function(r) unname(r$Cumulative_GORICA_weights["Final", ])
berkey_like <- data.frame(trial = rep(1:3, each = 2), outcome = rep(c("AL", "PD"), 3),
                          yi = c(.3, .5, .2, .6, .4, .3),
                          v1i = c(.01, .002, .02, .003, .01, .001),
                          v2i = c(.002, .02, .003, .03, .001, .02),
                          ni = rep(c(40, 50, 60), each = 2))

# --- A-1 ----------------------------------------------------------------------
test_that("A-1: named LL and unnamed PT (or vice versa) stay together per study", {
  LL   <- list(c(a = -10, b = -12), c(b = -13, a = -9))   # study 2 in another order
  PT_n <- list(c(a = 1, b = 2), c(b = 2, a = 1))          # the same order as LL, named
  PT_u <- lapply(PT_n, unname)                            # by position, as given
  ref <- suppressMessages(evSyn(LL, PT = PT_n))
  expect_message(res <- evSyn(LL, PT = PT_u), "re-ordered in the same way")
  expect_equal(final_w(res), final_w(ref), tolerance = 1e-12)
  expect_equal(unname(res$PT_m), unname(ref$PT_m))
  expect_equal(unname(res$LL_m), unname(ref$LL_m))
  # the reference values, by hand: IC = -2 LL + 2 PT, summed over the studies
  ic <- c(-2 * (-10 - 9) + 2 * (1 + 1), -2 * (-12 - 13) + 2 * (2 + 2))
  expect_equal(final_w(ref), exp(-ic / 2) / sum(exp(-ic / 2)), tolerance = 1e-12)
  # vice versa: unnamed LL, named PT
  expect_message(res2 <- evSyn(lapply(LL, unname), PT = PT_n), "re-ordered in the same way")
  expect_equal(final_w(res2), final_w(ref), tolerance = 1e-12)
  # same order in every study: nothing is re-ordered, no message
  expect_no_message(evSyn(list(c(a = -10, b = -12), c(a = -9, b = -13)),
                          PT = list(c(1, 2), c(1, 2))))
  # names in some of the studies only: ambiguous, so an error
  expect_error(evSyn(LL, PT = list(c(a = 1, b = 2), c(2, 1))), "cannot be determined")
  # both named, with other names: error
  expect_error(evSyn(LL, PT = list(c(x = 1, y = 2), c(x = 2, y = 1))), "names in 'PT' differ")
})

# --- A-2 ----------------------------------------------------------------------
test_that("A-2: evSyn_PI() uses the hypothesis of each study for the signed distance", {
  # study 2 has the reversed hypothesis (same parameter names)
  Hs <- list(list(H1 = "b1 > b2 > b3"), list(H1 = "b3 > b2 > b1"),
             list(H1 = "b1 > b2 > b3"), list(H1 = "b1 > b2 > b3"))
  r <- suppressMessages(evSyn(est_A, VCOV = vc_A, hypotheses = Hs))
  p <- suppressMessages(evSyn_PI(r, B = 40, seed = 1))
  # estimates inside H1: study 1 only (study 2 lies inside b1 > b2 > b3, but 
  # its hypothesis is b3 > b2 > b1; studies 3 and 4 lie outside)
  inside <- unname(r$LL_m[, 1] > r$LL_m[, 2])
  expect_equal(inside, c(TRUE, FALSE, FALSE, FALSE))
  expect_equal(p$heterogeneity_sd$n_inside, 1)
  expect_equal(p$heterogeneity_sd$n_outside, 3)
  # study-specific parameter names: same theory, so the same result as with 
  # the same names (before: an error that was swallowed, giving NULL)
  est2 <- est_A; names(est2[[2]]) <- c("g1", "g2", "g3")
  Hs2 <- list(list(H1 = "b1 > b2 > b3"), list(H1 = "g1 > g2 > g3"),
              list(H1 = "b1 > b2 > b3"), list(H1 = "b1 > b2 > b3"))
  r2 <- suppressMessages(evSyn(est2, VCOV = vc_A, hypotheses = Hs2))
  p2 <- suppressMessages(evSyn_PI(r2, B = 40, seed = 1))
  r0 <- suppressMessages(evSyn(est_A, VCOV = vc_A, hypotheses = list(H1 = "b1 > b2 > b3")))
  p0 <- suppressMessages(evSyn_PI(r0, B = 40, seed = 1))
  expect_false(is.null(p2$heterogeneity_sd))
  expect_equal(p2$heterogeneity_sd, p0$heterogeneity_sd, tolerance = 1e-8)
  expect_equal(p0$heterogeneity_sd$n_inside + p0$heterogeneity_sd$n_outside, 4)
})

test_that("A-2: a ceiling is only possible when the hypothesis has an equality in every study", {
  mk <- function(h) suppressMessages(goric(est_A[[1]], VCOV = vc_A[[1]], hypotheses = list(H1 = h),
                                           comparison = "complement"))
  obj_eq   <- list(goric_studies = list(mk("b1 > b2 = b3"), mk("b1 > b2 = b3")))
  obj_mix  <- list(goric_studies = list(mk("b1 > b2 = b3"), mk("b1 > b2 > b3")))
  obj_ineq <- list(goric_studies = list(mk("b1 > b2 > b3"), mk("b1 > b2 > b3")))
  mods <- c("H1", "complement")
  expect_true(restriktor:::.evSyn_PI_can_be_bounded(obj_eq, "H1", "complement", mods))
  expect_false(restriktor:::.evSyn_PI_can_be_bounded(obj_mix, "H1", "complement", mods))
  expect_false(restriktor:::.evSyn_PI_can_be_bounded(obj_ineq, "H1", "complement", mods))
})

# --- A-3 ----------------------------------------------------------------------
test_that("A-3: degenerate input gives an error instead of NaN results", {
  # IC weights of 0 for every hypothesis (in one study or another)
  expect_error(evSyn(list(c(1, 0), c(0, 1))), "IC weight of 0 in at least one study")
  # a weight of 0 for one hypothesis is fine
  r <- evSyn(list(c(1, 0), c(.5, .5)))
  expect_equal(final_w(r), c(1, 0))
  # negative or infinite ratios of IC weights
  expect_error(evSyn(list(c(1, -2), c(1, 3)), input_type = "icratios"), "cannot be negative")
  expect_error(evSyn(list(c(1, Inf), c(1, 3)), input_type = "icratios"), "infinite")
  expect_error(suppressMessages(evSyn(list(c(1, 0), c(0, 1)), input_type = "icratios")),
               "ratio of IC weights of 0 in at least one study")
  # a reference hypothesis with a ratio of 0 in another study: another reference is used
  r <- suppressMessages(evSyn(list(c(1, 2), c(0, 1)), input_type = "icratios"))
  expect_false(anyNA(r$Cumulative_GORICA_weights))
  expect_equal(final_w(r), c(0, 1))
  # log-likelihood values: -Inf is possible (weight 0), +Inf is not
  r <- evSyn(list(c(-1, -Inf), c(-1.5, -2.5)), PT = list(c(1, 2), c(1, 2)))
  expect_equal(final_w(r), c(1, 0))
  expect_error(evSyn(list(c(Inf, Inf), c(-1.5, -2.5)), PT = list(c(1, 2), c(1, 2))), "not valid")
  expect_error(evSyn(list(c(-1, -Inf), c(-Inf, -2.5)), PT = list(c(1, 2), c(1, 2))),
               "cannot be determined")
  # IC values
  expect_error(evSyn(list(c(1, -Inf), c(3, 2.5)), input_type = "icvalues"), "not valid")
  expect_equal(final_w(evSyn(list(c(1, Inf), c(3, 2.5)), input_type = "icvalues")), c(1, 0))
})

# --- A-6 ----------------------------------------------------------------------
test_that("A-6: duplicated study names give a clear error", {
  expect_error(fit_A(study_names = c("A", "A", "B", "C")), "must be unique")
  expect_error(evSyn(list(c(10, 12), c(11, 15)), study_names = c("s", "s")), "must be unique")
  expect_error(evSyn(list(c(.4, .6), c(.3, .7)), study_names = c("s", "s")), "must be unique")
  expect_error(evSyn(list(c(1, 2), c(1, 3)), input_type = "icratios", study_names = c("s", "s")),
               "must be unique")
  expect_error(evSyn(list(c(-1, -2), c(-1, -3)), PT = list(c(1, 2), c(1, 2)), study_names = c("s", "s")),
               "must be unique")
  expect_error(fit_A(study_names = c("A", NA, "B", "C")), "missing")
  expect_error(fit_A(study_names = c("A", "B")), "should consist of 4 names")
  skip_if_not_installed("ggplot2")
  r <- fit_A()
  expect_error(plot(r, xlab = c("a", "a", "b", "c")), "must be unique")
  r_res <- fit_A(study_names = c("A", "B", "C", "Aggregated (pooled)"))
  expect_error(evSyn_forest(r_res, method_study = "delta", method_aggregated = "delta"),
               "cannot be used as the name")
})

# --- A-7 ----------------------------------------------------------------------
test_that("A-7: invalid arguments give restriktor errors", {
  expect_error(evSyn(list()), "restriktor ERROR: The argument 'object' is empty")
  expect_error(evSyn(), "'object' is missing")
  expect_error(evSyn(est_A, input_type = c("est_vcov", "ll_pt"), VCOV = vc_A, hypotheses = H_A),
               "'input_type' should be a single character string")
  expect_error(evSyn(est_A, input_type = 1, VCOV = vc_A, hypotheses = H_A),
               "'input_type' should be a single character string")
  expect_error(evSyn(est_A, input_type = "foo", VCOV = vc_A, hypotheses = H_A), "Unknown input_type")
  expect_error(evSyn(est_A, VCOV = vc_A, hypotheses = H_A, type = c("gorica", "goricac")),
               "'type' should be a single character string")
  # input_type without the required arguments
  expect_error(evSyn(list(c(-1, -2), c(-1.5, -2.5)), input_type = "ll_pt"), "'PT' is required")
  expect_error(evSyn(est_A, input_type = "est_vcov", hypotheses = H_A), "'VCOV' must be a list")
  expect_error(evSyn(est_A[1], VCOV = vc_A[[1]], hypotheses = H_A), "'VCOV' must be a list")
  expect_error(evSyn(est_A, VCOV = vc_A), "'hypotheses' is missing or empty")
  # a list that is not numeric throughout
  expect_error(evSyn(list(c(.5, .5), "a")), "must be a list of numeric vectors")
  # goric objects: 'type' is that of the objects
  r <- fit_A()
  g <- suppressMessages(evSyn(r$goric_studies, type = "gorica"))
  expect_equal(final_w(g), final_w(r), tolerance = 1e-10)
  expect_error(evSyn(r$goric_studies, type = "goric"), "differs from the type of the goric objects")
})

# --- A-8 ----------------------------------------------------------------------
test_that("A-8: escalc-type data: one clear error, and the default vi_cols works", {
  HH <- list(H1 = "AL > 0.25; PD > 0.25")
  # no column that identifies the studies: one error (not one per possible name)
  e <- tryCatch(suppressMessages(evSyn(data.frame(yi = c(.1, .2), vi = c(.01, .02)),
                                       hypotheses = list(H1 = "theta > 0"))),
                error = function(e) e)
  expect_s3_class(e, "error")
  expect_length(conditionMessage(e), 1L)
  expect_equal(lengths(regmatches(conditionMessage(e), gregexpr("restriktor ERROR", conditionMessage(e)))), 1L)
  e2 <- tryCatch(suppressMessages(evSyn(data.frame(study = 1:2, yi = c(.1, .2), v = c(.01, .02)),
                                        hypotheses = list(H1 = "theta > 0"), vi_cols = c("a", "b"))),
                 error = function(e) e)
  expect_equal(lengths(regmatches(conditionMessage(e2), gregexpr("restriktor ERROR", conditionMessage(e2)))), 1L)
  expect_match(conditionMessage(e2), "'a', 'b'")
  # multiple outcomes: the default vi_cols uses v1i, v2i (as documented)
  r_def <- suppressMessages(evSyn(berkey_like, hypotheses = HH))
  r_exp <- suppressMessages(evSyn(berkey_like, hypotheses = HH, vi_cols = c("v1i", "v2i")))
  expect_equal(final_w(r_def), final_w(r_exp), tolerance = 1e-12)
  expect_equal(unname(r_def$goric_studies[[1]]$VCOV), matrix(c(.01, .002, .002, .02), 2))
  # missing study identifier
  expect_error(suppressMessages(evSyn(data.frame(study = c(1, NA, 3), yi = c(.1, .2, .3), vi = c(.01, .02, .01)),
                                      hypotheses = list(H1 = "theta > 0"))),
               "contains missing values")
  # rows of a study not in the order of the (co)variance columns
  expect_error(suppressMessages(evSyn(berkey_like[c(2, 1, 3:6), ], hypotheses = HH)),
               "same order as the \\(co\\)variance columns")
  # rows of the studies interleaved (but in the right order within a study): fine
  r_int <- suppressMessages(evSyn(berkey_like[c(1, 3, 5, 2, 4, 6), ], hypotheses = HH))
  expect_equal(final_w(r_int), final_w(r_def), tolerance = 1e-12)
  # yi_col must be one column; several rows per study need an outcome column
  dd <- data.frame(study = 1:3, yi = c(.1, .2, .3), vi = c(.01, .02, .01))
  expect_error(suppressMessages(evSyn(dd, hypotheses = list(H1 = "theta > 0"), yi_col = c("yi", "zz"))),
               "'yi_col' should be a single character string")
  expect_error(suppressMessages(evSyn(data.frame(study = c(1, 1, 2), yi = c(.1, .2, .3), vi = c(.01, .02, .01)),
                                      hypotheses = list(H1 = "theta > 0"))),
               "no column that identifies the outcomes")
  # one outcome per study, default columns: unchanged
  r1 <- suppressMessages(evSyn(dd, hypotheses = list(H1 = "theta > 0")))
  expect_s3_class(r1, "evSyn_escalc")
  expect_equal(unname(r1$LL_m[, 1]), dnorm(0, 0, sqrt(dd$vi), log = TRUE), tolerance = 1e-8)
})

# --- A-9, A-10 ----------------------------------------------------------------
test_that("A-9: print methods return their argument invisibly, without an empty message", {
  r <- fit_A(penalty_factor = 3)
  out <- capture.output(v <- withVisible(suppressMessages(print(r))))
  expect_false(v$visible)
  expect_identical(v$value, r)
  s <- summary(r)
  out <- capture.output(v <- withVisible(suppressMessages(print(s))))
  expect_false(v$visible)
  expect_identical(v$value, s)
  # the note on the penalty factor: in both print methods
  expect_message(capture.output(print(r)), "penalty factor of 3")
  expect_message(capture.output(print(s)), "penalty factor of 3")
  # default penalty factor: no message at all (before: an empty one)
  r2 <- fit_A()
  expect_no_message(capture.output(print(r2)))
  expect_no_message(capture.output(print(summary(r2))))
})

test_that("A-10: the header of the print output states the type of the goric objects", {
  set.seed(123)
  gl <- lapply(1:2, function(s) {
    d <- data.frame(g = gl(3, 20), y = rnorm(60, mean = rep(c(0, 0.3, 0.6), each = 20)))
    suppressMessages(goric(lm(y ~ g - 1, data = d), hypotheses = list(H1 = "g1 < g2 < g3")))
  })
  r <- suppressMessages(evSyn(gl))
  expect_equal(r$type, "goric")
  out <- paste(capture.output(suppressMessages(print(r))), collapse = " ")
  expect_match(out, "Input type 'goric' detected")
  expect_no_match(out, "Input type 'gorica' detected")
  # gorica objects: as before
  g <- suppressMessages(evSyn(fit_A()$goric_studies))
  expect_match(paste(capture.output(suppressMessages(print(g))), collapse = " "),
               "Input type 'gorica' detected")
})

# --- A-11 ---------------------------------------------------------------------
test_that("A-11: cluster / MI: nothing is ignored silently", {
  # numeric order_studies with a two-level synthesis
  expect_message(r <- evSyn(est_A, VCOV = vc_A, hypotheses = H_A, cluster = c("a", "a", "b", "c"),
                            order_studies = c(4, 3, 2, 1)),
                 "numeric 'order_studies' regards the 4 studies")
  expect_equal(r$study_names, c("a", "b", "c"))
  # CI = TRUE with clusters and log-likelihood values as input: a message
  LL <- list(c(-1, -2), c(-1.5, -2.5), c(-1, -3)); PT <- list(c(1, 2), c(1, 2), c(1, 2))
  expect_message(r <- evSyn(LL, PT = PT, cluster = c(1, 1, 2), CI = TRUE),
                 "Confidence intervals \\(CI = TRUE\\) are only available")
  expect_null(r$CI)
  # robust variance estimation needs at least two clusters
  expect_error(suppressMessages(evSyn(est_A, VCOV = vc_A, hypotheses = H_A, cluster = rep(1, 4),
                                      dependence = "rve")),
               "requires at least two clusters")
  # MI = TRUE: type_ev can be abbreviated (as without MI)
  r <- suppressMessages(evSyn(est_A, VCOV = vc_A, hypotheses = H_A, type_ev = "aver", MI = TRUE))
  expect_equal(r$type_ev, "average")
  expect_true(r$MI)
  expect_error(evSyn(est_A, VCOV = vc_A, hypotheses = H_A, type_ev = "added", MI = TRUE),
               "requires type_ev = 'average'")
})

# --- A-12 ---------------------------------------------------------------------
test_that("A-12: level, B, nsim, probs, and output_type are checked", {
  r <- fit_A()
  expect_error(evSyn_CI(r, level = NA_real_), "'level' should be a single number")
  expect_error(evSyn_CI(r, B = 0), "'B' .* whole number of at least 2")
  expect_error(evSyn_CI(r, B = 1), "'B' .* whole number of at least 2")
  expect_error(evSyn_CI(r, method = "mc", nsim = -5), "'nsim' .* whole number of at least 2")
  expect_error(evSyn_PI(r, level = NA_real_), "'level' should be a single number")
  expect_error(evSyn_PI(r, B = c(10, 20)), "'B' .* whole number of at least 2")
  expect_error(evSyn_variability(r, probs = numeric(0)), "at least one probability")
  expect_equal(dim(evSyn_variability(r, probs = .5)$weights_percentiles), c(3L, 1L))
  skip_if_not_installed("ggplot2")
  expect_error(plot(r, output_type = c("gorica_weights", "ll_weights")), "output_type must be")
  expect_error(evSyn_forest(r, level = NA), "'level' should be a single number")
  expect_error(evSyn_forest(r, B = 1), "'B' .* whole number of at least 2")
})

# --- A-14 ---------------------------------------------------------------------
test_that("A-14: evSyn_CI(), evSyn_PI(), and evSyn_forest() do not change the RNG state", {
  r <- fit_A()
  set.seed(42); u_ref <- runif(1)
  set.seed(42); ci <- evSyn_CI(r, B = 20, seed = 1); expect_equal(runif(1), u_ref)
  set.seed(42); ci2 <- evSyn_CI(r, B = 20); expect_equal(runif(1), u_ref)
  set.seed(42); ci3 <- evSyn_CI(r, method = "mc", nsim = 50); expect_equal(runif(1), u_ref)
  set.seed(42); pi <- suppressMessages(evSyn_PI(r, B = 20, seed = 1)); expect_equal(runif(1), u_ref)
  # the seed still makes the results reproducible (and they differ between seeds)
  expect_equal(evSyn_CI(r, B = 20, seed = 1)$weights, ci$weights)
  expect_false(isTRUE(all.equal(evSyn_CI(r, B = 20, seed = 2)$weights$lower, ci$weights$lower)))
  skip_if_not_installed("ggplot2")
  set.seed(42); p <- evSyn_forest(r, B = 20, method_study = "delta", seed = 1)
  expect_equal(runif(1), u_ref)
})

# --- A-15 ---------------------------------------------------------------------
test_that("A-15: the conclusion handles ties and missing rates", {
  r <- evSyn(list(c(.5, .5), c(.5, .5)))
  v <- evSyn_variability(r)
  txt <- paste(v$conclusion, collapse = " ")
  expect_match(txt, "have the same \\(highest\\) final GORICA weight")
  expect_match(txt, "have the same support")
  expect_no_match(txt, "1.00 times more support")
  # tie with the failsafe hypothesis: the hypothesis is not 'not weak'
  r2 <- evSyn(list(c(.5, .5), c(.5, .5)), hypo_names = c("H1", "unconstrained"))
  txt2 <- paste(evSyn_variability(r2)$conclusion, collapse = " ")
  expect_match(txt2, "not better than the failsafe hypothesis")
  expect_no_match(txt2, "it is not considered weak")
  # no tie: as before
  txt3 <- paste(evSyn_variability(fit_A())$conclusion, collapse = " ")
  expect_no_match(txt3, "same \\(highest\\)")
  # missing ER for the comparison with the failsafe hypothesis: no error
  vv <- list(best = "H1", ratios_rates = matrix(NA_real_, 1, 3, dimnames = list("H1 vs. Unconstrained",
                                                 c("Geom. mean", "ER", "SR"))),
             preference_rate = 1, weighted = FALSE)
  expect_no_error(con <- restriktor:::.evSyn_variability_conclusion(vv, c(H1 = .7, Unconstrained = .3), S = 2))
  expect_match(paste(con, collapse = " "), "could not be determined")
})

# --- A-16 ---------------------------------------------------------------------
test_that("A-16: the aggregated weights equal the values computed by hand (all approaches)", {
  skip_on_cran()
  sw <- c(1, 3, 0.5, 2); pr <- c(.5, .3, .2)
  for (te in c("added", "equal", "average")) {
    a <- fit_A(type_ev = te, study_weights = sw, priorICweights = pr)
    LL <- a$LL_m; PT <- a$PT_m; w <- 4 * sw / sum(sw)
    ic <- switch(te,
                 added   = -2 * colSums(LL * w) + 2 * colSums(PT * w),
                 equal   = -2 * colSums(LL * w) + 2 * colSums(PT * w) / 4,
                 average = (-2 * colSums(LL * w) + 2 * colSums(PT * w)) / 4)
    g <- pr * exp(-.5 * (ic - min(ic)))
    expect_equal(final_w(a), unname(g / sum(g)), tolerance = 1e-10, info = te)
    # the order of the studies does not change the final result
    for (os in list(c(3, 1, 4, 2), "descending", "ascending")) {
      b <- fit_A(type_ev = te, study_weights = sw, priorICweights = pr, order_studies = os)
      expect_equal(final_w(b), final_w(a), tolerance = 1e-10)
      expect_equal(b$study_names, as.character(b$order_studies))
      expect_equal(unname(b$LL_m), unname(a$LL_m[b$order_studies, ]), tolerance = 1e-12)
    }
    # log-likelihood and penalty values as input: the same results
    l <- suppressMessages(evSyn(lapply(1:4, function(i) unname(LL[i, ])), PT = lapply(1:4, function(i) unname(PT[i, ])),
                                type_ev = te, study_weights = sw, priorICweights = pr))
    expect_equal(unname(l$Cumulative_GORICA_weights), unname(a$Cumulative_GORICA_weights), tolerance = 1e-10)
    expect_equal(unname(l$Cumulative_GORICA), unname(a$Cumulative_GORICA), tolerance = 1e-10)
  }
  # cumulative weights after s studies = final weights of the first s studies
  a <- fit_A(study_weights = sw)
  a2 <- suppressMessages(evSyn(est_A[1:2], VCOV = vc_A[1:2], hypotheses = H_A, study_weights = sw[1:2]))
  expect_equal(unname(a$Cumulative_GORICA_weights[2, ]), final_w(a2), tolerance = 1e-10)
})

test_that("A-16: plot() with more than 8 hypotheses gives no palette warning", {
  skip_if_not_installed("ggplot2")
  r <- evSyn(lapply(1:3, function(i) 10 + (1:9) * i / 3))
  expect_no_warning(p <- plot(r))
  expect_no_warning(ggplot2::ggplot_build(p))
  expect_s3_class(plot(fit_A()), "ggplot")
})

# --- T-3: S3 methods without tests ---------------------------------------------
test_that("T-3: leave1studyout() agrees with the evidence synthesis without that study", {
  sw <- c(1, 3, 0.5, 2); pr <- c(.5, .3, .2)
  for (te in c("added", "equal", "average")) {
    a <- fit_A(type_ev = te, study_weights = sw, priorICweights = pr)
    l <- leave1studyout(a)
    expect_s3_class(l, "leave1studyout.evSyn")
    red <- suppressMessages(evSyn(est_A[-2], VCOV = vc_A[-2], hypotheses = H_A, type_ev = te,
                                  study_weights = sw[-2], priorICweights = pr))
    expect_equal(unname(l$OverallGoricaWeights[2, ]), final_w(red), tolerance = 1e-10, info = te)
    expect_equal(unname(l$OverallGorica[2, ]), unname(red$Cumulative_GORICA["Final", ]), tolerance = 1e-10)
    expect_equal(unname(l$OverallPrefHypo[2, 1]), colnames(a$LL_m)[which.max(final_w(red))])
  }
  expect_equal(rownames(l$OverallGoricaWeights)[1], "Leave Analysis 1 out:")
  l2 <- leave1studyout(fit_A(study_names = c("A", "B", "C", "D")))
  expect_equal(rownames(l2$OverallGoricaWeights)[2], "Leave study nr. 2 called 'B' out:")
  out <- capture.output(v <- withVisible(print(l2)))
  expect_false(v$visible)
  expect_true(any(grepl("leave-one-study-out", out)))
  # combined sample size of the remaining studies
  r_n <- suppressMessages(evSyn(berkey_like, hypotheses = list(H1 = "AL > 0.25; PD > 0.25"),
                                type = "goricac", study_nr_nuis_param = 1))
  expect_equal(unname(leave1studyout(r_n)$N_tot[, 1]), c(110, 100, 90))
  expect_error(leave1studyout(1), "takes an 'evSyn' object")
  expect_error(leave1studyout(suppressMessages(evSyn(est_A[1], VCOV = vc_A[1], hypotheses = H_A))),
               "at least two studies")
})

test_that("T-3: print methods of evSyn_CI, evSyn_PI, and evSyn_variability", {
  r <- fit_A()
  ci <- evSyn_CI(r, method = "delta")
  out <- capture.output(v <- withVisible(print(ci)))
  expect_false(v$visible)
  expect_true(any(grepl("H1", out)))
  # delta method: CI of the log ratio is symmetric around the log of the ratio
  rw <- ci$ratio_weights
  expect_equal(log(rw$upper) - log(rw$ratio), log(rw$ratio) - log(rw$lower), tolerance = 1e-8)
  expect_equal(rw$ratio[rw$model == "H1" & rw$vs == "H2"], final_w(r)[1] / final_w(r)[2], tolerance = 1e-10)
  pi <- suppressMessages(evSyn_PI(r, B = 30, seed = 1))
  out <- capture.output(v <- withVisible(suppressMessages(print(pi))))
  expect_false(v$visible)
  expect_true(any(grepl("prediction interval", out)))
  expect_true(all(pi$PI$lower <= pi$PI$ratio_typical & pi$PI$ratio_typical <= pi$PI$upper))
  vv <- evSyn_variability(r)
  out <- capture.output(v <- withVisible(print(vv)))
  expect_false(v$visible)
  expect_s3_class(v$value, "evSyn_variability")
  # preference rate: proportion of studies in which the best hypothesis has the highest weight
  best <- which.max(final_w(r))
  expect_equal(vv$preference_rate, mean(apply(r$GORICA_weight_m, 1, which.max) == best))
})
