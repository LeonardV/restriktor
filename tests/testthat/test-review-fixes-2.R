# =============================================================================
# Tests for eight remaining points (found by running the tests of the branch
# claude/lucid-bell-7cfntx against master):
#   1. evSyn(): type of input when 'input_type' is not specified
#   2. evSyn(): the former argument name 'priorWeights'
#   3. evSyn(): NA in the input without 'input_type'
#   4. evSyn() with estimates and Heq = TRUE: label of the ratio
#   5. summary(brief = FALSE) with Heq: label of the complement
#   6. print(): overlap note for a hypothesis name that contains 'unconstrained'
#   7. print()/summary(): infinite ratio of weights
#   8. clear errors for invalid order_studies, type_ev and iter arguments
# =============================================================================

est_r2 <- c(a = 1, b = 0.5, c = 0.1)
V_r2   <- diag(0.1, 3)
dimnames(V_r2) <- list(names(est_r2), names(est_r2))

final_w2 <- function(r) {
  x <- r$Cumulative_GORICA_weights
  unname(x[nrow(x), ])
}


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


# --- 5. complement label in summary(brief = FALSE) ------------------------------

test_that("5: summary(brief = FALSE) with Heq labels the complement as 'not H1'", {
  g <- goric(est_r2, VCOV = V_r2, hypotheses = list(H1 = "a > b > c"), Heq = TRUE)
  out <- suppressMessages(capture.output(summary(g, brief = FALSE)))
  expect_false(any(grepl("not Heq", out)))
  expect_true(any(grepl("not H1", out)))
  g0 <- goric(est_r2, VCOV = V_r2, hypotheses = list(H1 = "a > b > c"))
  out0 <- suppressMessages(capture.output(summary(g0, brief = FALSE)))
  expect_true(any(grepl("not H1", out0)))
})


# --- 6. overlap note ------------------------------------------------------------

test_that("6: the overlap note does not depend on the name of the hypothesis", {
  out_of <- function(nm) {
    h <- stats::setNames(list("a > b", "a > b; b > c"), c(nm, "H2"))
    g <- goric(est_r2, VCOV = V_r2, hypotheses = h, comparison = "none")
    suppressMessages(capture.output(print(g)))
  }
  n_u <- sum(grepl("overlap", out_of("unconstrained1")))
  n_h <- sum(grepl("overlap", out_of("H1")))
  expect_true(n_h > 0)
  expect_equal(n_u, n_h)
  # combinations with the unconstrained hypothesis itself are still left out
  g <- goric(est_r2, VCOV = V_r2, hypotheses = list(H1 = "a > b", H2 = "a < b"))
  out <- paste(suppressMessages(capture.output(print(g))), collapse = " ")
  expect_false(grepl("Hypotheses .H1. and .unconstrained. have equal", out))
})


# --- 7. infinite ratios ---------------------------------------------------------

test_that("7: an infinite ratio of weights is worded as 'infinitely more'", {
  g <- goric(est_r2, VCOV = V_r2, hypotheses = list(H1 = "a > b > c", H2 = "a < b < c"),
             comparison = "none", priorICweights = c(1, 0))
  out <- paste(suppressMessages(capture.output(print(g))), collapse = " ")
  expect_false(grepl("Inf times", out))
  expect_match(out, "H1. has infinitely more support than .H2")
  # three hypotheses: the bullets
  g3 <- goric(est_r2, VCOV = V_r2, comparison = "none", priorICweights = c(1, 0, 1),
              hypotheses = list(H1 = "a > b > c", H2 = "a < b < c", H3 = "a > c > b"))
  out3 <- paste(suppressMessages(capture.output(print(g3))), collapse = " ")
  expect_false(grepl("Inf times", out3))
  expect_match(out3, "is infinitely more supported than .H2")
  # versus the complement, and in summary()
  gc <- goric(est_r2, VCOV = V_r2, hypotheses = list(H1 = "a > b > c"), priorICweights = c(1, 0))
  outc <- paste(suppressMessages(capture.output(print(gc))), collapse = " ")
  expect_match(outc, "has infinitely more support than its complement")
  outs <- paste(suppressMessages(capture.output(summary(gc))), collapse = " ")
  expect_false(grepl("Inf times", outs))
  expect_equal(times_more_support("2.50"), "2.50 times more support")
  expect_equal(times_more_support("Inf"), "infinitely more support")
  expect_match(support_bullet("H1", "H2", "Inf"), "is infinitely more supported than")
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

test_that("8: invalid iter arguments of benchmark() give a restriktor error", {
  g <- goric(est_r2, VCOV = V_r2, hypotheses = list(H1 = "a > b > c"))
  expect_error(benchmark(g, iter_min = -5), "restriktor ERROR: The argument 'iter_min'")
  expect_error(benchmark(g, iter_step = 0), "'iter_step'")
  expect_error(benchmark(g, iter_max = 2.5), "'iter_max'")
  expect_error(benchmark(g, iter_min = 500, iter_max = 100), "'iter_max'.*smaller")
  expect_error(benchmark(g, iter_stability_tol = -1), "'iter_stability_tol'")
  expect_error(benchmark(g, iter_adequacy_band = c(0.6, 0.4)), "'iter_adequacy_band'")
  expect_error(benchmark(g, model_type = "means", iter_step = 0), "'iter_step'")
  expect_error(check_benchmark_iter_args(500, 100, 2000, 1, c(0.495, 0.505)), NA)
})


# --- weighted fits in benchmark(model_type = "means") ---------------------------

set.seed(42)
n_g_w <- c(20, 25, 30)
d_w <- data.frame(group = factor(rep(1:3, times = n_g_w)))
d_w$y <- c(0, 0.4, 0.8)[d_w$group] + rnorm(sum(n_g_w))
d_w$w <- runif(nrow(d_w), 0.2, 3)
d_w$w10 <- 10 * d_w$w
d_w$w1 <- 2.5
h_w <- list(H1 = "group1 < group2 < group3")
bm_w <- function(fit, ...) {
  g <- suppressMessages(goric(fit, hypotheses = h_w))
  b <- NULL
  utils::capture.output(b <- suppressMessages(benchmark(g, model_type = "means", iter = 5, seed = 1, ...)))
  b
}

test_that("weighted fit: the benchmark does not depend on the scale of the weights", {
  b1  <- bm_w(lm(y ~ -1 + group, d_w, weights = w), pop_es = c(0, .25))
  b10 <- bm_w(lm(y ~ -1 + group, d_w, weights = w10), pop_es = c(0, .25))
  expect_equal(b10$cohens_f_observed, b1$cohens_f_observed)
  expect_equal(b10$pop_group_means, b1$pop_group_means)
  expect_equal(b10$group_size, b1$group_size)
  expect_equal(b10$benchmarks, b1$benchmarks)
  expect_true(b1$weighted_fit)
})

test_that("weighted fit: equal weights give the results of the unweighted fit", {
  b0 <- bm_w(lm(y ~ -1 + group, d_w), pop_es = c(0, .25))
  b1 <- bm_w(lm(y ~ -1 + group, d_w, weights = w1), pop_es = c(0, .25))
  expect_equal(b1$cohens_f_observed, b0$cohens_f_observed)
  expect_equal(unname(b1$group_size), unname(b0$group_size))
  expect_equal(b1$pop_group_means, b0$pop_group_means)
  expect_false(b0$weighted_fit)
  expect_false(b1$weighted_fit)
})

test_that("weighted fit: effective group sizes and residual variance match VCOV", {
  fit <- lm(y ~ -1 + group, d_w, weights = w)
  g <- suppressMessages(goric(fit, hypotheses = h_w))
  s <- setup_means_benchmark(g)
  # effective group sizes: sums of the weights rescaled to a mean of 1; they add up to N
  w_n <- d_w$w / mean(d_w$w)
  expect_equal(unname(s$N), as.vector(tapply(w_n, d_w$group, sum)))
  expect_equal(sum(s$N), nrow(d_w))
  # the variance of a group mean in VCOV is sigma2 / (effective group size)
  expect_equal(unname(s$s2 / s$N), unname(diag(g$VCOV)), tolerance = 1e-8)
  # Cohen's f by hand
  m <- coef(fit); mu <- sum(s$N * m) / sum(s$N)
  f_hand <- sqrt(sum(s$N * (m - mu)^2) / sum(s$N * s$s2))
  b <- bm_w(fit)
  expect_equal(unname(b$cohens_f_observed), unname(f_hand))
  out <- capture.output(suppressMessages(print(b, color = FALSE)))
  expect_true(any(grepl("weighted fit.*effective group sizes", out)))
})

test_that("weighted fit: frequency weights give the effect size of the expanded data", {
  # every observation three or one time(s): weights 3 and 1 versus repeated rows
  set.seed(7)
  d_c <- data.frame(group = factor(rep(1:3, each = 12)))
  d_c$y <- c(0, 0.5, 1)[d_c$group] + rnorm(36)
  d_c$k <- rep(c(3, 1), 18)
  d_e <- d_c[rep(seq_len(36), d_c$k), ]
  b_c <- bm_w(lm(y ~ -1 + group, d_c, weights = k))
  b_e <- bm_w(lm(y ~ -1 + group, d_e))
  expect_equal(unname(b_c$cohens_f_observed), unname(b_e$cohens_f_observed))
  # observations with a weight of 0 do not count
  d_z <- rbind(d_c, data.frame(group = factor(1, levels = 1:3), y = 50, k = 0))
  b_z <- bm_w(lm(y ~ -1 + group, d_z, weights = k))
  expect_equal(unname(b_z$cohens_f_observed), unname(b_c$cohens_f_observed))
  expect_equal(unname(b_z$group_size), unname(b_c$group_size))
})

test_that("unweighted fit: unchanged", {
  fit <- lm(y ~ -1 + group, d_w)
  g <- suppressMessages(goric(fit, hypotheses = h_w))
  s <- setup_means_benchmark(g)
  expect_equal(unname(s$N), n_g_w)
  expect_equal(unname(s$s2), rep(sum(residuals(fit)^2) / nrow(d_w), 3))
  expect_false(s$weighted_fit)
})


# --- benchmark(): draws with a warning or an error ------------------------------

# lets goric() do something in every simulated draw (these calls carry a 'wt_bar_cache')
with_draw_hook <- function(hook, code) {
  tracer <- bquote({
    if (is.list(hypotheses) && is.list(hypotheses[[1]]) && !is.null(hypotheses[[1]]$wt_bar_cache)) {
      .(hook)
    }
  })
  suppressMessages(trace("goric.default", where = asNamespace("restriktor"), print = FALSE, tracer = tracer))
  on.exit(suppressMessages(untrace("goric.default", where = asNamespace("restriktor"))), add = TRUE)
  force(code)
}
bm_msgs <- function(g, ...) {
  msgs <- character(0); b <- NULL
  utils::capture.output(b <- withCallingHandlers(benchmark(g, ...), message = function(m) {
    msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
  }))
  list(b = b, msgs = msgs)
}

test_that("benchmark(): draws with a warning are kept, counted and reported", {
  g <- goric(est_r2, VCOV = V_r2, hypotheses = list(H1 = "a > b > c"))
  r0 <- bm_msgs(g, iter = 6, seed = 1)
  r1 <- with_draw_hook(quote(warning("synthetic warning")), bm_msgs(g, iter = 6, seed = 1))
  # the same draws and benchmarks as without the warning
  expect_equal(r1$b$combined_values$gw_combined, r0$b$combined_values$gw_combined, ignore_attr = TRUE)
  expect_equal(r1$b$benchmarks, r0$b$benchmarks)
  expect_equal(nrow(r1$b$combined_values$rgw_combined[[1]]), 6L)
  # counted and reported
  expect_equal(unname(r1$b$n_warned_draws), c(6L, 6L))
  expect_match(unname(r1$b$draw_warnings[1]), "synthetic warning")
  expect_true(any(grepl("gave a warning in 6 of the 6 draws.*These draws are kept", r1$msgs)))
  expect_false(any(grepl("Warning in iteration", r1$msgs)))
  out <- capture.output(suppressMessages(print(r1$b, color = FALSE)))
  expect_true(any(grepl("gave a warning \\(these draws are kept\\)", out)))
  expect_true(any(grepl("First warning: synthetic warning", out)))
  # nothing is reported without warnings
  expect_equal(unname(r0$b$n_warned_draws), c(0L, 0L))
  expect_null(r0$b$draw_warnings)
  out0 <- capture.output(suppressMessages(print(r0$b, color = FALSE)))
  expect_false(any(grepl("gave a warning", out0)))
  # model_type = "means"
  set.seed(5); d <- data.frame(group = factor(rep(1:3, each = 15))); d$y <- c(0, .5, 1)[d$group] + rnorm(45)
  gm <- suppressMessages(goric(lm(y ~ -1 + group, d), hypotheses = list(H1 = "group1 < group2 < group3")))
  rm1 <- with_draw_hook(quote(warning("synthetic warning")), bm_msgs(gm, model_type = "means", iter = 4, seed = 1))
  expect_equal(unname(rm1$b$n_warned_draws), c(4L, 4L))
})

test_that("benchmark(): a draw with an error is discarded; a clear error when all fail", {
  g <- goric(est_r2, VCOV = V_r2, hypotheses = list(H1 = "a > b > c"))
  err <- with_draw_hook(quote(stop("synthetic failure")),
                        tryCatch(bm_msgs(g, iter = 4, seed = 1), error = function(e) conditionMessage(e)))
  expect_type(err, "character")
  expect_match(err, "restriktor ERROR: None of the 4 benchmark draws gave a result")
  expect_match(err, "gave an error in every draw")
  expect_match(err, "synthetic failure")
  # without the hook: runs as usual
  expect_s3_class(bm_msgs(g, iter = 4, seed = 1)$b, "benchmark")
})


# --- references in the messages -------------------------------------------------

test_that("messages refer to the package vignettes and give web addresses in full", {
  g <- goric(est_r2, VCOV = V_r2, hypotheses = list(H1 = "a > b > c", H2 = "a < b < c"))
  out <- paste(capture.output(print(g), type = "output"), collapse = " ")
  out <- gsub("\\s+", " ", out)
  # the vignettes that come with the package (the files exist under these names)
  expect_match(out, 'vignette("Guidelines_GORIC_output", package = "restriktor")', fixed = TRUE)
  expect_match(out, 'vignette("Guidelines_GORIC-benchmarks", package = "restriktor")', fixed = TRUE)
  vig_dir <- testthat::test_path("..", "..", "vignettes")
  if (dir.exists(vig_dir)) {
    expect_true(file.exists(file.path(vig_dir, "Guidelines_GORIC_output.Rmd")))
    expect_true(file.exists(file.path(vig_dir, "Guidelines_GORIC-benchmarks.Rmd")))
  }
  # a web address is not directly followed by a punctuation mark (which a
  # console could make part of the link)
  urls <- regmatches(out, gregexpr("https?://[^ ]+", out))[[1]]
  expect_true(length(urls) > 0)
  expect_false(any(grepl("[.,;:)]$", urls)))
  expect_false(grepl("Guidelines output GORIC.html", out, fixed = TRUE))
  # the syntax error of restriktor()
  set.seed(1); d <- data.frame(y = rnorm(20), x1 = rnorm(20))
  err <- tryCatch(restriktor(lm(y ~ x1, d), constraints = "x1 >> 0"), error = function(e) conditionMessage(e))
  err <- gsub("\\s+", " ", err)
  expect_match(err, "https://restriktor.org/tutorial/syntax.html (syntax tutorial)", fixed = TRUE)
})


# --- 'sd' effect sizes together with defined parameters (:=) --------------------

test_that("'sd' can be combined with defined parameters and with group means", {
  fit <- lm(Anger ~ -1 + Group, data = AngerManagement)
  s <- sigma(fit)
  # a defined parameter (:=) counts as a parameter
  a <- suppressMessages(goric(fit, comparison = "none",
    hypotheses = list(H = "d := GroupBoth - GroupNo; d > 0.5*sd")))
  b <- suppressMessages(goric(fit, comparison = "none",
    hypotheses = list(H = "GroupBoth - GroupNo > 0.5*sd")))
  expect_equal(a$result$loglik, b$result$loglik)
  expect_equal(unname(a$rhs$H), 0.5 * s)
  # the group means that are added automatically (model with intercept and covariate)
  fit2 <- lm(Anger ~ Group + Age, data = AngerManagement)
  g <- suppressMessages(goric(fit2, comparison = "none",
    hypotheses = list(H = "mu_Both - mu_No > 0.5*sd")))
  expect_equal(unname(g$rhs$H), 0.5 * sigma(fit2))
  # a misuse of 'sd' still gives an error, also with a defined parameter
  expect_error(goric(fit, hypotheses = list(H = "sd > 2")), "does not contain any parameter")
  expect_error(goric(fit, hypotheses = list(H = "d := GroupBoth - GroupNo; d > sd*GroupPhysical")),
               "multiplies \\(or is divided by\\) a parameter")
})
