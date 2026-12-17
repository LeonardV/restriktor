# =============================================================================
# Tests: benchmark() -- arguments, populations, sample sizes, weighted fits,
# constraint matrices, failed draws, print and plot
# =============================================================================

est_rf <- c(a = 1, b = 0.5, c = 0.1)
V_rf   <- diag(0.1, 3)
dimnames(V_rf) <- list(names(est_rf), names(est_rf))
H2_rf  <- list(H1 = "a > b > c", H2 = "a < b < c")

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

# the 'Sample' values (first column) of the benchmark tables of the weights 
# and the ratios of weights (which rows are shown in the log-likelihood 
# tables depends on the draws)
sample_values <- function(b) {
  lapply(b$benchmarks[c("goric_weights", "ratio_goric_weights")], 
         function(fam) lapply(fam, function(m) m[, 1]))
}

est_r2 <- c(a = 1, b = 0.5, c = 0.1)
V_r2   <- diag(0.1, 3)
dimnames(V_r2) <- list(names(est_r2), names(est_r2))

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
  skip_on_cran()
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
  # a population without finite draws is left out of the plot, with a message
  expect_message(p <- suppressWarnings(plot(b2, output_type = "rgw")), 
                 "no finite draws.*Big")
  expect_error(suppressWarnings(print(p)), NA)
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


test_that("C6: a specified sample_nobs is used for the goricac penalties in benchmark()", {
  g30 <- suppressMessages(goric(fit_bm_rf, hypotheses = list(H1 = h_bm_rf), comparison = "complement",
                                type = "goricac", sample_nobs = 30))
  expect_message(utils::capture.output(
    b <- benchmark(g30, model_type = "asymp", iter = 5, seed = 1)),
    "specified value is used for the penalties")
  # the sample value equals the goric result with sample_nobs = 30
  expect_equal(b$error_prob_pref_hypo, 1 - max(g30$result$goricac.weights), tolerance = 1e-8)
  # the covariance matrix is still based on the fitted model (N = 75)
  expect_equal(unname(b$pop_VCOV), unname(g30$VCOV))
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
  skip_on_cran()   # takes about half a second or more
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
  # a single (total) sample size with one alternative sample size per 
  # parameter is an error (the ratio total / group size would increase the 
  # variances when the groups grow)
  g_c <- suppressMessages(goric(c(a = 1, b = 2, c = 3), VCOV = V3, hypotheses = list(H = "a < b < c"),
                                type = "goricac", sample_nobs = 75, nr_nuis_param = 1))
  expect_error(quiet_bm(g_c, model_type = "asymp", iter = 3, seed = 1,
                        alt_sample_size = c(40, 50, 60)), 
               "single number.*not meaningful")
  expect_error(rescale_VCOV_sample_size(V3, 75, c(40, 50, 60)), "not meaningful")
})


test_that("B13: benchmark() works for hypotheses specified as constraint matrices", {
  skip_on_cran()   # takes more than a second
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
  skip_on_cran()   # takes more than a second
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


test_that("weighted fit: the benchmark does not depend on the scale of the weights", {
  skip_on_cran()   # takes more than a second
  b1  <- bm_w(lm(y ~ -1 + group, d_w, weights = w), pop_es = c(0, .25))
  b10 <- bm_w(lm(y ~ -1 + group, d_w, weights = w10), pop_es = c(0, .25))
  expect_equal(b10$cohens_f_observed, b1$cohens_f_observed)
  expect_equal(b10$pop_group_means, b1$pop_group_means)
  expect_equal(b10$group_size, b1$group_size)
  expect_equal(b10$benchmarks, b1$benchmarks)
  expect_true(b1$weighted_fit)
})


test_that("weighted fit: equal weights give the results of the unweighted fit", {
  skip_on_cran()   # takes more than a second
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
  skip_on_cran()   # takes more than a second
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


test_that("benchmark(): draws with a warning are kept, counted and reported", {
  skip_on_cran()   # takes more than a second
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
  skip_on_cran()   # takes about half a second or more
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


# --- benchmark print: number of iterations -----------------------------------------

test_that("print of benchmark() shows the number of iterations", {
  set.seed(4)
  d <- data.frame(y = rnorm(60, rep(c(0, .3, .6), each = 20)), g = gl(3, 20))
  fit <- goric(lm(y ~ g - 1, data = d), hypotheses = list(H1 = "g1 < g2 < g3"))
  bm <- suppressMessages(benchmark(fit, model_type = "means", iter = 10))
  expect_output(print(bm), "Number of iterations \\(draws\\) per benchmark")
})


# --- benchmark: group_size is only for model_type = "means" ------------------------

test_that("benchmark(model_type = 'asymp') gives an error for group_size", {
  fit <- goric(c(a = .3, b = .1), VCOV = diag(2) * .01, hypotheses = list(H1 = "a > b"))
  expect_error(benchmark(fit, model_type = "asymp", group_size = 50, iter = 10),
               "only used for model_type")
})


# --- benchmark(): no warning on constants; no line breaks in the output ----------------

test_that("benchmark(): no warning for hypotheses with constants; notes printed without line breaks", {
  fit <- goric(c(b1 = .3, b2 = .1), VCOV = diag(2) * .01,
               hypotheses = list(H1 = "b1 - b2 > 0.1"), sample_nobs = 100)
  bm <- NULL
  expect_no_warning(bm <- suppressMessages(benchmark(fit, model_type = "asymp", iter = 10, seed = 1)))
  old <- options(restriktor.linewidth = 76)
  on.exit(options(old))
  msgs <- character(0)
  withCallingHandlers(capture.output(print(bm)),
                      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  note <- grep("hypothesis rate", msgs, value = TRUE)
  expect_length(note, 1)
  # the note is one line (after '---\n'), irrespective of restriktor.linewidth
  expect_length(strsplit(sub("^---\n", "", note), "\n")[[1]], 1)
})


# Default 'No inequalities' population in benchmark(): constants and ranges ---

test_that("ne_equalities keeps constants, uses the middle of a range, and drops dependent rows", {
  f <- restriktor:::ne_equalities
  r <- f(rbind(c(1, 0), c(-1, 0)), c(-0.2, -0.5))
  expect_equal(unname(r$R), rbind(c(1, 0)))
  expect_equal(r$rhs, 0.15)
  r <- f(rbind(c(1, -1)), 0.1)
  expect_equal(r$rhs, 0.1)
  r <- f(rbind(c(1, -1, 0), c(0, 1, -1), c(1, 0, -1)), c(0, 0, 0))
  expect_equal(nrow(r$R), 2)
  r <- f(rbind(c(2, 0), c(-1, 0)), c(0, -1))   # 0 <= b <= 1
  expect_equal(r$rhs / r$R[1, 1], 0.5)
})


test_that("benchmark: default population with a range restriction and a cut-off", {
  skip_on_cran()   # takes about half a second or more
  set.seed(1); n <- 100
  x1 <- rnorm(n); x2 <- rnorm(n); y <- .3 * x1 + .1 * x2 + rnorm(n)
  fit <- lm(y ~ x1 + x2)
  g <- goric(fit, hypotheses = list(H1 = "-0.2 < x1 < 0.5; x2 > 0"),
             comparison = "complement")
  b <- suppressMessages(benchmark(g, iter = 20, sample_size = n))
  expect_equal(unname(b$pop_est["No inequalities", "x1"]), 0.15)
  expect_equal(unname(b$pop_est["No inequalities", "x2"]), 0, tolerance = 1e-10)
  g2 <- goric(fit, hypotheses = list(H1 = "x1 - x2 > 0.1"), comparison = "complement")
  b2 <- suppressMessages(benchmark(g2, iter = 20, sample_size = n))
  pe <- b2$pop_est["No inequalities", ]
  expect_equal(unname(pe["x1"] - pe["x2"]), 0.1)
})


# --- isolation: the draw hook (trace) of the tests above -----------------------------

test_that("with_draw_hook() leaves no traced function behind", {
  # with_draw_hook() uses trace() on goric.default and removes the tracer on
  # exit; neither the function in the namespace nor the registered S3 method
  # may still be a traced function after the tests that use it
  expect_false(inherits(get("goric.default", envir = asNamespace("restriktor")), "functionWithTrace"))
  s3_table <- get(".__S3MethodsTable__.", envir = asNamespace("restriktor"))
  expect_false(inherits(get("goric.default", envir = s3_table), "functionWithTrace"))
})
