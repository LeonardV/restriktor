# Regression tests for the audit findings of batch C (benchmarks and time
# series): C-1 ... C-17, G-1, G-10.

quiet_C <- function(expr) {
  out <- NULL
  invisible(utils::capture.output(out <- suppressWarnings(suppressMessages(expr))))
  out
}

set.seed(1)
d_C <- data.frame(y = c(rnorm(10, 0), rnorm(10, .5), rnorm(10, 1)),
                  g = factor(rep(1:3, each = 10)))
fit_C <- lm(y ~ -1 + g, data = d_C)
g1_C <- suppressMessages(goric(fit_C, hypotheses = list(H1 = "g1 < g2 < g3"),
                               comparison = "complement", type = "gorica"))
g3_C <- suppressMessages(goric(fit_C, hypotheses = list(H1 = "g1 < g2 < g3",
                                                        H2 = "g1 > g2 > g3",
                                                        H3 = "g2 > g1 > g3"),
                               comparison = "none", type = "gorica"))
b1_C <- quiet_C(benchmark(g1_C, iter = 20, seed = 1))

# time series (AR(1) with measurement error)
set.seed(123)
y_C <- 5 + as.numeric(arima.sim(model = list(ar = 0.6), n = 300)) +
  rnorm(300, sd = sqrt((1 / (1 - 0.6^2)) * 0.3 / 0.7))


# C-2 -------------------------------------------------------------------------
test_that("C-2: ratios of two weights that are both numerically 0 do not stop benchmark()", {
  # Href = a poorly supported hypothesis + a lot of evidence: 0/0 ratios
  expect_error(
    b <- quiet_C(benchmark(g3_C, iter = 10, seed = 1, Href = "H2", alt_sample_size = 3e5)),
    NA)
  expect_s3_class(b, "benchmark_asymp")
  expect_false(anyNA(b$benchmarks$ratio_goric_weights[[1]][, "Sample"]))
  expect_false(anyNA(b$benchmarks$ratio_ll_weights[[1]][, "Sample"]))
  expect_false(any(vapply(b$hypothesis_rate, anyNA, logical(1))))
  expect_false(any(vapply(b$combined_values$rlw_combined, anyNA, logical(1))))
  expect_error(quiet_C(print(b, output_type = "all")), NA)
  expect_error(quiet_C(benchmark(g3_C, iter = 10, seed = 1, Href = "H2",
                                 alt_group_size = 1e5, model_type = "means")), NA)
})

test_that("C-2: bm_weight_ratios() gets NaN ratios on the log scale, others unchanged", {
  obj <- list(
    result = data.frame(model = c("H1", "H2", "H3"), loglik = c(10, -2000, -1990),
                        penalty = c(2, 2, 1), gorica = c(-16, 4004, 3982)),
    ratio.gw = matrix(c(1, 0, 0, Inf, 1, NaN, Inf, NaN, 1), 3),
    ratio.lw = matrix(c(1, 0, 0, Inf, 1, NaN, Inf, NaN, 1), 3),
    priorICweights = rep(1 / 3, 3))
  r <- bm_weight_ratios(obj, 2)
  expect_equal(r$rlw, c(0, 1, exp(-10)))
  expect_equal(r$rgw, c(0, 1, exp(-0.5 * (4004 - 3982))))
  # nothing to repair: exactly the values of the object
  expect_identical(bm_weight_ratios(g1_C, 1)$rgw, g1_C$ratio.gw[1, ])
  # rates: draws without a ratio are left out
  expect_equal(calculate_hypothesis_rate(cbind(a = c(2, NA, 0.5), b = c(NA, NA, NA))),
               c(a = 0.5, b = NA))
})


# C-3, C-17 -------------------------------------------------------------------
test_that("C-3: an invalid ncpus gives a clear error and leaves the future plan alone", {
  expect_error(quiet_C(benchmark(g1_C, iter = 5, ncpus = "a")), "ncpus")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, ncpus = c(1, 2))), "ncpus")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, ncpus = NA)), "ncpus")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, ncpus = 1.5)), "ncpus")
  expect_error(bm_setup_plan("a"), "ncpus")
  expect_null(bm_setup_plan(1))
  skip_if_not_installed("future")
  before <- class(future::plan())
  expect_error(quiet_C(benchmark(g1_C, iter = 5, ncpus = "a")), "ncpus")
  expect_identical(class(future::plan()), before)
  # and a later call still works
  expect_error(quiet_C(benchmark(g1_C, iter = 5, seed = 1)), NA)
})


# C-4 -------------------------------------------------------------------------
test_that("C-4: for a CSS arima fit it is checked that the data found are those of the fit", {
  fc <- arima(y_C, order = c(1, 0, 1), method = "CSS")
  cf <- coef(fc)
  e <- arima_css_residuals(y_C - cf[["intercept"]], cf[["ar1"]], cf[["ma1"]], 1)
  expect_equal(e, as.numeric(residuals(fc)), tolerance = 1e-8)
  # the right data: GORIC available
  o <- suppressMessages(goric(fc, type = "goric", default_hypotheses = "sign"))
  expect_equal(o$type, "goric")
  # other data under the same name: message, and no GORIC on the wrong data
  wrong <- function(ff) { y_C <- 5 + rnorm(300); goric(ff, type = "goric", default_hypotheses = "sign") }
  set.seed(4)
  expect_message(o2 <- wrong(fc), "residuals of the arima object")
  expect_equal(suppressMessages({set.seed(4); wrong(fc)})$type, "gorica")
})


# C-5, C-6 --------------------------------------------------------------------
test_that("C-5, C-6: plot labels with parentheses in the population names; class of the plot", {
  skip_if_not_installed("ggplot2")
  pe <- rbind("A (small)" = c(0, 0, 0), "B (obs)" = coef(fit_C))
  b2 <- quiet_C(benchmark(g1_C, iter = 20, seed = 1, pop_est = pe))
  p <- plot(b2)
  expect_s3_class(p, "benchmark_plot")
  expect_false(inherits(p, "gtable"))
  expect_named(p, c("plots", "ncol", "nrow"))
  # one plot (one comparison), with both populations and the sample value
  expect_equal(names(p$plots), "H1 vs. complement")
  dd <- p$plots[[1]]$data
  expect_setequal(as.character(unique(dd$Group_pop_values)),
                  c("Population estimates = A (small)", "Population estimates = B (obs)"))
  expect_false(anyNA(dd$sample_value))
  expect_equal(unique(dd$sample_value),
               unname(b2$benchmarks$ratio_goric_weights[[1]][1, "Sample"]))
  # gw: the population names are kept as well
  pg <- plot(b2, output_type = "gw")
  expect_setequal(as.character(unique(pg$plots[[1]]$data$Group_pop_values)),
                  c("Population estimates = A (small)", "Population estimates = B (obs)"))
  # the standard case is unchanged
  p1 <- plot(b1_C)
  expect_equal(names(p1$plots), "H1 vs. complement")
  expect_setequal(as.character(unique(p1$plots[[1]]$data$Group_pop_values)),
                  c("Population estimates = No inequalities", "Population estimates = Observed"))
  expect_equal(extract_in_parentheses("pop_est = A (small) (H1 vs. complement)"),
               "(H1 vs. complement)")
  expect_equal(construct_colnames("pop_est = A ( x )", "vs. complement", "H1"),
               "pop_est = A ( x ) (H1 vs. complement)")
})


# C-7 -------------------------------------------------------------------------
test_that("C-7: print.benchmark() returns the object itself, with the rates of that call", {
  y <- quiet_C(print(b1_C, output_type = "all"))
  expect_identical(y, b1_C)
  # printing the returned object again gives the same output
  o1 <- utils::capture.output(suppressMessages(print(b1_C, color = FALSE)))
  o2 <- utils::capture.output(suppressMessages(print(y, color = FALSE)))
  expect_identical(o1, o2)
  # another threshold: only the rates (and thresholds) differ
  y2 <- quiet_C(print(b1_C, hypo_rate_threshold = 2))
  expect_equal(y2$hypo_rate_threshold, 2)
  expect_equal(y2$hypothesis_rate[[2]],
               colMeans(b1_C$combined_values$rgw_combined[[2]] > 2))
  expect_identical(y2$benchmarks, b1_C$benchmarks)
  expect_identical(b1_C$hypo_rate_threshold, 1)
  skip_if_not_installed("ggplot2")
  expect_error(plot(y2), NA)
})


# C-8 -------------------------------------------------------------------------
test_that("C-8: arme() validates p, start, y and n, and warns when not converged", {
  expect_error(arme(y_C, p = 1.7), "positive integer")
  expect_error(arme(y_C, p = NA), "positive integer")
  expect_error(arme(y_C, p = "a"), "positive integer")
  expect_error(arme(cbind(y_C, rev(y_C)), p = NULL), "positive integer")
  expect_error(arme(cbind(y_C, rev(y_C)), p = c(1, 1)), "positive integer")
  expect_error(arme(cbind(y_C, rev(y_C)), p = 2), "only p = 1")
  expect_error(arme(letters), "numeric")
  expect_error(arme(y_C[1:3]), "too short")
  expect_error(arme(numeric(0)), "too short")
  expect_error(arme(y_C, start = c(1, 2)), "'start'")
  expect_error(arme(y_C, control = "a"), "'control'")
  w <- NULL
  f <- withCallingHandlers(arme(y_C, control = list(maxit = 2)),
                           warning = function(cnd) {
                             w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning")
                           })
  expect_true(any(grepl("did not converge", w)))
  expect_equal(f$convergence, 1)
  expect_output(print(f), "did not converge")
  # a regular fit: no warning, integer p
  expect_warning(f1 <- arme(y_C), NA)
  expect_identical(f1$p, 1L)
  expect_equal(f1$convergence, 0)
})


# C-9, C-16 -------------------------------------------------------------------
test_that("C-9: the restricted fit is not below the fit on the boundary of the hypothesis", {
  skip_on_cran()
  fa <- arima(y_C, order = c(1, 0, 1), method = "ML")
  o <- suppressMessages(goric(fa, type = "goric", default_hypotheses = "zero"))
  ll <- setNames(o$result$loglik, o$result$model)
  # H0 (sigma2_ME = 0) lies on the boundary of Hneg (sigma2_ME < 0) and of Hpos
  expect_gte(ll[["Hneg"]], ll[["H0"]] - 1e-6)
  expect_gte(ll[["Hpos"]], ll[["H0"]] - 1e-6)
  expect_equal(ll[["H0"]], arima(y_C, order = c(1, 0, 0), method = "ML")$loglik,
               tolerance = 1e-5)
})

test_that("C-9: tsme_constrained_ml() tries the boundary when it ends in a local maximum", {
  # two local maxima: a low one inside the hypothesis (x > 0) at x = 2 and the
  # global one outside at x = -3; the restricted maximum is on the boundary
  # (log-likelihood about -13.8 at x = 2, and -9 on the boundary x = 0)
  ll <- function(x) log(exp(-(x + 3)^2) + 1e-6 * exp(-(x - 2)^2 / 0.02))
  f <- tsme_constrained_ml(ll, list(2), function(th) th, matrix(1), 0, 0L)
  expect_lt(abs(f$theta), 1e-3)
  expect_gt(f$loglik, ll(2))
  f_old <- tsme_constrained_ml(ll, list(2), function(th) th, matrix(1), 0, 0L,
                               try_boundary = FALSE)
  expect_equal(f_old$theta, 2, tolerance = 1e-3)
})

test_that("C-16: no boundary fit for the complement gives NULL, not an error", {
  mi <- list(loglik = function(theta) -Inf)
  expect_null(tsme_complement_fit(mi, A = matrix(1), b = 0, meq = 0L, psi_unc = 1,
                                  theta_unc = 1, ll_unc = 0, starts = list(1),
                                  psi_fun = function(th) th, n_scale = 1))
})


# C-10 ------------------------------------------------------------------------
test_that("C-10: invalid arguments of benchmark() give informative errors", {
  expect_error(quiet_C(benchmark(g1_C, iter = 5, model_type = "means", pop_es = c(-0.2, 0.2))),
               "pop_es")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, model_type = "means", pop_es = c(NA, 0.2))),
               "pop_es")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, model_type = "means", pop_es = "a")), "pop_es")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, quant = c(5, 95))), "'quant'")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, quant = "a")), "'quant'")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, hypo_rate_threshold = c(1, 2))),
               "hypo_rate_threshold")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, hypo_rate_threshold = "a")),
               "hypo_rate_threshold")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, threshold_rlw = NA)), "threshold_rlw")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, model_type = "means", alt_group_size = 0)),
               "alt_group_size")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, model_type = "means", group_size = -5)),
               "group_size")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, sample_size = -3)), "sample_size")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, alt_sample_size = 0)), "alt_sample_size")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, model_type = "means",
                                 ratio_pop_means = c(1, 2, NA))), "ratio_pop_means")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, pop_est = matrix(numeric(0), 0, 3))),
               "does not contain a population")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, pop_est = c(NA, 0, 0))), "missing or infinite")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, control = "a")), "'control'")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, Href = c("H1", "complement"))), "one value")
  expect_error(quiet_C(benchmark(fit_C, iter = 5)), "con_goric")
})

test_that("C-10: 'pop_es' is not taken for 'pop_est', and vice versa", {
  expect_error(quiet_C(benchmark(g1_C, iter = 5, pop_es = c(0, 0.2))), "model_type = \"means\"")
  expect_error(quiet_C(benchmark_asymp(g1_C, iter = 5, pop_es = c(0, 0.2))),
               "model_type = \"means\"")
  expect_error(quiet_C(benchmark(g1_C, iter = 5, model_type = "means",
                                 pop_est = rbind(c(0, 0, 0)))), "model_type = \"asymp\"")
  # the full name still works
  expect_error(quiet_C(benchmark_asymp(g1_C, iter = 5, pop_est = c(0, 0, 0))), NA)
})

test_that("C-10: pop_es is used in increasing order (as documented)", {
  bm <- quiet_C(benchmark(g1_C, iter = 5, seed = 1, model_type = "means",
                          pop_es = c(big = 0.5, small = 0.1)))
  expect_equal(names(bm$pop_es), c("small", "big"))
  expect_equal(bm$overlap$reference, "pop_es = big")
})

test_that("C-10: one hypothesis without a comparison gives a clear error", {
  gn <- suppressMessages(goric(fit_C, hypotheses = list(H1 = "g1 < g2 < g3"),
                               comparison = "none", type = "gorica"))
  expect_error(quiet_C(benchmark(gn, iter = 5)), "only one hypothesis")
  expect_error(quiet_C(benchmark(gn, iter = 5, model_type = "means")), "only one hypothesis")
})

test_that("C-10: print() and plot() validate their arguments; iter = 1", {
  expect_error(quiet_C(print(b1_C, output_format = "pdf")), "output_format")
  expect_error(quiet_C(print(b1_C, percentiles = c(5, 95))), "'percentiles'")
  expect_error(quiet_C(print(b1_C, hypo_rate_threshold = c(1, 2))), "hypo_rate_threshold")
  expect_error(quiet_C(print(b1_C, color = "yes")), "'color'")
  expect_output(suppressMessages(print(b1_C, output_format = "html", color = TRUE)), "<span")
  b_one <- quiet_C(benchmark(g1_C, iter = 1, seed = 1))
  expect_error(quiet_C(print(b_one)), NA)
  skip_if_not_installed("ggplot2")
  expect_error(plot(b1_C, percentiles = c(5, 95)), "'percentiles'")
  expect_error(plot(b1_C, nrow_grid = 0), "nrow_grid")
  expect_error(plot(b1_C, ncol_grid = c(1, 2)), "ncol_grid")
  expect_error(plot(b1_C, ncol_grid = 1.5), "ncol_grid")
  expect_error(plot(b1_C, opacity = 2), "opacity")
  expect_error(plot(b1_C, x_lim = 1), "x_lim")
  expect_error(plot(b_one), "fewer than two draws")
})


# C-11 ------------------------------------------------------------------------
test_that("C-11, G-1: the plot helper pads with NA; the x_lim warning is labelled a warning", {
  out <- combine_matrices_cbind(list(matrix(1:4, 2, dimnames = list(NULL, c("a", "b"))),
                                     matrix(1:3, 3, dimnames = list(NULL, "c"))))
  expect_equal(dim(out), c(3L, 3L))
  expect_true(is.na(out$a[3]))
  expect_false(is.primitive(benchmark_means) || any(grepl("UseMethod", deparse(body(benchmark_means)))))
  skip_if_not_installed("ggplot2")
  expect_warning(plot(b1_C, log_scale = TRUE, x_lim = c(0, 5)), "restriktor WARNING")
})


# C-12 ------------------------------------------------------------------------
test_that("C-12: no ANSI colour codes in captured output by default", {
  o <- utils::capture.output(suppressMessages(print(b1_C)))
  expect_false(any(grepl("\033", o, fixed = TRUE)))
  o_col <- utils::capture.output(suppressMessages(print(b1_C, color = TRUE)))
  expect_true(any(grepl("\033", o_col, fixed = TRUE)))
  o_no <- utils::capture.output(suppressMessages(print(b1_C, color = FALSE)))
  expect_identical(o, o_no)
  old <- options(restriktor.color = TRUE)
  on.exit(options(old), add = TRUE)
  expect_true(bm_use_color())
  o_opt <- utils::capture.output(suppressMessages(print(b1_C)))
  expect_true(any(grepl("\033", o_opt, fixed = TRUE)))
  options(restriktor.color = FALSE)
  expect_false(bm_use_color())
})


# C-13 ------------------------------------------------------------------------
test_that("C-13: a parameter called 'delta' is not replaced by the argument delta", {
  set.seed(5)
  delta <- rnorm(300)
  fx <- arima(y_C, order = c(1, 0, 0), xreg = delta)
  expect_true("delta" %in% names(coef(fx)))
  expect_message(ox <- goric(fx, hypotheses = list(H1 = "delta > 0")), "called 'delta'")
  expect_equal(ox$tsme$hypotheses_used[[1]], "delta > 0")
  expect_true(ox$tsme$estimates["delta", "involved"])
  # without such a parameter, 'delta' is still replaced by its value
  fa <- arima(y_C, order = c(1, 0, 1), method = "ML")
  o <- suppressMessages(goric(fa, hypotheses = list(H1 = "pme > delta"), delta = 0.2))
  expect_equal(o$tsme$hypotheses_used[[1]], "pme > 0.2")
})

test_that("C-13: series with NA, type, B and probs", {
  yn <- y_C; yn[10] <- NA
  fn <- arima(yn, order = c(1, 0, 1), method = "ML")
  msgs <- character(0)
  on <- withCallingHandlers(goric(fn, type = "goric"), message = function(m) {
    msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
  })
  expect_true(any(grepl("missing values", msgs)))
  expect_false(any(grepl("could not be retrieved", msgs)))
  expect_equal(on$type, "gorica")

  fa <- arima(y_C, order = c(1, 0, 1), method = "ML")
  expect_error(suppressMessages(goric(fa, type = c("goric", "gorica"))), "'type'")
  expect_error(suppressMessages(goric(fa, VCOV_method = "bootstrap", B = 5)), "'B'")
  oa <- suppressMessages(goric(fa, default_hypotheses = "minimum"))
  expect_error(benchmark_tsme(oa, B = 0), "'B'")
  expect_error(benchmark_tsme(oa, B = 5), "'B'")
  expect_error(benchmark_tsme(oa, B = 12, probs = 5), "'probs'")
  expect_error(benchmark_tsme(oa, B = 12, pop = c("pme = 0", "pme = 1")), "'pop'")
})


# C-1, C-13 (print), C-15 (time series) ---------------------------------------
test_that("C-1: dropped bootstrap samples in benchmark_tsme() are reported and stored", {
  skip_on_cran()
  f1 <- arme(y_C)
  o1 <- suppressMessages(goric(f1))
  set.seed(9); r0 <- runif(1)
  set.seed(9)
  w <- NULL
  bt <- withCallingHandlers(benchmark_tsme(o1, B = 30, seed = 1),
                            warning = function(cnd) {
                              w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning")
                            })
  # the RNG of the user is not changed
  expect_identical(runif(1), r0)
  expect_equal(bt$B_ok + bt$B_dropped, 30)
  expect_equal(sum(bt$drop_reasons), bt$B_dropped)
  # (with this seed, some samples have estimates on the bound pme = -1)
  expect_gt(bt$B_dropped, 0)
  expect_true(any(grepl("were dropped", w)))
  expect_equal(nrow(bt$draws), bt$B_ok)
  pb <- bt$percentile_bounds
  expect_equal(rownames(pb), names(bt$observed))
  expect_true(all(pb[, "lower"] <= pb[, "upper"]))
  expect_equal(unname(pb[, "upper"] - pb[, "lower"]), rep(100 * bt$B_dropped / 30, nrow(pb)))
  expect_true(all(bt$percentile * bt$B_ok / 30 >= pb[, "lower"] - 1e-8))
  out <- utils::capture.output(print(bt))
  expect_true(any(grepl("could not be used", out)))
  expect_true(any(grepl("without ME", out)))
  # another population: no text about 'without ME'
  bt2 <- suppressWarnings(benchmark_tsme(o1, pop = "pme = 0.3", B = 12, seed = 1))
  expect_false(bt2$pop_no_me)
  out2 <- utils::capture.output(print(bt2))
  expect_false(any(grepl("without ME", out2)))
  expect_true(any(grepl("under this population", out2)))
})


# C-15 ------------------------------------------------------------------------
test_that("C-15: benchmark(seed = ) is reproducible and does not change the RNG of the user", {
  skip_on_cran()   # takes more than a second
  set.seed(42); r_plain <- runif(1)
  set.seed(42)
  x1 <- quiet_C(benchmark(g1_C, iter = 10, seed = 123))
  expect_identical(runif(1), r_plain)
  x2 <- quiet_C(benchmark(g1_C, iter = 10, seed = 123))
  expect_identical(x1$combined_values, x2$combined_values)
  set.seed(42)
  xm <- quiet_C(benchmark(g1_C, iter = 10, seed = 123, model_type = "means"))
  expect_identical(runif(1), r_plain)
  # without a seed, the draws come from the stream of the user (so it advances)
  set.seed(42)
  x3 <- quiet_C(benchmark(g1_C, iter = 10))
  expect_false(identical(runif(1), r_plain))
  set.seed(42)
  x4 <- quiet_C(benchmark(g1_C, iter = 10))
  expect_identical(x3$combined_values, x4$combined_values)
})


# G-10 ------------------------------------------------------------------------
test_that("G-10: the progress of benchmark() is reported with messages, not with cat()", {
  msgs <- character(0)
  out <- utils::capture.output(
    b <- withCallingHandlers(benchmark(g1_C, iter = 5, seed = 1), message = function(m) {
      msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
    }))
  expect_false(any(grepl("Calculating benchmark", out)))
  expect_true(any(grepl("Calculating benchmark for", msgs)))
  # nothing is written to the console when the messages are suppressed
  # (progress bar of 'progressr', if any, goes to stderr)
  out2 <- utils::capture.output(b <- suppressMessages(benchmark(g1_C, iter = 5, seed = 1)))
  expect_false(any(grepl("Calculating", out2)))
})
