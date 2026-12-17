# =============================================================================
# Tests: print() and summary() of goric objects -- sentences, notes, messages,
# and the matrices with ratios of weights
# =============================================================================

est_rf <- c(a = 1, b = 0.5, c = 0.1)
V_rf   <- diag(0.1, 3)
dimnames(V_rf) <- list(names(est_rf), names(est_rf))
H2_rf  <- list(H1 = "a > b > c", H2 = "a < b < c")

set.seed(3)
d_lm_rf   <- data.frame(y = rnorm(50), x1 = rnorm(50), x2 = rnorm(50))
fit_lm_rf <- lm(y ~ x1 + x2, data = d_lm_rf)

est_r2 <- c(a = 1, b = 0.5, c = 0.1)
V_r2   <- diag(0.1, 3)
dimnames(V_r2) <- list(names(est_r2), names(est_r2))


# --- B2: summary(brief = FALSE) with defined parameters --------------------------

test_that("B2: summary(brief = FALSE) works with ':=' definitions", {
  g <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "d := a - b; d > 0"))
  expect_error(out <- capture.output(summary(g, brief = FALSE)), NA)
  expect_true(any(grepl("Restriction matrices", out)))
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
  # (here, the ratio is 1.00 when rounded: equal support, see C10a)
  expect_equal(sprintf("%.2f", g$ratio.gw[2, 3]), "1.00")
  expect_match(out, "H1. and the complement of .H1. have \\(rounded to 2 decimals\\) equal support")
  # without Heq: as before
  g0 <- goric(est_rf, VCOV = V_rf, hypotheses = list(H1 = "a > b > c"))
  out0 <- gsub("\\s+", " ", paste(suppressMessages(capture.output(summary(g0))), collapse = " "))
  expect_match(out0, paste0("H1. has ", sprintf("%.2f", g0$ratio.gw[1, 2]), " times more support than its complement"))
})


# --- B1: summary() for one hypothesis and comparison = "none" -------------------

test_that("B1: summary() works for one hypothesis with comparison = 'none'", {
  expect_message(g <- goric(est_rf, VCOV = V_rf, hypotheses = H2_rf[1], comparison = "none"),
                 "weight is then 1 by definition")
  expect_error(out <- capture.output(summary(g)), NA)
  expect_true(any(grepl("Ratio GORICA-weights", out)))
  expect_error(out2 <- capture.output(summary(g, brief = FALSE)), NA)
  expect_true(any(grepl("Order-restricted coefficients", out2)))
  expect_error(capture.output(print(g)), NA)
  # goric with a fitted model
  g_lm <- suppressMessages(goric(fit_lm_rf, hypotheses = list(H1 = "x1 > 0"), comparison = "none"))
  expect_error(capture.output(summary(g_lm, brief = FALSE)), NA)
})


test_that("B1: fmt_ratio_matrix() keeps the dimensions and names", {
  m <- matrix(2.34567, 1, 1, dimnames = list("H1 (best)", "vs. H1"))
  expect_equal(fmt_ratio_matrix(m, "%.3f"), matrix(2.346, 1, 1, dimnames = dimnames(m)))
  m2 <- matrix(c(1, 0.5, 2, 1), 2, 2, dimnames = list(c("a", "b"), c("x", "y")))
  expect_equal(fmt_ratio_matrix(m2, "%.3f"), m2)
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


# print(): overlap note without '(best)' -------------------------------------

test_that("overlap note does not list '(best)' as a hypothesis", {
  set.seed(3); n <- 100
  x1 <- rnorm(n); x2 <- rnorm(n); y <- .3 * x1 + .2 * x2 + rnorm(n)
  fit <- lm(y ~ x1 + x2)
  g <- goric(fit, hypotheses = list(H1 = "x1 > 0", H2 = "x1 > 0; x2 > 0"))
  out <- paste(capture.output(print(g)), collapse = " ")
  expect_match(out, "Hypotheses 'H1' and 'H2' have equal log-likelihood", fixed = TRUE)
  expect_false(grepl("(best)'", out, fixed = TRUE))
})


test_that("print(): hint to save the goric object when its name is unknown", {
  x <- list(run_messages = "m1", run_warnings = character(0))
  txt <- restriktor:::run_output_info(x)
  expect_match(txt, "first save the output of goric() as an object, and then use:", fixed = TRUE)
  expect_match(txt, "cat(<name goric object>$run_messages", fixed = TRUE)
  txt2 <- restriktor:::run_output_info(x, "fit")
  expect_match(txt2, "To see it, use:\n  cat(fit$run_messages", fixed = TRUE)
})


test_that("C10a: equal support against the complement is reported as rounded", {
  g <- goric(c(a = 0, b = 0), VCOV = diag(2), hypotheses = list(H1 = "a < b"))
  out_p <- capture.output(print(g))
  expect_true(any(grepl("rounded to 3", out_p)))
  out_s <- paste(capture.output(summary(g)), collapse = " ")
  expect_match(out_s, "have \\(rounded to 2 decimals\\) equal support")
  expect_false(grepl("1.00 times more support", out_s))
})


test_that("print.goric_CI(): the invert header states when inversion is used", {
  set.seed(123); n <- 90
  g <- factor(rep(c("a", "b", "c"), each = n / 3))
  y <- rnorm(n, mean = c(0, 0.5, 0.2)[g])
  fit <- lm(y ~ -1 + g)
  # two inequality constraints: no inversion (also not versus the complement)
  o1 <- goric(fit, hypotheses = list(H1 = "ga < gb < gc"), comparison = "complement")
  ci1 <- goric_CI(o1, B = 50, seed = 1)
  expect_true(all(ci1$difference$CI_method == "boot"))
  out1 <- capture.output(print(ci1))
  txt1 <- paste(out1, collapse = " ")
  expect_match(txt1, paste("(Inversion CIs ('invert') are used for a hypothesis with only equality",
                           "constraints or a single inequality constraint, versus the unconstrained",
                           "hypothesis or its complement. All other pairs, and the weights (unless there",
                           "are two hypotheses whose pair gets an inversion CI), get parametric-bootstrap",
                           "percentile CIs ('boot', B = 50). See the CI_method columns.)"), fixed = TRUE)
  expect_false(grepl("inversion CIs for the hypotheses", txt1, fixed = TRUE))
  expect_true(all(nchar(out1) <= getOption("restriktor.linewidth", 76)))
  # a single inequality constraint versus its complement: inversion
  o2 <- goric(fit, hypotheses = list(H1 = "ga < gb"), comparison = "complement")
  ci2 <- goric_CI(o2, B = 50, seed = 1)
  expect_true(all(ci2$difference$CI_method == "invert"))
  expect_match(paste(capture.output(print(ci2)), collapse = " "),
               "('boot', B = 50). See the CI_method columns.)", fixed = TRUE)
})
