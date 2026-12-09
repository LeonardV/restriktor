# Tests for registered S3 methods that had no tests (audit finding T-3):
# plot.conTestLavaan and print.goric_CI.
#
# The other methods named in T-3 are tested in: test-audit-reference.R
# (conTestLRT.conMLM, conTest_ceq for glm, rlm and mlm objects),
# test-audit-D.R (the score tests for glm and rlm objects), test-audit-B.R
# (goric() for rma and lme4 objects), test-audit-A.R (escalc-type data in
# evSyn()) and test-goric-arima.R (benchmark_tsme()). goric.effectlite has no
# test: the EffectLiteR package is not a dependency of restriktor.

# an object as returned by conTestD(type = c("A", "B"), return.test = TRUE,
# double.bootstrap = "standard"), with made-up bootstrap results (the plot
# method only uses these elements; a real object takes seconds to compute)
make_conTestLavaan <- function() {
  set.seed(1)
  boot <- function(D0) {
    D <- rchisq(40, 1)
    ppv <- runif(40)
    p <- (1 + sum(D >= D0)) / 41
    structure(p, D.original = D0, D = D, plugin.pvalues = ppv,
              adj.alpha = unname(quantile(ppv, 0.05)), adj.pvalue = mean(ppv < p))
  }
  structure(list(fit.h0 = NULL, fit.h2 = NULL, double.bootstrap = "standard",
                 double.bootstrap.alpha = 0.05, return.test = TRUE,
                 bootstrap.type = "bollen.stine", bootA = boot(6), bootB = boot(0.2)),
            class = "conTestLavaan")
}

test_that("plot.conTestLavaan: one panel per type of plot and test; par() is restored", {
  z <- make_conTestLavaan()
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  old_par <- graphics::par(no.readonly = TRUE)
  panels <- list()
  # (records the layout at the time of each histogram)
  local_mocked_bindings(box = function(...) {
    panels[[length(panels) + 1L]] <<- graphics::par("mfrow")
    graphics::box(...)
  })
  v <- withVisible(plot(z))
  expect_false(v$visible)
  expect_identical(v$value, z)
  # D values and plug-in p-values (rows) for type A and B (columns)
  expect_length(panels, 4)
  expect_equal(panels[[1]], c(2, 2))
  expect_identical(graphics::par(no.readonly = TRUE), old_par)
  # one type of plot, one test
  panels <- list()
  z_A <- z; z_A$bootB <- NULL
  plot(z_A, type = "test")
  expect_length(panels, 1)
  expect_equal(panels[[1]], c(1, 1))
  # without the options for the lines and the legend
  expect_no_error(plot(z, type = "ppv", vline = FALSE, legend = FALSE, main = "m", xlab = "x"))
})

test_that("plot.conTestLavaan: what is not in the object cannot be plotted", {
  z <- make_conTestLavaan()
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  # no double bootstrap: only the D values are plotted by default
  z_no <- z; z_no$double.bootstrap <- "no"
  expect_no_error(plot(z_no))
  expect_error(plot(z_no, type = "ppv"), "requires plug-in p-values")
  # the D values were not returned
  z_noD <- z; z_noD$return.test <- FALSE
  expect_no_error(plot(z_noD))
  expect_error(plot(z_noD, type = "test"), "requires bootstrapped D values")
  # neither of the two, or no bootstrap results at all
  z_none <- z_no; z_none$return.test <- FALSE
  expect_error(plot(z_none), "nothing to plot")
  z_empty <- z; z_empty$bootA <- NULL; z_empty$bootB <- NULL
  expect_error(plot(z_empty), "no bootstrap results found")
  # all bootstrap draws failed
  z_na <- z_no; attr(z_na$bootA, "D") <- rep(NA_real_, 5); z_na$bootB <- NULL
  expect_error(plot(z_na), "no successful bootstrap draws")
  expect_error(plot(z, type = "x"), "should be one of")
})

test_that("print.goric_CI: header, the four tables, and the pairs that are shown", {
  # (the estimates are not in agreement with the hypotheses: no degenerate CIs)
  est <- c(a = 0.3, b = 0.5, c = 0.1)
  V <- diag(0.02, 3); dimnames(V) <- list(names(est), names(est))
  g <- suppressMessages(goric(est, VCOV = V, hypotheses = list(H1 = "a > b > c", H2 = "a > b; a > c"),
                              sample_nobs = 100))
  ci <- goric_CI(g, method = "delta")
  expect_s3_class(ci, "goric_CI")
  out <- utils::capture.output(v <- withVisible(suppressMessages(print(ci))))
  expect_false(v$visible)
  expect_identical(v$value, ci)
  expect_match(out[1], "95% confidence intervals for GORICA values", fixed = TRUE)
  expect_true(any(grepl("delta method", out, fixed = TRUE)))
  for (h in c("GORICA values:", "GORICA weights:")) {
    expect_true(any(out == h), info = h)
  }
  # by default only the best hypothesis versus the others; all pairs on request
  best <- paste0("(best hypothesis ", ci$best, " versus the others)")
  expect_equal(sum(grepl(best, out, fixed = TRUE)), 2)
  out_all <- utils::capture.output(suppressMessages(print(ci, all_pairs = TRUE)))
  expect_false(any(grepl("best hypothesis", out_all, fixed = TRUE)))
  expect_gt(length(out_all), length(out))
  # the level and the number of digits
  ci90 <- goric_CI(g, method = "delta", level = 0.90)
  expect_match(utils::capture.output(suppressMessages(print(ci90)))[1],
               "90% confidence intervals", fixed = TRUE)
  # the values in the tables are those of the goric object, with 3 decimals
  expect_equal(ci$IC$gorica, g$result$gorica, tolerance = 1e-8)
  expect_equal(ci$weights$gorica.weights, g$result$gorica.weights, tolerance = 1e-8)
  expect_true(any(grepl(sprintf("%.3f", g$result$gorica[1]), out, fixed = TRUE)))
  expect_true(any(grepl(sprintf("%.3f", g$result$gorica.weights[1]), out, fixed = TRUE)))
  # a 90% interval lies within the 95% interval
  expect_true(all(ci90$weights$lower >= ci$weights$lower - 1e-12))
  expect_true(all(ci90$weights$upper <= ci$weights$upper + 1e-12))
  expect_true(any(ci90$weights$upper < ci$weights$upper))
})
