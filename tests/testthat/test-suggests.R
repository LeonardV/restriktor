# Packages in Suggests (ggplot2, future, future.apply, progressr, tmvtnorm):
# without them restriktor gives a clear error (plots, truncated sampling) or
# falls back (sequential computation, no progress bar). A package is mocked
# as "not installed" via has_suggested().

mock_not_installed <- function(pkgs, env = parent.frame()) {
  local_mocked_bindings(
    has_suggested = function(pkg) !(pkg %in% pkgs) && requireNamespace(pkg, quietly = TRUE),
    .env = env
  )
}

est_sg  <- c(a = 0.1, b = 0.3, c = 0.6)
vcov_sg <- diag(0.01, 3); dimnames(vcov_sg) <- list(names(est_sg), names(est_sg))

quiet_bm_sg <- function(...) {
  res <- NULL
  utils::capture.output(res <- suppressMessages(benchmark(...)))
  res
}

test_that("check_suggested() gives a clear error for a missing package", {
  mock_not_installed("ggplot2")
  expect_error(check_suggested("ggplot2", "this plot"),
               "restriktor ERROR: this plot requires the 'ggplot2' package.*install.packages\\(\"ggplot2\"\\)")
  expect_true(check_suggested("stats", "anything"))
})

test_that("plot() of an evSyn object without ggplot2 gives a clear error", {
  est <- list(c(a = 1, b = 2), c(a = 1.5, b = 2.5), c(a = 0.5, b = 2))
  vc <- replicate(3, diag(0.1, 2), simplify = FALSE)
  r <- suppressMessages(evSyn(est, VCOV = vc, hypotheses = list(H1 = "a < b")))
  mock_not_installed("ggplot2")
  expect_error(plot(r), "requires the 'ggplot2' package")
  # an invalid argument is still reported as such
  expect_error(plot(r, output_type = "x"), "output_type must be")
})

test_that("benchmark() without progressr, future and future.apply runs sequentially", {
  g <- goric(est_sg, VCOV = vcov_sg, hypotheses = list(H1 = "a < b < c"))
  mock_not_installed(c("progressr", "future", "future.apply"))
  expect_no_warning(b1 <- quiet_bm_sg(g, iter = 10, seed = 1))
  expect_s3_class(b1, "benchmark")
  # same seed, same result
  b2 <- quiet_bm_sg(g, iter = 10, seed = 1)
  expect_equal(b1$benchmarks, b2$benchmarks)
  # ncpus > 1 cannot be honoured: a warning, and the result is still computed
  expect_warning(b3 <- quiet_bm_sg(g, iter = 10, seed = 1, ncpus = 2),
                 "requires the packages 'future' and 'future.apply'")
  expect_equal(b3$benchmarks, b1$benchmarks)
})

test_that("bm_with_progress() evaluates in the caller's frame, with and without progressr", {
  f <- function() {
    x <- 0
    bm_with_progress({
      p <- bm_progressor(steps = 2)
      p(); p()
      x <- 1
    }, handlers = NULL)
    x
  }
  expect_equal(f(), 1)
  skip_if_not_installed("progressr")
  g <- function() {
    x <- 0
    bm_with_progress({
      p <- bm_progressor(steps = 2)
      p(); p()
      x <- 2
    }, handlers = progressr::handler_void())
    x
  }
  expect_equal(g(), 2)
})

test_that("truncation arguments without tmvtnorm give a clear error", {
  VCOV <- diag(3)
  Amat <- rbind(c(-1, 1, 0), c(0, -1, 1))
  mock_not_installed("tmvtnorm")
  expect_error(con_weights_boot(VCOV, Amat, meq = 0, R = 1000L, seed = 1,
                                lower = rep(-Inf, 3), upper = rep(Inf, 3)),
               "requires the 'tmvtnorm' package")
  # the default engine (nnls) does not need tmvtnorm
  w <- con_weights_boot(VCOV, Amat, meq = 0, R = 1000L, seed = 1)
  expect_equal(sum(w), 1, tolerance = 1e-12)
})

test_that("print() of benchmark plots arranges them in a grid (without gridExtra)", {
  skip_on_cran()   # takes more than a second
  skip_if_not_installed("ggplot2")
  g <- goric(est_sg, VCOV = vcov_sg, hypotheses = list(H1 = "a < b < c", H2 = "a > b > c"))
  b <- quiet_bm_sg(g, iter = 10, seed = 1)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  bp <- suppressWarnings(suppressMessages(plot(b, output_type = "rgw")))
  expect_s3_class(bp, "benchmark_plot")
  expect_error(suppressWarnings(print(bp)), NA)
  expect_identical(suppressWarnings(print(bp)), bp)
  bp$ncol <- NULL; bp$nrow <- NULL
  expect_error(suppressWarnings(print(bp)), NA)
  bp$ncol <- 1L; bp$nrow <- 0L
  if (length(bp$plots) > 0L) {
    expect_error(print(bp), "smaller than the number of plots")
  }
})
