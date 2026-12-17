# Parallel computing via the 'future' framework (con_parallel.R): bootstrap
# p-values (conTest/iht), bootstrap standard errors (se = "boot.*"), and
# bootstrapD()/conTestD() under a parallel plan. The plans are real
# (multisession and, where available, multicore), with at most two workers.
#
# Starting the workers takes most of the time (about a minute for this file),
# so these tests are not run on CRAN. The tests of the same computations
# without a parallel plan are in test-bootstrap.R; these do not need the
# 'future' package and also run on CRAN.

skip_if_not_installed("future")
skip_if_not_installed("future.apply")
skip_on_cran()

# run 'expr' under a future plan; the previous plan is restored afterwards
with_plan <- function(strategy, workers, expr) {
  old <- future::plan(strategy, workers = workers)
  on.exit(future::plan(old), add = TRUE)
  force(expr)
}
# A parallel plan with one worker, to check that the results do not depend on
# the number of workers without using more than two of them. (A 'cluster' plan:
# multisession with one worker would be the sequential plan.)
with_one_worker <- function(expr) {
  # (the worker gets the library paths of this session, as multisession workers do)
  old <- future::plan(future::cluster, workers = 1, rscript_libs = .libPaths())
  on.exit(future::plan(old), add = TRUE)
  force(expr)
}
has_multicore <- function() {
  # (from parallelly, as in bm_setup_plan(); the re-export in future is
  # deprecated since future 1.83.0)
  .Platform$OS.type != "windows" &&
    requireNamespace("parallelly", quietly = TRUE) &&
    isTRUE(tryCatch(parallelly::supportsMulticore(), error = function(e) FALSE))
}

set.seed(10)
df_fu <- data.frame(g = gl(3, 20))
df_fu$y <- rnorm(60, mean = rep(c(0, 0.3, 0.6), each = 20))
fit_fu <- lm(y ~ -1 + g, data = df_fu)
con_fu <- "g1 < g2 < g3"

# -----------------------------------------------------------------------------
# con_lapply()
# -----------------------------------------------------------------------------

test_that("con_lapply() under a parallel plan: reproducible, independent of workers and plan type", {
  f <- function(i) c(i, runif(1))
  set.seed(1); a <- with_plan(future::multisession, 2, con_lapply(1:6, f))
  set.seed(1); b <- with_one_worker(con_lapply(1:6, f))
  expect_identical(a, b)
  expect_identical(vapply(a, `[`, 0, 1), as.numeric(1:6))
  if (has_multicore()) {
    set.seed(1); d <- with_plan(future::multicore, 2, con_lapply(1:6, f))
    expect_identical(a, d)
  }
  # differs per element (own random number stream per element)
  expect_false(anyDuplicated(vapply(a, `[`, 0, 2)) > 0)
})

test_that("con_lapply() without future.apply is sequential, also under a parallel plan", {
  local_mocked_bindings(has_suggested = function(pkg) !(pkg %in% c("future", "future.apply")))
  with_plan(future::multisession, 2, {
    expect_false(con_use_future())
    set.seed(1); a <- con_lapply(1:3, function(i) runif(1))
    set.seed(1); b <- lapply(1:3, function(i) runif(1))
    expect_identical(a, b)
  })
})

# -----------------------------------------------------------------------------
# bootstrap p-values (conTest / iht)
# -----------------------------------------------------------------------------

test_that("bootstrap p-values: parallel gives the same draws as sequential (seed per draw)", {
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  fit <- restriktor(fit_fu, constraints = con_fu)
  ts_boot <- function(x) attr(x$pvalue, "Ts.boot")
  for (bt in c("parametric", "model.based")) {
    p_seq <- conTestF(fit, boot = bt, R = 40, seed = 1)
    p_ms  <- with_plan(future::multisession, 2,
                       conTestF(fit, boot = bt, R = 40, seed = 1))
    expect_identical(ts_boot(p_ms), ts_boot(p_seq), info = bt)
    expect_equal(as.numeric(p_ms$pvalue), as.numeric(p_seq$pvalue), info = bt)
    if (has_multicore()) {
      p_mc <- with_plan(future::multicore, 2,
                        conTestF(fit, boot = bt, R = 40, seed = 1))
      expect_identical(ts_boot(p_mc), ts_boot(p_seq), info = bt)
    }
  }
  # the RNG kind of the user is used (and left as it was)
  old_kind <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old_kind)), add = TRUE)
  RNGkind("Knuth-TAOCP-2002")
  p_seq <- conTestF(fit, boot = "parametric", R = 20, seed = 1)
  p_ms  <- with_plan(future::multisession, 2,
                     conTestF(fit, boot = "parametric", R = 20, seed = 1))
  expect_identical(ts_boot(p_ms), ts_boot(p_seq))
  expect_equal(RNGkind()[1], "Knuth-TAOCP-2002")
  do.call(RNGkind, as.list(old_kind))
  # without a seed: reproducible via set.seed() under a parallel plan
  set.seed(9); a <- with_plan(future::multisession, 2,
                              conTestF(fit, boot = "parametric", R = 20, seed = NULL))
  set.seed(9); b <- with_one_worker(conTestF(fit, boot = "parametric", R = 20, seed = NULL))
  expect_identical(ts_boot(a), ts_boot(b))
  # iht() (the same as conTest() for a fitted model)
  p_iht <- with_plan(future::multisession, 2,
                     iht(fit, test = "F", boot = "parametric", R = 40, seed = 1))
  expect_true(is.list(p_iht))
})

test_that("bootstrap p-values for glm and rlm work under a parallel plan", {
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  set.seed(3)
  d <- data.frame(x1 = rnorm(80), x2 = rnorm(80))
  d$y <- 0.2 + 0.3 * d$x1 + 0.1 * d$x2 + rnorm(80)
  fit_glm <- restriktor(glm(y ~ x1 + x2, family = gaussian, data = d),
                        constraints = "x1 > 0; x2 > 0")
  p_seq <- conTestLRT(fit_glm, boot = "parametric", R = 30, seed = 2)
  p_ms  <- with_plan(future::multisession, 2,
                     conTestLRT(fit_glm, boot = "parametric", R = 30, seed = 2))
  expect_identical(attr(p_ms$pvalue, "Ts.boot"), attr(p_seq$pvalue, "Ts.boot"))

  d$y2 <- 1 + 0.5 * d$x1 + rnorm(80)
  fit_rlm <- restriktor(MASS::rlm(y2 ~ x1 + x2, data = d, psi = MASS::psi.bisquare), constraints = "x1 > 0")
  p_seq <- conTestF(fit_rlm, boot = "parametric", R = 30, seed = 2)
  p_ms  <- with_plan(future::multisession, 2,
                     conTestF(fit_rlm, boot = "parametric", R = 30, seed = 2))
  expect_identical(attr(p_ms$pvalue, "Ts.boot"), attr(p_seq$pvalue, "Ts.boot"))
})

# -----------------------------------------------------------------------------
# bootstrap standard errors (boot::boot in chunks)
# -----------------------------------------------------------------------------

test_that("se = 'boot.*' under a parallel plan: a complete boot object, reproducible", {
  for (se in c("boot.standard", "boot.model.based")) {
    set.seed(5)
    r2 <- with_plan(future::multisession, 2,
                    restriktor(fit_fu, constraints = con_fu, se = se, B = 50))
    set.seed(5)
    r1 <- with_one_worker(restriktor(fit_fu, constraints = con_fu, se = se, B = 50))
    expect_s3_class(r2$bootout, "boot")
    expect_equal(r2$bootout$R, 50, info = se)
    expect_equal(nrow(r2$bootout$t), 50L, info = se)
    expect_false(anyNA(r2$bootout$t))
    # the same for 2 workers and 1 worker (fixed chunks, one stream per chunk)
    expect_identical(r2$bootout$t, r1$bootout$t, info = se)
    # the bootstrap draws differ from each other
    expect_gt(nrow(unique(round(r2$bootout$t, 10))), 40)
    # the summary (bootstrap CIs via boot.ci) works
    s <- summary(r2)
    expect_false(anyNA(s$coefficients[, 2]))
  }
})

test_that("con_boot_future() with fewer draws than chunks", {
  f <- function(d, i) mean(d[i])
  set.seed(1)
  b <- with_plan(future::multisession, 2, con_boot_future(rnorm(20), f, R = 5))
  expect_equal(nrow(b$t), 5L)
  expect_equal(b$R, 5)
})

test_that("BCa intervals under a parallel plan use the right resampling indices", {
  # the stored frequency array matches the draws: for the mean, t = f %*% x / n
  x <- rnorm(30)
  f <- function(d, i) mean(d[i])
  set.seed(2)
  b <- with_plan(future::multisession, 2, con_boot_future(x, f, R = 60))
  expect_equal(dim(b$con_freq), c(60L, 30L))
  expect_equal(as.vector(b$con_freq %*% x) / 30, b$t[, 1])
  # con_boot_L() is boot::empinf(type = "reg") when the indices are known
  set.seed(3)
  bs <- boot::boot(x, f, R = 80)
  expect_null(con_boot_L(bs))
  bs$con_freq <- boot::boot.array(bs)
  expect_equal(con_boot_L(bs), as.vector(boot::empinf(bs, index = 1)), tolerance = 1e-8)
  # and boot.ci(type = "bca") with these L gives the same as without
  expect_equal(suppressWarnings(boot::boot.ci(bs, type = "bca", L = con_boot_L(bs))$bca),
               suppressWarnings(boot::boot.ci(bs, type = "bca")$bca))
  # summary() with bty = "bca" for a fit with bootstrapped standard errors
  set.seed(4)
  r <- with_plan(future::multisession, 2,
                 restriktor(fit_fu, constraints = con_fu, se = "boot.standard", B = 200))
  s <- suppressWarnings(summary(r, bty = "bca"))
  expect_false(anyNA(s$coefficients[, c("Lower", "Upper")]))
})

test_that("refitting on a multisession worker: rlm and a family in a variable (global environment)", {
  set.seed(6)
  d <- data.frame(x1 = rnorm(60), x2 = rnorm(60))
  d$y <- 0.3 * d$x1 + rnorm(60)
  ge <- globalenv()
  assign(".con_test_d", d, envir = ge)
  assign(".con_test_fam", gaussian(), envir = ge)
  on.exit(rm(list = c(".con_test_d", ".con_test_fam"), envir = ge), add = TRUE)
  # fitted in the global environment, as a user would (MASS not attached)
  fit_rlm <- eval(quote(MASS::rlm(y ~ x1 + x2, data = .con_test_d,
                                  psi = MASS::psi.bisquare)), ge)
  fit_glm <- eval(quote(glm(y ~ x1 + x2, family = .con_test_fam,
                            data = .con_test_d)), ge)
  expect_identical(environment(formula(fit_rlm)), ge)
  r_rlm <- restriktor(fit_rlm, constraints = "x1 > 0; x2 > 0")
  r_glm <- restriktor(fit_glm, constraints = "x1 > 0; x2 > 0")
  ts_boot <- function(x) attr(x$pvalue, "Ts.boot")
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  a1 <- suppressWarnings(conTestF(r_rlm, boot = "parametric", R = 15, seed = 1))
  a2 <- conTestLRT(r_glm, boot = "parametric", R = 15, seed = 1)
  b1 <- suppressWarnings(with_plan(future::multisession, 2,
                                   conTestF(r_rlm, boot = "parametric", R = 15, seed = 1)))
  b2 <- with_plan(future::multisession, 2, conTestLRT(r_glm, boot = "parametric", R = 15, seed = 1))
  expect_identical(ts_boot(b1), ts_boot(a1))
  expect_identical(ts_boot(b2), ts_boot(a2))
  expect_false(any(ts_boot(b1) == 0 & ts_boot(a1) != 0))
  # bootstrapped standard errors for the rlm fit
  set.seed(1)
  rb <- suppressWarnings(with_plan(future::multisession, 2,
                  restriktor(fit_rlm, constraints = "x1 > 0", se = "boot.standard", B = 30)))
  expect_equal(nrow(rb$bootout$t), 30L)
  expect_false(anyNA(rb$bootout$t))
})

# -----------------------------------------------------------------------------
# bootstrapD / conTestD (lavaan)
# -----------------------------------------------------------------------------

set.seed(42)
n_d <- 150
x_d <- rnorm(n_d); m_d <- 0.5 * x_d + rnorm(n_d, sd = 0.8)
y_d <- 0.4 * m_d + 0.2 * x_d + rnorm(n_d, sd = 0.7)
df_d <- data.frame(x = x_d, m = m_d, y = y_d)
model_d <- "m ~ a*x\n y ~ b*m + c*x"

test_that("conTestD under a parallel plan: reproducible and independent of workers", {
  run <- function() {
    conTestD(model = model_d, data = df_d, constraints = "a > 0; b > 0",
             type = "A", R = 30, double.bootstrap = "no", seed = 7)
  }
  r2 <- with_plan(future::multisession, 2, run()); r1 <- with_one_worker(run())
  expect_s3_class(r2, "conTestLavaan")
  expect_identical(r2$bootA, r1$bootA)
  # sequential: unchanged (one stream, as before)
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  r_seq <- conTestD(model = model_d, data = df_d, constraints = "a > 0; b > 0",
                    type = "A", R = 30, double.bootstrap = "no", seed = 7)
  expect_true(is.numeric(r_seq$bootA))
})

test_that("conTestD with the double bootstrap under a parallel plan", {
  r <- with_plan(future::multisession, 2,
                 conTestD(model = model_d, data = df_d, constraints = "a > 0",
                          type = "A", R = 10, double.bootstrap = "standard",
                          double.bootstrap.R = 10, seed = 3))
  expect_s3_class(r, "conTestLavaan")
})
