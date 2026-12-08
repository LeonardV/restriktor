# Parallel computing via the 'future' framework (con_parallel.R): bootstrap
# p-values (conTest/iht), bootstrap standard errors (se = "boot.*"),
# bootstrapD()/conTestD(), and the removed arguments 'parallel', 'ncpus' and
# 'cl'. The plans are real (multisession and, where available, multicore).

skip_if_not_installed("future")
skip_if_not_installed("future.apply")

# run 'expr' under a future plan; the previous plan is restored afterwards
with_plan <- function(strategy, workers, expr) {
  old <- future::plan(strategy, workers = workers)
  on.exit(future::plan(old), add = TRUE)
  force(expr)
}
has_multicore <- function() {
  # (supportsMulticore() via future, which re-exports it from parallelly, so
  # that the tests do not depend on parallelly directly)
  .Platform$OS.type != "windows" &&
    isTRUE(tryCatch(future::supportsMulticore(), error = function(e) FALSE))
}

set.seed(10)
df_fu <- data.frame(g = gl(3, 20))
df_fu$y <- rnorm(60, mean = rep(c(0, 0.3, 0.6), each = 20))
fit_fu <- lm(y ~ -1 + g, data = df_fu)
con_fu <- "g1 < g2 < g3"

# -----------------------------------------------------------------------------
# con_lapply()
# -----------------------------------------------------------------------------

test_that("con_lapply() is lapply() under the sequential plan", {
  future::plan(future::sequential)
  set.seed(1); a <- con_lapply(1:5, function(i) runif(1))
  set.seed(1); b <- lapply(1:5, function(i) runif(1))
  expect_identical(a, b)
})

test_that("con_lapply() under a parallel plan: reproducible, independent of workers and plan type", {
  f <- function(i) c(i, runif(1))
  set.seed(1); a <- with_plan(future::multisession, 2, con_lapply(1:6, f))
  set.seed(1); b <- with_plan(future::multisession, 3, con_lapply(1:6, f))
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
  fit <- restriktor(fit_fu, constraints = con_fu)
  ts_boot <- function(x) attr(x$pvalue, "Ts.boot")
  for (bt in c("parametric", "model.based")) {
    future::plan(future::sequential)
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
  set.seed(9); b <- with_plan(future::multisession, 3,
                              conTestF(fit, boot = "parametric", R = 20, seed = NULL))
  expect_identical(ts_boot(a), ts_boot(b))
  # iht() (the same as conTest() for a fitted model)
  p_iht <- with_plan(future::multisession, 2,
                     iht(fit, test = "F", boot = "parametric", R = 40, seed = 1))
  expect_true(is.list(p_iht))
})

test_that("bootstrap p-values for glm and rlm work under a parallel plan", {
  set.seed(3)
  d <- data.frame(x1 = rnorm(80), x2 = rnorm(80))
  d$y <- 0.2 + 0.3 * d$x1 + 0.1 * d$x2 + rnorm(80)
  fit_glm <- restriktor(glm(y ~ x1 + x2, family = gaussian, data = d),
                        constraints = "x1 > 0; x2 > 0")
  future::plan(future::sequential)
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

test_that("con_boot_future() under the sequential plan is one boot::boot() call, as before", {
  future::plan(future::sequential)
  f <- function(d, i) c(mean(d[i]), sd(d[i]))
  x <- rnorm(25)
  set.seed(5); a <- con_boot_future(x, f, R = 30)
  set.seed(5); b <- boot::boot(x, f, R = 30)
  expect_identical(a$t, b$t)
  expect_identical(a$t0, b$t0)
})

test_that("se = 'boot.*' under a parallel plan: a complete boot object, reproducible", {
  for (se in c("boot.standard", "boot.model.based")) {
    set.seed(5)
    r2 <- with_plan(future::multisession, 2,
                    restriktor(fit_fu, constraints = con_fu, se = se, B = 50))
    set.seed(5)
    r3 <- with_plan(future::multisession, 3,
                    restriktor(fit_fu, constraints = con_fu, se = se, B = 50))
    expect_s3_class(r2$bootout, "boot")
    expect_equal(r2$bootout$R, 50, info = se)
    expect_equal(nrow(r2$bootout$t), 50L, info = se)
    expect_false(anyNA(r2$bootout$t))
    # the same for 2 and 3 workers (fixed chunks, one stream per chunk)
    expect_identical(r2$bootout$t, r3$bootout$t, info = se)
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
  future::plan(future::sequential)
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

test_that("con_freeze_call() keeps the results and evaluates the arguments", {
  fam <- gaussian()
  d <- df_fu
  fit <- glm(y ~ g, family = fam, data = d)
  fz <- con_freeze_call(fit)
  expect_true(inherits(fz$call$family, "family"))
  expect_identical(fz$call[[1L]], quote(stats::glm))
  expect_equal(coef(eval(fz$call)), coef(fit))
})

test_that("RNG kind 'Rounding': no warning per bootstrap draw", {
  old_kind <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old_kind)), add = TRUE)
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  fit <- restriktor(fit_fu, constraints = con_fu)
  n_warn <- 0L
  withCallingHandlers(
    conTestF(fit, boot = "model.based", R = 15, seed = 7),
    warning = function(w) { n_warn <<- n_warn + 1L; invokeRestart("muffleWarning") })
  expect_equal(n_warn, 0L)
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
  run <- function(workers) {
    with_plan(future::multisession, workers,
              conTestD(model = model_d, data = df_d, constraints = "a > 0; b > 0",
                       type = "A", R = 30, double.bootstrap = "no", seed = 7))
  }
  r2 <- run(2); r3 <- run(3)
  expect_s3_class(r2, "conTestLavaan")
  expect_identical(r2$bootA, r3$bootA)
  # sequential: unchanged (one stream, as before)
  future::plan(future::sequential)
  r_seq <- conTestD(model = model_d, data = df_d, constraints = "a > 0; b > 0",
                    type = "A", R = 30, double.bootstrap = "no", seed = 7)
  expect_true(is.numeric(r_seq$bootA))
})

test_that("bootstrapD: misspelled arguments give an error", {
  fit_h1 <- lavaan::sem(model_d, data = df_d)
  expect_error(bootstrapD(h0 = fit_h1, h1 = fit_h1, constraints = "a > 0", R = 3,
                          double.boostrap = "standard"),
               "unused argument.*double.boostrap")
})

test_that("conTestD with the double bootstrap under a parallel plan", {
  r <- with_plan(future::multisession, 2,
                 conTestD(model = model_d, data = df_d, constraints = "a > 0",
                          type = "A", R = 10, double.bootstrap = "standard",
                          double.bootstrap.R = 10, seed = 3))
  expect_s3_class(r, "conTestLavaan")
})

# -----------------------------------------------------------------------------
# removed arguments 'parallel', 'ncpus' and 'cl'
# -----------------------------------------------------------------------------

test_that("the removed arguments give a warning and are ignored", {
  future::plan(future::sequential)
  msg <- "no longer exist and are ignored.*future::plan"
  r0 <- restriktor(fit_fu, constraints = con_fu)
  expect_warning(r1 <- restriktor(fit_fu, constraints = con_fu, ncpus = 2), msg)
  expect_equal(coef(r1), coef(r0))
  expect_warning(restriktor(fit_fu, constraints = con_fu, parallel = "snow",
                            ncpus = 2, cl = NULL), "'parallel', 'ncpus', 'cl'")
  expect_warning(conLM.lm(fit_fu, constraints = con_fu, parallel = "multicore"), msg)
  # exactly one warning (not one per internal call)
  w <- 0L
  withCallingHandlers(
    conTest(fit_fu, constraints = con_fu, boot = "parametric", R = 10, ncpus = 2),
    warning = function(cnd) {
      if (grepl("no longer exist", conditionMessage(cnd))) w <<- w + 1L
      invokeRestart("muffleWarning")
    })
  expect_equal(w, 1L)
  expect_warning(conTestF(r0, boot = "parametric", R = 10, parallel = "snow"), msg)
  expect_warning(iht(r0, test = "F", ncpus = 2), msg)
  w <- 0L
  withCallingHandlers(
    conTest_summary(r0, test = "F", parallel = "no"),
    warning = function(cnd) {
      if (grepl("no longer exist", conditionMessage(cnd))) w <<- w + 1L
      invokeRestart("muffleWarning")
    })
  expect_equal(w, 1L)
  expect_warning(goric(fit_fu, hypotheses = list(H1 = con_fu), ncpus = 2), msg)
  expect_warning(conTestD(model = model_d, data = df_d, constraints = "a > 0",
                          R = 5, double.bootstrap = "no", parallel = "multicore"),
                 msg)
})

future::plan(future::sequential)
