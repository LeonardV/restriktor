# Bootstrap computations without a parallel plan: bootstrap p-values
# (conTest/iht), bootstrap standard errors (se = "boot.*"), the helpers of
# con_parallel.R under the sequential plan, and the removed arguments
# 'parallel', 'ncpus' and 'cl'. These tests do not need the 'future' package
# (the same computations under a parallel plan are tested in test-future.R).

set.seed(10)
df_fu <- data.frame(g = gl(3, 20))
df_fu$y <- rnorm(60, mean = rep(c(0, 0.3, 0.6), each = 20))
fit_fu <- lm(y ~ -1 + g, data = df_fu)
con_fu <- "g1 < g2 < g3"

set.seed(42)
n_d <- 150
x_d <- rnorm(n_d); m_d <- 0.5 * x_d + rnorm(n_d, sd = 0.8)
y_d <- 0.4 * m_d + 0.2 * x_d + rnorm(n_d, sd = 0.7)
df_d <- data.frame(x = x_d, m = m_d, y = y_d)
model_d <- "m ~ a*x\n y ~ b*m + c*x"

# -----------------------------------------------------------------------------
# con_lapply(), con_boot_future() and con_freeze_call() (sequential)
# -----------------------------------------------------------------------------

test_that("con_lapply() is lapply() under the sequential plan", {
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  set.seed(1); a <- con_lapply(1:5, function(i) runif(1))
  set.seed(1); b <- lapply(1:5, function(i) runif(1))
  expect_identical(a, b)
})

test_that("con_boot_future() under the sequential plan is one boot::boot() call, as before", {
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  f <- function(d, i) c(mean(d[i]), sd(d[i]))
  x <- rnorm(25)
  set.seed(5); a <- con_boot_future(x, f, R = 30)
  set.seed(5); b <- boot::boot(x, f, R = 30)
  expect_identical(a$t, b$t)
  expect_identical(a$t0, b$t0)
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

# -----------------------------------------------------------------------------
# bootstrap p-values and standard errors (sequential)
# -----------------------------------------------------------------------------

test_that("bootstrap p-values (lm): reproducible with a seed; p-value from the bootstrap statistics", {
  skip_on_cran()
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  fit <- restriktor(fit_fu, constraints = con_fu)
  ts_boot <- function(x) attr(x$pvalue, "Ts.boot")
  for (bt in c("parametric", "model.based")) {
    for (tp in c("A", "B")) {
      info <- paste(bt, tp)
      p1 <- conTestF(fit, type = tp, boot = bt, R = 20, seed = 1)
      p2 <- conTestF(fit, type = tp, boot = bt, R = 20, seed = 1)
      p3 <- conTestF(fit, type = tp, boot = bt, R = 20, seed = 2)
      # the same draws with the same seed, other draws with another seed
      expect_length(ts_boot(p1), 20)
      expect_identical(ts_boot(p1), ts_boot(p2), info = info)
      expect_false(identical(ts_boot(p1), ts_boot(p3)), info = info)
      # the statistic is that of the test without the bootstrap, and the
      # p-value is the share of the bootstrap statistics that is at least as large
      expect_equal(p1$Ts, conTestF(fit, type = tp)$Ts, tolerance = 1e-10, info = info)
      expect_equal(as.numeric(p1$pvalue), (1 + sum(ts_boot(p1) >= p1$Ts)) / (1 + length(ts_boot(p1))), tolerance = 1e-12, info = info)
    }
  }
})

test_that("bootstrap p-values (lm) estimate the F-bar p-values", {
  skip_on_cran()   # 4 x 199 bootstrap draws (about 4 seconds)
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  fit <- restriktor(fit_fu, constraints = con_fu)
  R <- 199
  for (bt in c("parametric", "model.based")) {
    for (tp in c("A", "B")) {
      # normal errors: the bootstrap p-value estimates the F-bar p-value (about
      # 0.0001 for type A and 0.18 for type B), with a Monte Carlo standard
      # error of sqrt(p * (1 - p) / R); 4 standard errors (and at least 0.02,
      # for the p-value close to 0)
      p <- as.numeric(conTestF(fit, type = tp)$pvalue)
      p_boot <- as.numeric(conTestF(fit, type = tp, boot = bt, R = R, seed = 1)$pvalue)
      expect_lt(abs(p_boot - p), max(0.02, 4 * sqrt(p * (1 - p) / R)), label = paste(bt, tp))
    }
  }
})

test_that("bootstrap p-values (glm, rlm): reproducible with a seed", {
  skip_on_cran()   # takes more than a second
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  set.seed(3)
  d <- data.frame(x1 = rnorm(80), x2 = rnorm(80))
  d$y <- 0.2 + 0.3 * d$x1 + 0.1 * d$x2 + rnorm(80)
  d$y2 <- 1 + 0.5 * d$x1 + rnorm(80)
  fit_glm <- restriktor(glm(y ~ x1 + x2, family = gaussian, data = d),
                        constraints = "x1 > 0; x2 > 0")
  fit_rlm <- restriktor(MASS::rlm(y2 ~ x1 + x2, data = d, psi = MASS::psi.bisquare),
                        constraints = "x1 > 0")
  ts_boot <- function(x) attr(x$pvalue, "Ts.boot")
  a <- conTestLRT(fit_glm, boot = "parametric", R = 30, seed = 2)
  b <- conTestLRT(fit_glm, boot = "parametric", R = 30, seed = 2)
  expect_length(ts_boot(a), 30)
  expect_identical(ts_boot(a), ts_boot(b))
  expect_true(all(ts_boot(a) >= -1e-8))
  expect_equal(as.numeric(a$pvalue), (1 + sum(ts_boot(a) >= a$Ts)) / (1 + length(ts_boot(a))), tolerance = 1e-12)
  a <- conTestF(fit_rlm, boot = "parametric", R = 30, seed = 2)
  b <- conTestF(fit_rlm, boot = "parametric", R = 30, seed = 2)
  expect_length(ts_boot(a), 30)
  expect_identical(ts_boot(a), ts_boot(b))
  expect_equal(as.numeric(a$pvalue), (1 + sum(ts_boot(a) >= a$Ts)) / (1 + length(ts_boot(a))), tolerance = 1e-12)
})

test_that("se = 'boot.*': a complete boot object, reproducible, close to the standard errors of the model", {
  skip_on_cran()   # takes more than a second
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
  se_model <- summary(restriktor(fit_fu, constraints = con_fu))$coefficients[, "Std. Error"]
  B <- 100
  for (se in c("boot.standard", "boot.model.based")) {
    r1 <- restriktor(fit_fu, constraints = con_fu, se = se, B = B, seed = 5)
    r2 <- restriktor(fit_fu, constraints = con_fu, se = se, B = B, seed = 5)
    expect_s3_class(r1$bootout, "boot")
    expect_equal(r1$bootout$R, B, info = se)
    expect_equal(dim(r1$bootout$t), c(B, 3L), info = se)
    expect_false(anyNA(r1$bootout$t))
    expect_identical(r1$bootout$t, r2$bootout$t, info = se)
    # every draw satisfies the restrictions g1 <= g2 <= g3
    expect_true(all(apply(r1$bootout$t, 1, function(b) all(diff(b) >= -1e-8))), info = se)
    # the standard errors are the standard deviations of the draws ...
    s <- summary(r1)
    expect_equal(unname(s$coefficients[, "Std. Error"]), apply(r1$bootout$t, 2, sd),
                 tolerance = 1e-10, info = se)
    # ... and estimate the model-based standard errors (homoskedastic normal
    # errors): the relative standard error of a standard deviation based on
    # B draws is about 1 / sqrt(2 * B) = 7%, so within 15% (2 standard errors)
    expect_equal(unname(s$coefficients[, "Std. Error"]), unname(se_model),
                 tolerance = 0.15, info = se)
  }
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

test_that("bootstrapD: misspelled arguments give an error", {
  fit_h1 <- lavaan::sem(model_d, data = df_d)
  expect_error(bootstrapD(h0 = fit_h1, h1 = fit_h1, constraints = "a > 0", R = 3,
                          double.boostrap = "standard"),
               "unused argument.*double.boostrap")
})

# -----------------------------------------------------------------------------
# removed arguments 'parallel', 'ncpus' and 'cl'
# -----------------------------------------------------------------------------

test_that("the removed arguments give a warning and are ignored", {
  skip_on_cran()
  old_plan <- set_sequential_plan()
  on.exit(restore_plan(old_plan), add = TRUE)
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
