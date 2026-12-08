# =============================================================================
# Tests: penalty_goric and penalty_complement_goric
# =============================================================================

# --- penalty_goric ---

test_that("penalty_goric with the boot method", {
  p <- 3
  Amat <- diag(p)
  LP <- c(0.1, 0.3, 0.4, 0.2)  # weights for 0:p restrictions
  attr(LP, "method") <- "boot"
  
  result <- restriktor:::penalty_goric(Amat, meq = 0L, LP, correction = FALSE)
  
  # PT = 1 + sum(0:p * LP) = 1 + (0*0.1 + 1*0.3 + 2*0.4 + 3*0.2) = 1 + 1.7 = 2.7
  expected <- 1 + sum(0:p * LP)
  expect_equal(result, expected, tolerance = 1e-10)
})

test_that("penalty_goric with the pmvnorm method and restrictions", {
  p <- 4
  q1 <- 2  # inequality restrictions
  q2 <- 0  # equality restrictions
  Amat <- matrix(0, nrow = q1, ncol = p)
  Amat[1, 1] <- 1
  Amat[2, 2] <- 1
  
  LP <- c(0.3, 0.5, 0.2)  # weights for min_col:max_col
  attr(LP, "method") <- "pmvnorm"
  
  result <- restriktor:::penalty_goric(Amat, meq = q2, LP, correction = FALSE)
  
  min_col <- p - nrow(Amat)  # 4 - 2 = 2
  max_col <- p - q2           # 4 - 0 = 4
  expected <- 1 + sum(min_col:max_col * LP)
  expect_equal(result, expected, tolerance = 1e-10)
})

test_that("penalty_goric with the small-sample correction", {
  p <- 3
  Amat <- matrix(0, nrow = 1, ncol = p)
  LP <- rep(1 / (p + 1), p + 1)
  attr(LP, "method") <- "boot"
  N <- 100
  
  result <- restriktor:::penalty_goric(Amat, meq = 0L, LP, 
                                        correction = TRUE, 
                                        sample.nobs = N)
  
  # With the correction: the result must be > the standard penalty
  result_no_corr <- restriktor:::penalty_goric(Amat, meq = 0L, LP, 
                                                correction = FALSE)
  expect_true(result > result_no_corr)
})


# --- penalty_complement_goric ---

test_that("penalty_complement_goric computes the correct complement penalty (goric)", {
  p <- 3
  Amat <- diag(p)
  meq <- 0L
  
  wt.bar <- c(0.1, 0.3, 0.4, 0.2)
  attr(wt.bar, "method") <- "pmvnorm"
  
  result <- restriktor:::penalty_complement_goric(Amat, meq, type = "goric",
                                                   wt.bar = wt.bar)
  
  # PTc = 1 + p - wt.bar[last] * q1, with q1 = rank(Amat) - meq
  q1 <- qr(Amat)$rank - meq  # 3
  expected <- 1 + p - wt.bar[length(wt.bar)] * q1
  expect_equal(result, expected, tolerance = 1e-10)
})

test_that("penalty_complement_goric gorica subtracts 1", {
  p <- 3
  Amat <- diag(p)
  meq <- 0L
  
  wt.bar <- c(0.1, 0.3, 0.4, 0.2)
  attr(wt.bar, "method") <- "pmvnorm"
  
  result_goric  <- restriktor:::penalty_complement_goric(Amat, meq, 
                                                          type = "goric", 
                                                          wt.bar = wt.bar)
  result_gorica <- restriktor:::penalty_complement_goric(Amat, meq, 
                                                          type = "gorica", 
                                                          wt.bar = wt.bar)
  
  # gorica = goric - 1
  expect_equal(result_gorica, result_goric - 1, tolerance = 1e-10)
})

test_that("complement of a hypothesis with an equality equals the unconstrained hypothesis", {
  est <- c(a = .5, b = .3, c = .1)
  V <- diag(.01, 3); dimnames(V) <- list(names(est), names(est))
  for (ty in c("gorica", "goricac")) {
    rc <- goric(est, VCOV = V, hypotheses = list(H1 = "a = b > c"), comparison = "complement",
                type = ty, sample_nobs = 50, nr_nuis_param = 0)$result
    ru <- goric(est, VCOV = V, hypotheses = list(H1 = "a = b > c"), comparison = "unconstrained",
                type = ty, sample_nobs = 50, nr_nuis_param = 0)$result
    expect_equal(rc$loglik[2], ru$loglik[2])
    expect_equal(rc$penalty[2], ru$penalty[2])
  }
  # range restrictions are not equalities: the complement keeps its own penalty
  rr <- goric(est, VCOV = V, hypotheses = list(H1 = "-1 < a < 1; b > c"),
              comparison = "complement", type = "gorica")$result
  expect_lt(rr$penalty[2], 3)
})

test_that("a specified sample_nobs is used for all GORICC penalties of a fitted model", {
  set.seed(10)
  d <- data.frame(g = factor(rep(1:3, each = 10)))
  d$y <- c(0, .4, .8)[d$g] + rnorm(30)
  fit <- lm(y ~ -1 + g, d)
  r <- suppressMessages(goric(fit, hypotheses = list(H1 = "g1 < g2 < g3"), type = "goricc",
                              sample_nobs = 300))
  expect_equal(r$sample_nobs, 300)
  LP <- r$objectList$H1$wt.bar
  spt <- restriktor:::small_sample_PT
  expect_equal(r$result$penalty[1], sum(LP * spt(1:3, 300, 1)))
  expect_equal(r$result$penalty[2],
               unname(LP[3] * spt(1, 300, 1) + (1 - LP[3]) * spt(3, 300, 1)))
  expect_message(goric(fit, hypotheses = list(H1 = "g1 < g2 < g3"), type = "goricc",
                       sample_nobs = 300), "specified value is used for the penalties")
  # without sample_nobs: the model's N
  r0 <- goric(fit, hypotheses = list(H1 = "g1 < g2 < g3"), type = "goricc")
  expect_equal(r0$sample_nobs, 30)
  expect_equal(r0$result$penalty[1], sum(LP * spt(1:3, 30, 1)))
})

test_that("complement of a hypothesis with equality and inequality: comparison set to unconstrained", {
  est <- c(a = .5, b = .3, c = .1)
  V <- diag(.01, 3); dimnames(V) <- list(names(est), names(est))
  expect_message(r <- goric(est, VCOV = V, hypotheses = list(H1 = "a = b > c"),
                            comparison = "complement", type = "gorica"),
                 "at least one equality")
  expect_equal(as.character(r$result$model), c("H1", "unconstrained"))
})


# --- tests moved here from the former fix-round test files -------------------

# --- A3: small-sample correction ------------------------------------------------

test_that("A3: goricc with a too small sample gives a clear error", {
  set.seed(1)
  d_small   <- data.frame(y = rnorm(6), x1 = rnorm(6), x2 = rnorm(6), x3 = rnorm(6))
  fit_small <- lm(y ~ x1 + x2 + x3, data = d_small) # N = 6, p = 4: N - p - 2 = 0
  expect_error(goric(fit_small, hypotheses = list(H1 = "x1 > 0"), type = "goricc"),
               "restriktor ERROR: The sample size is too small")
  expect_error(summary(restriktor(fit_small, constraints = "x1 > 0"), goric = "goricc"),
               "restriktor ERROR: The sample size is too small")
  # negative denominator (N - p - 2 < 0)
  expect_error(small_sample_PT(4, N = 5), "too small")
  # the general (n_nuis != 1) and the multivariate version
  expect_error(small_sample_PT(3, N = 6, n_nuis = 2), "too small")
  expect_error(small_sample_PT(4, N = 5, n_nuis = 3, n_resp = 2), "too small")
  # large enough: the usual value
  expect_equal(small_sample_PT(2, N = 20), 20 * 3 / 16)
  # the uncorrected versions still work for the small sample
  expect_s3_class(goric(fit_small, hypotheses = list(H1 = "x1 > 0"), type = "goric"), "con_goric")
})


# --- complement: log-likelihood based on the original constraints ---------------

test_that("range restrictions: the complement's penalty is lower than the unconstrained one", {
  est <- c(b1 = .3, b2 = .1)
  fc <- goric(est, VCOV = diag(2) * .01, hypotheses = list(H1 = "-0.2 < b1 < 0.5; b2 > 0"))
  fu <- goric(est, VCOV = diag(2) * .01, hypotheses = list(H1 = "-0.2 < b1 < 0.5; b2 > 0"),
              comparison = "unconstrained")
  expect_lt(fc$result$penalty[2], fu$result$penalty[2])
  # the complement's log-likelihood is the maximum outside the region of H1:
  # here at b2 = 0 (b1 stays at its estimate), so loglik(H1) - 0.5 * .1^2 / .01
  expect_equal(fc$result$loglik[2], fc$result$loglik[1] - 0.5, tolerance = 1e-6)
})
