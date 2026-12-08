# =============================================================================
# Tests: penalty_goric en penalty_complement_goric
# =============================================================================
# Zorg dat vereiste imports beschikbaar zijn in het huidige library-pad
# for (pkg in c("lavaan", "mvtnorm", "tmvtnorm", "quadprog", "norm")) {
#   if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
# }

# # Laad het restriktor package vanuit broncode
# setwd("/Workspace/Users/l.vanbrabant@ggdwestbrabant.nl/restriktor")
# devtools::load_all(".")

# --- penalty_goric ---

test_that("penalty_goric met boot methode", {
  p <- 3
  Amat <- diag(p)
  LP <- c(0.1, 0.3, 0.4, 0.2)  # gewichten voor 0:p restricties
  attr(LP, "method") <- "boot"
  
  result <- restriktor:::penalty_goric(Amat, meq = 0L, LP, correction = FALSE)
  
  # PT = 1 + sum(0:p * LP) = 1 + (0*0.1 + 1*0.3 + 2*0.4 + 3*0.2) = 1 + 1.7 = 2.7
  expected <- 1 + sum(0:p * LP)
  expect_equal(result, expected, tolerance = 1e-10)
})

test_that("penalty_goric met pmvnorm methode en restricties", {
  p <- 4
  q1 <- 2  # ongelijkheidsrestricties
  q2 <- 0  # gelijkheidsrestricties
  Amat <- matrix(0, nrow = q1, ncol = p)
  Amat[1, 1] <- 1
  Amat[2, 2] <- 1
  
  LP <- c(0.3, 0.5, 0.2)  # gewichten voor min_col:max_col
  attr(LP, "method") <- "pmvnorm"
  
  result <- restriktor:::penalty_goric(Amat, meq = q2, LP, correction = FALSE)
  
  min_col <- p - nrow(Amat)  # 4 - 2 = 2
  max_col <- p - q2           # 4 - 0 = 4
  expected <- 1 + sum(min_col:max_col * LP)
  expect_equal(result, expected, tolerance = 1e-10)
})

test_that("penalty_goric met small sample correctie", {
  p <- 3
  Amat <- matrix(0, nrow = 1, ncol = p)
  LP <- rep(1 / (p + 1), p + 1)
  attr(LP, "method") <- "boot"
  N <- 100
  
  result <- restriktor:::penalty_goric(Amat, meq = 0L, LP, 
                                        correction = TRUE, 
                                        sample.nobs = N)
  
  # Met correctie: resultaat moet > standaard penalty zijn
  result_no_corr <- restriktor:::penalty_goric(Amat, meq = 0L, LP, 
                                                correction = FALSE)
  expect_true(result > result_no_corr)
})


# --- penalty_complement_goric ---

test_that("penalty_complement_goric berekent correcte complementpenalty (goric)", {
  p <- 3
  Amat <- diag(p)
  meq <- 0L
  
  wt.bar <- c(0.1, 0.3, 0.4, 0.2)
  attr(wt.bar, "method") <- "pmvnorm"
  
  result <- restriktor:::penalty_complement_goric(Amat, meq, type = "goric",
                                                   wt.bar = wt.bar)
  
  # PTc = 1 + p - wt.bar[last] * q1, met q1 = rank(Amat) - meq
  q1 <- qr(Amat)$rank - meq  # 3
  expected <- 1 + p - wt.bar[length(wt.bar)] * q1
  expect_equal(result, expected, tolerance = 1e-10)
})

test_that("penalty_complement_goric gorica trekt 1 af", {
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
