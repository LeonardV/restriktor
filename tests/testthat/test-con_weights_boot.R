# =============================================================================
# Tests: con_weights_boot (bootstrap-based chi-bar-square weights)
#
# NB: the bootstrap R values are kept low on purpose, for fast tests.
#     Use a higher tolerance where needed.
# =============================================================================

# --- Shared test data ---

# Simple 2D problem: 2 inequality restrictions, meq = 0
make_simple_2d <- function() {
  VCOV <- matrix(c(1, 0.3, 0.3, 1), 2, 2)
  Amat <- diag(2)  # x1 >= 0, x2 >= 0
  list(VCOV = VCOV, Amat = Amat, meq = 0L)
}

# 3D problem with an ordering: x1 >= x2 >= x3
make_ordering_3d <- function() {
  VCOV <- diag(3)
  Amat <- matrix(c(1, -1,  0,
                    0,  1, -1), nrow = 2, byrow = TRUE)
  list(VCOV = VCOV, Amat = Amat, meq = 0L)
}

# 3D problem with 1 equality restriction: x1 = x2, x3 >= 0
make_mixed_3d <- function() {
  VCOV <- diag(3)
  Amat <- matrix(c(1, -1, 0,
                    0,  0, 1), nrow = 2, byrow = TRUE)
  list(VCOV = VCOV, Amat = Amat, meq = 1L)
}


# --- Basic properties (1 shared computation) ---

d_2d <- make_simple_2d()
w_2d <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                          R = 5000L, chunk_size = 5000L, seed = 42)

test_that("con_weights_boot weights sum to 1", {
  expect_equal(sum(w_2d), 1, tolerance = 1e-3)
})

test_that("con_weights_boot weights are non-negative", {
  expect_true(all(w_2d >= 0))
})

test_that("con_weights_boot has the correct length (ncol(VCOV) + 1)", {
  expect_equal(length(w_2d), ncol(d_2d$VCOV) + 1)
})


# --- Attributes (reuse of w_2d) ---

test_that("con_weights_boot returns all expected attributes", {
  expect_false(is.null(attr(w_2d, "total_bootstrap_draws")))
  expect_false(is.null(attr(w_2d, "converged")))
  expect_false(is.null(attr(w_2d, "convergence_crit")))
  expect_false(is.null(attr(w_2d, "wt_bar_chunk")))
  expect_false(is.null(attr(w_2d, "chunk_size")))
  expect_false(is.null(attr(w_2d, "total_chunks")))
  expect_false(is.null(attr(w_2d, "chunk_iter")))
  expect_false(is.null(attr(w_2d, "error.idx")))
  expect_false(is.null(attr(w_2d, "mvtnorm")))
})

test_that("con_weights_boot convergence_crit attribute equals the input", {
  crit <- 0.005
  w <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                        R = 10000L, chunk_size = 5000L,
                        convergence_crit = crit, seed = 42)
  expect_equal(attr(w, "convergence_crit"), crit)
})

test_that("con_weights_boot chunk_size attribute equals the input", {
  expect_equal(attr(w_2d, "chunk_size"), 5000L)
})

test_that("con_weights_boot total_bootstrap_draws <= R", {
  expect_true(attr(w_2d, "total_bootstrap_draws") <= 5000L)
})


# --- Convergence ---

test_that("con_weights_boot converges with enough draws", {
  w <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                        R = 20000L, chunk_size = 5000L,
                        convergence_crit = 0.02, seed = 42)
  expect_true(attr(w, "converged"))
  # the stopping rule guarantees: 95% CI half-width of each weight < crit
  expect_true(1.96 * max(attr(w, "mc_se")) < 0.02)
})

test_that("con_weights_boot stops early at convergence (chunk_iter < total_chunks)", {
  skip_on_cran()
  w <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                        R = 20000L, chunk_size = 5000L,
                        convergence_crit = 0.02, seed = 42)
  # R = 20000 in chunks of 5000 allows 4 chunks. With 5000 draws the standard
  # error of a weight is at most sqrt(0.25 / 5000) = 0.007 times a small factor,
  # so the criterion of 0.02 is met before all chunks are used.
  expect_true(attr(w, "converged"))
  expect_equal(attr(w, "total_chunks"), 4)
  expect_lt(attr(w, "chunk_iter"), attr(w, "total_chunks"))
  expect_equal(attr(w, "total_bootstrap_draws"), attr(w, "chunk_iter") * 5000L)
  # a criterion that cannot be met with R draws: all chunks are used
  w_all <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                            R = 10000L, chunk_size = 5000L,
                            convergence_crit = 0.001, seed = 42)
  expect_false(attr(w_all, "converged"))
  expect_equal(attr(w_all, "chunk_iter"), attr(w_all, "total_chunks"))
  expect_equal(attr(w_all, "total_bootstrap_draws"), 10000L)
})

test_that("con_weights_boot wt_bar_chunk has the correct row names", {
  w <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                        R = 10000L, chunk_size = 5000L, seed = 42)
  chunk_mat <- attr(w, "wt_bar_chunk")
  n_chunks <- nrow(chunk_mat)
  expect_equal(rownames(chunk_mat),
               paste0("chunk_iter_", seq_len(n_chunks)))
})


# --- Reproducibility ---

test_that("con_weights_boot is reproducible with a seed", {
  w1 <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                         R = 5000L, chunk_size = 5000L, seed = 123)
  w2 <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                         R = 5000L, chunk_size = 5000L, seed = 123)
  expect_equal(as.numeric(w1), as.numeric(w2))
})

test_that("con_weights_boot differs for different seeds", {
  w1 <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                         R = 5000L, chunk_size = 5000L, seed = 1)
  w2 <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                         R = 5000L, chunk_size = 5000L, seed = 999)
  expect_false(identical(as.numeric(w1), as.numeric(w2)))
})


# --- Dimensions and meq ---

test_that("con_weights_boot works with a 3D ordering", {
  d <- make_ordering_3d()
  w <- con_weights_boot(d$VCOV, d$Amat, d$meq,
                        R = 5000L, chunk_size = 5000L, seed = 42)
  expect_equal(sum(w), 1, tolerance = 1e-3)
  expect_equal(length(w), ncol(d$VCOV) + 1)
})

test_that("con_weights_boot works with meq > 0 (mixed restrictions)", {
  d <- make_mixed_3d()
  w <- con_weights_boot(d$VCOV, d$Amat, d$meq,
                        R = 5000L, chunk_size = 5000L, seed = 42)
  expect_equal(sum(w), 1, tolerance = 1e-3)
  expect_true(all(w >= 0))
})


# --- Chunk behaviour ---

test_that("con_weights_boot with chunk_size >= R makes 1 chunk", {
  w <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                        R = 5000L, chunk_size = 5000L, seed = 42)
  expect_equal(attr(w, "total_chunks"), 1)
})

test_that("con_weights_boot with a small chunk_size gives several chunks", {
  w <- con_weights_boot(d_2d$VCOV, d_2d$Amat, d_2d$meq,
                        R = 10000L, chunk_size = 2000L, seed = 42)
  expect_equal(attr(w, "total_chunks"), 5)
})


# --- Comparison with the analytical result ---

test_that("con_weights_boot approximates the analytical weights (identity matrix)", {
  g <- 3
  VCOV <- diag(g)
  Amat <- diag(g)
  meq  <- 0L

  w_boot <- con_weights_boot(VCOV, Amat, meq,
                             R = 20000L, chunk_size = 5000L, seed = 42)
  expected <- choose(g, g:0) / 2^g  # c(1/8, 3/8, 3/8, 1/8)

  expect_equal(as.numeric(w_boot), expected, tolerance = 0.05)
})


# --- NNLS engine (dual projection) vs exact pmvnorm weights ---

# test problem: order constraints with a rough random covariance matrix
make_boot_problem <- function(g, p, seed = 3) {
  set.seed(seed)
  X <- matrix(rnorm(3 * p * p), ncol = p)
  VCOV <- crossprod(X) / (3 * p)
  Amat <- matrix(0, g, p)
  for (i in 1:g) { Amat[i, i] <- -1; Amat[i, i + 1] <- 1 }
  list(VCOV = VCOV, Amat = Amat, W = Amat %*% VCOV %*% t(Amat))
}

test_that("con_weights_boot uses the nnls engine by default", {
  expect_equal(attr(w_2d, "engine"), "nnls")
})

test_that("the nnls engine reproduces the exact pmvnorm weights (meq = 0)", {
  skip_on_cran()   # takes more than a second
  pr <- make_boot_problem(g = 5, p = 8)
  exact <- rev(restriktor:::ic_weights(pr$W, tolerance = 1e-8,
                                       ridge_constant = 1e-5))
  w <- con_weights_boot(pr$VCOV, pr$Amat, meq = 0, R = 50000L, seed = 1,
                        convergence_crit = 0, chunk_size = 50000L)
  # the boot mass is on the levels (p-g):p; compare with the exact weights
  expect_equal(tail(as.numeric(w), 6), as.numeric(exact), tolerance = 0.01)
})

test_that("the nnls engine matches the exact reduction for meq > 0", {
  skip_on_cran()   # takes more than a second
  pr <- make_boot_problem(g = 5, p = 8)
  meq <- 2
  Wred <- solve(solve(pr$W)[-(1:meq), -(1:meq)])
  exact <- rev(restriktor:::ic_weights(Wred, tolerance = 1e-8,
                                       ridge_constant = 1e-5))
  w <- con_weights_boot(pr$VCOV, pr$Amat, meq = meq, R = 50000L, seed = 1,
                        convergence_crit = 0, chunk_size = 50000L)
  # all mass on the levels (p-g):(p-meq) = 3:6
  expect_equal(sum(as.numeric(w)[4:7]), 1, tolerance = 1e-12)
  expect_equal(as.numeric(w)[4:7], as.numeric(exact), tolerance = 0.01)
})

test_that("con_weights_boot works with more constraints than parameters (g > p)", {
  set.seed(11)
  p <- 4
  X <- matrix(rnorm(3 * p * p), ncol = p)
  VCOV <- crossprod(X) / (3 * p)
  Amat <- rbind(diag(p), c(-1, 1, 0, 0), c(0, 0, -1, 1))  # 6 x 4, A V A' singular
  w <- con_weights_boot(VCOV, Amat, meq = 0, R = 20000L, seed = 1,
                        convergence_crit = 0, chunk_size = 20000L)
  expect_equal(sum(w), 1, tolerance = 1e-12)
  expect_true(all(w >= 0))
  expect_equal(length(w), p + 1)
})

test_that("rtmvnorm arguments via ... activate the quadprog engine", {
  skip_if_not_installed("tmvtnorm")
  pr <- make_boot_problem(g = 3, p = 5)
  w <- con_weights_boot(pr$VCOV, pr$Amat, meq = 0, R = 5000L, seed = 1,
                        convergence_crit = 0, chunk_size = 5000L,
                        lower = rep(-Inf, 5), upper = rep(Inf, 5))
  expect_equal(attr(w, "engine"), "quadprog")
  expect_true(all(c("lower", "upper") %in% names(attr(w, "mvtnorm"))))
  expect_equal(sum(w), 1, tolerance = 1e-12)
})

test_that("con_weights_boot accepts a vector as 1 constraint", {
  W <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  w <- con_weights_boot(W, rbind(c(0, 1)), meq = 0L, R = 20000L, seed = 1)
  # 1 constraint: weights (0, 0.5, 0.5)
  expect_equal(as.numeric(w), c(0, 0.5, 0.5), tolerance = 0.02)
})

test_that("meq == number of rows: all mass on level p - meq", {
  pr <- make_boot_problem(g = 5, p = 8)
  Amat <- pr$Amat[1:2, ]
  w <- con_weights_boot(pr$VCOV, Amat, meq = 2, R = 5000L, seed = 1,
                        chunk_size = 5000L)
  expect_equal(as.numeric(w[8 - 2 + 1]), 1)
  expect_equal(sum(w), 1)
})


# --- Input validation ---

test_that("con_weights_boot validates the input", {
  pr <- make_boot_problem(g = 3, p = 5)
  # non-square or non-symmetric VCOV
  expect_error(con_weights_boot(pr$VCOV[, 1:3], pr$Amat, meq = 0),
               "square")
  V_asym <- pr$VCOV; V_asym[1, 2] <- V_asym[1, 2] + 1
  expect_error(con_weights_boot(V_asym, pr$Amat, meq = 0), "symmetric")
  # VCOV that is not positive definite
  V_npd <- pr$VCOV; V_npd[1, 1] <- -1
  expect_error(con_weights_boot(V_npd, pr$Amat, meq = 0), "positive definite")
  # number of columns of Amat
  expect_error(con_weights_boot(pr$VCOV, pr$Amat[, 1:3], meq = 0),
               "ncol")
  # meq out of range
  expect_error(con_weights_boot(pr$VCOV, pr$Amat, meq = -1), "meq")
  expect_error(con_weights_boot(pr$VCOV, pr$Amat, meq = 4), "meq")
  # invalid R / chunk_size / convergence_crit
  expect_error(con_weights_boot(pr$VCOV, pr$Amat, meq = 0, R = 0), "R must")
  expect_error(con_weights_boot(pr$VCOV, pr$Amat, meq = 0, R = NA), "R must")
  expect_error(con_weights_boot(pr$VCOV, pr$Amat, meq = 0, R = 1e10), "R must")
  expect_error(con_weights_boot(pr$VCOV, pr$Amat, meq = 0, chunk_size = 0),
               "chunk_size")
  expect_error(con_weights_boot(pr$VCOV, pr$Amat, meq = 0,
                                convergence_crit = -1), "convergence_crit")
})

test_that("linearly dependent equality constraints give an error", {
  pr <- make_boot_problem(g = 5, p = 8)
  Amat <- rbind(pr$Amat[1, ], pr$Amat[1, ], pr$Amat[3:5, ])  # row 1 twice
  expect_error(con_weights_boot(pr$VCOV, Amat, meq = 2, R = 5000L, seed = 1),
               "linearly dependent")
})


# --- SE-based stopping rule ---

test_that("the mc_se attribute is present and plausible", {
  pr <- make_boot_problem(g = 5, p = 8)
  w <- con_weights_boot(pr$VCOV, pr$Amat, meq = 0, R = 20000L, seed = 1,
                        convergence_crit = 0, chunk_size = 20000L)
  se <- attr(w, "mc_se")
  expect_equal(length(se), length(w))
  expect_true(all(is.finite(se)) && all(se >= 0))
  # the MC error with 20000 draws should be well below 0.01
  expect_true(max(se) < 0.01)
})

test_that("the stopping rule bounds the actual error (comparison with the exact weights)", {
  skip_on_cran()   # takes more than a second
  pr <- make_boot_problem(g = 5, p = 8)
  exact <- rev(restriktor:::ic_weights(pr$W, tolerance = 1e-8,
                                       ridge_constant = 1e-5))
  crit <- 0.01
  w <- con_weights_boot(pr$VCOV, pr$Amat, meq = 0, R = 1e5L, seed = 7,
                        convergence_crit = crit, chunk_size = 5000L)
  expect_true(attr(w, "converged"))
  # the error of each weight should (at the ~95% level) be below crit;
  # allow some margin for the remaining 5%
  expect_true(max(abs(tail(as.numeric(w), 6) - exact)) < 1.5 * crit)
})
