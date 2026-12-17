# solve.QP() with a restriktor error message when the restrictions cannot hold
# simultaneously (e.g., 'x1 > 2; x1 < 1' or 'x1 == 0; 2*x1 > 2'), instead of
# the bare quadprog error. Restrictions on exactly the same (or the opposite)
# row are already detected in remove_redundant_constraints(); this catches the
# remaining cases. The original quadprog text is kept in the message, since
# it is matched elsewhere (see fit_hypothesis()).
# Linearly dependent equality restrictions (e.g., 'a - b = 0.2' next to 
# '0.1*a - 0.1*b = 0.02', or all rows of 'a < b; b < c; a < c' set to 
# equalities, as in the type A test) made solve.QP() report 'constraints are
# inconsistent' through rounding, depending on the rhs. If the equality rows
# are not of full row rank, they are first reduced to a basis (see 
# con_qp_reduce_eq()); the Lagrange multipliers and the active set are 
# returned for all original rows (zero multipliers for the dropped rows,
# which are active). With equality rows of full row rank nothing changes.
solve_QP_restriktor <- function(Dmat, dvec, Amat, bvec, meq = 0, 
                                factorized = FALSE) {
  red <- con_qp_reduce_eq(Amat, bvec, meq)
  tryCatch({
    if (is.null(red)) {
      solve.QP(Dmat = Dmat, dvec = dvec, Amat = Amat, bvec = bvec, meq = meq,
               factorized = factorized)
    } else {
      out <- solve.QP(Dmat = Dmat, dvec = dvec, Amat = Amat[, red$keep, drop = FALSE],
                      bvec = bvec[red$keep], meq = red$meq, factorized = factorized)
      lagr <- numeric(ncol(Amat))
      lagr[red$keep] <- out$Lagrangian
      out$Lagrangian <- lagr
      iact <- if (length(out$iact) == 1L && out$iact[1] == 0L) integer(0) else red$keep[out$iact]
      out$iact <- sort(unique(c(iact, red$dropped)))
      out
    }
  }, error = function(e) {
    if (grepl("constraints are inconsistent", conditionMessage(e), fixed = TRUE)) {
      stop("\nrestriktor ERROR: The constraints are conflicting (i.e., there are no ",
           "parameter values for which all restrictions hold simultaneously; ",
           "quadprog: constraints are inconsistent, no solution!). ",
           "Please check the restrictions.", call. = FALSE)
    }
    stop(e)
  })
}

# The equality rows (the first meq columns of Amat, in the solve.QP() layout
# with one constraint per column) reduced to a basis. Returns NULL if nothing
# has to be reduced (meq < 2, full rank) or if the dependent equality 
# restrictions conflict with the others (then solve.QP() gives the error).
# Rank and consistency are judged on rows of unit length (with their rhs), 
# with a tolerance close to the machine precision, as in 
# goric_CI_reduce_constraints() (on the rescaled parameter scale of the 
# solvers, rows that are exactly dependent can differ by about 1e-11, e.g., 
# for predictors on scales 1e-2 and 1e4, so a stricter tolerance fails).
con_qp_reduce_eq <- function(Amat, bvec, meq, tol = 1e-10) {
  meq <- as.integer(meq)
  if (is.na(meq) || meq < 2L) return(NULL)
  Amat <- as.matrix(Amat)
  E  <- t(Amat[, seq_len(meq), drop = FALSE])
  be <- as.numeric(bvec)[seq_len(meq)]
  rn <- sqrt(rowSums(E^2))
  if (any(!is.finite(rn)) || any(!is.finite(be))) return(NULL)
  zero <- rn == 0
  En <- E / ifelse(zero, 1, rn); bn <- be / ifelse(zero, 1, rn)
  # a row of zeros with rhs 0 holds trivially; with another rhs it conflicts
  if (any(zero & bn != 0)) return(NULL)
  nz <- which(!zero)
  q <- qr(t(En[nz, , drop = FALSE]), tol = tol)
  if (q$rank == length(nz) && !any(zero)) return(NULL)
  bas <- sort(nz[q$pivot[seq_len(q$rank)]])
  dep <- setdiff(nz, bas)
  B <- En[bas, , drop = FALSE]
  for (i in dep) {
    lam <- qr.solve(t(B), En[i, ], tol = tol)
    if (max(abs(drop(t(B) %*% lam) - En[i, ])) > 100 * tol ||
        abs(sum(lam * bn[bas]) - bn[i]) > 100 * tol * max(1, abs(bn[i]))) {
      return(NULL)
    }
  }
  dropped <- sort(c(dep, which(zero)))
  keep <- c(bas, if (ncol(Amat) > meq) (meq + 1L):ncol(Amat))
  list(keep = keep, meq = length(bas), dropped = dropped)
}

#REF: Zheng, S., Guo, J. Shi, N.Z, Tian, G.L (2012). Likelihood-based approaches 
# for multivariate linear models under inequality constraints for incomplete data.
# Journal of Statistical Planning and Inference 142, 2926-2942.
con_solver_lm <- function(X, y, w = NULL, Amat, bvec, meq,
                          maxit = 10000, absval = sqrt(.Machine$double.eps)) {
  val <- 0
  X <- as.matrix(X)
  y <- as.matrix(y)
  b.restr <- c(coef(lm.fit(x = X, y)))
  n <- dim(X)[1]
  p <- dim(X)[2]
  
  if (!is.null(w)) {
    # weights: X'WX = crossprod(sqrt(w) * X), so the weighted problem is the
    # unweighted problem for sqrt(w) * X and sqrt(w) * y (this avoids the
    # n x n matrix diag(w))
    X <- sqrt(w) * X
    y <- sqrt(w) * y
  }
  # one response: the residual variance s2 only scales the objective function
  # (Dmat and dvec) and does not change the solution. It is left out of the
  # QP, which then does not depend on the scale of the response (a very small
  # s2, e.g., for an (almost) perfect fit or a response on a very small scale,
  # made solve.QP() fail with 'constraints are inconsistent').
  univariate <- ncol(y) == 1L
  XtX <- crossprod(X)
  # one response: the QP is also solved in rescaled parameters, b = cs * g,
  # with cs the inverse column norms of X, and with constraint rows (and their
  # rhs) divided by their norm (as in con_solver_gorica()). This does not
  # change the problem, but solve.QP() wrongly reports 'constraints are
  # inconsistent' when the predictors are on very different or very large
  # scales (e.g., a predictor in counts next to a dummy).
  # more than one response (mlm): the same rescaling, b = d * g, with 
  # d = kronecker(sy, cs) and sy the residual standard deviations of the 
  # responses (the square roots of diag(s2) of the current iteration). The QP
  # is then solved for standardized predictors and responses: Dmat is the 
  # kronecker product of the inverse residual correlation matrix and the 
  # matrix of the (uncentered) correlations of the predictors. 
  rescale <- FALSE
  rescale_mlm <- FALSE
  cs <- 1 / sqrt(diag(XtX))
  Amat <- as.matrix(Amat)
  if (all(is.finite(cs)) && all(cs > 0)) {
    if (univariate) {
      rescale <- TRUE
      Amat_s  <- sweep(Amat, 2, cs, `*`)
      rnorm_A <- sqrt(rowSums(Amat_s^2))
      rnorm_A[rnorm_A == 0] <- 1
      Amat_s  <- Amat_s / rnorm_A
      bvec_s  <- bvec / rnorm_A
      XtX_s   <- XtX * tcrossprod(cs)
    } else {
      rescale_mlm <- TRUE
      X_s     <- sweep(X, 2, cs, `*`)
      XtX_s   <- XtX * tcrossprod(cs)
    }
  }
  
  for (i in 1:maxit) {
    # dividing by n or (n-p-rank(meq)). Probably only needed for mlm.
    s2 <- (t(y - X %*% matrix(b.restr, ncol = ncol(y))) %*%
                (y - X %*% matrix(b.restr, ncol = ncol(y)))) / (n - p)  
    if (univariate && rescale) {
      out.qp <- solve_QP_restriktor(Dmat = 2 * XtX_s, 
                                    dvec = 2 * cs * (t(X) %*% as.vector(y)), 
                                    Amat = t(Amat_s),
                                    bvec = bvec_s, 
                                    meq  = meq)
      # back to the original parameter / constraint scale
      out.qp$solution               <- c(out.qp$solution * cs)
      out.qp$unconstrained.solution <- c(out.qp$unconstrained.solution * cs)
      out.qp$Lagrangian             <- out.qp$Lagrangian / rnorm_A
    } else if (!univariate && rescale_mlm && 
               all(is.finite(sy <- sqrt(diag(s2)))) && all(sy > 0)) {
      # (R.inv: the inverse of the residual correlation matrix)
      R.inv   <- solve(s2 / tcrossprod(sy))
      d       <- kronecker(sy, cs)
      Amat_s  <- sweep(Amat, 2, d, `*`)
      rnorm_A <- sqrt(rowSums(Amat_s^2))
      rnorm_A[rnorm_A == 0] <- 1
      out.qp <- solve_QP_restriktor(
        Dmat = 2 * kronecker(R.inv, XtX_s), 
        dvec = 2 * kronecker(R.inv, t(X_s)) %*% as.vector(sweep(y, 2, sy, `/`)), 
        Amat = t(Amat_s / rnorm_A),
        bvec = bvec / rnorm_A, 
        meq  = meq)
      # back to the original parameter / constraint scale
      out.qp$solution               <- c(out.qp$solution * d)
      out.qp$unconstrained.solution <- c(out.qp$unconstrained.solution * d)
      out.qp$Lagrangian             <- out.qp$Lagrangian / rnorm_A
    } else {
      if (univariate) {
        yVx  <- t(X) %*% as.vector(y)
        Dmat <- 2 * XtX
      } else {
        yVx  <- kronecker(solve(s2), t(X)) %*% as.vector(y)  
        Dmat <- 2 * kronecker(solve(s2), XtX)
      }
      
      dvec <- 2 * yVx
      
      out.qp <- solve_QP_restriktor(Dmat = Dmat, 
                         dvec = dvec, 
                         Amat = t(Amat),
                         bvec = bvec, 
                         meq  = meq)
    }
    
    b.restr <- out.qp$solution

    diff <- abs(out.qp$value - val)
    val <- out.qp$value

    if (diff <= absval) {
      break
    }

    if (i == maxit && diff > absval) {
      warning(gettextf("'quadprog' failed to converge in %d steps", maxit),
              domain = NA)
    }
  }

  out <- list(qp = out.qp, s2 = s2, Niter = i)
  
  out
}



con_solver_rlm <- function(X, y, Amat, bvec, meq,
                           maxit = 10000, absval = sqrt(.Machine$double.eps)) {
  
  b.unrestr <- lm.fit(x = X, y)
  b.restr <- as.vector(coef(b.unrestr))
  invW <- crossprod(X)
  Dmat <- 2 * invW
  
  val <- 0 
  for (i in 1:maxit) {
    dvec <- 2 * b.restr %*% invW
    out.qp <- solve_QP_restriktor(Dmat = Dmat, 
                       dvec = dvec, 
                       Amat = t(Amat),
                       bvec = bvec, 
                       meq  = meq)
      
    b.restr <- out.qp$solution

    diff <- abs(out.qp$value - val)
    val <- out.qp$value

    if (diff <= absval) {
      break
    }

    if (i == maxit && diff > absval) {
      warning(gettextf("'quadprog' failed to converge in %d steps", maxit),
              domain = NA)
    }
  }

  out <- out.qp
  # active constraints: the restrictions that hold with equality in the 
  # solution (as in conGLM.glm()). The iact of the last QP cannot be used: it 
  # starts in the solution and therefore reports no active constraints.
  slack <- abs(Amat %*% b.restr - bvec)
  iact <- which(slack < sqrt(.Machine$double.eps))
  if (length(iact) == 0L) { iact <- 0L }
  out$iact <- iact
  
  out
}



con_solver_glm <- function(X, y, Amat, bvec, meq, 
                           maxit = 10000, epsilon){
  
  b.restr <- lm.fit(x = X, y)
  b.restr <- as.vector(coef(b.restr))
  invW <- crossprod(X)
  
  # con_solver <- function(b.restr, invW, Amat, bvec, meq) {
  #   Dmat <- 2 * invW
  #   dvec <- 2 * b.restr %*% invW
  #   Amat <- t(Amat)
  #   solve.QP(Dmat, dvec, Amat = Amat, bvec = bvec, meq = meq)
  # }
  
  val <- 0
  for (i in 1:maxit) {
    #out <- con_solver(b.restr, invW, Amat, bvec, meq)
    Dmat <- 2 * invW
    dvec <- 2 * b.restr %*% invW
    
    out.qp <- solve_QP_restriktor(Dmat = Dmat, 
                       dvec = dvec, 
                       Amat = t(Amat),
                       bvec = bvec, 
                       meq  = meq)
    
    b.restr <- out.qp$solution

    diff <- abs(out.qp$value - val)
    val <- out.qp$value

    if (diff <= epsilon) {
      break
    }

    if (i == maxit && diff > epsilon) {
      warning(gettextf("'quadprog' failed to converge in %d steps", maxit),
              domain = NA)
    }
  }

  out <- out.qp

  out
}


# compute restricted estimates based on unrestricted estimates and vcov
#
# The QP is solved on a rescaled problem, because solve.QP() can wrongly report
# "constraints are inconsistent, no solution!" when the parameters are on very
# different scales (e.g. a quadratic time effect with time in days, giving
# variances of order 1e-9 next to order 1). Rescaling does not change the
# problem:
#  - parameters are standardised by their standard errors, s = sqrt(diag(VCOV)):
#      theta = S theta_s, with S = diag(s), so VCOV becomes the correlation
#      matrix R = S^-1 VCOV S^-1 and Amat becomes Amat S;
#  - each constraint row (and its rhs) is divided by its Euclidean norm.
# The solution is transformed back (theta = S theta_s); the objective value,
# the active set (iact) and the feasibility region are unchanged. The Lagrange
# multipliers are transformed back to the original constraint scale.
con_solver_gorica <- function(est, VCOV, Amat, bvec, meq) {

    VCOV <- as.matrix(VCOV)
    Amat <- as.matrix(Amat)
    est  <- c(est)

    # 1. standardise the parameters
    s <- sqrt(diag(VCOV))
    if (any(!is.finite(s)) || any(s <= 0)) {
      s <- rep(1, length(est)) # cannot standardise; solve the original problem
    }
    R      <- VCOV / tcrossprod(s)        # = S^-1 VCOV S^-1
    est_s  <- est / s
    Amat_s <- sweep(Amat, 2, s, `*`)      # = Amat S

    # 2. normalise the constraint rows (and their rhs)
    rnorm_A <- sqrt(rowSums(Amat_s^2))
    rnorm_A[rnorm_A == 0] <- 1
    Amat_s <- Amat_s / rnorm_A
    bvec_s <- bvec / rnorm_A

    invR <- solve(R)
    #invR <- ginv(R)
    #invR <- chol2inv(chol(R))

    Dmat <- 2 * invR
    dvec <- 2 * (est_s %*% invR)

    out.qp <- solve_QP_restriktor(Dmat = Dmat,
                       dvec = dvec,
                       Amat = t(Amat_s),
                       bvec = bvec_s,
                       meq  = meq)

    # 3. back-transform to the original parameter / constraint scale
    out <- out.qp
    out$solution               <- c(out.qp$solution * s)
    out$unconstrained.solution <- c(out.qp$unconstrained.solution * s)
    out$Lagrangian             <- out.qp$Lagrangian / rnorm_A

    out
}
