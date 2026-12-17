# this is originally a function from the lavaan package.
# slightly adapted by LV (17 may 2024)
lav_constraints_parse <- function(partable = NULL, constraints = NULL, theta = NULL, 
                                  debug = FALSE) {
  if (is.null(partable$free)) {
    partable$free <- seq_len(length(partable$lhs))
  }
  if (!is.null(theta)) {
  }
  else if (!is.null(partable$est)) {
    theta <- partable$est[partable$free > 0L]
  }
  else if (!is.null(partable$start)) {
    theta <- partable$start[partable$free > 0L]
  }
  else {
    theta <- rep(0, length(partable$lhs))
  }
  npar <- length(theta)
  if (is.null(constraints)) {
    LIST <- NULL
  }
  else if (!is.character(constraints)) {
    stop("lavaan ERROR: constraints should be a string")
  }
  else {
    FLAT <- lavParseModelString(constraints)
    CON <- attr(FLAT, "constraints")
    LIST <- list()
    if (length(CON) > 0L) {
      lhs = unlist(lapply(CON, "[[", "lhs"))
      op = unlist(lapply(CON, "[[", "op"))
      rhs = unlist(lapply(CON, "[[", "rhs"))
      LIST$lhs <- c(LIST$lhs, lhs)
      LIST$op <- c(LIST$op, op)
      LIST$rhs <- c(LIST$rhs, rhs)
    }
    else {
      stop("lavaan ERROR: no constraints found in constraints argument")
    }
  }
  ceq.simple <- FALSE
  if (!is.null(partable$unco)) {
    ceq.simple <- TRUE
  }
  def.function <- lav_partable_constraints_def(partable, con = LIST, 
                                               debug = debug)
  ceq.function <- lav_partable_constraints_ceq(partable, con = LIST, 
                                               debug = debug)
  ceq.linear.idx <- lav_constraints_linear_idx(func = ceq.function, 
                                               npar = npar)
  ceq.nonlinear.idx <- lav_constraints_nonlinear_idx(func = ceq.function, 
                                                     npar = npar)
  cin.function <- lav_partable_constraints_ciq(partable, con = LIST, 
                                               debug = debug)
  cin.linear.idx <- lav_constraints_linear_idx(func = cin.function, 
                                               npar = npar)
  cin.nonlinear.idx <- lav_constraints_nonlinear_idx(func = cin.function, 
                                                     npar = npar)
  if (!is.null(body(ceq.function))) {
    # ceq.JAC <- try(lav_func_jacobian_complex(func = ceq.function, 
    #                                          x = theta), silent = TRUE)
#    if (inherits(ceq.JAC, "try-error")) {
      ceq.JAC <- con_jacobian_linear(func = ceq.function, x = theta)
#    }
    ceq.rhs <- -1 * ceq.function(numeric(npar))
    ceq.theta <- ceq.function(theta)
  }
  else {
    ceq.JAC <- matrix(0, nrow = 0L, ncol = npar)
    ceq.rhs <- numeric(0L)
    ceq.theta <- numeric(0L)
  }
  if (!is.null(body(cin.function))) {
    # cin.JAC <- try(lav_func_jacobian_complex(func = cin.function, 
    #                                          x = theta), silent = TRUE)
#    if (inherits(cin.JAC, "try-error")) {
      cin.JAC <- con_jacobian_linear(func = cin.function, x = theta)
#    }
    cin.rhs <- -1 * cin.function(numeric(npar))
    cin.theta <- cin.function(theta)
  }
  else {
    cin.JAC <- matrix(0, nrow = 0L, ncol = npar)
    cin.rhs <- numeric(0L)
    cin.theta <- numeric(0L)
  }
  ceq.linear.flag <- length(ceq.linear.idx) > 0L
  ceq.nonlinear.flag <- length(ceq.nonlinear.idx) > 0L
  ceq.flag <- ceq.linear.flag || ceq.nonlinear.flag
  cin.linear.flag <- length(cin.linear.idx) > 0L
  cin.nonlinear.flag <- length(cin.nonlinear.idx) > 0L
  cin.flag <- cin.linear.flag || cin.nonlinear.flag
  #ceq.only.flag <- ceq.flag && !cin.flag
  cin.only.flag <- cin.flag && !ceq.flag
  ceq.linear.only.flag <- (ceq.linear.flag && !ceq.nonlinear.flag && 
                             !cin.flag)
  ceq.simple.only <- ceq.simple && !ceq.flag && !cin.flag
  if (ceq.linear.flag) {
    QR <- qr(t(ceq.JAC))
    ranK <- QR$rank
    Q <- qr.Q(QR, complete = TRUE)
    ceq.JAC.NULL <- Q[, -seq_len(ranK), drop = FALSE]
    if (all(ceq.rhs == 0)) {
      ceq.rhs.NULL <- numeric(npar)
    }
    else {
      tmp <- qr.coef(QR, diag(npar))
      NA.idx <- which(is.na(rowSums(tmp)))
      if (length(NA.idx) > 0L) {
        tmp[NA.idx, ] <- 0
      }
      ceq.rhs.NULL <- as.numeric(ceq.rhs %*% tmp)
    }
  }
  else {
    ceq.JAC.NULL <- matrix(0, 0L, 0L)
    ceq.rhs.NULL <- numeric(0L)
  }
  ceq.simple.K <- matrix(0, 0, 0)
  if (ceq.simple.only) {
    n.unco <- max(partable$unco)
    n.free <- max(partable$free)
    ceq.simple.K <- matrix(0, nrow = n.unco, ncol = n.free)
    idx.free <- partable$free[partable$free > 0]
    for (k in 1:n.unco) {
      c <- idx.free[k]
      ceq.simple.K[k, c] <- 1
    }
  }
  ceq.jacobian <- function() NULL
  cin.jacobian <- function() NULL
  OUT <- list(def.function = def.function, ceq.function = ceq.function, 
              ceq.JAC = ceq.JAC, ceq.jacobian = ceq.jacobian, ceq.rhs = ceq.rhs, 
              ceq.theta = ceq.theta, ceq.linear.idx = ceq.linear.idx, 
              ceq.nonlinear.idx = ceq.nonlinear.idx, ceq.linear.flag = ceq.linear.flag, 
              ceq.nonlinear.flag = ceq.nonlinear.flag, ceq.flag = ceq.flag, 
              ceq.linear.only.flag = ceq.linear.only.flag, ceq.JAC.NULL = ceq.JAC.NULL, 
              ceq.rhs.NULL = ceq.rhs.NULL, ceq.simple.only = ceq.simple.only, 
              ceq.simple.K = ceq.simple.K, cin.function = cin.function, 
              cin.JAC = cin.JAC, cin.jacobian = cin.jacobian, cin.rhs = cin.rhs, 
              cin.theta = cin.theta, cin.linear.idx = cin.linear.idx, 
              cin.nonlinear.idx = cin.nonlinear.idx, cin.linear.flag = cin.linear.flag, 
              cin.nonlinear.flag = cin.nonlinear.flag, cin.flag = cin.flag, 
              cin.only.flag = cin.only.flag)
  OUT
}


# The constraint matrix (the Jacobian of the constraint function). Before, a
# forward difference in theta (the estimates) was used for all rows, with a
# step of about 1.5e-8 * max(1, |theta|). Its error is of the order 
# eps * |f(theta)| / step, so the coefficients depended on the data and on how
# far the estimates are from the restriction (e.g., '0.1*a - 0.1*b == 0.02'
# gave 0.0999999996 and -0.1000000006, '0.001*a == 50*b' gave 0.00100048, and
# '1e-6*a == b - 1e4' gave 0 for a). Next to 'a - b == 0.2' the first one 
# made solve.QP() report conflicting constraints, and mathematically equal
# restrictions gave different estimates.
# The (linear) restrictions supported by restriktor have constant 
# coefficients. They are computed here by a central difference in 0 with a 
# large step t (a power of 2): (f(t e_j) - f(-t e_j)) / (2 t). The rhs cancels
# (up to rounding of order eps * |rhs| / t) and the coefficients are exact up
# to the machine precision. A row is only replaced if the restriction is 
# affine, i.e., f(z) = f(0) + J z holds at some (deterministic) points z;
# otherwise (e.g., a restriction with abs() that is linearized at theta, such
# as 'abs(a) > 0.1', or a nonlinear restriction) the row of the forward 
# difference in theta is kept, as before. No random numbers are used.
con_jacobian_linear <- function(func, x) {
  J0 <- lav_func_jacobian_simple(func = func, x = x)
  npar <- length(x)
  if (npar == 0L || nrow(J0) == 0L) return(J0)
  f0 <- func(numeric(npar))
  sc <- max(1, abs(f0), abs(x), na.rm = TRUE)
  if (!is.finite(sc)) return(J0)
  t <- 2^(ceiling(log2(sc)) + 20)
  J1 <- J0
  for (j in seq_len(npar)) {
    e <- numeric(npar); e[j] <- t
    J1[, j] <- (func(e) - func(-e)) / (2 * t)
  }
  # points to check that the restriction is affine
  alt <- rep_len(c(1, -1), npar)
  irr <- sin(1.7 * seq_len(npar) + 0.3) # irregular values (no ties)
  Z <- cbind(x, -x, alt * sc, alt * seq_len(npar) * sc / npar, 
             x + rev(alt) * sc, irr * sc, x * (1 + irr))
  affine <- is.finite(rowSums(J1)) & is.finite(f0)
  for (k in seq_len(ncol(Z))) {
    z <- Z[, k]
    fz <- func(z)
    pred <- f0 + drop(J1 %*% z)
    scale_k <- abs(f0) + drop(abs(J1) %*% abs(z)) + abs(fz)
    affine <- affine & is.finite(fz) & abs(fz - pred) <= 1e-8 * pmax(scale_k, 1e-300)
  }
  J0[affine, ] <- J1[affine, ]
  J0
}
