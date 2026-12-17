bootstrapD <- function(h0 = NULL, h1 = NULL, constraints, type = "A", 
                       bootstrap.type = "bollen.stine", R = 1000L,  
                       return.D = FALSE, double.bootstrap = "no", 
                       double.bootstrap.R = 500L, double.bootstrap.alpha = 0.05, 
                       verbose = FALSE, warn = -1L, seed = NULL, ...) {
  # the arguments 'parallel', 'ncpus' and 'cl' have been removed: warn and
  # call again without them (see con_parallel.R)
  .mc_par <- con_strip_parallel_args(match.call())
  if (!is.null(.mc_par)) return(eval(.mc_par, parent.frame()))
  # '...' only exists for the removed arguments: anything else is an error
  if (...length() > 0L) {
    nms <- names(list(...))
    stop("restriktor ERROR: unused argument(s): ",
         paste(if (is.null(nms)) "(unnamed)" else sQuote(nms, FALSE), collapse = ", "),
         call. = FALSE)
  }

  # do not leave the RNG of the user in a fixed state: with a seed, the RNG
  # state on entry is restored on exit
  if (!is.null(seed)) {
    old_rng <- con_rng_state()
    on.exit(con_rng_restore(old_rng), add = TRUE)
  }
  
  bootstrap.type <- tolower(bootstrap.type)
  stopifnot(inherits(h0, "lavaan"),
            inherits(h1, "lavaan"),
            bootstrap.type %in% c("bollen.stine", "parametric",
                                  "yuan", "nonparametric", "ordinary"),
            double.bootstrap %in% c("no", "FDB", "standard"),
            length(type) == 1L, type %in% c("A", "B"))
  
  con_test_check_R(R)
  
  if (bootstrap.type == "nonparametric") {
    bootstrap.type <- "ordinary"
  }
  if (h1@Model@conditional.x) {
    stop("lavaan ERROR: this function is not (yet) available if conditional.x = TRUE")
  }
  
  D <- rep(as.numeric(NA), R)

  if (double.bootstrap == "FDB") {
    D.2 <- numeric(R)
  }
  else if (double.bootstrap == "standard") {
    plugin.pvalues <- numeric(R)
  }
  
  data <- h0@Data
  
  if (bootstrap.type == "bollen.stine" || bootstrap.type == "parametric" || 
      bootstrap.type == "yuan") {
    model.implied <- lav_model_implied(h0@Model)
    Sigma.hat <- model.implied$cov
    Mu.hat    <- model.implied$mean
  }
  if (bootstrap.type == "bollen.stine" || bootstrap.type == "yuan") {
    if (h0@Options$missing != "listwise") 
      stop("lavaan ERROR: bollen.stine/yuan bootstrap not available for missing data")
    dataX <- vector("list", length = data@ngroups)
  }
  else {
    dataX <- data@X
  }
  
  lavdata <- h0@Data
  lavoptions <- h0@Options
  # dataeXo <- lavdata@eXo
  # dataWT <- lavdata@weights
  # dataMp <- lavdata@Mp
  # dataRp <- lavdata@Rp
  # dataLp <- lavdata@Lp
  
  if (bootstrap.type == "bollen.stine") {
    for (g in 1:h0@Data@ngroups) {
      sigma.sqrt <- lav_matrix_symmetric_sqrt(Sigma.hat[[g]])
      S.inv.sqrt <- lav_matrix_symmetric_sqrt(h0@SampleStats@icov[[g]])
      X <- scale(data@X[[g]], center = TRUE, scale = FALSE)
      X <- X %*% S.inv.sqrt %*% sigma.sqrt
      if (h0@Model@meanstructure) 
        X <- scale(X, center = (-1 * Mu.hat[[g]]), scale = FALSE)
      dataX[[g]] <- X
    }
  }
  if (bootstrap.type == "yuan") {
    g.a <- function(a, Sigmahat, Sigmahat.inv, S, tau.hat, 
                    p) {
      S.a <- a * S + (1 - a) * Sigmahat
      tmp.term <- S.a %*% Sigmahat.inv
      res1 <- (sum(diag(tmp.term)) - log(det(tmp.term)) - 
                 p) - tau.hat
      res <- res1 * res1
      attr(res, "gradient") <- sum(diag((S - Sigmahat) %*% 
                                          (Sigmahat.inv - chol2inv(chol(S.a)))))
      res
    }
    for (g in 1:h0@Data@ngroups) {
      S <- h0@SampleStats@cov[[g]]
      ghat <- h0@test[[1]]$stat.group[[g]]
      df <- h0@test[[1]]$df
      Sigmahat <- Sigma.hat[[g]]
      Sigmahat.inv <- solve(Sigmahat)
      nmv <- nrow(Sigmahat)
      n <- data@nobs[[g]]
      tau.hat <- (ghat - df)/(n - 1)
      if (tau.hat >= 0) {
        a <- optimize(g.a, c(0, 1), Sigmahat, Sigmahat.inv, 
                      S, tau.hat, nmv)$minimum
        S.a <- a * S + (1 - a) * Sigmahat
      }
      else {
        S.a <- Sigmahat
      }
      S.a.sqrt   <- lav_matrix_symmetric_sqrt(S.a)
      S.inv.sqrt <- lav_matrix_symmetric_sqrt(h0@SampleStats@icov[[g]])
      X <- data@X[[g]]
      X <- X %*% S.inv.sqrt %*% S.a.sqrt
      dataX[[g]] <- X
    }
  }
  
 
  ## compute original D value
  # create constraint matrix based on the character string containing the constraints.
  parTable <- as.list(parTable(h1)) 
  conInfo  <- lav_constraints_parse(parTable, constraints = constraints,
                                            theta = lavaan::coef(h1))
  if (isTRUE(conInfo$ceq.nonlinear.flag) || isTRUE(conInfo$cin.nonlinear.flag)) {
    warning("restriktor WARNING: nonlinear constraints detected. The ",
            "constraints are linearized around the original parameter ",
            "estimates and this linearization is reused in all bootstrap ",
            "draws; results may be inaccurate.")
  }
  # equality constraints
  Amat.ceq <- conInfo$ceq.JAC
  # inequality constraints
  Amat.ciq <- conInfo$cin.JAC
  # constraints matrix, equality constraints go first!
  Amat <- rbind(Amat.ceq, Amat.ciq)

  # right-hand side 
  rhs.ceq <- conInfo$ceq.rhs
  rhs.ciq <- conInfo$cin.rhs
  rhs <- c(rhs.ceq, rhs.ciq)
  
  theta.hat <- lavaan::coef(h1)
  I.hat <- lavInspect(h1, "information")
  N <- lavaan::nobs(h1) 
  
  if (type == "A") {
  ## hypothesis test Type A
  # fit equality constraint model.
    out.eq <- solve_QP_restriktor(Dmat = I.hat, dvec = theta.hat %*% I.hat, Amat = t(Amat),
                       bvec = rhs, meq = nrow(Amat))
    # fit inequality constraint model, equality constraints are preserved.
    out.ineq <- solve_QP_restriktor(Dmat = I.hat, dvec = theta.hat %*% I.hat, Amat = t(Amat),
                         bvec = rhs, meq = nrow(Amat.ceq))

    D.original <- N * 2 * (out.eq$value - out.ineq$value)
  } else {
  ## hypothesis test Type B
    # fit inequality constraint model, equality constraints are preserved.
    out.ineq <- solve_QP_restriktor(Dmat = I.hat, dvec = theta.hat %*% I.hat, Amat = t(Amat),
                         bvec = rhs, meq = nrow(Amat.ceq))

    # unconstrained model: the alternative hypothesis of the type B test is
    # unrestricted (neq.alt = 0), so the equality constraints are NOT 
    # maintained. Without any constraints the minimum lies at theta.hat.
    value.un <- -0.5 * c(theta.hat %*% I.hat %*% theta.hat)

    D.original <- N * 2 * (out.ineq$value - value.un)
  }

  
  fn <- function(b) {
    if (bootstrap.type == "bollen.stine" || bootstrap.type == "ordinary" || 
        bootstrap.type == "yuan") {
      BOOT.idx <- vector("list", length = lavdata@ngroups)
      for (g in 1:lavdata@ngroups) {
        stopifnot(lavdata@nobs[[g]] > 1L)
        boot.idx <- sample(x = lavdata@nobs[[g]], size = lavdata@nobs[[g]], 
                           replace = TRUE)
        BOOT.idx[[g]] <- boot.idx
        dataX[[g]] <- dataX[[g]][boot.idx, , drop = FALSE]
      }
      newData <- lav_data_update(lavdata = lavdata, newX = dataX, 
                                 BOOT.idx = BOOT.idx, lavoptions = lavoptions)
    }
    else {
      for (g in 1:lavdata@ngroups) {
        dataX[[g]] <- MASS::mvrnorm(n = lavdata@nobs[[g]], 
                                    Sigma = Sigma.hat[[g]], mu = Mu.hat[[g]])
      }
      newData <- lav_data_update(lavdata = lavdata, newX = dataX, 
                                 lavoptions = lavoptions)
    }
    if (verbose) 
      cat("  ... bootstrap draw number: ", b, "\n")
    bootSampleStats <- try(lav_samplestats_from_data(lavdata = newData, 
                                                     lavoptions = lavoptions), silent = TRUE)
    if (inherits(bootSampleStats, "try-error")) {
      if (verbose) 
        cat("     FAILED: creating h0@SampleStats statistics\n")
      return(NULL)
    }

    # h0
    if (verbose) 
      cat("  ... ... model h0: ")
    h0@Options$verbose <- FALSE
    h0@Options$se <- "none"
    h0@Options$test <- "none"
    h0@Options$baseline <- FALSE
    h0@Options$h1 <- FALSE
    
    
    fit.boot.h0 <- suppressWarnings(lavaan(slotOptions     = h0@Options, 
                                           slotParTable    = h0@ParTable, 
                                           slotSampleStats = bootSampleStats, 
                                           slotData        = data))
    
    if (!fit.boot.h0@optim$converged) {
      if (verbose) 
        cat("     FAILED: no convergence\n")
      return(NULL)
    }
    if (verbose) 
      cat("     ok -- niter = ", fit.boot.h0@optim$iterations, 
          " fx = ", fit.boot.h0@optim$fx, "\n")
    
    # h1
    if (verbose) 
      cat("  ... ... model h1: ")
    h1@Options$verbose <- FALSE
    h1@Options$se <- "none"
    h1@Options$test <- "none"
    h1@Options$baseline <- FALSE
    h1@Options$h1 <- FALSE
    
    
    fit.boot.h1 <- suppressWarnings(lavaan(slotOptions     = h1@Options, 
                                           slotParTable    = h1@ParTable, 
                                           slotSampleStats = bootSampleStats, 
                                           slotData        = data))
    
    if (!fit.boot.h1@optim$converged) {
      if (verbose) 
        cat("     FAILED: no convergence\n")
      return(NULL)
    }
    if (verbose) 
      cat("     ok -- niter = ", fit.boot.h1@optim$iterations, 
          " fx = ", fit.boot.h1@optim$fx, "\n")
    
    # data are sampled under the null-model.
    theta.hat.boot <- lavaan::coef(fit.boot.h1)
    I.hat.boot <- lavInspect(fit.boot.h1, "information")
    

    D.boot <- try({
      if (type == "A") {
      # hypothesis test Type A
        out.eq.boot   <- solve_QP_restriktor(Dmat = I.hat.boot, dvec = theta.hat.boot %*% I.hat.boot, Amat = t(Amat),
                                  bvec = rhs, meq = nrow(Amat))
        out.ineq.boot <- solve_QP_restriktor(Dmat = I.hat.boot, dvec = theta.hat.boot %*% I.hat.boot, Amat = t(Amat),
                                  bvec = rhs, meq = nrow(Amat.ceq))

        N * 2 * (out.eq.boot$value - out.ineq.boot$value)
      } else {
        # hypothesis test Type B
        out.ineq.boot <- solve_QP_restriktor(Dmat = I.hat.boot, dvec = theta.hat.boot %*% I.hat.boot, Amat = t(Amat),
                                  bvec = rhs, meq = nrow(Amat.ceq))
        # unconstrained model (the equality constraints are not maintained 
        # under the alternative hypothesis, see above)
        value.un.boot <- -0.5 * c(theta.hat.boot %*% I.hat.boot %*% theta.hat.boot)

        N * 2 * (out.ineq.boot$value - value.un.boot)
      }
    }, silent = TRUE)
    if (inherits(D.boot, "try-error")) {
      if (verbose)
        cat("     FAILED: solve.QP\n")
      return(NULL)
    }


    if (double.bootstrap == "standard") {
      if (verbose)
        cat("  ... ... calibrating p.value - ")
      plugin.pvalue <- bootstrapD(h0 = fit.boot.h0, h1 = fit.boot.h1,
                                  constraints = constraints, type = type,
                                  R = double.bootstrap.R,
                                  bootstrap.type = bootstrap.type, verbose = FALSE,
                                  return.D = FALSE,
                                  double.bootstrap = "no", warn = warn)
      if (verbose)
        cat(sprintf("%5.3f", plugin.pvalue), "\n")
      attr(D.boot, "plugin.pvalue") <- plugin.pvalue
    } else if (double.bootstrap == "FDB") {
      plugin.pvalue <- bootstrapD(h0 = fit.boot.h0, h1 = fit.boot.h1,
                                  constraints = constraints, type = type,
                                  R = 1L, bootstrap.type = bootstrap.type,
                                  verbose = FALSE, warn = warn,
                                  return.D = TRUE, double.bootstrap = "no")
      D.2 <- attr(plugin.pvalue, "D")
      if (verbose)
        cat("  ... ... D2 = ", D.2, "\n")
      attr(D.boot, "D.2") <- D.2
    }
    D.boot
  }
  
  
  
  # (the RNG state of the user is restored on exit, see above)
  if (!is.null(seed)) {
    set.seed(seed)
  }

  # 'warn' only applies to the warnings of the bootstrap refits; only this
  # option is changed and it is restored before the function issues its own
  # warnings (see below).
  old_warn <- options(warn = warn)
  on.exit(options(old_warn), add = TRUE)

  RR <- sum(R)
  # in parallel according to the active future plan (see con_lapply())
  res <- con_lapply(seq_len(RR), fn)
  # from here on, the warnings are shown again
  options(old_warn)
  error.idx <- integer(0)
  for (b in seq_len(RR)) {
    if (!is.null(res[[b]])) {
      D[b] <- res[[b]]
      if (double.bootstrap == "standard") {
        plugin.pvalues[b] <- attr(res[[b]], "plugin.pvalue")
      } else if (double.bootstrap == "FDB") {
        D.2[b] <- attr(res[[b]], "D.2")
      }
    } else {
      error.idx <- c(error.idx, b)
    }
  }
  if (length(error.idx) > 0L) {
    warning("restriktor WARNING: only ", (RR - length(error.idx)),
            " bootstrap draws were successful")
    D <- D[-error.idx]
    if (length(D) == 0)
      D <- as.numeric(NA)
    attr(D, "error.idx") <- error.idx
    if (double.bootstrap == "standard") {
      plugin.pvalues <- plugin.pvalues[-error.idx]
    }
    if (double.bootstrap == "FDB") {
      D.2 <- D.2[-error.idx]
      attr(D.2, "error.idx") <- error.idx
    }
  }
  else {
    if (verbose) {
      cat("Number of successful bootstrap draws:",
          (RR - length(error.idx)), "\n")
    }
  }

  if (all(is.na(D))) {
    warning("restriktor WARNING: no successful bootstrap draws; ",
            "p-value cannot be computed.")
    pvalue <- as.numeric(NA)
  } else {
    # smoothed bootstrap p-value (Davison & Hinkley, 1997, eq. 4.12)
    pvalue <- (1 + sum(D >= D.original)) / (1 + length(D))
  }

  attr(pvalue, "D.original") <- D.original
  if (return.D) {
    attr(pvalue, "D") <- D
  }
  if (double.bootstrap == "FDB" && !is.na(pvalue)) {
    Q <- (1 - pvalue)
    d.q <- quantile(D.2, Q, na.rm = TRUE)
    adj.pvalue <- (1 + sum(D >= d.q)) / (1 + length(D))
    attr(pvalue, "D.q") <- d.q
    attr(pvalue, "adj.pvalue") <- adj.pvalue
    if (return.D) {
      attr(pvalue, "D2") <- D.2
    }
  } else if (double.bootstrap == "standard" && !is.na(pvalue)) {
    adj.alpha <- quantile(plugin.pvalues, double.bootstrap.alpha,
                          na.rm = TRUE)
    attr(pvalue, "adj.alpha") <- adj.alpha
    adj.pvalue <- sum(plugin.pvalues < pvalue)/length(plugin.pvalues)
    attr(pvalue, "plugin.pvalues") <- plugin.pvalues
    attr(pvalue, "adj.pvalue") <- adj.pvalue
  }

  attr(pvalue, "Amat") <- Amat
  pvalue
}
