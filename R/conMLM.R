conMLM.mlm <- function(object, constraints = NULL, se = "none",
                       B = 999, rhs = NULL, neq = 0L,
                       mix_weights = "pmvnorm", seed = NULL, control = list(),
                       verbose = FALSE, debug = FALSE, ...) {
  # the arguments 'parallel', 'ncpus' and 'cl' have been removed: warn and
  # call again without them (see con_parallel.R)
  .mc_par <- con_strip_parallel_args(match.call())
  if (!is.null(.mc_par)) return(eval(.mc_par, parent.frame()))

  # check class
  if (!(class(object)[1] == "mlm")) {
    stop("restriktor ERROR: object must be of class mlm.")
  }

  # a seed gives reproducible results, without changing the state of the
  # random number generator of the user (see con_rng.R)
  if (!is.null(seed)) {
    old_rng <- con_rng_state()
    on.exit(con_rng_restore(old_rng), add = TRUE)
  }
  # standard error methods
  con_check_se(se)
  if (se == "default") {
    se <- "standard"
  }
  if (!(se %in% c("none", "standard"))) {
    stop("restriktor ERROR: standard error method ", sQuote(se),
         " is not (yet) available for objects of class mlm.",
         " Choose from \"none\" or \"standard\".", call. = FALSE)
  }

  # weighted mlm fits are not supported: the restricted estimates, scale
  # matrix and log-likelihood would all ignore the weights.
  if (!is.null(weights(object))) {
    stop("restriktor ERROR: weighted mlm objects are not (yet) supported.",
         call. = FALSE)
  }

  # check method to compute chi-square-bar weights
  if (!(mix_weights %in% c("pmvnorm", "boot", "none"))) {
    stop("restriktor ERROR: ", sQuote(mix_weights), " method unknown. Choose from \"pmvnorm\", \"boot\", or \"none\"")
  }

  # timing
  start.time0 <- start.time <- proc.time()[3]; timing <- list()
  # store call
  mc <- match.call()
  # rename for internal use
  Amat <- constraints
  bvec <- rhs
  meq  <- neq

  # response variable
  y <- as.matrix(object$model[, attr(object$terms, "response")])
  ## model matrix
  X <- model.matrix(object)[,,drop = FALSE]
  # number of parameters
  p <- length(coef(object))
  # unconstrained estimates
  b.unrestr <- coef(object)
  b.unrestr <- con_zap_small(b.unrestr, vcov(object), control$tol)
  # unconstrained residual variance (weighted)
  residuals <- object$residuals
  # residual degrees of freedom; deliberately that of the unrestricted fit,
  # in line with conLM and conGLM (also when equality constraints are imposed).
  df.residual <- object$df.residual
  s2 <- (t(residuals) %*% residuals) / df.residual #sigma(object)
  # vcov
  Sigma <- vcov(object)
  # model summary
  so <- summary(object)
  # original R2
  R2.org <- unlist(lapply(so, function(x) x$r.squared))
  # compute log-likelihood
  object.restr <- list(residuals = residuals)
  ll.unrestr <- con_loglik_lm(object.restr)

  if (debug) {
    print(list(loglik.unc = ll.unrestr))
  }

  timing$preparation <- (proc.time()[3] - start.time)
  start.time <- proc.time()[3]

  # deal with constraints
  if (!is.null(constraints)) {
    restr.OUT <- con_constraints(object,
                                 VCOV        = Sigma,
                                 est         = b.unrestr,
                                 constraints = Amat,
                                 bvec        = bvec,
                                 meq         = meq,
                                 debug       = debug)
    # a list with useful information about the restrictions.}
    CON <- restr.OUT$CON
    # a parameter table with information about the observed variables in the object
    # and the imposed restrictions.}
    parTable <- restr.OUT$parTable
    # constraints matrix
    Amat <- restr.OUT$Amat
    # rhs
    bvec <- restr.OUT$bvec
    # neq
    meq <- restr.OUT$meq
  } else if (is.null(constraints)) {
    # no constraints specified - needed for GORIC to include unconstrained model
    CON <- NULL
    parTable <- NULL
    Amat <- rbind(rep(0L, p))
    bvec <- rep(0L, nrow(Amat))
    meq  <- 0L
  }

  # if only new parameters are defined and no constraints
  if (length(Amat) == 0L) {
    Amat <- rbind(rep(0L, p))
    bvec <- rep(0L, nrow(Amat))
    meq  <- 0L
  }

  ## create list for warning messages
  messages <- list()

  ## check if constraint matrix is of full-row rank.
  Amat_meq_PT <- PT_Amat_meq(Amat, meq)
  rAmat <- Amat_meq_PT$RREF

  if (rAmat$rank < nrow(Amat) && se != "none" && rAmat$rank != 0L) {
    se <- "none"
    warning(paste("Restriktor Warning: No standard errors could be computed, because",
                  "the constraint matrix must be full row-rank."))
  }


  ## some checks
  if (ncol(Amat) != length(b.unrestr)) {
    stop(paste("restriktor ERROR: length coefficients and the number of",
         "columns constraints-matrix must be identical"))
  }

  if (!(nrow(Amat) == length(bvec))) {
    stop("nrow(Amat) != length(bvec)")
  }

  timing$constraints <- (proc.time()[3] - start.time)
  start.time <- proc.time()[3]

  # check if the constraints are not in line with the data, else skip optimization
  if (all(Amat %*% c(b.unrestr) - bvec >= 0 * bvec) && meq == 0) {
    b.restr  <- b.unrestr

    OUT <- list(CON         = CON,
                call        = mc,
                timing      = timing,
                parTable    = parTable,
                b.unrestr   = b.unrestr,
                b.restr     = b.unrestr,
                residuals   = residuals,
                fitted      = object$fitted.values,
                df.residual = df.residual,
                R2.org      = R2.org,
                R2.reduced  = R2.org,
                s2          = s2,
                loglik      = ll.unrestr,
                Sigma       = Sigma,
                constraints = Amat,
                rhs         = bvec,
                neq         = meq,
                wt.bar      = NULL,
                iact        = 0L,
                Niter       = 0L,
                bootout     = NULL,
                control     = control)
  } else {
    # compute constrained estimates using quadprog
    out.solver <- con_solver_lm(X         = X,
                                y         = y,
                                w         = NULL,
                                Amat      = Amat,
                                bvec      = bvec,
                                meq       = meq,
                                absval    = ifelse(is.null(control$absval),
                                                   sqrt(.Machine$double.eps),
                                                   control$absval),
                                maxit     = ifelse(is.null(control$maxit), 1e04,
                                                   control$maxit))
    out.QP <- out.solver$qp
    b.restr <- matrix(out.QP$solution, ncol = ncol(y))
      colnames(b.restr) <- colnames(b.unrestr)
      rownames(b.restr) <- rownames(b.unrestr)
    b.restr <- con_zap_small(b.restr, vcov(object), control$tol)
    # number of iterations
    Niter <- out.solver$Niter

    timing$optim <- (proc.time()[3] - start.time)
    start.time <- proc.time()[3]

    # compute log-likelihood
    fitted <- X %*% b.restr
    residuals <- y - fitted
    # restricted residual covariance matrix, based on the final estimates
    # (con_solver_lm() returns the covariance matrix of the previous iteration)
    s2 <- (t(residuals) %*% residuals) / df.residual
    object.restr <- list(residuals = residuals)
    ll.restr <- con_loglik_lm(object.restr)

    if (debug) {
      print(list(loglik.restr = ll.restr))
    }

    # compute R^2
    mss <- if (attr(object$terms, "intercept")) {
      colSums(sweep(fitted, 2, colMeans(fitted))^2)
    } else { colSums(fitted^2) }
    rss <- colSums(residuals^2)
    R2.reduced <- mss / (mss + rss)

    OUT <- list(CON         = CON,
                call        = mc,
                timing      = timing,
                parTable    = parTable,
                b.unrestr   = b.unrestr,
                b.restr     = b.restr,
                residuals   = residuals, # unweighted residuals
                fitted      = fitted,
                df.residual = df.residual,
                R2.org      = R2.org,
                R2.reduced  = R2.reduced,
                s2          = s2,
                loglik      = ll.restr,
                Sigma       = Sigma,
                constraints = Amat,
                rhs         = bvec,
                neq         = meq,
                wt.bar      = NULL,
                iact        = out.QP$iact,
                Niter       = Niter,
                bootout     = NULL,
                control     = control)
  }

  # original object
  OUT$model.org <- object
  # type standard error
  OUT$se <- se
  # observed information matrix of vec(B) under multivariate normality:
  # solve(s2) %x% X'X, in the same (response-major) order as vcov(object)
  information <- kronecker(solve((OUT$s2 + t(OUT$s2)) / 2), crossprod(X))
  information <- (information + t(information)) / 2
  dimnames(information) <- dimnames(Sigma)
  OUT$information <- information

  ## compute standard errors based on the augmented inverted information matrix
  if (se == "standard") {
    is.augmented <- TRUE
    if (all(c(Amat) == 0)) {
      # unrestricted case
      is.augmented <- FALSE
    }

    # con_augmented_information() derives the Lagrange multipliers from
    # crossprod(X); supply a matrix square root of the information instead
    information.inv <- try(con_augmented_information(information  = OUT$information,
                                                     is.augmented = is.augmented,
                                                     X            = chol(OUT$information),
                                                     b.unrestr    = c(b.unrestr),
                                                     b.restr      = c(OUT$b.restr),
                                                     Amat         = Amat,
                                                     bvec         = bvec,
                                                     meq          = meq), silent = TRUE)

    if (inherits(information.inv, "try-error")) {
      stop(paste("Restriktor Warning: No standard errors could be computed.",
                 "Try to set se = \"none\"."), call. = FALSE)
    }

    attr(OUT$information, "inverted")  <- information.inv$information
    attr(OUT$information, "augmented") <- information.inv$information.augmented
    if (debug) {
      print(list(information = OUT$information))
    }

    timing$standard.error <- (proc.time()[3] - start.time)
    start.time <- proc.time()[3]
  }


  start.time <- proc.time()[3]

  ## determine level probabilities
  if (mix_weights != "none" && inherits(object, "goric")) {
    RREF <- Amat_meq_PT$RREF
    OUT$PT_Amat <- PT_Amat <- Amat_meq_PT$PT_Amat
    OUT$PT_meq <- PT_meq <- Amat_meq_PT$PT_meq

    if (nrow(Amat) == meq) {
      OUT$PT_meq <- PT_meq <- nrow(PT_Amat)
    }

    if (mix_weights == "pmvnorm") {
      if (RREF$rank < nrow(PT_Amat) && RREF$rank != 0L) {
        messages$mix_weights_rank <- paste(
          "restriktor Message: Since the constraint matrix is not full row-rank, the level probabilities",
          "are calculated using mix_weights = \"boot\" (the default is mix_weights = \"pmvnorm\").",
          "For more information see ?restriktor.\n"
        )
        mix_weights <- "boot"
      }
    }

    wt.bar <- calculate_weight_bar(Amat = PT_Amat, meq = PT_meq, VCOV = Sigma,
                                   mix_weights = mix_weights, seed = seed,
                                   control = control, verbose = verbose, ...)
  } else {
    if (mix_weights == "pmvnorm") {
      if (rAmat$rank < nrow(Amat) && rAmat$rank != 0L) {
        messages$mix_weights_rank <- paste(
          "restriktor Message: Since the constraint matrix is not full row-rank, the level probabilities",
          "are calculated using mix_weights = \"boot\" (the default is mix_weights = \"pmvnorm\").",
          "For more information see ?restriktor.\n"
        )
        mix_weights <- "boot"
      }
    }
    wt.bar <- calculate_weight_bar(Amat = Amat, meq = meq, VCOV = Sigma,
                                   mix_weights = mix_weights, seed = seed,
                                   control = control, verbose = verbose, ...)
  }

  # keep the label "boot" if calculate_weight_bar() fell back to the bootstrap
  if (is.null(attr(wt.bar, "method"))) attr(wt.bar, "method") <- mix_weights
  OUT$wt.bar <- wt.bar

  if (debug) {
    print(list(mix_weights = wt.bar))
  }

  timing$mix_weights <- (proc.time()[3] - start.time)
  OUT$messages <- messages
  timing$total <- (proc.time()[3] - start.time0)
  OUT$timing <- timing

  class(OUT) <- c("restriktor", "conMLM")

  OUT
}
