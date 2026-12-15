conLM.lm <- function(object, constraints = NULL, se = "standard",
                     B = 999L, rhs = NULL, neq = 0L, mix_weights = "pmvnorm",
                     missing = "none", auxiliary = c(), seed = NULL,
                     control = list(), verbose = FALSE, debug = FALSE, ...) {
  # the arguments 'parallel', 'ncpus' and 'cl' have been removed: warn and
  # call again without them (see con_parallel.R)
  .mc_par <- con_strip_parallel_args(match.call())
  if (!is.null(.mc_par)) return(eval(.mc_par, parent.frame()))

  # check class
  if (!(class(object)[1] %in% c("lm", "aov"))) {
    stop("restriktor ERROR: object must be of class lm.")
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
  } else if (se == "boot.residual") {
    se <- "boot.model.based"
  }
  if (!(se %in% c("none","standard","const","boot.model.based","boot.standard",
                  "HC","HC0","HC1","HC2","HC3","HC4","HC4m","HC5",
                  "HAC","kernHAC","NeweyWest"))) {
    stop("restriktor ERROR: standard error method ", sQuote(se), " unknown.", call. = FALSE)
  }
  if (se %in% c("HAC","kernHAC","NeweyWest") &&
      !requireNamespace("sandwich", quietly = TRUE)) {
    stop("restriktor ERROR: se = ", sQuote(se),
         " requires the 'sandwich' package. Please install it.", call. = FALSE)
  }
  # check method to compute chi-square-bar weights
  if (!(mix_weights %in% c("pmvnorm", "boot", "none"))) {
    stop("restriktor ERROR: ", sQuote(mix_weights), " method unknown. Choose from \"pmvnorm\", \"boot\", or \"none\".", call. = FALSE)
  }

  # missing data handling
  missing <- tolower(missing)
  if (missing %in% c("em", "two.stage", "twostage")) {
    # the former two-stage EM approach has been replaced by direct FIML
    missing <- "fiml"
  }
  if (!(missing %in% c("none", "listwise", "fiml"))) {
    stop("restriktor ERROR: missing method ", sQuote(missing),
         " unknown. Choose from \"none\" (listwise deletion) or \"fiml\".", call. = FALSE)
  }
  if (missing == "listwise") {
    missing <- "none"
  }

  fiml <- NULL
  if (missing == "fiml") {
    if (!(se %in% c("standard", "none"))) {
      stop("restriktor ERROR: missing = \"fiml\" is only available with se = \"standard\" or se = \"none\".",
           call. = FALSE)
    }
    # unrestricted FIML fit (EM on the saturated model + delta method)
    fiml <- con_fiml_lm(object, auxiliary = auxiliary, control = control$fiml)
  } else if (length(auxiliary) > 0L) {
    stop("restriktor ERROR: auxiliary variables are only used when missing = \"fiml\".",
         call. = FALSE)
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
  # an offset is a fixed part of the linear predictor
  offset <- object$offset
  if (!is.null(offset)) {
    y <- y - offset
  }
  ## model matrix
  X <- model.matrix(object)[,,drop = FALSE]
  # model summary
  so <- summary(object)
  # unconstrained residual variance (weighted)
  s2 <- so$sigma^2
  # weigths (object$weights; weights(object) is padded with NAs in case of
  # na.action = na.exclude)
  weights <- object$weights
  # unconstrained estimates
  b.unrestr <- coef(object)
  b.unrestr <- con_zap_small(b.unrestr, vcov(object), control$tol)
  # ML unconstrained MSE
  Sigma <- vcov(object)
  # number of parameters
  p <- length(coef(object))
  # sample size
  n <- dim(X)[1]
  # compute log-likelihood
  residuals    <- object$residuals
  object.restr <- list(residuals = residuals, weights = weights)
  ll.unrestr   <- con_loglik_lm(object.restr)

  # defaults for the output list; replaced by their FIML counterparts below
  fitted.unrestr <- object$fitted.values
  R2.unrestr     <- so$r.squared
  df.resid.out   <- object$df.residual

  if (missing == "fiml") {
    # replace the complete-case quantities by their FIML counterparts
    b.unrestr <- fiml$est
    b.unrestr <- con_zap_small(b.unrestr, vcov(object), control$tol)
    Sigma <- fiml$VCOV
    s2    <- fiml$sigma2
    n     <- fiml$N
    # observed-data log-likelihood of the (saturated) joint normal model
    ll.unrestr <- fiml$loglik
    # fitted values and residuals are only available for rows with
    # completely observed model variables (NA otherwise)
    Zx <- fiml$Z[, 1L + seq_len(fiml$nx), drop = FALSE]
    fitted.unrestr <- as.numeric(cbind(1, Zx) %*% b.unrestr)
    residuals      <- as.numeric(fiml$Z[, 1L]) - fitted.unrestr
    # model-implied R-squared
    R2.unrestr   <- fiml_R2(b.unrestr, s2, fiml$Sigma, fiml$nx)
    df.resid.out <- n - p
  }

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
  
  ## if only new parameters are defined and no constraints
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
  
  if (rAmat$rank < nrow(Amat) &&
             !(se %in% c("none", "boot.model.based", "boot.standard")) &&
             rAmat$rank != 0L) {
    se <- "none"
    warning(paste("Restriktor Warning: No standard errors could be computed, because",
                  "the constraint matrix must be full row-rank. Try", 
                  "se = \"boot.model.based\" or \"boot.standard\"."), call. = FALSE)
  }
  
  
  ## some checks
  if (ncol(Amat) != length(b.unrestr)) {
    stop(paste("restriktor ERROR: length coefficients and the number of",
         "columns constraints-matrix must be identical"), call. = FALSE)
  }
  
  if (!(nrow(Amat) == length(bvec))) {
    stop("nrow(Amat) != length(bvec)")
  }
  

  timing$constraints <- (proc.time()[3] - start.time)
  start.time <- proc.time()[3]
  
  # compute residual degrees of freedom, corrected for equality constraints.
  # (object$df.residual does not count observations with a zero weight)
  df.residual <- (if (missing == "fiml") n - p else object$df.residual) +
    con_rank_Amat(Amat[seq_len(meq), , drop = FALSE])
  
  
  # check if the constraints are not in line with the data, else skip optimization
  if (all(Amat %*% c(b.unrestr) - bvec >= 0 * bvec) && meq == 0) {
    b.restr  <- b.unrestr
    
    OUT <- list(CON         = CON,
                call        = mc,
                timing      = timing,
                parTable    = parTable,
                b.unrestr   = b.unrestr,
                b.restr     = b.unrestr,
                residuals   = residuals, # unweighted residuals
                fitted      = fitted.unrestr,
                weights     = weights,
                df.residual = df.resid.out,
                R2.org      = R2.unrestr,
                R2.reduced  = R2.unrestr,
                s2          = s2,
                loglik      = ll.unrestr,
                Sigma       = Sigma,
                constraints = Amat,
                rhs         = bvec,
                neq         = meq,
                wt.bar      = NULL,
                iact        = 0L,
                bootout     = NULL,
                control     = control)
  } else {
    if (missing == "fiml") {
      # restricted FIML estimates via ECM with a quadratic-programming
      # M-step for the constrained regression coefficients
      ecm <- fiml_ecm_restricted(fiml, Amat = Amat, bvec = bvec, meq = meq,
                                 max.iter = fiml$control$max.iter,
                                 tol      = fiml$control$tol,
                                 verbose  = verbose)
      b.restr <- ecm$b.restr
        names(b.restr) <- names(b.unrestr)
      b.restr <- con_zap_small(b.restr, vcov(object), control$tol)

      timing$optim <- (proc.time()[3] - start.time)
      start.time <- proc.time()[3]

      Zx <- fiml$Z[, 1L + seq_len(fiml$nx), drop = FALSE]
      fitted <- as.numeric(cbind(1, Zx) %*% b.restr)
      residuals <- as.numeric(fiml$Z[, 1L]) - fitted

      # observed-data log-likelihood under the order restrictions
      ll.restr <- ecm$loglik
      s2 <- ecm$sigma2
      R2.reduced <- fiml_R2(b.restr, s2, ecm$Sigma, fiml$nx)

      if (debug) {
        print(list(loglik.restr = ll.restr))
      }

      # active constraints
      slack <- abs(Amat %*% b.restr - bvec)
      iact <- which(slack < sqrt(.Machine$double.eps))
      if (length(iact) == 0L) { iact <- 0L }
    } else {
    # compute constrained estimates using quadprog
    out.solver <- con_solver_lm(X         = X,
                                y         = y,
                                w         = weights,
                                Amat      = Amat,
                                bvec      = bvec,
                                meq       = meq,
                                absval    = ifelse(is.null(control$absval),
                                                sqrt(.Machine$double.eps),
                                                control$absval),
                                maxit     = ifelse(is.null(control$maxit), 1e04,
                                                control$maxit))
    out.QP <- out.solver$qp
    b.restr <- out.QP$solution
      names(b.restr) <- names(b.unrestr)
    b.restr <- con_zap_small(b.restr, vcov(object), control$tol)

    timing$optim <- (proc.time()[3] - start.time)
    start.time <- proc.time()[3]

    # lm
    if (ncol(y) == 1L) {
      fitted <- X %*% b.restr
      residuals <- y - fitted

      # compute log-likelihood
      object.restr <- list(residuals = residuals, weights = weights)
      ll.restr <- con_loglik_lm(object.restr)

      if (debug) {
        print(list(loglik.restr = ll.restr))
      }

      # compute R^2
      if (is.null(weights)) {
        mss <- if (attr(object$terms, "intercept")) {
          sum((fitted - mean(fitted))^2)
        } else { sum(fitted^2) }
        rss <- sum(residuals^2)
      } else {
        mss <- if (attr(object$terms, "intercept")) {
          m <- sum(weights * fitted / sum(weights))
          sum(weights * (fitted - m)^2)
        } else { sum(weights * fitted^2) }
        rss <- sum(weights * residuals^2)
      }
      R2.reduced <- mss / (mss + rss)

      # compute weighted residuals
      if (is.null(weights)) {
        s2 <- sum(residuals^2) / df.residual
      } else {
        s2 <- sum(weights * residuals^2) / df.residual
      }
    } else {
      stop("mlm not supported. Switch to conMLM.")
    }
    if (!is.null(offset)) {
      fitted <- fitted + offset
    }
    iact <- out.QP$iact
    }

    OUT <- list(CON         = CON,
                call        = mc,
                timing      = timing,
                parTable    = parTable,
                b.unrestr   = b.unrestr,
                b.restr     = b.restr,
                residuals   = residuals, # unweighted residuals
                fitted      = fitted,
                weights     = weights,
                df.residual = df.resid.out,
                R2.org      = R2.unrestr,
                R2.reduced  = R2.reduced,
                s2          = s2,
                loglik      = ll.restr,
                Sigma       = Sigma,
                constraints = Amat,
                rhs         = bvec,
                neq         = meq,
                wt.bar      = NULL,
                iact        = iact,
                bootout     = NULL,
                control     = control)
  }

  # original object
  OUT$model.org <- object
  # type standard error
  OUT$se <- se
  if (missing == "fiml") {
    OUT$missing   <- "fiml"
    OUT$auxiliary <- auxiliary
    OUT$fiml <- list(N              = fiml$N,
                     loglik.unrestr = fiml$loglik,
                     sigma2.unrestr = fiml$sigma2,
                     iter           = fiml$iter,
                     converged      = fiml$converged)
    # observed FIML information matrix of the coefficients
    OUT$information <- chol2inv(chol(Sigma))
    dimnames(OUT$information) <- dimnames(Sigma)
    # con_augmented_information() derives the information from crossprod(X);
    # supply a matrix square root of the FIML information instead
    X <- chol(OUT$information)
  } else {
    OUT$missing <- "none"
    # for weighted least squares the information is based on the weighted
    # model matrix; con_augmented_information() below then also derives the
    # Lagrange multipliers from crossprod(X) = X'WX
    if (!is.null(weights)) {
      X <- sqrt(weights) * X
    }
    OUT$information <- 1/s2 * crossprod(X)
  }
  
  ## compute standard errors based on the augmented inverted information matrix or
  ## based on the standard bootstrap or model.based bootstrap
  if (se != "none") {
    is.augmented <- TRUE
    if (all(c(Amat) == 0)) { 
      # unrestricted case
      is.augmented <- FALSE
    } 
    
    if (se %in% c("boot.model.based", "boot.standard") && !is.null(seed)) {
      set.seed(seed)
    }
    if (!(se %in% c("boot.model.based", "boot.standard"))) {
      information.inv <- try(con_augmented_information(information  = OUT$information, 
                                                       is.augmented = is.augmented,
                                                       X            = X, 
                                                       b.unrestr    = b.unrestr, 
                                                       b.restr      = b.restr,
                                                       Amat         = Amat, 
                                                       bvec         = bvec, 
                                                       meq          = meq), silent = TRUE)

      if (inherits(information.inv, "try-error")) {
        stop(paste("Restriktor Warning: No standard errors could be computed.",
                   "Try to set se = \"none\", \"boot.model.based\" or \"boot.standard\"."), 
             call. = FALSE)
      }
        
      attr(OUT$information, "inverted")  <- information.inv$information
      attr(OUT$information, "augmented") <- information.inv$information.augmented
      if (debug) {
        print(list(information = OUT$information))
      }
    } else if (se == "boot.model.based") {
      con_check_boot_intercept(object, Amat)
      
      OUT$bootout <- con_boot_lm(object      = object, 
                                 B           = B, 
                                 fixed       = TRUE, 
                                 Amat        = Amat,
                                 bvec        = bvec, 
                                 meq         = meq, 
                                 se          = "none",
                                 mix_weights = "none")
      if (debug) {
        print(list(bootout = OUT$bootout))
      }
    } else if (se == "boot.standard") {
      OUT$bootout <- con_boot_lm(object      = object, 
                                 B           = B, 
                                 fixed       = FALSE, 
                                 Amat        = Amat,
                                 bvec        = bvec, 
                                 meq         = meq, 
                                 se          = "none",
                                 mix_weights = "none")
      if (debug) {
        print(list(bootout = OUT$bootout))
      }
    }
    timing$standard.error <- (proc.time()[3] - start.time)
    start.time <- proc.time()[3]
  }
  
  
  ## FIXME
  # check if ceq only! It might happen that nrow(amat) < meq
  # if restriktor is called from goric() (inherits(x, goric)) than something goes wrong.
  ##
  
  
  ## determing level probabilities
  # start timing
  start.time <- proc.time()[3]
  # compute chi-square-bar weights
  if (mix_weights != "none" && inherits(object, "goric")) {
    # here we deal with possible range restrictions and are considered as ceq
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
  
  class(OUT) <- c("restriktor", "conLM")
    
  OUT
}
