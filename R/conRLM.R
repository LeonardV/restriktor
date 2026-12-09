#compute restrikted robust estimates
conRLM.rlm <- function(object, constraints = NULL, se = "standard", 
                       B = 999, rhs = NULL, neq = 0L,
                       mix_weights = "pmvnorm", seed = NULL, control = list(),
                       verbose = FALSE, debug = FALSE, ...) { 
  # the arguments 'parallel', 'ncpus' and 'cl' have been removed: warn and
  # call again without them (see con_parallel.R)
  .mc_par <- con_strip_parallel_args(match.call())
  if (!is.null(.mc_par)) return(eval(.mc_par, parent.frame()))
  
  # check class
  if (!(class(object)[1] == "rlm")) {
    stop("restriktor ERROR: object must be of class rlm.")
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
  if (!(se %in% c("none","standard","const","boot.model.based","boot.standard","HC","HC0",
                  "HC1","HC2","HC3","HC4","HC4m","HC5",
                  "HAC","kernHAC","NeweyWest"))) {
    stop("restriktor ERROR: standard error method ", sQuote(se), " unknown.")
  }
  if (se %in% c("HAC","kernHAC","NeweyWest") &&
      !requireNamespace("sandwich", quietly = TRUE)) {
    stop("restriktor ERROR: se = ", sQuote(se),
         " requires the 'sandwich' package. Please install it.", call. = FALSE)
  }
  # check method to compute chi-square-bar weights
  if (!(mix_weights %in% c("pmvnorm", "boot", "none"))) {
    stop("restriktor ERROR: ", sQuote(mix_weights), " method unknown. Choose from \"pmvnorm\", \"boot\", or \"none\"")
  }
  
  # original model function call
  call.org <- as.list(object$call)[-1L]
  # M or MM estimation?
  method <- call.org[["method"]]
  if (is.null(method)) { 
    object$call[["method"]] <- "M"
  }
  # check (only tukey's bisquare supported). The psi function of the fitted
  # object is compared (not the call), so that, e.g., psi = MASS::psi.bisquare
  # is recognized as well.
  if (!identical(body(object$psi), body(MASS::psi.bisquare))) {
    stop("restriktor ERROR: only tukey's bisquare loss function is supported, use method = \"MM\" ",
         "or psi = psi.bisquare.", call. = FALSE)
  }
  
  # timing
  start.time0 <- start.time <- proc.time()[3]; timing <- list()
  
  # store call
  mc <- match.call()
  # rename for internal use
  Amat <- constraints
  bvec <- rhs
  meq  <- neq
  
  # response varialbe
  y <- as.matrix(object$model[, attr(object$terms, "response")])
  # model matrix
  X  <- model.matrix(object)[ , ,drop = FALSE]
  # model summary
  so <- summary(object)
  # weights (object$weights; weights(object) is padded with NAs in case of
  # na.action = na.exclude)
  weights <- object$weights
  # unrestrikted coefficients
  b.unrestr <- coef(object)
  b.unrestr <- con_zap_small(b.unrestr, vcov(object), control$tol)
  # unrestrikted estimate of scale
  scale <- object$s
  # vcov(object) incorrect! The rlm() function uses a robust sum of squares. 
  ## Yohai (1987, p. 648). Eq. 4.2, 4.3 and 4.4.
  # (for homoscedastic regression)
  # The additional arguments of the rlm() call (e.g., maxit, acc, c): their
  # values, evaluated in the environment of the model (in the call they are
  # unevaluated expressions). Note: [["c"]] and not $c, which partially
  # matches, e.g., 'contrasts'.
  call.org <- con_rlm_call_args(object)
  cc <- if (is.null(call.org[["c"]])) 4.685061 else call.org[["c"]]
  # prior weights. inverse-variance weights (default): rlm() fits sqrt(w) * y 
  # on sqrt(w) * X. case weights (wt.method = "case"): observation i counts 
  # w_i times. in both cases the information is based on sqrt(w) * X.
  rw <- con_rlm_weights(object, nrow(X))
  Xw <- sqrt(rw$w) * X
  res <- rw$sqw * (y - X %*% b.unrestr)
  rstar <- res / scale
  a <- sum(rw$cw * tukeyChi(rstar, cc, deriv = 1)^2) / sum(rw$cw)
  b <- sum(rw$cw * tukeyChi(rstar, cc, deriv = 2)) / sum(rw$cw)
  tau2 <- scale^2 * a/b^2
  # (X'X)^-1 from the QR decomposition (as in lm), which does not break down 
  # for predictors on very different scales
  qr.Xw <- qr(Xw)
  XtX.inv <- matrix(NA_real_, ncol(Xw), ncol(Xw), dimnames = list(colnames(Xw), colnames(Xw)))
  XtX.inv[qr.Xw$pivot, qr.Xw$pivot] <- chol2inv(qr.R(qr.Xw))
  if (qr.Xw$rank < ncol(Xw)) {
    XtX.inv <- solve(crossprod(Xw))
  }
  Sigma <- tau2 * XtX.inv
  dimnames(Sigma) <- list(colnames(X), colnames(X))
  # a scale estimate used for the standard errors
  stddev <- sqrt(tau2) #so$stddev
  # residuals
  residuals <- object$residuals # NOT working residual (and not padded with NAs)
  # sample size
  #n <- dim(X)[1]
  # number of parameters
  p <- dim(X)[2]
  # compute the loglikelihood
  ll.unrestr <- con_loglik_lm(object)
  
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
  } else if (is.null(constraints)) { # no constraints specified - needed for GORIC to include unconstrained model
    CON <- NULL
    parTable <- NULL
    Amat <- rbind(rep(0L, p))
    bvec <- rep(0L, nrow(Amat))
    meq  <- 0L
  } 
  
  if (length(Amat) == 0L) {
    Amat <- rbind(rep(0L, p))
    bvec <- rep(0L, nrow(Amat))
    meq  <- 0L
  }
  
  ## create list for warning messages
  messages <- list()
  
  ## check if constraint matrix is of full-row rank. 
 #  rAmat <- GaussianElimination(t(Amat))
 #  if (mix_weights == "pmvnorm") {
 #    if (rAmat$rank < nrow(Amat) && rAmat$rank != 0L) {
 #      messages$mix_weights <- paste(
 #        "restriktor Message: Since the constraint matrix is not full row-rank, the level probabilities 
 # are calculated using mix_weights = \"boot\" (the default is mix_weights = \"pmvnorm\").
 # For more information see ?restriktor.\n"
 #      )
 #      mix_weights <- "boot"
 #    }
 #  } else 
  Amat_meq_PT <- PT_Amat_meq(Amat, meq)
  rAmat <- Amat_meq_PT$RREF
  
  if (rAmat$rank < nrow(Amat) &&
             !(se %in% c("none", "boot.model.based", "boot.standard")) &&
             rAmat$rank != 0L) {
    se <- "none"
    warning(paste("Restriktor Warning: No standard errors could be computed, because",
                  "the constraint matrix must be full row-rank.",
                  "Try se = \"boot.model.based\" or \"boot.standard\"."))
  }
  

  ## some checks
  if (ncol(Amat) != length(b.unrestr)) {
    stop(paste("restriktor ERROR: the columns of constraints does not", 
         "match with the number of parameters."))
  }
  
  if (!(nrow(Amat) == length(bvec))) {
    stop("nrow(Amat) != length(bvec)")
  }
  
  timing$constraints <- (proc.time()[3] - start.time)
  start.time <- proc.time()[3]
  
  # compute R-squared 
  # acknowledgement: code taken from the lmrob() function from the robustbase package
  wgt <- object$w
  df.int <- ifelse(attr(object$terms, "intercept"), 1L, 0L)
  y.mean <- if (df.int == 1L) { 
    sum(wgt * y) / sum(wgt) 
    } else { 0L }
  yMy <- sum(wgt * (y - y.mean)^2)
  rMr <- sum(wgt * residuals^2)
  # tukey's bi-square correction
  correc <- 1.207617 
  R2.org <- (yMy - rMr) / (yMy + rMr * (correc - 1))
  
  start.time <- proc.time()[3]
  
  # # check if the constraints are in line with the data    
  if (all(Amat %*% c(b.unrestr) - bvec >= 0 * bvec) && meq == 0) {  
    b.restr   <- b.unrestr
    #scale.restr <- scale
    
    OUT <- list(CON         = CON,
                call        = mc,
                timing      = timing,
                parTable    = parTable,
                b.unrestr   = b.unrestr,
                b.restr     = b.unrestr,
                residuals   = residuals,
                wresid      = object$wresid,
                fitted      = object$fitted.values,
                weights     = weights,  # prior weights
                wgt         = object$w, # weights used in the IWLS process
                scale       = object$s, 
                stddev      = stddev,
                psi         = object$psi,
                R2.org      = R2.org,
                R2.reduced  = R2.org,
                df.residual = con_rlm_df_residual(object),
                loglik      = ll.unrestr, 
                Sigma       = Sigma, 
                constraints = Amat, 
                rhs         = bvec, 
                neq         = meq, 
                wt.bar      = NULL,
                iact        = 0L,
                converged   = object$converged, 
                iter        = object$conv,
                bootout     = NULL, 
                control     = control)
  } else {
    # collect all original model arguments (see con_rlm_call_args() above) 
    # and add constraints
    CALL <- c(call.org, list(x = X, y = y, weights = weights,
                             psi = psi.bisquare, 
                             Amat = Amat, bvec = bvec, meq = meq))
    
    # fit constrained robust liner model
    rfit <- do.call("conRLM_fit", CALL)
    
    timing$conRLM.fit <- (proc.time()[3] - start.time)
    start.time <- proc.time()[3]
    
    # constrained coefs
    b.restr <- coefficients(rfit)
      names(b.restr) <- names(b.unrestr)
    b.restr <- con_zap_small(b.restr, vcov(object), control$tol)
    fitted <- rfit$fitted
    residuals <- rfit$residuals
    # psi(resid/scale) these are the weights used for downweighting the cases.
    wgt <- rfit$w
    # compute loglik
    ll.restr <- con_loglik_lm(rfit)
    
    if (debug) {
      print(list(loglik.restr = ll.restr))
    }
    
    # compute correct stddev
    scale <- rfit$s
    res <- rw$sqw * (y - X %*% b.restr)
    rstar <- res / scale
    a <- sum(rw$cw * tukeyChi(rstar, cc, deriv = 1)^2) / sum(rw$cw)
    b <- sum(rw$cw * tukeyChi(rstar, cc, deriv = 2)) / sum(rw$cw)
    tau2 <- scale^2 * a/b^2
    stddev <- sqrt(tau2)
    
    
    #R^2 under the restricted object
    df.int <- if (attr(object$terms, "intercept")) { 1L } else { 0L }
    resp.mean <- if (df.int == 1L) { sum(wgt * y) / sum(wgt) } else { 0 }
    yMy <- sum(wgt * (y - resp.mean)^2)
    rMr <- sum(wgt * residuals^2)
    # tukey's bi-square correction
    correc <- 1.207617 
    R2.reduced <- (yMy - rMr) / (yMy + rMr * (correc - 1))
    
    OUT <- list(CON         = CON,
                call        = mc,
                timing      = timing,
                parTable    = parTable,
                b.unrestr   = b.unrestr,
                b.restr     = b.restr,
                residuals   = residuals,
                wresid      = rfit$wresid,
                fitted      = fitted,
                weights     = weights,
                wgt         = wgt, 
                scale       = scale,
                stddev      = stddev,
                R2.org      = R2.org,
                R2.reduced  = R2.reduced,
                df.residual = con_rlm_df_residual(object), 
                loglik      = ll.restr, 
                Sigma       = Sigma, 
                constraints = Amat, 
                rhs         = bvec, 
                neq         = meq, 
                wt.bar      = NULL,
                iact        = rfit$iact,
                converged   = rfit$converged, 
                iter        = rfit$conv,
                bootout     = NULL, 
                control     = control)
  }
  
  OUT$model.org <- object
  OUT$se <- se 
  OUT$information <- 1 / stddev^2 * crossprod(Xw)
  if (se != "none") {
    is.augmented <- TRUE
    if (all(c(Amat) == 0)) { 
      # unrestricted case
      is.augmented <- FALSE
    } 
    
    if (se %in% c("boot.model.based", "boot.standard") && !is.null(seed)) {
      set.seed(seed)
    }
    if (!(se %in% c("boot.model.based","boot.standard"))) {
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
                   "Try to set se = \"none\", \"boot.model.based\" or \"boot.standard\"."))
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
  
  class(OUT) <- c("restriktor", "conRLM", "conLM")
  
  OUT

}


# prior weights of an rlm object, in the form in which they enter the
# estimating equations: sum_i cw_i * sqw_i * psi(e_i) * x_i = 0, with
# e_i = sqw_i * r_i / s (note that cw_i * sqw_i^2 = w_i). for inverse-variance weights (default):
# sqw = sqrt(w) and cw = 1; for case weights (wt.method = "case"): sqw = 1 and
# cw = w. without weights all are 1.
con_rlm_weights <- function(object, n) {
  w <- object$weights
  if (is.null(w)) {
    w <- rep(1, n)
  }
  is.case <- con_rlm_wt_method(object) == "case"
  list(w   = w,
       sqw = if (is.case) rep(1, n) else sqrt(w),
       cw  = if (is.case) w else rep(1, n))
}



# The weighting method of an rlm object: "inv.var" (default) or "case". The
# argument wt.method of the rlm() call is evaluated in the environment of the
# model formula and matched as rlm() does, so that wt.method = "case" is also
# recognised when it is specified via a variable (wt.method = wm) or 
# abbreviated (wt.method = "c"). (summary.rlm() compares the unevaluated 
# call with "case" and then uses n - p residual degrees of freedom.)
con_rlm_wt_method <- function(object) {
  wt.method <- object$call[["wt.method"]]
  if (is.null(wt.method)) {
    return("inv.var")
  }
  if (!is.character(wt.method)) {
    env <- tryCatch(environment(formula(object)), error = function(e) NULL)
    if (is.null(env)) {
      env <- globalenv()
    }
    wt.method <- tryCatch(eval(wt.method, env), error = function(e) NULL)
  }
  if (!is.character(wt.method) || length(wt.method) == 0L) {
    return("inv.var")
  }
  # (the default of rlm() is the vector c("inv.var", "case"): the first)
  out <- c("inv.var", "case")[pmatch(wt.method[1L], c("inv.var", "case"))]
  if (is.na(out)) "inv.var" else out
}


# residual degrees of freedom of an rlm object: n - p, and sum(w) - p for 
# case weights (as for the fit on the replicated rows); see 
# con_rlm_wt_method().
con_rlm_df_residual <- function(object) {
  p <- sum(!is.na(coef(object)))
  w <- object$weights
  if (!is.null(w) && con_rlm_wt_method(object) == "case") {
    sum(w) - p
  } else {
    length(object$residuals) - p
  }
}


# The additional arguments of an rlm() call (those that are not replaced by
# conRLM.rlm(): e.g., method, maxit, acc, init, scale.est, k2, wt.method, c),
# evaluated in the environment of the model formula. In the call they are
# unevaluated expressions (e.g., maxit = B); evaluated inside restriktor, a
# variable would not be found or be confused with a variable of restriktor.
con_rlm_call_args <- function(object) {
  args <- as.list(object$call)[-1L]
  drop <- c("formula", "data", "subset", "na.action", "model", "x.ret", 
            "y.ret", "contrasts", "weights", "psi", "X", "x", "y")
  args <- args[!(names(args) %in% drop) & names(args) != ""]
  env <- tryCatch(environment(formula(object)), error = function(e) NULL)
  if (is.null(env)) {
    env <- globalenv()
  }
  for (nm in names(args)) {
    # (a value, e.g., after con_freeze_call(), evaluates to itself)
    val <- tryCatch(eval(args[[nm]], env), error = function(e) {
      stop("\nrestriktor ERROR: the argument ", sQuote(nm), " of the rlm() call (",
           paste(deparse(args[[nm]]), collapse = " "), ") could not be evaluated: ",
           conditionMessage(e), call. = FALSE)
    })
    args[nm] <- list(val)
  }
  args[!vapply(args, is.null, logical(1))]
}
