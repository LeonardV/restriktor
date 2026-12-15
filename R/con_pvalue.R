# The rank of a constraint matrix. The rows are scaled to unit length first:
# the rank should not depend on how a restriction is written (x + z > 0 and
# 1e8*x + 1e8*z > 0 are the same restriction), while qr() uses an absolute
# tolerance. con_normalize_rows() leaves zero rows as they are.
con_normalize_rows <- function(Amat) {
  Amat <- as.matrix(Amat)
  if (nrow(Amat) == 0L) return(Amat)
  nrm <- sqrt(rowSums(Amat^2))
  nrm[!is.finite(nrm) | nrm == 0] <- 1
  Amat / nrm
}
con_rank_Amat <- function(Amat) {
  Amat <- as.matrix(Amat)
  if (nrow(Amat) == 0L || ncol(Amat) == 0L) return(0L)
  qr(con_normalize_rows(Amat))$rank
}

# Align chi-bar-square weights with the type A convention wt.bar[k+1] <->
# chi2_k, k = 0:(r - meq), with r the rank of Amat. mix_weights = "pmvnorm" 
# (only used for a full row-rank Amat) stores exactly r - meq + 1 weights. 
# mix_weights = "boot" stores level probabilities for the dimensions 0:p 
# (p = number of parameters) of the projection; the dimension is p minus the
# number of linearly independent active restrictions, so it lies between 
# p - r and p - meq, which corresponds to k = 0 ... r - meq. With redundant
# restrictions (e.g., g1 < g2; g2 < g3; g1 < g3) r is smaller than nrow(Amat):
# the number of rows would shift the degrees of freedom (or give negative 
# indices if nrow(Amat) > p). The rank is returned as attribute 'rank.Amat'.
con_wt_bar_align <- function(wt.bar, Amat, meq = 0L) {
  Amat <- as.matrix(Amat)
  p <- ncol(Amat)
  r <- con_rank_Amat(Amat)
  # (the weights stored by the conTest*() functions as attribute of the 
  # p-value have no attribute 'method'; with length p + 1 they are level
  # probabilities; if r - meq = p, the window is the whole vector)
  if (length(wt.bar) == p + 1L) {
    idx <- (p - r + 1L):(p - meq + 1L)
    wt.bar.attr <- attributes(wt.bar)
    wt.bar.attr$names <- NULL
    wt.bar <- as.numeric(wt.bar)[idx]
    attributes(wt.bar) <- c(attributes(wt.bar), wt.bar.attr)
  }
  attr(wt.bar, "rank.Amat") <- r
  wt.bar
}

# mixture of F distributions.
con_pvalue_Fbar <- function(wt.bar, Ts.org, df.residual, type = "A",
                            Amat, bvec, meq = 0L, meq.alt = 0L) {

  # align the weights with the type A convention wt.bar[k+1] <-> chi2_k,
  # k = 0:(r - meq), with r the rank of Amat (see con_wt_bar_align())
  wt.bar <- con_wt_bar_align(wt.bar, Amat, meq)
  r <- attr(wt.bar, "rank.Amat")
  attr(wt.bar, "rank.Amat") <- NULL

  if (type == "global") {
    # compute df
    bvecG <- attr(bvec, "bvec.global")
    # (AmatG = rbind(AmatX, Amat): its rank, not its number of rows, see
    # con_test_global())
    AmatG <- attr(Amat, "Amat.global")
    rG <- if (is.null(AmatG)) length(bvecG) else con_rank_Amat(AmatG)
    df.bar <- (rG - r):(rG - meq)
    
    ## for testing purposes
    # r <- qr(attr(Amat, "Amat_global"))$rank
    # q <- qr(Amat)$rank
    # i <- 0:q
    # 1 - pfbar(Ts.org, df1 = r-q+i, df2 = df.residual, wt.bar = wt.bar)
    
    ## p value based on the f-distribution
    pvalue <- 1 - pfbar(Ts.org, df1 = df.bar, df2 = df.residual, wt.bar = wt.bar)
    
    # 
    # if (wt.method == "boot") {
    #   pvalue <- 1 - pfbar(Ts.org, df1 = df.bar, df2 = df.residual,
    #                       wt.bar = wt.bar[idx.start:idx.end])
    # } else if (wt.method == "pmvnorm") {
    #   pvalue <- 1 - pfbar(Ts.org, df1 = df.bar, df2 = df.residual,
    #                       wt.bar = wt.bar)
    # } else {
    #   stop("restriktor ERROR: mix_weights method ", sQuote(wt.method), " unknown.")
    # }
  } else if(type == "A") {
    # compute df
    df.bar <- 0:(r - meq)
    ## p value based on F-distribution or chi-square distribution
    pvalue <- 1 - pfbar(Ts.org, df1 = df.bar, df2 = df.residual,
                        wt.bar = wt.bar)
    
    # if (wt.method == "boot") {
    #   pvalue <- 1 - pfbar(Ts.org, df1 = df.bar, df2 = df.residual,
    #                       wt.bar = wt.bar[idx.start:idx.end])
    # } else if (wt.method == "pmvnorm") {
    #   pvalue <- 1 - pfbar(Ts.org, df1 = df.bar, df2 = df.residual,
    #                       wt.bar = wt.bar)
    # } else {
    #   stop("restriktor ERROR: mix_weights method ", sQuote(wt.method), " unknown.")
    # }
  } else if (type == "B") {
    # compute df
    df.bar <- (meq - meq.alt):(r - meq.alt)
    ## p value based on F-distribution or chi-square distribution
    pvalue <- 1 - pfbar(Ts.org, df1 = df.bar, df2 = df.residual,
                        wt.bar = rev(wt.bar))
    
    # if (wt.method == "boot") {
    #   pvalue <- 1 - pfbar(Ts.org, df1 = df.bar, df2 = df.residual,
    #                       wt.bar = rev(wt.bar[idx.start:idx.end]))
    # } else if (wt.method == "pmvnorm") {
    #   pvalue <- 1 - pfbar(Ts.org, df1 = df.bar, df2 = df.residual,
    #                       wt.bar = rev(wt.bar))
    # } else {
    #   stop("restriktor ERROR: mix_weights method ", sQuote(wt.method), " unknown.")
    # }
  } else  {
    stop("hypothesis test type ", sQuote(type), " unknown.")
  }

  out <- pvalue
    attr(out, "wt.bar") <- wt.bar
    attr(out, "df.bar") <- df.bar
    attr(out, "df.residual") <- df.residual
  
  out    
}


############################ parametric bootstrap ##############################
con_pvalue_boot_parametric <- function(model, Ts.org, 
                                       type     = "A",
                                       test     = "F", 
                                       neq.alt  = 0L, 
                                       R        = 9999, 
                                       p.distr  = rnorm, 
                                       seed     = NULL, 
                                       warn     = -1L,
                                       control  = NULL,
                                       verbose  = FALSE, ...) {

  # 'warn' only applies to the warnings of the bootstrap refits; only this
  # option is changed and it is restored before the function issues its own
  # warnings (see below).
  old_warn <- options(warn = warn)
  on.exit(options(old_warn), add = TRUE)

  # the conTest*() functions pass the number of equalities that are maintained
  # under the alternative as 'meq.alt'
  ldots <- list(...)
  if (!is.null(ldots$meq.alt)) {
    neq.alt <- ldots$meq.alt
  }
  
  # do not leave the RNG of the user in a fixed state (set.seed(seed + b))
  if (!is.null(seed)) {
    old_rng <- con_rng_state()
    on.exit(con_rng_restore(old_rng), add = TRUE)
  }
  
  model.org <- model$model.org

  # refit-able on a parallel worker as well (see con_freeze_call())

  model.org <- con_freeze_call(model.org)
  if (inherits(model.org, "mlm")) {
    stop("restriktor ERROR: bootstrap p-values are not available (yet) for ",
         "multivariate linear models (mlm).", call. = FALSE)
  }
  fam <- family(model.org)
  
  X <- model.matrix(model)[,,drop=FALSE]
  n <- dim(X)[1]

  # constraints   
  Amat <- model$constraints
  bvec <- model$rhs
  meq  <- model$neq
  
  # the type of the hypothesis test (the global test that equals the type A
  # test carries the attribute type.org)
  type.chr <- as.character(type)
  
  # p.distr = rnorm (the default) cannot generate the response of a 
  # non-gaussian model
  if (!(fam$family %in% c("gaussian")) && 
      identical(body(p.distr), body(stats::rnorm))) {
    stop("\nrestriktor ERROR: the parametric bootstrap with p.distr = rnorm ",
         "(the default) is not available for the ", sQuote(fam$family), 
         " family: the bootstrap response must be a valid response for this ",
         "family. Specify a suitable p.distr (e.g., p.distr = rbinom, size = 1, ",
         "prob = 0.5 or p.distr = rpois, lambda = 1), or use boot = \"no\".", 
         call. = FALSE)
  }
  
  ## The bootstrap response is generated under the null hypothesis. For the
  ## global, type A and type B tests this is the least favourable null: all 
  ## restrictions are active (Amat %*% beta = bvec). The test statistics are 
  ## invariant to the location within this set and to the scale, so y* is 
  ## generated without systematic part (beta = 0) and, if bvec != 0, shifted 
  ## by q (to relocate the vertex to its origin).
  ystar.shift <- 0L
  ystar.mean  <- NULL
  ystar.scale <- 1
  # An offset is a fixed part of the linear predictor: it is part of the 
  # generated response, because con_pvalue_boot_refit() refits the model with
  # the offset (otherwise, an offset of 5*x would be simulated as a slope of
  # -5 for x). (Linear models only: with a non-identity link the response is
  # not generated on the scale of the linear predictor.)
  boot.off <- model.offset(model.org$model)
  if (!is.null(boot.off) && fam$family == "gaussian" && fam$link == "identity") {
    ystar.shift <- -as.vector(boot.off)
  }
  if (!all(bvec == 0)) {
    if (!(fam$family %in% c("gaussian"))) {
      stop("restriktor ERROR: for the ", sQuote(fam$family), " family, relocated cones are not supported (yet).")
    }
    if (con_all_active_feasible(Amat, bvec)) {
      #q <- t(R) %*% solve(R%*%t(R)) %*% bvec
      shift.q <- MASS::ginv(Amat) %*% bvec
      shift.q[abs(shift.q) < ifelse(is.null(control$tol), 
                                    sqrt(.Machine$double.eps), control$tol)] <- 0L
      ystar.shift <- ystar.shift + as.vector(X %*% -shift.q)
    } else if (type.chr == "B") {
      # Not all restrictions can be active at the same time (e.g., the range
      # restriction -1 < x1 < 1): the point ginv(Amat) %*% bvec does not
      # satisfy Amat %*% beta = bvec; it lies in the interior of the
      # restricted parameter space (e.g., the centre of the range), where 
      # the null distribution of the type B statistic is degenerate (the
      # p-values would be far too small). There is no vertex, and the
      # statistic is no longer invariant to the location and the scale. The 
      # bootstrap response is therefore generated under the restricted
      # estimates (as the model-based bootstrap does):
      #   y* = X %*% b.restr + s * e*,  e* ~ p.distr,
      # with s the residual standard deviation of the unrestricted model.
      ystar.mean <- as.vector(X %*% model$b.restr)
      off <- model.offset(model.org$model)
      if (!is.null(off)) {
        ystar.mean <- ystar.mean + as.vector(off)
      }
      # (gaussian glm with a non-identity link)
      ystar.mean <- fam$linkinv(ystar.mean)
      ystar.scale <- con_pvalue_boot_scale(model.org)
    } else {
      stop("\nrestriktor ERROR: the parametric bootstrap is not available for ",
           "hypothesis test type ", sQuote(type.chr), " with these restrictions: ",
           "not all restrictions can be active at the same time (e.g., range ",
           "restrictions).", call. = FALSE)
    }
  }
  

  # prior weights of a weighted (robust) linear model; the bootstrap errors
  # are scaled by 1/sqrt(w) (not for glm, nor for rlm frequency weights)
  boot.w <- con_pvalue_boot_weights(model.org)

  Ts.boot <- vector("numeric", R)
   rng_kind <- RNGkind()
   fn <- function(b) {
    if (!is.null(seed)) {
      # (with the RNG kind of the calling session, see con_set_seed())
      con_set_seed(seed + b, rng_kind)
    }  
    if (!exists(".Random.seed", envir = .GlobalEnv))
      runif(1)
      RNGstate <- .Random.seed

    ystar <- p.distr(n)
    # weighted (robust) linear model: var(e_i) = sigma^2 / w_i
    if (!is.null(boot.w)) {
      ystar <- ystar / sqrt(boot.w)
    }
    if (is.null(ystar.mean)) {
      # shift ystar
      ystar.shifted <- ystar - ystar.shift
    } else {
      # generated under the restricted estimates (see above)
      ystar.shifted <- ystar.mean + ystar.scale * ystar
    }
    # a draw for which the model cannot be refitted or the test statistic 
    # cannot be computed is a failed draw (see the warning below)
    boot.conTest <- try({
      boot.model <- con_pvalue_boot_refit(model.org, ystar.shifted)
      CALL <- list(object = boot.model, constraints = Amat, 
                   rhs = bvec, neq = meq, se = "none", 
                   mix_weights = "none", control = control)
      restr.boot <- do.call("restriktor", CALL)
      conTest(restr.boot, 
              type    = type, 
              test    = test,
              boot    = "no",
              neq.alt = neq.alt, 
              control = control)
    }, silent = TRUE)
    if (inherits(boot.conTest, "try-error")) {
      err <- conditionMessage(attr(boot.conTest, "condition"))
      if (verbose) cat("FAILED: creating test statistic:", err, "\n")
      # (NA: counted as a failed draw; the message is used in the warning)
      return(structure(as.numeric(NA), error = err))
    }
    OUT <- boot.conTest$Ts
  
    if (verbose) {
      cat("bootstrap draw =", b, "...Ts =", OUT, "\n")
    }
      OUT
   }

   RR <- sum(R)
     # in parallel according to the active future plan (see con_lapply())
     res <- con_lapply(seq_len(RR), fn)
     # from here on, the warnings are shown again
     options(old_warn)
     error.idx <- integer(0)
     for (b in seq_len(RR)) {
       if (!is.null(res[[b]])) {
         Ts.boot[b] <- res[[b]]
       } else {
         error.idx <- c(error.idx, b)
       }
     }
     na.boot.idx <- which(is.na(Ts.boot), arr.ind = TRUE)
     inf.boot.idx <- which(Ts.boot == Inf, arr.ind = TRUE)
     idx <- c(na.boot.idx, inf.boot.idx, error.idx)
     idx.unique <- unique(idx)
     Rboot.tot <- (R - length(idx.unique))
     if (length(idx.unique) > 0) {
       Ts.boot <- Ts.boot[-idx.unique]
     }
     con_pvalue_boot_failed(res, R, Rboot.tot)
    # bootstrap p-value (Davison & Hinkley, 1997, eq. 4.12), as in 
    # bootstrapD(): (1 + #{Ts.boot >= Ts.org}) / (1 + R), with R the number 
    # of successful draws. This estimate cannot be zero.
    pvalue <- if (Rboot.tot > 0L) {
      (1 + sum(Ts.boot >= as.numeric(Ts.org))) / (1 + Rboot.tot)
    } else {
      as.numeric(NA)
    }
      attr(pvalue, "boot.type") <- "parametric"
      attr(pvalue, "R")         <- Rboot.tot
      attr(pvalue, "Ts.boot")   <- Ts.boot
    
    OUT <- pvalue

    OUT
}


########################### model based bootstrap ##############################
con_pvalue_boot_model_based <- function(model, Ts.org, 
                                        type     = "A",
                                        test     = "F", 
                                        neq.alt  = 0L,
                                        R        = 9999, 
                                        seed     = NULL, 
                                        warn     = -1L,
                                        control  = NULL,
                                        verbose  = FALSE, ...) {

  # 'warn' only applies to the warnings of the bootstrap refits; only this
  # option is changed and it is restored before the function issues its own
  # warnings (see below).
  old_warn <- options(warn = warn)
  on.exit(options(old_warn), add = TRUE)

  # the conTest*() functions pass the number of equalities that are maintained
  # under the alternative as 'meq.alt'
  ldots <- list(...)
  if (!is.null(ldots$meq.alt)) {
    neq.alt <- ldots$meq.alt
  }
  
  # do not leave the RNG of the user in a fixed state (set.seed(seed + b))
  if (!is.null(seed)) {
    old_rng <- con_rng_state()
    on.exit(con_rng_restore(old_rng), add = TRUE)
  }
  
  model.org <- model$model.org

  # refit-able on a parallel worker as well (see con_freeze_call())

  model.org <- con_freeze_call(model.org)
  if (inherits(model.org, "mlm")) {
    stop("restriktor ERROR: bootstrap p-values are not available (yet) for ",
         "multivariate linear models (mlm).", call. = FALSE)
  }
  y <- as.matrix(model.org$model[, attr(model.org$terms, "response")])
  X <- model.matrix(model.org)[,,drop=FALSE]
  n <- dim(X)[1]
  
  # constraints 
  Amat <- model$constraints
  bvec <- model$rhs
  meq  <- model$neq
  
  if (!is.null(attr(type, "type.org"))) {
    type <- "global"
  }
  
  # estimate null model under different hypothesis tests
  if (type == "A") {
    CALL <- list(object = model.org, constraints = Amat, 
                 rhs = bvec, neq = nrow(Amat), 
                 control = control, se = "none", mix_weights = "none")
    
    fit <- do.call("restriktor", CALL)
  } else if (type == "B") {
    # the null distribution of the type B statistic is evaluated at the least
    # favourable null (all restrictions active), as for the F-bar mixture. If 
    # not all restrictions can be active at the same time (e.g., range 
    # restrictions), the inequality restricted fit is used.
    CALL <- list(object = model.org, constraints = Amat, 
                 rhs = bvec, 
                 neq = if (con_all_active_feasible(Amat, bvec)) nrow(Amat) else meq, 
                 control = control, se = "none", mix_weights = "none")
                    
    fit <- do.call("restriktor", CALL)
  } 

  # compute residuals under the null-hypothesis
  if (type != "global") {
    r    <- residuals(fit)
    yhat <- fitted(fit)
  } else { 
    # if type == global, we can skip the restriktor() function
    w <- weights(model.org)
    W <- diag(w)
    if (!is.null(w)) { 
      yhat <- 1/sum(w) * sum(W %*% y) 
    } else {
      yhat <- mean(y)
    }
    yhat <- cbind(rep(yhat, n))
    r <- y - as.numeric(yhat)
  }
  
  # prior weights of a weighted (robust) linear model (see above)
  boot.w <- con_pvalue_boot_weights(model.org)

  Ts.boot <- vector("numeric", R)
  rng_kind <- RNGkind()
  fn <- function(b) {
    if (!is.null(seed)) {
      # (with the RNG kind of the calling session, see con_set_seed())
      con_set_seed(seed + b, rng_kind)
    }
    if (!exists(".Random.seed", envir = .GlobalEnv))
      runif(1) 
    RNGstate <- .Random.seed

    idx   <- sample(dim(X)[1], replace = TRUE)
    if (!is.null(boot.w)) {
      # resample the weighted residuals (homoscedastic) and scale back
      ystar <- as.matrix(c(yhat + (sqrt(boot.w) * r)[idx] / sqrt(boot.w)))
    } else {
      ystar <- as.matrix(c(yhat + r[idx]))
    }
    boot.model <- con_pvalue_boot_refit(model.org, ystar)
    CALL <- list(object = boot.model, constraints = Amat, rhs = bvec, 
                 neq = meq, control = control, se = "none",
                 mix_weights = "none")
    
    restr.boot <- do.call("restriktor", CALL)  
    
    # a draw for which the test statistic cannot be computed is a failed 
    # draw (see the warning below)
    boot.conTest <- try(conTest(restr.boot, 
                                type    = type, 
                                test    = test, 
                                boot    = "no",
                                neq.alt = neq.alt, 
                                control = control), silent = TRUE)
    if (inherits(boot.conTest, "try-error")) {
      err <- conditionMessage(attr(boot.conTest, "condition"))
      if (verbose) cat("FAILED: creating test statistic:", err, "\n")
      # (NA: counted as a failed draw; the message is used in the warning)
      return(structure(as.numeric(NA), error = err))
    }
    OUT <- boot.conTest$Ts
  
    if (verbose) {
      cat("iteration =", b, "...Ts =", OUT, "\n")
    }
      OUT
  }
    
  RR <- sum(R)
  # in parallel according to the active future plan (see con_lapply())
  res <- con_lapply(seq_len(RR), fn)
  # from here on, the warnings are shown again
  options(old_warn)
  error.idx <- integer(0)
  for (b in seq_len(RR)) {
    if (!is.null(res[[b]])) {
      Ts.boot[b] <- res[[b]]
    }
    else {
      error.idx <- c(error.idx, b)
    }
  }
  na.boot.idx <- which(is.na(Ts.boot), arr.ind = TRUE)
  inf.boot.idx <- which(Ts.boot == Inf, arr.ind = TRUE)
  idx <- c(na.boot.idx, inf.boot.idx, error.idx)
  idx.unique <- unique(idx)
  Rboot.tot <- (R - length(idx.unique))
  if (length(idx.unique) > 0) {
    Ts.boot <- Ts.boot[-idx.unique]
  }
  con_pvalue_boot_failed(res, R, Rboot.tot)
  # bootstrap p-value (Davison & Hinkley, 1997, eq. 4.12), as in 
  # bootstrapD(): (1 + #{Ts.boot >= Ts.org}) / (1 + R), with R the number 
  # of successful draws. This estimate cannot be zero.
  pvalue <- if (Rboot.tot > 0L) {
    (1 + sum(Ts.boot >= as.numeric(Ts.org))) / (1 + Rboot.tot)
  } else {
    as.numeric(NA)
  }
    attr(pvalue, "boot.type") <- "model.based"
    attr(pvalue, "R")         <- Rboot.tot
    attr(pvalue, "Ts.boot")   <- Ts.boot
    
  
  OUT <- pvalue
  
  OUT
}


# prior weights that scale the error variance (var(e_i) = sigma^2 / w_i) of a 
# weighted linear model or rlm; NULL for glm (the bootstrap response is 
# generated by p.distr) and for rlm frequency weights (wt.method = "case").
con_pvalue_boot_weights <- function(model.org) {
  if (inherits(model.org, "glm")) {
    return(NULL)
  }
  if (inherits(model.org, "rlm")) {
    if (con_rlm_wt_method(model.org) == "case") {
      return(NULL)
    }
  }
  model.org$model[["(weights)"]]
}


# failed bootstrap draws: an error if all draws failed, otherwise a warning
# with the number of successful draws (and the first error message).
con_pvalue_boot_failed <- function(res, R, R.success) {
  if (R.success >= R) {
    return(invisible(NULL))
  }
  err <- unlist(lapply(res, function(x) attr(x, "error")))
  err.txt <- if (length(err) > 0L) {
    paste0(" First error: ", trimws(err[1L]))
  } else {
    " (The test statistic is missing or infinite for the other draws.)"
  }
  if (R.success <= 0L) {
    stop("\nrestriktor ERROR: none of the ", R, " bootstrap draws was ",
         "successful; the bootstrap p-value cannot be computed.", err.txt, 
         call. = FALSE)
  }
  warning("\nrestriktor WARNING: only ", R.success, " of the ", R, 
          " bootstrap draws were successful.", err.txt, call. = FALSE)
  invisible(NULL)
}


# residual standard deviation of the unrestricted model (sigma, with
# var(e_i) = sigma^2 / w_i for a weighted fit); the robust scale estimate 
# for rlm.
con_pvalue_boot_scale <- function(model.org) {
  if (inherits(model.org, "rlm")) {
    s <- model.org$s
  } else if (inherits(model.org, "glm")) {
    s <- sqrt(summary(model.org)$dispersion)
  } else {
    s <- summary(model.org)$sigma
  }
  if (is.null(s) || length(s) != 1L || !is.finite(s) || s <= 0) {
    stop("\nrestriktor ERROR: the residual standard deviation of the original ",
         "model is not available; the parametric bootstrap cannot be used for ",
         "these restrictions.", call. = FALSE)
  }
  s
}


# refit the original model to a bootstrap response. The model is refitted on
# the columns of the original model matrix, so that formulas with functions
# of variables (log(x), factor(g), poly(x, 2)), weights, offsets and subsets
# are handled correctly. The order of the coefficients is unchanged.
con_pvalue_boot_refit <- function(model.org, ystar) {
  X <- model.matrix(model.org)
  intercept <- attr(terms(model.org), "intercept") == 1L
  if (intercept) {
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  }
  xnames <- paste0("x.boot.", seq_len(ncol(X)))
  DATA <- data.frame(ystar = as.vector(ystar), X)
  names(DATA) <- c("ystar", xnames)
  rhs <- xnames
  off <- model.offset(model.org$model)
  if (!is.null(off)) {
    DATA$offset.boot. <- off
    rhs <- c(rhs, "offset(offset.boot.)")
  }
  if (length(rhs) == 0L) {
    rhs <- "1"
  }
  env <- environment(formula(model.org))
  form <- reformulate(rhs, response = "ystar", intercept = intercept)
  environment(form) <- env
  cl <- getCall(model.org)
  cl$formula   <- form
  cl$data      <- DATA
  cl$subset    <- NULL
  cl$contrasts <- NULL
  cl$offset    <- NULL
  cl$weights   <- NULL
  w <- model.org$model[["(weights)"]]
  if (!is.null(w)) {
    DATA$weights.boot. <- w
    cl$data    <- DATA
    cl$weights <- as.name("weights.boot.")
  }
  eval(cl, env)
}
