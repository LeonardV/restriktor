summary.restriktor <- function(object, bootCIs = TRUE, bty = "perc", 
                               level = 0.95, 
                               goric = "goric", ...) {
  z <- object
  ldots <- list(...)
  
  if (is.null(ldots$penalty_factor)) {
    ldots$penalty_factor <- 2
  }
  
  if (!inherits(z, "restriktor")) {
    stop("object of class ", sQuote(class(z)), " is not supported.")
  }
  
  if (!is.character(goric) || length(goric) != 1L || 
      !(tolower(goric) %in% c("goric", "goricc", "gorica", "goricac", "none"))) {
    stop("\nrestriktor ERROR: 'goric' must be one of \"goric\", \"goricc\", ",
         "\"gorica\", \"goricac\" or \"none\".", call. = FALSE)
  }
  goric <- tolower(goric)
  
  # bty = "stud" needs bootstrap variances
  if (bootCIs && !(bty %in% c("norm", "basic", "perc", "bca"))) {
    if (bty == "stud") {
      stop("restriktor ERROR: studentized intervals not implemented.")
    } else {
      stop("bty is invalid.")
    }
  }
  if (bootCIs && (level < 0.5 || level > 1)) {
    stop("invalid confidence level")
  }
  
  Amat <- z$constraints
  meq  <- z$neq
  p    <- z$model.org$rank
  rdf  <- z$df.residual
  # equality constraints reduce the number of free parameters; the residual
  # variance (conLM) and dispersion (conGLM) are already based on this df.
  if (inherits(z, c("conLM", "conGLM")) && !inherits(z, "conRLM") &&
      !identical(z$missing, "fiml") && meq > 0L) {
    rdf <- rdf + con_rank_Amat(Amat[seq_len(meq), , drop = FALSE])
  }
  b.restr <- z$b.restr
  # the (unweighted) residuals of the restricted model; observations with a 
  # weight of 0 are left out. (Not via stats::weighted.residuals(): from R 4.6.0 
  # on, it multiplies the residuals by the square root of the weights.)
  r <- residuals(z)
  w <- weights(z)
  if (!is.null(w)) {
    r <- if (is.matrix(r)) r[w != 0, , drop = FALSE] else r[w != 0]
  }
  
  ans <- z[c("call", if (!is.null(z$weights)) "weights")]
  #ans <- list()
  ans$model.org <- z$model.org
  
  se.type <- z$se
  ans$se.type <- se.type
    attr(ans$se.type, "bootCIs") <- bootCIs    
    attr(ans$se.type, "level")   <- level    
    attr(ans$se.type, "bty")     <- bty

  ans$residuals <- r
  if (is.null(z$bootout) && se.type != "none") {
    if (inherits(z, "conMLM") && is.matrix(b.restr)) {
      # vec(B), in the same response-major order and naming as the
      # information matrix
      b.restr <- structure(c(b.restr), names = colnames(z$information))
    }
    if (se.type == "standard") {
      V <- attr(z$information, "inverted")
      se <- sqrt(diag(V))
    } else if (se.type %in% c("HAC", "kernHAC", "NeweyWest")) {
      # heteroskedasticity and autocorrelation consistent (HAC) covariance
      # matrix; additional arguments (e.g., prewhite, bw, kernel, lag) are
      # passed on to the sandwich package.
      V <- do.call(con_vcovHAC, c(list(z, type = se.type), ldots))
      se <- sqrt(diag(V))
    } else {
      V <- sandwich(z,
                    bread. = bread(z),
                    meat.  = meatHC(z, type = se.type))
      se <- sqrt(diag(V))
    }
    ans$V <- V
    tval <- ifelse(se != 0, b.restr/se, 0L)
    # a glm with a fixed dispersion (binomial, poisson): z-tests (standard 
    # normal), as in summary.glm(); otherwise t-tests
    use.z <- inherits(z, "conGLM") && 
      z$family$family %in% c("poisson", "binomial")
    pfun <- function(tval) {
      if (use.z) {
        2 * pnorm(abs(tval), lower.tail = FALSE)
      } else {
        2 * pt(abs(tval), rdf, lower.tail = FALSE)
      }
    }
    ans$coefficients <- cbind(b.restr, se, tval, pfun(tval))
    dimnames(ans$coefficients) <- list(names(b.restr),
                                       if (use.z) {
                                         c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
                                       } else {
                                         c("Estimate", "Std. Error", "t value", "Pr(>|t|)")
                                       })
    # add new defined parameters 
    if (any(z$parTable$op == ":=")) {
      b.def <- z$CON$def.function(b.restr)
      JAC <- lav_func_jacobian_complex(func = z$CON$def.function, x = b.restr)
      def.cov <- JAC %*% V %*% t(JAC)
      diag.def.cov <- diag(def.cov)
      diag.def.cov[ diag.def.cov < 0 ] <- as.numeric(NA)
      se.def <- sqrt(diag.def.cov)
      tval.def <- ifelse(se.def != 0, b.def / se.def, 0)
      ans$coefficients <- rbind(ans$coefficients, cbind(b.def, se.def, tval.def, 
                                                        pfun(tval.def)))
    }
  } else if (bootCIs && (ans$se.type %in% c("boot.model.based", "boot.standard"))) {
      cis <- matrix(0, length(z$b.restr), 2)
      colnames(cis) <- c("lower", "upper")
      for (i in seq_len(length(z$b.restr))) {
        # (see con_boot_ci() below)
        cis[i, ] <- con_boot_ci(z$bootout, level = level, bty = bty, index = i)
      }
      # (na.rm: bootstrap samples in which the model could not be fitted)
      se <- apply(z$bootout$t, 2, sd, na.rm = TRUE)
      ans$coefficients <- cbind(b.restr, se, cis)
      colnames(ans$coefficients) <- c("Estimate", "Std. Error", "Lower", "Upper")
      # bootstrapped standard errors for newly defined parameters
      if (any(z$parTable$op == ":=")) {
        b.def <- z$CON$def.function(b.restr)
        JAC <- lav_func_jacobian_complex(func = z$CON$def.function, x = b.restr)
        # evaluate the definitions in every bootstrap draw (also correct for
        # definitions with a constant and for non-linear definitions)
        bootout.def <- matrix(apply(z$bootout$t, 1, function(x) z$CON$def.function(x)), 
                              nrow(JAC))
        se.def <- apply(bootout.def, 1, function(x) sd(x, na.rm = TRUE))
        cis.def <- matrix(0, length(b.def), 2)
        colnames(cis.def) <- c("lower", "upper")
        for (i in seq_len(length(b.def))) {
          cis.def[i, ] <- con_boot_ci(z$bootout, level = level, bty = bty,
                                      t0 = b.def[i], t = bootout.def[i, ])
        } 
        ans$coefficients <- rbind(ans$coefficients, cbind(b.def, se.def, cis.def))
      }
  } else if (!bootCIs && (ans$se.type %in% c("boot.model.based", "boot.standard"))) {
      # bootstrapped standard errors without confidence intervals
      # (na.rm: bootstrap samples in which the model could not be fitted)
      se <- apply(z$bootout$t, 2, sd, na.rm = TRUE)
      ans$coefficients <- cbind(b.restr, se)
      if (any(z$parTable$op == ":=")) {
        b.def <- z$CON$def.function(b.restr)
        bootout.def <- matrix(apply(z$bootout$t, 1, function(x) z$CON$def.function(x)), 
                              length(b.def))
        ans$coefficients <- rbind(ans$coefficients, 
                                  cbind(b.def, apply(bootout.def, 1, sd, na.rm = TRUE)))
      }
      colnames(ans$coefficients) <- c("Estimate", "Std. Error")
  } else if (is.null(z$bootout) && se.type == "none" && !any(z$parTable$op == ":=")) {
    ans$coefficients <- cbind(b.restr)
    if (!(inherits(z,"conMLM"))) {
      colnames(ans$coefficients) <- "Estimate"
    }
  } else if (is.null(z$bootout) && se.type == "none" && any(z$parTable$op == ":=")) {
      b.def <- z$CON$def.function(b.restr)
      ans$coefficients <- cbind(c(b.restr, b.def))
      colnames(ans$coefficients) <- "Estimate"
  } else {
      stop("restriktor ERROR: you may have found a bug, please contact me at info@restriktor.org")
    }
  
  # for mlm fits without standard errors the coefficients are kept as a
  # p x ny matrix; label the columns with the response names. With standard
  # errors the coefficients form a regular (vec(B) x 4) coefficient table.
  ny <- ncol(coef(object$model.org))
  if (!is.null(ny) && ny > 1L && se.type == "none") {
    ynames <- colnames(ans$coefficients)
    if (is.null(ynames)) {
      lhs <- object$model.org$terms[[2L]]
      if (mode(lhs) == "call" && lhs[[1L]] == "cbind") {
        ynames <- as.character(lhs)[-1L]
      } else {
        ynames <- paste0("Y", seq_len(ny))
      }
    }
    ind <- ynames == ""
    if (any(ind)) 
      ynames[ind] <- paste0("Y", seq_len(ny))[ind]
      colnames(ans$coefficients) <- ynames
  }
  
  ans$rdf <- rdf
  if (inherits(z, "conRLM")) {
    ans$wgt <- z$wgt
    ans$scale <- z$scale
    ans$stddev <- z$stddev
    ans$iter <- z$iter
  } else {
    ans$s2 <- z$s2
  }
  
  if (inherits(z, c("conLM", "conRLM"))) {
    ans$R2.org <- z$R2.org
    if (attr(z$model.org$terms, "intercept") != p) {
      ans$R2.reduced <- z$R2.reduced
    } else {
      ans$R2.reduced <- as.numeric(NA)
    }
  }
  
  if (inherits(z, "conGLM")) {
    ans$family <- z$family
    ans$dispersion <- z$dispersion  
    ans$deviance.null <- z$deviance.null
    ans$deviance <- z$deviance
    ans$df.residual.null <- z$df.residual.null
  }
    
  wt.bar <- z$wt.bar
  ## compute goric
  ## REF: Kuiper, R.M.; Hoijtink, H.J.A.; Silvapulle, M. J. (2012) 
  ## Journal of statistical planning and inference, volume 142, pp. 2454 - 2463
  if (goric != "none" && !(attr(wt.bar, "method") == "none")) {
    Amat_meq_PT <- PT_Amat_meq(Amat, meq)
    ans$PT_Amat <- Amat_meq_PT$PT_Amat
    if (nrow(Amat) == meq) {
      ans$PT_meq <- nrow(ans$PT_Amat)
    } else {
      ans$PT_meq  <- Amat_meq_PT$PT_meq
    }
    
    # compute penalty term based on simulated level probabilities (wt.bar)
    # The GORIC(C) penalty counts the nuisance parameters (d): the variance
    # (lm, rlm, gaussian/Gamma/inverse.gaussian glm: d = 1), none for, e.g.,
    # a binomial or poisson glm (d = 0), or the q(q+1)/2 parameters of the
    # residual covariance matrix of an mlm. The GORICA(C) penalty is the
    # GORIC(C) penalty minus d; see penalty_goric() (goric_penalty.R).
    nuis <- nuisance_info_restriktor(z)
    n_resp <- nuis$n_resp
    n_nuis <- nuis$n_nuis
    if (goric %in% c("goric", "gorica")) {
      PT <- penalty_goric(Amat        = ans$PT_Amat,  
                          meq         = ans$PT_meq, 
                          LP          = wt.bar, 
                          correction  = FALSE, 
                          sample.nobs = NULL,
                          n_resp      = n_resp,
                          n_nuis      = n_nuis)
      if (goric == "gorica") {
        PT <- PT - n_nuis 
      }
    } else if (goric %in% c("goricc", "goricac")) {
      PT <- penalty_goric(Amat        = ans$PT_Amat, 
                          meq         = ans$PT_meq, 
                          LP          = wt.bar, 
                          correction  = TRUE, 
                          # a sample size specified by the user (via goric()'s
                          # sample_nobs; group sizes are summed) is used;
                          # otherwise, that of the model (NROW, not length: for
                          # an mlm, r is an N x q matrix)
                          sample.nobs = if (!is.null(ldots$sample.nobs)) sum(ldots$sample.nobs) else NROW(r),
                          n_resp      = n_resp,
                          n_nuis      = n_nuis)
      if (goric == "goricac") {
        PT <- PT - n_nuis 
      }
    } else {
      stop("restriktor ERROR: ", sQuote(goric), ": unknown goric method.")  
    }
    
    # compute log-likelihood value
    if (goric %in% c("goric", "goricc")) {
      ll   <- z$loglik
    } else if (goric %in% c("gorica", "goricac")) {
      # unconstrained vcov: the same matrix as in goric(type = "gorica"),
      # i.e., based on N instead of N - k (VCOV.unbiased()); FIML: the FIML
      # covariance matrix of the estimates
      VCOV <- if (identical(z$missing, "fiml")) {
        z$Sigma
      } else {
        suppressMessages(VCOV.unbiased(z$model.org))
      }
      ll <- dmvnorm(c(z$b.unrestr - z$b.restr), sigma = VCOV, log = TRUE)  
    }
    
    if (inherits(z, c("conLM", "conRLM", "conMLM"))) {
      ans$goric <- -2*ll + ldots$penalty_factor*PT #-2*(ll - PT) 
    } else if (inherits(z, "conGLM")) {
      # No dispersion (variance) parameter for, e.g., poisson and binomial:
      # this is taken care of via the number of nuisance parameters (d = 0)
      # above (nuisance_info_restriktor()).
      # Note: this was '-2*ll / (1 + penalty_factor*PT)', which is now corrected
      # to the GORIC: '-2*ll + penalty_factor*PT' (as for the other models).
      # Idea for the future: a QAIC-type expression for overdispersed GLMs
      # (e.g., poisson, binomial): -2*ll/c + penalty_factor*PT, with c the
      # overdispersion factor (and then +1 in the penalty for estimating c).
      # TO DO: Leonard check (QAIC-type GORIC for overdispersed GLMs).
      ans$goric <- -2*ll + ldots$penalty_factor*PT #-2*(ll - PT)
    }
    attr(ans$goric, "type")    <- goric
    attr(ans$goric, "penalty") <- PT
    attr(ans$goric, "loglik")  <- ll
  }
  
  ans$messages <- z$messages
  
  if (inherits(z, "conRLM")) {
    class(ans) <- c("summary.restriktor", "summary.conRLM")
  } else if (inherits(z, "conGLM")) {
    class(ans) <- c("summary.restriktor", "summary.conGLM")
  } else if (inherits(z, "conLM")) {
    class(ans) <- c("summary.restriktor", "summary.conLM")
  } else if (inherits(z, "conMLM")) {
    class(ans) <- c("summary.restriktor", "summary.conMLM")
  }
    
  ans
}


# Bootstrap confidence interval (lower, upper) of one parameter, with t0 its
# estimate and t its bootstrap draws.
# - When all bootstrap draws are equal (e.g., a parameter that is on the 
#   boundary of its restriction in every bootstrap sample), boot.ci() prints a
#   message and returns NULL: the interval is then that single value.
# - L: the empirical influence values for the BCa interval of a boot object 
#   made under a parallel plan, see con_boot_L(); NULL for an ordinary boot 
#   object.
con_boot_ci <- function(bootout, level, bty, index = NULL, t0 = NULL, t = NULL) {
  tt <- if (is.null(t)) bootout$t[, index] else t
  tf <- tt[is.finite(tt)]
  if (length(tf) == 0L) {
    return(c(NA_real_, NA_real_))
  }
  if (diff(range(tf)) == 0) {
    return(c(tf[1L], tf[1L]))
  }
  # (capture.output: boot.ci() prints its message about equal values)
  utils::capture.output(
    ci <- tryCatch({
      if (is.null(t)) {
        boot.ci(bootout, conf = level, type = bty, index = index,
                L = if (bty == "bca") con_boot_L(bootout, index = index))
      } else {
        boot.ci(bootout, conf = level, type = bty, t0 = unname(t0), t = t,
                L = if (bty == "bca") con_boot_L(bootout, t = t))
      }
    }, error = function(e) {
      # The BCa interval needs the acceleration constant, which boot.ci() 
      # estimates by a regression of the bootstrap draws on the resampling 
      # frequencies of the n observations: with fewer (successful) bootstrap
      # draws than observations it is not estimable, and boot.ci() stops 
      # with "estimated adjustment 'a' is NA".
      if (bty == "bca" && grepl("adjustment 'a' is NA", conditionMessage(e), 
                                fixed = TRUE)) {
        stop("\nrestriktor ERROR: the BCa confidence intervals (bty = \"bca\") ",
             "cannot be computed with ", length(tf), " bootstrap draws for ", 
             NROW(bootout$data), " observations: the acceleration constant ",
             "is not estimable when the number of bootstrap draws is smaller ",
             "than the number of observations. Increase the number of ",
             "bootstrap draws (argument 'B' of restriktor(); for BCa intervals ",
             "at least 1000 draws are advisable), or use another type of ",
             "interval, e.g., bty = \"perc\".", call. = FALSE)
      }
      stop(e)
    })
  )
  if (is.null(ci)) {
    # all values are equal up to the tolerance of boot.ci()
    return(rep(mean(tf), 2L))
  }
  # the names in the list differ from the names of the types
  switch(bty,
         perc = ci[["percent"]][4:5],
         norm = ci[["normal"]][2:3],
         ci[[bty]][4:5])
}
