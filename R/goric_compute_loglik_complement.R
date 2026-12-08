compute_complement_likelihood <- function(model.org, VCOV,
                                          Amat, Amat.ciq, Amat.ceq,
                                          bvec, bvec.ciq, bvec.ceq,
                                          meq, b.unrestr, type, ldots,
                                          ll.unrestr = NULL,
                                          debug = FALSE) {

  # construeer zelf Amat.ceq en Amat.ciq obv Amat en meq.

  # check if any equality constraint is violated
  check.ceq <- !(all(c(Amat.ceq %*% c(b.unrestr)) - bvec.ceq == 0))
  if (nrow(Amat) > meq) {
    # check if any inequality constraint is violated
    check.ciq <- !(all(c(Amat.ciq %*% c(b.unrestr)) - bvec.ciq >= 0))
  } else {
    check.ciq <- FALSE
  }

  # number of parameters
  p <- length(b.unrestr)

  # With at least one equality constraint, the complement is the 
  # unconstrained hypothesis (minus the hypothesis itself, a set of measure 
  # zero): its maximum log-likelihood is that of the unconstrained hypothesis, 
  # also when the estimates happen to satisfy the equalities exactly.
  if (check.ciq || check.ceq || meq > 0L) {
    if (type %in% c("goric", "goricc")) {
      # for missing = "fiml" the unrestricted observed-data log-likelihood is
      # supplied via ll.unrestr; logLik(model.org) would be the listwise value
      llc <- if (!is.null(ll.unrestr)) ll.unrestr else loglik_unrestr_lm(model.org)
      betasc <- b.unrestr
    } else if (type %in% c("gorica", "goricac")) {
      llc <- dmvnorm(rep(0, p), sigma = VCOV, log = TRUE)
      betasc <- b.unrestr
    }
    if (debug) {
      cat("log-likelihood_c value =", llc, "\n")
    }
    # if any constraints are violated LL_c = LL_u
  } else if (nrow(Amat) > meq && !(all(c(Amat) == 0L))) {
    nr <- seq_len(nrow(Amat))
    ll <- vector("list", length(nr))
    betas <- vector("list", length(nr))
    # (meq = 0 here: a hypothesis with an equality is handled above)
    for (l in seq_len(length(nr))) {
      idx <- c(nr[l], nr[-l])
      Amatx <- Amat[idx, , drop = FALSE]
      if (type %in% c("goric", "goricc")) {
        # pass the missing-data settings (e.g., missing = "fiml" and the
        # auxiliary variables) on to restriktor()
        CALL.restr <- append(list(object = model.org, constraints = Amatx,
                                  neq = 1, rhs = bvec[idx],
                                  mix_weights = "none", se = "none"),
                             ldots[intersect(names(ldots),
                                             c("missing", "auxiliary", "control"))])
        Hc.restr <- do.call("restriktor", CALL.restr)
        betas[[l]] <- coef(Hc.restr)
        ll[[l]]    <- logLik(Hc.restr)
      } else if (type %in% c("gorica", "goricac")) {
        ldots$mix_weights <- "none"
        CALL.restr <- append(list(object      = b.unrestr,
                                  constraints = Amatx,
                                  rhs         = bvec[idx],
                                  neq         = 1,
                                  VCOV        = VCOV),
                             ldots)
        Hc.restr   <- do.call("con_gorica_est", CALL.restr) 
        betas[[l]] <- Hc.restr$b.restr
        ll[[l]]    <- dmvnorm(c(b.unrestr - Hc.restr$b.restr), 
                              sigma = VCOV, log = TRUE) 
      }
    }
    if (debug) {
      cat("log-likelihood value =", ll[[l]], "\n")
    }
    ll.unlist <- unlist(ll)
    if (length(ll.unlist) == 0L || all(is.na(ll.unlist))) {
      stop("\nrestriktor ERROR: the log-likelihood of the complement could not be ",
           "computed (it is not available, NA). For a glm with a quasi family, use ",
           "type = 'gorica' (or 'goricac').", call. = FALSE)
    }
    ll.idx <- which.max(ll.unlist)
    llc <- max(ll.unlist)
    betasc <- betas[[ll.idx]]
  } else if (nrow(Amat) == meq) {
    if (type %in% c("goric", "goricc")) {
      llc <- if (!is.null(ll.unrestr)) ll.unrestr else loglik_unrestr_lm(model.org)
      betasc <- b.unrestr
    } else if (type %in% c("gorica", "goricac")) {
      llc <- dmvnorm(rep(0, p), sigma = VCOV, log = TRUE)
      betasc <- b.unrestr
    }
    if (debug) {
      cat("log-likelihood_c value =", llc, "\n")
    }
  } else {
    # (only reached for a hypothesis without any restriction)
    stop("\nrestriktor ERROR: no complement exists for an unconstrained hypothesis.",
         call. = FALSE)
  }
  
  return(list(llc = llc, betasc = betasc))
}
