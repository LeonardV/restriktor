con_gorica_est <- function(object, constraints = NULL, VCOV = NULL,
                           rhs = NULL, neq = 0L, mix_weights = "pmvnorm",
                           seed = NULL, control = list(), verbose = FALSE,
                           debug = FALSE, precomputed_PT = NULL, ...) {
  
  if (is.null(VCOV)) {
    stop("\nrestriktor ERROR: variance-covariance matrix VCOV must be provided.",
         call. = FALSE)
  }
  # check method to compute chi-square-bar weights
  if (!(mix_weights %in% c("pmvnorm", "boot", "none"))) {
    stop("\nrestriktor ERROR: ", sQuote(mix_weights), " method unknown. Choose from \"pmvnorm\", \"boot\", or \"none\"",
         call. = FALSE)
  }
  
  # timing
  start.time0 <- start.time <- proc.time()[3]; timing <- list()
  # rename for internal use
  Amat <- constraints
  bvec <- rhs 
  meq  <- neq
  
  # Numerically zero estimates are set to exactly zero. The threshold is 
  # relative to the standard error of the estimate (see con_zap_small() in 
  # utilities.R), such that estimates that are small only because of the 
  # scale of the parameters (e.g., slopes of about 1e-9 for a predictor 
  # measured in counts) are kept: the results do not depend on the scale of 
  # the parameters. control$tol (an absolute threshold) is used if specified.
  b.unrestr <- con_zap_small(object, VCOV, control$tol)
  #Sigma <- VCOV
  # number of parameters
  p <- length(b.unrestr)
  # unrestricted log-likelihood
  ll.unrestr <- dmvnorm(rep(0, p), sigma = VCOV, log = TRUE)
  
  if (debug) {
    print(list(loglik.unc = ll.unrestr))
  }
  
  timing$preparation <- (proc.time()[3] - start.time)
  start.time <- proc.time()[3]
  
  # deal with constraints
  if (!is.null(constraints)) {
    restr.OUT <- con_constraints(object, 
                                 VCOV        = VCOV,
                                 est         = b.unrestr,
                                 constraints = Amat, 
                                 bvec        = bvec, 
                                 meq         = meq, 
                                 #mix_weights = mix_weights,
                                 #se          = "none",
                                 debug       = debug)  
    
    # a list with useful information about the restrictions.
    CON <- restr.OUT$CON
    # a parameter table with information about the observed variables in the object 
    # and the imposed restrictions.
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
  
  timing$constraints <- (proc.time()[3] - start.time)
  start.time <- proc.time()[3]
  
  if (ncol(Amat) != length(b.unrestr)) {
    stop("\nrestriktor ERROR: length coefficients and the number of",
         "\n       columns constraints-matrix must be identical", call. = FALSE)
  }
  
  if (!(nrow(Amat) == length(bvec))) {
    stop("\nrestriktor ERROR: the number of rows of the constraints matrix ",
         "is not equal to the length of the right-hand side (rhs).", call. = FALSE)
  }
  
  start.time <- proc.time()[3]
  
  # check if the constraints are not in line with the data, else skip optimization
  if (all(Amat %*% c(b.unrestr) - bvec >= 0 * bvec) && meq == 0) {
    b.restr  <- b.unrestr
    
    OUT <- list(CON         = CON,
                #call        = mc,
                timing      = timing,
                parTable    = parTable,
                b.unrestr   = b.unrestr,
                b.restr     = b.unrestr,
                loglik      = ll.unrestr, 
                Sigma       = VCOV, # same as VCOV; kept for consistency with restriktor objects (which store Sigma)
                VCOV        = VCOV,
                constraints = Amat, 
                rhs         = bvec, 
                neq         = meq, 
                wt.bar      = NULL,
                iact        = 0L, 
                control     = control)  
  } else {
    # compute constrained estimates using quadprog
    out.solver <- con_solver_gorica(est  = b.unrestr, 
                                    VCOV = VCOV, 
                                    Amat = Amat, 
                                    bvec = bvec, 
                                    meq  = meq)
    b.restr <- out.solver$solution
    names(b.restr) <- names(b.unrestr)
    # (threshold relative to the standard errors; see above)
    b.restr <- con_zap_small(b.restr, VCOV, control$tol)
    
    timing$optim <- (proc.time()[3] - start.time)
    start.time <- proc.time()[3]
    
    ll.restr <- dmvnorm(c(b.unrestr - b.restr), sigma = VCOV, log = TRUE)
    
    OUT <- list(CON         = CON,
                #call        = mc,
                timing      = timing,
                parTable    = parTable,
                b.unrestr   = b.unrestr,
                b.restr     = b.restr,
                loglik      = ll.restr, 
                Sigma       = VCOV, # same as VCOV; kept for consistency with restriktor objects (which store Sigma)
                VCOV        = VCOV,
                constraints = Amat, 
                rhs         = bvec, 
                neq         = meq, 
                wt.bar      = NULL,
                iact        = out.solver$iact, 
                control     = control)
  }

  
  if (!is.null(precomputed_PT)) {
    # Fast path for repeated calls with the same hypothesis/VCOV, as happens
    # on every draw of a Monte Carlo benchmark (see benchmark_asymp() /
    # benchmark_means() in goric_benchmark.R). PT_Amat, PT_meq and wt.bar
    # depend only on the constraint structure (Amat/meq), VCOV, and
    # mix_weights -- never on the per-draw parameter estimate 'object' --
    # so once they have been computed for a given hypothesis they can be
    # reused as-is instead of being recomputed from scratch (GaussianElimination
    # rank/dependence check + range-restriction detection + the chi-bar-square
    # mixing-weight computation) on every single draw.
    #
    # precompute_hypos_for_simulation() (goric_benchmark_utilities.R) is what
    # builds this cache, and it only ever populates it when the ORIGINAL
    # (non-simulated) fit used mix_weights = "pmvnorm": that path is
    # confirmed deterministic (bit-identical across repeated calls), so
    # reusing its wt.bar is exact, not an approximation. mix_weights = "boot"
    # is a genuine Monte Carlo bootstrap (con_weights_boot(), R = 1e5,
    # unreset seed) that is deliberately NOT cached here, so it keeps
    # re-randomizing on every draw exactly as it always has.
    PT_Amat <- OUT$PT_Amat <- precomputed_PT$PT_Amat
    PT_meq  <- OUT$PT_meq  <- precomputed_PT$PT_meq
    wt.bar  <- precomputed_PT$wt.bar
    OUT$wt.bar <- wt.bar
  } else {
    Amat_meq_PT <- PT_Amat_meq(Amat, meq)
    RREF <- Amat_meq_PT$RREF
    PT_Amat <- Amat_meq_PT$PT_Amat
    PT_meq  <- Amat_meq_PT$PT_meq
    OUT$PT_meq  <- PT_meq
    OUT$PT_Amat <- PT_Amat

    if (nrow(Amat) == meq) {
      OUT$PT_meq <- PT_meq <- nrow(PT_Amat)
    }


    if (mix_weights == "pmvnorm") {
      if (RREF$rank < nrow(PT_Amat) && RREF$rank != 0L) {
        messages$mix_weights_rank <- paste(
          "\nrestriktor Message: Since the constraint matrix is not full row-rank, the level probabilities",
          "are calculated using mix_weights = \"boot\" (the default is mix_weights = \"pmvnorm\").",
          "For more information see ?restriktor.\n"
        )
        mix_weights <- "boot"
      }
    }

    ## determine level probabilities
    wt.bar <- calculate_weight_bar(Amat = PT_Amat, meq = PT_meq, VCOV = VCOV,
                                     mix_weights = mix_weights, seed = seed,
                                     control = control, verbose = verbose, ...)
    # keep the label "boot" if calculate_weight_bar() fell back to the bootstrap
    if (is.null(attr(wt.bar, "method"))) attr(wt.bar, "method") <- mix_weights
    OUT$wt.bar <- wt.bar
  }

  if (debug) {
    print(list(mix_weights = wt.bar))
  }
  
  timing$mix_weights <- (proc.time()[3] - start.time)
  OUT$messages <- messages
  OUT$timing$total <- (proc.time()[3] - start.time0)
  
  class(OUT) <- c("gorica_est")
  
  OUT
}




con_gorica_est_lav <- function(x, standardized = FALSE, ...) {
  # create empty list
  out <- list()
  
  # get parameter table
  paramTable <- parTable(x)
  if (standardized) {
    # The standardized estimates are matched to the rows of the parameter 
    # table by parameter (lhs, op, rhs, and group/block/level), not by 
    # position: parTable() also contains rows for (equality) constraints 
    # (e.g., 'a == b', also added by lavaan for labels used more than once),
    # which standardizedSolution() does not contain. Matching by position (as
    # in the CRAN version) then drops or misaligns rows, for example, when an 
    # '==' row comes before a defined parameter (':='), which is then lost. 
    # The constraint rows (free = 0) are removed below anyway.
    # lavaan warns when a defined parameter (:=) uses a label that is shared by
    # parameters (its standardized value is then based on the first of these 
    # only). This warning is held back here; it is given after all, below, 
    # unless restriktor covers all defined parameters it is about (see 
    # 'shared_defined' below). goric.lavaan() then gives its own message, 
    # only if such a defined parameter is used in the hypotheses.
    std_def_warnings <- list()
    std_sol <- withCallingHandlers(
      standardizedSolution(x, se = FALSE, zstat = FALSE, pvalue = FALSE, ci = FALSE),
      warning = function(w) {
        # (lavaan may break the text over several lines)
        msg <- gsub("\\s+", " ", conditionMessage(w))
        if (grepl("standardized value of the defined parameter", msg, fixed = TRUE)) {
          std_def_warnings[[length(std_def_warnings) + 1]] <<- w
          invokeRestart("muffleWarning")
        }
      })
    key_cols <- intersect(c("lhs", "op", "rhs", "group", "block", "level"), 
                          intersect(names(paramTable), names(std_sol)))
    key_pt  <- do.call(paste, c(lapply(paramTable[key_cols], as.character), sep = "\r"))
    key_std <- do.call(paste, c(lapply(std_sol[key_cols], as.character), sep = "\r"))
    paramTable$est.std <- std_sol$est.std[match(key_pt, key_std)]
  }
  # Remove the fixed parameters and the constraint rows (free = 0), but keep 
  # the defined parameters (:=). (Logical indexing: with a negative index, 
  # all rows would be dropped when there are no such rows, e.g., with 
  # fixed.x = FALSE.)
  paramTable <- paramTable[!(paramTable$free == 0L & paramTable$op != ":="), ]
  #
  # Determine output w.r.t. labeled & defined estimates
  labels_free <- paramTable$label
  # Parameters without a (user-specified) label get a name based on lavaan's
  # own name of the parameter (e.g., 'y~x1', 'f1=~x2', 'x1~~x2', 'y~1'), 
  # made suitable for the hypotheses in restriktor (see lav_restriktor_names()); 
  # e.g., 'y.on.x1', 'f1.by.x2', 'x1.with.x2', 'y.int'. In the hypotheses, 
  # both the lavaan names and these names can be used (see goric.lavaan()).
  lav_names <- lav_restriktor_names(paramTable)
  unlabeled <- labels_free == ""
  labels_free[unlabeled] <- lav_names$restriktor[unlabeled]
  # Check
  if (length(labels_free) == 0) {
    error_message <- paste0(
      "\nrestriktor ERROR: Labeled and/or defined parameters are needed to proceed. \n", 
      "The names/labels should correspond to those used in the hypothesis/-es."
    )
    stop(error_message, call. = FALSE)
  }
  nr_defined <- sum(paramTable$op == ":=")
  # Note that defined parameters are always based on labeled parameters.
  #
  ## duplicate labels
  # This happens when the same label is used for more than one parameter in
  # the lavaan model (e.g., 'y ~ a*x1 + a*x2'), which constrains these
  # parameters to be equal. 
  # - Unstandardized: the estimates (and their (co)variances) are identical, 
  #   such that only the first one is kept (removed below); otherwise, the 
  #   covariance matrix would be singular.
  # - Standardized: the standardized estimates of these parameters generally
  #   differ (they are standardized with different standard deviations), so 
  #   all are kept. Since the label then does not refer to one value, each 
  #   of these parameters gets the name based on its lavaan name (e.g., 
  #   'y.on.x1' and 'y.on.x2', or, in the hypotheses, 'y~x1' and 'y~x2'), 
  #   and the label itself cannot be used in the hypotheses. Only if the 
  #   standardized estimates are the same, only the first one is kept (with 
  #   the label as its name), as for unstandardized estimates.
  out$shared_labels <- NULL
  if (standardized) {
    lab_dup <- unique(labels_free[duplicated(labels_free) & !unlabeled & 
                                    paramTable$op != ":="])
    for (lab in lab_dup) {
      idx <- which(labels_free == lab & !unlabeled)
      if (diff(range(paramTable$est.std[idx])) > sqrt(.Machine$double.eps)) {
        labels_free[idx] <- lav_names$restriktor[idx]
        unlabeled[idx] <- TRUE
        out$shared_labels[[lab]] <- lav_names$lavaan[idx]
      }
    }
  }
  # Defined parameters (:=) that (directly, or via other defined parameters) 
  # use such a shared label. lavaan bases their standardized value on the 
  # first parameter with that label only. Named list: defined parameter -> 
  # shared label(s) used.
  out$shared_defined <- NULL
  if (length(out$shared_labels) > 0) {
    is_def <- paramTable$op == ":="
    def_lhs <- paramTable$lhs[is_def]
    def_rhs <- paramTable$rhs[is_def]
    uses <- function(name, txt) {
      grepl(paste0("(^|[^A-Za-z0-9._])", gsub(".", "\\.", name, fixed = TRUE),
                   "($|[^A-Za-z0-9._])"), txt)
    }
    dep <- stats::setNames(lapply(def_rhs, function(r) {
      Filter(function(lab) uses(lab, r), names(out$shared_labels))
    }), def_lhs)
    # via other defined parameters (in the order of definition, as in lavaan)
    for (i in seq_along(def_lhs)) {
      for (j in seq_len(i - 1)) {
        if (uses(def_lhs[j], def_rhs[i])) {
          dep[[i]] <- union(dep[[i]], dep[[j]])
        }
      }
    }
    dep <- Filter(length, dep)
    if (length(dep) > 0) out$shared_defined <- dep
  }
  # lavaan's warning(s) on defined parameters (see above): given after all if 
  # (one of) the defined parameters it names is not in 'shared_defined' 
  # (e.g., with equality constraints across groups via 'group.equal').
  for (w in if (standardized) std_def_warnings else list()) {
    msg <- gsub("\\s+", " ", conditionMessage(w))
    txt <- sub("^.*defined parameter(\\(s\\))? (.*?) is ambiguous.*$", "\\2", msg, perl = TRUE)
    nms <- regmatches(txt, gregexpr("(?<=')[^',]+(?=')", txt, perl = TRUE))[[1]]
    if (identical(txt, msg) || length(nms) == 0 || 
        !all(nms %in% names(out$shared_defined))) {
      warning(w)
    }
  }

  
  # Extract (un)standardized estimates
  if (standardized) {
    out$estimate <- paramTable$est.std
  } else { # so, if unstandardized
    # Note: sometimes stand. and unstand. not of same size, 
    #       so, if not needed, then do not add stand. estimates.
    out$estimate <- paramTable$est
  }
  names(out$estimate) <- labels_free
  
  
  ## extract (un)standardized VCOV
  if (standardized) {
    if (nr_defined > 0) {
      # Matrix containing the joint variance covariance matrix of both the standardized estimated model parameters and the user-defined parameters (using the := operator). 
      # Standardization is done with respect to both observed and latent variables.
      out$VCOV <- lavInspect(x, "vcov.def.joint.std.all")
    } else { # if (nr_defined == 0) {
      out$VCOV <- lavInspect(x, "vcov.std.all")
    } 
  } else {
    if (nr_defined > 0) {
      # Matrix containing the joint variance covariance matrix of both the estimated model parameters and the user-defined parameters (using the := operator). 
      out$VCOV <- lavInspect(x, "vcov.def.joint")
    } else { # if (nr_defined == 0) {
      out$VCOV <- lavInspect(x, "vcov")
    }
  }
  colnames(out$VCOV) <- rownames(out$VCOV) <- labels_free

  out$rhs <- paramTable$rhs
  # free (estimated) parameters; defined parameters (:=) are not free
  out$free <- paramTable$free > 0L
  # lavaan names (e.g., 'y~x1') of the unlabeled parameters and the 
  # corresponding names used here (e.g., 'y.on.x1')
  out$lavaan_names <- stats::setNames(lav_names$lavaan[unlabeled], 
                                      lav_names$restriktor[unlabeled])
  
  # remove duplicate labels (see above): only labels specified by the user 
  # (a label used for more than one parameter). Parameters without a label
  # have their own name (see lav_restriktor_names()) and are never removed.
  dup <- duplicated(labels_free) & labels_free != "" & !unlabeled
  if (any(dup)) {
    out$estimate <- out$estimate[!dup]
    out$VCOV     <- out$VCOV[!dup, !dup, drop = FALSE]
    out$rhs      <- out$rhs[!dup]
    out$free     <- out$free[!dup]
  }
  
  out
}


# Names of lavaan parameters ----------------------------------------------
# lavaan's own name of a parameter is 'lhs op rhs' (e.g., 'y~x1', 'f1=~x2', 
# 'x1~~x2', 'y~1', 'x1|t1'), with '.g2', '.g3', etc. added for the groups 
# other than the first one and '.l2' for the parameters at the second level
# of a multilevel model (as in coef() of a lavaan object). These names
# cannot be used in the hypotheses as such, since the operators (e.g., '~') 
# are not allowed there. Therefore, a name is made that can be used:
#   '=~' -> '.by.', '~~' -> '.with.', '~*~' -> '.scale.', '~1' -> '.int', 
#   '~'  -> '.on.', '|'  -> '.thr.', 
# and ':' (e.g., in interaction terms) is replaced by '.'.
lav_restriktor_names <- function(paramTable) {
  lhs <- paramTable$lhs
  op  <- paramTable$op
  rhs <- paramTable$rhs
  rhs[op == "~1"] <- ""
  lav <- paste0(lhs, op, rhs)
  op_r <- c("=~" = ".by.", "~~" = ".with.", "~*~" = ".scale.", "~1" = ".int",
            "~" = ".on.", "|" = ".thr.", "<~" = ".form.", ":=" = "")
  res <- paste0(lhs, ifelse(op %in% names(op_r), op_r[op], "."), rhs)
  res[op == ":="] <- lhs[op == ":="]
  res <- gsub(":", ".", res, fixed = TRUE)
  # groups (other than the first one)
  if (!is.null(paramTable$group)) {
    g <- paramTable$group
    sfx <- ifelse(!is.na(g) & g > 1L, paste0(".g", g), "")
    lav <- paste0(lav, sfx)
    res <- paste0(res, sfx)
  }
  # levels (other than the first one) of a multilevel model; otherwise, a 
  # parameter at level 2 would get the same name as the one at level 1 
  # (e.g., the residual variance 'y~~y' at both levels)
  if (!is.null(paramTable$level)) {
    lv <- paramTable$level
    if (!is.numeric(lv)) lv <- match(lv, unique(lv[!is.na(lv) & lv != ""]))
    sfx <- ifelse(!is.na(lv) & lv > 1L, paste0(".l", lv), "")
    lav <- paste0(lav, sfx)
    res <- paste0(res, sfx)
  }
  list(lavaan = lav, restriktor = res)
}


# Replace lavaan names of parameters (e.g., 'y~x1', also with spaces, like 
# 'y ~ x1') in text-based hypotheses by the names used in restriktor (e.g., 
# 'y.on.x1'); see lav_restriktor_names(). 'lavaan_names' is a named vector 
# (names: restriktor names; values: lavaan names).
lav_translate_hypotheses <- function(hypotheses, lavaan_names) {
  if (length(lavaan_names) == 0) return(hypotheses)
  # longest names first, such that, e.g., 'y~x10' is replaced before 'y~x1'
  ord <- order(nchar(lavaan_names), decreasing = TRUE)
  lavaan_names <- lavaan_names[ord]
  esc <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
  patterns <- vapply(lavaan_names, function(nm) {
    # allow spaces around the operator
    parts <- regmatches(nm, regexec("^(.*?)(=~|~~|~\\*~|~|<~|\\|)(.*)$", nm))[[1]]
    if (length(parts) == 4L) {
      paste0("(?<![A-Za-z0-9._])", esc(parts[2]), "\\s*", esc(parts[3]), "\\s*", 
             esc(parts[4]), "(?![A-Za-z0-9._])")
    } else {
      paste0("(?<![A-Za-z0-9._])", esc(nm), "(?![A-Za-z0-9._])")
    }
  }, character(1))
  translate <- function(h) {
    if (!is.character(h)) return(h)
    for (i in seq_along(patterns)) {
      h <- gsub(patterns[i], names(lavaan_names)[i], h, perl = TRUE)
    }
    h
  }
  lapply(hypotheses, translate)
}