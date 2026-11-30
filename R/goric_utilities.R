coef.con_goric <- function(object, ...)  {
  return(object$ormle$b.restr)
}

# ROOT CAUSE NOTE (found while tracking down a benchmark()-internal column-
# count mismatch -- see rbind_named_row() in utilities.R and its call sites
# in goric.R): this used to just be `return(object$b.restr)`, ignoring both
# the 'which' argument and any defined (':=') parameter -- unlike its
# sibling coef.restriktor() (utilities.R), which correctly appends the
# defined-parameter value (via object$CON$def.function) whenever
# object$parTable$op contains ":=". A 'gorica_est' object (the class
# con_gorica_est() returns -- used for every goric() call whose 'object'
# is a plain numeric estimate vector + VCOV, which is exactly the input
# mode goric_benchmark.R's internal recompute/per-draw goric() calls use)
# has that same $parTable/$CON$def.function information available and
# correctly populated; coef.gorica_est() just never looked at it. That
# meant coef(<hypothesis>, which = "restr") silently omitted a defined
# parameter's value for a numeric-vector-dispatched hypothesis while
# including it for a fitted-model-object-dispatched one -- the actual
# source of the column-count mismatch patched defensively (rbind_named_row())
# downstream in goric.R. Fixed here at the source, mirroring
# coef.restriktor()'s logic; the downstream rbind_named_row() guard is kept
# as a second, defensive layer (e.g. in case some other/future caller of
# coef.gorica_est() constructs a defined-parameter value itself again).
coef.gorica_est <- function(object, ..., which = c("restr", "unrestr"))  {
  which <- match.arg(which)

  b_name <- if (which == "restr") "b.restr" else "b.unrestr"
  if (is.null(object[[b_name]])) {
    stop(sprintf("Object has no '%s'.", b_name), call. = FALSE)
  }
  b_base <- object[[b_name]]

  b_def <- NULL
  has_defs <- !is.null(object$parTable$op) && any(object$parTable$op == ":=")
  if (has_defs) {
    if (is.null(object$CON$def.function) || !is.function(object$CON$def.function)) {
      stop("Defined ':=' parameters are present, but object$CON$def.function is missing.", call. = FALSE)
    }
    b_def <- object$CON$def.function(b_base)
  }

  c(b_base, b_def)
}

coef_named_vector <- function(x, VCOV = NULL, ...)  {
  if (!is.vector(coef(x))) {
    # Some fit objects (like mlm) render matrices (>1 x >1 matrices).
    # So, if not a vector, make it one, with names(!) coming from vcov.
    est <- as.vector(coef(x))
    # The covariance matrix may not exist (then NULL) or may not be a base 
    # matrix (e.g., a dpoMatrix from the Matrix package); as.matrix() keeps 
    # the row and column names.
    if (is.null(VCOV)) {
      VCOV <- tryCatch(as.matrix(suppressWarnings(vcov(x))), error = function(e) NULL)
    } else {
      VCOV <- as.matrix(VCOV)
    }
    vcov_names <- rownames(VCOV)
    if (is.null(vcov_names)) vcov_names <- colnames(VCOV)
    if (is.null(vcov_names) || length(vcov_names) != length(est)) {
      stop("\nrestriktor ERROR: The coefficients of the fitted model are not a vector, and ",
           "their names cannot be obtained from the (row or column) names of its covariance ",
           "matrix (vcov). Please provide a named vector of estimates and their covariance ",
           "matrix (VCOV) instead.", call. = FALSE)
    }
    names(est) <- vcov_names
    message("\nrestriktor Message: The coefficients from the fitted model have been converted into a vector. ",
            "The coefficient names are taken from the row names of the covariance matrix (vcov). ",
            "Use these names when specifying hypotheses. ",
            "Note: replace any ':' characters with '.' in hypothesis labels ",
            "(e.g., 'y1:x1' becomes 'y1.x1' and 'y1:(Intercept)' becomes 'y1..Intercept.')."
            )
  } else {
    est <- coef(x)
  }
  return(est)
}

check_sample_nobs <- function(sample_nobs, ...)  {
  if (length(sample_nobs) > 1) { 
    # Probably group sizes, then sample size is sum of group sizes
    sample_nobs <- sum(sample_nobs)
    message(paste0(
    "\nrestriktor Message: The argument 'sample_nobs' contains more than one value. ",
    "It is assumed that these represent group sizes; their total (", sample_nobs, 
    ") is used as the overall sample size."
    ))
  }
  return(sample_nobs)
}

check_N_with_sample_nobs <- function(N, sample_nobs, ...)  {
  # Check on N
  if (!is.null(sample_nobs) && sample_nobs != N) {
    message(paste0(
    "\nrestriktor Message: The (specified) 'sample_nobs' (or its sum = ", sample_nobs, 
    ") differs from the sample size derived from the fitted model (", N, "). ",
    "The model-based value is used instead."
    ))
  }
  return(N)
}

VCOV.unbiased <- function(model.org, sample_nobs = NULL, ...)  {
  sample_nobs <- check_sample_nobs(sample_nobs)
  N <- NULL 
  if (!is.na(model.org$df.residual) && !is.null(model.org$df.residual) && !is.null(model.org$rank)) {
    # Use cov.mx based on N not N-k, such that output goric and gorica are the same
    # Btw if est & VCOV are used instead of fitted object, then their gorica results differ...
    N_min_k <- model.org$df.residual
    N <- N_min_k + model.org$rank
    VCOV <- as.matrix(vcov(model.org)) * N_min_k / N
  } else if (!is.null(model.org$x) && !is.null(model.org$rank)) { 
    # Note: In rlm object model.org$df.residual is NA
    # Use cov.mx based on N not N-k, such that output goric and gorica are the same
    # Btw if est & VCOV are used instead of fitted object, then their gorica results differ...
    N <- dim(model.org$x)[1] 
    N_min_k <- N - model.org$rank
    VCOV <- as.matrix(vcov(model.org)) * N_min_k / N
  } else {
    # as.matrix(): in case vcov() renders, e.g., a dpoMatrix (the names are kept)
    VCOV <- as.matrix(suppressWarnings(vcov(model.org)))
    message(
    "\nrestriktor Message: The covariance matrix of the estimates was obtained via ",
    "'vcov()'. This represents the biased (restricted) sample covariance matrix, ",
    "not the unbiased version based on the full sample size ('N'). If the latter is ",
    "wanted, one can determine it oneself (e.g., for a covariance matrix based on N - k, ",
    "with k the number of estimated parameters: vcov(fit) * (N - k) / N) and specify it, ",
    "together with the (named) estimates, via goric(<estimates>, VCOV = <covariance matrix>, ...)."
    )
    # (long text is wrapped at getOption("restriktor.linewidth", 76) 
    # characters; see output_wrap.R)
    }
  # Check on N
  #if(!is.null(N) && sample_nobs != N) {
  if (!is.null(N) && !is.null(sample_nobs) && sample_nobs != N) {
    message(paste0(
    "\nrestriktor Message: The (specified) 'sample_nobs' (or its sum = ", sample_nobs, 
    ") differs from the sample size determined from the fitted model (", N, "). ",
    "The unbiased covariance matrix is computed using the model-based value."
    ))
  }
  
  return(VCOV)
}

# Message on the covariance matrix of the estimates obtained via vcov() of a 
# fitted object. restriktor uses (e.g., for lm objects) the covariance matrix 
# based on the total sample size N (as with maximum likelihood, ML), such 
# that the GORIC and GORICA render the same results. Whether vcov() renders 
# that version depends on the object:
#  - lavaan (and effectlite, which uses lavaan): with likelihood = "normal" 
#    (the default), vcov() is based on N: no message; with likelihood = 
#    "wishart", it is based on N - 1.
#  - lmerMod (lme4) and rma (metafor): with REML estimation (the default), 
#    vcov() is based on the REML (restricted) estimates of the variance 
#    components; with ML (REML = FALSE, or method = "ML"), it is not.
#  - otherwise: a general message.
# The messages say how the version based on N can be obtained, and that one 
# can always specify the estimates and their covariance matrix oneself, via
# goric(<named estimates>, VCOV = <covariance matrix>, ...).
message.VCOV <- function(object = NULL, ...)  {
  own_vcov <- paste0(" Alternatively, one can determine the covariance matrix oneself and ",
                     "specify it, together with the (named) estimates, via ",
                     "goric(<estimates>, VCOV = <covariance matrix>, ...).")
  lav <- NULL
  if (inherits(object, "lavaan")) lav <- object
  if (inherits(object, "effectlite")) lav <- tryCatch(object@results@lavresults, error = function(e) NULL)
  if (!is.null(lav)) {
    lik <- tryCatch(lavInspect(lav, "options")$likelihood, error = function(e) "normal")
    if (identical(lik, "wishart")) {
      message("\nrestriktor Message: The covariance matrix of the estimates was obtained via ",
              "vcov(). Since the model is fitted with likelihood = 'wishart', it is based on ",
              "N - 1 instead of the total sample size N. To use the version based on N, refit ",
              "the model with likelihood = 'normal' (the default in lavaan); this version equals ",
              "vcov(fit) * (N - 1) / N, with N = lavInspect(fit, 'ntotal').", own_vcov)
    }
    return(invisible(NULL))
  }
  if (inherits(object, "lmerMod")) {
    reml <- tryCatch(isTRUE(as.logical(object@devcomp$dims[["REML"]])), error = function(e) FALSE)
    if (reml) {
      message("\nrestriktor Message: The covariance matrix of the estimates was obtained via ",
              "vcov(). Since the model is fitted with REML (restricted maximum likelihood; the ",
              "default in lmer()), it is based on the REML estimates of the variance components, ",
              "not on the ML estimates based on the total sample size N. To use the ML version, ",
              "refit the model with REML = FALSE, e.g., goric(update(fit, REML = FALSE), ...).", 
              own_vcov)
    }
    return(invisible(NULL))
  }
  if (inherits(object, c("rma.uni", "rma.mv"))) {
    if (identical(object$method, "REML")) {
      message("\nrestriktor Message: The covariance matrix of the estimates was obtained via ",
              "vcov(). Since the model is fitted with method = 'REML' (restricted maximum ",
              "likelihood; the default in rma()), it is based on the REML estimate(s) of the ",
              "heterogeneity, not on the ML one(s). To use the ML version, refit the model with ",
              "method = 'ML', e.g., goric(update(fit, method = 'ML'), ...).", own_vcov)
    }
    return(invisible(NULL))
  }
  message(
  "\nrestriktor Message: The covariance matrix of the estimates was obtained via ",
  "'vcov()'. This is the biased (restricted) sample covariance matrix, ",
  "not the unbiased version based on the total sample size ('N').", own_vcov
  )
} 

message.VCOVvb <- function(...)  {
  message(
  "\nrestriktor Message: The covariance matrix of the estimates was obtained via ",
  "the 'vb' argument from the metafor package."
  )
}

check.type <- function(type, class, ...)  {
  if (type == "goric") {
    message("\nrestriktor Message: object of class ", class, " is only supported for",
            "type = 'gorica(c)'. The GORICA will be used, not the the GORIC.")
    type = "gorica"
  } else if (type == "goricc") {
    message("\nrestriktor Message: object of class ", class, " is only supported for", 
            "type = 'gorica(c)'. The GORICAC will be used, not the the GORICC.")
    type = "goricac"
  } else if (!c(type %in% c("gorica", "goricac"))) {
    message("\nrestriktor Message: object of class ", class, " is only supported for",
            "type = 'gorica(c)'. The GORICA will be used.")
    type = "gorica"
  } 
  return(type)
}

# Validate the values of user-specified priorICweights (used by goric() and
# all evSyn functions). Only the values are checked here (numeric, finite,
# non-negative, positive sum); the required length differs per function and
# is checked there.
check_priorICweights_values <- function(priorICweights) {
  if (!is.numeric(priorICweights) || length(priorICweights) == 0L ||
      any(!is.finite(priorICweights))) {
    stop("\nrestriktor ERROR: The argument 'priorICweights' should be a numeric vector ",
         "with finite values (no NA, NaN, or Inf).", call. = FALSE)
  }
  if (any(priorICweights < 0)) {
    stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ",
         "non-negative values (prior model probabilities). ",
         "Now, (some of) the values are negative.", call. = FALSE)
  }
  if (sum(priorICweights) <= 0) {
    stop("\nrestriktor ERROR: The argument 'priorICweights' should have a positive sum ",
         "(that is, not all values can be zero).", call. = FALSE)
  }
  invisible(TRUE)
}

# TRUE if the priorICweights do not add up to 1 (up to numerical precision),
# so that they need to be rescaled.
priorICweights_need_rescaling <- function(priorICweights) {
  abs(sum(priorICweights) - 1) > sqrt(.Machine$double.eps)
}

calculate_model_comparison_metrics <- function(x, priorICweights, penalty_factor = 2) {
  modelnames <- as.character(x$model)
  ## Log-likelihood
  LL = -2 * x$loglik
  delta_LL = LL - min(LL)
  loglik_weights = exp(0.5 * -delta_LL) / sum(exp(0.5 * -delta_LL))
  loglik_rw = loglik_weights %*% t(1/loglik_weights)
  diag(loglik_rw) = 1

  ## penalty
  # The IC value is -2*loglik + penalty_factor*penalty, so the penalty part
  # of the IC weight is exp(-0.5 * penalty_factor * penalty). With the
  # default penalty_factor = 2 this is exp(-penalty), as before. This way,
  # (loglik weight x penalty weight) stays proportional to the IC weight
  # (with equal priorICweights) for any penalty_factor.
  # Note: the priorICweights are deliberately not used in the loglik and
  # penalty weights; otherwise the prior would be counted twice in
  # (prior x loglik weight x penalty weight).
  delta_PT = x$penalty - min(x$penalty)
  penalty_weights = exp(-0.5 * penalty_factor * delta_PT) / sum(exp(-0.5 * penalty_factor * delta_PT))
  penalty_rw = penalty_weights %*% t(1/penalty_weights)
  diag(penalty_rw) = 1
  
  ## goric
  delta_goric = x$goric - min(x$goric)
  goric_weights = priorICweights * exp(0.5 * -delta_goric) / sum(priorICweights * exp(0.5 * -delta_goric))
  goric_rw = goric_weights %*% t(1/goric_weights)
  diag(goric_rw) = 1
  
  # if user specified hypotheses is >= 2 and comparison = unconstrained
  # add extra column with goric weights excluding unconstrained model.
  mn_unc_idx <- grep("unconstrained", modelnames)
  if (length(modelnames) > 2 && length(mn_unc_idx) > 0 && 
      which.max(goric_weights) != mn_unc_idx) {
    delta_goric = x$goric[-mn_unc_idx] - min(x$goric[-mn_unc_idx])
    priorICweights_adj <- priorICweights[-mn_unc_idx] / sum(priorICweights[-mn_unc_idx])
    goric_weights_without_unc = priorICweights_adj * exp(0.5 * -delta_goric) / 
      sum(priorICweights_adj * exp(0.5 * -delta_goric))
    goric_weights_without_unc <- c(goric_weights_without_unc, NA)
  } else { goric_weights_without_unc <- NULL }
  
  mn_heq_idx <- grep("Heq", modelnames)
  if (length(modelnames) > 2 && length(mn_heq_idx) > 0 && 
      which.max(goric_weights) != mn_heq_idx) {
    delta_goric = x$goric[-mn_heq_idx] - min(x$goric[-mn_heq_idx])
    priorICweights_adj <- priorICweights[-mn_heq_idx] / sum(priorICweights[-mn_heq_idx])
    goric_weights_without_heq = priorICweights_adj * exp(0.5 * -delta_goric) / 
      sum(priorICweights_adj * exp(0.5 * -delta_goric))
    goric_weights_without_heq <- c(NA, goric_weights_without_heq)
  } else { goric_weights_without_heq <- NULL }
  
  rownames(goric_rw) = modelnames
  rownames(penalty_rw) = modelnames
  rownames(loglik_rw) = modelnames
  colnames(goric_rw) = paste0("vs. ", modelnames)
  colnames(penalty_rw) = paste0("vs. ", modelnames)
  colnames(loglik_rw) = paste0("vs. ", modelnames)
  
  out <- list(loglik_weights = loglik_weights, 
              penalty_weights = penalty_weights,
              goric_weights = goric_weights,
              goric_weights_without_unc = goric_weights_without_unc,
              goric_weights_without_heq = goric_weights_without_heq,
              loglik_rw = loglik_rw,
              penalty_rw = penalty_rw,
              goric_rw = goric_rw,
              priorICweights = priorICweights)
  
  return(out)
}

# compute penalty term, where range restrictions are treated as ceq.
PT_Amat_meq <- function(Amat, meq) {
  PT_meq  <- meq
  # check for linear dependence
  RREF <- GaussianElimination(t(Amat)) # qr(Amat)$rank
  # remove linear dependent rows
  PT_Amat <- Amat[RREF$pivot, , drop = FALSE] 
  
  if (nrow(Amat) > 1) {
    # check for range restrictions, e.g., -1 < beta < 1
    idx_range_restrictions <- detect_range_restrictions(Amat)
    # range restrictions are treated as equalities for computing PT (goric)
    n_range_restrictions <- nrow(idx_range_restrictions)
    PT_meq <- meq + n_range_restrictions
    # reorder PT_Amat: ceq first, ciq second, needed for QP.solve()
    meq_order_idx <- RREF$pivot %in% c(idx_range_restrictions)
    PT_Amat <- rbind(PT_Amat[meq_order_idx, ], PT_Amat[!meq_order_idx, ])
  }
  
  return(list(PT_meq = PT_meq, PT_Amat = PT_Amat, RREF = RREF))
}


# Create a function to sort the elements in each string
sort_combination <- function(combination) {
  split_combination <- strsplit(combination, " vs. ")[[1]]
  #sorted_combination <- sort(split_combination)
  # Check if the combination includes "complement"
  if ("complement" %in% split_combination) {
    # Find the other element that is not "complement"
    other_element <- split_combination[split_combination != "complement"]
    sorted_combination <- c(other_element, "complement")
  } else if ("unconstrained" %in% split_combination) {
    # Find the other element that is not "unconstrained"
    other_element <- split_combination[split_combination != "unconstrained"]
    sorted_combination <- c(other_element, "unconstrained")
  } else {
    sorted_combination <- sort(split_combination)
  }
  paste(sorted_combination, collapse = " vs. ")
}


calculate_weight_bar <- function(Amat, meq, VCOV, mix_weights, seed, control,
                                 verbose, ...) {
  wt.bar <- NA
  if (nrow(Amat) == meq) {
    # equality constraints only
    wt.bar <- rep(0L, ncol(VCOV) + 1)
    wt.bar.idx <- ncol(VCOV) - qr(Amat)$rank + 1
    wt.bar[wt.bar.idx] <- 1
  } else if (all(c(Amat) == 0)) { 
    # unrestricted case
    wt.bar <- c(rep(0L, ncol(VCOV)), 1)
  } else if (mix_weights == "boot") { 
    # compute chi-square-bar weights based on Monte Carlo simulation
    wt.bar <- con_weights_boot(VCOV = VCOV,
                               Amat = Amat, 
                               meq  = meq, 
                               R    = ifelse(is.null(control$mix_weights_bootstrap_limit), 
                                             1e5L, control$mix_weights_bootstrap_limit),
                               seed = seed,
                               convergence_crit = ifelse(is.null(control$convergence_crit), 
                                                         5e-03, control$convergence_crit),
                               chunk_size = ifelse(is.null(control$chunk_size), 
                                                   5000L, control$chunk_size),
                               verbose = verbose, ...)
    attr(wt.bar, "mix_weights_bootstrap_limit") <- control$mix_weights_bootstrap_limit 
  } else if (mix_weights == "pmvnorm" && meq < nrow(Amat)) {
    # compute chi-square-bar weights based on pmvnorm
    wt.bar <- rev(con_weights(Amat %*% VCOV %*% t(Amat), meq = meq, 
                              tolerance = ifelse(is.null(control$tolerance), 1e-15, control$tolerance), 
                              ridge_constant = ifelse(is.null(control$ridge_constant), 1e-05, control$ridge_constant), 
                              ...))
    
    # Check if wt.bar contains NaN values
    if (any(is.nan(wt.bar))) {
      mix_weights <- "boot"
      wt.bar <- con_weights_boot(VCOV = VCOV,
                                 Amat = Amat, 
                                 meq  = meq, 
                                 R    = ifelse(is.null(control$mix_weights_bootstrap_limit), 
                                               1e5L, control$mix_weights_bootstrap_limit),
                                 seed = seed,
                                 convergence_crit = ifelse(is.null(control$convergence_crit), 
                                                           5e-03, control$convergence_crit),
                                 chunk_size = ifelse(is.null(control$chunk_size), 
                                                     5000L, control$chunk_size),
                                 verbose = verbose, ...)
      attr(wt.bar, "mix_weights_bootstrap_limit") <- control$mix_weights_bootstrap_limit   
      # the weights are now based on the bootstrap: label them as such, so that
      # the callers (and penalty_goric()) use the levels 0:ncol(VCOV), which
      # belong to the boot weights (and not the 'pmvnorm' levels).
      attr(wt.bar, "method") <- "boot"
    } 
  }
  return(wt.bar)
}



# Functie om rijen te filteren uit de parameter tabel
# extract_constraints <- function(parameter_table, hypotheses) {
#   # 1. Verwijder alle spaties in hypotheses
#   clean_hypotheses <- gsub("\\s+", "", hypotheses)
#   
#   # 2. Definieer de model- en constraint-operators
#   model_operators <- c("=~", "<~", "~*~", "~~", "~", "\\|", "%")
#   constraint_operators <- c("<", ">", "=", "==", ":=")
#   
#   # 3. Splits de hypotheses in afzonderlijke constraints
#   subconstraints <- unlist(strsplit(clean_hypotheses, ",|;|&|\\n"))
#   
#   # Functie om model-onderdelen te parseren
#   parse_model <- function(expression) {
#     for (op in model_operators) {
#       if (grepl(op, expression, fixed = TRUE)) {
#         parts <- unlist(strsplit(expression, op, fixed = TRUE))
#         if (length(parts) == 2) {
#           return(list(lhs = parts[1], op = op, rhs = parts[2]))
#         }
#       }
#     }
#     return(NULL)
#   }
#   
#   # Parse alle subconstraints
#   parsed_constraints <- lapply(subconstraints, function(constraint) {
#     for (c_op in constraint_operators) {
#       if (grepl(c_op, constraint, fixed = TRUE)) {
#         terms <- unlist(strsplit(constraint, c_op, fixed = TRUE))
#         if (length(terms) == 2) {
#           return(list(lhs = parse_model(terms[1]), 
#                       c_op = c_op, 
#                       rhs = parse_model(terms[2])))
#         }
#       }
#     }
#     return(list(lhs = parse_model(constraint), c_op = NULL, rhs = NULL))
#   })
#   
#   # Filter parameter_table voor elke constraint
#   results <- lapply(parsed_constraints, function(pc) {
#     if (!is.null(pc$lhs) && !is.null(pc$rhs)) {
#       # Filter met beide zijden van de constraint
#       parameter_table[
#         (parameter_table$lhs == pc$lhs$lhs & parameter_table$op == pc$lhs$op & parameter_table$rhs == pc$lhs$rhs) |
#           (parameter_table$lhs == pc$rhs$lhs & parameter_table$op == pc$rhs$op & parameter_table$rhs == pc$rhs$rhs), ]
#     } else if (!is.null(pc$lhs)) {
#       # Filter alleen met lhs (indien rhs ontbreekt)
#       parameter_table[
#         parameter_table$lhs == pc$lhs$lhs & parameter_table$op == pc$lhs$op & parameter_table$rhs == pc$lhs$rhs, ]
#     } else {
#       NULL
#     }
#   })
#   
#   # Combineer alle resultaten
#   result <- do.call(rbind, results)
#   
#   return(result)
# }
# 
# 
# # Voorbeeldgebruik
# hypotheses <- "dem60=~y2>dem65=~y6, dem60=~y3>dem65=~y7,dem60=~y4>dem65=~y8"
# 
# model1 <- '
#     A =~ Ab + Al + Af + An + Ar + Ac 
#     B =~ Bb + Bl + Bf + Bn + Br + Bc 
# '
# # Use the lavaan sem function to execute the confirmatory factor analysis
# fit1 <- sem(model1, data = sesamesim, std.lv = TRUE)
# 
# parameter_table <- parameterTable(fit1)
# hypotheses1 <-
#   " A=~Ab > .6 & A=~Al > .6 & A=~Af > .6 & A=~An > .6 & A=~Ar > .6 & A=~Ac >.6 & 
# B=~Bb > .6 & B=~Bl > .6 & B=~Bf > .6 & B=~Bn > .6 & B=~Br > .6 & B=~Bc >.6"
# 
# 
# model2 <- '
#     A  =~ Ab + Al + Af + An + Ar + Ac 
#     B =~ Bb + Bl + Bf + Bn + Br + Bc
# 
#     A ~ B + age + peabody
# '
# fit2 <- sem(model2, data = sesamesim, std.lv = TRUE)
# hypotheses2 <- "A~B > A~peabody = A~age = 0; 
#                A~B > A~peabody > A~age = 0; 
# A~B > A~peabody > A~age > 0"
# parameter_table <- parameterTable(fit2)
# extract_constraints(parameter_table, hypotheses2)

