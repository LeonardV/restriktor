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

# Sample size for the penalties (type = 'goricc' or 'goricac') of a fitted 
# model whose estimates are the input (e.g., lavaan, lme4, rma): the 
# specified 'sample_nobs', if any (group sizes are summed; see 
# check_sample_nobs()), and otherwise the sample size N derived from the 
# fitted model. So, a specified sample_nobs takes precedence, as for lm 
# objects (see VCOV.unbiased()); the covariance matrix of the estimates is 
# always that of the fitted model.
check_N_with_sample_nobs <- function(N, sample_nobs, ...)  {
  if (is.null(sample_nobs)) {
    return(N)
  }
  if (!is.numeric(sample_nobs) || length(sample_nobs) == 0L || anyNA(sample_nobs)) {
    stop("\nrestriktor ERROR: the argument 'sample_nobs' should be a number (the ",
         "total sample size) or a vector of group sizes.", call. = FALSE)
  }
  sample_nobs <- check_sample_nobs(sample_nobs) # take sum in case of group sizes
  if (length(N) == 1L && !is.na(N) && sample_nobs != N) {
    message(paste0(
    "\nrestriktor Message: The (specified) 'sample_nobs' (or its sum = ", sample_nobs, 
    ") differs from the sample size derived from the fitted model (", N, "). ",
    "The specified value is used for the penalties (type = 'goricc' or 'goricac'); ",
    "the covariance matrix of the estimates is based on the fitted model."
    ))
  }
  return(sample_nobs)
}

VCOV.unbiased <- function(model.org, sample_nobs = NULL, ...)  {
  sample_nobs <- check_sample_nobs(sample_nobs)
  N <- NULL 
  if (!is.null(model.org$df.residual) && !is.na(model.org$df.residual) && !is.null(model.org$rank)) {
    # Use cov.mx based on N not N-k, such that output goric and gorica are the same
    # Btw if est & VCOV are used instead of fitted object, then their gorica results differ...
    N_min_k <- model.org$df.residual
    N <- N_min_k + model.org$rank
    VCOV <- as.matrix(vcov(model.org)) * N_min_k / N
    # A glm with a fixed dispersion parameter (binomial, poisson): vcov() is
    # the inverse information, which is not based on N - k; no rescaling.
    if (inherits(model.org, "glm") &&
        model.org$family$family %in% c("binomial", "poisson")) {
      VCOV <- as.matrix(vcov(model.org))
    }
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
    "The specified value is used for the penalties (type = 'goricc' or 'goricac'); ",
    "the covariance matrix of the estimates is based on the fitted model."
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

# The argument 'type' of goric(): one of "goric", "goricc", "gorica", or 
# "goricac" (not case sensitive, e.g., 'GORICAC' is 'goricac'). Any other 
# value (e.g., a typo like "goricca") gives an error.
check_goric_type <- function(type) {
  valid <- c("goric", "goricc", "gorica", "goricac")
  if (!is.character(type) || length(type) != 1L || is.na(type) || 
      !(tolower(type) %in% valid)) {
    stop("\nrestriktor ERROR: the argument 'type' should be one of ",
         paste0("\"", valid, "\"", collapse = ", "), ". Now, it is: ", 
         paste(deparse(type), collapse = " "), ".", call. = FALSE)
  }
  tolower(type)
}

# Input other than a fitted lm-type model (e.g., estimates, lavaan, lme4, rma):
# only the GORICA(C) is available, so type = "goric" becomes "gorica" and
# type = "goricc" becomes "goricac" (with a message). An invalid type gives 
# an error (see check_goric_type()).
check.type <- function(type, class, ...)  {
  type <- check_goric_type(type)
  if (type == "goric") {
    message("\nrestriktor Message: object of class ", class, " is only supported for ",
            "type = 'gorica(c)'. The GORICA will be used, not the GORIC.")
    type <- "gorica"
  } else if (type == "goricc") {
    message("\nrestriktor Message: object of class ", class, " is only supported for ", 
            "type = 'gorica(c)'. The GORICAC will be used, not the GORICC.")
    type <- "goricac"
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
  loglik_weights = ic_weights_log(LL)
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
  penalty_weights = ic_weights_log(penalty_factor * x$penalty)
  penalty_rw = penalty_weights %*% t(1/penalty_weights)
  diag(penalty_rw) = 1
  
  ## goric
  # The column with the IC values is called after the type ('goric', 
  # 'goricc', 'gorica', or 'goricac'); it is selected by its exact name 
  # (x$goric would rely on partial matching for the other types).
  ic_name <- intersect(c("goric", "goricc", "gorica", "goricac"), names(x))[1L]
  IC <- x[[ic_name]]
  # On the log scale (see ic_weights_log()): a prior of 0 gives a weight of 0 
  # (not NaN), also when the differences in IC values are very large.
  goric_weights = ic_weights_log(IC, priorICweights)
  goric_rw = goric_weights %*% t(1/goric_weights)
  diag(goric_rw) = 1
  
  # if user specified hypotheses is >= 2 and comparison = unconstrained
  # add extra column with goric weights excluding unconstrained model.
  # (exact names: a specified hypothesis can have a name that contains 
  # 'unconstrained' or 'Heq', e.g., 'unconstrained1')
  mn_unc_idx <- which(modelnames == "unconstrained")
  if (length(modelnames) > 2 && length(mn_unc_idx) > 0 && 
      which.max(goric_weights) != mn_unc_idx) {
    priorICweights_adj <- priorICweights[-mn_unc_idx] / sum(priorICweights[-mn_unc_idx])
    goric_weights_without_unc = ic_weights_log(IC[-mn_unc_idx], priorICweights_adj)
    goric_weights_without_unc <- c(goric_weights_without_unc, NA)
  } else { goric_weights_without_unc <- NULL }
  
  mn_heq_idx <- which(modelnames == "Heq")
  if (length(modelnames) > 2 && length(mn_heq_idx) > 0 && 
      which.max(goric_weights) != mn_heq_idx) {
    priorICweights_adj <- priorICweights[-mn_heq_idx] / sum(priorICweights[-mn_heq_idx])
    goric_weights_without_heq = ic_weights_log(IC[-mn_heq_idx], priorICweights_adj)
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

# Key of a restriction row (and its negative) for recognising identical rows
# and range restrictions (a row and its negative): the row and its rhs are 
# scaled to unit length first, so that the key does not depend on how the
# restriction is written ('x > 0.2' and '2*x > 0.4'; 'x < 0.5' and '-2*x > -1').
# Rounded to 10 significant digits against floating-point noise.
con_row_key <- function(row, rhs = 0) {
  row <- as.numeric(row)
  nrm <- sqrt(sum(row^2))
  if (!is.finite(nrm) || nrm == 0) nrm <- 1
  rn <- signif(row / nrm, 10) + 0
  list(key = paste(rn, collapse = "|"), key_neg = paste(-rn + 0, collapse = "|"),
       rhs = as.numeric(rhs) / nrm)
}

# compute penalty term, where range restrictions are treated as ceq.
PT_Amat_meq <- function(Amat, meq) {
  # check for linear dependence
  # (rows scaled to unit length, An: whether a restriction is linearly
  # dependent on, or implied by, other restrictions does not depend on how it
  # is written, e.g., 'x > 0' or '1e-8*x > 0'; see con_rank_Amat(). The rows
  # of the output PT_Amat are those of Amat.)
  An <- con_normalize_rows(Amat)
  RREF <- GaussianElimination(t(An))
  nr <- nrow(Amat)
  eq_idx <- seq_len(meq)
  drop_idx <- integer(0)
  if (nr > 1) {
    # check for range restrictions, e.g., -1 < beta < 1
    idx_range_restrictions <- detect_range_restrictions(Amat)
    # range restrictions are treated as equalities for computing PT (goric):
    # the first row of each pair becomes an equality, the second is dropped
    eq_idx   <- unique(c(eq_idx, idx_range_restrictions[, 1]))
    drop_idx <- setdiff(idx_range_restrictions[, 2], eq_idx)
  }
  # equalities: keep a linearly independent set (a dependent equality is
  # redundant)
  if (length(eq_idx) > 0L) {
    eq_idx <- eq_idx[GaussianElimination(t(An[eq_idx, , drop = FALSE]))$pivot]
  }
  PT_meq <- length(eq_idx)
  # inequalities: only those that are implied by the equalities (i.e., in the
  # row space of the equalities) are dropped. Other linearly dependent rows
  # are not necessarily redundant (e.g., '(x1, x2) < (x3, x4)') and are kept;
  # the level probabilities are then computed with mix_weights = "boot".
  iq_idx <- setdiff(seq_len(nr), c(eq_idx, drop_idx, seq_len(meq)))
  if (PT_meq > 0L && length(iq_idx) > 0L) {
    Aeq <- An[eq_idx, , drop = FALSE]
    res <- qr.resid(qr(t(Aeq)), t(An[iq_idx, , drop = FALSE]))
    iq_idx <- iq_idx[colSums(abs(res)) > sqrt(.Machine$double.eps) *
                       pmax(1, rowSums(abs(An[iq_idx, , drop = FALSE])))]
  }
  # an inequality row that is a nonnegative combination of the other
  # inequality rows (plus any combination of the equality rows) is implied by
  # them (Farkas' lemma) and can be left out without changing the cone, e.g.,
  # 'x1 > x3' in 'x1 > x2; x2 > x3; x1 > x3', or a rescaled copy of a row.
  # What is left can often be handled by mix_weights = "pmvnorm".
  if (length(iq_idx) > 1L && con_rank_Amat(Amat) < length(eq_idx) + length(iq_idx)) {
    G <- t(An[iq_idx, , drop = FALSE])
    if (PT_meq > 0L) G <- qr.resid(qr(t(An[eq_idx, , drop = FALSE])), G)
    keep <- rep(TRUE, ncol(G))
    for (k in rev(seq_len(ncol(G)))) {
      oth <- keep
      oth[k] <- FALSE
      if (!any(oth)) next
      dev <- nnls::nnls(G[, oth, drop = FALSE], G[, k])$deviance
      if (dev < 1e-12 * max(1, sum(G[, k]^2))) keep[k] <- FALSE
    }
    iq_idx <- iq_idx[keep]
  }
  # ceq first, ciq second, needed for QP.solve()
  PT_Amat <- Amat[c(eq_idx, iq_idx), , drop = FALSE]
  
  list(PT_meq = PT_meq, PT_Amat = PT_Amat, RREF = RREF)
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
  # the level probabilities do not depend on the length of the rows of Amat
  # (the cone is the same); with rows of unit length, Amat VCOV t(Amat) is not
  # numerically singular for a restriction such as '1e-8*z == 0' (see 
  # con_rank_Amat())
  Amat <- con_normalize_rows(Amat)
  if (nrow(Amat) == meq) {
    # equality constraints only
    wt.bar <- rep(0L, ncol(VCOV) + 1)
    wt.bar.idx <- ncol(VCOV) - con_rank_Amat(Amat) + 1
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





# Numerically stable (prior-weighted) IC weights:
#   w_i = prior_i * exp(-IC_i / 2) / sum_j prior_j * exp(-IC_j / 2)
# computed via log-sum-exp. A zero prior gives a zero weight (not NaN),
# and very large IC differences do not underflow to 0/0.
# An IC of -Inf (infinite support) gives weight 1 for that model (shared
# equally among several models with IC = -Inf) and 0 for the others; a NaN/NA
# IC gives NaN weights.
ic_weights_log <- function(IC, prior = NULL) {
  if (is.null(prior)) {
    prior <- rep(1, length(IC))
  }
  prior <- unname(prior)
  lw <- -IC / 2 + log(prior)              # log(0) = -Inf for a zero prior
  lw[prior == 0] <- -Inf
  if (anyNA(lw)) {
    return(rep(NaN, length(IC)))
  }
  if (any(lw == Inf)) {
    w <- as.numeric(lw == Inf)
    return(w / sum(w))
  }
  m <- max(lw)
  if (!is.finite(m)) {
    # all models have IC = Inf (or prior 0): no information at all
    return(rep(NaN, length(IC)))
  }
  w <- exp(lw - m)
  w / sum(w)
}

# Construct the equality-restricted hypothesis (Heq) belonging to an 
# order-restricted hypothesis by replacing '<' and '>' by '='. Before that,
# inequality restrictions that are identical to another one (only the one 
# with the largest rhs is kept, e.g., x1 > 0.2 is removed when x1 > 0.5 is 
# also specified) or that are implied by an equality restriction are removed,
# since the equality versions of those would conflict (x1 = 0.5 and x1 = 0.2).
# Only exact duplicates of the Jacobian rows are recognised: an inequality
# that is implied by a combination of others, or a scalar multiple of another
# one, is not. In that case Heq is inconsistent and the error is caught when
# fitting Heq (see fit_hypothesis()).
# Returns NULL when no inequality restriction remains (Heq would be identical
# to the hypothesis itself), and gives an error for a range restriction
# (0 < x1 < 1), for which Heq is not defined. If the syntax cannot be parsed,
# the plain substitution is returned.
goric_heq_constraints <- function(object, hypothesis) {
  heq_error <- function(...) {
    stop(structure(class = c("restriktor_heq_error", "error", "condition"),
                   list(message = paste0(...), call = NULL)))
  }
  
  # a constraint matrix (list(constraints =, rhs =, neq =)): all rows become
  # equality restrictions, after the same redundancy/range checks
  if (is.list(hypothesis)) {
    return(goric_heq_constraints_matrix(hypothesis, heq_error))
  }
  if (!is.character(hypothesis)) {
    stop("\nrestriktor ERROR: Heq = TRUE requires a character hypothesis or a ",
         "list with a constraint matrix (constraints, rhs, neq).", call. = FALSE)
  }
  Hceq_default <- gsub("<|>", "=", hypothesis)
  
  Hceq <- tryCatch({
    singles <- unlist(lapply(hypothesis, function(h) {
      syntax <- process_constraint_syntax(clean_constraints(h))
      unlist(lapply(lapply(syntax, process_abs_and_expand), 
                    expand_compound_constraints))
    }), use.names = FALSE)
    singles <- unique(singles[singles != ""])
    
    # a range restriction written with abs() (e.g., abs(x1) < 0.2 or 
    # abs(x1) < 0.2*sd) is evaluated as two inequalities (see 
    # rewrite_abs_range()), so there is no equality version either; 'sd' is
    # only replaced here to recognise the bound; a parameter called 'sd' is
    # not replaced (as in con_constraints())
    par_labels <- tryCatch(names(coef(object)), error = function(e) NULL)
    if (is.null(par_labels)) par_labels <- names(object)
    singles_sd <- tryCatch(suppressMessages(con_sd_substitute(singles, object, 
                                                              list(label = par_labels))),
                           error = function(e) singles)
    is_abs_range <- vapply(singles_sd, function(s) {
      isTRUE(attr(rewrite_abs_range(s), "abs_range"))
    }, logical(1), USE.NAMES = FALSE)
    if (any(is_abs_range)) {
      heq_error("\nrestriktor ERROR: The equality-restricted hypothesis ",
                "(Heq) cannot be formed: the hypothesis contains a range ",
                "restriction (", paste(singles[is_abs_range], collapse = "; "),
                "), for which there is no equality version. ",
                "Use Heq = FALSE or compare the hypothesis to an ",
                "equality-restricted hypothesis of your own.")
    }
    
    is_def  <- grepl(":=", singles, fixed = TRUE)
    is_ineq <- grepl("[<>]", singles) & !is_def
    is_eq   <- grepl("=", singles, fixed = TRUE) & !is_def & !is_ineq
    
    if (sum(is_ineq) < 1L) {
      # no inequality restrictions: Heq would equal the hypothesis itself
      NULL
    } else if (sum(is_ineq) < 2L && !any(is_eq)) {
      Hceq_default
    } else {
      # Amat row and rhs of each single restriction
      get_row <- function(s) {
        defs <- singles[is_def]
        cc <- con_constraints(object, constraints = paste(c(defs, s), collapse = "\n"))
        if (NROW(cc$Amat) != 1L) {
          stop("not a single linear restriction")
        }
        # (row and rhs scaled to unit length: 'x > 0.2' and '2*x > 0.4' are
        # the same restriction, see con_row_key())
        k <- con_row_key(c(cc$Amat), cc$bvec)
        list(key = k$key, key_neg = k$key_neg, rhs = k$rhs)
      }
      idx_ineq <- which(is_ineq)
      rows_ineq <- lapply(singles[idx_ineq], get_row)
      keys_eq <- unlist(lapply(singles[is_eq], function(s) {
        r <- get_row(s)
        c(r$key, r$key_neg)
      }))
      keys_ineq <- vapply(rows_ineq, `[[`, character(1), "key")
      keys_ineq_neg <- vapply(rows_ineq, `[[`, character(1), "key_neg")
      rhs_ineq  <- vapply(rows_ineq, `[[`, numeric(1), "rhs")
      
      # range restrictions (a lower and an upper bound on the same linear
      # combination, e.g., 0.2 < x1 < 0.5): Heq is not defined
      is_range <- keys_ineq_neg %in% keys_ineq
      if (any(is_range)) {
        # the same bound on both sides (x1 > 1; x1 < 1) is an equality
        same_bound <- vapply(seq_along(keys_ineq), function(i) {
          j <- which(keys_ineq == keys_ineq_neg[i])
          length(j) > 0L && isTRUE(all.equal(rhs_ineq[i], -rhs_ineq[j[1]]))
        }, logical(1))
        if (any(is_range & !same_bound)) {
          heq_error("\nrestriktor ERROR: The equality-restricted hypothesis ",
                    "(Heq) cannot be formed: the hypothesis contains a range ",
                    "restriction (", 
                    paste(singles[idx_ineq][is_range & !same_bound], collapse = "; "),
                    "), for which there is no equality version. ",
                    "Use Heq = FALSE or compare the hypothesis to an ",
                    "equality-restricted hypothesis of your own.")
        }
      }
      
      drop <- rep(FALSE, length(singles))
      # inequalities implied by an equality restriction
      drop[idx_ineq[keys_ineq %in% keys_eq]] <- TRUE
      # identical inequality rows: keep the one with the largest rhs
      ord <- order(-rhs_ineq)
      dupl <- duplicated(keys_ineq[ord])
      drop[idx_ineq[ord][dupl]] <- TRUE
      
      if (!any(is_ineq & !drop)) {
        # all inequalities are implied by the equality restrictions
        NULL
      } else if (!any(drop)) {
        Hceq_default
      } else {
        gsub("<|>", "=", paste(singles[!drop], collapse = "; "))
      }
    }
  }, error = function(e) {
    if (inherits(e, "restriktor_heq_error")) {
      stop(e)
    }
    Hceq_default
  })
  
  Hceq
}

# Heq for a hypothesis given as a constraint matrix (list(constraints =, 
# rhs =, neq =)): the inequality rows become equality rows. As for the 
# character version, inequality rows identical to an equality row or to 
# another inequality row (the one with the largest rhs is kept) are removed
# first; a range restriction (a row and its negative) gives an error.
# Returns NULL when no inequality row remains.
goric_heq_constraints_matrix <- function(hypothesis, heq_error) {
  names(hypothesis) <- tolower(names(hypothesis))
  Amat <- hypothesis$constraints
  if (is.null(Amat)) {
    stop("\nrestriktor ERROR: The list objects must be named 'constraints', ",
         "'rhs' and 'neq'.", call. = FALSE)
  }
  if (!is.matrix(Amat)) {
    Amat <- rbind(Amat)
  }
  bvec <- if (is.null(hypothesis$rhs)) rep(0, nrow(Amat)) else hypothesis$rhs
  meq  <- if (is.null(hypothesis$neq)) 0L else as.integer(hypothesis$neq)
  if (length(bvec) != nrow(Amat) || meq < 0L || meq > nrow(Amat)) {
    stop("\nrestriktor ERROR: 'rhs' must have one element per row of ",
         "'constraints' and 'neq' cannot exceed the number of rows.", call. = FALSE)
  }
  
  # (rows and rhs scaled to unit length, see con_row_key())
  keys    <- lapply(seq_len(nrow(Amat)), function(i) con_row_key(Amat[i, ], bvec[i]))
  key     <- vapply(keys, `[[`, character(1), "key")
  key_neg <- vapply(keys, `[[`, character(1), "key_neg")
  is_eq   <- seq_len(nrow(Amat)) <= meq
  idx_ineq <- which(!is_eq)
  if (length(idx_ineq) == 0L) {
    return(NULL)
  }
  keys_ineq     <- key[idx_ineq]
  keys_ineq_neg <- key_neg[idx_ineq]
  rhs_ineq      <- vapply(keys[idx_ineq], `[[`, numeric(1), "rhs")
  keys_eq       <- c(key[is_eq], key_neg[is_eq])
  
  # range restrictions (a row and its negative, e.g., x1 > 0.2 and -x1 > -0.5)
  is_range <- keys_ineq_neg %in% keys_ineq
  if (any(is_range)) {
    same_bound <- vapply(seq_along(keys_ineq), function(i) {
      j <- which(keys_ineq == keys_ineq_neg[i])
      length(j) > 0L && isTRUE(all.equal(rhs_ineq[i], -rhs_ineq[j[1]]))
    }, logical(1))
    if (any(is_range & !same_bound)) {
      heq_error("\nrestriktor ERROR: The equality-restricted hypothesis ",
                "(Heq) cannot be formed: the constraint matrix contains a range ",
                "restriction (row(s) ", 
                paste(idx_ineq[is_range & !same_bound], collapse = ", "),
                "), for which there is no equality version. ",
                "Use Heq = FALSE or compare the hypothesis to an ",
                "equality-restricted hypothesis of your own.")
    }
  }
  
  drop <- rep(FALSE, nrow(Amat))
  drop[idx_ineq[keys_ineq %in% keys_eq]] <- TRUE
  ord <- order(-rhs_ineq)
  drop[idx_ineq[ord][duplicated(keys_ineq[ord])]] <- TRUE
  if (!any(!is_eq & !drop)) {
    return(NULL)
  }
  list(constraints = Amat[!drop, , drop = FALSE], rhs = bvec[!drop], 
       neq = sum(!drop))
}

# Fit one hypothesis (restriktor() or con_gorica_est()). For the generated
# Heq hypothesis, an error about an inconsistent set of equality restrictions
# (e.g., 'x1 > x2 > 0.1; x1 > 0.05' -> 'x1 = x2 = 0.1; x1 = 0.05') is
# reported with a clear message instead of the raw quadprog/restriktor error;
# any other error is re-thrown unchanged.
fit_hypothesis <- function(name, fun, args) {
  if (!identical(name, "Heq")) {
    return(do.call(fun, args))
  }
  tryCatch(do.call(fun, args), error = function(e) {
    msg <- trimws(gsub("\\s+", " ", conditionMessage(e)))
    if (!grepl("constraints are inconsistent|constraints are conflicting|cannot exceed the number of constraints", msg)) {
      stop(e)
    }
    heq_txt <- if (is.character(args$constraints)) {
      paste(args$constraints, collapse = "; ")
    } else {
      "all rows of the constraint matrix as equalities"
    }
    stop("\nrestriktor ERROR: The equality-restricted hypothesis (Heq) cannot ",
         "be formed for this hypothesis: replacing its inequality restrictions ",
         "by equalities (", heq_txt, ") gives ",
         "a set of restrictions that cannot be fitted (", msg, "). ",
         "This happens when an inequality is implied by (a combination of) ",
         "the other restrictions. Use Heq = FALSE or remove the redundant ",
         "restriction(s).", call. = FALSE)
  })
}

# Named weights (e.g., priorICweights = c(H2 = .9, H1 = .1)) are linked to the
# hypotheses (or studies) by name instead of by position: the weights are
# re-ordered to the order of 'ref'. Unnamed weights are returned as they are
# (and are thus used in the order in which they are given). The names must be
# exactly those in 'ref' (each used once); otherwise, an error is given.
# 'failsafe': name of the failsafe hypothesis in 'ref' ('complement' or
# 'unconstrained'), which may be referred to by either of these two names.
match_named_weights <- function(w, ref, name = "priorICweights", 
                                what = "hypotheses in the set", failsafe = NULL,
                                failsafe_aliases = c("complement", "unconstrained")) {
  w_names <- names(w)
  if (is.null(w_names) || is.null(ref) || length(w) != length(ref)) {
    return(w)
  }
  if (all(w_names == "")) {
    return(unname(w))
  }
  ref <- as.character(ref)
  w_names_m <- w_names
  if (!is.null(failsafe)) {
    # (other names for the failsafe hypothesis; case is ignored)
    w_names_m[tolower(w_names_m) %in% tolower(failsafe_aliases)] <- failsafe
  }
  if (anyDuplicated(w_names_m) || !setequal(w_names_m, ref)) {
    stop("\nrestriktor ERROR: The names of '", name, "' (", 
         paste(sQuote(w_names), collapse = ", "), ") do not match the names of the ", 
         what, " (", paste(sQuote(ref), collapse = ", "), "). Either use exactly ",
         "these names, or specify the values without names (in the order of the ", 
         what, ").", call. = FALSE)
  }
  names(w) <- w_names_m
  unname(w[ref])
}

# Prior IC weights specified as a matrix (or data frame) with one row or one
# column are used as a vector (keeping the names, if any); a matrix with more
# rows and columns gives an error.
priorICweights_as_vector <- function(priorICweights) {
  if (is.data.frame(priorICweights)) {
    priorICweights <- as.matrix(priorICweights)
  }
  d <- dim(priorICweights)
  if (is.null(d)) {
    return(priorICweights)
  }
  if (length(d) != 2L || min(d) != 1L) {
    stop("\nrestriktor ERROR: The argument 'priorICweights' should be a vector (or a matrix ",
         "with one row or one column), with one value per hypothesis in the set. ",
         "Now, it is a ", paste(d, collapse = " x "), " matrix.", call. = FALSE)
  }
  nms <- if (d[1] == 1L) colnames(priorICweights) else rownames(priorICweights)
  out <- as.vector(priorICweights)
  names(out) <- nms
  out
}

# Matrices with ratios of weights (ratio.gw, ratio.pw, ratio.lw) --------------
# The row of the best hypothesis is labelled with " (best)" (e.g., 'H1 (best)'),
# which is informative when inspecting the matrix. To make sure that a row
# can also be selected by the name of the hypothesis itself, whichever
# hypothesis is the best one, these matrices have the class 'goric_ratio':
# both x["H1 (best)", ] and x["H1", ] work. Apart from that, they behave as
# ordinary matrices.
as_goric_ratio <- function(m) {
  if (is.matrix(m) && !inherits(m, "goric_ratio")) {
    class(m) <- c("goric_ratio", "matrix", "array")
  }
  m
}

mark_best_ratio <- function(m, best_hypo) {
  if (is.matrix(m) && length(best_hypo) == 1L && !is.na(best_hypo) && 
      best_hypo >= 1L && best_hypo <= nrow(m)) {
    rownames(m)[best_hypo] <- paste0(rownames(m)[best_hypo], " (best)")
  }
  as_goric_ratio(m)
}

"[.goric_ratio" <- function(x, i, j, ..., drop = TRUE) {
  y <- unclass(x)
  # x[i]: indexing as a vector (or with a matrix)
  n_args <- nargs() - (if (missing(drop)) 0L else 1L)
  if (n_args < 3L) {
    return(if (missing(i)) y[] else y[i])
  }
  # row names without the label of the best hypothesis are accepted as well
  if (!missing(i) && is.character(i) && !is.null(rownames(y))) {
    rn <- rownames(y)
    pos <- match(i, rn)
    not_found <- is.na(pos)
    pos[not_found] <- match(i[not_found], sub(" \\(best\\)$", "", rn))
    if (!anyNA(pos)) i <- pos
  }
  out <- if (missing(i) && missing(j)) {
    y[, , drop = drop]
  } else if (missing(i)) {
    y[, j, drop = drop]
  } else if (missing(j)) {
    y[i, , drop = drop]
  } else {
    y[i, j, drop = drop]
  }
  if (is.matrix(out)) out <- as_goric_ratio(out)
  out
}

print.goric_ratio <- function(x, ...) {
  print(unclass(x), ...)
  invisible(x)
}

# The IC weights (column '<type>.weights', e.g., 'goricac.weights') of the
# result table of a goric object: by name, not by position.
result_ic_weights <- function(result) {
  col <- grep("^(goric|gorica|goricc|goricac)\\.weights$", names(result), value = TRUE)
  if (length(col) != 1L) {
    stop("\nrestriktor ERROR: the column with the IC weights (e.g., 'goric.weights') ",
         "could not be found in the result table.", call. = FALSE)
  }
  result[[col]]
}
