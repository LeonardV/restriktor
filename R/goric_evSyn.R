## input options
# 1. est + vcov
# 2. LL + PT
# 3. IC values (AIC, ORIC, GORIC, GORICA)
# 4. IC weights or (Bayesian) posterior model probs. 
# 5. Output from gorica function
# 6. Output from escalc (metafor package)

# In the added-evidence approach (default), the aggregated evidence from, say, 5 studies 
# is stronger than as if the data were combined (as if that was possible): it quantifies 
# the support for the central theory being true in each of the studies.
# In the equal-evidence approach (data-pooling perspective: LL summed, PT averaged), 
# aggregating evidence from, say, 5 studies with n=100 observations is the same as 
# obtaining evidence from 1 study with n=500 observations (i.e., the GORIC(A) on pooled 
# data or on fixed-effect meta-analyzed estimates) ONLY when the studies render (nearly) 
# the same estimates; otherwise, it is biased towards the failsafe hypothesis 
# (Kuiper, submitted).

# evSyn_est       <- function(object, ...) UseMethod("evSyn_est")
# evSyn_LL        <- function(object, ...) UseMethod("evSyn_LL")
# evSyn_ICvalues  <- function(object, ...) UseMethod("evSyn_ICvalues")
# evSyn_ICweights <- function(object, ...) UseMethod("evSyn_ICweights")
# evSyn_ICratios  <- function(object, ...) UseMethod("evSyn_ICratios")
# evSyn_escalc    <- function(object, ...) UseMethod("evSyn_escalc")
# -------------------------------------------------------------------------
## est (list + vec) + cov (list + mat)
## LL (list + vec) + PT (list + vec)
## IC weights (list + vec) rowSums = 1
## IC values (list + vec)

## object = est, VCOV = cov
## object = LL, PT = PT
## object = IC weights + rowsum check
## object = IC values
## object = Ratio IC weights


# Note: when type_ev = "average" (multiple analyses of one data set), the 
# messages and labels say 'analyses' instead of 'studies' (see 
# .evSyn_unit_label()); the names of the arguments are not changed.


# -------------------------------------------------------------------------
# Helper: the order of the elements in the output of the evSyn functions, 
# which is the same for all of them (elements that do not exist for a given
# type of input or type_ev are skipped):
#   settings  -> studies -> per study (values, then weights) -> 
#   cumulative (values, then weights) -> final (ratios of weights) -> extras.
# Elements not in this list (e.g., CIs added later) come at the end, in 
# their original order. Printing is not affected (it uses the names).
.evSyn_output_order <- c(
  # settings
  "type", "type_ev", "comparison", "hypotheses", "hypo_names", "Href", 
  "penalty_factor", "priorICweights", "priorICweights_study",
  # studies
  "n_studies", "order_studies", "study_names", "study_weights", 
  "study_sample_nobs", "study_nr_nuis_param",
  # per study: values, then weights
  "LL_m", "PT_m", "GORICA_m", "ICdiff_m", 
  "LL_weights_m", "GORICA_weight_m", "GwRatio_m",
  # cumulative: values, then weights
  "Cumulative_LL", "Cumulative_GORICA", "Cumulative_ICdiff",
  "Cumulative_LL_weights", "Cumulative_GORICA_weights", "Cumulative_ratioICweights",
  # final: ratios of weights
  "Final_ratio_LL_weights", "Final_ratio_GORICA_weights", "ratio_GORICA_weight_mu",
  # extras
  "goric_studies"
)
.evSyn_order_output <- function(out) {
  known <- intersect(.evSyn_output_order, names(out))
  out[c(known, setdiff(names(out), known))]
}


# -------------------------------------------------------------------------
# Helper: validate and process order_studies argument.
# Accepts a character string ("input_order", "ascending", "descending") or a
# numeric vector specifying a custom study order (must be a permutation of 1:S).
.validate_order_studies <- function(order_studies, S) {
  if (is.numeric(order_studies)) {
    if (length(order_studies) != S) {
      stop("\nrestriktor ERROR: When 'order_studies' is a numeric vector, ",
           "its length (now, ", length(order_studies), ") must equal the number of studies (i.e., ", S, ").",
           call. = FALSE)
    }
    if (!setequal(order_studies, 1:S)) {
      stop("\nrestriktor ERROR: When 'order_studies' is a numeric vector, ",
           "it must be a permutation of 1:", S, ".",
           call. = FALSE)
    }
  }
  invisible(NULL)
}

# -------------------------------------------------------------------------
# Helper: label for the units that are synthesized. With type_ev = "average", 
# multiple analyses (of the same data, so of one study) are synthesized, 
# instead of multiple studies.
.evSyn_unit_label <- function(type_ev, plural = FALSE, capital = TRUE) {
  is_avg <- identical(type_ev, "average")
  lab <- if (is_avg) {
    if (plural) "analyses" else "analysis"
  } else {
    if (plural) "studies" else "study"
  }
  if (capital) {
    lab <- paste0(toupper(substring(lab, 1, 1)), substring(lab, 2))
  }
  lab
}

# Helper: row labels for the cumulative results ("Study nr.s 1-s" or, when 
# type_ev = "average", "Analysis nr.s 1-s").
.evSyn_sequence_labels <- function(S, type_ev) {
  unit <- .evSyn_unit_label(type_ev)
  sequence <- paste0(unit, " nr.s 1-", 1:S, "   ")
  sequence[1] <- paste0(unit, " nr.  1   ")
  sequence
}

# Helper: check the penalty_factor argument (same check as in goric()).
.check_penalty_factor <- function(penalty_factor) {
  if (!is.numeric(penalty_factor) || length(penalty_factor) != 1L || 
      is.na(penalty_factor) || penalty_factor < 0) {
    stop("\nrestriktor ERROR: the penalty factor must be a single number >= 0.", call. = FALSE)
  }
  invisible(TRUE)
}

# Helper: check the study_weights argument (used by all evSyn functions).
# - NULL: equal weights (1/S each).
# - The weights must be S strictly positive, finite numbers.
# - The weights are NOT transformed: only their relative sizes matter, since
#   the weighted sums / averages in the evidence synthesis are normalized
#   (i.e., the results are the same for weights w and c*w with c > 0).
#   If the weights do not add up to 1 or to S, a message is given such that
#   the user is aware of this.
.check_study_weights <- function(study_weights, S, study_names = NULL, 
                                 tol = sqrt(.Machine$double.eps)) {
  if (is.null(study_weights)) {
    return(rep(1/S, S))
  }
  # Named study weights are linked to the studies by name (study_names), not
  # by position; see match_named_weights() (goric_utilities.R).
  if (is.numeric(study_weights) && !is.null(names(study_weights))) {
    study_weights <- if (!is.null(study_names) && length(study_names) == S) {
      match_named_weights(study_weights, study_names, name = "study_weights", what = "studies")
    } else {
      warning("restriktor WARNING: 'study_weights' has names, but no 'study_names' (one per ",
              "study) are specified; the names are ignored and the weights are linked to ",
              "the studies by position.", call. = FALSE)
      unname(study_weights)
    }
  }
  if (!is.numeric(study_weights) || length(study_weights) != S) {
    stop("\nrestriktor ERROR: The argument 'study_weights' must be a numeric vector containing S = ", S,
         " values (one for each study).", call. = FALSE)
  }
  if (any(!is.finite(study_weights))) {
    stop("\nrestriktor ERROR: The argument 'study_weights' contains missing or non-finite values.",
         call. = FALSE)
  }
  if (any(study_weights <= 0)) {
    stop("\nrestriktor ERROR: All values in 'study_weights' must be larger than 0 ",
         "(now, the following elements are not: ",
         paste(which(study_weights <= 0), collapse = ", "), "). ",
         "To exclude a study, leave it out of the input.", call. = FALSE)
  }
  sw_sum <- sum(study_weights)
  if (abs(sw_sum - 1) > tol && abs(sw_sum - S) > tol) {
    message("\nrestriktor Message: The values in 'study_weights' do not add up to 1 or to S = ", S,
            " (but to ", format(sw_sum, digits = 4), "). They are not rescaled, since only their ",
            "relative sizes are used; that is, the results are the same as when they would ",
            "add up to 1 or S.")
  }
  study_weights
}

# Note (deliberate choice): for order_studies = "ascending" / "descending", the
# overall preferred hypothesis is determined from the aggregated IC values,
# so WITHOUT the prior IC weights (priorICweights) -- the IC values do not
# depend on these; only the IC weights do. With quite unequal prior IC
# weights, the hypothesis used for ordering can therefore differ from the one
# with the highest final IC weight (as described in the help file). This
# choice is to be reconsidered at some point.
#
# Helper: when two or more hypotheses are equally preferred overall, use the
# first one (in the order of the hypotheses) to order the studies, with a message.
.evSyn_pref_for_ordering <- function(OverallPrefHypo, hnames) {
  if (length(OverallPrefHypo) > 1L) {
    message("\nrestriktor Message: The hypotheses ",
            paste(hnames[OverallPrefHypo], collapse = ", "),
            " are equally preferred overall. The studies are ordered based on the ",
            "weights of the first one (i.e., ", hnames[OverallPrefHypo[1]], ").")
    OverallPrefHypo <- OverallPrefHypo[1]
  }
  OverallPrefHypo
}

# Helper: the names of the studies (argument 'study_names'), in the (possibly 
# re-ordered) order of the studies; by default, the numbers of the studies. 
# The names must be unique (they label the rows of the output and the 
# studies in the plots) and non-missing.
.evSyn_study_names <- function(study_names, S, orderStudies) {
  if (is.null(study_names)) {
    return(as.character(orderStudies))
  }
  if (length(study_names) != S) {
    stop("\nrestriktor ERROR: The argument 'study_names' should consist of ", S, " names, \n",
         "namely one for each study. It now consists of ", length(study_names), ".",
         call. = FALSE)
  }
  if (anyNA(study_names)) {
    stop("\nrestriktor ERROR: The argument 'study_names' contains missing values.", call. = FALSE)
  }
  dup <- unique(as.character(study_names)[duplicated(as.character(study_names))])
  if (length(dup) > 0L) {
    stop("\nrestriktor ERROR: The names in 'study_names' must be unique, since they identify the ",
         "studies in the output and in the plots. The following name(s) are used more than once: ",
         paste(sQuote(dup, FALSE), collapse = ", "), ".", call. = FALSE)
  }
  study_names[orderStudies]
}

# Helper: the order of the studies (argument 'order_studies') when the 
# log-likelihood (LL) and penalty (PT) values are available (evSyn_est() and 
# evSyn_LL()): a numeric vector (the order itself), or "ascending" / 
# "descending" (based on the study-specific IC weights of the overall 
# preferred hypothesis); otherwise, the input order.
.evSyn_study_order_LL <- function(order_studies, S, LL_m, PT, IC_weight_m, type_ev, 
                                  penalty_factor, hnames) {
  orderStudies <- 1:S
  if (is.numeric(order_studies)) {
    # User-specified numeric order vector
    .validate_order_studies(order_studies, S)
    orderStudies <- as.integer(order_studies)
  } else if (order_studies %in% c("ascending", "descending")) {
    # Order needs to be changed based on the overall preferred hypothesis.
    # Determine what the overall preferred hypothesis is.
    if (type_ev == "added") { 
      # added-evidence approach
      OverallGoric <- -2 * colSums(LL_m) + penalty_factor * colSums(PT)
    } else if (type_ev == "equal") { 
      # equal-evidence approach
      OverallGoric <- -2 * colSums(LL_m) + penalty_factor * colMeans(PT)
    } else if (type_ev == "average") { 
      # average-evidence approach
      OverallGoric <- -2 * colMeans(LL_m) + penalty_factor * colMeans(PT)
    }
    OverallPrefHypo <- which(OverallGoric == min(OverallGoric))
    OverallPrefHypo <- .evSyn_pref_for_ordering(OverallPrefHypo, hnames)
    orderStudies <- order(IC_weight_m[, OverallPrefHypo], 
                          decreasing = (order_studies == "descending"))
  }
  orderStudies
}

# Helper: the cumulative IC weights (S x number of hypotheses) based on the 
# log-likelihood (LL_m) and penalty (PT) values of the (re-ordered) studies 
# (evSyn_est() and evSyn_LL()), using the study weights (study_weights_S, 
# which sum to S and follow the order of the studies) and the prior IC weights.
# - added:   (weighted) sum of the IC values;
# - equal:   (weighted) sum of the LL values and average of the PT values;
# - average: (weighted) average of the IC values.
.evSyn_cumulative_IC_weights <- function(LL_m, PT, study_weights_S, priorICweights, 
                                         penalty_factor, type_ev) {
  S <- nrow(LL_m)
  CumulativeWeights <- matrix(NA, nrow = S, ncol = ncol(LL_m))
  sumPT <- sumLL <- 0
  for (s in 1:S) {
    sumLL <- (sumLL + LL_m[s, ]*study_weights_S[s]) / (sum(study_weights_S[1:s])/s)
    sumPT <- (sumPT + PT[s, ]*study_weights_S[s]) / (sum(study_weights_S[1:s])/s)
    if (type_ev == "added") {
      CumulativeIC <- -2 * sumLL + penalty_factor * sumPT
    } else if (type_ev == "equal") {
      CumulativeIC <- -2 * sumLL + penalty_factor * sumPT/s
    } else if (type_ev == "average") {
      CumulativeIC <- -2 * sumLL/s + penalty_factor * sumPT/s
    }
    # (log-sum-exp; a zero prior weight is handled before exp(), see ic_weights_log())
    CumulativeWeights[s, ] <- ic_weights_log(CumulativeIC, priorICweights)
    sumLL <- sumLL * (sum(study_weights_S[1:s])/s)
    sumPT <- sumPT * (sum(study_weights_S[1:s])/s)
  }
  CumulativeWeights
}

# Helper: check the IC values (S x number of hypotheses; -2 x log-likelihood 
# + penalty_factor x penalty, or the IC values themselves). An IC value of 
# +Inf (i.e., a log-likelihood of -Inf) is allowed: that hypothesis then has 
# an IC weight of 0. The IC weights cannot be determined (NaN) when
# - an IC value is -Inf or NaN (e.g., a log-likelihood of +Inf, or a 
#   log-likelihood and a penalty that are both infinite);
# - every hypothesis has an IC value of +Inf in at least one study (then, 
#   all aggregated IC values are +Inf), or all in one study.
.evSyn_check_IC <- function(IC, what = "IC values") {
  bad <- is.nan(IC) | IC == -Inf
  if (any(bad)) {
    stop("\nrestriktor ERROR: The ", what, " of study ", 
         paste(which(rowSums(bad) > 0), collapse = ", "), 
         " are not valid: an IC value of -Inf (i.e., a log-likelihood value of +Inf or a penalty ",
         "value of -Inf) is not possible, and neither is a combination of an infinite ",
         "log-likelihood value and an infinite penalty value. Then, the IC weights cannot be ",
         "determined.", call. = FALSE)
  }
  if (all(colSums(IC == Inf) > 0)) {
    stop("\nrestriktor ERROR: Each hypothesis has an IC value of +Inf (i.e., a log-likelihood ",
         "value of -Inf) in at least one study. Then, the aggregated IC values are all +Inf and the ",
         "aggregated IC weights cannot be determined.", call. = FALSE)
  }
  invisible(TRUE)
}

# Helper: check the argument 'type' (a single character string, or NULL).
.evSyn_check_type_arg <- function(type) {
  if (!is.null(type) && (!is.character(type) || length(type) != 1L || is.na(type))) {
    stop("\nrestriktor ERROR: The argument 'type' should be a single character string ",
         "(i.e., \"goric\", \"goricc\", \"gorica\", or \"goricac\").", call. = FALSE)
  }
  invisible(TRUE)
}

# Helper: add confidence intervals (CIs) for the final (aggregated) results to an 
# evSyn object (evSyn(..., CI = TRUE)), via evSyn_CI() (goric_evSyn_CI.R) with 
# the parametric bootstrap, as for goric(..., CI = TRUE). 
# The state of the random number generator is restored afterwards, so that 
# calling evSyn() does not change the random numbers drawn after it (and 
# repeating the same call gives the same CIs).
.evSyn_add_CI <- function(out, CI_level = 0.95, CI_B = 1000L) {
  seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  ci <- tryCatch(
    evSyn_CI(out, level = CI_level,
             method = if (identical(out$type_ev, "average") || !is.null(out$cluster_info)) "mc" else "boot",
             B = CI_B),
    error = function(e) {
      message("\nrestriktor Message: The confidence intervals could not be computed (",
              conditionMessage(e), "); use evSyn_CI() for other options.")
      NULL
    })
  if (seed_exists) {
    assign(".Random.seed", old_seed, envir = .GlobalEnv)
  } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }
  if (!is.null(ci)) out$CI <- ci
  out
}

# Helper: dependent studies (argument 'cluster' in evSyn()).
# - dependence = "cluster" (default; two-level evidence synthesis): the studies 
#   within a cluster (e.g., studies based on overlapping samples, or from the 
#   same lab or cohort) are dependent, so their evidence is averaged (average 
#   approach: (weighted) mean of the log-likelihood and penalty values, with 
#   the study weights rescaled within each cluster); the clusters are 
#   independent, so their evidence is combined with type_ev ("added" or 
#   "equal"; the cluster weights are the sums of the study weights). This 
#   corrects the aggregated evidence itself (no double counting of overlapping 
#   information) and, via evSyn_CI(), its CIs (the studies within a cluster are 
#   then treated as fully dependent).
# - dependence = "rve": the aggregated evidence is that of the studies as such 
#   (as without 'cluster'), but its CIs (evSyn_CI()) are based on robust 
#   variance estimation (RVE; cluster-robust, cf. Hedges, Tipton, & Johnson, 
#   2010), which is robust to unknown dependence within the clusters (and 
#   includes the heterogeneity of the studies). It requires a sufficient 
#   number of clusters (about 10 or more).
# Available for input from which log-likelihood and penalty values are 
# available (estimates and covariance matrices, goric objects, or LL and PT).
.evSyn_cluster <- function(res, cluster, dependence = c("cluster", "rve"), args = list()) {
  dependence <- match.arg(dependence)
  S <- res$n_studies
  if (length(cluster) != S) {
    stop("\nrestriktor ERROR: The argument 'cluster' should contain ", S, " values (one for each study, ",
         "in the input order of the studies).", call. = FALSE)
  }
  if (anyNA(cluster)) stop("\nrestriktor ERROR: The argument 'cluster' contains missing values.", call. = FALSE)
  if (identical(res$type_ev, "average")) {
    stop("\nrestriktor ERROR: The argument 'cluster' is not available for type_ev = 'average', since the ",
         "analyses are then all based on the same data (and thus all dependent) anyway.", call. = FALSE)
  }
  if (is.null(res$LL_m) || is.null(res$PT_m)) {
    stop("\nrestriktor ERROR: The argument 'cluster' is (for now) only available when the input of evSyn() ",
         "consists of estimates and their covariance matrices, of goric objects, or of log-likelihood ",
         "and penalty values.", call. = FALSE)
  }
  ord <- res$order_studies
  if (is.null(ord) || length(ord) != S) ord <- seq_len(S)
  pos <- match(seq_len(S), ord)                 # row of input study i in the (re-)ordered matrices
  LL_in <- as.matrix(res$LL_m)[pos, , drop = FALSE]
  PT_in <- as.matrix(res$PT_m)[pos, , drop = FALSE]
  hnames <- colnames(res$LL_m)
  sw <- res$study_weights
  if (is.null(sw)) sw <- rep(1 / S, S)
  st_names <- res$study_names
  st_names_in <- if (!is.null(st_names) && length(st_names) == S) st_names[pos] else as.character(seq_len(S))
  cl <- as.character(cluster)
  levs <- unique(cl)
  C <- length(levs)
  info <- list(cluster = cl, levels = levs, n_clusters = C, dependence = dependence,
               n_studies = S, study_names = st_names_in, study_weights = sw,
               study_LL = LL_in, study_PT = PT_in)
  if (C == S) {
    message("\nrestriktor Message: Each study forms its own cluster; the studies are thus treated as independent.")
  }
  if (dependence == "rve") {
    if (C < 2L) {
      stop("\nrestriktor ERROR: Robust variance estimation (dependence = 'rve') requires at least two ",
           "clusters; now, all studies are in one cluster. Use dependence = 'cluster' (two-level ",
           "evidence synthesis) instead, or type_ev = 'average' without 'cluster' when all studies ",
           "are based on the same data.", call. = FALSE)
    }
    if (C < 10) {
      message("\nrestriktor Message: Robust variance estimation (dependence = 'rve') is based on only ", C,
              " clusters; with fewer than about 10 clusters, its CIs can be (much) too narrow. ",
              "Consider dependence = 'cluster' (two-level evidence synthesis).")
    }
    res$cluster_info <- info
    class(res) <- c(setdiff(class(res), "evSyn"), "evSyn_cluster", "evSyn")
    return(res)
  }
  # two-level evidence synthesis: average within clusters, type_ev over clusters
  LL_c <- PT_c <- matrix(NA_real_, C, length(hnames), dimnames = list(levs, hnames))
  w_c <- numeric(C)
  for (j in seq_len(C)) {
    idx <- which(cl == levs[j])
    ww <- sw[idx] / sum(sw[idx])
    LL_c[j, ] <- colSums(LL_in[idx, , drop = FALSE] * ww)
    PT_c[j, ] <- colSums(PT_in[idx, , drop = FALSE] * ww)
    w_c[j] <- sum(sw[idx])
  }
  ord_arg <- args$order_studies
  if (is.numeric(ord_arg)) {
    # A numeric order regards the studies, while the units of a two-level 
    # evidence synthesis are the clusters: it cannot be used for the clusters.
    if (!identical(as.integer(ord_arg), seq_len(S))) {
      message("\nrestriktor Message: The numeric 'order_studies' regards the ", S, " studies, while ",
              "the results of a two-level evidence synthesis (dependence = 'cluster') are those of the ", 
              C, " clusters. Hence, it is not used: the clusters are shown in their input order (use ",
              "order_studies = \"ascending\" or \"descending\" to order the clusters).")
    }
    ord_arg <- "input_order"
  }
  if (is.null(ord_arg)) ord_arg <- "input_order"
  res_c <- suppressMessages(evSyn_LL(
    object = lapply(seq_len(C), function(j) LL_c[j, ]),
    PT = lapply(seq_len(C), function(j) PT_c[j, ]),
    type_ev = res$type_ev, hypo_names = hnames,
    priorICweights = res$priorICweights, type = res$type,
    priorICweights_study = isTRUE(res$priorICweights_study),
    order_studies = ord_arg, study_names = levs,
    study_weights = if (length(unique(round(w_c / sum(w_c), 12))) > 1) w_c else NULL,
    penalty_factor = if (is.null(res$penalty_factor)) 2 else res$penalty_factor))
  # keep the information of the study level
  keep <- c("goric_studies", "study_sample_nobs", "hypotheses", "comparison", "show_variability",
            "priorICweights_study")
  for (nm in keep) if (!is.null(res[[nm]])) res_c[[nm]] <- res[[nm]]
  res_c$type <- res$type
  res_c$cluster_info <- info
  class(res_c) <- c(setdiff(class(res), c("evSyn")), "evSyn_cluster", "evSyn")
  res_c
}


# -------------------------------------------------------------------------
# Helper: re-order the hypotheses in a goric object, such that its results are
# in the order 'model_names' (the names in object$result$model). Used when
# goric objects with the same hypotheses in a different order are synthesized
# (evSyn_gorica()): everything that is stored per hypothesis is re-ordered
# consistently, such that the functions that use the stored goric objects
# (e.g., evSyn_CI() and evSyn_forest()) use the same order.
.goric_reorder_models <- function(object, model_names) {
  models <- as.character(object$result$model)
  idx <- match(model_names, models)
  if (anyNA(idx) || length(idx) != length(models)) {
    stop("\nrestriktor ERROR: The hypotheses cannot be re-ordered: the names do not match.",
         call. = FALSE)
  }
  if (identical(idx, seq_along(models))) return(object)
  
  object$result <- object$result[idx, , drop = FALSE]
  rownames(object$result) <- NULL
  M <- length(models)
  for (nm in c("ratio.gw", "ratio.pw", "ratio.lw", "ratio.gw.lower", "ratio.gw.upper")) {
    m <- object[[nm]]
    if (is.matrix(m) && all(dim(m) == M)) object[[nm]] <- as_goric_ratio(unclass(m)[idx, idx, drop = FALSE])
  }
  for (nm in c("IC.CI", "weights.CI")) {
    m <- object[[nm]]
    if (is.matrix(m) && nrow(m) == M) object[[nm]] <- m[idx, , drop = FALSE]
  }
  if (length(object$priorICweights) == M) object$priorICweights <- object$priorICweights[idx]
  if (!is.null(object$best_hypo)) object$best_hypo <- match(object$best_hypo, idx)
  b_restr <- object$ormle$b.restr
  if (!is.null(b_restr) && NROW(b_restr) == M) object$ormle$b.restr <- b_restr[idx, , drop = FALSE]
  
  # stored per specified hypothesis (so, without the failsafe hypothesis)
  hyp_names <- object$objectNames
  if (!is.null(hyp_names)) {
    idx_h <- match(model_names[model_names %in% hyp_names], hyp_names)
    if (length(idx_h) == length(hyp_names) && !anyNA(idx_h)) {
      for (nm in c("objectList", "constraints", "rhs", "neq", "hypotheses_usr")) {
        if (length(object[[nm]]) == length(hyp_names)) object[[nm]] <- object[[nm]][idx_h]
      }
      object$objectNames <- hyp_names[idx_h]
      # the hypotheses as specified (Heq, if any, is not part of these)
      h_usr <- object$rerun_args$hypotheses
      hyp_usr_names <- setdiff(hyp_names[idx_h], if (isTRUE(object$Heq)) "Heq")
      if (!is.null(names(h_usr)) && setequal(names(h_usr), hyp_usr_names)) {
        object$rerun_args$hypotheses <- h_usr[hyp_usr_names]
      }
    }
  }
  object
}

# -------------------------------------------------------------------------
# Helper: check the input (list with one numeric vector per study; e.g., IC 
# values, IC weights, or log-likelihood values) and line up the hypotheses 
# of the studies by name.
# - Missing values (NA/NaN) give an error that mentions the study (infinite 
#   values are allowed).
# - All studies must have the same number of hypotheses (otherwise the 
#   values would be recycled).
# - If the vectors of all studies are named, the names determine which 
#   values belong together (not the positions): every study must then have 
#   the same set of names, and the vectors are re-ordered to the order of 
#   the first study. (The names of the hypotheses in the output are still 
#   those of 'hypo_names', or the default ones: H1, H2, ...)
# - 'second' (optional; e.g., PT belonging to the log-likelihood values in 
#   'object') is checked and lined up with 'object': the values of a study 
#   in 'object' and in 'second' must stay together. Hence,
#   - both named: 'second' is lined up with 'object' by name (the names must 
#     be the same);
#   - only one of the two named: the re-ordering (permutation) of the named 
#     one is applied to the other one as well, per study; that is, the values 
#     of the unnamed one are taken to be in the same order as those of the 
#     named one, per study (with a message when the order is changed);
#   - the other one named in some of the studies only (or with duplicated / 
#     empty names): the order cannot be determined unambiguously, so an 
#     error is given (when a re-ordering is needed).
.evSyn_prepare_input <- function(object, hypo_names = NULL, second = NULL, 
                                 second_name = "PT") {
  check_list <- function(x, name) {
    if (!is.list(x) || length(x) == 0L || !all(vapply(x, is.numeric, logical(1)))) {
      stop("\nrestriktor ERROR: The argument '", name, "' must be a list of numeric vectors ",
           "(one for each study).", call. = FALSE)
    }
    has_na <- vapply(x, anyNA, logical(1))
    if (any(has_na)) {
      stop("\nrestriktor ERROR: The argument '", name, "' contains NA or NaN values (study ",
           paste(which(has_na), collapse = ", "), "). Please remove or replace these ",
           "values (infinite values are allowed).", call. = FALSE)
    }
    len <- lengths(x)
    if (any(len == 0L)) {
      stop("\nrestriktor ERROR: The argument '", name, "' contains an empty vector (study ",
           paste(which(len == 0L), collapse = ", "), ").", call. = FALSE)
    }
    if (length(unique(len)) > 1L) {
      stop("\nrestriktor ERROR: The number of hypotheses must be identical across studies. ",
           "The elements of '", name, "' have lengths (", paste(len, collapse = ", "), ").",
           call. = FALSE)
    }
    invisible(TRUE)
  }
  all_named <- function(x) {
    all(vapply(x, function(v) !is.null(names(v)) && all(nzchar(names(v))) && 
                 !anyNA(names(v)) && !anyDuplicated(names(v)), logical(1)))
  }
  any_named <- function(x) {
    any(vapply(x, function(v) !is.null(names(v)) && any(nzchar(names(v)), na.rm = TRUE), logical(1)))
  }
  # per study: the positions of 'ref_names' in the names of x[[s]]
  perm_of <- function(x, ref_names, name) {
    lapply(seq_along(x), function(s) {
      if (!setequal(names(x[[s]]), ref_names)) {
        stop("\nrestriktor ERROR: The names in '", name, "' differ between the studies: study ", s, 
             " has (", paste(names(x[[s]]), collapse = ", "), "), while (", 
             paste(ref_names, collapse = ", "), ") is expected. Use the same names in every ",
             "study, or use no names (then, the values are combined per position).", 
             call. = FALSE)
      }
      match(ref_names, names(x[[s]]))
    })
  }
  apply_perm <- function(x, perm) {
    for (s in seq_along(x)) x[[s]] <- x[[s]][perm[[s]]]
    x
  }
  # apply the permutation of the named argument to the other (not fully 
  # named) one: per position, if that can be done unambiguously
  apply_perm_other <- function(x, perm, name, name_named) {
    changed <- which(!vapply(perm, function(p) identical(p, seq_along(p)), logical(1)))
    if (length(changed) == 0L) return(x)
    if (any_named(x)) {
      stop("\nrestriktor ERROR: The values in '", name_named, "' are named and are in a different ",
           "order in study ", paste(changed, collapse = ", "), ", while the values in '", name, 
           "' are named in some of the studies only (or have empty or duplicated names). Hence, ",
           "it cannot be determined which values of '", name, "' belong to which hypothesis. ",
           "Use the same names in '", name, "' as in '", name_named, "' (in every study), or use ",
           "no names in both (then, the values are combined per position).", call. = FALSE)
    }
    message("\nrestriktor Message: The values in '", name_named, "' are named and are lined up by ",
            "name (the order of the first study is used), while those in '", name, "' are not ",
            "named. The values in '", name, "' are taken to be in the same order as those in '", 
            name_named, "' per study, so they are re-ordered in the same way (study ", 
            paste(changed, collapse = ", "), "). To avoid any ambiguity, use the same names in '", 
            name, "'.")
    apply_perm(x, perm)
  }
  
  check_list(object, "object")
  has_second <- !is.null(second) && length(second) > 0L
  if (has_second) {
    check_list(second, second_name)
    if (length(second) != length(object)) {
      stop("\nrestriktor ERROR: The arguments 'object' and '", second_name, "' must contain the ",
           "same number of studies (now, ", length(object), " and ", length(second), ").", 
           call. = FALSE)
    }
    if (any(lengths(second) != lengths(object))) {
      stop("\nrestriktor ERROR: The arguments 'object' and '", second_name, "' must contain the ",
           "same number of hypotheses in every study.", call. = FALSE)
    }
  }
  if (all_named(object)) {
    ref_names <- names(object[[1]])
    perm <- perm_of(object, ref_names, "object")
    object <- apply_perm(object, perm)
    if (has_second) {
      second <- if (all_named(second)) {
        # both named: lined up by name
        apply_perm(second, perm_of(second, ref_names, second_name))
      } else {
        apply_perm_other(second, perm, second_name, "object")
      }
    }
  } else if (has_second && all_named(second)) {
    # only 'second' is named: line it up by name (order of the first study), 
    # and re-order 'object' in the same way
    perm <- perm_of(second, names(second[[1]]), second_name)
    second <- apply_perm(second, perm)
    object <- apply_perm_other(object, perm, "object", second_name)
  }
  list(object = object, second = second, hypo_names = hypo_names)
}

# -------------------------------------------------------------------------
# Helper: determine the type of input when 'input_type' is not specified and
# the input is a list of numeric vectors without VCOV or PT.
# - IC weights: the values of each study sum to 1.
# - Ratios of IC weights: each study contains a value of exactly 1 (the
#   reference hypothesis, which may differ per study; the ratios are then
#   rescaled to a common one in evSyn_ICratios()) and no negative values.
# - IC values: otherwise.
# The type cannot always be determined with certainty: IC values (or
# differences in IC values) can contain a 1 as well, and rounded IC weights
# do not sum to exactly 1. In those cases, a message states how the input is
# treated and how to specify another type, such that a wrong guess does not
# go unnoticed.
.evSyn_detect_input_type <- function(object) {
  tol_sum <- 1e-3
  sums <- vapply(object, sum, numeric(1))
  if (all(abs(sums - 1) <= sqrt(.Machine$double.eps))) {
    return(list(type = "icweights", msg = NULL))
  }
  has_one <- vapply(object, function(x) any(x == 1), logical(1))
  if (all(has_one)) {
    if (any(vapply(object, function(x) any(x < 0), logical(1)))) {
      return(list(type = "icvalues",
                  msg = paste0("The input is treated as IC values (input_type = \"icvalues\"): each study ",
                               "contains a value of exactly 1, as ratios of IC weights do, but there are ",
                               "negative values as well.")))
    }
    return(list(type = "icratios",
                msg = paste0("The input is treated as ratios of IC weights (input_type = \"icratios\"), ",
                             "since each study contains a value of exactly 1 (the reference hypothesis). ",
                             "If the input consists of IC values (which can equal 1 as well) or of ",
                             "differences in IC values, specify input_type = \"icvalues\".")))
  }
  in01 <- all(vapply(object, function(x) all(x >= 0 & x <= 1), logical(1)))
  if (in01 && all(abs(sums - 1) <= tol_sum)) {
    return(list(type = "icvalues",
                msg = paste0("The input is treated as IC values (input_type = \"icvalues\"). Note that the ",
                             "values of each study lie between 0 and 1 and sum to approximately (but not ",
                             "exactly) 1, as rounded IC weights do. If the input consists of IC weights, ",
                             "rescale the values of each study such that they sum to 1 (or specify ",
                             "input_type = \"icweights\" after doing so).")))
  }
  list(type = "icvalues", msg = NULL)
}

# Helper: the argument 'priorWeights' was renamed to 'priorICweights'. The old
# name is still accepted (with a warning), instead of being ignored silently.
.evSyn_priorWeights_compat <- function(args) {
  if (!"priorWeights" %in% names(args)) return(args)
  if (!is.null(args$priorICweights)) {
    stop("\nrestriktor ERROR: both 'priorICweights' and the former argument name 'priorWeights' ",
         "are specified; please use 'priorICweights' only.", call. = FALSE)
  }
  warning("restriktor WARNING: the argument 'priorWeights' has been renamed to 'priorICweights'; ",
          "the specified values are used as 'priorICweights'. Please use the new name.",
          call. = FALSE)
  args$priorICweights <- args$priorWeights
  args$priorWeights <- NULL
  args
}

# Helper: the evSyn_xxx() functions that do not pass '...' on to goric() 
# (evSyn_LL(), evSyn_ICvalues(), evSyn_ICweights(), evSyn_ICratios(); and 
# evSyn_gorica() via evSyn_LL()) should not ignore arguments in '...' silently: 
# e.g., a misspelled argument name (study_weigths) would otherwise lead to 
# another analysis than intended, without any notice. (For estimates as input, 
# goric() gives an error for unknown arguments.)
# 'allowed': arguments that evSyn() passes on and handles itself (CI = TRUE 
# gives a message in evSyn() for these types of input).
.evSyn_check_dots <- function(dots, allowed = c("CI", "CI_level", "CI_B")) {
  if (length(dots) == 0L) return(invisible(TRUE))
  nms <- names(dots)
  if (is.null(nms)) nms <- rep("", length(dots))
  if (any(!nzchar(nms))) {
    stop("\nrestriktor ERROR: ", sum(!nzchar(nms)), " unnamed argument(s) cannot be matched; ",
         "please specify the arguments (other than 'object') by name.", call. = FALSE)
  }
  unknown <- setdiff(nms, allowed)
  if (length(unknown) > 0L) {
    stop("\nrestriktor ERROR: Unknown argument(s) for this type of input: ", 
         paste(unknown, collapse = ", "), ". Please check the spelling; note that not all ",
         "arguments are available for each type of input (see ?evSyn).", call. = FALSE)
  }
  invisible(TRUE)
}

# Helper: check and match the argument 'order_studies': "input_order",
# "ascending", "descending", or a numeric vector (a permutation of 1:S; see
# .validate_order_studies()).
.evSyn_match_order_studies <- function(order_studies) {
  if (is.numeric(order_studies)) return(order_studies)
  choices <- c("input_order", "ascending", "descending")
  # the default (all choices; e.g., when passed on from another evSyn function)
  if (identical(order_studies, choices)) return(choices[1])
  ok <- is.character(order_studies) && length(order_studies) == 1L && !is.na(order_studies) &&
    !is.na(pmatch(order_studies, choices))
  if (!ok) {
    stop("\nrestriktor ERROR: The argument 'order_studies' should be \"input_order\", \"ascending\", ",
         "\"descending\", or a numeric vector with the order of the studies (a permutation of ",
         "1 to the number of studies).", call. = FALSE)
  }
  choices[pmatch(order_studies, choices)]
}

# Helper: 'type_ev' when the input consists of IC values, IC weights, or
# ratios of IC weights: the equal-evidence approach is not possible then; the
# added-evidence approach is used instead (with a message).
.evSyn_type_ev_IC <- function(type_ev, what) {
  choices <- c("added", "equal", "average")
  # the default (the possible choices; then, the first one is used)
  if (is.character(type_ev) && length(type_ev) > 1L && all(type_ev %in% choices)) type_ev <- type_ev[1]
  ok <- is.character(type_ev) && length(type_ev) == 1L && !is.na(type_ev) &&
    !is.na(pmatch(type_ev, choices))
  if (!ok) {
    stop("\nrestriktor ERROR: The argument 'type_ev' should be \"added\" or \"average\" when the ",
         "input consists of ", what, ".", call. = FALSE)
  }
  type_ev <- choices[pmatch(type_ev, choices)]
  if (type_ev == "equal") {
    message("\nrestriktor Message: When the input consists of ", what, 
            ", the equal-evidence approach is not possible. The added-evidence approach is used instead.")
    type_ev <- "added"
  }
  type_ev
}

# -------------------------------------------------------------------------
evSyn <- function(object, input_type = NULL, ...) {
  
  if (missing(object)) {
    stop("\nrestriktor ERROR: The argument 'object' is missing; see ?evSyn for the possible types ",
         "of input.", call. = FALSE)
  }
  if (is.null(object) || (is.list(object) && !is.data.frame(object) && length(object) == 0L)) {
    stop("\nrestriktor ERROR: The argument 'object' is empty; it should contain the input of ",
         "at least one study (see ?evSyn for the possible types of input).", call. = FALSE)
  }
  if (!is.null(input_type) && 
      (!is.character(input_type) || length(input_type) != 1L || is.na(input_type))) {
    stop("\nrestriktor ERROR: The argument 'input_type' should be a single character string: ",
         "\"est_vcov\", \"ll_pt\", \"icvalues\", \"icweights\", \"icratios\", \"gorica\", or \"escalc\".",
         call. = FALSE)
  }
  
  args <- list(...)
  .evSyn_check_type_arg(args[["type"]])
  # the type is not case sensitive (as in goric())
  if (!is.null(args[["type"]])) args[["type"]] <- tolower(args[["type"]])
  # the former name of the argument 'priorICweights'
  args <- .evSyn_priorWeights_compat(args)
  
  # variability: whether the measures of variability over the studies (and the 
  # corresponding conclusion) are shown in the print and summary output 
  # (default FALSE; see also evSyn_variability()). It is not passed on to the 
  # evSyn_xxx() functions, but stored in the resulting object.
  variability <- isTRUE(args$variability)
  args$variability <- NULL
  
  # cluster / dependence: dependent studies (see .evSyn_cluster()); not passed 
  # on to the evSyn_xxx() functions.
  cluster <- args[["cluster"]] #args$cluster
  args$cluster <- NULL
  dependence <- if (is.null(args$dependence)) "cluster" else args$dependence
  args$dependence <- NULL
  if (!is.null(cluster)) dependence <- match.arg(dependence, c("cluster", "rve"))
  
  # MI: whether the analyses are analyses of multiple imputed data sets (only 
  # with type_ev = "average"; then, the CIs are based on Rubin's rules, see 
  # evSyn_CI()). Not passed on to the evSyn_xxx() functions, but stored.
  MI <- isTRUE(args$MI)
  args$MI <- NULL
  # type_ev can be abbreviated (as without MI = TRUE)
  if (MI && is.character(args$type_ev) && length(args$type_ev) == 1L && 
      identical(pmatch(args$type_ev, c("added", "equal", "average")), 3L)) {
    args$type_ev <- "average"
  }
  if (MI && !identical(args$type_ev, "average")) {
    stop("\nrestriktor ERROR: MI = TRUE (multiple imputation) requires type_ev = 'average', with one ",
         "analysis per imputed data set.", call. = FALSE)
  }
  
  VCOV <- args$VCOV
  PT   <- args$PT
  
  type_ev <- args$type_ev
  
  call_sub <- function(fun, args, object) {
    CI_req <- isTRUE(args$CI)
    CI_delayed <- (!is.null(cluster) || MI) && CI_req   # computed below
    CI_attempted <- FALSE
    if (CI_delayed) args$CI <- FALSE
    res <- do.call(fun, c(list(object), args))
    res$show_variability <- variability
    if (MI) {
      res$MI <- TRUE
      if (CI_req && !is.null(res$goric_studies)) {
        CI_attempted <- TRUE
        res <- .evSyn_add_CI(res, CI_level = if (is.null(args$CI_level)) 0.95 else args$CI_level,
                             CI_B = if (is.null(args$CI_B)) 1000L else args$CI_B)
      }
    }
    if (!is.null(cluster)) {
      res <- .evSyn_cluster(res, cluster, dependence, args)
      res$show_variability <- variability
      if (CI_req && (!is.null(res$goric_studies) || dependence == "rve")) {
        CI_attempted <- TRUE
        res <- .evSyn_add_CI(res, CI_level = if (is.null(args$CI_level)) 0.95 else args$CI_level,
                             CI_B = if (is.null(args$CI_B)) 1000L else args$CI_B)
      }
    }
    # Confidence intervals (CI = TRUE) are only available for input consisting 
    # of (standardized) estimates and their covariance matrices (also when 
    # they are computed here: with 'cluster' or MI = TRUE).
    if ((isTRUE(args$CI) && !inherits(res, c("evSyn_est", "evSyn_gorica"))) ||
        (CI_delayed && !CI_attempted)) {
      message("\nrestriktor Message: Confidence intervals (CI = TRUE) are only available when the input ",
              "consists of (standardized) estimates and their covariance matrices (input type 'est_vcov' ",
              "or 'escalc') or of goric objects (input type 'gorica'); for this type of input, there is no ",
              "information about the sampling variability.",
              if (!is.null(cluster) && dependence == "cluster") {
                paste0(" (With clusters of dependent studies, CIs based on robust variance estimation ",
                       "are available for log-likelihood and penalty values as input: dependence = 'rve'.)")
              } else "")
    }
    res
  }
  
  isGoric <- if (is.list(object)) {
    vapply(object, function(x) inherits(x, "con_goric"), logical(1))
  } else {
    FALSE
  }
  
  # Handle input_type explicitly if provided
  if (!is.null(input_type)) {
    it <- tolower(input_type)
    if (it == "est_vcov") {
      return(call_sub(evSyn_est, args, object))
    } else if (it == "ll_pt") {
      return(call_sub(evSyn_LL, args, object))
    } else if (it == "icweights") {
      return(call_sub(evSyn_ICweights, args, object))
    } else if (it == "icratios") {
      return(call_sub(evSyn_ICratios, args, object))
    } else if (it == "icvalues") {
      return(call_sub(evSyn_ICvalues, args, object))
    } else if (it %in% c("goric", "gorica", "goricc", "goricac")) {
      return(call_sub(evSyn_gorica, args, object))
    } else if (it == "escalc") {
      return(call_sub(evSyn_escalc, args, object))
    } else {
      stop("\nrestriktor ERROR: Unknown input_type ", sQuote(input_type, FALSE), ". It should be ",
           "\"est_vcov\", \"ll_pt\", \"icvalues\", \"icweights\", \"icratios\", \"gorica\", or \"escalc\".",
           call. = FALSE)
    }
  }
  
  if (all(isGoric)) {
    return(call_sub(evSyn_gorica, args, object))
  }
  
  if (any(inherits(object, c("escalc", "data.frame")))) {
    return(call_sub(evSyn_escalc, args, object))
  } 
  
  if (!is.list(object) || !all(vapply(object, is.numeric, logical(1)))) {
    stop("\nrestriktor ERROR: object must be a list of numeric vectors.", call. = FALSE)
  }
  
  checkListContent <- function(lst, fun, msg) {
    if (!is.null(lst) && (!is.list(lst) || !any(vapply(lst, fun, logical(1))))) {
      stop("restriktor ERROR: ", msg, call. = FALSE)
    }
  }
  
  checkListContent(lst = PT, fun = is.numeric, msg = "PT must be a list of numeric vectors.")
  
  # Missing values would otherwise give an unclear error when the type of
  # input is determined below.
  has_na <- vapply(object, function(x) is.numeric(x) && anyNA(x), logical(1))
  if (any(has_na)) {
    stop("\nrestriktor ERROR: The argument 'object' contains NA or NaN values (study ",
         paste(which(has_na), collapse = ", "), "). Please remove or replace these ",
         "values (infinite values are allowed).", call. = FALSE)
  }
  
  if (!is.null(VCOV) && !is.null(PT)) {
    stop("\nrestriktor ERROR: both VCOV and PT are found, which confuses me.", call. = FALSE)
  }
  
  if (!is.null(VCOV)) {
    return(call_sub(evSyn_est, args, object))
    
  } else if (!is.null(PT)) {
    return(call_sub(evSyn_LL, args, object))
  }
  
  # Determine the type of input: IC weights (the values of each study sum to
  # 1), ratios of IC weights (each study contains a value of 1; the reference
  # hypothesis), or IC values. IC values can contain a 1 as well; therefore,
  # a message is given when the type rests on such an assumption (see
  # .evSyn_detect_input_type()).
  detected <- .evSyn_detect_input_type(object)
  if (!is.null(detected$msg)) {
    message("\nrestriktor Message: ", detected$msg)
  }
  obj_isICweights <- detected$type == "icweights"
  obj_isICratios  <- detected$type == "icratios"
  
  if (obj_isICweights) {
    if (!is.null(type_ev) && identical(type_ev, "equal")) {
      message("\nrestriktor Message: When the input consists of weights, the equal-evidence approach is not possible. The added-evidence approach is used instead.")
      args$type_ev <- "added"
    }
    return(call_sub(evSyn_ICweights, args, object))
    
  } else if (obj_isICratios) {
    if (!is.null(type_ev) && identical(type_ev, "equal")) {
      message("\nrestriktor Message: When the input consists of ratios of weights, the equal-evidence approach is not possible. The added-evidence approach is used instead.")
      args$type_ev <- "added"   
    }
    return(call_sub(evSyn_ICratios, args, object))
    
  } else { # ICvalues
    if (!is.null(type_ev) && identical(type_ev, "equal")) {
      message("\nrestriktor Message: When the input consists of IC values, the equal-evidence approach is not possible. The added-evidence approach is used instead.")
      args$type_ev <- "added"  
    }
    return(call_sub(evSyn_ICvalues, args, object))
  }
}


# -------------------------------------------------------------------------
# GORIC(A) evidence synthesis based on the (standardized) parameter estimates and 
# the covariance matrix
# Prior IC weights in the study-specific results (argument priorICweights_study)
# - FALSE (default): the prior IC weights (priorICweights) are used once, in the 
#   cumulative and final (aggregated) IC weights (and their ratios); not in the 
#   study-specific IC weights (and ratios of IC weights), and thus not in the 
#   measures of variability and the plots based on these. The study-specific 
#   results then reflect the data of each study only.
# - TRUE: the prior IC weights are also used in the study-specific IC weights 
#   (and ratios of IC weights), and thus in the measures of variability and the
#   plots based on these, such that the study-specific results are on the same 
#   footing as the final ones. The cumulative and final IC weights still use the
#   prior IC weights only ONCE (not once per study): these are not computed from
#   the study-specific IC weights, but from the (weighted) sums of the IC values.
# Check of the argument (a single TRUE or FALSE):
.evSyn_check_priorICweights_study <- function(priorICweights_study) {
  if (!is.logical(priorICweights_study) || length(priorICweights_study) != 1L || 
      is.na(priorICweights_study)) {
    stop("\nrestriktor ERROR: The argument 'priorICweights_study' should be TRUE or FALSE.", 
         call. = FALSE)
  }
  priorICweights_study
}

# Helper: is an element of 'hypotheses' a set of hypotheses (for one study)?
# A hypothesis in matrix form, list(constraints = , rhs = , neq = ), is a list 
# as well, but it is one hypothesis (as in goric()), not a set of hypotheses.
.evSyn_is_hypo_set <- function(h) {
  is.list(h) && !any(tolower(names(h)) %in% c("constraints", "rhs", "neq"))
}

evSyn_est <- function(object, ..., VCOV = list(), hypotheses = list(),
                      type_ev = c("added", "equal", "average"), 
                      comparison = c("unconstrained", "complement", "none"),
                      hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
                      type = c("gorica", "goricac"),
                      order_studies = c("input_order", "ascending", "descending"),
                      study_names = c(),
                      study_sample_nobs = NULL,
                      study_nr_nuis_param = NULL,
                      study_weights = NULL,
                      penalty_factor = 2,
                      CI = FALSE, CI_level = 0.95, CI_B = 1000L) {
  
  # Note: missing() must be applied to the argument itself (not to a copy of it)
  comparison_missing <- missing(comparison)
  .check_penalty_factor(penalty_factor)
  if (comparison_missing) {
    if (length(hypotheses) == 1 && !.evSyn_is_hypo_set(hypotheses[[1]])) {
      comparison <- "complement"
    } else {
      comparison <- "unconstrained"
      # Note: in the case of a list in a list,
      # and only one hypothesis in the sub-lists, then:
      # comparison <- "complement"
      # which is done below.
    }
  }
  
  comparison <- match.arg(comparison)
  #type <- match.arg(type) 
  # I want to all for c("goric", "goricc", "gorica", "goricac"), which
  # may be overwritten next, so these should not be shown as the options
  
  if (missing(type) || is.null(type)) { 
    type <- "gorica" 
  } else {
    .evSyn_check_type_arg(type)
    type <- tolower(type)
    if (!type %in% c("goric", "goricc", "gorica", "goricac")) {
      message(paste0("\nrestriktor Message: The value for the argument type (i.e., '", type, "') is not valid. \n", 
                     "Since the input is a list of estimates, the GORICA will be used."))
      type <- "gorica"
    }
  }
  #
  if (type == "goric") {
    message("\nrestriktor Message: Since the input is a list of estimates, the GORICA will be used, not the GORIC.")
    type = "gorica"
  } else if (type == "goricc") {
    message("\nrestriktor Message: Since the input is a list of estimates, the GORICAC will be used, not the GORICC.")
    type = "goricac"
  } 
  #
  #if (missing(study_sample_nobs)) { study_sample_nobs <- NULL } 
  if (type == "goricac" && is.null(study_sample_nobs)) {
    stop("\nrestriktor ERROR: To compute the GORICAC, the argument 'study_sample_nobs' is required. ",
         "Please provide a numeric vector with the sample sizes of all primary studies.",
         call. = FALSE)
  }
  # (not case sensitive; a missing type gives the default choices)
  if (is.character(type)) type <- tolower(type)
  type <- match.arg(type)
  
  if (missing(type_ev)) 
    type_ev <- "added"
  type_ev <- match.arg(type_ev)
  
  if (missing(order_studies)) 
    order_studies <- "input_order"
  if (!is.numeric(order_studies)) {
    order_studies <- .evSyn_match_order_studies(order_studies)
  }
  
  # check if object, VCOV, and hypotheses are non-empty lists
  if (!is.list(object) || is.data.frame(object) || length(object) == 0L) {
    stop("\nrestriktor ERROR: The argument 'object' must be a list with the (standardized) parameter ",
         "estimates of interest (one vector for each study).", call. = FALSE)
  }
  if (missing(VCOV) || !is.list(VCOV) || length(VCOV) == 0L) {
    stop("\nrestriktor ERROR: The argument 'VCOV' must be a list of covariance matrices corresponding to the (standardized) parameter estimates of interest (one matrix for each study).",
         call. = FALSE)
  }
  if (missing(hypotheses) || length(hypotheses) == 0L) {
    stop("\nrestriktor ERROR: The argument 'hypotheses' is missing or empty; it must be a list with ",
         "the hypotheses of interest (or a list with such a list for each study).", call. = FALSE)
  }
  
  # number of primary studies
  S <- length(object)
  V <- length(VCOV)
  
  if (S != V) {
    stop("\nrestriktor ERROR: The number of elements in the 'object' list (i.e., the number of (standardized) estimates) must match the number of elements in the 'VCOV' list.",
         call. = FALSE)
  }
  
  if (type == "goricac" && length(study_sample_nobs) == 1) {
    study_sample_nobs <- rep(study_sample_nobs, S)
    message("\nrestriktor Message: The argument 'study_sample_nobs' contains a single value; all primary studies are assumed to have the same sample size.")
  } else if (type == "goricac" && length(study_sample_nobs) != S) {
    stop("\nrestriktor ERROR: The argument 'study_sample_nobs' must be a numeric vector containing S = ", S, " values (one for each study). \n",
         "Alternatively, 'study_sample_nobs' can be a scalar if all studies have the same sample size.",
         call. = FALSE)
  }
  
  # number of nuisance parameters per study (needed for the GORICAC)
  if (type == "goricac") {
    if (is.null(study_nr_nuis_param)) {
      stop("\nrestriktor ERROR: To compute the GORICAC, the argument 'study_nr_nuis_param' is required: ",
           "the number of nuisance parameters per primary study, that is, the number of parameters in ",
           "the study's model that are not in its estimate vector (e.g., the residual variance). ",
           "It can be a scalar if it is the same for all studies.",
           call. = FALSE)
    }
    if (length(study_nr_nuis_param) == 1L) {
      study_nr_nuis_param <- rep(study_nr_nuis_param, S)
    } else if (length(study_nr_nuis_param) != S) {
      stop("\nrestriktor ERROR: The argument 'study_nr_nuis_param' must be a scalar or a numeric vector containing S = ",
           S, " values (one for each study).", call. = FALSE)
    }
  }
  
  study_weights <- .check_study_weights(study_weights, S, study_names)
  # Study weights rescaled to sum to S (used in the weighted sums below); 
  # the input study_weights themselves are not transformed.
  study_weights_S <- S * study_weights / sum(study_weights)
  
  # Ensure hypotheses are nested
  # (a hypothesis in matrix form is a list as well, but not a set of hypotheses)
  if (!all(vapply(hypotheses, .evSyn_is_hypo_set, logical(1)))) {
    hypotheses <- rep(list(hypotheses), S)
  }
  
  # (VCOV and hypotheses are checked above to be non-empty lists)
  # check per study whether VCOV is a square matrix of the same dimension as
  # the number of estimates (such that the study number can be reported)
  for (s in seq_len(S)) {
    V_s <- as.matrix(VCOV[[s]])
    if (nrow(V_s) != ncol(V_s)) {
      stop("\nrestriktor ERROR: The covariance matrix (VCOV) of study ", s, 
           " is not a square matrix (it is ", nrow(V_s), " x ", ncol(V_s), ").",
           call. = FALSE)
    }
    if (nrow(V_s) != length(object[[s]])) {
      stop("\nrestriktor ERROR: The covariance matrix (VCOV) of study ", s, " is ", 
           nrow(V_s), " x ", ncol(V_s), ", while the number of estimates in that study is ",
           length(object[[s]]), ". These should correspond.",
           call. = FALSE)
    }
  }
  
  if (!is.list(hypotheses)) {
    stop("\nrestriktor ERROR: hypotheses must be a list.", call. = FALSE)  
  } 
  
  
  # check if the matrices are all symmetrical
  #VCOV_isSym <- vapply(VCOV, isSymmetric, logical(1), check.attributes = FALSE)
  #if (!all(VCOV_isSym)) {
  #  stop(sprintf("\nrestriktor ERROR: the %sth covariance matrix in VCOV is not symmetric.", which(!VCOV_isSym)), call. = FALSE)  
  #}
  
  # number of hypotheses must be equal for each study. In each study a set of 
  # shared theories (i.e., hypotheses) are compared.
  len_H <- vapply(hypotheses, length, integer(1))
  NrHypos <- unique(len_H)
  
  if (length(unique(len_H)) > 1) {
    stop("\nrestriktor ERROR: The number of hypotheses must be identical across all studies.",
         call. = FALSE)
  }
  
  if (length(object) != length(len_H)) {
    stop("\nrestriktor ERROR: The number of hypothesis sets (", length(len_H), 
         ") does not match the number of studies (", S, ").",
         call. = FALSE)
  }
  
  # Note: in the case of a list in a list, 
  # and only one hypothesis in the sub-lists, then:
  # comparison <- "complement"
  # BUT only when it was not set to something in the first place!
  if (comparison_missing && all(len_H == 1)) {
    comparison <- "complement"
  }
  
  complement_check <- all(len_H == 1)
  if (comparison == "complement") {
    #if ((sameHypo && !comp_check_same) | (!sameHypo && !comp_check_diff)) {
    if (!complement_check) {  
      warning("\nrestriktor WARNING: Only one order-restricted hypothesis is currently supported when comparison = 'complement'. ",
              "The comparison type has been set to 'unconstrained' instead. ",
              "Notably, the relative support between informative hypotheses is independent from this choice.",
              call. = FALSE)
      comparison <- "unconstrained"
    }
  }
  
  NrHypos_incl <- NrHypos + 1
  if (comparison == "none") {
    NrHypos_incl <- NrHypos
  }
  # Heq = TRUE (passed on to goric() via '...'): only possible for one
  # hypothesis versus its complement; the set then consists of three
  # hypotheses (Heq, the hypothesis, and its complement).
  Heq_evSyn <- isTRUE(list(...)$Heq)
  if (Heq_evSyn && !(NrHypos == 1 && comparison == "complement")) {
    stop("\nrestriktor ERROR: Heq = TRUE is only possible when there is one order-restricted ",
         "hypothesis (per study) which is compared to its complement.", call. = FALSE)
  }
  if (Heq_evSyn) {
    NrHypos_incl <- NrHypos_incl + 1
  }
  
  if (is.null(hypo_names)) {
    list_hypo_names <- lapply(hypotheses, names)
    # each study must have the same hypotheses namen
    element_hypo_names <- list_hypo_names[[1]]
    # check if it is similar is the other lists, but also if the same order is used. 
    # else try to fix the order if the same names are used, but in a different order.
    # If every study uses the same set of (unique, non-empty) names, but in a 
    # different order, the hypotheses of each study are re-ordered to the 
    # order of the first study (the names determine which hypotheses belong 
    # together, not the positions).
    same_set <- !is.null(element_hypo_names) && all(nzchar(element_hypo_names)) && 
      !anyDuplicated(element_hypo_names) && 
      all(vapply(list_hypo_names, function(x) !is.null(x) && length(x) == length(element_hypo_names) && 
                   setequal(x, element_hypo_names), logical(1)))
    if (same_set) {
      hypotheses <- lapply(hypotheses, function(h) h[element_hypo_names])
      list_hypo_names <- lapply(hypotheses, names)
    }
    check_name_in_list <- vapply(list_hypo_names, function(x) {
      length(x) == length(element_hypo_names) && all(element_hypo_names == x)
    }, logical(1))
    
    # this should trigger the WARNING: list(list(Ha = H11), list(Hb = H21))
    if (!is.null(element_hypo_names) && !all(unlist(check_name_in_list))) {
      l_hnames <- vapply(list_hypo_names, function(x) paste0("(", x, ")", collapse = ', '), character(1))
      warning(sprintf(
        "\nrestriktor WARNING: The hypothesis names (%s) must be the same in each hypothesis set (the order may differ). ",
        paste(l_hnames, collapse = " and ")
      ),
      "Renaming hypotheses to 'H1', 'H2', ... instead.",
      call. = FALSE)
      element_hypo_names <- NULL
      # just to be sure that all names are removed
      #hypotheses <- lapply(hypotheses, function(x) { names(x) <- NULL; return(x) })
    }
  } else {
    if (length(hypo_names) != NrHypos) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos, " names, \n",
           "namely one for each specified hypothesis. It now consists of ", length(hypo_names), ".",
           call. = FALSE)
    }
    if (!all(is.character(hypo_names))) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos, " names. \n",
           "Now, (some of) the elements are not characters.",
           call. = FALSE)
    }
    element_hypo_names <- hypo_names
  }
  
  if (is.null(priorICweights)) {
    priorICweights <- rep(1/(NrHypos_incl), (NrHypos_incl))
  } else {
    # Check the values: numeric, finite, non-negative, and a positive sum.
    # The values do not need to lie in between 0 and 1 or to sum to 1, since 
    # they are rescaled below; this allows users to specify the weights in a 
    # different manner (e.g., c(2, 1, 1)).
    check_priorICweights_values(priorICweights)
    # To make it sum to 1 (if it not already did)
    if (priorICweights_need_rescaling(priorICweights)) {
      priorICweights <- priorICweights / sum(priorICweights) 
      message("\nrestriktor Message: The argument 'priorICweights' should add up to 1. It has been rescaled accordingly.")
    }
    # Check if length is number of hypotheses in the set
    if (length(priorICweights) != NrHypos_incl) {
      stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ", NrHypos_incl, " elements, \n",
           "namely one for each hypothesis including a possible failsafe hypothesis. \n", 
           "It now consists of ", length(priorICweights), " elements.",
           call. = FALSE)
    }
  }
  
  if (NrHypos == 1 && comparison == "complement") {
    if (!is.null(element_hypo_names)) {
      element_hypo_names <- c(element_hypo_names, "Complement")
      hnames_idx <- element_hypo_names != ""
    } else {
      element_hypo_names <- vector("character", 2L)
      hnames_idx <- element_hypo_names != ""
    }
    hnames <- c("H1", "Complement")
    hnames_idx <- element_hypo_names != ""
    element_hypo_names[!hnames_idx] <- hnames[!hnames_idx]
    hnames <- element_hypo_names
    
    hypotheses <- lapply(hypotheses, function(h) {
      names(h)[1:(length(hnames) - 1L)] <- hnames[-max(length(hnames))]  
      return(h)
    })
    ratio.weight_mu <- matrix(data = NA, nrow = S, ncol = 1)
  } else if (comparison == "none") {
    if (!is.null(element_hypo_names)) {
      hnames_idx <- element_hypo_names != ""
    } else {
      element_hypo_names <- vector("character", unique(len_H))
      hnames_idx <- element_hypo_names != ""
    }
    hnames <- c(paste0("H", 1:NrHypos))
    element_hypo_names[!hnames_idx] <- hnames[!hnames_idx]
    hnames <- element_hypo_names
    
    hypotheses <- lapply(hypotheses, function(h) {
      names(h)[seq_len(length(hnames))] <- hnames 
      return(h)
    })
    ratio.weight_mu <- matrix(data = NA, nrow = S, ncol = NrHypos_incl)
  } else {
    if (!is.null(element_hypo_names)) {
      element_hypo_names <- c(element_hypo_names, "Unconstrained")
      hnames_idx <- element_hypo_names != ""
    } else {
      element_hypo_names <- vector("character", unique(len_H) + 1L)
      hnames_idx <- element_hypo_names != ""
    }
    hnames <- c(paste0("H", 1:NrHypos), "Unconstrained")
    hnames_idx <- element_hypo_names != ""
    element_hypo_names[!hnames_idx] <- hnames[!hnames_idx]
    hnames <- element_hypo_names
    
    hypotheses <- lapply(hypotheses, function(h) {
      names(h)[1:(length(hnames) - 1L)] <- hnames[-max(length(hnames))]
      return(h)
    })
    ratio.weight_mu <- matrix(data = NA, nrow = S, ncol = NrHypos_incl)
  }
  
  
  # Heq = TRUE (passed on to goric()): the equality-restricted version of the
  # hypothesis is added as the first hypothesis in the set (Heq, hypothesis,
  # complement); see the check of 'Heq' above.
  if (Heq_evSyn) hnames <- c("Heq", hnames)
  # Named prior weights are linked to the hypotheses by name (not by position)
  priorICweights <- match_named_weights(priorICweights, hnames,
                                        failsafe = if (comparison == "none") NULL else hnames[length(hnames)])

  LL_m <- LL_weights_m <- GORICA_m <- GORICA_weight_m <- PT <- matrix(data = NA, nrow = S, ncol = NrHypos_incl)
  colnames(LL_m) <- colnames(LL_weights_m) <- colnames(GORICA_m) <- colnames(GORICA_weight_m) <- colnames(PT) <- hnames
  # rownames are set after determining the order of the studies
  #
  study_sample_nobs <- unlist(study_sample_nobs) # when it comes from escalc, then it is a list
  # The study-specific goric objects are stored (in the input order of the 
  # studies), such that, e.g., evSyn_CI() can use them.
  goric_studies <- vector("list", S)
  for (s in 1:S) {
    res_goric <- goric_keep_rng(object[[s]], VCOV = VCOV[[s]],
                       hypotheses = hypotheses[[s]],
                       CI = FALSE, # CIs per study are not needed here
                       posthoc = FALSE, # post-hoc analyses per study are not needed here
                       type = type, comparison = comparison,
                       sample_nobs = study_sample_nobs[s],
                       nr_nuis_param = if (type == "goricac") study_nr_nuis_param[s] else NULL,
                       penalty_factor = penalty_factor,
                       ...)
    goric_studies[[s]] <- res_goric
    
    # (e.g., when goric() ignored Heq in one of the studies, or changed the comparison)
    if (nrow(res_goric$result) != NrHypos_incl) {
      stop("\nrestriktor ERROR: In study ", s, ", the set of hypotheses evaluated by goric() (", 
           paste(res_goric$result$model, collapse = ", "), ") does not consist of the expected ", 
           NrHypos_incl, " hypotheses (", paste(hnames, collapse = ", "), "). ",
           "The same set of hypotheses is needed in every study.", call. = FALSE)
    }
    
    if (comparison == "unconstrained") {
      ratio.weight_mu[s, ] <- res_goric$ratio.gw[, NrHypos_incl]
    } else if (comparison == "complement") {
      # the hypothesis versus its complement, found by name (the set can also
      # contain Heq)
      mods <- as.character(res_goric$result$model)
      i_c <- match("complement", mods)
      i_h <- setdiff(which(!mods %in% c("Heq", "complement")), i_c)
      if (is.na(i_c) || length(i_h) != 1L) {
        stop("\nrestriktor ERROR: In study ", s, ", the hypothesis and its complement could ",
             "not be identified in the goric() result (", paste(mods, collapse = ", "), ").",
             call. = FALSE)
      }
      ratio.weight_mu[s, ] <- res_goric$ratio.gw[i_h, i_c]
    } 
    
    LL_m[s, ] <- res_goric$result$loglik
    LL_weights_m[s, ] <- res_goric$result$loglik.weights
    GORICA_m[s, ] <- res_goric$result[[type]] #res_goric$result$gorica
    GORICA_weight_m[s, ] <- res_goric$result[[paste0(type, ".weights")]]
    PT[s, ] <- res_goric$result$penalty
  }
  
  # Order of the studies (see .evSyn_study_order_LL())
  orderStudies <- .evSyn_study_order_LL(order_studies, S, LL_m, PT, GORICA_weight_m, type_ev, 
                                        penalty_factor, hnames)
  LL_m <- LL_m[orderStudies, , drop = FALSE]
  LL_weights_m <- LL_weights_m[orderStudies, , drop = FALSE]
  GORICA_m <- GORICA_m[orderStudies, , drop = FALSE]
  GORICA_weight_m <- GORICA_weight_m[orderStudies, , drop = FALSE]
  PT <- PT[orderStudies, , drop = FALSE]
  ratio.weight_mu <- ratio.weight_mu[orderStudies, , drop = FALSE]
  
  # The study weights are specified in the original (input) order of the 
  # studies (and are also stored in that order in the output, like 
  # study_sample_nobs). The study weights used below (study_weights_S) must 
  # follow the (possibly re-)ordered studies, so they are re-ordered here.
  study_weights_S <- study_weights_S[orderStudies]
  
  # Set rownames (after determining the order of the studies)
  study_names <- .evSyn_study_names(study_names, S, orderStudies)
  rownames(LL_m) <- rownames(LL_weights_m) <- rownames(GORICA_m) <- rownames(GORICA_weight_m) <- rownames(PT) <- study_names
  rownames(ratio.weight_mu) <- study_names
  
  CumulativeLLWeights <- CumulativeGoricaWeights <- CumulativeGorica <- matrix(NA, nrow = S+1, ncol = NrHypos_incl)
  colnames(CumulativeLLWeights) <- colnames(CumulativeGorica) <- colnames(CumulativeGoricaWeights) <- hnames
  sequence <- .evSyn_sequence_labels(S, type_ev)
  rownames(CumulativeLLWeights) <- rownames(CumulativeGorica) <- rownames(CumulativeGoricaWeights) <- c(sequence, "Final")
  #
  # Cumulative IC weights (see .evSyn_cumulative_IC_weights()):
  # added: sum of IC values; equal: sum of LL values and average of PT values; 
  # average: average of IC values; all possibly weighted using the study 
  # weights, and taking into account possible prior IC weights.
  CumulativeGoricaWeights[1:S, ] <- .evSyn_cumulative_IC_weights(LL_m, PT, study_weights_S, priorICweights, 
                                                                 penalty_factor, type_ev)
  
  # cumulative log-likelihood values
  # Note: the log-likelihood (LL) values (and penalty values) do not use the 
  # study weights; those are only used in calculating the IC values and weights.
  # added & equal: sum of LL values; average: average of LL values.
  Cumulative_LL <- apply(LL_m, 2, cumsum)
  Cumulative_LL <- matrix(Cumulative_LL, nrow = nrow(LL_m), 
                          dimnames = list(sequence, colnames(LL_m)))
  if (type_ev == "average") {
    Cumulative_LL <- Cumulative_LL / seq_len(S)
  }
  
  # cumulative log_likelihood weights
  for (l in 1:S) {
    CumulativeLL <- -2 * Cumulative_LL[l, ]
    minLL <- min(CumulativeLL)
    CumulativeLLWeights[l, ] <- exp(-0.5*(CumulativeLL-minLL)) / sum(exp(-0.5*(CumulativeLL-minLL)))
  }
  # final cumulative log-likelihood value
  Cumulative_LL_final <- -2*Cumulative_LL[S, , drop = FALSE]
  rownames(Cumulative_LL_final) <- "Final"
  minLL <- min(Cumulative_LL_final)
  # cumulative log-likelihood weights
  Final.LL.weights <- exp(-0.5*(Cumulative_LL_final-minLL)) / sum(exp(-0.5*(Cumulative_LL_final-minLL)))
  Final.LL.weights <- Final.LL.weights[,, drop = TRUE]
  Final.ratio.LL.weights <- Final.LL.weights %*% t(1/Final.LL.weights)
  rownames(Final.ratio.LL.weights) <- hnames
  
  
  # IC values: -2 x log-likelihood + penalty_factor x penalty, without using 
  # the study weights (as for the LL and penalty values); the study weights are 
  # only used in the IC weights (calculated above).
  # added: sum of LL and of PT; equal: sum of LL, average of PT; average: average of both.
  cumLL_ic <- apply(LL_m, 2, cumsum); cumLL_ic <- matrix(cumLL_ic, nrow = S)
  cumPT_ic <- apply(PT, 2, cumsum); cumPT_ic <- matrix(cumPT_ic, nrow = S)
  if (type_ev == "added") {
    CumulativeGorica[1:S, ] <- -2 * cumLL_ic + penalty_factor * cumPT_ic
  } else if (type_ev == "equal") {
    CumulativeGorica[1:S, ] <- -2 * cumLL_ic + penalty_factor * cumPT_ic / seq_len(S)
  } else if (type_ev == "average") {
    CumulativeGorica[1:S, ] <- (-2 * cumLL_ic + penalty_factor * cumPT_ic) / seq_len(S)
  }
  
  # add final row
  CumulativeGorica[(S+1), ] <- CumulativeGorica[S, ]
  CumulativeGoricaWeights[(S+1), ] <- CumulativeGoricaWeights[S, ]
  CumulativeLLWeights[(S+1), ] <- CumulativeLLWeights[S, ]
  
  Final.GORICA.weights <- CumulativeGoricaWeights[S, ]
  Final.ratio.GORICA.weights <- Final.GORICA.weights %*% t(1/Final.GORICA.weights)
  diag(Final.ratio.GORICA.weights) <- 1 # If a weight is zero, then you get Inf and NaN; this way you get Inf and 1.
  
  rownames(Final.ratio.GORICA.weights) <- hnames
  
  
  # The prior IC weights (priorICweights; i.e., a priori likeliness for each 
  # hypothesis) are used once, in the cumulative and final (aggregated) IC 
  # weights (and their ratios) above; they are NOT used in the study-specific 
  # IC weights and ratios of IC weights (nor in the measures of variability 
  # based on these). Hence, the study-specific results reflect the data of 
  # each study only, and (for the added approach with equal study weights) the 
  # final ratio of IC weights equals the ratio of the prior IC weights times the 
  # product of the study-specific ratios of IC weights. (If the prior IC 
  # weights were also used in the study-specific results, they would be counted 
  # S times in the product of these.)
  # The per-study goric() calls above are run without the prior IC weights.
  priorICweights_study <- .evSyn_check_priorICweights_study(priorICweights_study)
  if (priorICweights_study) {
    # priorICweights_study = TRUE: also use the prior IC weights in the 
    # study-specific IC weights and ratios of IC weights.
    # (from the IC values on the log scale, see ic_weights_log(): a zero prior
    # weight combined with an IC weight that underflows to zero gives no NaN)
    GORICA_weight_m[] <- t(apply(GORICA_m, 1, ic_weights_log, prior = priorICweights))
    if (comparison == "unconstrained") {
      # ratio of IC weights of each hypothesis versus the unconstrained (last one)
      ratio.weight_mu[] <- sweep(ratio.weight_mu, 2, 
                                 priorICweights / priorICweights[NrHypos_incl], "*")
    } else if (comparison == "complement") {
      # ratio of IC weights of the hypothesis versus its complement (by name;
      # the set can also contain Heq): the complement is the last one in hnames
      h_c <- hnames[NrHypos_incl]
      h_h <- setdiff(hnames, c("Heq", h_c))
      ratio.weight_mu[] <- ratio.weight_mu * priorICweights[match(h_h, hnames)] /
        priorICweights[match(h_c, hnames)]
    }
  }
  
  # Output
  if (NrHypos == 1 && comparison == "complement") {
    # the hypothesis (not Heq, which comes first when Heq = TRUE) versus its complement
    colnames(ratio.weight_mu) <- c(paste0(setdiff(hnames, c("Heq", hnames[length(hnames)])), " vs. ", "Complement"))
    colnames(Final.ratio.LL.weights) <- colnames(Final.ratio.GORICA.weights) <- c(paste0("vs. ", colnames(CumulativeGorica)))
  } else if (comparison == "none") {
    #colnames(ratio.weight_mu) <- c(paste0(hnames[1], " vs. ", "Complement"))
    colnames(Final.ratio.LL.weights) <- colnames(Final.ratio.GORICA.weights) <- c(paste0("vs. ", colnames(CumulativeGorica)))
  } else { 
    # unconstrained
    colnames(ratio.weight_mu) <- c(paste0(colnames(CumulativeGorica), " vs. ", "Unconstrained"))
    colnames(Final.ratio.LL.weights) <- colnames(Final.ratio.GORICA.weights) <- c(paste0("vs. ", colnames(CumulativeGorica)))
  }
  
  out <- list(type = type,
              type_ev = type_ev,
              hypotheses = hypotheses,
              priorICweights = priorICweights,
              priorICweights_study = priorICweights_study,
              penalty_factor = penalty_factor,
              n_studies = S,
              order_studies = orderStudies,
              study_names = study_names,
              study_weights = study_weights,
              study_sample_nobs = study_sample_nobs,
              study_nr_nuis_param = study_nr_nuis_param,
              PT_m = PT,
              GORICA_weight_m = GORICA_weight_m, 
              LL_weights_m = LL_weights_m,
              GORICA_m = GORICA_m, 
              LL_m = LL_m, 
              Cumulative_GORICA = CumulativeGorica, 
              Cumulative_LL = Cumulative_LL,
              Cumulative_GORICA_weights = CumulativeGoricaWeights,
              Cumulative_LL_weights = CumulativeLLWeights,                  
              ratio_GORICA_weight_mu = ratio.weight_mu, 
              Final_ratio_GORICA_weights = Final.ratio.GORICA.weights,
              Final_ratio_LL_weights = Final.ratio.LL.weights,
              comparison = comparison,
              goric_studies = goric_studies # in the input order of the studies
  )
  # same order of the output elements in all evSyn functions
  out <- .evSyn_order_output(out)
  class(out) <- c("evSyn_est", "evSyn")
  
  # Confidence intervals (CIs) for the final (aggregated) results (see .evSyn_add_CI())
  if (isTRUE(CI)) out <- .evSyn_add_CI(out, CI_level = CI_level, CI_B = CI_B)
  
  return(out)
}


# -------------------------------------------------------------------------
# GORIC(A) evidence synthesis based on log likelihood and penalty values
evSyn_LL <- function(object, ..., PT = list(), 
                     type_ev = c("added", "equal", "average"),
                     hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
                     type = c("goric", "goricc", "gorica", "goricac"),
                     order_studies = c("input_order", "ascending", "descending"),
                     study_names = c(),
                     study_weights = NULL,
                     penalty_factor = 2) {
  
  # arguments in '...' are not used: do not ignore them silently
  .evSyn_check_dots(list(...))
  
  .check_penalty_factor(penalty_factor)
  
  if (missing(type_ev)) 
    type_ev <- "added"
  type_ev <- match.arg(type_ev)
  
  if (missing(type)) 
    type <- "gorica"
  # (not case sensitive; a missing type gives the default choices)
  if (is.character(type)) type <- tolower(type)
  type <- match.arg(type)
  
  if (missing(order_studies)) 
    order_studies <- "input_order"
  if (!is.numeric(order_studies)) {
    order_studies <- .evSyn_match_order_studies(order_studies)
  }
  
  # check if PT is a non-empty list
  if (missing(PT) || !is.list(PT) || length(PT) == 0L) {
    stop("\nrestriktor ERROR: The argument 'PT' is required when the input consists of ",
         "log-likelihood values (input type 'll_pt'): PT must be a list with the penalty ",
         "values (one numeric vector for each study).", call. = FALSE)  
  } 
  
  # Check the input and line up the hypotheses of the studies by name
  prep <- .evSyn_prepare_input(object, hypo_names, second = PT, second_name = "PT")
  object <- prep$object
  PT <- prep$second
  hypo_names <- prep$hypo_names
  
  LL_m <- object
  S <- length(LL_m)
  NrHypos <- length(LL_m[[1]]) - 1
  NrHypos_incl <- NrHypos + 1
  
  if (is.null(hypo_names)) {
    hnames <- paste0("H", 1:NrHypos_incl)
  } else {
    if (length(hypo_names) != NrHypos_incl) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos_incl, " names, \n",
           "namely one for each specified hypothesis. It now consists of ", length(hypo_names), ".",
           call. = FALSE)
    }
    if (!all(is.character(hypo_names))) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos_incl, " names. \n",
           "Now, (some of) the elements are not characters.",
           call. = FALSE)
    }
    hnames <- hypo_names
  }
  
  if (is.null(priorICweights)) {
    priorICweights <- rep(1/(NrHypos_incl), (NrHypos_incl))
  } else {
    # Check the values: numeric, finite, non-negative, and a positive sum.
    # The values do not need to lie in between 0 and 1 or to sum to 1, since 
    # they are rescaled below; this allows users to specify the weights in a 
    # different manner (e.g., c(2, 1, 1)).
    check_priorICweights_values(priorICweights)
    # To make it sum to 1 (if it not already did)
    if (priorICweights_need_rescaling(priorICweights)) {
      priorICweights <- priorICweights / sum(priorICweights) 
      message("\nrestriktor Message: The argument 'priorICweights' should add up to 1. It has been rescaled accordingly.")
    }
    # Check if length is number of hypotheses in the set
    if (length(priorICweights) != NrHypos_incl) {
      stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ", NrHypos_incl, " elements, \n",
           "namely one for each hypothesis including a possible failsafe hypothesis. \n", 
           "It now consists of ", length(priorICweights), " elements.",
           call. = FALSE)
    }
  }
  
  # Named prior weights are linked to the hypotheses by name (not by position)
  priorICweights <- match_named_weights(priorICweights, hnames)

  study_weights <- .check_study_weights(study_weights, S, study_names)
  # Study weights rescaled to sum to S (used in the weighted sums below); 
  # the input study_weights themselves are not transformed.
  study_weights_S <- S * study_weights / sum(study_weights)
  
  LL_m <- do.call(rbind, LL_m)
  PT <- do.call(rbind, PT)
  IC <- -2 * LL_m + penalty_factor * PT
  # infinite values: only possible when the IC weights can still be determined
  .evSyn_check_IC(IC, what = "IC values (-2 x log-likelihood + penalty_factor x penalty)")
  #
  GORICA_weight_m <- matrix(NA, nrow = S, ncol = (NrHypos + 1))
  for(s in 1:S) {
    minIC <- min(IC[s, ])
    GORICA_weight_m[s, ] <- exp(-0.5*(IC[s, ]-minIC)) / sum(exp(-0.5*(IC[s, ]-minIC)))
  }
  
  
  # Order of the studies (see .evSyn_study_order_LL())
  orderStudies <- .evSyn_study_order_LL(order_studies, S, LL_m, PT, GORICA_weight_m, type_ev, 
                                        penalty_factor, hnames)
  LL_m <- LL_m[orderStudies, , drop = FALSE]
  PT <- PT[orderStudies, , drop = FALSE]
  IC <- IC[orderStudies, , drop = FALSE]
  GORICA_weight_m <- GORICA_weight_m[orderStudies, , drop = FALSE]
  
  # The study weights are specified in the original (input) order of the 
  # studies (and are also stored in that order in the output, like 
  # study_sample_nobs). The study weights used below (study_weights_S) must 
  # follow the (possibly re-)ordered studies, so they are re-ordered here.
  study_weights_S <- study_weights_S[orderStudies]
  
  # Set rownames (after determining the order of the studies)
  study_names <- .evSyn_study_names(study_names, S, orderStudies)
  rownames(LL_m) <- rownames(PT) <- rownames(IC) <- rownames(GORICA_weight_m) <- study_names
  # Set colnames
  colnames(LL_m) <- colnames(PT) <- colnames(IC) <- colnames(GORICA_weight_m) <- hnames
  
  sequence <- .evSyn_sequence_labels(S, type_ev)
  #
  # cumulative log-likelihood values
  Cumulative_LL <- apply(LL_m, 2, cumsum)
  Cumulative_LL <- matrix(Cumulative_LL, nrow = nrow(LL_m), 
                          dimnames = list(sequence, colnames(LL_m)))
  # Note: the log-likelihood (LL) values (and penalty values) do not use the 
  # study weights; those are only used in calculating the IC values and weights.
  # added & equal: sum of LL values; average: average of LL values.
  if (type_ev == "average") {
    Cumulative_LL <- Cumulative_LL / seq_len(S)
  }
  # final cumulative log-likelihood value
  Cumulative_LL_final <- -2*Cumulative_LL[S, , drop = FALSE]
  minLL <- min(Cumulative_LL_final)
  # cumulative log-likelihood weights
  Final.LL.weights <- exp(-0.5*(Cumulative_LL_final-minLL)) / sum(exp(-0.5*(Cumulative_LL_final-minLL)))
  Final.LL.weights <- Final.LL.weights[,, drop = TRUE]
  Final.ratio.LL.weights <- Final.LL.weights %*% t(1/Final.LL.weights) 
  
  LL_weights_m <- matrix(NA, nrow = S, ncol = (NrHypos + 1))
  CumulativeLLWeights <- matrix(NA, nrow = (S+1), ncol = (NrHypos + 1))
  rownames(LL_weights_m) <- study_names
  rownames(CumulativeLLWeights) <- c(sequence, "Final")
  colnames(LL_weights_m) <- colnames(CumulativeLLWeights) <- hnames
  for (l in 1:S) {
    LL <- -2*LL_m[l, ]
    delta_LL <- LL - min(LL)
    LL_weights_m[l, ] <- exp(-0.5 * delta_LL) / sum(exp(-0.5 * delta_LL))
    #
    CumulativeLL <- -2 * Cumulative_LL[l, ]
    minLL <- min(CumulativeLL)
    CumulativeLLWeights[l, ] <- exp(-0.5*(CumulativeLL-minLL)) / sum(exp(-0.5*(CumulativeLL-minLL)))
  }
  
  CumulativeGorica <- matrix(NA, nrow = (S+1), ncol = (NrHypos + 1))
  CumulativeGoricaWeights <- matrix(NA, nrow = (S+1), ncol = (NrHypos + 1))
  rownames(CumulativeGorica) <- rownames(CumulativeGoricaWeights) <- c(sequence, "Final")
  colnames(CumulativeGorica) <- colnames(CumulativeGoricaWeights) <- hnames
  # Cumulative IC weights (see .evSyn_cumulative_IC_weights()), using the 
  # study weights and the prior IC weights
  CumulativeGoricaWeights[1:S, ] <- .evSyn_cumulative_IC_weights(LL_m, PT, study_weights_S, priorICweights, 
                                                                 penalty_factor, type_ev)
  
  # IC values: -2 x log-likelihood + penalty_factor x penalty, without using 
  # the study weights (as for the LL and penalty values); the study weights are 
  # only used in the IC weights (calculated above).
  # added: sum of LL and of PT; equal: sum of LL, average of PT; average: average of both.
  cumLL_ic <- apply(LL_m, 2, cumsum); cumLL_ic <- matrix(cumLL_ic, nrow = S)
  cumPT_ic <- apply(PT, 2, cumsum); cumPT_ic <- matrix(cumPT_ic, nrow = S)
  if (type_ev == "added") {
    CumulativeGorica[1:S, ] <- -2 * cumLL_ic + penalty_factor * cumPT_ic
  } else if (type_ev == "equal") {
    CumulativeGorica[1:S, ] <- -2 * cumLL_ic + penalty_factor * cumPT_ic / seq_len(S)
  } else if (type_ev == "average") {
    CumulativeGorica[1:S, ] <- (-2 * cumLL_ic + penalty_factor * cumPT_ic) / seq_len(S)
  }
  
  # fill in the final row  
  CumulativeGorica[(S+1), ] <- CumulativeGorica[S, ]
  CumulativeGoricaWeights[(S+1), ] <- CumulativeGoricaWeights[S, ]
  
  CumulativeLLWeights[(S+1), ] <- CumulativeLLWeights[S, ]
  
  Final.GORICA.weights <- CumulativeGoricaWeights[S, ]
  Final.ratio.GORICA.weights <- Final.GORICA.weights %*% t(1/Final.GORICA.weights)
  diag(Final.ratio.GORICA.weights) <- 1 # If a weight is zero, then you get Inf and NaN; this way you get Inf and 1.
  
  rownames(Final.ratio.LL.weights) <- rownames(Final.ratio.GORICA.weights) <- hnames
  colnames(Final.ratio.LL.weights) <- colnames(Final.ratio.GORICA.weights) <- paste0("vs. ", hnames)
  
  # The prior IC weights (priorICweights) are used once, in the cumulative and 
  # final (aggregated) IC weights; not in the study-specific IC weights (as for 
  # the other input types; see the explanation in evSyn_est).
  priorICweights_study <- .evSyn_check_priorICweights_study(priorICweights_study)
  if (priorICweights_study) { # also use the prior IC weights in the study-specific IC weights
    # (from the IC values on the log scale, see ic_weights_log(): a zero prior
    # weight combined with an IC weight that underflows to zero gives no NaN)
    GORICA_weight_m[] <- t(apply(IC, 1, ic_weights_log, prior = priorICweights))
  }
  
  out <- list(type = type,
    type_ev = type_ev,
    #hypotheses = hypo_names,
    priorICweights = priorICweights,
    priorICweights_study = priorICweights_study,
    penalty_factor = penalty_factor,
    n_studies = S,
    order_studies = orderStudies,
    study_names = study_names,
    study_weights = study_weights,
    #study_sample_nobs = study_sample_nobs,
    PT_m = PT, 
    GORICA_weight_m = GORICA_weight_m,
    LL_weights_m = LL_weights_m,
    GORICA_m = IC, 
    LL_m = LL_m, 
    Cumulative_GORICA_weights = CumulativeGoricaWeights,
    Cumulative_LL_weights = CumulativeLLWeights,
    Cumulative_GORICA = CumulativeGorica, 
    Cumulative_LL = Cumulative_LL,
    Final_ratio_GORICA_weights = Final.ratio.GORICA.weights,
    Final_ratio_LL_weights = Final.ratio.LL.weights
  )
  
  # same order of the output elements in all evSyn functions
  out <- .evSyn_order_output(out)
  class(out) <- c("evSyn_LL", "evSyn")
  
  return(out)
}



# -------------------------------------------------------------------------
# GORIC(A) evidence synthesis based on AIC or ORIC or GORIC or GORICA values
evSyn_ICvalues <- function(object, ..., type_ev = c("added", "average"), 
                           hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
                           type = c("goric", "goricc", "gorica", "goricac"),
                           order_studies = c("input_order", "ascending", "descending"),
                           study_names = c(),
                           study_weights = NULL) {
  
  # arguments in '...' are not used: do not ignore them silently
  .evSyn_check_dots(list(...))
  
  if (missing(type_ev)) 
    type_ev <- "added"
  type_ev <- .evSyn_type_ev_IC(type_ev, "IC values")
  
  if (missing(type)) 
    type <- "gorica"
  # (not case sensitive; a missing type gives the default choices)
  if (is.character(type)) type <- tolower(type)
  type <- match.arg(type)
  
  # Check the input and line up the hypotheses of the studies by name
  prep <- .evSyn_prepare_input(object, hypo_names)
  object <- prep$object
  hypo_names <- prep$hypo_names
  
  IC <- object
  S  <- length(IC)
  # NrHypos: the number of specified hypotheses, that is, all but the last 
  # one, which is assumed to be the safeguard hypothesis (e.g., the 
  # unconstrained); NrHypos_incl (= NrHypos + 1): the total number of 
  # hypotheses, including the safeguard. The '- 1' (and '+ 1') thus only 
  # separates the safeguard from the specified hypotheses; all computations 
  # use all NrHypos_incl hypotheses. If the last one is not the safeguard,
  # users can specify the names of the hypotheses in 'hypo_names'.
  NrHypos <- length(IC[[1]]) - 1
  NrHypos_incl <- NrHypos + 1
  GORICA_weight_m <- matrix(NA, nrow = S, ncol = (NrHypos + 1))
  
  if (is.null(hypo_names)) {
    #hnames <- paste0("H", 1:NrHypos)
    #hnames <- c(hnames, "unconstrained")
    hnames <- paste0("H", 1:NrHypos_incl)
  } else {
    if (length(hypo_names) != NrHypos_incl) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos_incl, " names, \n",
           "namely one for each specified hypothesis. It now consists of ", length(hypo_names), ".",
           call. = FALSE)
    }
    if (!all(is.character(hypo_names))) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos_incl, " names. \n",
           "Now, (some of) the elements are not characters.",
           call. = FALSE)
    }
    hnames <- hypo_names
  }
  
  if (is.null(priorICweights)) {
    priorICweights <- rep(1/(NrHypos_incl), (NrHypos_incl))
  } else {
    # Check the values: numeric, finite, non-negative, and a positive sum.
    # The values do not need to lie in between 0 and 1 or to sum to 1, since 
    # they are rescaled below; this allows users to specify the weights in a 
    # different manner (e.g., c(2, 1, 1)).
    check_priorICweights_values(priorICweights)
    # To make it sum to 1 (if it not already did)
    if (priorICweights_need_rescaling(priorICweights)) {
      priorICweights <- priorICweights / sum(priorICweights) 
      message("\nrestriktor Message: The argument 'priorICweights' should add up to 1. It has been rescaled accordingly.")
    }
    # Check if length is number of hypotheses in the set
    if (length(priorICweights) != NrHypos_incl) {
      stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ", NrHypos_incl, " elements, \n",
           "namely one for each hypothesis including a possible failsafe hypothesis. \n", 
           "It now consists of ", length(priorICweights), " elements.",
           call. = FALSE)
    }
  }
  
  # Named prior weights are linked to the hypotheses by name (not by position)
  priorICweights <- match_named_weights(priorICweights, hnames)

  study_weights <- .check_study_weights(study_weights, S, study_names)
  # Study weights rescaled to sum to S (used in the weighted sums below); 
  # the input study_weights themselves are not transformed.
  study_weights_S <- S * study_weights / sum(study_weights)
  
  if (missing(order_studies)) 
    order_studies <- "input_order"
  if (!is.numeric(order_studies)) {
    order_studies <- .evSyn_match_order_studies(order_studies)
  }
  
  IC <- do.call(rbind, IC)
  # infinite values: only possible when the IC weights can still be determined
  .evSyn_check_IC(IC)
  #
  GORICA_weight_m <- matrix(NA, nrow = S, ncol = (NrHypos + 1))
  for(s in 1:S) {
    minIC <- min(IC[s, ])
    GORICA_weight_m[s, ] <- exp(-0.5*(IC[s, ]-minIC)) / sum(exp(-0.5*(IC[s, ]-minIC)))
  }
  
  orderStudies <- 1:S
  # Check if order of studies should be changed.
  if (is.numeric(order_studies)) {
    # User-specified numeric order vector
    .validate_order_studies(order_studies, S)
    orderStudies <- as.integer(order_studies)
    IC <- IC[orderStudies, , drop = FALSE]
    GORICA_weight_m <- GORICA_weight_m[orderStudies, , drop = FALSE]
  } else if (order_studies %in% c("ascending", "descending")) {
    # Order needs to be changed based on the overall preferred hypothesis.
    # Determine what the overall preferred hypothesis is.
    if (type_ev == "average") { 
      # average-evidence approach
      OverallGoric <- colMeans(IC)
      OverallPrefHypo <- which(OverallGoric == min(OverallGoric))
    } else {
      # type_ev == "added" (or when "equal", because then it is overruled to be "added")
      type_ev = "added"
      OverallGoric <- colSums(IC)
      OverallPrefHypo <- which(OverallGoric == min(OverallGoric))
    }
    if (order_studies == "descending") {
      decreasing = TRUE
    } else {
      decreasing = FALSE
    }
    OverallPrefHypo <- .evSyn_pref_for_ordering(OverallPrefHypo, hnames)
    orderStudies <- order(GORICA_weight_m[,OverallPrefHypo], decreasing = decreasing)
    #
    IC <- IC[orderStudies, , drop = FALSE]
    GORICA_weight_m <- GORICA_weight_m[orderStudies, , drop = FALSE]
  }
  
  CumulativeGorica <- matrix(NA, nrow = (S+1), ncol = (NrHypos + 1))
  CumulativeGoricaWeights <- matrix(NA, nrow = (S+1), ncol = (NrHypos + 1))
  #
  colnames(CumulativeGorica) <- colnames(CumulativeGoricaWeights) <- colnames(IC) <- colnames(GORICA_weight_m) <- hnames
  #
  # The study weights are specified in the original (input) order of the 
  # studies (and are also stored in that order in the output, like 
  # study_sample_nobs). The study weights used below (study_weights_S) must 
  # follow the (possibly re-)ordered studies, so they are re-ordered here.
  study_weights_S <- study_weights_S[orderStudies]
  
  # Set rownames (after determining the order of the studies)
  study_names <- .evSyn_study_names(study_names, S, orderStudies)
  rownames(IC) <- rownames(GORICA_weight_m) <- study_names
  sequence <- .evSyn_sequence_labels(S, type_ev)
  rownames(CumulativeGorica) <- rownames(CumulativeGoricaWeights) <- c(sequence, "Final")
  #
  if (type_ev == "average") { 
    # average-ev approach
    sumIC <- 0
    for (s in 1:S) {
      #sumIC <- sumIC + IC[s, ]
      sumIC <- (sumIC + IC[s, ]*study_weights_S[s]) / (sum(study_weights_S[1:s])/s)
      CumulativeGorica[s, ] <- sumIC/s # Here: take average instead of sum!
      # (log-sum-exp; a zero prior weight is handled before exp(), see ic_weights_log())
      CumulativeGoricaWeights[s, ] <- ic_weights_log(CumulativeGorica[s, ], priorICweights)
      sumIC <- sumIC * (sum(study_weights_S[1:s])/s)
    }
  } else {
    # type_ev == "added" (or when "equal", because then it is overruled to be "added")
    sumIC <- 0
    for (s in 1:S) {
      sumIC <- (sumIC + IC[s, ]*study_weights_S[s]) / (sum(study_weights_S[1:s])/s)
      CumulativeGorica[s, ] <- sumIC
      # (log-sum-exp; a zero prior weight is handled before exp(), see ic_weights_log())
      CumulativeGoricaWeights[s, ] <- ic_weights_log(CumulativeGorica[s, ], priorICweights)
      sumIC <- sumIC * (sum(study_weights_S[1:s])/s)
    }
  }
  
  # IC values: sum (added) or average (average) of the IC values, without using 
  # the study weights; the study weights are only used in the IC weights (calculated above).
  cumIC_ic <- matrix(apply(IC, 2, cumsum), nrow = S)
  CumulativeGorica[1:S, ] <- if (type_ev == "average") cumIC_ic / seq_len(S) else cumIC_ic
  
  CumulativeGorica[(S+1), ] <- CumulativeGorica[S, ]
  CumulativeGoricaWeights[(S+1), ] <- CumulativeGoricaWeights[S, ]
  
  Final.GORICA.weights <- CumulativeGoricaWeights[S, ]
  Final.ratio.GORICA.weights <- Final.GORICA.weights %*% t(1/Final.GORICA.weights)
  diag(Final.ratio.GORICA.weights) <- 1 # If a weight is zero, then you get Inf and NaN; this way you get Inf and 1.
  
  rownames(Final.ratio.GORICA.weights) <- hnames
  colnames(Final.ratio.GORICA.weights) <- paste0("vs. ", hnames)
  
  # The prior IC weights (priorICweights) are used once, in the cumulative and 
  # final (aggregated) IC weights; not in the study-specific IC weights (as for 
  # the other input types; see the explanation in evSyn_est).
  priorICweights_study <- .evSyn_check_priorICweights_study(priorICweights_study)
  if (priorICweights_study) { # also use the prior IC weights in the study-specific IC weights
    # (from the IC values on the log scale, see ic_weights_log(): a zero prior
    # weight combined with an IC weight that underflows to zero gives no NaN)
    GORICA_weight_m[] <- t(apply(IC, 1, ic_weights_log, prior = priorICweights))
  }
  
  out <- list(type             = type,
    type_ev           = type_ev,
    #hypotheses       = hypo_names,
    priorICweights = priorICweights,
    priorICweights_study = priorICweights_study,
    n_studies         = S,
    order_studies     = orderStudies,
    study_names       = study_names,
    study_weights = study_weights,
    #study_sample_nobs = study_sample_nobs,
    GORICA_m          = IC, 
    GORICA_weight_m   = GORICA_weight_m,
    Cumulative_GORICA = CumulativeGorica, 
    Cumulative_GORICA_weights  = CumulativeGoricaWeights,
    Final_ratio_GORICA_weights = Final.ratio.GORICA.weights)
  
  
  # same order of the output elements in all evSyn functions
  out <- .evSyn_order_output(out)
  class(out) <- c("evSyn_ICvalues", "evSyn")
  
  return(out)
  
}



# -------------------------------------------------------------------------
# GORIC(A) evidence synthesis based on AIC or ORIC or GORIC or GORICA weights or 
# (Bayesian) posterior model probabilities
evSyn_ICweights <- function(object, ..., type_ev = c("added", "average"), 
                            hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
                            type = c("goric", "goricc", "gorica", "goricac"),
                            order_studies = c("input_order", "ascending", "descending"),
                            study_names = c(),
                            study_weights = NULL) {
  
  # arguments in '...' are not used: do not ignore them silently
  .evSyn_check_dots(list(...))
  
  if (missing(type_ev)) 
    type_ev <- "added"
  type_ev <- .evSyn_type_ev_IC(type_ev, "IC weights")
  
  if (missing(type)) 
    type <- "gorica"
  # (not case sensitive; a missing type gives the default choices)
  if (is.character(type)) type <- tolower(type)
  type <- match.arg(type)
  
  # Check the input and line up the hypotheses of the studies by name
  prep <- .evSyn_prepare_input(object, hypo_names)
  object <- prep$object
  hypo_names <- prep$hypo_names
  
  Weights <- object
  # Check whether weights between 0 and 1 (and sum to 1)
  min0 <- all(vapply(object, min, numeric(1)) >= 0) 
  max1 <- all(vapply(object, max, numeric(1)) <= 1) 
  sum1 <- all(abs(vapply(object, sum, numeric(1)) - 1) <= sqrt(.Machine$double.eps))
  if (min0 + max1 + sum1 != 3) {
    text <- paste0("\nrestriktor ERROR: Please check the input. The function expects IC weights, that is, \n",
                   "values between 0 and 1 that (per study) sum to 1, but: \n")
    if (!min0) {
      text <- paste0(text,
                     "Not all values are >= 0. \n")
    }
    if (!max1) {
      text <- paste0(text,
                     "Not all values are <= 1. \n")
    }
    if (!sum1) {
      text <- paste0(text,
                     "For one or more studies, the values do not sum to 1. \n")
    }
    stop(text, call. = FALSE)
  }
  
  S <- length(Weights)
  Weights <- do.call(rbind, Weights) 
  NrHypos <- ncol(Weights)
  NrHypos_incl <- NrHypos
  # An IC weight of 0 means that the hypothesis is excluded by that study, so 
  # its aggregated weight is 0 as well. When this holds for every hypothesis 
  # (in one study or another), the aggregated IC weights cannot be determined (0/0).
  if (all(colSums(Weights == 0) > 0)) {
    stop("\nrestriktor ERROR: Each hypothesis has an IC weight of 0 in at least one study. ",
         "Then, the aggregated IC weights cannot be determined (all hypotheses are excluded ",
         "by at least one study). Please check the input (e.g., use unrounded IC weights).",
         call. = FALSE)
  }
  
  if (is.null(hypo_names)) {
    hypo_names <- paste0("H", 1:NrHypos) 
  } else {
    if (length(hypo_names) != NrHypos) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos, " names, \n",
           "namely one for each specified hypothesis. It now consists of ", length(hypo_names), ".",
           call. = FALSE)
    }
    if (!all(is.character(hypo_names))) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos, " names. \n",
           "Now, (some of) the elements are not characters.",
           call. = FALSE)
    }
  }
  
  if (is.null(priorICweights)) {
    priorICweights <- rep(1/(NrHypos_incl), (NrHypos_incl))
  } else {
    # Check the values: numeric, finite, non-negative, and a positive sum.
    # The values do not need to lie in between 0 and 1 or to sum to 1, since 
    # they are rescaled below; this allows users to specify the weights in a 
    # different manner (e.g., c(2, 1, 1)).
    check_priorICweights_values(priorICweights)
    # To make it sum to 1 (if it not already did)
    if (priorICweights_need_rescaling(priorICweights)) {
      priorICweights <- priorICweights / sum(priorICweights) 
      message("\nrestriktor Message: The argument 'priorICweights' should add up to 1. It has been rescaled accordingly.")
    }
    # Check if length is number of hypotheses in the set
    if (length(priorICweights) != NrHypos_incl) {
      stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ", NrHypos_incl, " elements, \n",
           "namely one for each hypothesis including a possible failsafe hypothesis. \n", 
           "It now consists of ", length(priorICweights), " elements.",
           call. = FALSE)
    }
  }
  
  
  # Named prior weights are linked to the hypotheses by name (not by position)
  priorICweights <- match_named_weights(priorICweights, hypo_names)

  study_weights <- .check_study_weights(study_weights, S, study_names)
  # Study weights rescaled to sum to S (used in the weighted sums below); 
  # the input study_weights themselves are not transformed.
  study_weights_S <- S * study_weights / sum(study_weights)
  
  
  if (missing(order_studies)) 
    order_studies <- "input_order"
  if (!is.numeric(order_studies)) {
    order_studies <- .evSyn_match_order_studies(order_studies)
  }
  
  orderStudies <- 1:S
  # Check if order of studies should be changed.
  if (is.numeric(order_studies)) {
    # User-specified numeric order vector
    .validate_order_studies(order_studies, S)
    orderStudies <- as.integer(order_studies)
    Weights <- Weights[orderStudies, , drop = FALSE]
  } else if (order_studies %in% c("ascending", "descending")) {
    # Order needs to be changed based on the overall preferred hypothesis.
    # Determine what the overall preferred hypothesis is.
    if (type_ev == "average") { 
      # average-evidence approach
      # IC: Average of IC values, possibly weighted using study weights.
      # ICweights: based on IC values, but take into account possible prior hypothesis weights.
      # Notably, not possible to calculate IC values. Thus:
      # ICweights: product of IC weights, where the study and prior weights are now 'powers'.
      #            Btw Here the study weights sum to 1, because of taking the average IC values.
      #OverallGoric <- # cannot be determined now.
      #OverallPrefHypo <- which(OverallGoric == max(OverallGoric))
      # (on the log scale, such that the product of small weights does not underflow)
      OverallWeight <- ic_weights_log(-2 * colSums(log(Weights)) / S)
      OverallPrefHypo <- which(OverallWeight == max(OverallWeight))
    } else {
      # type_ev == "added" (or when "equal", because then it is overruled to be "added")
      # IC: Sum of IC values, possibly weighted using study weights.
      # ICweights: based on IC values, but take into account possible prior hypothesis weights.
      # Notably, not possible to calculate IC values. Thus:
      # ICweights: product of IC weights, where the study and prior weights are now 'powers'.
      #            Btw Here the study weights sum to S, because of taking the average IC values.
      type_ev = "added"
      #OverallGoric <- # cannot be determined now.
      #OverallPrefHypo <- which(OverallGoric == max(OverallGoric))
      # (on the log scale, such that the product of small weights does not underflow)
      OverallWeight <- ic_weights_log(-2 * colSums(log(Weights)))
      OverallPrefHypo <- which(OverallWeight == max(OverallWeight))
    }
    if (order_studies == "descending") {
      decreasing = TRUE
    } else {
      decreasing = FALSE
    }
    OverallPrefHypo <- .evSyn_pref_for_ordering(OverallPrefHypo, hypo_names)
    orderStudies <- order(Weights[,OverallPrefHypo], decreasing = decreasing)
    #
    Weights <- Weights[orderStudies, , drop = FALSE]
  }
  #
  # Set colnames
  colnames(Weights) <- hypo_names
  # The study weights are specified in the original (input) order of the 
  # studies (and are also stored in that order in the output, like 
  # study_sample_nobs). The study weights used below (study_weights_S) must 
  # follow the (possibly re-)ordered studies, so they are re-ordered here.
  study_weights_S <- study_weights_S[orderStudies]
  
  # Set rownames (after determining the order of the studies)
  study_names <- .evSyn_study_names(study_names, S, orderStudies)
  rownames(Weights) <- study_names
  
  CumulativeWeights <- matrix(NA, nrow = (S+1), ncol = (NrHypos))
  colnames(CumulativeWeights) <- hypo_names
  sequence <- .evSyn_sequence_labels(S, type_ev)
  rownames(CumulativeWeights) <- c(sequence, "Final")
  #
  if (type_ev == "average") { 
    # average-ev approach
    # So, if there were IC values, then average IC values.
    # Therefore, use study_weights which sum to 1.
    #
    # s = 1 (study 1)
    CumulativeWeights[1, ] <- priorICweights * Weights[1,] / sum(priorICweights * Weights[1,])
    for (s in seq_len(S)[-1]) { # (no iterations when S = 1)
      stW <- (study_weights_S[1:s] / sum(study_weights_S[1:s])) # study_weights_S follows the (re-)ordered studies
      # The product of the weights (to the power of the study weights) is 
      # computed on the log scale (as a sum of logs): a product of very small 
      # weights would otherwise underflow to 0 (and give NaN).
      CumulativeWeights[s, ] <- ic_weights_log(-2 * colSums(log(Weights[1:s, , drop = FALSE]) * stW), 
                                               priorICweights)
    }
  } else {
    # type_ev == "added" (or when "equal", because then it is overruled to be "added")
    # So, if there were IC values, then sum IC values.
    # Therefore, use study_weights_S which sum to S not to 1.
    #
    CumulativeWeights[1, ] <- priorICweights * Weights[1,] / sum(priorICweights * Weights[1,])
    for (s in seq_len(S)[-1]) { # (no iterations when S = 1)
      stW_s <- s*(study_weights_S[1:s] / sum(study_weights_S[1:s]))
      # (on the log scale; see above)
      CumulativeWeights[s, ] <- ic_weights_log(-2 * colSums(log(Weights[1:s, , drop = FALSE]) * stW_s), 
                                               priorICweights)
    }
  }
  CumulativeWeights[(S+1), ] <- CumulativeWeights[S, ]
  
  Final.weights <- CumulativeWeights[S, ]
  Final.ratio.GORICA.weights <- Final.weights %*% t(1/Final.weights)
  diag(Final.ratio.GORICA.weights) <- 1 # If a weight is zero, then you get Inf and NaN; this way you get Inf and 1.
  
  rownames(Final.ratio.GORICA.weights) <- hypo_names
  colnames(Final.ratio.GORICA.weights) <- paste0("vs. ", hypo_names)
  
  # The prior IC weights (priorICweights) are used once, in the cumulative and 
  # final (aggregated) IC weights; not in the study-specific IC weights (as for 
  # the other input types; see the explanation in evSyn_est).
  priorICweights_study <- .evSyn_check_priorICweights_study(priorICweights_study)
  if (priorICweights_study) { # also use the prior IC weights in the study-specific IC weights
    Weights[] <- sweep(Weights, 2, priorICweights, "*")
  }
  Weights[] <- Weights / rowSums(Weights)
  
  out <- list(type             = type,
    type_ev           = type_ev,
    #hypotheses       = hypo_names,
    priorICweights = priorICweights,
    priorICweights_study = priorICweights_study,
    n_studies         = S,
    order_studies     = orderStudies,
    study_names       = study_names,
    study_weights = study_weights, #rep(1/S, S),
    #study_sample_nobs = study_sample_nobs,
    GORICA_weight_m            = Weights,
    Cumulative_GORICA_weights  = CumulativeWeights,
    Final_ratio_GORICA_weights = Final.ratio.GORICA.weights)
  
  # same order of the output elements in all evSyn functions
  out <- .evSyn_order_output(out)
  class(out) <- c("evSyn_ICweights", "evSyn")
  
  return(out)
}


# -------------------------------------------------------------------------
# GORIC(A) evidence synthesis based on the ratio of AIC or ORIC or GORIC or GORICA 
# weights or (Bayesian) posterior model probabilities
evSyn_ICratios <- function(object, ..., type_ev = c("added", "average"), 
                           hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
                           type = c("goric", "goricc", "gorica", "goricac"),
                           order_studies = c("input_order", "ascending", "descending"),
                           study_names = c(),
                           study_weights = NULL) {
  
  # arguments in '...' are not used: do not ignore them silently
  .evSyn_check_dots(list(...))
  
  if (missing(type_ev)) 
    type_ev <- "added"
  type_ev <- .evSyn_type_ev_IC(type_ev, "ratios of IC weights")
  
  if (missing(type)) 
    type <- "gorica"
  # (not case sensitive; a missing type gives the default choices)
  if (is.character(type)) type <- tolower(type)
  type <- match.arg(type)
  
  # Check the input and line up the hypotheses of the studies by name
  prep <- .evSyn_prepare_input(object, hypo_names)
  object <- prep$object
  hypo_names <- prep$hypo_names
  
  Weights <- object # Now, ratio of weights 
  S <- length(Weights)
  Weights <- do.call(rbind, Weights)
  NrHypos <- ncol(Weights)
  NrHypos_incl <- NrHypos
  # Ratios of IC weights are non-negative. A ratio of 0 (or Inf) means that 
  # the hypothesis (or the reference hypothesis) has a weight of 0 in that study.
  neg <- rowSums(Weights < 0) > 0
  if (any(neg)) {
    stop("\nrestriktor ERROR: Please check the input. The function expects ratios of IC weights, ",
         "which cannot be negative; study ", paste(which(neg), collapse = ", "), 
         " contains negative values. If the input consists of IC values or of differences in IC ",
         "values, specify input_type = \"icvalues\".", call. = FALSE)
  }
  if (any(Weights == Inf)) {
    stop("\nrestriktor ERROR: Please check the input. The ratios of IC weights contain infinite ",
         "values (study ", paste(which(rowSums(Weights == Inf) > 0), collapse = ", "), 
         "), that is, ratios versus a reference hypothesis with an IC weight of 0. Use a reference ",
         "hypothesis with a positive IC weight in every study, or use the IC weights themselves as ",
         "input (input_type = \"icweights\").", call. = FALSE)
  }
  if (all(colSums(Weights == 0) > 0)) {
    stop("\nrestriktor ERROR: Each hypothesis has a ratio of IC weights of 0 in at least one study. ",
         "Then, the aggregated IC weights cannot be determined (all hypotheses are excluded ",
         "by at least one study). Please check the input.", call. = FALSE)
  }
  
  if (is.null(hypo_names)) {
    hypo_names <- paste0("H", 1:NrHypos) 
  } else {
    if (length(hypo_names) != NrHypos) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos, " names, \n",
           "namely one for each specified hypothesis. It now consists of ", length(hypo_names), ".",
           call. = FALSE)
    }
    if (!all(is.character(hypo_names))) {
      stop("\nrestriktor ERROR: The argument 'hypo_names' should consist of ", NrHypos, " names. \n",
           "Now, (some of) the elements are not characters.",
           call. = FALSE)
    }
  }
  
  # Determine reference hypothesis -- use in output headers
  # Which hypothesis is the best, for each study
  #
  # Note that because of a previous step, each study will have at least one 1
  # (when the type of input is determined by evSyn(); not necessarily when 
  # input_type = "icratios" is specified, see below).
  # So, for each study, determine for which hypothesis/-es there is a one:
  refHypo_s <- lapply(object, function(x){unname(which(x == 1))})
  # Candidates for Href: the hypotheses with a ratio of 1 in the first study.
  # Href is the first candidate that has a ratio of 1 in all studies.
  candidates <- refHypo_s[[1]]
  # No ratio of exactly 1 in the first study (e.g., ratios versus a hypothesis 
  # that is not in the set, or rounded ratios): use the first hypothesis with 
  # positive, finite ratios in all studies (if any; otherwise, the first one) 
  # as Href. Only the mutual ratios matter for the evidence synthesis.
  if (length(candidates) == 0L) {
    usable <- which(colSums(!(is.finite(Weights) & Weights > 0)) == 0)
    candidates <- if (length(usable) > 0L) unname(usable[1]) else 1L
  }
  common <- candidates[vapply(candidates, function(h) {
    all(vapply(refHypo_s, function(x) h %in% x, logical(1)))
  }, logical(1))]
  if (length(common) > 0) {
    Href <- common[1]
  } else {
    # No hypothesis with a ratio of 1 in all studies:
    # transform the input such that all studies have the same Href, namely
    # the first candidate of the first study.
    Href <- candidates[1]
    # Href must have a positive ratio in every study (otherwise, the ratios 
    # versus Href would be infinite): if not, use the first hypothesis for 
    # which this holds (there is one, see the checks above).
    if (any(Weights[, Href] <= 0)) {
      Href <- unname(which(colSums(!(is.finite(Weights) & Weights > 0)) == 0)[1])
    }
    object <- lapply(object, function(x){x / x[Href]})
    # 'Weights' (used below) was already created from 'object' above, so it
    # must be rescaled as well; otherwise the study-specific ratios (GwRatio_m)
    # and IC differences (ICdiff_m, Cumulative_ICdiff) are not versus Href.
    Weights <- Weights / Weights[, Href]
    message("\nrestriktor Message: ", 
            if (any(lengths(refHypo_s) == 0L)) {
              "Not all studies contain a ratio of exactly 1 (i.e., the reference hypothesis is not part of the set of hypotheses, or the ratios are rounded). \n"
            } else {
              "Not all studies used the same reference hypothesis. \n"
            },
            "Now, evidence synthesis is done using Href = ", hypo_names[Href],
            " as the reference hypothesis (i.e., all ratios are now versus ", hypo_names[Href], "). \n",
            "Note that the choice for Href does not affect the ratio of final IC weights.")
  }
  # Name Href by its hypothesis name (used in the output headers)
  names(Href) <- hypo_names[Href]
  
  
  if (is.null(priorICweights)) {
    priorICweights <- rep(1/(NrHypos_incl), (NrHypos_incl))
  } else {
    # Check the values: numeric, finite, non-negative, and a positive sum.
    # The values do not need to lie in between 0 and 1 or to sum to 1, since 
    # they are rescaled below; this allows users to specify the weights in a 
    # different manner (e.g., c(2, 1, 1)).
    check_priorICweights_values(priorICweights)
    # To make it sum to 1 (if it not already did)
    if (priorICweights_need_rescaling(priorICweights)) {
      priorICweights <- priorICweights / sum(priorICweights) 
      message("\nrestriktor Message: The argument 'priorICweights' should add up to 1. It has been rescaled accordingly.")
    }
    # Check if length is number of hypotheses in the set
    if (length(priorICweights) != NrHypos_incl) {
      stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ", NrHypos_incl, " elements, \n",
           "namely one for each hypothesis including a possible failsafe hypothesis. \n", 
           "It now consists of ", length(priorICweights), " elements.",
           call. = FALSE)
    }
  }
  # # If using ratios:
  # # Note that priorICweights is now also a ratio of hypotheses weights.
  # NrHypos_incl <- NrHypos
  # if (is.null(priorICweights)) {
  #   priorICweights <- rep(1, (NrHypos_incl))
  #   # Note that priorICweights is now also a ratio of hypotheses weights.
  #   # Now all hypotheses equally likely a priori, so ratios of 1.
  # }
  # # It should have the same reference hypothesis as the ICratios do.
  # # If, then: Check is done above.
  # # Could perhaps also use weights instead of ratios...
  # # Check if length is number of hypotheses in the set
  # if (length(priorICweights) != NrHypos_incl) {
  #   stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ", NrHypos_incl, " elements, \n",
  #        "namely one for each hypothesis including a possible failsafe hypothesis. \n", 
  #        "It now consists of ", length(priorICweights), ".\n",
  #        "Note that it should contain ratios of a priori hypotheses weights, \n",
  #        "since the input consists of ratios of IC ratios; \n", 
  #        "where all should use the same reference hypothesis (leading to a ratio of 1).",
  #        call. = FALSE)
  # }
  
  # Named prior weights are linked to the hypotheses by name (not by position)
  priorICweights <- match_named_weights(priorICweights, hypo_names)

  study_weights <- .check_study_weights(study_weights, S, study_names)
  # Study weights rescaled to sum to S (used in the weighted sums below); 
  # the input study_weights themselves are not transformed.
  study_weights_S <- S * study_weights / sum(study_weights)
  
  if (missing(order_studies)) 
    order_studies <- "input_order"
  if (!is.numeric(order_studies)) {
    order_studies <- .evSyn_match_order_studies(order_studies)
  }
  
  orderStudies <- 1:S
  # Check if order of studies should be changed.
  if (is.numeric(order_studies)) {
    # User-specified numeric order vector
    .validate_order_studies(order_studies, S)
    orderStudies <- as.integer(order_studies)
    Weights <- Weights[orderStudies, , drop = FALSE]
  } else if (order_studies %in% c("ascending", "descending")) {
    # Order needs to be changed based on the overall preferred hypothesis.
    # Determine what the overall preferred hypothesis is.
    if (type_ev == "average") { 
      # average-evidence approach
      #OverallGoric <- 
      OverallWeight <- exp(colSums(log(Weights)) / S - max(colSums(log(Weights)) / S)) # log scale: no underflow
      #OverallWeight <- OverallWeight / sum(OverallWeight) # Now, ratio of weights!
      OverallPrefHypo <- which(OverallWeight == max(OverallWeight))
    } else {
      # type_ev == "added" (or when "equal", because then it is overruled to be "added")
      type_ev = "added"
      #OverallGoric <- 
      OverallWeight <- exp(colSums(log(Weights)) - max(colSums(log(Weights)))) # log scale: no underflow
      #OverallWeight <- OverallWeight / sum(OverallWeight) # Now, ratio of weights!
      OverallPrefHypo <- which(OverallWeight == max(OverallWeight))
    }
    if (order_studies == "descending") {
      decreasing = TRUE
    } else {
      decreasing = FALSE
    }
    # Order based on the study-specific IC weights of the preferred hypothesis 
    # (the ratios of IC weights, normalized per study).
    OverallPrefHypo <- .evSyn_pref_for_ordering(OverallPrefHypo, hypo_names)
    orderStudies <- order((Weights / rowSums(Weights))[,OverallPrefHypo], decreasing = decreasing)
    #
    Weights <- Weights[orderStudies, , drop = FALSE]
  }
  #
  # Set colnames
  colnames(Weights) <- hypo_names
  # The study weights are specified in the original (input) order of the 
  # studies (and are also stored in that order in the output, like 
  # study_sample_nobs). The study weights used below (study_weights_S) must 
  # follow the (possibly re-)ordered studies, so they are re-ordered here.
  study_weights_S <- study_weights_S[orderStudies]
  
  # Set rownames (after determining the order of the studies)
  study_names <- .evSyn_study_names(study_names, S, orderStudies)
  rownames(Weights) <- study_names
  
  
  sequence <- .evSyn_sequence_labels(S, type_ev)
  #
  studyspecWeights <- matrix(NA, nrow = (S), ncol = (NrHypos))
  priorICweights_study <- .evSyn_check_priorICweights_study(priorICweights_study)
  colnames(studyspecWeights) <- hypo_names
  rownames(studyspecWeights) <- study_names # study-specific (not cumulative) weights
  #
  CumulativeRatios <- matrix(NA, nrow = (S+1), ncol = (NrHypos))
  CumulativeWeights <- matrix(NA, nrow = (S+1), ncol = (NrHypos))
  CumulativeICdiff <- matrix(NA, nrow = (S+1), ncol = (NrHypos))
  colnames(CumulativeRatios) <- colnames(CumulativeWeights) <- colnames(CumulativeICdiff) <- hypo_names
  rownames(CumulativeRatios) <- rownames(CumulativeWeights) <- rownames(CumulativeICdiff) <- c(sequence, "Final")
  #
  CumulativeRatioWeights <- matrix(NA, nrow = (S+1), ncol = (NrHypos))
  colnames(CumulativeRatioWeights) <- hypo_names
  rownames(CumulativeRatioWeights) <- c(sequence, "Final")
  #
  if (type_ev == "average") { 
    # average-ev approach
    # So, if there were IC values, then average IC values.
    # Therefore, use study_weights which sum to 1.
    # Now, ratios of weights; then:
    # product of ic weight ratios with ratios to the power of corresponding study_weight
    # # Not used now (should be checked then first):
    # CumulativeRatios[1, ] <- priorICweights * Weights[1,] 
    # for (s in 2:S) {
    #   stW <- (study_weights[1:s] / sum(study_weights[1:s]))
    #   CumulativeRatios[s, ] <- priorICweights * apply(Weights[1:s,]^stW, 2, prod)
    # }
    # The difference in IC values (vs reference hypothesis) 
    # can be determined based on the ratios:
    IC_diff <- -2 * log(Weights)
    sumIC_diff <- 0
    for (s in 1:S) {
      # study-specific: without the prior IC weights (unless priorICweights_study = TRUE)
      # (log-sum-exp; a zero prior weight is handled before exp(), see ic_weights_log())
      studyspecWeights[s, ] <- ic_weights_log(IC_diff[s, ], if (priorICweights_study) priorICweights else 1)
      #
      sumIC_diff <- (sumIC_diff + IC_diff[s, ]*study_weights_S[s]) / (sum(study_weights_S[1:s])/s)
      CumulativeICdiff[s, ] <- sumIC_diff / s # take average here, not sum.
      # (log-sum-exp; a zero prior weight is handled before exp(), see ic_weights_log())
      CumulativeWeights[s, ] <- ic_weights_log(CumulativeICdiff[s, ], priorICweights)
      CumulativeRatioWeights[s, ] <- CumulativeWeights[s, ] / CumulativeWeights[s, Href] # Ratio GORIC(A) weight
      sumIC_diff <- sumIC_diff * (sum(study_weights_S[1:s])/s)
    }
  } else {
    # type_ev == "added" (or when "equal", because then it is overruled to be "added")
    # So, if there were IC values, then sum IC values.
    # Therefore, use study_weights_S which sum to S not to 1.
    # Now, ratios of weights; then:
    # product of ic weight ratios
    # # Not used now (should be checked then first):
    # CumulativeRatios[1, ] <- priorICweights * Weights[1,]
    # for (s in 2:S) {
    #   stW_s <- s*(study_weights_S[1:s] / sum(study_weights_S[1:s]))
    #   CumulativeRatios[s, ] <- priorICweights * apply(Weights[1:s,]^stW_s, 2, prod)
    # }
    # The priorICweights should here perhaps be ratios (vs ref. hypo) as well...
    # The difference in IC values (vs reference hypothesis) 
    # can be determined based on the ratios:
    IC_diff <- -2 * log(Weights)
    sumIC_diff <- 0
    for (s in 1:S) {
      # study-specific: without the prior IC weights (unless priorICweights_study = TRUE)
      # (log-sum-exp; a zero prior weight is handled before exp(), see ic_weights_log())
      studyspecWeights[s, ] <- ic_weights_log(IC_diff[s, ], if (priorICweights_study) priorICweights else 1)
      #
      sumIC_diff <- (sumIC_diff + IC_diff[s, ]*study_weights_S[s]) / (sum(study_weights_S[1:s])/s)
      CumulativeICdiff[s, ] <- sumIC_diff
      # (log-sum-exp; a zero prior weight is handled before exp(), see ic_weights_log())
      CumulativeWeights[s, ] <- ic_weights_log(CumulativeICdiff[s, ], priorICweights)
      CumulativeRatioWeights[s, ] <- CumulativeWeights[s, ] / CumulativeWeights[s, Href] # Ratio GORIC(A) weight
      sumIC_diff <- sumIC_diff * (sum(study_weights_S[1:s])/s)
    }
  }
  
  # Differences in IC values (versus Href): sum (added) or average (average), 
  # without using the study weights; the study weights are only used in the IC 
  # weights (and ratios of IC weights) calculated above.
  cumICdiff_ic <- matrix(apply(IC_diff, 2, cumsum), nrow = S)
  CumulativeICdiff[1:S, ] <- if (type_ev == "average") cumICdiff_ic / seq_len(S) else cumICdiff_ic
  
  # add final row
  CumulativeICdiff[(S+1), ] <- CumulativeICdiff[S, ] 
  CumulativeWeights[(S+1), ] <- CumulativeWeights[S, ]
  #
  CumulativeRatioWeights[(S+1), ] <- CumulativeRatioWeights[S, ]
  
  Final.weights <- CumulativeWeights[S, ]
  # The Final.weights are the ratios of weights vs the reference hypothesis
  Final.ratio.GORICA.weights <- Final.weights %*% t(1/Final.weights) 
  diag(Final.ratio.GORICA.weights) <- 1 # If a weight is zero, then you get Inf and NaN; this way you get Inf and 1.
  
  rownames(Final.ratio.GORICA.weights) <- hypo_names
  colnames(Final.ratio.GORICA.weights) <- paste0("vs. ", hypo_names)
  
  out <- list(type             = type,
    type_ev           = type_ev,
    ##hypotheses       = hypo_names,
    priorICweights = priorICweights,
    priorICweights_study = priorICweights_study,
    Href = Href, 
    n_studies         = S,
    order_studies     = orderStudies,
    study_names       = study_names,
    study_weights = study_weights, #rep(1/S, S),
    ##study_sample_nobs = study_sample_nobs,
    #GORICA_m          = IC_diff, # diff in IC values versus reference hypo
    GORICA_weight_m   = studyspecWeights, # IC weights!
    #Cumulative_GORICA = CumulativeICdiff, # cum diff in IC values versus reference hypo
    ICdiff_m    = IC_diff, # diff in IC values versus reference hypo
    GwRatio_m   = Weights, # ratio of IC weights!
    Cumulative_ratioICweights  = CumulativeRatioWeights, # cum ratios!
    Cumulative_ICdiff = CumulativeICdiff, # cum diff in IC values versus reference hypo
    Cumulative_GORICA_weights  = CumulativeWeights, # This is cum GORICA weights (so, not cum ratios!)
    Final_ratio_GORICA_weights = Final.ratio.GORICA.weights) # These are the ratios, and all versus all (as usual)
  
  # same order of the output elements in all evSyn functions
  out <- .evSyn_order_output(out)
  class(out) <- c("evSyn_ICratios", "evSyn")
  
  return(out)
}



# -------------------------------------------------------------------------
# list with goric objects
evSyn_gorica <- function(object, ..., type_ev = c("added", "equal", "average"), 
                         hypo_names = c(), priorICweights = NULL, priorICweights_study = FALSE,
                         order_studies = c("input_order", "ascending", "descending"),
                         study_names = c(),
                         study_weights = NULL,
                         CI = FALSE, CI_level = 0.95, CI_B = 1000L) {
  
  if (missing(type_ev)) 
    type_ev <- "added"
  type_ev <- match.arg(type_ev)

  # Check if all objects are of type "con_goric"
  if (!is.list(object) || inherits(object, "con_goric") || length(object) == 0L || 
      !all(vapply(object, function(x) inherits(x, "con_goric"), logical(1)))) {
    stop("\nrestriktor ERROR: the object must be a list with fitted objects from the goric() function", 
         call. = FALSE)
  }
  # Check if all objects have the same type (e.g., gorica, goric, goricc, goricac)
  object_types <- vapply(object, function(x) x$type, character(1))
  if (length(unique(object_types)) > 1) {
    stop("\nrestriktor ERROR: All goric objects must be of the same type. Found types: ",
         paste(sQuote(unique(object_types)), collapse = ", "), ".",
         call. = FALSE)
  }
  # Note: for the small-sample versions (goricc, goricac), the sample sizes are
  # not needed here, since the (small-sample) penalties are already computed 
  # per study in the goric objects (and these are used below).
  #
  # Check whether all goric objects contain the same number of hypotheses 
  # (including the safeguard), and give a message if the names of the 
  # hypotheses or the safeguards (unconstrained or complement) differ.
  nr_hypos_objects <- vapply(object, function(x) nrow(x$result), integer(1))
  if (length(unique(nr_hypos_objects)) > 1) {
    stop("\nrestriktor ERROR: All goric objects must contain the same number of hypotheses ",
         "(including the safeguard hypothesis). Found: ",
         paste0("study ", seq_along(object), ": ", nr_hypos_objects, collapse = "; "), ".",
         call. = FALSE)
  }
  # All goric objects must use the same comparison (safeguard hypothesis):
  # an unconstrained hypothesis and a complement cannot be combined.
  comparison_objects <- vapply(object, function(x) {
    if (is.null(x$comparison)) NA_character_ else as.character(x$comparison)[1]
  }, character(1))
  if (length(unique(comparison_objects)) > 1) {
    stop("\nrestriktor ERROR: All goric objects must use the same comparison (i.e., ",
         "'unconstrained', 'complement', or 'none'). Found: ",
         paste0("study ", seq_along(object), ": ", sQuote(comparison_objects), collapse = "; "), ".",
         call. = FALSE)
  }
  hypo_names_objects <- lapply(object, function(x) as.character(x$result$model))
  # If all goric objects contain the same (unique) hypothesis names, but in a
  # different order, the names determine which hypotheses belong together:
  # the hypotheses of each object are re-ordered to the order of the first
  # object (see .goric_reorder_models()). If the names differ, the evidence
  # is synthesized per position (with a message; see below).
  names_ref <- hypo_names_objects[[1]]
  same_set <- !anyDuplicated(names_ref) &&
    all(vapply(hypo_names_objects, function(nm) !anyDuplicated(nm) && setequal(nm, names_ref),
               logical(1)))
  other_order <- which(!vapply(hypo_names_objects, identical, logical(1), names_ref))
  if (same_set && length(other_order) > 0L) {
    message("\nrestriktor Message: The hypotheses are not in the same order in every goric object ",
            "(study ", paste(other_order, collapse = ", "), "). They are combined by name; the order ",
            "of the first goric object is used: ", paste(names_ref, collapse = ", "), ".")
    for (s in other_order) {
      object[[s]] <- .goric_reorder_models(object[[s]], names_ref)
    }
    hypo_names_objects <- lapply(object, function(x) as.character(x$result$model))
  }
  # Hypotheses with the same name (e.g., the default names H1, H2, ... of 
  # unnamed hypotheses) can be specified differently across the studies; 
  # this is possible (e.g., when the studies use other variables), but then 
  # it is assumed that they reflect the same underlying theory.
  hypo_text_objects <- lapply(object, function(x) {
    h <- x$hypotheses_usr
    if (is.null(h) || !all(vapply(h, is.character, logical(1)))) return(NULL)
    vapply(h, function(z) paste(gsub("\\s+", "", z), collapse = ";"), character(1))
  })
  if (!any(vapply(hypo_text_objects, is.null, logical(1))) && 
      length(unique(lengths(hypo_text_objects))) == 1L) {
    differs <- which(vapply(seq_along(hypo_text_objects[[1]]), function(j) {
      length(unique(vapply(hypo_text_objects, function(z) unname(z[j]), character(1)))) > 1L
    }, logical(1)))
    same_name <- vapply(differs, function(j) {
      length(unique(vapply(hypo_names_objects, `[`, character(1), j))) == 1L
    }, logical(1))
    differs <- differs[same_name]
    if (length(differs) > 0L) {
      message("\nrestriktor Message: The hypothesis/-es ", 
              paste(sQuote(hypo_names_objects[[1]][differs]), collapse = ", "),
              " is/are not specified in the same way in every study (e.g., study 1: ", 
              sQuote(hypo_text_objects[[1]][differs[1]]), "). It is assumed that these reflect ",
              "the same underlying theory; the evidence is synthesized per position (the first ",
              "hypotheses of all studies, the second ones, etc.).")
    }
  }
  names_differ <- !all(vapply(hypo_names_objects, identical, logical(1), hypo_names_objects[[1]]))
  if (names_differ) {
    message("\nrestriktor Message: The names of the hypotheses (and/or the safeguard ",
            "hypotheses) differ across the goric objects. Please make sure that the hypotheses ",
            "are in the same order in each study (the evidence is synthesized per position, ",
            "that is, the first hypotheses of all studies, the second ones, etc.).",
            if (length(hypo_names) == 0) paste0(" The names of the first goric object are used: ",
                                                paste(hypo_names_objects[[1]], collapse = ", "), ".") else "")
  }
  # Names of the hypotheses: by default (if 'hypo_names' is not specified), 
  # those of the first goric object (e.g., including 'unconstrained' or 
  # 'complement' for the safeguard hypothesis).
  if (length(hypo_names) == 0) {
    hypo_names <- hypo_names_objects[[1]]
  }
  
  # The penalty factor used in the goric objects (default 2); this must be 
  # the same for all objects, and it is used in the evidence synthesis as well.
  pf_objects <- vapply(object, function(x) {
    if (is.null(x$penalty_factor)) 2 else x$penalty_factor
  }, numeric(1))
  if (length(unique(pf_objects)) > 1) {
    stop("\nrestriktor ERROR: All goric objects must be based on the same penalty factor. Found: ",
         paste(unique(pf_objects), collapse = ", "), ".", call. = FALSE)
  }
  ldots <- list(...)
  if (!is.null(ldots$penalty_factor) && !isTRUE(all.equal(ldots$penalty_factor, pf_objects[1]))) {
    stop("\nrestriktor ERROR: The argument 'penalty_factor' (", ldots$penalty_factor, 
         ") differs from the penalty factor used in the goric objects (", pf_objects[1], ").",
         call. = FALSE)
  }
  ldots$penalty_factor <- NULL
  # The type (goric, goricc, gorica, or goricac) is that of the goric objects; 
  # the argument 'type' is thus not needed (and it cannot change the type).
  if ("type" %in% names(ldots)) {
    type_arg <- ldots[["type"]]
    .evSyn_check_type_arg(type_arg)
    if (!is.null(type_arg) && !identical(tolower(type_arg), tolower(object[[1]]$type))) {
      stop("\nrestriktor ERROR: The argument 'type' (", sQuote(type_arg, FALSE), 
           ") differs from the type of the goric objects (", sQuote(object[[1]]$type, FALSE), 
           "). For goric objects as input, the type is that of the goric objects; ",
           "the argument 'type' can be left out.", call. = FALSE)
    }
    ldots[["type"]] <- NULL
  }
  
  # Create a list for the evSyn_LL.list function
  conList <- list(
    type = object[[1]]$type,
    object = lapply(object, function(x) x$result$loglik),
    PT = lapply(object, function(x) x$result$penalty),
    type_ev = type_ev,
    hypo_names = hypo_names,
    priorICweights = priorICweights,
    priorICweights_study = priorICweights_study,
    order_studies = order_studies,
    study_names = study_names,
    study_weights = study_weights,
    penalty_factor = pf_objects[1]
  )
  
  # Call the evSyn_LL.list function and return the result
  result <- do.call(evSyn_LL, append(conList, ldots))
  # Add the type from the goric objects (evSyn_LL does not carry type)
  result$type <- object[[1]]$type
  # The goric objects are stored (in the input order of the studies), such 
  # that, e.g., evSyn_CI() and evSyn_forest() can use them.
  result$goric_studies <- object
  class(result) <- c(class(result), "evSyn_gorica")
  
  # Confidence intervals (CIs) for the final (aggregated) results (see .evSyn_add_CI())
  if (isTRUE(CI)) result <- .evSyn_add_CI(result, CI_level = CI_level, CI_B = CI_B)
  
  return(result)
}


evSyn_escalc <- function(data, yi_col = "yi", vi_cols = "vi", 
                         study_sample_nobs = "ni",
                         type = NULL,
                         cluster_col = c("trial", "study", "author", "authors", "Trial", "Study", "Author", "Authors"),
                         outcome_col = NULL, ...) {
  
  if (is.null(outcome_col)) {
    if ("outcome" %in% names(data)) {
      # extract_est_vcov_outcomes() then uses the column 'outcome' (see below)
      message("\nrestriktor Message: Since 'outcome_col' is null and the data contains a column ", 
              "called 'outcome', that column is used as the outcome identifier: the parameter ",
              "labels used in the hypothesis should be its values (", 
              paste(sQuote(unique(data[["outcome"]]), FALSE), collapse = ", "), ").")
    } else {
      message("\nrestriktor Message: By default (i.e., if 'outcome_col' is null), ", 
              "the function assumes that the parameter label used in the hypothesis ",
              "is 'theta' (one outcome variable).")
    }
  }
  
  results <- extract_est_vcov_outcomes(
    data = data,
    outcome_col = outcome_col,
    yi_col = yi_col,
    vi_cols = vi_cols,
    cluster_col = cluster_col,
    type = type,
    study_sample_nobs = study_sample_nobs
  )
  
  # Access the parameter estimates and vcov blocks
  yi_list <- results$yi_list
  vcov_blocks <- results$vcov_blocks
  ni_list <- results$ni_list
  
  conList <- list(
    object = yi_list,
    VCOV = vcov_blocks,
    type = type,
    study_sample_nobs = ni_list
  )
  
  # Call the evSyn_LL.list function and return the result
  result <- do.call(evSyn_est, append(conList, list(...)))
  class(result) <- c(class(result), "evSyn_escalc")
  
  return(result)
  
}
