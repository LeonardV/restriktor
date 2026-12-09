# goric() collects the messages and warnings that are given during the 
# analysis (they are still shown as usual), and stores them in the output 
# ($run_messages and $run_warnings), such that print() can repeat the 
# warnings and say how to see the messages (which are easily missed, for 
# example, in a long Rmd file). For goric() calls within a goric() call (e.g.,
# for the post-hoc analysis or add_Hc), the messages and warnings are only 
# collected by the outer call.
#
# Random numbers: goric() does not change the state of the random number 
# generator (RNG) of the user: the state is saved on entry and put back on 
# exit (see con_rng.R). Random numbers are used for the level probabilities
# (mix_weights = "boot", and pmvnorm() for more than three restrictions), for 
# the confidence intervals (CI = TRUE) and for robust linear models (the 
# starting values of the MM-estimator). The results still depend on the state 
# of the RNG at entry (or on 'seed'), so set.seed() before goric() works as 
# usual.
# goric_keep_rng() is the same function without the save/restore. It is for 
# internal use only, by functions that call goric() within their own seeded 
# simulation (benchmark(), evSyn(), evSyn_PI()): the RNG stream of those 
# simulations (and thus their results for a given seed) must not depend on 
# this convention; these functions restore the RNG state of the user 
# themselves.
goric <- function(object, ...) {
  cl <- sys.call()
  cl[[1L]] <- goric_keep_rng
  env <- parent.frame()
  # (not for a goric() call within a goric() call: the outer call restores)
  if (!isTRUE(getOption("restriktor.collecting_output"))) {
    old_rng <- con_rng_state()
    on.exit(con_rng_restore(old_rng), add = TRUE)
  }
  eval(cl, env)
}

goric_keep_rng <- function(object, ...) {
  # The methods are called from the environment of the caller of goric() 
  # (by evaluating the call there), such that parent.frame() in a method 
  # (e.g., to find the data of an arima object) is that of the user, as with
  # a direct call of UseMethod().
  cl <- sys.call()
  cl[[1L]] <- goric_dispatch
  env <- parent.frame()
  if (isTRUE(getOption("restriktor.collecting_output"))) {
    return(eval(cl, env))
  }
  old_opt <- options(restriktor.collecting_output = TRUE)
  on.exit(options(old_opt), add = TRUE)
  run_messages <- character(0)
  run_warnings <- character(0)
  res <- withCallingHandlers(
    eval(cl, env),
    message = function(m) {
      run_messages <<- c(run_messages, trimws(conditionMessage(m)))
    },
    warning = function(w) {
      run_warnings <<- c(run_warnings, trimws(conditionMessage(w)))
    })
  if (inherits(res, "con_goric")) {
    res$run_messages <- run_messages
    res$run_warnings <- run_warnings
  }
  res
}

goric_dispatch <- function(object, ...) { UseMethod("goric") }


goric.default <- function(object, ..., hypotheses = NULL,
                          comparison = NULL, type = "goric",
                          VCOV = NULL, sample_nobs = NULL,
                          penalty_factor = 2,
                          Heq = FALSE,
                          add_Hc = NULL,
                          check_add_Hc = TRUE, # set to FALSE only from within goric_benchmark.R / goric_benchmark_utilities.R.
                          priorICweights = NULL,
                          nr_nuis_param = NULL,
                          posthoc = TRUE, # best hypothesis vs its complement; see goric_posthoc()
                          CI = FALSE, CI_level = 0.95, CI_B = 1000L,
                          control = list(), debug = FALSE) {

  # Was 'posthoc' specified by the user (or is the default used)? With the
  # default, the post-hoc analysis is skipped silently when not applicable;
  # when the user specified posthoc = TRUE, the reason is reported instead.
  posthoc_specified <- !missing(posthoc)

  if (is.null(hypotheses) || !is.list(hypotheses)) {
    stop(paste("\nrestriktor ERROR: The 'hypotheses' argument is missing or not a list.",
         "Please make sure to provide a valid set of hypotheses, for example, hypotheses =",
         "list(h1 = 'x1 > x2 > x3', h2 = 'x1 > x2 < x3')."), call. = FALSE)
  } 
  
  if (!is.numeric(penalty_factor) || length(penalty_factor) != 1L || is.na(penalty_factor) || penalty_factor < 0) {
    stop("\nrestriktor ERROR: the penalty factor must be a single number >= 0.", call. = FALSE)
  }

  if (!is.logical(posthoc) || length(posthoc) != 1L || is.na(posthoc)) {
    stop("\nrestriktor ERROR: the argument 'posthoc' must be TRUE or FALSE.", call. = FALSE)
  }

  # Heq kan uit benchmarks komen met hypotheses$Heq al aanwezig. Staat altijd als eerste.
  # (matched by its exact name; '$' would also match, e.g., 'Heq2')
  if (isTRUE(Heq) && "Heq" %in% names(hypotheses)) {
    hypotheses <- hypotheses[names(hypotheses) != "Heq"]
  }
  if (length(hypotheses) == 0L) {
    stop("\nrestriktor ERROR: The 'hypotheses' argument does not contain any hypothesis.",
         call. = FALSE)
  }
  # The names of the hypotheses identify the rows of the results (and are 
  # used to select hypotheses, e.g., in add_Hc and in named priorICweights), 
  # so they should be unique.
  dup_names <- names(hypotheses)[duplicated(names(hypotheses)) & 
                                   !is.na(names(hypotheses)) & names(hypotheses) != ""]
  if (length(dup_names) > 0L) {
    stop("\nrestriktor ERROR: The names of the hypotheses should be unique. ",
         "The following name(s) are used more than once: ",
         paste(sQuote(unique(dup_names)), collapse = ", "), ".", call. = FALSE)
  }
  # The arguments for the confidence intervals are checked here (so, before
  # the analysis is run) and not only in goric_CI(), whose errors are turned 
  # into a message below.
  if (!is.logical(CI) || length(CI) != 1L || is.na(CI)) {
    stop("\nrestriktor ERROR: the argument 'CI' must be TRUE or FALSE.", call. = FALSE)
  }
  if (isTRUE(CI)) {
    goric_CI_check_level(CI_level, name = "CI_level")
    goric_CI_check_count(CI_B, name = "CI_B")
  }
  # 'Heq', 'complement' and 'unconstrained' are the names of the hypotheses
  # that goric() adds to the set itself (and, with add_Hc, 'Complement of
  # <name>'); these cannot be used as names of the specified hypotheses.
  reserved_names <- c("Heq", "complement", "unconstrained")
  if (!is.null(add_Hc)) {
    reserved_names <- c(reserved_names, paste0("Complement of ", names(hypotheses)))
  }
  if (any(names(hypotheses) %in% reserved_names)) {
    stop("\nrestriktor ERROR: The hypothesis name(s) ",
         paste(sQuote(intersect(names(hypotheses), reserved_names)), collapse = ", "),
         " cannot be used: the names 'Heq', 'complement', and 'unconstrained' ",
         "(and, when using add_Hc, 'Complement of <name>') are reserved for the ",
         "hypotheses that goric() adds to the set. Please rename the hypothesis/-es.",
         call. = FALSE)
  }
  
  num_hypotheses <- length(hypotheses)

  # A numeric matrix of estimates (e.g., coefficients of a multivariate 
  # model) is turned into a named vector, since the names are needed in the
  # hypotheses: the names are taken from the row names of VCOV (if 
  # available), otherwise they are made from the row and column names of the
  # matrix (as 'row.column', in the same order as as.vector()).
  if (is.matrix(object) && is.numeric(object)) {
    est_vec <- as.vector(object)
    vcov_names <- if (!is.null(VCOV)) rownames(as.matrix(VCOV)) else NULL
    if (!is.null(vcov_names) && length(vcov_names) == length(est_vec)) {
      names(est_vec) <- vcov_names
    } else if (!is.null(rownames(object)) && !is.null(colnames(object))) {
      names(est_vec) <- paste0(rep(rownames(object), times = ncol(object)), ".",
                               rep(colnames(object), each = nrow(object)))
    } else {
      stop("\nrestriktor ERROR: The estimates are a matrix without (row and column) names, ",
           "and VCOV has no row names. Please provide a named vector of estimates.",
           call. = FALSE)
    }
    message("\nrestriktor Message: The matrix of estimates has been converted into a vector, ",
            "with names: ", paste(names(est_vec), collapse = ", "), ". ",
            "Use these names when specifying hypotheses.")
    object <- est_vec
  }
  
  # An unnamed numeric vector of estimates gets the row names of VCOV (if 
  # available) or the names V1, V2, ..., since the names are needed in the 
  # hypotheses.
  if (is.numeric(object) && !is.matrix(object) && is.null(names(object))) {
    vcov_names <- if (!is.null(VCOV)) rownames(as.matrix(VCOV)) else NULL
    if (!is.null(vcov_names) && length(vcov_names) == length(object)) {
      names(object) <- vcov_names
    } else {
      names(object) <- paste0("V", seq_along(object))
    }
    message("\nrestriktor Message: The vector of estimates has no names; ",
            "the names ", paste(names(object), collapse = ", "), " are used. ",
            "Use these names when specifying hypotheses.")
  }

  # estimates as input: these should be finite numbers
  if (is.numeric(object) && any(!is.finite(object))) {
    bad <- which(!is.finite(object))
    stop("\nrestriktor ERROR: The estimates contain missing (NA/NaN) or infinite ",
         "values (", paste(sQuote(names(object)[bad]), collapse = ", "), "). ",
         "Please provide finite estimates (and the corresponding covariance matrix).",
         call. = FALSE)
  }

  # The input needed to re-run goric() for a (sub)set of these hypotheses,
  # as done by goric_posthoc() (the best hypothesis versus its complement).
  # For a fitted model (e.g., lm), the object itself is not stored again,
  # since it is already available as ans$model.org.
  rerun_args <- list(object = if (is.numeric(object)) object else NULL,
                     hypotheses = hypotheses, VCOV = VCOV,
                     sample_nobs = sample_nobs, nr_nuis_param = nr_nuis_param,
                     control = control, ldots = list(...))

  # add_Hc combines the user-specified hypotheses (compared among
  # themselves) with the complement of one of them (by default the first,
  # or whichever is given via add_Hc) in place of the usual implicit
  # unconstrained safeguard; see goric_add_complement() in
  # goric_add_hc.R. The user-supplied priorICweights (if any) are meant
  # for that final, combined (num_hypotheses + 1)-hypothesis set, not for
  # this function's own per-hypothesis run below, so they are stashed
  # here and applied only at combination time; the per-hypothesis run
  # below uses its own natural default instead.
  priorICweights_add_Hc <- NULL
  if (!is.null(add_Hc)) {
    if (!is.null(priorICweights)) {
      # a matrix with one row or one column is used as a vector
      priorICweights <- priorICweights_as_vector(priorICweights)
      # check the values already here, so before the (possibly long) runs below
      check_priorICweights_values(priorICweights)
    }
    priorICweights_add_Hc <- priorICweights
    priorICweights <- NULL
  }

  # Set default comparison if needed
  if (is.null(comparison)) {
    if (num_hypotheses == 1) {
      comparison <- "complement"
    } else {
      comparison <- "unconstrained"
    }
  }
  
  if (!is.null(comparison)) {
    comparison <- tolower(comparison)
  }
  
  comparison <- match.arg(comparison, c("unconstrained", "complement", "none"))
  
  # one hypothesis without a failsafe: its weight is 1 by definition, so the
  # result says nothing about the support for the hypothesis
  if (comparison == "none" && num_hypotheses == 1L) {
    message("\nrestriktor Message: Only one hypothesis is specified and comparison = ",
            "'none'. Its weight is then 1 by definition, which says nothing about ",
            "the support for this hypothesis. Specify at least one other ",
            "hypothesis or a failsafe (comparison = 'complement' or ",
            "'unconstrained').")
  }
  
    # complement met meerdere hypotheses => forceren naar unconstrained
  if (comparison == "complement" && num_hypotheses > 1L) {
    warning("\nrestriktor WARNING: More than one hypothesis provided. Therefore, 'comparison' set to 'unconstrained'.",
            call. = FALSE)
    comparison <- "unconstrained"
  }
  
  # Heq alleen zinvol bij complement; anders negeren
  if (comparison %in% c("unconstrained", "none") && isTRUE(Heq)) {
    warning(paste(
      "\nrestriktor WARNING: The 'Heq' argument is ignored.",
      "The 'Heq' option is only valid when the order-restricted hypothesis is compared to its complement."
    ), call. = FALSE)
    Heq <- FALSE
  }
  
  # Heq validatie
  if (isTRUE(Heq) && num_hypotheses > 1L) {
    stop(paste0(
      "\nrestriktor ERROR: Heq = TRUE is only allowed when there is one order-restricted hypothesis. ",
      "Now, there are ", num_hypotheses, " order-restricted hypotheses."
    ), call. = FALSE)
  }
  
  # The equality-restricted version (Heq) of the hypothesis; see
  # goric_heq_constraints() (goric_utilities.R). It gives an error for a
  # range restriction (e.g., 'a > 0; a < 2'), for which there is no equality
  # version, and NULL when the hypothesis contains no inequality
  # restrictions (then, Heq would be the hypothesis itself). A hypothesis
  # specified as a constraint matrix is supported as well.
  if (num_hypotheses == 1L && isTRUE(Heq) && comparison == "complement") {
    Hceq <- goric_heq_constraints(object, hypotheses[[1]])
    if (is.null(Hceq)) {
      message("\nrestriktor Message: The 'Heq' argument is ignored. The hypothesis ",
              "contains no inequality restrictions (after removing redundant ones), ",
              "so its equality-restricted version (Heq) would be identical to the ",
              "hypothesis itself.")
      Heq <- FALSE
    } else {
      hypotheses <- append(list(Heq = Hceq), hypotheses)
    }
  }

  NrHypos_incl <- num_hypotheses
  if (comparison %in% c("unconstrained", "complement")) {
    NrHypos_incl <- NrHypos_incl + 1
  }
  if (isTRUE(Heq)) {
    NrHypos_incl <- NrHypos_incl + 1 # nl, also Heq itself
  }
  # Names of the hypotheses in the set, in the order of the results (unnamed
  # hypotheses are called H1, H2, ...; see 'objectnames' below).
  hypo_names_set <- names(hypotheses)
  if (is.null(hypo_names_set)) hypo_names_set <- rep("", length(hypotheses))
  if (isTRUE(Heq)) hypo_names_set <- hypo_names_set[-1] # Heq is the first one
  hypo_names_set[hypo_names_set == ""] <- paste0("H", which(hypo_names_set == ""))
  model_names_set <- c(if (isTRUE(Heq)) "Heq", hypo_names_set,
                       if (comparison %in% c("unconstrained", "complement")) comparison)
  
  if (is.null(priorICweights)) {
    priorICweights <- rep(1/(NrHypos_incl), (NrHypos_incl))
  } else {
    # a matrix with one row or one column is used as a vector
    priorICweights <- priorICweights_as_vector(priorICweights)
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
      if (isTRUE(Heq)) {
        stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ", NrHypos_incl, " elements, \n",
             "namely one for Heq, one for the informative hypothesis, and one for its complement. \n", 
             "It now consists of ", length(priorICweights), " elements.",
             call. = FALSE)
      } else if (comparison %in% c("unconstrained", "complement") ) {
      stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ", NrHypos_incl, " elements, \n",
           "namely one for each informative hypothesis and a failsafe hypothesis. \n", 
           "It now consists of ", length(priorICweights), " elements.",
           call. = FALSE)
      } else if (comparison %in% c("none") ) {
        stop("\nrestriktor ERROR: The argument 'priorICweights' should consist of ", NrHypos_incl, " elements, \n",
             "namely one for each informative hypothesis. \n", 
             "It now consists of ", length(priorICweights), " elements.",
             call. = FALSE)
      }
    }
    # Named prior weights are linked to the hypotheses by name (not by
    # position); see match_named_weights() (goric_utilities.R). The failsafe
    # hypothesis can be called 'complement' or 'unconstrained'.
    priorICweights <- match_named_weights(priorICweights, model_names_set,
                                          failsafe = if (comparison == "none") NULL else comparison)
  }
  
  
  if (!is.null(VCOV)) {
    # check if scalar
    if (length(VCOV) == 1) VCOV <- as.matrix(VCOV)
    # check if matrix and whether p times p matrix
    if (!is.matrix(VCOV)) VCOV <- as.matrix(VCOV)
    if (dim(VCOV)[1] != dim(VCOV)[2]) {
      stop(paste("\nrestriktor ERROR: The covariance matrix (VCOV) should be a square matrix."), call. = FALSE)
    }
    if (inherits(VCOV, "dpoMatrix")) VCOV <- as.matrix(VCOV)
    if (!is.numeric(VCOV)) {
      stop("\nrestriktor ERROR: The covariance matrix (VCOV) should be numeric.",
           call. = FALSE)
    }
    if (any(is.na(VCOV))) {
      stop(paste("\nrestriktor ERROR: The covariance matrix (VCOV) contains NA or NaN values.", 
           "Please check your data or model specification."), call. = FALSE)
    }
    if (any(is.infinite(VCOV))) {
      stop("\nrestriktor ERROR: The covariance matrix (VCOV) contains infinite values. ",
           "Please check your data or model specification.", call. = FALSE)
    }
    # estimates as input: one row and column of VCOV per estimate
    if (is.numeric(object) && nrow(VCOV) != length(object)) {
      stop("\nrestriktor ERROR: The dimensions of the covariance matrix (VCOV; ", 
           nrow(VCOV), " x ", ncol(VCOV), ") do not match the number of estimates (", 
           length(object), ").", call. = FALSE)
    }
    # Check if VCOV singular (or if scalar, then not 0; is included in check).
    # The check is done on the correlation scale (the variances are scaled to
    # 1), such that it does not depend on the scale of the parameters: a 
    # valid VCOV with very small variances, or with variances of very 
    # different sizes (e.g., slopes of predictors measured in counts next to 
    # an intercept), is not (near-)singular.
    var_est <- diag(VCOV)
    if (any(var_est < 0)) {
      stop("\nrestriktor ERROR: VCOV is not positive (semi-)definite ", 
           "(i.e., negative variances are detected).\n",
           "Please check whether the supplied VCOV is a valid covariance matrix.",
        call. = FALSE
      )
    }
    if (all(var_est > 0)) {
      sd_est <- sqrt(var_est)
      ev <- eigen(VCOV / tcrossprod(sd_est), symmetric = TRUE, only.values = TRUE)$values
    } else {
      # a variance of 0: singular (reported below)
      ev <- eigen(VCOV, symmetric = TRUE, only.values = TRUE)$values
      ev[which.min(ev)] <- min(ev, 0)
    }
    tol_sing <- max(abs(ev)) * 1e-12   # for (near-)singular
    tol_pd   <- max(abs(ev)) * 1e-12   # for negative eigenvalues
  
    if (min(ev) < -tol_pd) {
      stop("\nrestriktor ERROR: VCOV is not positive (semi-)definite ", 
           "(i.e., negative eigenvalues are detected).\n",
           "Please check whether the supplied VCOV is a valid covariance matrix.",
        call. = FALSE
      )
    }
    
    if (min(ev) <= tol_sing) {
      msg <- c(
        "\nrestriktor ERROR: The covariance matrix of the estimates (VCOV) is ",
        "(near-)singular. Probably, a parameter is included using two different ",
        "names/labels in the hypothesis/-es."
      )

      class_org <- attr(object, "class_org", exact = TRUE)
      if (identical(class_org, "lavaan")) { 
        msg <- c(msg, 
                 "In a lavaan model, one could have included, for example, the labeled parameter ", 
                 "'c' and the defined parameter 'direct', where 'direct := c'."
        )
      }
      stop(paste(msg, collapse = "\n"), call. = FALSE)
    }
    # VCOV with row and column names that are the names of the estimates, but
    # in another order: put it in the order of the estimates (otherwise, it
    # would be used by position).
    if (is.numeric(object) && !is.null(names(object)) && !is.null(rownames(VCOV)) &&
        identical(rownames(VCOV), colnames(VCOV)) && !anyDuplicated(names(object)) &&
        length(object) == nrow(VCOV) && setequal(rownames(VCOV), names(object)) &&
        !identical(rownames(VCOV), names(object))) {
      VCOV <- VCOV[names(object), names(object), drop = FALSE]
    }
    # VCOV with names that (partly) differ from those of the estimates: the
    # (co)variances are used by position, which may be for the wrong
    # parameters; hence, a warning (it is repeated by print()). Not an error:
    # renaming the estimates only (e.g., names(est) <- c("x1", "x2") after
    # coef()) is common and then correct.
    if (is.numeric(object) && !is.null(names(object)) && all(names(object) != "") &&
        (!is.null(rownames(VCOV)) || !is.null(colnames(VCOV)))) {
      vc_names <- list(rows = rownames(VCOV), columns = colnames(VCOV))
      vc_names <- vc_names[!vapply(vc_names, is.null, logical(1))]
      bad <- vapply(vc_names, function(nm) !identical(as.character(nm), names(object)),
                    logical(1))
      if (any(bad)) {
        nm <- vc_names[[which(bad)[1]]]
        warning("\nrestriktor WARNING: the ", names(vc_names)[which(bad)[1]], " of 'VCOV' have ",
             "other names than the estimates; VCOV is used by position (in the order of ",
             "the estimates). ",
             if (length(setdiff(names(object), nm))) paste0("Not in VCOV: ",
               paste(sQuote(setdiff(names(object), nm)), collapse = ", "), ". "),
             if (length(setdiff(nm, names(object)))) paste0("Not in the estimates: ",
               paste(sQuote(setdiff(nm, names(object))), collapse = ", "), ". "),
             "Please check that this is correct; to avoid this warning, give VCOV the ",
             "names of the estimates (in any order) or remove its names.", call. = FALSE)
      }
    }
  }

  ldots <- list(...)
  # the arguments 'parallel', 'ncpus' and 'cl' have been removed (warning)
  ldots <- con_removed_parallel_args(ldots)
  
  if (length(ldots) && (is.null(names(ldots)) || any(names(ldots) == ""))) {
    stop("\nrestriktor ERROR: All arguments in ... must be named.", call. = FALSE)
  }
  
  # missing = "fiml" is passed through to restriktor(); other missing-data
  # methods are handled before goric.default is reached
  fiml_missing <- is.character(ldots$missing) && length(ldots$missing) == 1L &&
    !is.na(ldots$missing) && tolower(ldots$missing) == "fiml"
  if (!fiml_missing) {
    ldots$missing <- NULL
  }
  ldots$control <- control

  # which arguments are allowed in '...' (the formal arguments of 
  # goric.default(), e.g., 'hypotheses' and 'VCOV', cannot end up in '...')
  allowed <- c(
    "B","mix_weights","seed","control","verbose",
    "auxiliary",
    "missing","lower","upper","algorithm","burn.in.samples","start.values","thinning",
    #
    # 'se' is set internally (ldots$se <- "none", standard errors are not
    # needed) and can be passed on in internal goric() calls, so it must be allowed
    "se"
  )
  
  unknown <- setdiff(names(ldots), allowed)
  if (length(unknown)) {
    stop("\nrestriktor ERROR: Unknown argument(s): ", paste(unknown, collapse = ", "), 
         ".", call. = FALSE)
  }

  # mix_weights = "none" (no level probabilities) cannot be used in goric(): 
  # the penalty term values are based on the level probabilities.
  if (!is.null(ldots$mix_weights)) {
    if (!is.character(ldots$mix_weights) || length(ldots$mix_weights) != 1L ||
        is.na(ldots$mix_weights) || !(ldots$mix_weights %in% c("pmvnorm", "boot"))) {
      stop("\nrestriktor ERROR: the argument 'mix_weights' should be \"pmvnorm\" ",
           "(default) or \"boot\". The level probabilities (chi-bar-square weights) ",
           "are needed for the penalty term values, so mix_weights = \"none\" ",
           "cannot be used in goric().", call. = FALSE)
    }
  }
  
  if (any(c("lower", "upper", "algorithm", "burn.in.samples", "start.values", 
            "thinning") %in% names(ldots))) {
    ldots$mix_weights <- "boot"
  }

  constraints <- hypotheses
  type <- check_goric_type(type)
  

  # add_Hc validation
  # add_Hc: one whole number in between 1 and the number of hypotheses, or
  # the name of one of the hypotheses (unnamed hypotheses are called H1, 
  # H2, ...; see 'hypo_names_set' above).
  if (!is.null(add_Hc)) {
    if (num_hypotheses < 2) {
      stop(paste0(
        "\nrestriktor ERROR: The argument add_Hc requires at least two specified ",
        "hypotheses (it adds the complement of one of them to the comparison of ",
        "the hypotheses themselves). With a single hypothesis, use the default ",
        "comparison = 'complement' instead."
      ), call. = FALSE)
    }
    add_Hc_ok <- length(add_Hc) == 1L && !is.na(add_Hc) &&
      ((is.numeric(add_Hc) && is.finite(add_Hc) && add_Hc == round(add_Hc) &&
          add_Hc >= 1 && add_Hc <= num_hypotheses) ||
         (is.character(add_Hc) && add_Hc %in% hypo_names_set))
    if (!add_Hc_ok) {
      stop(paste0(
        "\nrestriktor ERROR: The argument add_Hc should be one number or one name ",
        "denoting one of the specified hypotheses. ",
        "It should thus either be a whole number between 1 and ", num_hypotheses,
        " or one of the following names: ", 
        paste(sQuote(hypo_names_set), collapse = ", "), ". ",
        "Now, it is: ", paste(deparse(add_Hc), collapse = " "), "."
      ), call. = FALSE)
    }
  }


  conChar <- vapply(constraints, function(x) inherits(x, "character"), logical(1))
  isConChar <- all(conChar)
  
# -------------------------------------------------------------------------
  # create output list
  ans <- list()
  
  # number of nuisance parameters (only needed for type = "goricac" when
  # estimates are the input; for a fitted model it is derived from the model).
  # Internally (e.g., from benchmark()), it may carry the number of response
  # variables of an mlm as attribute "n_resp".
  if (!is.null(nr_nuis_param)) {
    if (!is.numeric(nr_nuis_param) || length(nr_nuis_param) != 1L ||
        is.na(nr_nuis_param) || nr_nuis_param < 0) {
      stop("\nrestriktor ERROR: 'nr_nuis_param' must be a single number >= 0.",
           call. = FALSE)
    }
  }
  nr_nuis_n_resp <- attr(nr_nuis_param, "n_resp")
  if (is.null(nr_nuis_n_resp)) nr_nuis_n_resp <- 1L
  
  object_class <- class(object)
  
  if (any(object_class %in% c("aov","lm","rlm","glm","mlm")) && isConChar) { 
    # mlm (multivariate lm): the coefficient matrix is turned into a named
    # vector where needed (see mlm_coef_vector()), with the names of
    # vcov(object) and ':' replaced by '.' (e.g., 'y1.x1', 'y1..Intercept.');
    # the log-likelihood is computed with con_loglik_lm() (see
    # loglik_unrestr_lm()), and the penalties count the q(q+1)/2 residual
    # (co)variances (see penalty_goric()).
    
    
    goric_check_loglik_available(object, type)
    
    # standard errors are not needed
    ldots$se <- "none"
    
    # the mixing-weights (LPs) are computed differently for object with class goric,
    # then for objects of class restriktor. In case of range restrictions 
    # (e.g., 0 < x < 1), the restrictions are treated as equality constraints for
    # computing PT. 
    # 
    class(object) <- append(class(object), "goric")
    
    # fit restriktor object for each hypothesis
    conList <- lapply(seq_along(constraints), function(i) {
      constraint <- constraints[[i]]
      CALL.restr <- append(list(object      = object, 
                                constraints = constraint), ldots)
      fit_hypothesis(names(constraints)[i], "restriktor", CALL.restr)
    })
    names(conList) <- names(constraints)
    # compute summary for each restriktor object. 
    isSummary <- lapply(conList, function(x) summary(x, 
                                                     goric          = type,
                                                     sample.nobs    = sample_nobs,
                                                     penalty_factor = penalty_factor,
                                                     priorICweights = priorICweights))
    
    PT_Amat <- lapply(isSummary, function(x) x$PT_Amat)
    PT_meq  <- lapply(isSummary, function(x) x$PT_meq)
    
    for (lnames in names(conList)) {
      conList[[lnames]]$PT_Amat <- PT_Amat[[lnames]]
      conList[[lnames]]$PT_meq <- PT_meq[[lnames]]
    }
    
    ans$hypotheses_usr <- lapply(conList, function(x) x$CON$constraints)
    ans$model.org <- object # add unrestricted object to output
    if (fiml_missing) {
      # FIML sample size and coefficient covariance matrix
      if (is.null(sample_nobs)) {
        sample_nobs <- conList[[1]]$fiml$N
      }
      VCOV <- conList[[1]]$Sigma
    } else {
      if (is.null(sample_nobs)) {
        sample_nobs <- nrow(model.frame(object)) # This is sample size N, not group sizes
      }
      VCOV <- VCOV.unbiased(ans$model.org, sample_nobs) # unrestricted VCOV + check sample_nobs
      # The penalties (of the hypotheses, see summary.restriktor(), and of the
      # unconstrained hypothesis and the complement) use the specified 
      # sample_nobs, if any (group sizes are summed), and otherwise the sample 
      # size of the fitted model; the covariance matrix is based on the model.
      sample_nobs <- sum(sample_nobs)
    }
    idx <- length(conList)
    objectnames <- vector("character", idx)
  } else if (any(object_class %in% c("aov","lm","rlm","glm","mlm")) && !isConChar) {
    # tolower names Amat and rhs
    for (i in seq_along(constraints)) { 
      names(constraints[[i]]) <- tolower(names(constraints[[i]])) 
      if (any(!names(constraints[[i]]) %in% c("constraints", "rhs", "neq"))) { 
        stop("\nrestriktor ERROR: The list objects must be named 'constraints', 'rhs' and 'neq', e.g.:
              h1 <- list(constraints = c(0,1,0))
              h2 <- list(constraints = rbind(c(0,1,0), c(0,0,1)), rhs = c(0.5, 1), neq = 0)
              hypotheses = list(H1 = h1, H2 = h2).", 
             call. = FALSE)
      }
    }
    goric_check_loglik_available(object, type)
    # standard errors are not needed
    ldots$se <- "none"
    class(object) <- append(class(object), "goric")
    # fit restriktor object for each hypothesis
    conList <- lapply(seq_along(constraints), function(i) {
      constraint <- constraints[[i]]
      CALL.restr <- append(list(object      = object,
                                constraints = constraint$constraints,
                                rhs         = constraint$rhs,
                                neq         = constraint$neq), ldots)
      fit_hypothesis(names(constraints)[i], "restriktor", CALL.restr)
    })
    
    names(conList) <- names(constraints)
    # compute symmary for each restriktor object. Here is the goric value 
    # computed. Note: not the gorica value
    isSummary <- lapply(conList, function(x) summary(x, 
                                                     goric          = type,
                                                     sample.nobs    = sample_nobs,
                                                     penalty_factor = penalty_factor,
                                                     priorICweights   = priorICweights))
    
    PT_Amat <- lapply(isSummary, function(x) x$PT_Amat)
    PT_meq  <- lapply(isSummary, function(x) x$PT_meq)
    
    for (lnames in names(conList)) {
      conList[[lnames]]$PT_Amat <- PT_Amat[[lnames]]
      conList[[lnames]]$PT_meq <- PT_meq[[lnames]]
    }
    
    ans$model.org <- object # add unrestricted object to output
    if (fiml_missing) {
      # FIML sample size and coefficient covariance matrix
      if (is.null(sample_nobs)) {
        sample_nobs <- conList[[1]]$fiml$N
      }
      VCOV <- conList[[1]]$Sigma
    } else {
      if (is.null(sample_nobs)) {
        sample_nobs <- nrow(model.frame(object)) # This is sample size N, not group sizes
      }
      VCOV <- VCOV.unbiased(ans$model.org, sample_nobs) # unrestricted VCOV + check sample_nobs
      # The penalties (of the hypotheses, see summary.restriktor(), and of the
      # unconstrained hypothesis and the complement) use the specified 
      # sample_nobs, if any (group sizes are summed), and otherwise the sample 
      # size of the fitted model; the covariance matrix is based on the model.
      sample_nobs <- sum(sample_nobs)
    }
    idx <- length(conList)
    objectnames <- vector("character", idx)
    #CALL$object <- NULL
  } else if ("numeric" %in% object_class && isConChar) {
    
    # (type = 'goricc' is only possible here when goric.default() is called
    # directly; goric() uses the GORICAC for estimates as input)
    if (is.null(sample_nobs) && type %in% c("goricc", "goricac")) {
      stop(paste0("\nrestriktor ERROR: the argument sample_nobs is not found, ",
                  "which is needed when type = '", type, "'."), call. = FALSE)
    } else if (type %in% c("goricc", "goricac")) {
      sample_nobs <- check_sample_nobs(sample_nobs) # take sum in case of group sizes
    }
    if (is.null(nr_nuis_param) && type %in% c("goricac")) {
      stop(paste("\nrestriktor ERROR: the argument nr_nuis_param is not found,",
                 "which is needed when type = 'goricac' and estimates (and their",
                 "covariance matrix) are the input. It is the number of nuisance",
                 "parameters: the parameters in the model that are not in the",
                 "estimate vector (e.g., the residual variance, other variance",
                 "components, or regression coefficients that are not included)."),
           call. = FALSE)
    }
    
    # fit restriktor object for each hypothesis
    conList <- lapply(seq_along(constraints), function(i) {
      constraint <- constraints[[i]]
      CALL.restr <- append(list(object      = object, 
                                constraints = constraint,
                                VCOV        = as.matrix(VCOV)), 
                                ldots)
      fit_hypothesis(names(constraints)[i], "con_gorica_est", CALL.restr)
    })
    
    names(conList) <- names(constraints)
    
    ans$hypotheses_usr <- lapply(conList, function(x) x$CON$constraints)
    
    isSummary <- lapply(conList, function(x) summary(x, 
                                                     type           = type,
                                                     sample.nobs    = sample_nobs,
                                                     penalty_factor = penalty_factor,
                                                     priorICweights   = priorICweights,
                                                     nr_nuis_param  = as.vector(nr_nuis_param),
                                                     n_resp         = nr_nuis_n_resp)) 
  } else if ("numeric" %in% object_class && !isConChar) {
    
    # (type = 'goricc' is only possible here when goric.default() is called
    # directly; goric() uses the GORICAC for estimates as input)
    if (is.null(sample_nobs) && type %in% c("goricc", "goricac")) {
      stop(paste0("\nrestriktor ERROR: the argument sample_nobs is not found, ",
                  "which is needed when type = '", type, "'."), call. = FALSE)
    } else if (type %in% c("goricc", "goricac")) {
      sample_nobs <- check_sample_nobs(sample_nobs) # take sum in case of group sizes
    }
    if (is.null(nr_nuis_param) && type %in% c("goricac")) {
      stop(paste("\nrestriktor ERROR: the argument nr_nuis_param is not found,",
                 "which is needed when type = 'goricac' and estimates (and their",
                 "covariance matrix) are the input. It is the number of nuisance",
                 "parameters: the parameters in the model that are not in the",
                 "estimate vector (e.g., the residual variance, other variance",
                 "components, or regression coefficients that are not included)."),
           call. = FALSE)
    }
    
    # tolower names Amat and rhs
    #
    # 'wt_bar_cache' is an optional 4th field (not required, and not set by
    # a normal user-supplied hypothesis list): it is how
    # precompute_hypos_for_simulation() (goric_benchmark_utilities.R) passes
    # a previously-computed PT_Amat/PT_meq/wt.bar through to con_gorica_est()
    # below, so a benchmark() simulation draw can skip recomputing them from
    # scratch. See the comment on the 'precomputed_PT' argument of
    # con_gorica_est() (gorica_est.R) for why this is safe.
    for (i in seq_along(constraints)) {
      names(constraints[[i]]) <- tolower(names(constraints[[i]]))
      if (any(!names(constraints[[i]]) %in% c("constraints", "rhs", "neq", "wt_bar_cache"))) {
        stop("\nrestriktor ERROR: The list objects must be named 'constraints', 'rhs' and 'neq', e.g.:
              h1 <- list(constraints = c(0,1,0))
              h2 <- list(constraints = rbind(c(0,1,0), c(0,0,1)), rhs = c(0.5, 1), neq = 0)
              hypotheses = list(H1 = h1, H2 = h2).",
             call. = FALSE)
      }
    }
    conList <- lapply(seq_along(constraints), function(i) {
      constraint <- constraints[[i]]
      CALL.restr <- append(list(object         = object,
                                VCOV           = as.matrix(VCOV),
                                constraints    = constraint$constraints,
                                rhs            = constraint$rhs,
                                neq            = constraint$neq,
                                precomputed_PT = constraint$wt_bar_cache), ldots)
      fit_hypothesis(names(constraints)[i], "con_gorica_est", CALL.restr)
    })
    names(conList) <- names(constraints)
    
    isSummary <- lapply(conList, function(x) summary(x, 
                                                     type           = type,
                                                     sample.nobs    = sample_nobs,
                                                     penalty_factor = penalty_factor,
                                                     priorICweights   = priorICweights,
                                                     nr_nuis_param  = as.vector(nr_nuis_param),
                                                     n_resp         = nr_nuis_n_resp)) 
  } else {
    stop("\nrestriktor ERROR: I don't know how to handle an object of class ", paste0(class(object)[1]),
         call. = FALSE)
  }

  
  ## add objectnames if not available
  # constraints must be a list
  if (!is.list(constraints)) {
    constraints <- list(constraints)
  }
  
  objectnames <- names(constraints) 
  # constraints are inherited
  if (any(is.null(names(constraints)))) {  
    objectnames <- paste0("H", seq_len(length(constraints)))
  } else if (any(names(constraints) == "")) {
    if (Heq) {
      objectnames <- ifelse(names(constraints) == "", paste0("H", seq_along(names(constraints)) - 1), 
                            names(constraints))
    } else {
      objectnames <- ifelse(names(constraints) == "", paste0("H", seq_along(names(constraints))), 
                            names(constraints))
    }
  }

 
  # The complement of a hypothesis with at least one equality constraint is 
  # the unconstrained hypothesis (with the same log-likelihood and penalty);
  # hence, it is called that. (Range restrictions are inequality constraints.)
  if (comparison == "complement" && length(conList) == 1L && conList[[1]]$neq > 0L) {
    comparison  <- "unconstrained"
    if (nrow(conList[[1]]$constraints) == conList[[1]]$neq) {
      message("\nrestriktor Message: The complement of a hypothesis with only equality", 
      " constraints is the unconstrained model. Comparison set to 'unconstrained' instead.")
    } else {
      message("\nrestriktor Message: The complement of a hypothesis with at least one equality", 
      " constraint is the unconstrained model (with the same log-likelihood and penalty).",
      " Comparison set to 'unconstrained' instead.")
    }
  }
  
  names(conList) <- objectnames

  # Number of nuisance parameters (d) and of response variables (q) for the
  # penalties of the complement and the unconstrained hypothesis (those of the
  # hypotheses are computed in summary()); see penalty_goric()
  # (goric_penalty.R): the GORIC(C) penalty counts d (e.g., the variance;
  # none for a binomial or poisson glm; q(q+1)/2 for an mlm), and the
  # GORICA(C) penalty is the GORIC(C) penalty minus d.
  if (inherits(conList[[1]], "restriktor")) {
    if (!is.null(nr_nuis_param)) {
      message("\nrestriktor Message: the argument 'nr_nuis_param' is ignored, since ",
              "the number of nuisance parameters is derived from the fitted model.")
    }
    nuis <- nuisance_info_restriktor(conList[[1]])
  } else {
    n_nuis_est <- if (is.null(nr_nuis_param)) {
      nr_nuis_n_resp * (nr_nuis_n_resp + 1) / 2
    } else {
      as.vector(nr_nuis_param)
    }
    nuis <- list(n_nuis = n_nuis_est, n_resp = nr_nuis_n_resp)
  }
  n_nuis_pt <- nuis$n_nuis
  n_resp_pt <- nuis$n_resp
  ans$nr_nuis_param <- structure(n_nuis_pt, n_resp = n_resp_pt)

# compute complement ------------------------------------------------------
  df.c <- NULL
   if (comparison == "complement") { 
    Hm <- setdiff(names(conList), "Heq")  
     
    # unrestricted estimates
    #if (inherits(object, "numeric")) {
    if (inherits(conList[[Hm]]$b.unrestr, "numeric")) {
      # The (named) unrestricted estimates are taken from the fitted 
      # hypothesis (not from 'object'), which also works when only a 
      # selection of the parameters is used in the hypothesis. A matrix of 
      # estimates has already been turned into a named vector above.
      b.unrestr <- conList[[Hm]]$b.unrestr
    } else {
      b.unrestr <- coef_named_vector(ans$model.org)
    }
    # VCOV
    # restricted estimates
    b.restr <- conList[[Hm]]$b.restr
    # level probabilities
    wt.bar <- conList[[Hm]]$wt.bar
    # constraints matrix
    Amat <- conList[[Hm]]$constraints
    # remove all zero rows
    Amat <- Amat[apply(Amat, 1, function(x) !all(x == 0)), , drop = FALSE]
    # number of equalities
    meq <- conList[[Hm]]$neq
    # rhs
    bvec <- conList[[Hm]]$rhs
  # extract equalities and inequalities
  if (meq > 0) {
    Amat.ceq <- Amat[1:meq, , drop = FALSE]
    bvec.ceq <- bvec[1:meq]
    Amat.ciq <- Amat[-c(1:meq), , drop = FALSE]
    bvec.ciq <- bvec[-c(1:meq)]
  } else {
    Amat.ceq <- matrix(numeric(0), nrow = 0, ncol = ncol(Amat))
    bvec.ceq <- rep(0, 0)
    Amat.ciq <- Amat[, , drop = FALSE]
    bvec.ciq <- bvec
  }
  
  # compute log-likelihood for complement
  # Note: the log-likelihood of the complement is based on the original 
  # constraints (Amat, meq), since it is the maximum of the likelihood in 
  # the region of the complement, which is defined by these constraints. 
  # PT_Amat and PT_meq (in which range restrictions are treated as 
  # equalities and linearly dependent rows are removed) are only used for 
  # the penalty, both for the hypotheses and for the complement (see 
  # penalty_complement_goric() below), such that the penalties are 
  # comparable: the penalty of the complement is then lower than that of the
  # unconstrained hypothesis (which equals the number of parameters, plus the
  # number of nuisance parameters for the goric(c)). Exception: a hypothesis 
  # with at least one equality constraint; then, its complement is the 
  # unconstrained hypothesis (with the same log-likelihood and penalty).
  LL_c <- compute_complement_likelihood(ans$model.org, VCOV,
                                        Amat, Amat.ciq, Amat.ceq,
                                        bvec, bvec.ciq, bvec.ceq,
                                        meq, b.unrestr, type, ldots,
                                        ll.unrestr = if (fiml_missing) conList[[Hm]]$fiml$loglik.unrestr else NULL,
                                        debug = debug)
  llc <- LL_c$llc
  betasc <- LL_c$betasc
  
  # compute log-likelihood model
  if (type %in% c("goric", "goricc")) {
    llm <- logLik(conList[[Hm]])
  } else if (type %in% c("gorica", "goricac")) {
    llm <- dmvnorm(c(b.unrestr - b.restr), sigma = VCOV, log = TRUE)
    #llm <- mnormt::dmnorm(c(b.unrestr - b.restr), varcov = VCOV, log = FALSE) 
  }

  # compute complement penalty term value
  if (is.null(conList[[Hm]]$PT_Amat)) {
    stop(paste("\nrestriktor ERROR: the penalty term for the complement cannot be computed.",
               "This is likely because mix_weights = 'none'.",
               "Please use mix_weights = 'pmvnorm' (default) or 'boot'."),
         call. = FALSE)
  }
  
  PTc <- penalty_complement_goric(Amat = conList[[Hm]]$PT_Amat, 
                                  meq  = conList[[Hm]]$PT_meq, 
                                  type, wt.bar, 
                                  debug = debug, 
                                  sample.nobs = sample_nobs,
                                  n_resp = n_resp_pt,
                                  n_nuis = n_nuis_pt,
                                  # at least one equality: the complement is
                                  # the unconstrained hypothesis
                                  has_equality = meq > 0L)
  }
   
  
  
  if (comparison == "complement" && Heq) {
    # restricted estimates
    b.restr <- conList$Heq$b.restr
    # compute log-likelihood model
    if (type %in% c("goric", "goricc")) {
      llceq <- logLik(conList$Heq)                                             
    } else if (type %in% c("gorica", "goricac")) {
      llceq <- dmvnorm(c(b.unrestr - b.restr), sigma = VCOV, log = TRUE)
      #llceq <- mnormt::dmnorm(c(b.unrestr - b.restr), varcov = VCOV, log = FALSE) 
    }
    llm <- c(llceq, llm)
    names(llm) <- c("Heq", Hm)
  }
  
  
  ## for complement compute loglik-value, goric(a)-values, and PT-values if comparison = unconstrained
  switch(comparison,
          "unconstrained" = { 
            PTm <- unlist(lapply(isSummary, function(x) attr(x$goric, "penalty")))
            if (type %in% c("goric", "goricc")) {
              # model
              llm <- unlist(lapply(isSummary, function(x) attr(x$goric, "loglik")))
              # unrestricted
              if (fiml_missing) {
                # observed-data log-likelihood of the unrestricted (saturated) model
                llu <- conList[[1]]$fiml$loglik.unrestr
              } else {
                # (logLik.lm does not support multiple responses (mlm))
                llu <- loglik_unrestr_lm(ans$model.org)
              }
            } else if (type %in% c("gorica", "goricac")) {
                llm <- unlist(lapply(conList, function(x) { 
                  dmvnorm(c(x$b.unrestr - x$b.restr), sigma = VCOV, log = TRUE) 
                  # mnormt::dmnorm(c(x$b.unrestr - x$b.restr), varcov = VCOV, log = FALSE) 
                  } 
                )) 
                # unrestricted
                llu <- dmvnorm(rep(0, ncol(VCOV)), sigma = VCOV, log = TRUE) 
                #llu <- mnormt::dmnorm(rep(0, ncol(VCOV)), varcov = VCOV, log = FALSE) 
            }
            
            if (type %in% c("goric", "gorica")) {
              PTu <- n_nuis_pt + ncol(VCOV)
            } else if (type %in% c("goricc", "goricac")) {
              
              if (is.null(sample_nobs)) {
                stop(paste("\nrestriktor ERROR: the argument sample_nobs is not found,",
                           "which is needed when type = \'goric(a)c\'."), call. = FALSE)
              } else {
                sample_nobs <- check_sample_nobs(sample_nobs) # take sum in case of group sizes
              }
              N <- sample_nobs
              # unconstrained penalty
              PTu <- small_sample_PT(ncol(VCOV), N, n_nuis_pt, n_resp_pt)
            }
            
            ## gorica(c): the nuisance parameters are not counted (asymptotically)
            if (type %in% c("gorica", "goricac")) {
              PTu <- PTu - n_nuis_pt
            }
            
            if (is.null(PTm)) {
              stop("\nrestriktor ERROR: no chi-bar-square weights (a.k.a. level probabilities) are found. Use mix_weights = 'pmvnorm' (default) or 'boot'.", call. = FALSE)
            }
            
            goric.Hm <- -2*llm + penalty_factor*PTm #-2*(llm - PTm)
            goric.Hu <- -2*llu + penalty_factor*PTu #-2*(llu - PTu)
            df.Hm <- data.frame(model = objectnames, loglik = llm, penalty = PTm, 
                                goric = goric.Hm)
            df.Hm$model <- as.character(df.Hm$model)
            df.u <- data.frame(model = "unconstrained", loglik = llu, penalty = PTu, 
                               goric = goric.Hu)
            df <- rbind(df.Hm, df.u)
            rownames(df) <- NULL
            names(df)[names(df) == "goric"] <- type
           },
          "complement" = {
            ## compute loglik-value, goric(a)-values, and PT-values if comparison = complement
            PTm <- unlist(lapply(isSummary, function(x) attr(x$goric, "penalty")))
            
            if (debug) {
              print(PTm)
            }
            
            # The PTm should not be corrected here! The PTm is already corrected in the 
            # restriktor.summary() function.
            if (type %in% c("goric", "goricc")) {
              # model
              goric.Hm <- -2*llm + penalty_factor*PTm #-2*(llm - PTm)
              df.Hm  <- data.frame(model = objectnames, loglik = llm, penalty = PTm, 
                                   goric = goric.Hm)
              df.Hm$model <- as.character(df.Hm$model)
              # complement
              goric.Hc <- -2*llc + penalty_factor*PTc #-2*(llc - PTc)
              df.c  <- data.frame(model = "complement", loglik = llc, penalty = PTc, 
                                  goric = goric.Hc)
            } else if (type %in% c("gorica", "goricac")) {
              # model
              gorica.Hm <- -2*llm + penalty_factor*PTm #-2*(llm - PTm)
              df.Hm  <- data.frame(model = objectnames, loglik = llm, penalty = PTm, 
                                   gorica = gorica.Hm)
              df.Hm$model <- as.character(df.Hm$model)
              # complement
              gorica.Hc <- -2*llc + penalty_factor*PTc #-2*(llc - PTc)
              df.c  <- data.frame(model = "complement", loglik = llc, penalty = PTc, 
                                  gorica = gorica.Hc)
            }
            df <- rbind(df.Hm, df.c)
            names(df)[names(df) %in% c("goric", "gorica")] <- type
            },
         "none" = {
          ## compute loglik-value, goric(a)-values, and PT-values if comparison = none
          PT <- unlist(lapply(isSummary, function(x) attr(x$goric, "penalty")))
          if (type %in% c("goric", "goricc")) {
            ll <- unlist(lapply(isSummary, function(x) attr(x$goric, "loglik"))) 
            goric.Hm <- unlist(lapply(isSummary, function(x) x$goric[1]))
            df <- data.frame(model = objectnames, loglik = ll, penalty = PT, 
                             goric = goric.Hm)
            df$model <- as.character(df$model)
          } else if (type %in% c("gorica", "goricac")) {
            ll <- unlist(lapply(conList, function(x) { 
              dmvnorm(c(x$b.unrestr - x$b.restr), sigma = VCOV, log = TRUE)
              #mnormt::dmnorm(c(x$b.unrestr - x$b.restr), varcov = VCOV, log = FALSE) 
              }
            )) 
            goric.Hm <- -2*ll + penalty_factor*PT #-2*(ll - PT)
            df <- data.frame(model = objectnames, loglik = ll, penalty = PT, 
                             gorica = goric.Hm)
            df$model <- as.character(df$model)
          }
        },
          stop("\nrestriktor ERROR: I don't know how to compute the GORIC values.", call. = FALSE)
  )
  # the column with the IC values is called after the type (e.g., 'gorica')
  names(df)[names(df) %in% c("goric", "gorica")] <- type

  ans$objectList  <- conList
  ans$objectNames <- objectnames
  
  # calculate LL, PT, goric weights and ratios
  model_comparison_metrics <- calculate_model_comparison_metrics(df, priorICweights,
                                                                 penalty_factor = penalty_factor)
  
  # The columns are added (and selected) by their full names (e.g.,
  # 'gorica.weights'), not by position.
  df$loglik.weights  <- model_comparison_metrics$loglik_weights
  df$penalty.weights <- model_comparison_metrics$penalty_weights
  df[[paste0(type, ".weights")]] <- model_comparison_metrics$goric_weights
  if (!is.null(model_comparison_metrics$goric_weights_without_unc)) {
    df[[paste0(type, ".weights_without_unc")]] <- model_comparison_metrics$goric_weights_without_unc
  }
  if (!is.null(model_comparison_metrics$goric_weights_without_heq)) {
    df[[paste0(type, ".weights_without_heq")]] <- model_comparison_metrics$goric_weights_without_heq
  }
  
  rownames(df) <- NULL

  ans$result <- df
  ans$ratio.gw <- model_comparison_metrics$goric_rw
  ans$ratio.pw <- model_comparison_metrics$penalty_rw
  ans$ratio.lw <- model_comparison_metrics$loglik_rw
  #
  best_hypo <- which.max(result_ic_weights(df))
  ans$best_hypo <- best_hypo
  # The row of the best hypothesis is labelled with " (best)"; the rows can be
  # selected by the plain hypothesis name as well (see mark_best_ratio()).
  ans$ratio.gw <- mark_best_ratio(ans$ratio.gw, best_hypo)
  ans$ratio.pw <- mark_best_ratio(ans$ratio.pw, best_hypo)
  ans$ratio.lw <- mark_best_ratio(ans$ratio.lw, best_hypo)
 
  
  # list all object estimates
  # (for mlm, the coefficient matrices are turned into named vectors, with
  # the same names as used in the hypotheses; see mlm_coef_vector())
  coefs_list <- lapply(conList, function(x) {
    if (inherits(x, "conMLM")) {
      b <- mlm_coef_vector(x$b.restr)
      if (is.function(x$CON$def.function) && !is.null(body(x$CON$def.function))) {
        b <- c(b, x$CON$def.function(b))
      }
      b
    } else {
      coef(x, which = "restr")
    }
  })
  coefs <- list_to_df_rows(coefs_list) 
  
  if (comparison == "complement") {
    # mlm: the estimates under the complement can be a matrix or a vector
    # with the names of vcov() (e.g., 'y1:x1'); use the same names as for the
    # hypotheses (e.g., 'y1.x1'; see mlm_coef_vector()), such that the
    # complement ends up in the same columns of the coefficient table.
    if (inherits(conList[[1]], "conMLM")) {
      betasc <- mlm_coef_vector(betasc)
      if (!is.null(names(betasc))) names(betasc) <- gsub("[:()]", ".", names(betasc))
    }
    # does def function exists
    #
    # Guarded with is.function() first (not just !is.null(body(...))):
    # conList[[1]]$CON is NULL whenever that hypothesis's constraints were
    # supplied already-parsed (a numeric Amat/rhs/neq list, as
    # goric_benchmark_utilities.R's per-draw calls now do -- see
    # precompute_hypos_for_simulation() -- rather than constraint-syntax
    # text; see con_constraints.R's is.character(constraints) branch), so
    # $def.function is also NULL there -- and body(NULL) warns ("argument
    # is not a function") rather than just returning NULL, which would
    # otherwise incorrectly surface as a warning here. Already-parsed input
    # is matrix/text-syntax, not restriktor's ':=' defined-parameter
    # syntax, so it can never actually have a defined parameter to detect;
    # is.function(...) short-circuits to FALSE first in that case, with the
    # same end result (no defined parameter) as the pre-existing text-path
    # logic below, and no change in behavior for actual text input (where
    # def.function is always a function, never NULL).
    if (is.function(conList[[1]]$CON$def.function) &&
        !is.null(body(conList[[1]]$CON$def.function))) {
      betasc <- mlm_coef_vector(betasc)
      betasc_def <- conList[[1]]$CON$def.function(betasc)
      one_vec <- betasc
      one_vec <- one_vec[!duplicated(names(one_vec))]
      one_vec_full <- c(one_vec, betasc_def)
      # rbind_named_row() (not a raw rbind): whether 'coefs' already has a
      # column for this defined (':=') parameter depends on whether
      # coef(<hypothesis>, which = "restr") itself included it upstream,
      # which can differ by input mode (e.g. goric_benchmark.R's internal
      # numeric-estimate-vector + VCOV calls vs. a fitted model object) --
      # see rbind_named_row()'s own comment in utilities.R for the full
      # rationale; a raw rbind() here would warn and silently misalign
      # values whenever the two disagree.
      coefs <- rbind_named_row(coefs, one_vec_full)
    } else {
      one_vec <- mlm_coef_vector(betasc)
      one_vec <- one_vec[!duplicated(names(one_vec))]
      one_vec_full <- c(one_vec, rep(NA_real_, ncol(coefs) - length(one_vec)))
      coefs <- rbind_named_row(coefs, one_vec_full)
    }
    rownames(coefs) <- c(objectnames, "complement")
  } else if (comparison == "unconstrained") {
    b_unrestr <- mlm_coef_vector(conList[[1]]$b.unrestr)
    # See the matching comment above (comparison == "complement" branch)
    # for why is.function(...) must be checked before body(...): x$CON is
    # NULL for an already-parsed (non-character) hypothesis, and body(NULL)
    # warns instead of just returning NULL.
    exists_def <- sapply(conList, FUN = function(x) {
      is.function(x$CON$def.function) && !is.null(body(x$CON$def.function))
    })
    one_vec <- b_unrestr
    one_vec <- one_vec[!duplicated(names(one_vec))]

    if (any(exists_def)) {
      # lapply + unlist (not sapply): sapply returns a matrix (or a list,
      # when the hypotheses define different numbers of ':=' parameters),
      # which loses the names of the defined parameters and then
      # misaligns/breaks rbind_named_row() below.
      betas_unc_def <- unlist(unname(lapply(conList[exists_def], FUN = function(x) x$CON$def.function(b_unrestr))))
      betas_unc_def <- betas_unc_def[!duplicated(names(betas_unc_def))]
      one_vec_full <- c(one_vec, betas_unc_def)
      coefs <- rbind_named_row(coefs, one_vec_full)
    } else {
      coefs <- rbind_named_row(coefs, one_vec)
    }
    rownames(coefs) <- c(objectnames, "unconstrained")
  } else {
    rownames(coefs) <- objectnames
  }
  
  # Extracting and naming in one step for each attribute
  attributes <- c("constraints", "rhs", "neq")
  for (attr in attributes) {
    extracted <- lapply(conList, function(x) x[[attr]])
    names(extracted) <- ans$objectNames
    ans[[attr]] <- extracted
  }
  
  ans$sample_nobs <- sample_nobs
  ans$VCOV <- VCOV 
  ans$b.unrestr <- conList[[1]]$b.unrestr
  ans$ormle$b.restr <- coefs  
  ans$comparison <- comparison
  ans$type <- type
  ans$penalty_factor <- penalty_factor
  ans$Heq <- Heq
  ans$priorICweights <- priorICweights

  if (!is.null(add_Hc)) {
    ans <- goric_add_complement(ans = ans, add_Hc = add_Hc, hypotheses = hypotheses,
                                objectnames = objectnames, object = object, type = type,
                                VCOV = VCOV, sample_nobs = sample_nobs,
                                penalty_factor = penalty_factor,
                                priorICweights = priorICweights_add_Hc,
                                control = control, debug = debug,
                                check_add_Hc = check_add_Hc,
                                # NOTE: list(...) re-captures the ORIGINAL
                                # user-supplied '...' arguments fresh here,
                                # not the local 'ldots' variable -- by this
                                # point 'ldots' has been mutated with
                                # internal-only bookkeeping (e.g. ldots$se
                                # <- "none" above, added purely for the
                                # restriktor()/con_gorica_est() calls
                                # above) that goric.default()'s own
                                # 'allowed' argument whitelist would reject
                                # if forwarded back into it recursively.
                                # (nr_nuis_param is a formal argument, so it
                                # is not in '...'; it is passed on explicitly)
                                ldots = c(list(...),
                                          list(nr_nuis_param = nr_nuis_param)))
  }

  # Assign class based on type\
  classMappings <- list(
    "goric"   = "con_goric",
    "goricc"  = "con_goric",
    "gorica"  = c("con_gorica", "con_goric"),
    "goricac" = c("con_gorica", "con_goric")
  )
  
  class(ans) <- classMappings[[type]]

  # Confidence intervals (CIs) for the GORIC(A) values, weights, and ratios of
  # weights, via goric_CI() (goric_CI.R) with its recommended method
  # ("invert": inversion CIs where these apply, parametric-bootstrap
  # percentile CIs otherwise). CI = FALSE is used for all goric() calls made
  # internally (e.g., by benchmark() and evSyn()), where the CIs are not needed.
  # The random numbers drawn for these CIs do not change the state of the
  # random number generator of the user: it is restored afterwards (see
  # con_rng_state() in con_rng.R). Hence, with the same state before the 
  # call, repeating the call gives the same CIs. (This is about the CIs only:
  # with mix_weights = "boot", the level probabilities are based on random
  # draws as well; see the argument 'seed'.)
  if (isTRUE(CI)) {
    old_rng <- con_rng_state()
    ci <- tryCatch(
      goric_CI(ans, level = CI_level, method = "invert", B = CI_B),
      error = function(e) {
        message("\nrestriktor Message: The confidence intervals could not be computed (",
                conditionMessage(e), "); use goric_CI() for other options.")
        NULL
      })
    con_rng_restore(old_rng)
    if (!is.null(ci)) {
      ans$CI <- ci
      models <- ans$result$model
      # CIs of the IC values and of the IC weights (rows: hypotheses)
      ans$IC.CI <- cbind(lower = ci$IC$lower, upper = ci$IC$upper)
      ans$weights.CI <- cbind(lower = ci$weights$lower, upper = ci$weights$upper)
      rownames(ans$IC.CI) <- rownames(ans$weights.CI) <- models
      # lower and upper bounds for the ratios of IC weights, in the same
      # layout as ans$ratio.gw (row hypothesis versus column hypothesis)
      M <- length(models)
      lo <- up <- matrix(1, M, M, dimnames = dimnames(ans$ratio.gw))
      rd <- ci$ratio_weights
      for (j in seq_len(nrow(rd))) {
        m <- match(rd$model[j], models); k <- match(rd$vs[j], models)
        lo[m, k] <- rd$lower[j]; up[m, k] <- rd$upper[j]
      }
      ans$ratio.gw.lower <- as_goric_ratio(lo)
      ans$ratio.gw.upper <- as_goric_ratio(up)
      # description of the CI methods used (per quantity; see goric_CI())
      # (named character vector: IC values, IC weights, ratios of IC weights)
      txt <- sub("^  - ", "", goric_CI_method_text(ci)[-1])
      ans$CI_methods <- stats::setNames(sub("^[^:]+: ", "", txt), sub(":.*$", "", txt))
    }
  }

  ans$rerun_args <- rerun_args

  # Post-hoc analysis: the best hypothesis versus its complement (see
  # goric_posthoc() in goric_posthoc.R). It is performed by default
  # (posthoc = TRUE), but then skipped (silently) when there is only one
  # specified hypothesis, or when the best hypothesis is not one of the
  # specified hypotheses (but, e.g., the unconstrained hypothesis, a
  # complement, or Heq). If the user explicitly specified posthoc = TRUE,
  # the post-hoc analysis is performed whenever applicable, and otherwise
  # the reason is stored (and printed). All goric() calls made internally
  # (e.g., by benchmark(), evSyn(), and add_Hc) use posthoc = FALSE.
  if (isTRUE(posthoc)) {
    best_name_ph <- as.character(ans$result$model[which.max(result_ic_weights(ans$result))])
    run_ph <- posthoc_specified ||
      (num_hypotheses > 1L && best_name_ph %in% setdiff(ans$objectNames, "Heq"))
    if (run_ph) {
      ph <- tryCatch(
        goric_posthoc(ans),
        error = function(e) {
          message("\nrestriktor Message: The post-hoc analysis (best hypothesis versus its ",
                  "complement) could not be performed (", conditionMessage(e), ").")
          NULL
        })
      if (!is.null(ph) && (posthoc_specified || isTRUE(ph$applicable))) {
        ans$posthoc <- ph
      }
    }
  }
  
  return(ans)
}


# object of class lm ------------------------------------------------------
goric.lm <- function(object, ..., hypotheses = NULL,
                     comparison = NULL,
                     type = "goric",
                     missing = "none", auxiliary = c(), emControl = list(),
                     debug = FALSE) {

  if (!is.character(missing) || length(missing) != 1L || is.na(missing)) {
    stop("\nrestriktor ERROR: the argument 'missing' should be a single character ",
         "string: \"none\" (listwise deletion) or \"fiml\".", call. = FALSE)
  }
  missing <- tolower(missing)
  if (missing %in% c("em", "two.stage", "twostage")) {
    message("\nrestriktor Message: the two-stage EM approach has been replaced by",
            " direct full information maximum likelihood; missing = \"fiml\" is used.")
    missing <- "fiml"
  }
  if (!(missing %in% c("none", "listwise", "fiml"))) {
    stop("\nrestriktor ERROR: missing method ", sQuote(missing),
         " unknown. Choose from \"none\" (listwise deletion) or \"fiml\".", call. = FALSE)
  }
  if (missing == "listwise") {
    missing <- "none"
  }

  objectList <- list(...)

  # only one object of class lm is allowed (namely, 'object'), so none in '...'
  isLm <- vapply(objectList, function(x) inherits(x, "lm"), logical(1))
  if (sum(isLm) >= 1L) {
    stop(paste("\nrestriktor ERROR: multiple objects of class lm found, only 1 is allowed."), call. = FALSE)
  }
  # the arguments in '...' should all be named
  if (length(objectList) && (is.null(names(objectList)) || any(names(objectList) == ""))) {
    stop("\nrestriktor ERROR: All arguments in ... must be named.", call. = FALSE)
  }
  # For a fitted model, the covariance matrix of the estimates is derived 
  # from the model; a specified VCOV is not used.
  objectList <- goric_drop_ignored_VCOV(objectList, "an object of class lm (incl. glm, rlm, mlm)")

  if (missing == "fiml") {
    if (family(object)$family != "gaussian") {
      stop(paste("\nrestriktor ERROR: \"fiml\" is not available in the categorical setting"), call. = FALSE)
    }
    # the restriktor objects are fitted with restricted FIML (ECM), so both
    # the GORIC(C) (log-likelihood based) and the GORICA(C) are available
    objectList$missing   <- "fiml"
    objectList$auxiliary <- auxiliary
    if (length(emControl) > 0L) {
      ctrl <- objectList$control
      if (is.null(ctrl)) { ctrl <- list() }
      ctrl$fiml <- emControl
      objectList$control <- ctrl
    }
    objectList$object      <- object
    objectList$VCOV        <- NULL
    # the FIML sample size is determined in goric.default from the fitted
    # restriktor objects (unless the user supplied sample_nobs)
  } else {
    objectList$object      <- object
    objectList$VCOV        <- NULL
    objectList$missing     <- NULL
    objectList$auxiliary   <- NULL
    if (is.null(objectList$sample_nobs)) {
      # nobs(): the number of observations used in the fit (also for an mlm)
      objectList$sample_nobs <- stats::nobs(object)
    }
  }
  # group means (e.g., 'mu_12') used in the hypotheses: add their
  # definitions in terms of the lm parameters; see group_means()
  hypotheses <- expand_group_means_lm(object, hypotheses)

    objectList$hypotheses  <- hypotheses
    objectList$comparison  <- comparison
    objectList$type        <- type
    objectList$debug       <- debug

  res <- do.call(goric.default, objectList)
  res
}


# object of class numeric -------------------------------------------------
goric.numeric <- function(object, ..., hypotheses = NULL,
                          comparison = NULL,
                          type = "gorica", 
                          VCOV = NULL,
                          sample_nobs = NULL,
                          debug = FALSE) {
  
  # Check on type and possibly change
  type <- check.type(type, class = "numeric") 
  
  if (is.null(VCOV)) {
    stop(paste("\nrestriktor ERROR: the argument VCOV is not found."), call. = FALSE)
  } 
  
  # Maak de objectList aan en voeg de vereiste elementen toe
  objectList <- list(
    # a matrix of estimates is kept as is and turned into a named vector in goric.default()
    object = if (is.matrix(object)) object else c(object),
    VCOV = VCOV,
    hypotheses = hypotheses,
    comparison = comparison,
    type = type,
    sample_nobs = sample_nobs,
    debug = debug
  )
  
  # Voeg extra argumenten toe aan de objectList
  extraArgs <- list(...)
  objectList <- c(objectList, extraArgs)
  
  # Roep de goric.default functie aan met de samengestelde lijst
  res <- do.call(goric.default, objectList)
  
  res
}


# object of class lavaan --------------------------------------------------
goric.lavaan <- function(object, ..., hypotheses = NULL,
                         comparison = NULL,
                         type = "gorica",
                         standardized = FALSE,
                         debug = FALSE) {
  
  # goric.lavaan() is exported: when it is called directly (not via goric()),
  # the RNG state of the user is put back here (see goric())
  if (!isTRUE(getOption("restriktor.collecting_output"))) {
    old_rng <- con_rng_state()
    on.exit(con_rng_restore(old_rng), add = TRUE)
  }

  # Check on type and possibly change
  type <- check.type(type, class = "lavaan") 

  est <- con_gorica_est_lav(object, standardized)
  
  if (is.null(hypotheses)) {
    stop("restriktor ERROR: The argument `hypotheses` must be supplied.", call. = FALSE)
  }
  
  # Parameters without a label can be used in the hypotheses via their lavaan 
  # names (e.g., 'y~x1' or 'y ~ x1'), which are replaced here by the names 
  # used in restriktor (e.g., 'y.on.x1'); see lav_restriktor_names().
  hypotheses <- lav_translate_hypotheses(hypotheses, est$lavaan_names)
  
  # message on which names can be used in the hypotheses
  lav_names_message <- paste0(
    "The hypotheses should be specified using the labels of the parameters in the ",
    "lavaan model (e.g., 'a' in 'y ~ a*x1'), the names of defined parameters (:=), or, ",
    "for parameters without a label, their lavaan names (e.g., 'y~x1' or 'y ~ x1') or the ",
    "corresponding names in restriktor (e.g., 'y.on.x1'; any ':' is replaced by '.'). ",
    "The available names are: ",
    paste(ifelse(names(est$estimate) %in% names(est$lavaan_names),
                 paste0(names(est$estimate), " (", 
                        est$lavaan_names[names(est$estimate)], ")"),
                 names(est$estimate)), collapse = ", "), ".")
  # standardized = TRUE: a label used for more than one parameter (e.g., 'a' in
  # 'y ~ a*x1 + a*x2') does not refer to one standardized estimate; all these
  # standardized estimates are then used, via their own names (see 
  # con_gorica_est_lav()).
  # Only if such a shared label is used in the hypotheses, an error is given
  # (otherwise, these parameters play no role and nothing is said about them).
  if (length(est$shared_labels) > 0) {
    hypo_chr <- unlist(Filter(is.character, hypotheses))
    used_shared <- Filter(function(lab) {
      any(grepl(paste0("(^|[^A-Za-z0-9._])", gsub(".", "\\.", lab, fixed = TRUE), 
                       "($|[^A-Za-z0-9._])"), hypo_chr))
    }, names(est$shared_labels))
    if (length(used_shared) > 0) {
      stop(paste0(
        "restriktor ERROR: With standardized = TRUE, the label",
        if (length(used_shared) > 1) "s " else " ",
        paste0("'", used_shared, "'", collapse = ", "),
        " cannot be used in the hypotheses. In the lavaan model, ",
        if (length(used_shared) > 1) "each of these labels is" else "this label is",
        " used for more than one parameter, such that these parameters are equal ",
        "in the unstandardized solution, but their standardized estimates differ. ",
        "Therefore, a shared label does not refer to one standardized estimate. ",
        "Use instead the names of these separate parameters: ",
        paste(vapply(used_shared, function(lab) {
          lav <- est$shared_labels[[lab]]
          paste0("'", lab, "' -> ", 
                 paste0(names(est$lavaan_names)[match(lav, est$lavaan_names)],
                        " (", lav, ")", collapse = ", "))
        }, character(1)), collapse = "; "), "."), 
        call. = FALSE)
    }
  }
  # a remaining lavaan operator means an unknown (lavaan) name
  hypo_txt <- unlist(Filter(is.character, hypotheses))
  if (length(hypo_txt) > 0 && any(grepl("~|\\|", hypo_txt))) {
    stop(paste0("restriktor ERROR: The hypotheses contain one or more lavaan names of ",
                "parameters that are not in the model (or that have a label, which should then ",
                "be used): ", paste(hypo_txt[grepl("~|\\|", hypo_txt)], collapse = "; "), ".\n",
                lav_names_message), call. = FALSE)
  }
  constr <- tryCatch(
    con_constraints(
      model       = est$estimate,
      VCOV        = est$VCOV,
      constraints = hypotheses
    ),
    error = function(e) {
      # (the text of the message can be wrapped over several lines)
      if (grepl("unknown label", gsub("\\s+", " ", conditionMessage(e)), fixed = TRUE)) {
        stop(paste0("restriktor ERROR: ", sub("^.*?ERROR: ", "", conditionMessage(e)), "\n",
                    lav_names_message), call. = FALSE)
      }
      stop(e)
    })
  
  Amat <- constr$Amat
  involved <- colSums(abs(Amat)) != 0
  
  if (!any(involved)) {
    stop(paste0("restriktor ERROR: No parameters involved in the hypotheses.\n", 
                lav_names_message), call. = FALSE)
  }
  
  # standardized = TRUE: the standardized estimates of parameters that share a
  # label can have a fixed ratio (e.g., 'y ~ a*x1 + a*x2' with exogenous x1 and 
  # x2 whose variances are fixed (fixed.x = TRUE): their ratio is then 
  # sd(x1)/sd(x2)); their covariance matrix is then singular and they cannot 
  # be evaluated jointly.
  for (lab in names(est$shared_labels)) {
    nm <- names(est$lavaan_names)[match(est$shared_labels[[lab]], est$lavaan_names)]
    nm <- nm[nm %in% names(est$estimate)[involved]]
    if (length(nm) > 1) {
      V_sub <- est$VCOV[nm, nm, drop = FALSE]
      if (qr(V_sub / max(abs(diag(V_sub))), tol = 1e-7)$rank < length(nm)) {
        stop(paste0(
          "restriktor ERROR: The standardized estimates of ", 
          paste(nm, collapse = ", "), " (which share the label '", lab, 
          "') have a singular covariance matrix: their ratio is fixed (e.g., ",
          "because their predictors are exogenous observed variables with fixed ",
          "variances, fixed.x = TRUE in lavaan). Hence, they cannot be evaluated jointly. ",
          "One can use only one of them in the hypotheses, or refit the lavaan model with ",
          "fixed.x = FALSE (then, the variances are estimated)."), call. = FALSE)
      }
    }
  }
  
  # standardized = TRUE: a defined parameter (:=) that uses a shared label 
  # (see above) has a standardized value that lavaan bases on the first 
  # parameter with that label only. Only if such a defined parameter is used
  # in the hypotheses, a message is given.
  used_def <- intersect(names(est$shared_defined), names(est$estimate)[involved])
  if (length(used_def) > 0) {
    message(paste0(
      "\nrestriktor Message: With standardized = TRUE, the standardized value",
      if (length(used_def) > 1) "s" else "", " of the defined parameter",
      if (length(used_def) > 1) "s " else " ",
      paste0("'", used_def, "'", collapse = ", "), 
      if (length(used_def) > 1) " are" else " is", " ambiguous: ",
      if (length(used_def) > 1) "these use" else "it uses", " a label that, in the ",
      "lavaan model, is used for more than one parameter (",
      paste(vapply(used_def, function(d) {
        paste0("'", d, "' uses ", paste0("'", est$shared_defined[[d]], "'", collapse = ", "))
      }, character(1)), collapse = "; "),
      "). These parameters are equal in the unstandardized solution, but their ",
      "standardized estimates differ. lavaan bases the standardized value of a ",
      "defined parameter on the first of these parameters only, and that value is ",
      "used here. If this is not intended, one can give these parameters different ",
      "labels in the lavaan model (e.g., 'a1' and 'a2', with the constraint 'a1 == a2') ",
      "and use the intended one in the definition, or use standardized = FALSE."))
  }
  
  # message VCOV
  message.VCOV(object)
  
  # Arguments in '...': the covariance matrix of the estimates is that of 
  # the fitted model (a specified VCOV is not used; warning), and a 
  # specified sample_nobs is used in the penalties (type = 'goricac')
  # instead of the sample size of the fitted model.
  extraArgs <- list(...)
  extraArgs <- goric_drop_ignored_VCOV(extraArgs, "a lavaan object")
  sample_nobs <- check_N_with_sample_nobs(lavInspect(object, what = "ntotal"), 
                                          extraArgs$sample_nobs)
  extraArgs$sample_nobs <- NULL

  objectList <- list(
    object = est$estimate[involved],                 
    VCOV = est$VCOV[involved, involved, drop = FALSE],
    sample_nobs = sample_nobs,
    hypotheses = hypotheses,
    comparison = comparison,
    type = type,
    debug = debug
  )
  
  attr(objectList$object, "class_org") <- "lavaan"
  
  # Voeg extra argumenten toe aan de objectList
  objectList <- c(objectList, extraArgs)

  # number of nuisance parameters (needed for type = "goricac"), unless
  # specified by the user; see penalty_goric() (goric_penalty.R)
  objectList <- add_nr_nuis_param(objectList, type, function() {
    # free parameters of the model that are not involved in the hypotheses
    # (defined parameters (:=) are not free parameters; est$free indicates 
    # which estimates are free, also for parameters without a label)
    n_involved_free <- sum(est$free[involved])
    max(0, lavInspect(object, what = "npar") - n_involved_free)
  })
  
  # Roep de goric.default functie aan met de samengestelde lijst
  res <- do.call(goric.default, objectList)
  
  res
}

# object of class CTmeta --------------------------------------------------
goric.CTmeta <- function(object, ..., hypotheses = NULL,
                         comparison = NULL,
                         type = "gorica", 
                         sample_nobs = NULL,
                         debug = FALSE) {
  
  # Check on type and possibly change
  type <- check.type(type, class = "CTmeta") 
  
  # message VCOV
  message.VCOVvb()
  
  # sample_nobs (needed for type = "goricac")
  if (type == "goricac") {
    # The total sample size (sum of the sample sizes of the primary studies):
    # the overall estimates are (inverse-variance) weighted averages of the
    # study-specific estimates, so their covariance matrix is implicitly 
    # based on the combined sample size (as if the data were pooled).
    N <- sum(object$N)
    sample_nobs <- check_N_with_sample_nobs(N, sample_nobs)
  }
  
  # Maak de objectList aan en voeg de vereiste elementen toe
  objectList <- list(
    object = coef(object), 
    VCOV = vcov(object), 
    sample_nobs = sample_nobs,
    hypotheses = hypotheses,
    comparison = comparison,
    type = type,
    debug = debug
  )

  attr(objectList$object, "class_org") <- "CTmeta"
  
  # Voeg extra argumenten toe aan de objectList
  # (a specified VCOV is not used: warning)
  extraArgs <- goric_drop_ignored_VCOV(list(...), "a CTmeta object")
  objectList <- c(objectList, extraArgs)
  
  # Roep de goric.default functie aan met de samengestelde lijst
  res <- do.call(goric.default, objectList)
  
  res
}


# object of class rma -----------------------------------------------------
goric.rma <- function(object, ..., hypotheses = NULL,
                      comparison = NULL,
                      type = "gorica", 
                      VCOV = NULL,
                      sample_nobs = NULL,
                      debug = FALSE) {
  
  if (!inherits(object, c("rma.uni", "rma.mv"))) {
    stop(paste("\nrestriktor ERROR: the object must be of class 'rma.uni' or 'rma.mv'."), call. = FALSE)
  }
  
  # Check on type and possibly change
  type <- check.type(type, class = "rma (i.e., 'rma.uni' or 'rma.mv')") 
  
  # The argument VCOV is not used: the covariance matrix of the estimates is 
  # that of the fitted model, vcov(object). (The argument is kept for 
  # backward compatibility.)
  goric_drop_ignored_VCOV(list(VCOV = VCOV), "an rma object")
  
  # message VCOV
  message.VCOV(object)
  
  # sample_nobs (needed for type = "goricac")
  if (type == "goricac") {
    # The total sample size (sum of the sample sizes of the primary studies,
    # 'ni' in the rma object): the overall estimates are (inverse-variance)
    # weighted averages of the study-specific estimates, so their covariance
    # matrix is implicitly based on the combined sample size. Note: 'ni' is 
    # only available when the sample sizes were given to rma() (or escalc()).
    if (is.null(object$ni) || anyNA(object$ni)) {
      if (is.null(sample_nobs)) {
        stop("\nrestriktor ERROR: For type = 'goricac', the (total) sample size is needed, ",
             "but the rma object does not contain the sample sizes of the studies ('ni'). ",
             "Please provide the total sample size via 'sample_nobs', or provide the ",
             "sample sizes to rma() (argument 'ni').", call. = FALSE)
      }
      # (group sizes are summed in goric.default())
    } else {
      # a specified sample_nobs is used instead of the sum of the 'ni'
      N <- sum(object$ni)
      sample_nobs <- check_N_with_sample_nobs(N, sample_nobs)
    }
  }
  
  # Maak de objectList aan en voeg de vereiste elementen toe
  objectList <- list(
    object = coef(object), 
    VCOV = vcov(object), 
    sample_nobs = sample_nobs,
    hypotheses = hypotheses,
    comparison = comparison,
    type = type,
    debug = debug
  )

  attr(objectList$object, "class_org") <- "rma"
  
  # Voeg extra argumenten toe aan de objectList
  extraArgs <- list(...)
  objectList <- c(objectList, extraArgs)

  # number of nuisance parameters (needed for type = "goricac"), unless
  # specified by the user; see penalty_goric() (goric_penalty.R)
  objectList <- add_nr_nuis_param(objectList, type, function() {
    # rma.uni: the between-study variance tau^2 (none for an equal/fixed-
    # effects model); for other models (e.g., rma.mv), it must be specified
    if (inherits(object, "rma.mv") || !is.null(object$alpha)) return(NULL)
    if (object$method %in% c("FE", "EE", "CE")) 0 else 1
  })
  
  # Roep de goric.default functie aan met de samengestelde lijst
  res <- do.call(goric.default, objectList)

  res
}



## lme4 -------------------------------------------------------------------
# Objects of class lmerMod, glmerMod, and nlmerMod are handled by one shared 
# function (goric_merMod()); the methods only differ in the class name and 
# in the number of nuisance parameters (needed for type = "goricac").

# Shared function for lme4 objects (lmerMod, glmerMod, nlmerMod)
goric_merMod <- function(object, ..., hypotheses = NULL, comparison = NULL,
                         type = "gorica", VCOV = NULL, sample_nobs = NULL, 
                         debug = FALSE, class_name, nuis_fun) {
  
  # Check on type and possibly change
  type <- check.type(type, class = class_name) 
  
  # The argument VCOV (of the goric methods for lme4 objects) is not used: 
  # the covariance matrix of the fixed effects is that of the fitted model, 
  # vcov(object). (The argument is kept for backward compatibility.)
  goric_drop_ignored_VCOV(list(VCOV = VCOV), paste0("an object of class ", class_name))
  
  # message VCOV
  message.VCOV(object)
  # Note: the covariance matrix of the random effects can be obtained with 
  # VarCorr(); see https://lmiratrix.github.io/MLM/lmer_extract.html
  
  # sample_nobs (needed for type = "goricac")
  if (type == "goricac") {
    N <- nobs(object)
    sample_nobs <- check_N_with_sample_nobs(N, sample_nobs)
  }
  
  # covariance matrix of the fixed effects (a dpoMatrix, which is made a 
  # matrix in goric.default())
  VCOV_fe <- suppressWarnings(vcov(object))
  
  # Maak de objectList aan en voeg de vereiste elementen toe
  objectList <- list(
    # object@beta equals fixef(object), but without names: these are added below
    object = object@beta,  
    VCOV = VCOV_fe,
    sample_nobs = sample_nobs,
    hypotheses = hypotheses,
    comparison = comparison,
    type = type,
    debug = debug
  )
  
  attr(objectList$object, "class_org") <- class_name
  
  # Label 'object = object@beta' (using the names of the covariance matrix 
  # obtained above, such that vcov() is not called again; that would repeat 
  # its warnings)
  names(objectList$object) <- colnames(VCOV_fe)
  
  # Voeg extra argumenten toe aan de objectList
  extraArgs <- list(...)
  objectList <- c(objectList, extraArgs)
  
  # number of nuisance parameters (needed for type = "goricac"), unless
  # specified by the user; see penalty_goric() (goric_penalty.R)
  objectList <- add_nr_nuis_param(objectList, type, nuis_fun)
  
  # Roep de goric.default functie aan met de samengestelde lijst
  do.call(goric.default, objectList)
}


# object of class nlmerMod -----------------------------------------------------
goric.nlmerMod <- function(object, ..., hypotheses = NULL,
                           comparison = NULL,
                           type = "gorica", 
                           VCOV = NULL, sample_nobs = NULL,
                           debug = FALSE) {
  goric_merMod(object, ..., hypotheses = hypotheses, comparison = comparison,
               type = type, VCOV = VCOV, sample_nobs = sample_nobs, debug = debug,
               class_name = "nlmerMod",
               # variance components + residual variance
               nuis_fun = function() length(object@theta) + 1)
}


# object of class glmerMod -----------------------------------------------------
goric.glmerMod <- function(object, ..., hypotheses = NULL,
                           comparison = NULL,
                           type = "gorica", 
                           VCOV = NULL, sample_nobs = NULL,
                           debug = FALSE) {
  goric_merMod(object, ..., hypotheses = hypotheses, comparison = comparison,
               type = type, VCOV = VCOV, sample_nobs = sample_nobs, debug = debug,
               class_name = "glmerMod",
               # variance components (+ dispersion parameter, if any)
               nuis_fun = function() {
                 length(object@theta) +
                   as.numeric(family(object)$family %in% c("gaussian", "Gamma", "inverse.gaussian"))
               })
}


# object of class lmerMod -----------------------------------------------------
goric.lmerMod <- function(object, ..., hypotheses = NULL,
                          comparison = NULL, type = "gorica", 
                          VCOV = NULL, sample_nobs = NULL,
                          debug = FALSE) {
  goric_merMod(object, ..., hypotheses = hypotheses, comparison = comparison,
               type = type, VCOV = VCOV, sample_nobs = sample_nobs, debug = debug,
               class_name = "lmerMod",
               # variance components + residual variance
               nuis_fun = function() length(object@theta) + 1)
}


# object of class effectlite --------------------------------------------------
goric.effectlite <- function(object, ..., hypotheses = NULL,
                             comparison = NULL, type = "gorica", 
                             sample_nobs = NULL, debug = FALSE) {
   
  # For a tutorial, see 'Tutorial_GORICA_restriktor_EffectLiteR' and the folder
  # 'GORICA for EffectLiteR' on https://github.com/rebeccakuiper/Tutorials
  # (referred to in goric.Rd).

    
  # Check on type and possibly change
  type <- check.type(type, class = "effectlite") # "EffectLiteR") 
  
  est <- object@results@est[colnames(object@results@vcov.def)]
  # message on which parameter names can be used in the hypotheses
  ELR_names_message <- paste0(
    "The hypotheses should be specified using the effectlite parameter names; \n",
    "that is, one or more of the following parameter names: ",
    paste(colnames(object@results@vcov.def), collapse = ", "), ".")
  constr <- tryCatch(
    con_constraints(
      model       = est,
      VCOV        = object@results@vcov.def,
      constraints = hypotheses
    ),
    error = function(e) {
      # (the text of the message can be wrapped over several lines)
      if (grepl("unknown label", gsub("\\s+", " ", conditionMessage(e)), fixed = TRUE)) {
        stop(paste0("restriktor ERROR: ", sub("^.*?ERROR: ", "", conditionMessage(e)), "\n",
                    ELR_names_message), call. = FALSE)
      }
      stop(e)
    })
  
  Amat <- constr$Amat
  involved <- colSums(abs(Amat)) != 0
  
  if (!any(involved)) {
    stop(paste0("restriktor ERROR: No parameters involved in the hypotheses. \n",
                ELR_names_message), call. = FALSE)
  }
  
  # message VCOV
  message.VCOV(object)
  
  # sample_nobs (needed for type = "goricac")
  if (type == "goricac") {
    # total sample size: the effectlite parameter 'N' (the number of 
    # observations used in the analysis)
    N <- as.numeric(object@results@est["N"])
    if (is.na(N)) N <- lavInspect(object@results@lavresults, what = "ntotal")
    sample_nobs <- check_N_with_sample_nobs(N, sample_nobs)
  }
  
  # Maak de objectList aan en voeg de vereiste elementen toe
  objectList <- list(
    object = est[involved], #object@results@est[involved],                 
    VCOV = object@results@vcov.def[involved, involved, drop = FALSE],
    sample_nobs = sample_nobs,
    hypotheses = hypotheses,
    comparison = comparison,
    type = type,
    debug = debug
  )
  
  attr(objectList$object, "class_org") <- "effectlite" #"EffectLiteR"
  
  # Voeg extra argumenten toe aan de objectList
  # (a specified VCOV is not used: warning)
  extraArgs <- goric_drop_ignored_VCOV(list(...), "an effectlite object")
  objectList <- c(objectList, extraArgs)
  
  # number of nuisance parameters (needed for type = "goricac"), unless
  # specified by the user: the free parameters of the underlying lavaan model
  # that are not involved in the hypotheses (as in goric.lavaan())
  objectList <- add_nr_nuis_param(objectList, type, function() {
    lav <- object@results@lavresults
    pt <- parTable(lav)
    free_labels <- unique(c(pt$label[pt$free > 0L & pt$label != ""],
                            pt$plabel[pt$free > 0L]))
    n_involved_free <- sum(names(est)[involved] %in% free_labels)
    max(0, lavInspect(lav, what = "npar") - n_involved_free)
  })
  
  # Roep de goric.default functie aan met de samengestelde lijst
  res <- do.call(goric.default, objectList)
  
  res
}


# For type = "goricac" with a fitted model of another class than lm (whose
# estimates are passed on to goric.default()): derive the number of nuisance
# parameters (nr_nuis_param) from the model, unless the user specified it.
# If it cannot be derived (NULL), goric.default() asks the user for it.
add_nr_nuis_param <- function(objectList, type, nuis_fun) {
  if (identical(type, "goricac") && is.null(objectList$nr_nuis_param)) {
    nr <- tryCatch(nuis_fun(), error = function(e) NULL)
    if (!is.null(nr)) {
      objectList$nr_nuis_param <- nr
    }
  }
  objectList
}


# A covariance matrix (VCOV) that is specified together with a fitted model
# (e.g., an lm, lavaan, lme4, or rma object) is not used: the covariance 
# matrix of the estimates is then derived from the fitted model. A warning 
# says so (instead of ignoring it silently) and how another covariance matrix
# (e.g., a robust one) can be used. Returns 'args' without VCOV.
goric_drop_ignored_VCOV <- function(args, what) {
  if (!is.null(args[["VCOV"]])) {
    warning("\nrestriktor WARNING: the argument 'VCOV' is ignored for ", what, 
            ": the covariance matrix of the estimates is derived from the fitted ",
            "model. To use another covariance matrix (e.g., a robust one), specify ",
            "the estimates and their covariance matrix as input: ",
            "goric(<named estimates>, VCOV = <covariance matrix>, ...).", call. = FALSE)
  }
  args[["VCOV"]] <- NULL
  args
}


# type = 'goric' or 'goricc' for a fitted model: the log-likelihood is 
# needed. It is not available for a glm with a quasi family (quasi, 
# quasibinomial, quasipoisson), for which the GORICA(C) can be used.
goric_check_loglik_available <- function(object, type) {
  if (!(type %in% c("goric", "goricc")) || !inherits(object, "glm")) {
    return(invisible(TRUE))
  }
  fam <- tryCatch(family(object)$family, error = function(e) NULL)
  ll  <- tryCatch(as.numeric(logLik(object)), error = function(e) NA_real_)
  if (isTRUE(startsWith(as.character(fam), "quasi")) || length(ll) != 1L || is.na(ll)) {
    stop("\nrestriktor ERROR: type = '", type, "' needs the log-likelihood of the ",
         "model, which is not available for a glm with family '", 
         if (is.null(fam)) "unknown" else fam, "' (quasi-likelihood). ",
         "Use type = 'gorica' (or 'goricac') instead, which is based on the ",
         "estimates and their covariance matrix.", call. = FALSE)
  }
  invisible(TRUE)
}
