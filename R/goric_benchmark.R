benchmark <- function(object, model_type = c("asymp", "means"), ...) {

  model_type <- match.arg(model_type, c("asymp", "means"))

  # 'pop_es' (population effect sizes) belongs to model_type = "means". Passed
  # on to benchmark_asymp(), it would be taken for its argument 'pop_est' (by
  # partial matching of argument names).
  if (model_type == "asymp" && "pop_es" %in% names(list(...))) {
    stop("\nrestriktor ERROR: The argument 'pop_es' (population effect sizes) is only used ",
         "for model_type = \"means\". For model_type = \"asymp\" (the default), please use ",
         "'pop_est' (population parameter values).", call. = FALSE)
  }

  if (model_type == "means") {
    # An intercept is allowed when goric() was run on an lm object: the
    # group means are then derived from the parameters (see
    # setup_means_benchmark() and group_means()). Without an lm object, the
    # estimates must be the group means themselves (no intercept); this is
    # checked in setup_means_benchmark().
    benchmark_means(object, ...)
  } else if (model_type == "asymp") {
    benchmark_asymp(object, ...)
  }
}


benchmark_means <- function(object, pop_es = NULL, ratio_pop_means = NULL,
                            group_size = NULL, alt_group_size = NULL,
                            # The hypothesis benchmark() output (percentiles,
                            # rates, overlap) is computed relative to: its
                            # name (as it appears in object$result$model,
                            # e.g. "H2"; a safeguard row such as
                            # "unconstrained"/"complement" is also valid) or
                            # its 1-based row index. NULL (default): the
                            # best-supported hypothesis overall
                            # (which.max(object$result[, 7])), as before.
                            # See resolve_ref_hypo() (goric_benchmark_utilities.R).
                            Href = NULL,
                            quant = NULL, iter = NULL,
                            control = list(),
                            ncpus = 1, seed = NULL,
                            iter_adequacy_band = c(0.495, 0.505),
                            iter_stability_tol = 1,
                            iter_min = 500, iter_step = 100, iter_max = 2000,
                            # Threshold q used for the 'hypothesis_rate' output field. 
                            # Still allowing a different threshold to be requested at
                            # print time without rerunning the bootstrap.
                            hypo_rate_threshold = 1,
                            # Same mechanism but for the 'rate_rlw' output field
                            # Deliberately not named/called a "hypothesis rate": 
                            # unlike rgw, rlw isn't used (directly) for hypothesis selection.
                            threshold_rlw = 1,
                            # Prior model probabilities used in the (re-)calculated
                            # and simulated goric() calls; NULL (default) means: the
                            # ones of 'object' (object$priorICweights), such that the
                            # benchmarks are based on the same priors as the sample value.
                            priorICweights = NULL, ...) {

  # iter = NULL (the default): start at 500 draws and grow by 100 at a time,
  # up to 2000, stopping as soon as the "Observed" population's benchmark
  # looks adequate -- see run_benchmark_simulation(). A user-supplied numeric
  # 'iter' is used as-is (single fixed-size run, as before).
  check_benchmark_iter(iter)
  check_benchmark_iter_args(iter_min, iter_step, iter_max, iter_stability_tol, iter_adequacy_band)
  user_iter <- iter

  # Checks of the object and of the arguments (before anything is computed or
  # changed): the class of the object, 'control', 'quant', 'ncpus', the
  # thresholds, and that there is something to compare.
  check_benchmark_common_args(object, control, quant, ncpus,
                              hypo_rate_threshold, threshold_rlw)
  # 'pop_est', 'sample_size', 'alt_sample_size' and 'H_NE' are arguments for
  # model_type = "asymp"; here, the populations are given by 'pop_es' and the
  # sizes by 'group_size' and 'alt_group_size'.
  ldots_bm <- list(...)
  asymp_args <- intersect(c("pop_est", "sample_size", "alt_sample_size", "H_NE"), names(ldots_bm))
  if (length(asymp_args) > 0L) {
    stop("\nrestriktor ERROR: The argument(s) ", paste0("'", asymp_args, "'", collapse = ", "),
         " are only used for model_type = \"asymp\". For model_type = \"means\", please use ",
         "'pop_es' (population effect sizes), and 'group_size' and 'alt_group_size' ",
         "(group sizes).", call. = FALSE)
  }
  if (!is.null(pop_es) &&
      (!is.numeric(pop_es) || length(pop_es) < 1L || anyNA(pop_es) ||
       any(!is.finite(pop_es)) || any(pop_es < 0))) {
    stop("\nrestriktor ERROR: The argument 'pop_es' should consist of non-negative number(s): ",
         "the population effect size(s) (Cohen's f).", call. = FALSE)
  }
  if (!is.null(ratio_pop_means) &&
      (!is.numeric(ratio_pop_means) || anyNA(ratio_pop_means) || any(!is.finite(ratio_pop_means)))) {
    stop("\nrestriktor ERROR: The argument 'ratio_pop_means' should consist of numbers ",
         "(one per group; no missing values).", call. = FALSE)
  }
  check_benchmark_size(group_size, "group_size")
  check_benchmark_size(alt_group_size, "alt_group_size")

  # (an empty control list: use the control options of the goric object)
  if (length(control) == 0) {
    control <- object$objectList[[1]]$control
  }

  mix_weights <- attr(object$objectList[[1]]$wt.bar, "method")
  penalty_factor <- object$penalty_factor
  # Use the same prior model probabilities as in the goric object (unless
  # specified otherwise), in the re-calculated and the simulated goric() calls.
  if (is.null(priorICweights)) {
    priorICweights <- object$priorICweights
  }

  # With a 'seed', the state of the random number generator of the user is
  # restored on exit (see con_rng.R): the benchmark is then reproducible
  # without changing the random numbers the user draws afterwards. Without a
  # 'seed', the draws come from (and advance) the user's random number stream.
  if (!is.null(seed)) {
    old_rng <- con_rng_state()
    on.exit(con_rng_restore(old_rng), add = TRUE)
    set.seed(seed)
  }
  if (!exists(".Random.seed", envir = .GlobalEnv)) runif(1)

  # If ncpus > 1 but no parallel plan is active yet, set one up for the
  # duration of this call (restored automatically on exit) so the
  # future_lapply() calls below actually run in parallel, instead of ncpus
  # being silently ignored and everything running sequentially regardless.
  # A plan the user already set up themselves (sequential or not) is left
  # untouched.
  # Without the (suggested) packages 'future' and 'future.apply', everything
  # runs sequentially (with a warning if ncpus > 1); see bm_setup_plan().
  restore_plan <- bm_setup_plan(ncpus)
  if (!is.null(restore_plan)) on.exit(restore_plan(), add = TRUE)

  # Hypotheses
  # the hypotheses as text or, if specified as such, as constraint matrices
  hypos <- benchmark_hypotheses(object)
  nr_hypos <- dim(object$result)[1]
  Heq <- object$Heq
  # Capture add_Hc *before* 'object' is reassigned below (object <- goric(...))
  # -- otherwise it's lost and the recomputed/simulated goric() calls below
  # silently collapse the add_Hc row structure back down to a plain
  # comparison = "none" result (see goric_benchmark.R history for the bug
  # this caused: a dimension mismatch in benchmark()).
  add_Hc <- object$add_Hc

  # Group means, group sizes, and the link between the group means and the
  # parameters: group means = L %*% est. The model may contain an intercept,
  # multiple factors and/or covariates when goric() was run on an lm object;
  # see setup_means_benchmark() (goric_benchmark_utilities.R).
  setup <- setup_means_benchmark(object, group_size = group_size,
                                 alt_group_size = alt_group_size)
  est <- setup$est            # parameter estimates (hypotheses are on these)
  VCOV <- setup$VCOV          # their covariance matrix (based on N, not N-k)
  L <- setup$L
  N <- setup$N                # group sizes (alt_group_size, if specified)
  s2 <- setup$s2              # residual variance per group
  group_means <- setup$group_means
  ngroups <- length(group_means)
  if (!is.null(ratio_pop_means) && length(ratio_pop_means) != ngroups) {
    stop("\nrestriktor ERROR: 'ratio_pop_means' should be of length ", ngroups,
         " (the number of groups: ", paste(names(group_means), collapse = ", "),
         ").", call. = FALSE)
  }
  # The sample gorica(c) value must also be adjusted when alt_group_size is
  # specified; therefore, below, a new goric-object is fitted with est,
  # VCOV, and (if goricac) N.

  # (re-)calculate gorica(c) if:
  # - goric(c) not yet gorica(c)
  # - if adjusted sample size
  # Will do it anyway
  #
  # If needed, adjust type from goric(c) to gorica(c)
  type <- switch(object$type,
                 "goric" = {
                   message("\nrestriktor Message: 'goric' has been converted to 'gorica': the benchmarks are based on ",
                           "the estimates and their covariance matrix. For the penalties of the GORIC(A)(C), ",
                           "see the argument 'type' in ?goric.")
                   "gorica"
                 },
                 "goricc" = {
                   message("\nrestriktor Message: 'goricc' has been converted to 'goricac': the benchmarks are based on ",
                           "the estimates and their covariance matrix. For the penalties of the GORIC(A)(C), ",
                           "see the argument 'type' in ?goric.")
                   "goricac"
                 },
                 object$type)
  #
  # (re-)calculate gorica(c)
  object <-
    goric_keep_rng(
      est,
      CI = FALSE, # no CIs needed for the re-calculated object
      posthoc = FALSE, # no post-hoc analysis needed for the re-calculated object
      VCOV = VCOV, # based on N not N-k
      sample_nobs = sum(N), # Needed for type = "goricac": the total sample size (sum of the group sizes)
      # number of nuisance parameters of the original model (type = "goricac")
      nr_nuis_param = nr_nuis_param_object(object),
      hypotheses = hypos,
      comparison = object$comparison,
      type = type,
      control = control,
      mix_weights = mix_weights,
      penalty_factor = penalty_factor,
      priorICweights = priorICweights,
      #Heq = FALSE,
      Heq = Heq,
      add_Hc = add_Hc,
      # already checked once on the user's original add_Hc fit; see the
      # NOTE above parallel_benchmark_draw()'s internal goric() call in
      # goric_benchmark_utilities.R for the full rationale.
      check_add_Hc = FALSE,
      ...
    )

  # Pre-parsed form of 'hypos', reused for every draw inside the Monte Carlo
  # loop below instead of re-parsing the same constraint-syntax text from
  # scratch on each one -- see precompute_hypos_for_simulation()'s comment
  # (goric_benchmark_utilities.R) for why this is safe and how much it
  # saves. 'hypos' itself (text) is left untouched and still used for the
  # one-off calculate_error_probability() call below.
  hypos_for_sim <- precompute_hypos_for_simulation(object, hypos, Heq)

  ## Compute observed Cohens f (of the group means)
  # The observed effect size is based on the group sizes of the data. When
  # alt_group_size is specified, Cohen's f of the same (observed) group means
  # differs for those group sizes; that one is used for the default
  # 'Observed' population (such that its means are the observed ones), and
  # it is reported separately.
  cohens_f_observed <- compute_cohens_f_s2(group_means, setup$N_data, s2)
  cohens_f_alt_group_size <- if (is.null(alt_group_size)) NULL else compute_cohens_f_s2(group_means, N, s2)
  cohens_f_pop_default <- if (is.null(alt_group_size)) cohens_f_observed else cohens_f_alt_group_size

  # effect size population
  if (is.null(pop_es)) {
    pop_es <- c(0, cohens_f_pop_default)
    names(pop_es) <- c("No effect", "Observed")
  } else {
    # The effect sizes are used in increasing order (the names are kept). So,
    # without a population named "Observed", the reference population (see
    # determine_overlap_reference()) is the one with the largest effect size.
    pop_es <- sort(pop_es)
  }

  # Assign names to pop_es if they are null or empty strings.
  # Note: without any names, the populations are called "PES_1", "PES_2", ...;
  # if only some of the names are missing, those populations are called
  # "PE_1", "PE_2", ... (as for the rows of 'pop_est' in benchmark_asymp()).
  # These two prefixes differ for historical reasons; they are kept, since the
  # names are part of the output (names of the list elements).
  rnames <- names(pop_es)
  if (is.null(rnames)) {
    rnames <- paste0("PES_", seq_len(length(pop_es)))
    names(pop_es) <- rnames
  } else {
    empty_names <- rnames == ""
    if (any(empty_names)) {
      rnames[empty_names] <- paste0("PE_", seq_len(sum(empty_names)))
      names(pop_es) <- rnames
    }
  }
  rnames <- unique_population_names(rnames, "pop_es")
  names(pop_es) <- rnames

  es <- pop_es
  nr_es <- length(es)

  # Population values of the parameters (used in the simulation) such that
  # the implied group means have effect size pop_es and the same pattern as
  # the observed group means; see generate_pop_parameters().
  est_pop_all <- t(sapply(pop_es, function(x) {
    generate_pop_parameters(est, L, N, s2, target_f = x,
                            ratio_pop_means = ratio_pop_means)
  }))
  colnames(est_pop_all) <- names(est)
  rownames(est_pop_all) <- paste0("pop_es = ", pop_es)
  # implied population group means
  means_pop_all <- est_pop_all %*% t(L)
  colnames(means_pop_all) <- names(group_means)

  # preferred (best-supported) hypothesis overall -- always computed, since
  # it is shown alongside 'Href' in the output whenever the two differ (see
  # print.benchmark()), regardless of whether 'Href' was supplied.
  best_hypo <- which.max(result_ic_weights(object$result))
  best_hypo_name <- object$result$model[best_hypo]
  # The hypothesis benchmark() output is actually computed relative to:
  # 'Href' if the user supplied one, the preferred/best-supported one
  # otherwise (the original, only behavior).
  pref_hypo <- if (is.null(Href)) best_hypo else resolve_ref_hypo(object, Href, "Href")
  pref_hypo_name <- object$result$model[pref_hypo]
  href_is_custom <- !is.null(Href) && !identical(pref_hypo, best_hypo)

  if (is.null(quant)) {
    quant <- c(.05, .35, .50, .65, .95)
    names_quant <- c("Sample", "5%", "35%", "50%", "65%", "95%")
  } else {
    names_quant <- c("Sample", paste0(as.character(quant*100), "%"))
  }

  # The draws use the same type (gorica or goricac) as the sample value.
  sim <- run_benchmark_simulation(
    type = type, sample_nobs = sum(N),
    nr_nuis_param = nr_nuis_param_object(object),
    nr_es = nr_es, rnames = rnames, name_prefix = "pop_es = ",
    center_matrix = est_pop_all, colnames_vec = names(est),
    VCOV = VCOV, hypos = hypos_for_sim, pref_hypo = pref_hypo,
    comparison = object$comparison, control = control,
    mix_weights = mix_weights, penalty_factor = penalty_factor, Heq = Heq,
    priorICweights = priorICweights,
    object = object, iter = user_iter,
    es_labels = paste0(es, " (", names(es), ")"),
    band = iter_adequacy_band,
    stability_tol = iter_stability_tol,
    iter_min = iter_min, iter_step = iter_step, iter_max = iter_max,
    add_Hc = add_Hc,
    ...
  )
  parallel_function_results <- sim$parallel_function_results
  iter <- sim$iter # final number of draws actually used, per category

  # get benchmark results
  benchmark_results <- get_results_benchmark(parallel_function_results,
                                             object, pref_hypo,
                                             pref_hypo_name, quant,
                                             names_quant, nr_hypos,
                                             hypo_rate_threshold = hypo_rate_threshold,
                                             threshold_rlw = threshold_rlw)

  if (!is.null(user_iter)) {
    # Fixed 'iter': run_benchmark_simulation() does not auto-grow or message
    # in this case, so do the (non-growing) adequacy check here instead.
    bias_check <- check_iter_adequacy(benchmark_results, "pop_es = Observed", iter,
                        band = iter_adequacy_band,
                        iter_min = iter_min, iter_step = iter_step, iter_max = iter_max,
                        stability_tol = iter_stability_tol,
                        control = control)
  } else {
    bias_check <- list(median_bias_check_gw = sim$median_bias_check_gw,
                       median_bias_check_lw = sim$median_bias_check_lw)
  }

  # compute error probability
  error_prob <- calculate_error_probability(object, hypos, pref_hypo,
                                            est = est,
                                            VCOV, control, ...)

  # residual error variance
  # var_e <- as.vector(diag(VCOV)[1])
  # var_e_data <- as.vector(diag(VCOV_orig)[1])
  # This is used as reference value, because the diag. elements will differ if group sizes differ
  
  OUT <- list(
    type = object$type,
    comparison = object$comparison,
    ngroups = ngroups,
    group_size = group_size_matrix(N, setup$definitions),
    group_means_observed = group_means,
    #ratio_group_means.data = ratio_data,
    cohens_f_observed = cohens_f_observed,
    cohens_f_alt_group_size = cohens_f_alt_group_size,
    # weighted fit: the group sizes are effective group sizes (sums of the
    # weights, rescaled to a mean of 1); see setup_means_benchmark()
    weighted_fit = isTRUE(setup$weighted_fit),
    # draws in which goric() gave a warning (these are kept): number per
    # population and the first warning message
    n_warned_draws = sim$n_warned_draws,
    draw_warnings = sim$draw_warnings,
    #res_var_observed = var_e_data,
    pop_es = pop_es, 
    pop_group_means = means_pop_all,
    pop_parameters = est_pop_all,
    group_means_definitions = setup$definitions,
    continuous_vars = setup$continuous_vars,
    ratio_pop_means = ratio_pop_means,
    #res_var_pop = var_e,
    pref_hypo_name = pref_hypo_name,
    best_hypo_name = best_hypo_name,
    href_is_custom = href_is_custom,
    error_prob_pref_hypo = error_prob,
    # Grouped by family (rather than one flat field per output_type x family)
    # so the object doesn't sprawl into ~40 top-level names -- each family is
    # one list, indexed by output_type ("goric_weights", "ratio_goric_weights",
    # etc.), and each output_type's value is, as before, a list indexed by
    # pop_es/pop_est category, giving a matrix with one row per alternative
    # hypothesis (self-comparison row dropped) for the "matrix" output_types
    # (ratio_goric_weights, ratio_ll_weights, ratio_ll_weights_ge1,
    # ratio_goric_weights_log, ratio_ll_weights_log, difLL, absdifLL) --
    # nesting the family this way does not change that row structure at all,
    # so this still works the same with 3+ hypotheses (multiple pairwise
    # comparisons -> multiple rows) as it did with the flat field names.
    benchmarks = list(
      goric_weights = benchmark_results$benchmarks_gw,
      ll_weights = benchmark_results$benchmarks_lw,
      ratio_goric_weights = benchmark_results$benchmarks_rgw,
      ratio_ll_weights = benchmark_results$benchmarks_rlw,
      ratio_ll_weights_ge1 = benchmark_results$benchmarks_rlw_ge1,
      ratio_goric_weights_log = benchmark_results$benchmarks_rgw_log,
      ratio_ll_weights_log = benchmark_results$benchmarks_rlw_log,
      difLL = benchmark_results$benchmarks_difLL,
      absdifLL = benchmark_results$benchmarks_absdifLL
    ),
    combined_values = benchmark_results$combined_values,
    #
    pctl_Sample = list(
      goric_weights = benchmark_results$pctl_Sample_gw,
      ll_weights = benchmark_results$pctl_Sample_lw,
      ratio_goric_weights = benchmark_results$pctl_Sample_rgw,
      ratio_ll_weights = benchmark_results$pctl_Sample_rlw,
      ratio_ll_weights_ge1 = benchmark_results$pctl_Sample_rlw_ge1,
      ratio_goric_weights_log = benchmark_results$pctl_Sample_rgw_log,
      ratio_ll_weights_log = benchmark_results$pctl_Sample_rlw_log,
      difLL = benchmark_results$pctl_Sample_difLL,
      absdifLL = benchmark_results$pctl_Sample_absdifLL
    ),
    #
    pctl_medianRefPop = list(
      goric_weights = benchmark_results$pctl_medianRefPop_gw,
      ll_weights = benchmark_results$pctl_medianRefPop_lw,
      ratio_goric_weights = benchmark_results$pctl_medianRefPop_rgw,
      ratio_ll_weights = benchmark_results$pctl_medianRefPop_rlw,
      ratio_ll_weights_ge1 = benchmark_results$pctl_medianRefPop_rlw_ge1,
      ratio_goric_weights_log = benchmark_results$pctl_medianRefPop_rgw_log,
      ratio_ll_weights_log = benchmark_results$pctl_medianRefPop_rlw_log,
      difLL = benchmark_results$pctl_medianRefPop_difLL,
      absdifLL = benchmark_results$pctl_medianRefPop_absdifLL
    ),
    #
    # No ratio_ll_weights_ge1/absdifLL here -- overlap (vs. the reference
    # population) was never computed for those two folded/"ge1"-"ge0"
    # variants, same as before this restructuring. 'reference' (which
    # population "with <name>" refers to) lives here too now, rather than as
    # its own stray top-level field, since it's overlap-family metadata.
    overlap = list(
      goric_weights = benchmark_results$overlap_gw,
      ll_weights = benchmark_results$overlap_lw,
      ratio_goric_weights = benchmark_results$overlap_rgw,
      ratio_ll_weights = benchmark_results$overlap_rlw,
      ratio_goric_weights_log = benchmark_results$overlap_rgw_log,
      ratio_ll_weights_log = benchmark_results$overlap_rlw_log,
      difLL = benchmark_results$overlap_ld,
      reference = benchmark_results$overlap_reference_pop
    ),
    #
    hypothesis_rate = benchmark_results$hypothesis_rate,
    hypo_rate_threshold = benchmark_results$hypo_rate_threshold,
    rate_rlw = benchmark_results$rate_rlw,
    threshold_rlw = benchmark_results$threshold_rlw,
    hypothesis_rate_band = benchmark_results$hypothesis_rate_band,
    rate_rlw_band = benchmark_results$rate_rlw_band,
    #
    median_bias_check_gw = bias_check$median_bias_check_gw,
    median_bias_check_lw = bias_check$median_bias_check_lw,
    #
    iter = iter
  )

  class(OUT) <- c("benchmark_means", "benchmark", "list")
  return(OUT)
}




## asymp
benchmark_asymp <- function(object, pop_est = NULL, sample_size = NULL,
                            alt_sample_size = NULL,
                            # The hypothesis benchmark() output (percentiles,
                            # rates, overlap) is computed relative to: its
                            # name (as it appears in object$result$model,
                            # e.g. "H2"; a safeguard row such as
                            # "unconstrained"/"complement" is also valid) or
                            # its 1-based row index. NULL (default): the
                            # best-supported hypothesis overall
                            # (which.max(object$result[, 7])), as before.
                            # By default, 'Href' ALSO determines which
                            # hypothesis the default "No inequalities"
                            # population (when pop_est = NULL) is projected
                            # from -- see 'H_NE' to use a different one for
                            # just that. See resolve_ref_hypo()
                            # (goric_benchmark_utilities.R).
                            Href = NULL,
                            # Which hypothesis the default "No inequalities"
                            # population (pop_est = NULL) is projected from,
                            # if this should differ from 'Href' (name or row
                            # index, same as 'Href'). NULL (default): use
                            # 'Href' itself (or, if that is also NULL, the
                            # best-supported hypothesis overall) -- i.e. the
                            # same hypothesis as the main output by default.
                            # Ignored when 'pop_est' is supplied directly.
                            H_NE = NULL,
                            quant = NULL, iter = NULL,
                            control = list(),
                            ncpus = 1, seed = NULL,
                            iter_adequacy_band = c(0.495, 0.505),
                            iter_stability_tol = 1,
                            iter_min = 500, iter_step = 100, iter_max = 2000,
                            # See benchmark_means()'s 'hypo_rate_threshold' for the full
                            # rationale -- same argument, same default, same
                            # x$hypo_rate_threshold output field.
                            hypo_rate_threshold = 1,
                            # See benchmark_means()'s 'threshold_rlw' for the full
                            # rationale -- same argument, same default, same
                            # x$threshold_rlw output field.
                            threshold_rlw = 1,
                            # Prior model probabilities used in the (re-)calculated
                            # and simulated goric() calls; NULL (default) means: the
                            # ones of 'object' (object$priorICweights), such that the
                            # benchmarks are based on the same priors as the sample value.
                            priorICweights = NULL, ...) {

  # iter = NULL (the default): start at 500 draws and grow by 100 at a time,
  # up to 2000, stopping as soon as the "Observed" population's benchmark
  # looks adequate -- see run_benchmark_simulation(). A user-supplied numeric
  # 'iter' is used as-is (single fixed-size run, as before).
  check_benchmark_iter(iter)
  check_benchmark_iter_args(iter_min, iter_step, iter_max, iter_stability_tol, iter_adequacy_band)
  user_iter <- iter

  # 'group_size' and 'alt_group_size' are arguments for model_type = "means"
  # (ANOVA models, i.e., group means); here, the (total) sample size is
  # given by 'sample_size' and 'alt_sample_size'.
  ldots_bm <- list(...)
  if (any(c("group_size", "alt_group_size") %in% names(ldots_bm))) {
    stop("\nrestriktor ERROR: The arguments 'group_size' and 'alt_group_size' are only used ",
         "for model_type = \"means\" (i.e., an ANOVA model with group means). For ",
         "model_type = \"asymp\", please use 'sample_size' and 'alt_sample_size' ",
         "(the total sample size) instead.", call. = FALSE)
  }
  # 'pop_es' (population effect sizes; model_type = "means") written in the
  # call would be taken for 'pop_est' by partial matching of argument names.
  if ("pop_es" %in% names(sys.call())) {
    stop("\nrestriktor ERROR: The argument 'pop_es' (population effect sizes) is only used ",
         "for model_type = \"means\". For model_type = \"asymp\", please use 'pop_est' ",
         "(population parameter values).", call. = FALSE)
  }

  # Checks of the object and of the arguments (before anything is computed or
  # changed): the class of the object, 'control', 'quant', 'ncpus', the
  # thresholds, and that there is something to compare.
  check_benchmark_common_args(object, control, quant, ncpus,
                              hypo_rate_threshold, threshold_rlw)
  check_benchmark_size(sample_size, "sample_size")
  check_benchmark_size(alt_sample_size, "alt_sample_size")
    
  # (an empty control list: use the control options of the goric object)
  if (length(control) == 0) {
    control <- object$objectList[[1]]$control
  }
  
  mix_weights <- attr(object$objectList[[1]]$wt.bar, "method")
  penalty_factor <- object$penalty_factor
  # Use the same prior model probabilities as in the goric object (unless
  # specified otherwise), in the re-calculated and the simulated goric() calls.
  if (is.null(priorICweights)) {
    priorICweights <- object$priorICweights
  }
  
  # With a 'seed', the state of the random number generator of the user is
  # restored on exit (see benchmark_means()).
  if (!is.null(seed)) {
    old_rng <- con_rng_state()
    on.exit(con_rng_restore(old_rng), add = TRUE)
    set.seed(seed)
  }
  if (!exists(".Random.seed", envir = .GlobalEnv)) runif(1)
  
  # If ncpus > 1 but no parallel plan is active yet, set one up for the
  # duration of this call (restored automatically on exit) so the
  # future_lapply() calls below actually run in parallel, instead of ncpus
  # being silently ignored and everything running sequentially regardless.
  # A plan the user already set up themselves (sequential or not) is left
  # untouched.
  # Without the (suggested) packages 'future' and 'future.apply', everything
  # runs sequentially (with a warning if ncpus > 1); see bm_setup_plan().
  restore_plan <- bm_setup_plan(ncpus)
  if (!is.null(restore_plan)) on.exit(restore_plan(), add = TRUE)

  VCOV <- object$VCOV
  # Note that -- assuming an lm object was used -- VCOV is the unbiased cov.mx estimate.
  # It is also mentioned in tutorials, so if user specified it, they could have made this asjustment....
  # the hypotheses as text or, if specified as such, as constraint matrices
  hypos <- benchmark_hypotheses(object)
  
  nr_hypos <- dim(object$result)[1]
  Heq <- object$Heq
  comparison <- object$comparison
  # Capture add_Hc *before* 'object' is reassigned below (object <- goric(...))
  # -- otherwise it's lost and the recomputed/simulated goric() calls below
  # silently collapse the add_Hc row structure back down to a plain
  # comparison = "none" result (see goric_benchmark.R history for the bug
  # this caused: a dimension mismatch in benchmark()).
  add_Hc <- object$add_Hc
  type <- object$type
  # (for an mlm, the coefficient matrix becomes a named vector, in the order
  # of VCOV; see mlm_coef_vector())
  est_sample <- mlm_coef_vector(object$b.unrestr)
  n_coef <- length(est_sample)
  
  if (is.null(pop_est)) {
    #NE <- theta_restricted(theta = est_sample, V = VCOV, R = object$constraints[[1]], rhs = object$rhs[[1]])
    # TO determine pop_est, we need the constraint matrix for the hypothesis
    # the "No inequalities" population is projected from: 'H_NE' if supplied,
    # else 'Href' (so the main output and the baseline population use the
    # SAME hypothesis by default), else the preferred hypothesis overall
    # (which.max(object$result[, 7])), exactly as before when neither is set.
    NE_hypo <- if (!is.null(H_NE)) {
      resolve_ref_hypo(object, H_NE, "H_NE")
    } else if (!is.null(Href)) {
      resolve_ref_hypo(object, Href, "Href")
    } else {
      which.max(result_ic_weights(object$result))
    }

    # object$constraints/$rhs only have one entry per *specified* hypothesis
    # (one per name in object$objectNames) -- not one for an implicit
    # safeguard row. If the preferred row is such a safeguard, use:
    #  - add_Hc: the add_Hc reference hypothesis itself,
    #    since the complement is defined relative to it.
    #  - comparison = "complement": the (only) specified hypothesis.
    #  - comparison = "unconstrained": the best-supported (highest
    #    GORIC(A) weight) *among the specified* hypotheses,
    #    rendering a message since this may not be interesting for the user.
    if (NE_hypo > length(object$constraints)) {
      if (!is.null(object$add_Hc)) {
        fallback_name <- object$add_Hc
        #safeguard_desc <- paste0("the complement of ", sQuote(fallback_name))
        #fallback_reason <- "the add_Hc reference hypothesis"
      } else if (identical(object$comparison, "complement")) {
        fallback_name <- object$objectNames[1]
        #safeguard_desc <- "the complement (of that one hypothesis)"
        #fallback_reason <- "the only specified hypothesis"
      } else {
        best_among_specified <- which.max(result_ic_weights(object$result)[seq_along(object$constraints)])
        fallback_name <- object$objectNames[best_among_specified]
        #safeguard_desc <- "the unconstrained model"
        #fallback_reason <- "the best-supported (highest GORIC(A) weight) of the specified hypotheses"
        message(
          "\nrestriktor Message: The preferred hypothesis is the unconstrained. ",
          "The 'No inequalities' population is based on the best hypothesis of the specified ones. ",
          "Supply your own 'pop_est' argument if you want a different 'No inequalities' population estimate."
        )
      }
      # # Message for all three cases, but only for unc of interest, so done there/above
      # message(paste0(
      #   "\nrestriktor Message: The preferred hypothesis/model is the safeguard (",
      #   safeguard_desc, "), which has no constraint matrix of its own to derive ",
      #   "a 'No-effect' population from. Falling back to ", sQuote(fallback_name),
      #   " (", fallback_reason, ") for this purpose instead. Supply your own ",
      #   "'pop_est' argument if you want a different 'No-effect' population estimate."
      # ))
      NE_hypo <- which(object$objectNames == fallback_name)
    }

    # Inequalities become equalities (constants/cut-offs are kept), a range
    # restriction becomes an equality at the middle of the range, and
    # linearly dependent rows are removed (see ne_equalities()).
    NE_con <- ne_equalities(R = object$constraints[[NE_hypo]], 
                            rhs = object$rhs[[NE_hypo]],
                            neq = object$neq[[NE_hypo]])
    NE <- theta_restricted(theta = est_sample, V = VCOV, R = NE_con$R, rhs = NE_con$rhs)
    # Note that VCOV is the unbiased cov.mx estimate.
    pop_est <- matrix(rbind(NE, est_sample), nrow = 2)
    # Named "No inequalities" rather than "No effect": this population is
    # constructed by replacing the inequality constraints of the best
    # hypothesis by equalities (see theta_restricted() above), which is not
    # the same as a true absence of effect -- the equality-constrained point
    # can still represent a real, nonzero effect.
    row.names(pop_est) <- c("No inequalities", "Observed")
  } else {
    # a data frame is used as a matrix (one population per row)
    if (is.data.frame(pop_est)) {
      pop_est <- as.matrix(pop_est)
    }
    if (!is.numeric(pop_est)) {
      stop("\nrestriktor ERROR: The argument 'pop_est' should be numeric: a vector, or a matrix ",
           "or data frame with one population per row.", call. = FALSE)
    }
    if (is.vector(pop_est)) {
      pop_est <- matrix(pop_est, nrow = 1, ncol = length(pop_est))
    }
    if (length(dim(pop_est)) != 2L || nrow(pop_est) < 1L) {
      stop("\nrestriktor ERROR: The argument 'pop_est' does not contain a population: it should ",
           "be a vector, or a matrix or data frame with (at least) one population per row.",
           call. = FALSE)
    }
    if (anyNA(pop_est) || any(!is.finite(pop_est))) {
      stop("\nrestriktor ERROR: The argument 'pop_est' contains missing or infinite values.",
           call. = FALSE)
    }
  }
  
  if (ncol(pop_est) != length(est_sample)) {
    stop(paste("\nrestriktor ERROR: The number of columns in pop_est (", ncol(pop_est), 
               ") does not match the length of est_sample (", length(est_sample), ").", sep = ""), call. = FALSE)
  }
  
  rnames <- row.names(pop_est)
  if (is.null(rnames)) {
    rnames <- paste0("PE_", seq_len(nrow(pop_est)))
    row.names(pop_est) <- rnames
  } else {
    empty_names <- rnames == ""
    if (any(empty_names)) {
      rnames[empty_names] <- paste0("PE_", seq_len(sum(empty_names)))
      row.names(pop_est) <- rnames
    }
  }  
  rnames <- unique_population_names(rnames, "pop_est")
  row.names(pop_est) <- rnames
  
  colnames(pop_est) <- names(est_sample)
  N <- object$sample_nobs #length(object$model.org$residuals)
  # The sample size used in the penalties (type = "goricac"): as in goric(),
  # a 'sample_nobs' specified there is used (also when it differs from the
  # sample size of the fitted model).
  N_pen <- N
  # When the goric object is based on a fitted model, the covariance matrix of
  # the estimates belongs to the sample size of that model; that sample size
  # is then used for the covariance matrix (also when another 'sample_nobs' 
  # was specified in goric()).
  sample_size_note <- NULL
  N_model <- NULL
  if (!is.null(object$model.org)) {
    # With missing = "fiml" in goric(), the covariance matrix of the estimates
    # is based on the FIML sample size (all cases), not on the number of
    # complete cases of the fitted model.
    fiml_N <- object$objectList[[1]]$fiml$N
    N_model <- if (!is.null(fiml_N)) {
      fiml_N
    } else {
      tryCatch(stats::nobs(object$model.org), error = function(e) NULL)
    }
    if (!(is.numeric(N_model) && length(N_model) == 1L && is.finite(N_model) && N_model > 0)) {
      N_model <- NULL
    }
  }
  if (!is.null(N_model)) {
    if (!is.null(N) && length(N) == 1L && !isTRUE(all.equal(as.numeric(N), as.numeric(N_model)))) {
      message("\nrestriktor Message: The sample size in the goric object (sample_nobs = ", N, 
              ") differs from the sample size of the fitted model (N = ", N_model, 
              "). As in goric(), the specified value is used for the penalties (type = 'goricac'); ",
              "the covariance matrix of the estimates (and its rescaling via 'alt_sample_size') ",
              "is based on the fitted model.")
    }
    N <- N_model
  }
  # A user-specified 'sample_size' is only used when the sample size is not
  # available from the goric object; otherwise it is ignored (with a
  # message, which is also shown in the printed output).
  if (!is.null(sample_size) && !is.null(N) && !all(N == 0)) {
    if (!isTRUE(all.equal(as.numeric(sum(sample_size)), as.numeric(sum(N))))) {
      sample_size_note <- paste0("The argument 'sample_size' (", paste(sample_size, collapse = ", "), 
                                 ") is ignored: the sample size of the goric object", 
                                 if (!is.null(N_model)) " (i.e., of the fitted model)" else "", 
                                 ", N = ", paste(N, collapse = ", "), ", is used.")
      message("\nrestriktor Message: ", sample_size_note)
    }
  }
  
  # modeltype
  type <- switch(object$type,
                 "goric" = {
                   message("\nrestriktor Message: 'goric' has been converted to 'gorica': the benchmarks are based on ",
                           "the estimates and their covariance matrix. For the penalties of the GORIC(A)(C), ",
                           "see the argument 'type' in ?goric.")
                   "gorica"
                 },
                 "goricc" = {
                   message("\nrestriktor Message: 'goricc' has been converted to 'goricac': the benchmarks are based on ",
                           "the estimates and their covariance matrix. For the penalties of the GORIC(A)(C), ",
                           "see the argument 'type' in ?goric.")
                   "goricac"
                 },
                 object$type)
  
  
  # Controleer op alternatieve steekproefgrootte
  if (!is.null(alt_sample_size)) {
    # Controleer of de originele steekproefgrootte beschikbaar is
    if (is.null(N) || all(N == 0)) {
      if (is.null(sample_size)) {
        stop("\nrestriktor ERROR: Please provide the original sample size(s) using the argument `sample_size`.", call. = FALSE)
      }
      N <- sample_size
    }
    # Rescale VCOV to the alternative sample size(s); see
    # rescale_VCOV_sample_size() (goric_benchmark_utilities.R). With one value
    # per parameter (e.g., group sizes when the parameters are group means),
    # each parameter is rescaled with its own sample size.
    rescaled <- rescale_VCOV_sample_size(VCOV, N, alt_sample_size)
    VCOV <- rescaled$VCOV
    N <- rescaled$N
    # The alternative sample size is used in the penalties as well.
    N_pen <- N
  } 

  # Herbereken met goric-functie
  object <- goric_keep_rng(
    est_sample,
    CI = FALSE, # no CIs needed for the re-calculated object
    posthoc = FALSE, # no post-hoc analysis needed for the re-calculated object
    VCOV = VCOV,
    # Needed for type = "goricac": the total sample size (the sum, when one 
    # sample size per parameter, e.g., group sizes, is used).
    sample_nobs = if (is.null(N_pen)) NULL else sum(N_pen),
    # number of nuisance parameters of the original model (type = "goricac")
    nr_nuis_param = nr_nuis_param_object(object),
    hypotheses = hypos,
    comparison = comparison,
    type = type,
    control = control,
    mix_weights = mix_weights,
    penalty_factor = penalty_factor,
    priorICweights = priorICweights,
    Heq = Heq,
    add_Hc = add_Hc,
    # already checked once on the user's original add_Hc fit; see the NOTE
    # above parallel_benchmark_draw()'s internal goric() call in
    # goric_benchmark_utilities.R for the full rationale.
    check_add_Hc = FALSE,
    ...
  )

  # Pre-parsed form of 'hypos', reused for every draw inside the Monte Carlo
  # loop below instead of re-parsing the same constraint-syntax text from
  # scratch on each one -- see precompute_hypos_for_simulation()'s comment
  # (goric_benchmark_utilities.R) for why this is safe and how much it
  # saves. 'hypos' itself (text) is left untouched and still used for the
  # one-off calculate_error_probability() call below.
  hypos_for_sim <- precompute_hypos_for_simulation(object, hypos, Heq)

  if (is.null(quant)) {
    quant <- c(.05, .35, .50, .65, .95)
    names_quant <- c("Sample", "5%", "35%", "50%", "65%", "95%")
  } else {
    names_quant <- c("Sample", paste0(as.character(quant*100), "%"))
  }
  
  # Preferred (best-supported) hypothesis overall -- always computed, since
  # it is shown alongside 'Href' in the output whenever the two differ (see
  # print.benchmark()), regardless of whether 'Href' was supplied. Resolved
  # against THIS (re-computed) 'object', not reused from the NE_hypo block
  # above: 'object' was reassigned (object <- goric(...)) in between, and
  # while its hypotheses/comparison are unchanged (so a name still resolves
  # to the same hypothesis), re-resolving here rather than carrying over a
  # raw row index is the more robust choice.
  best_hypo <- which.max(result_ic_weights(object$result))
  best_hypo_name <- object$result$model[best_hypo]
  # The hypothesis benchmark() output is actually computed relative to:
  # 'Href' if the user supplied one, the preferred/best-supported one
  # otherwise (the original, only behavior).
  pref_hypo <- if (is.null(Href)) best_hypo else resolve_ref_hypo(object, Href, "Href")
  pref_hypo_name <- object$result$model[pref_hypo]
  href_is_custom <- !is.null(Href) && !identical(pref_hypo, best_hypo)

  nr_es  <- nrow(pop_est)

  # The draws use the same type (gorica or goricac) as the sample value.
  sim <- run_benchmark_simulation(
    type = type, sample_nobs = if (is.null(N_pen)) NULL else sum(N_pen),
    nr_nuis_param = nr_nuis_param_object(object),
    nr_es = nr_es, rnames = rnames, name_prefix = "pop_est = ",
    center_matrix = pop_est, colnames_vec = names(est_sample),
    VCOV = VCOV, hypos = hypos_for_sim, pref_hypo = pref_hypo,
    comparison = comparison, control = control,
    mix_weights = mix_weights, penalty_factor = penalty_factor, Heq = Heq,
    priorICweights = priorICweights,
    object = object, iter = user_iter,
    band = iter_adequacy_band,
    stability_tol = iter_stability_tol,
    iter_min = iter_min, iter_step = iter_step, iter_max = iter_max,
    add_Hc = add_Hc,
    ...
  )
  parallel_function_results <- sim$parallel_function_results
  iter <- sim$iter # final number of draws actually used, per category

  benchmark_results <- get_results_benchmark(parallel_function_results, object, pref_hypo,
                                             pref_hypo_name, quant, names_quant, nr_hypos,
                                             hypo_rate_threshold = hypo_rate_threshold,
                                             threshold_rlw = threshold_rlw)

  if (!is.null(user_iter)) {
    # Fixed 'iter': run_benchmark_simulation() does not auto-grow or message
    # in this case, so do the (non-growing) adequacy check here instead.
    bias_check <- check_iter_adequacy(benchmark_results, "pop_est = Observed", iter,
                        band = iter_adequacy_band,
                        iter_min = iter_min, iter_step = iter_step, iter_max = iter_max,
                        stability_tol = iter_stability_tol,
                        control = control)
  } else {
    bias_check <- list(median_bias_check_gw = sim$median_bias_check_gw,
                       median_bias_check_lw = sim$median_bias_check_lw)
  }

  error_prob <- calculate_error_probability(object, hypos, pref_hypo,
                                            est = est_sample, VCOV, control, ...)
  
  OUT <- list(
    type = object$type,
    comparison = object$comparison,
    n_coef = n_coef,
    sample_size = N,
    sample_size_note = sample_size_note,
    # draws in which goric() gave a warning (these are kept): number per
    # population and the first warning message
    n_warned_draws = sim$n_warned_draws,
    draw_warnings = sim$draw_warnings,
    pop_est = pop_est,
    pop_VCOV = VCOV,
    pref_hypo_name = pref_hypo_name,
    best_hypo_name = best_hypo_name,
    href_is_custom = href_is_custom,
    error_prob_pref_hypo = error_prob,
    # Grouped by family (rather than one flat field per output_type x family)
    # so the object doesn't sprawl into ~40 top-level names -- each family is
    # one list, indexed by output_type ("goric_weights", "ratio_goric_weights",
    # etc.), and each output_type's value is, as before, a list indexed by
    # pop_es/pop_est category, giving a matrix with one row per alternative
    # hypothesis (self-comparison row dropped) for the "matrix" output_types
    # (ratio_goric_weights, ratio_ll_weights, ratio_ll_weights_ge1,
    # ratio_goric_weights_log, ratio_ll_weights_log, difLL, absdifLL) --
    # nesting the family this way does not change that row structure at all,
    # so this still works the same with 3+ hypotheses (multiple pairwise
    # comparisons -> multiple rows) as it did with the flat field names.
    benchmarks = list(
      goric_weights = benchmark_results$benchmarks_gw,
      ll_weights = benchmark_results$benchmarks_lw,
      ratio_goric_weights = benchmark_results$benchmarks_rgw,
      ratio_ll_weights = benchmark_results$benchmarks_rlw,
      ratio_ll_weights_ge1 = benchmark_results$benchmarks_rlw_ge1,
      ratio_goric_weights_log = benchmark_results$benchmarks_rgw_log,
      ratio_ll_weights_log = benchmark_results$benchmarks_rlw_log,
      difLL = benchmark_results$benchmarks_difLL,
      absdifLL = benchmark_results$benchmarks_absdifLL
    ),
    combined_values = benchmark_results$combined_values,
    #
    pctl_Sample = list(
      goric_weights = benchmark_results$pctl_Sample_gw,
      ll_weights = benchmark_results$pctl_Sample_lw,
      ratio_goric_weights = benchmark_results$pctl_Sample_rgw,
      ratio_ll_weights = benchmark_results$pctl_Sample_rlw,
      ratio_ll_weights_ge1 = benchmark_results$pctl_Sample_rlw_ge1,
      ratio_goric_weights_log = benchmark_results$pctl_Sample_rgw_log,
      ratio_ll_weights_log = benchmark_results$pctl_Sample_rlw_log,
      difLL = benchmark_results$pctl_Sample_difLL,
      absdifLL = benchmark_results$pctl_Sample_absdifLL
    ),
    #
    pctl_medianRefPop = list(
      goric_weights = benchmark_results$pctl_medianRefPop_gw,
      ll_weights = benchmark_results$pctl_medianRefPop_lw,
      ratio_goric_weights = benchmark_results$pctl_medianRefPop_rgw,
      ratio_ll_weights = benchmark_results$pctl_medianRefPop_rlw,
      ratio_ll_weights_ge1 = benchmark_results$pctl_medianRefPop_rlw_ge1,
      ratio_goric_weights_log = benchmark_results$pctl_medianRefPop_rgw_log,
      ratio_ll_weights_log = benchmark_results$pctl_medianRefPop_rlw_log,
      difLL = benchmark_results$pctl_medianRefPop_difLL,
      absdifLL = benchmark_results$pctl_medianRefPop_absdifLL
    ),
    #
    # No ratio_ll_weights_ge1/absdifLL here -- overlap (vs. the reference
    # population) was never computed for those two folded/"ge1"-"ge0"
    # variants, same as before this restructuring. 'reference' (which
    # population "with <name>" refers to) lives here too now, rather than as
    # its own stray top-level field, since it's overlap-family metadata.
    overlap = list(
      goric_weights = benchmark_results$overlap_gw,
      ll_weights = benchmark_results$overlap_lw,
      ratio_goric_weights = benchmark_results$overlap_rgw,
      ratio_ll_weights = benchmark_results$overlap_rlw,
      ratio_goric_weights_log = benchmark_results$overlap_rgw_log,
      ratio_ll_weights_log = benchmark_results$overlap_rlw_log,
      difLL = benchmark_results$overlap_ld,
      reference = benchmark_results$overlap_reference_pop
    ),
    #
    hypothesis_rate = benchmark_results$hypothesis_rate,
    hypo_rate_threshold = benchmark_results$hypo_rate_threshold,
    rate_rlw = benchmark_results$rate_rlw,
    threshold_rlw = benchmark_results$threshold_rlw,
    hypothesis_rate_band = benchmark_results$hypothesis_rate_band,
    rate_rlw_band = benchmark_results$rate_rlw_band,
    #
    median_bias_check_gw = bias_check$median_bias_check_gw,
    median_bias_check_lw = bias_check$median_bias_check_lw,
    #
    iter = iter
  )

  class(OUT) <- c("benchmark_asymp", "benchmark", "list")
  return(OUT)
}


# Sets up a parallel future plan for benchmark() when ncpus > 1 and no
# parallel plan is active yet. Returns a function that restores the previous
# plan (to be called on exit), or NULL when nothing was changed. Without the
# suggested packages 'future' and 'future.apply' the benchmarks are computed
# sequentially; with ncpus > 1 the user gets a warning about that.
bm_setup_plan <- function(ncpus) {
  check_benchmark_ncpus(ncpus)
  if (is.null(ncpus) || ncpus <= 1) {
    return(NULL)
  }
  if (!has_suggested("future.apply")) {
    warning("restriktor WARNING: ncpus = ", ncpus, " requires the packages ",
            "'future' and 'future.apply', which are not installed. The ",
            "benchmarks are computed sequentially. To compute them in ",
            "parallel, install them with install.packages(\"future.apply\").",
            call. = FALSE)
    return(NULL)
  }
  if (!inherits(future::plan(), "sequential")) {
    return(NULL)
  }
  current_plan <- future::plan()
  # If setting up the plan fails (e.g., the workers cannot be started), the
  # plan of the user is restored before the error is passed on; otherwise a
  # broken plan would stay in place for the rest of the session.
  plan_ok <- FALSE
  on.exit(if (!plan_ok) future::plan(current_plan), add = TRUE)
  # Forked processes ('multicore') where these are supported; separate R
  # sessions ('multisession') otherwise: on Windows, and where forking is not
  # supported or unsafe (e.g., in RStudio, where a 'multicore' plan would
  # silently run sequentially). supportsMulticore() is called from parallelly
  # (a dependency of future, so installed with it): the re-export in future is
  # deprecated since future 1.83.0 and gives a warning.
  if (.Platform$OS.type != "windows" && has_suggested("parallelly") &&
      isTRUE(parallelly::supportsMulticore())) {
    future::plan(future::multicore, workers = ncpus)
  } else {
    future::plan(future::multisession, workers = ncpus)
  }
  plan_ok <- TRUE
  function() future::plan(current_plan)
}
