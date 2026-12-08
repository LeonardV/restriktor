print.benchmark <- function(x, output_type = c("rgw", "gw", "lw", "rlw", "ld",
                                               "rgw_log", "rlw_log", "all"),
                            hypo_rate_threshold = NULL,
                            threshold_rlw = NULL, color = NULL,
                            percentiles = NULL, ...) {

  # Ensure the object is of class 'benchmark_means'
  if (!inherits(x, "benchmark")) {
    stop("Invalid object. The object should be of class 'benchmark'.", call. = FALSE)
  }

  # The object as it was passed in. print() returns it (invisibly), with only
  # the rates recomputed at the thresholds of this call (see the end of this
  # function); 'x' itself is changed below for printing purposes only (extra
  # columns in the tables, rates of the baseline population set to NA).
  x_org <- x
  
  # No line breaks in the text of the benchmark output (irrespective of the
  # width of the console): the wrapping of long lines (see output_wrap.R) is 
  # switched off here, since it made the notes (e.g., on the hypothesis rate)
  # unpleasant to read in combination with the wide tables.
  old_lw <- options(restriktor.linewidth = Inf)
  on.exit(options(old_lw), add = TRUE)

  output_type <- match.arg(output_type, c("rgw", "gw", "lw", "rlw", "ld",
                                          "rgw_log", "rlw_log", "all"))

  # x$benchmarks/x$pctl_Sample/x$pctl_medianRefPop/x$overlap are nested list
  # fields (e.g. x$benchmarks$goric_weights) since the output was
  # restructured this way -- an older benchmark_means()/benchmark_asymp()
  # object (from before that change -- still held in an R session, or
  # reloaded from a saved .RData/.rds file) instead has flat fields like
  # x$benchmarks_goric_weights, so x$benchmarks$goric_weights silently
  # evaluates to NULL for it (R's '$' does not error on a missing list
  # field). Left unchecked that would print every section as empty rather
  # than fail loudly, so catch it here instead (see plot.benchmark()'s
  # matching check for the full rationale).
  if (is.null(x$benchmarks) || is.null(x$benchmarks$goric_weights)) {
    stop("\nrestriktor ERROR: 'x' does not have the expected x$benchmarks$goric_weights ",
         "field. This usually means 'x' is a benchmark object computed with an older ",
         "version of benchmark_means()/benchmark_asymp() (from before its output was ",
         "restructured into nested benchmarks/pctl_Sample/pctl_medianRefPop/overlap ",
         "lists) -- e.g. one still held in your R session, or reloaded from a saved ",
         ".RData/.rds file. Please rerun benchmark_means()/benchmark_asymp() to get a ",
         "fresh benchmark object, then call print() on that.", call. = FALSE)
  }

  ldots <- list(...)

  # Threshold q for the printed hypothesis rate. Defaults (NULL) to whatever
  # threshold the object itself was built with -- x$hypo_rate_threshold,
  # set via benchmark_means()/benchmark_asymp()'s own 'hypo_rate_threshold'
  # argument, falling back to 1 for objects built before that argument
  # existed (x$hypo_rate_threshold missing) -- so a plain print(x) matches
  # x$hypothesis_rate without having to repeat the threshold. Passing
  # hypo_rate_threshold explicitly here still overrides it for just this
  # print call, without rerunning the (often expensive) bootstrap, as shown
  # in the Guidelines vignette.
  if (is.null(hypo_rate_threshold)) {
    hypo_rate_threshold <- if (!is.null(x$hypo_rate_threshold)) x$hypo_rate_threshold else 1
  }
  # Same idea, but for the rlw-based 'rate_rlw' column (own
  # threshold, independent of hypo_rate_threshold.
  if (is.null(threshold_rlw)) {
    threshold_rlw <- if (!is.null(x$threshold_rlw)) x$threshold_rlw else 1
  }
  check_benchmark_threshold(hypo_rate_threshold, "hypo_rate_threshold")
  check_benchmark_threshold(threshold_rlw, "threshold_rlw")
  check_benchmark_probs(percentiles, "percentiles")

  # compute hypothesis rate
  # x$hypothesis_rate already exists on the object itself (benchmark_means()/
  # benchmark_asymp() now store it via get_results_benchmark(), computed at
  # x$hypo_rate_threshold), but it's recomputed here regardless so that a
  # caller-supplied hypo_rate_threshold different from that is honored for
  # this print call -- this local recomputation is not saved back onto the
  # original object.
  x$hypothesis_rate <- lapply(x$combined_values$rgw_combined,
                              calculate_hypothesis_rate, q = hypo_rate_threshold)
  # Same recomputation, for the rlw-based rate_rlw column.
  x$rate_rlw <- lapply(x$combined_values$rlw_combined,
                                 calculate_hypothesis_rate, q = threshold_rlw)
  # Sensitivity check of both rates: discard the draws whose ratio lies in
  # the multiplicative band [threshold/1.1, threshold*1.1] (the near-ties);
  # see calculate_hypothesis_rate_band(). Recomputed here as well, so that it
  # matches the thresholds used in this print call; returned (invisibly) as
  # x$hypothesis_rate_band and x$rate_rlw_band.
  x$hypothesis_rate_band <- lapply(x$combined_values$rgw_combined,
                                   calculate_hypothesis_rate_band, q = hypo_rate_threshold)
  x$rate_rlw_band <- lapply(x$combined_values$rlw_combined,
                            calculate_hypothesis_rate_band, q = threshold_rlw)
  # The returned object: the original one with these rates (for all
  # populations, including the baseline one) and the thresholds they belong to.
  x_org$hypothesis_rate <- x$hypothesis_rate
  x_org$rate_rlw <- x$rate_rlw
  x_org$hypothesis_rate_band <- x$hypothesis_rate_band
  x_org$rate_rlw_band <- x$rate_rlw_band
  x_org$hypo_rate_threshold <- hypo_rate_threshold
  x_org$threshold_rlw <- threshold_rlw

  # no effect / no inequalities names
  # benchmark_means() names this baseline category "pop_es = No effect"
  # (ES = 0 -- genuinely no effect); benchmark_asymp() names its own
  # baseline category "pop_est = No inequalities" (the inequality
  # constraints replaced by equalities, which is not the same thing as "no
  # effect" -- the equality-constrained point can still represent a real,
  # nonzero effect).
  #
  # This NA-ing (and the column-drop further below) only ever affects what
  # gets printed/returned by THIS print() call's local copy of x -- the
  # object's own x$hypothesis_rate field (set by benchmark_means()/
  # benchmark_asymp()) keeps the real computed value for this baseline
  # category too, for a user who wants it without it being printed.
  NE_names <- names(x$hypothesis_rate) %in% c("pop_est = No inequalities", "pop_es = No effect")
  x$hypothesis_rate[NE_names] <- as.numeric(NA)
  # rate_rlw is hidden for the baseline category for the same reason.
  x$rate_rlw[NE_names] <- as.numeric(NA)
  x$hypothesis_rate_band[NE_names] <- NULL
  x$rate_rlw_band[NE_names] <- NULL
  
  # number of failed bootstrap runs
  empty_lists_count <- sapply(x$combined_values$gw_combined, function(x) { 
    attr(x, "empty_lists_count") } )
  #max_empty_lists_count <- max(empty_lists_count)
  
  model_type <- class(x)[1]
  goric_type <- toupper(x$type)
  pref_hypo <- x$pref_hypo_name
  # TRUE only when the user supplied 'Href'/'H_NE' AND it actually differs
  # from the best-supported hypothesis overall (x$best_hypo_name) -- i.e.
  # only then does the output need to distinguish "the hypothesis everything
  # below is computed relative to" from "the hypothesis that actually won".
  # best_hypo_name may be absent on an object saved by an older package
  # version (Href/H_NE did not exist yet) -- isTRUE()/the NULL-coalescing
  # below keep that case behaving exactly as before.
  best_hypo <- x$best_hypo_name
  href_is_custom <- isTRUE(x$href_is_custom)
  # "Reference Hypothesis" when the user deliberately picked a hypothesis
  # other than the best-supported one (so "Preferred" would be misleading);
  # "Preferred Hypothesis" otherwise, exactly as before.
  hypo_label <- if (href_is_custom) "Reference Hypothesis" else "Preferred Hypothesis"
  error_prob_pref_hypo <- x$error_prob_pref_hypo
  error_prob_pref_hypo <- 
    if (!is.numeric(error_prob_pref_hypo)) {
      "The unconstrained is preferred and has no complement, it contains all possible orderings."
    } else if (error_prob_pref_hypo < 0.001) {
      "<.001"
    } else {
      sprintf("%.3f", error_prob_pref_hypo)
    }
  
  # means specific
  if (inherits(x, "benchmark_means")) {
    formatted_values <- sprintf("%.3f", x$pop_es)
    ratio_pop_means <- x$ratio_pop_means
    group_size <- x$group_size
    ngroups <- x$ngroups
    cohens_f_observed <- x$cohens_f_observed
  } else if (inherits(x, "benchmark_asymp")) {
    pop_est <- x$pop_est
    formatted_values <- sprintf("%.3f", pop_est)
    dim(formatted_values) <- dim(pop_est)
    dimnames(formatted_values) <- dimnames(pop_est)
    group_size <- x$sample_size
    ngroups <- x$n_coef
  } 
  
  output_format <- ldots$output_format
  if (is.null(output_format)) {
    output_format <- "console"
  }
  if (!is.character(output_format) || length(output_format) != 1L ||
      !output_format %in% c("console", "html", "latex")) {
    stop("\nrestriktor ERROR: The argument 'output_format' should be \"console\" (the default), ",
         "\"html\" or \"latex\".", call. = FALSE)
  }

  # Colours. By default (color = NULL), ANSI colour codes are only used for
  # output_format = "console" when the output goes to a console that is
  # expected to show them (see bm_use_color(); not in R Markdown / knitr, not
  # in non-interactive sessions and not in captured output, where the codes
  # would show up as stray characters). color = TRUE / FALSE switches the
  # colours on / off regardless; the option 'restriktor.color' sets the
  # default. For "html" and "latex" the colour markup was asked for by
  # choosing that format, so it is used unless color = FALSE.
  if (is.null(color)) {
    color <- if (output_format == "console") bm_use_color() else TRUE
  }
  if (!is.logical(color) || length(color) != 1L || is.na(color)) {
    stop("\nrestriktor ERROR: The argument 'color' should be TRUE, FALSE or NULL.", call. = FALSE)
  }

  # ANSI escape codes for console colors
  if (color) {
    # ANSI escape codes for console colors
    if (output_format == "console") {
      blue <- "\033[34m"
      green <- "\033[32m"
      orange <- "\033[38;5;214m"
      reset <- "\033[0m"
    } else if (output_format == "html") {
      blue <- "<span style='color:blue'>"
      green <- "<span style='color:green'>"
      orange <- "<span style='color:orange'>"
      reset <- "</span>"
    } else if (output_format == "latex") {
      blue <- "\\textcolor{blue}{"
      green <- "\\textcolor{green}{"
      orange <- "\\textcolor{orange}{"
      reset <- "}"
    }
  } else {
    # R Markdown cannot handle color codes (console, html and latex)
    blue <- green <- orange <- reset <- ""
  }
  
  text_gw  <- paste0("Benchmark: Percentiles of ", orange, goric_type, " Weights", blue, " for the ", hypo_label, " '", pref_hypo, "'")
  text_lw  <- paste0("Benchmark: Percentiles of ", orange, "Log-likelihood Weights", blue, " for the ", hypo_label, " '", pref_hypo, "'")
  # "(rgw)" spells out the abbreviation used elsewhere for this same
  # quantity -- e.g. the "Hypothesis rate (rgw > <threshold>)" column header
  # further down this section -- so it's clear at a glance what 'rgw'
  # refers to. Kept inside the orange-colored span (same colors as before,
  # just extended slightly) since it's clarifying the highlighted weight
  # name, not a separate piece of the sentence.
  text_rgw <- paste0("Benchmark: Percentiles of ", orange, "Ratio-of-", goric_type, "-weights (rgw)", blue, " for the ", hypo_label, " '", pref_hypo, "'")
  text_rlw <- paste0("Benchmark: Percentiles of ", orange, "Ratio-of-log-likelihood-weights", blue, " for the ", hypo_label, " '", pref_hypo, "'")
  text_ld  <- paste0("Benchmark: Percentiles of ", orange, "Differences in Log-likelihood Values", blue, " for the ", hypo_label, " '", pref_hypo, "'")
  text_rgw_log <- paste0("Benchmark: Percentiles of ", orange, "Log(Ratio-of-", goric_type, "-weights)", blue, " for the ", hypo_label, " '", pref_hypo, "'")
  text_rlw_log <- paste0("Benchmark: Percentiles of ", orange, "Log(Ratio-of-log-likelihood-weights)", blue, " for the ", hypo_label, " '", pref_hypo, "'")

  # Sub-headers for the two blocks every output_type section below is split
  # into (see combine_population_tables()/print_block1_table()/
  # print_block2_table()/print_block_header() in
  # goric_benchmark_utilities.R): block 1 is the raw "Sample" value plus the
  # percentile-distribution columns, as ONE shared table across every
  # population (with "Population" -- shown once per population -- and
  # "Hypotheses comparison" as leading columns); block 2 is the
  # percentile-rank comparisons (where the Sample value and the reference
  # population's median fall within those distributions), the overlap with
  # the reference population, and the hypothesis/rate column, in the same
  # combined layout.
  block1_header <- "Percentiles distributions"
  block2_header <- "Percentile & overlap comparisons"

  cat("\n")
  #cat(strrep("=", 70), "\n")
  cat(paste0(blue, "Benchmark Results", reset), "\n")
  cat(strrep("-", 70), "\n")
  # When the user picked a reference hypothesis ('Href') that is not the
  # best-supported one, name both: the chosen reference (everything below is
  # computed relative to it) and the one that actually won on this data, so
  # neither reading is left implicit (per Rebecca: "perhaps better: mention
  # both").
  if (href_is_custom && !is.null(best_hypo)) {
    cat(sprintf("%s: %s%s%s (best-supported overall: %s%s%s)\n",
                hypo_label, green, pref_hypo, reset, green, best_hypo, reset))
  } else {
    cat(sprintf("%s: %s%s%s\n", hypo_label, green, pref_hypo, reset))
  }
  # number of draws (iterations) used per benchmark population
  if (!is.null(x$iter)) {
    cat(sprintf("Number of iterations (draws) per benchmark: %s%s%s\n", green, x$iter, reset))
  }
  # (based on the GORICA(C), like the benchmarks: benchmark() re-computes the
  # GORICA(C) from the estimates and their covariance matrix)
  cat(sprintf("Error probability %s vs. Complement (based on the %s): %s%s%s\n",
              hypo_label, goric_type, green, error_prob_pref_hypo, reset))
  if (inherits(x, "benchmark_means")) {
    cat(sprintf("Number of Groups: %s%s%s\n", green, ngroups, reset))
  } else {
    #if (group_size != "") {
    if (!is.null(group_size)) {
      cat(sprintf("Sample Size: %s%s%s\n", green, paste(group_size, collapse = ", "), reset))
      if (!is.null(x$sample_size_note)) {
        cat("Note: ", x$sample_size_note, "\n", sep = "")
      }
    } 
    cat(sprintf("Number of Parameters: %s%s%s\n", green, ngroups, reset))
  }
  if (inherits(x, "benchmark_means")) {
    gm_obs <- x$group_means_observed
    if (!is.null(gm_obs)) {
      # one row per group: its name, the levels of the grouping variables
      # (if available), the group size, and the observed group mean
      gtab <- data.frame(group = names(gm_obs), stringsAsFactors = FALSE)
      defs <- x$group_means_definitions
      if (!is.null(defs) && identical(defs$name, names(gm_obs))) {
        lev_cols <- setdiff(names(defs), c("name", "definition", "n"))
        gtab <- cbind(gtab, defs[, lev_cols, drop = FALSE])
      }
      gtab$size <- as.vector(group_size)
      if (isTRUE(x$weighted_fit)) gtab$size <- round(gtab$size, 2)
      gtab$mean <- sprintf("%.3f", gm_obs)
      cat("Groups (size and observed mean):\n")
      out_lines <- capture.output(print(gtab, row.names = FALSE, right = FALSE))
      cat(paste0("  ", green, out_lines, reset, collapse = "\n"), "\n")
    } else {
      cat(sprintf("Group Sizes: %s%s%s\n", green, 
                  paste(if (isTRUE(x$weighted_fit)) round(group_size, 2) else group_size, collapse = ", "), reset))
    }
    if (isTRUE(x$weighted_fit)) {
      cat("Note: the model is a weighted fit; the group sizes are effective group sizes ",
          "(the sums of the weights per group, with the weights rescaled to a mean of 1).\n", sep = "")
    }
    if (length(x$continuous_vars) > 0L) {
      cat(sprintf("Group means are adjusted means at 0 for: %s%s%s\n", green,
                  paste(x$continuous_vars, collapse = ", "), reset))
    }
    if (!is.null(ratio_pop_means)) {
      cat(sprintf("Ratio of Population Means: %s%s%s\n", green, paste(sprintf("%.3f", ratio_pop_means), collapse = ", "), reset))
    }
    cat(sprintf("Population Effect-Sizes (Cohens f): %s%s%s\n", green,  paste(formatted_values, collapse = ", "), reset))
    cat(sprintf("Observed Effect-Size (Cohens f): %s%s%s\n", green, sprintf("%.3f", cohens_f_observed), reset))
    if (!is.null(x$cohens_f_alt_group_size)) {
      cat(sprintf("Effect-Size (Cohens f) of the observed means for alt_group_size: %s%s%s\n", green, 
                  sprintf("%.3f", x$cohens_f_alt_group_size), reset))
    }
  } else {
    print_formatted_matrix(formatted_values, green, reset)
  }
  #cat(strrep("-", 70), "\n")
  cat("\n")
  
# -------------------------------------------------------------------------
  R <- x$iter
  succesful_draws <- R - empty_lists_count
  if (any(succesful_draws < R)) { 
    cat("Number of requested bootstrap draws:", R, "\n")
    for (i in seq_along(succesful_draws)) {
      cat(sprintf("  Number of successful bootstrap draws for %*s: %s\n", 
                  10, names(succesful_draws)[i], succesful_draws[i]))
    }
    text_msg <- paste("Advice: If a substantial number of bootstrap draws fail to converge,", 
                      "it is advisable to increase the number of bootstrap iterations.")
    message("---\n", text_msg)
  }
  # draws in which goric() gave a warning; these are kept
  n_warned <- x$n_warned_draws
  if (!is.null(n_warned) && any(n_warned > 0)) {
    cat("Number of draws in which goric() gave a warning (these draws are kept):\n")
    for (i in which(n_warned > 0)) {
      cat(sprintf("  %s: %s\n", names(n_warned)[i], n_warned[i]))
    }
    if (length(x$draw_warnings) > 0) {
      cat("  First warning: ", x$draw_warnings[1], "\n", sep = "")
    }
    cat("\n")
  }

  # Normalize output_type to lowercase
  output_type <- tolower(output_type)

  # Header for the overlap column below: "Overlap with <reference population>".
  # x$overlap$reference is the population the overlap values were computed
  # against (see determine_overlap_reference() in goric_benchmark_utilities.R)
  # -- "Observed" when that category is present, else the last pop_es/pop_est
  # population supplied (e.g. "PES_2"). Strip the "pop_es = "/"pop_est = "
  # prefix the same way print_rounded_es_value() does for row labels, so the
  # header reads "Overlap with PES_2" rather than "Overlap with pop_es = PES_2".
  overlap_header <- if (!is.null(x$overlap$reference)) {
    paste0("Overlap with ", gsub("^(pop_es|pop_est) = ", "", x$overlap$reference))
  } else {
    "Overlap with Observed"
  }

  # Used only for the plain "rgw"/"rlw" sections: their table itself is on
  # the raw-ratio scale, but the "Overlap with ..." value shown there is
  # computed on the LOG-ratio draws instead (see the overlap_rgw/overlap_rlw
  # computation note in goric_benchmark_utilities.R -- the raw-ratio scale
  # makes the density-based overlap numerically unreliable), so the column
  # is labelled accordingly to avoid the value looking like it was computed
  # on the same scale as the rest of that table. The "rgw_log"/"rlw_log"
  # sections keep the plain overlap_header: there, the table and the
  # overlap value are already on the same (log) scale.
  overlap_header_log_scale <- paste0(overlap_header, " (log scale)")

  # Reference population used both for the "Overlap with ..." header above
  # and for combine_population_tables() below (its "(ref. pop.)" suffix on
  # the printed "Population" column).
  reference_pop_name <- x$overlap$reference

  # Raw (not percentile) value of the reference population's own median, for
  # the "Median ref. pop. (<value>)" column-header annotation in block 2 --
  # see print_block2_table()'s own comment for exactly when this is shown.
  # Recomputed fresh from x$combined_values (the raw bootstrap draws) rather
  # than rerunning the bootstrap. Same reference_pop_name used for the
  # "Overlap with ..." header above.
  get_median_ref_raw <- function(combined_list) {
    if (is.null(combined_list) || is.null(reference_pop_name) ||
        !(reference_pop_name %in% names(combined_list))) {
      return(NULL)
    }
    v <- combined_list[[reference_pop_name]]
    if (is.null(v)) return(NULL)
    if (is.null(dim(v))) {
      median(v, na.rm = TRUE)
    } else {
      apply(v, 2, median, na.rm = TRUE)
    }
  }

  # 'percentiles', if supplied, overrides which percentiles are shown in
  # every section below -- the "Sample" + percentile% columns are recomputed
  # from the raw bootstrap draws stored on the object (x$combined_values), the
  # same way plot.benchmark()'s own 'percentiles' argument already works (see
  # recompute_percentile_table() in goric_benchmark_utilities.R). This lets
  # you look at different percentiles than the ones 'quant' was set to back
  # when the (often expensive) benchmark object was computed, without
  # rerunning benchmark_means()/benchmark_asymp(). Leave at the default
  # (NULL) to keep using the percentiles the object was built with.
  recompute_section <- function(benchmarks_list, combined_list) {
    if (is.null(percentiles)) {
      return(benchmarks_list)
    }
    for (pop_es in names(benchmarks_list)) {
      benchmarks_list[[pop_es]] <- recompute_percentile_table(
        benchmarks_list[[pop_es]], combined_list[[pop_es]], percentiles
      )
    }
    benchmarks_list
  }

  # Print benchmarks for Goric-weights percentiles
  if ("all" %in% output_type || "gw" %in% output_type) {
    x$benchmarks$goric_weights <- recompute_section(x$benchmarks$goric_weights, x$combined_values$gw_combined)
    median_ref_raw_gw <- get_median_ref_raw(x$combined_values$gw_combined)
    for (pop_es in names(x$benchmarks$goric_weights)) {
      x$benchmarks$goric_weights[[pop_es]] <- cbind(
        x$benchmarks$goric_weights[[pop_es]],
        x$pctl_Sample$goric_weights[[pop_es]],
        x$pctl_medianRefPop$goric_weights[[pop_es]],
        overlap_column(
          x$overlap$goric_weights, pop_es, nrow(x$benchmarks$goric_weights[[pop_es]])
        )
      )
      colnames(x$benchmarks$goric_weights[[pop_es]])[
        ncol(x$benchmarks$goric_weights[[pop_es]])
      ] <- overlap_header
    }
    combined_gw <- combine_population_tables(x$benchmarks$goric_weights, reference_pop_name)
    print_section(
      text_gw,
      function() {
        cat("\n")
        print_block_header(block1_header, blue, reset)
        print_block1_table(combined_gw)
        print_block_header(block2_header, blue, reset)
        print_block2_table(combined_gw, median_ref_raw = median_ref_raw_gw)
      }, nchar(text_gw), text_color = blue, reset = reset
    )
  }

  # Print benchmarks for (unpenalized) log-likelihood-weight percentiles --
  # was computed all along (used internally by check_iter_adequacy()'s
  # too-low/not-converged diagnostics) but never exposed to the user or
  # printed here; only 'gw' (the GORIC(A) weight) had its own section.
  if ("all" %in% output_type || "lw" %in% output_type) {
    x$benchmarks$ll_weights <- recompute_section(x$benchmarks$ll_weights, x$combined_values$lw_combined)
    median_ref_raw_lw <- get_median_ref_raw(x$combined_values$lw_combined)
    for (pop_es in names(x$benchmarks$ll_weights)) {
      x$benchmarks$ll_weights[[pop_es]] <- cbind(
        x$benchmarks$ll_weights[[pop_es]],
        x$pctl_Sample$ll_weights[[pop_es]],
        x$pctl_medianRefPop$ll_weights[[pop_es]],
        overlap_column(
          x$overlap$ll_weights, pop_es, nrow(x$benchmarks$ll_weights[[pop_es]])
        )
      )
      colnames(x$benchmarks$ll_weights[[pop_es]])[
        ncol(x$benchmarks$ll_weights[[pop_es]])
      ] <- overlap_header
    }
    combined_lw <- combine_population_tables(x$benchmarks$ll_weights, reference_pop_name)
    print_section(
      text_lw,
      function() {
        cat("\n")
        print_block_header(block1_header, blue, reset)
        print_block1_table(combined_lw)
        print_block_header(block2_header, blue, reset)
        print_block2_table(combined_lw, median_ref_raw = median_ref_raw_lw)
      }, nchar(text_lw), text_color = blue, reset = reset
    )
  }

  # Print benchmarks for ratio Goric-weights percentiles
  if ("all" %in% output_type || "rgw" %in% output_type) {
    x$benchmarks$ratio_goric_weights <- recompute_section(x$benchmarks$ratio_goric_weights, x$combined_values$rgw_combined)
    median_ref_raw_rgw <- get_median_ref_raw(x$combined_values$rgw_combined)

    # Loop over alle sets in both benchmarks_ratio_goric_weights and hypothesis_rate
    for (pop_es_name in names(x$benchmarks$ratio_goric_weights)) {
      x$benchmarks$ratio_goric_weights[[pop_es_name]] <- cbind(
        x$benchmarks$ratio_goric_weights[[pop_es_name]],
        x$pctl_Sample$ratio_goric_weights[[pop_es_name]],
        x$pctl_medianRefPop$ratio_goric_weights[[pop_es_name]],
        hypothesis_rate = x$hypothesis_rate[[pop_es_name]], # x$hypothesis_rate
        overlap_column(
          x$overlap$ratio_goric_weights, pop_es_name,
          nrow(x$benchmarks$ratio_goric_weights[[pop_es_name]])
        )
      )
      colnames(x$benchmarks$ratio_goric_weights[[pop_es_name]])[
        ncol(x$benchmarks$ratio_goric_weights[[pop_es_name]])
      ] <- overlap_header_log_scale
    }

    # Note: the "No-effect" population's hypothesis_rate column used to be
    # dropped outright here (it has no alternative hypothesis to compare
    # against, so the rate is meaningless there) -- it's no longer dropped:
    # x$hypothesis_rate[NE_names] was already set to NA above, and
    # combine_population_tables()/format_value() now render that NA as a
    # blank cell within the shared "Hypothesis rate" column instead, so
    # every population keeps the same column set for the combined table
    # below.
    combined_rgw <- combine_population_tables(x$benchmarks$ratio_goric_weights, reference_pop_name)
    print_section(
      text_rgw,
      function() {
        cat("\n")
        print_block_header(block1_header, blue, reset)
        print_block1_table(combined_rgw)
        print_block_header(block2_header, blue, reset)
        print_block2_table(combined_rgw, hypo_rate_threshold = hypo_rate_threshold,
                           median_ref_raw = median_ref_raw_rgw)
      }, nchar(text_rgw), text_color = blue, reset = reset
    )
  }

  # Print benchmarks for log(ratio-GORIC(A)-weights) percentiles -- same
  # information as ratio-GORIC(A)-weights (rgw) above (it's just log(rgw)),
  # but on a scale-invariant, symmetric-around-0 scale that is better suited
  # to judging whether the preferred hypothesis and an alternative are
  # equally supported (rgw itself lives on a heavily right-skewed (0, Inf)
  # scale where '1' isn't a natural visual center; see the note above
  # get_results_benchmark()'s rgw_log/rlw_log computation in
  # goric_benchmark_utilities.R for the full rationale). No hypothesis_rate
  # column here, matching rlw/ld's (not rgw's) simpler layout.
  if ("all" %in% output_type || "rgw_log" %in% output_type) {
    x$benchmarks$ratio_goric_weights_log <- recompute_section(x$benchmarks$ratio_goric_weights_log, x$combined_values$rgw_log_combined)
    median_ref_raw_rgw_log <- get_median_ref_raw(x$combined_values$rgw_log_combined)
    for (pop_es in names(x$benchmarks$ratio_goric_weights_log)) {
      x$benchmarks$ratio_goric_weights_log[[pop_es]] <- cbind(
        x$benchmarks$ratio_goric_weights_log[[pop_es]],
        x$pctl_Sample$ratio_goric_weights_log[[pop_es]],
        x$pctl_medianRefPop$ratio_goric_weights_log[[pop_es]],
        overlap_column(
          x$overlap$ratio_goric_weights_log, pop_es,
          nrow(x$benchmarks$ratio_goric_weights_log[[pop_es]])
        )
      )
      colnames(x$benchmarks$ratio_goric_weights_log[[pop_es]])[
        ncol(x$benchmarks$ratio_goric_weights_log[[pop_es]])
      ] <- overlap_header
    }
    combined_rgw_log <- combine_population_tables(x$benchmarks$ratio_goric_weights_log, reference_pop_name)
    print_section(
      text_rgw_log,
      function() {
        cat("\n")
        print_block_header(block1_header, blue, reset)
        print_block1_table(combined_rgw_log)
        print_block_header(block2_header, blue, reset)
        print_block2_table(combined_rgw_log, median_ref_raw = median_ref_raw_rgw_log)
      }, nchar(text_rgw_log), text_color = blue, reset = reset
    )
  }

  # Print benchmarks for ratio log-likelihood-weights percentiles
  if ("all" %in% output_type || "rlw" %in% output_type) {
    x$benchmarks$ratio_ll_weights <- recompute_section(x$benchmarks$ratio_ll_weights, x$combined_values$rlw_combined)
    median_ref_raw_rlw <- get_median_ref_raw(x$combined_values$rlw_combined)
    for (pop_es in names(x$benchmarks$ratio_ll_weights)) {
      x$benchmarks$ratio_ll_weights[[pop_es]] <- cbind(
        x$benchmarks$ratio_ll_weights[[pop_es]],
        x$pctl_Sample$ratio_ll_weights[[pop_es]],
        x$pctl_medianRefPop$ratio_ll_weights[[pop_es]],
        rate_rlw = x$rate_rlw[[pop_es]],
        overlap_column(
          x$overlap$ratio_ll_weights, pop_es, nrow(x$benchmarks$ratio_ll_weights[[pop_es]])
        )
      )
      colnames(x$benchmarks$ratio_ll_weights[[pop_es]])[
        ncol(x$benchmarks$ratio_ll_weights[[pop_es]])
      ] <- overlap_header_log_scale
    }
    # See the matching comment in the "rgw" section above -- rate_rlw is no
    # longer dropped for the "No-effect" population; its NA value now prints
    # blank within the shared "Rate" column instead.
    combined_rlw <- combine_population_tables(x$benchmarks$ratio_ll_weights, reference_pop_name)
    print_section(
      text_rlw,
      function() {
        cat("\n")
        print_block_header(block1_header, blue, reset)
        print_block1_table(combined_rlw)
        print_block_header(block2_header, blue, reset)
        print_block2_table(combined_rlw, threshold_rlw = threshold_rlw,
                           median_ref_raw = median_ref_raw_rlw)
      }, nchar(text_rlw), text_color = blue, reset = reset
    )
  }

  # Print benchmarks for log(ratio-log-likelihood-weights) percentiles --
  # same idea as rgw_log above, but for lw/rlw.
  if ("all" %in% output_type || "rlw_log" %in% output_type) {
    x$benchmarks$ratio_ll_weights_log <- recompute_section(x$benchmarks$ratio_ll_weights_log, x$combined_values$rlw_log_combined)
    median_ref_raw_rlw_log <- get_median_ref_raw(x$combined_values$rlw_log_combined)
    for (pop_es in names(x$benchmarks$ratio_ll_weights_log)) {
      x$benchmarks$ratio_ll_weights_log[[pop_es]] <- cbind(
        x$benchmarks$ratio_ll_weights_log[[pop_es]],
        x$pctl_Sample$ratio_ll_weights_log[[pop_es]],
        x$pctl_medianRefPop$ratio_ll_weights_log[[pop_es]],
        overlap_column(
          x$overlap$ratio_ll_weights_log, pop_es,
          nrow(x$benchmarks$ratio_ll_weights_log[[pop_es]])
        )
      )
      colnames(x$benchmarks$ratio_ll_weights_log[[pop_es]])[
        ncol(x$benchmarks$ratio_ll_weights_log[[pop_es]])
      ] <- overlap_header
    }
    combined_rlw_log <- combine_population_tables(x$benchmarks$ratio_ll_weights_log, reference_pop_name)
    print_section(
      text_rlw_log,
      function() {
        cat("\n")
        print_block_header(block1_header, blue, reset)
        print_block1_table(combined_rlw_log)
        print_block_header(block2_header, blue, reset)
        print_block2_table(combined_rlw_log, median_ref_raw = median_ref_raw_rlw_log)
      }, nchar(text_rlw_log), text_color = blue, reset = reset
    )
  }

  # Print benchmarks for difference log-likelihood-values percentiles
  if ("all" %in% output_type || "ld" %in% output_type) {
    x$benchmarks$difLL <- recompute_section(x$benchmarks$difLL, x$combined_values$ld_combined)
    median_ref_raw_ld <- get_median_ref_raw(x$combined_values$ld_combined)
    for (pop_es in names(x$benchmarks$difLL)) {
      x$benchmarks$difLL[[pop_es]] <- cbind(
        x$benchmarks$difLL[[pop_es]],
        x$pctl_Sample$difLL[[pop_es]],
        x$pctl_medianRefPop$difLL[[pop_es]],
        overlap_column(
          x$overlap$difLL, pop_es, nrow(x$benchmarks$difLL[[pop_es]])
        )
      )
      colnames(x$benchmarks$difLL[[pop_es]])[
        ncol(x$benchmarks$difLL[[pop_es]])
      ] <- overlap_header
    }
    combined_ld <- combine_population_tables(x$benchmarks$difLL, reference_pop_name)
    print_section(
      text_ld,
      function() {
        cat("\n")
        print_block_header(block1_header, blue, reset)
        print_block1_table(combined_ld)
        print_block_header(block2_header, blue, reset)
        print_block2_table(combined_ld, median_ref_raw = median_ref_raw_ld)
      }, nchar(text_ld), text_color = blue, reset = reset
    )
  }

  # Note on the interpretation of the hypothesis rate (rgw) and the rlw rate
  # (shown in the rgw and rlw sections). For every population, the rate is
  # the proportion of draws, generated from that population with this sample
  # size, in which the ratio of weights exceeds the threshold -- i.e., the
  # power to support the preferred hypothesis if that population were true.
  # It is not how often a replication would prefer that hypothesis: a
  # replication comes from the true, unknown population. For the 'Observed'
  # population, the population values are the sample estimates, so its rate
  # is an 'observed power': it is itself an estimate that varies from sample
  # to sample, strongly so when it is not close to 0 or 1 (Preacher & Merkle,
  # 2012). As a check (not a corrected rate), the rates after discarding the
  # near-ties (draws with a ratio in [threshold/1.1, threshold*1.1]) are
  # returned in x$hypothesis_rate_band and x$rate_rlw_band.
  show_rgw_rate <- any(c("all", "rgw") %in% output_type)
  show_rlw_rate <- any(c("all", "rlw") %in% output_type)
  if (show_rgw_rate || show_rlw_rate) {
    message("---\nNote: The hypothesis rate (hypothesis_rate) denotes how often the",
            " preferred hypothesis is supported (rgw > threshold) if this population were",
            " true, with this sample size. Likewise, the rlw rate (rate_rlw) denotes how",
            " often the ratio of log-likelihood weights exceeds its threshold if this",
            " population were true, with this sample size.")
  }

  # The object itself (not the copy with the tables as printed), with the
  # rates at the thresholds of this call; so, it can be printed and plotted
  # again.
  return(invisible(x_org))
}
