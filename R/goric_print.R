print.con_goric <- function(x, digits = max(3, getOption("digits") - 4), ...) {
  
  # Name of the goric object (if it can be determined), used in the 
  # 'Additional information' section (e.g., 'fit$posthoc'); see goric_object_name().
  obj_name <- goric_object_name(substitute(x), x, parent.frame())
  
  # Notes and tips are collected (in 'info') and printed after the conclusion,
  # in the section 'Additional information' (see print_goric_info()), such 
  # that the results and the conclusion come first.
  info <- character(0)
  add_info <- function(...) info <<- c(info, paste0(...))
  
  type <- x$type
  comparison <- x$comparison
  
  dig <- paste0("%6.", digits, "f")
  IC_lab <- toupper(type) # e.g., GORIC, GORICA, GORICC, GORICAC (used in the text)
  #x2 <- lapply(x$result[-1], sprintf, fmt = dig)
  x2 <- as.data.frame(lapply(x$result[, -1], function(column) {
    sapply(column, function(val) {
      if (is.na(val)) {
        return("")  # Zet NA om naar een lege string
      } else {
        return(sprintf(dig, val))  # Anders sprintf toepassen
      }
    })
  }))
  
  df <- data.frame(model = x$result$model, x2)
  objectnames <- as.character(df$model)

  # Confidence intervals (if computed by goric(); see goric_CI()):
  # extra columns in the Values and Weights tables, and the CIs for the ratios
  # of weights in the Conclusion text.
  has_CI <- !is.null(x$IC.CI) && !is.null(x$weights.CI) && !is.null(x$ratio.gw.lower)
  if (has_CI) {
    CI_pct <- paste0(format(100 * x$CI$level), "%")
    fmt_ci <- function(v) vapply(v, function(val) if (is.na(val)) "" else sprintf(dig, val), character(1))
  }
  # text " (95%CI: [lower, upper])" for the ratio of weights of hypothesis
  # 'm' versus hypothesis 'k' (names as in x$result$model); "" if not available
  ci_txt <- function(m, k) {
    if (!has_CI) return("")
    mi <- match(m, x$result$model); ki <- match(k, x$result$model)
    if (is.na(mi) || is.na(ki)) return("")
    lo <- x$ratio.gw.lower[mi, ki]; up <- x$ratio.gw.upper[mi, ki]
    if (is.na(lo) || is.na(up)) return("")
    paste0(" (", CI_pct, "CI: [", format_value(lo), ", ", format_value(up), "])")
  }
  
  cat(sprintf("restriktor (%s): ", packageDescription("restriktor", fields = "Version")))
  
  if (type == "goric") {
    cat("generalized order-restricted information criterion: \n\n")
  } else if (type == "gorica") {
    cat("generalized order-restricted information criterion approximation:\n\n")
  } else if (type == "goricc") {
    cat("small sample generalized order-restricted information criterion:\n\n")
  } else if (type == "goricac") {
    cat("small sample generalized order-restricted information criterion approximation:\n\n")
  }
  
  wt_bar_attributes <- lapply(x$objectList, function(obj) {
    list(
      method = attr(obj$wt.bar, "method"),
      converged = attr(obj$wt.bar, "converged"),
      total_draws = attr(obj$wt.bar, "total_bootstrap_draws"),
      errors = attr(obj$wt.bar, "error.idx")
    )
  })
  
  # Notes on the level probabilities (filled in below, if applicable). These
  # are initialised here, such that objects with these names in the 
  # workspace of the user cannot end up in the output.
  text_msg_1 <- text_msg_2 <- text_msg_3 <- NULL
  
  # Compute indicators
  wt_bar <- vapply(wt_bar_attributes, function(attr) attr$method == "boot", logical(1))
  # Equalities only, as used for the penalty (PT_Amat and PT_meq, in which 
  # range restrictions are treated as equalities): then, the level 
  # probabilities are not based on the bootstrap. (The same as in 
  # summary.con_goric().)
  ceq_only <- vapply(x$objectList, function(obj) nrow(obj$PT_Amat) == obj$PT_meq, logical(1))
  wt_bar <- wt_bar & !ceq_only
  
  if (any(wt_bar)) {
    wt_bar_attributes <- wt_bar_attributes[wt_bar]
    wt_method_boot <- x$objectList[wt_bar]
    #wt_attributes <- wt_bar_attributes
    max_nchar <- max(nchar(names(wt_method_boot)))
    
    # Summarize bootstrap information
    bootstrap_summary <- vapply(wt_bar_attributes, function(attr) {
      successful_draws <- attr$total_draws - length(attr$errors)
      paste0(successful_draws, ifelse(attr$converged, " (Converged)", " (Not converged)"))
    }, character(1))
    
    converged <- vapply(wt_bar_attributes, function(attr) attr$converged, logical(1))
    total_bootstrap_draws <- vapply(wt_bar_attributes, function(attr) attr$total_draws, integer(1))
    wt_bootstrap_errors <- sapply(wt_bar_attributes, function(attr) attr$errors)
    
    if (length(wt_method_boot) > 0) {
      successful_draws <- total_bootstrap_draws - sapply(wt_bootstrap_errors, length)
      
      hypo_messages <- names(x$objectList)
      
      if (length(hypo_messages) > 0) {
        messages_info <- identify_messages(x)
        
        rank_messages <- sapply(messages_info, function(x) x == "mix_weights_rank")
        NaN_messages  <- sapply(messages_info, function(x) x == "mix_weights_NaN")
      
        if (any(rank_messages)) {
          text_msg_1 <- paste("Note: Since the constraint matrix for hypotheses", paste0(sQuote(names(rank_messages)[rank_messages]), collapse = " and "), 
                              "is not full row-rank, we used the 'boot' method for calculating", 
                              "the penalty term value. For additional details, see '?goric' or the Vignette.")
        }
        if (any(NaN_messages)) {
          text_msg_2 <- paste("Note: Some returned mixing weights for hypotheses", paste0(sQuote(names(NaN_messages)[NaN_messages]), collapse = " and "), 
                              "are NaN (not a number). Continued the analysis with mix_weights = 'boot' method.")
        }
      }
      
      has_errors <- vapply(wt_bootstrap_errors, function(errors) length(errors) > 0, logical(1))
      not_all_converged <- !all(converged)
      not_all_draws_successful <- !all(successful_draws == total_bootstrap_draws)
      
      # for testing purposes only
      # has_errors <- TRUE
      # not_all_draws_successful <- TRUE
      
      if (any(has_errors) || not_all_converged) { 
        if (not_all_draws_successful || not_all_converged) {
          cat("Bootstrap-based penalty term calculation:\n")
          cat("  Number of bootstrap draws:", sapply(wt_bar_attributes, `[[`, "total_draws"), "\n")
          for (i in seq_along(bootstrap_summary)) {
            cat(sprintf("  Number of successful bootstrap draws for %*s: %s\n", 
                        max_nchar, names(wt_method_boot)[i], bootstrap_summary[i]))
          }
          cat("\n")
        } 
        text_msg_3 <- paste("Advise: If a substantial number of bootstrap draws fail to converge,", 
                            "the resulting penalty term may become unreliable. In such cases, it is advisable", 
                            "to increase the maximum number of bootstrap draws, e.g., control = list(mix_weights_bootstrap_limit = 1e5)")
      }
    }
  }
  
  cat("Results:\n\n")
  # Split the Results table into two blocks: the first with the raw values
  # (model, loglik, penalty, and the IC value itself), the second with the
  # corresponding weights (loglik.weights, penalty.weights, IC weight, and,
  # if present, the IC weight excluding unconstrained/Heq) -- rather than one
  # wide table mixing both kinds of quantities.
  values_cols  <- 1:4
  weights_cols <- c(1, 5:ncol(df))

  # Columns that appear in BOTH blocks -- model, and each raw value paired
  # with its corresponding weight (loglik/loglik.weights,
  # penalty/penalty.weights, the IC value/its weight) -- are each given one
  # shared printed width, so the two tables line up as one consistent grid
  # when stacked, even though e.g. "loglik" and "loglik.weights" are
  # different lengths as header text. The optional weights_without_unc/_heq
  # column, present only in the weights block with no counterpart to align
  # with, keeps its own natural width.
  shared_pairs <- list(c(1, 1), c(2, 5), c(3, 6), c(4, 7))
  widths_by_name <- list()
  for (pair in shared_pairs) {
    w <- max(nchar(names(df)[pair]),
             vapply(df[pair], function(col) max(nchar(col)), integer(1)))
    for (idx in pair) widths_by_name[[names(df)[idx]]] <- w
  }

  pad_block <- function(sub_df) {
    out <- format(sub_df, digits = digits, scientific = FALSE)
    for (cn in names(out)) {
      w <- widths_by_name[[cn]]
      if (!is.null(w)) {
        out[[cn]] <- sprintf("%*s", w, out[[cn]])
        names(out)[names(out) == cn] <- sprintf("%*s", w, cn)
      }
    }
    out
  }

  values_df  <- pad_block(df[, values_cols])
  weights_df <- pad_block(df[, weights_cols])
  # Prior IC weights (priorICweights; shown when they are unequal, i.e., when 
  # specified by the user): an extra column right before the IC weights in the 
  # Weights block, with an empty column at the same position in the Values block 
  # (such that the columns of both blocks still correspond).
  prior_w <- x$priorICweights
  show_prior <- !is.null(prior_w) && length(prior_w) == nrow(df) &&
    length(unique(round(prior_w, 12))) > 1
  if (show_prior) {
    pr_name <- paste0("prior.", type, ".weights")   # e.g., prior.goric.weights
    pw <- sprintf(dig, prior_w)
    w_pr <- max(nchar(c(pw, pr_name)))
    pr_col <- data.frame(sprintf("%*s", w_pr, pw), stringsAsFactors = FALSE)
    names(pr_col) <- sprintf("%*s", w_pr, pr_name)
    empty_col <- data.frame(rep(strrep(" ", w_pr), nrow(df)), stringsAsFactors = FALSE)
    names(empty_col) <- strrep(" ", w_pr)
    weights_df <- cbind(weights_df[, 1:3, drop = FALSE], pr_col, weights_df[, -(1:3), drop = FALSE])
    values_df  <- cbind(values_df[, 1:3, drop = FALSE], empty_col, values_df[, -(1:3), drop = FALSE])
  }
  if (has_CI) {
    # CI columns right after the IC values and right after the IC weights
    g_lo  <- fmt_ci(x$IC.CI[, "lower"]);      g_up  <- fmt_ci(x$IC.CI[, "upper"])
    gw_lo <- fmt_ci(x$weights.CI[, "lower"]); gw_up <- fmt_ci(x$weights.CI[, "upper"])
    # same printed width for g.lower & gw.lower and for g.upper & gw.upper, as
    # for the other corresponding columns of the two blocks
    pad_pair <- function(a, b, na, nb) {
      w <- max(nchar(c(a, b, na, nb)))
      list(a = sprintf("%*s", w, a), b = sprintf("%*s", w, b),
           na = sprintf("%*s", w, na), nb = sprintf("%*s", w, nb))
    }
    lo <- pad_pair(g_lo, gw_lo, "g.lower", "gw.lower")
    up <- pad_pair(g_up, gw_up, "g.upper", "gw.upper")
    values_df[[lo$na]] <- lo$a
    values_df[[up$na]] <- up$a
    w_ci <- data.frame(lo$b, up$b, stringsAsFactors = FALSE)
    names(w_ci) <- c(lo$nb, up$nb)
    n_left <- 4 + show_prior   # model, loglik.weights, penalty.weights, (prior IC weights,) IC weights
    weights_df <- cbind(weights_df[, 1:n_left, drop = FALSE], w_ci,
                        weights_df[, -(1:n_left), drop = FALSE])
  }
  cat("Values:\n")
  print(values_df, print.gap = 2, quote = FALSE)
  cat("\n")
  cat("Weights:\n")
  print(weights_df, print.gap = 2, quote = FALSE)
  if (show_prior) {
    cat(sprintf("\nprior.%s.weights: the prior %s weights (argument priorICweights), which are used in the %s weights (and their ratios), not in the %s values.\n",
                type, toupper(type), toupper(type), toupper(type)))
  }
  if (has_CI) {
    cat(sprintf("\n.lower, .upper: bounds of the %s confidence interval for the %s values (g.xxx) and %s weights (gw.xxx); the CI methods used are stored in $CI_methods.\n",
                CI_pct, toupper(type), toupper(type)))
    if (show_prior) {
      cat(sprintf("Note: the CIs of the %s weights (and their ratios) include the prior %s weights (priorICweights), those of the %s values do not; hence, conclusions based on the CIs of the values and of the weights may differ.\n",
                  toupper(type), toupper(type), toupper(type)))
    }
  }
  #cat("---\n")
  
  if (!is.null(text_msg_1)) add_info(text_msg_1)
  if (!is.null(text_msg_2)) add_info(text_msg_2)
  if (!is.null(text_msg_3)) add_info(sub("^Advise: ", "Advice: ", text_msg_3))
  
  # Calculate the absolute difference between the logliks
  loglik <- x$result$loglik
  #-2 * (as.numeric(A)-as.numeric(B)))
  loglik_diff <- as.matrix(dist(loglik, diag = TRUE))
  # we only need the lower or upper part
  loglik_diff[upper.tri(loglik_diff)] <- NA
  diag(loglik_diff) <- NA
  # Create a matrix with the logical vector and assign dimension names
  loglik_diff_mat <- matrix(loglik_diff, nrow(loglik_diff), ncol(loglik_diff), 
                            dimnames = list(rownames(x$ratio.gw), colnames(x$ratio.gw)))
  # which hypotheses overlap, i.e., have equal log-likelihood values
  loglik_overlap <- which(loglik_diff_mat == 0, arr.ind = TRUE)
  # get unique combination from row- and columnnames
  overlap_unique_combinations <- apply(loglik_overlap, 1, function(x) {
    get_names <- c(sub(" \\(best\\)$", "", rownames(loglik_diff_mat)[x[1]]), 
                   gsub("vs. ", "", colnames(loglik_diff_mat)[x[2]]))
    paste(get_names, collapse = " vs. ")
  })
  
  overlap_sorted_vector <- sapply(overlap_unique_combinations, sort_combination)
  overlap_unique_combinations <- unique(overlap_sorted_vector)
  
  # remove all combinations involving unconstrained. They overlap by definition
  # (the name itself, not every name that contains 'unconstrained', such as 'unconstrained1')
  involves_unc <- vapply(as.character(unlist(overlap_unique_combinations)), function(cmb) {
    members <- trimws(sub(" \\(best\\)$", "", trimws(strsplit(cmb, " vs. ", fixed = TRUE)[[1]])))
    "unconstrained" %in% members
  }, logical(1))
  overlap_unique_combinations <- overlap_unique_combinations[!involves_unc]
  
  # names of the overlapping hypotheses; split on " vs. " (not on spaces) and
  # without the " (best)" that is added to the row name of the best 
  # hypothesis in the ratio matrices (which otherwise appeared as a 
  # hypothesis called '(best)' in the note below)
  overlap_hypo <- unlist(strsplit(as.character(unlist(overlap_unique_combinations)), " vs. ", fixed = TRUE))
  overlap_hypo <- trimws(sub(" \\(best\\)$", "", trimws(overlap_hypo)))
  overlap_hypo <- unique(overlap_hypo[overlap_hypo != ""])
  
  best_hypo <- which.max(result_ic_weights(x$result))
  best_hypo_name <- x$result$model[best_hypo]
  best_hypo_overlap <- best_hypo_name %in% overlap_hypo
  
  # check if the log-likelihood of models are equal, this means that the hypotheses overlap (i.e., subset)
  overlap_note_printed <- length(overlap_hypo) > 0 & !x$Heq
  if (overlap_note_printed) {
    add_info("Note: Hypotheses ", paste0(sQuote(overlap_hypo), collapse = " and "),
            " have equal log-likelihood values. This indicates that they overlap and",
            " that the ratio of their ", IC_lab, " weights reached its maximum.")
  }
  if (best_hypo_overlap) {
    add_info("Since the best hypothesis overlaps with one or more other hypotheses,",
             " we recommend evaluating the overlap (or best hypothesis) vs. its complement",
             if (isTRUE(x$posthoc$applicable)) {
               " (for the best hypothesis, see the post-hoc analysis mentioned below)."
             } else {
               " (for the best hypothesis, this can be done with goric_posthoc())."
             },
             " For more information and an example, see the vignette",
             " 'Guidelines_GORIC_output'; to open it, run",
             " vignette(\"Guidelines_GORIC_output\", package = \"restriktor\").")
  }

  # Does the best hypothesis (by GORIC(A) weight, 'best_hypo') also have the
  # highest log-likelihood (loglik) value -- among the actual, substantive
  # hypotheses being compared? With unequal priorICweights, or with penalty
  # terms that differ enough between hypotheses, the hypothesis with the
  # highest GORIC(A) weight need not be the one with the highest raw loglik
  # -- which can be a sign that there isn't enough data to distinguish the
  # hypotheses well.
  #
  # "unconstrained" and "Heq" are deliberately excluded from the comparison
  # here (though 'best_hypo' itself may still BE one of them): both are
  # reference/safeguard categories, not substantive alternative hypotheses,
  # and each can trivially attain the global maximum loglik by construction
  # (unconstrained always does; Heq is nested inside every order-restricted
  # hypothesis, so it can never exceed them anyway) -- comparing against
  # those would make this fire on essentially every analysis with an active
  # constraint, which isn't the (rarer, more informative) condition intended
  # here. A tie for the highest loglik among the remaining hypotheses
  # (best_hypo's own value equal to that maximum, up to floating-point
  # tolerance) does NOT trigger this -- "the highest" includes a tie for
  # highest -- and nor does best_hypo's own loglik simply exceeding it (e.g.
  # when best_hypo IS "unconstrained" or "Heq" itself).
  reference_categories <- c("unconstrained", "Heq")
  genuine_idx <- !(x$result$model %in% reference_categories)
  best_hypo_has_max_loglik <- if (!any(genuine_idx)) {
    TRUE
  } else {
    max_loglik_genuine <- max(x$result$loglik[genuine_idx], na.rm = TRUE)
    isTRUE(all.equal(x$result$loglik[best_hypo], max_loglik_genuine)) ||
      x$result$loglik[best_hypo] > max_loglik_genuine
  }

  # Is the loglik(.weight) of the best hypothesis "close" to that of another
  # hypothesis -- other than an exact tie (already reported above via
  # overlap_hypo) and other than the reference/safeguard categories
  # "unconstrained"/"Heq" (which, like in the mismatch check above, are
  # excluded rather than flagged the same way -- being close to a trivial
  # reference category isn't the same kind of finding as being close to
  # another substantive hypothesis)? Flagged via the RATIO of loglik.weights
  # ('ratio.lw', the same quantity reported elsewhere) rather than the raw
  # loglik difference, so the cutoff doesn't depend on the scale of the
  # data. "Close" here means that ratio falls within [1/1.1, 1.1] (a
  # multiplicative band, so that it is symmetric: a ratio r of the best
  # hypothesis vs. another is close exactly when 1/r, the other vs. the best,
  # is close; the additive band [0.9, 1.1] was not) -- a simple heuristic rather than a
  # formal likelihood-ratio/chi-bar-square test: the hypotheses compared
  # here are order restrictions, not equality constraints, so they are
  # typically not nested in the way a classical LRT assumes -- a
  # chi-bar-square-based cutoff would need its own per-pair mixing-weight
  # computation (as con_pbar()/wt.bar already do for a single hypothesis
  # vs. its complement) rather than one general-purpose threshold,
  # considerably more machinery for a print-time heads-up message.
  close_idx <- integer(0)
  if (!is.null(x$ratio.lw) && nrow(x$result) > 1) {
    ratio_lw_best <- x$ratio.lw[best_hypo, ]
    is_self <- names(ratio_lw_best) == paste0("vs. ", best_hypo_name)
    is_reference <- x$result$model %in% reference_categories
    is_exact_tie <- x$result$model %in% overlap_hypo
    close_idx <- which(!is_self & !is_reference & !is_exact_tie &
                       ratio_lw_best >= 1/1.1 & ratio_lw_best <= 1.1)
  }
  close_names <- if (length(close_idx) > 0) sQuote(x$result$model[close_idx]) else character(0)
  close_hypo_text <- if (length(close_names) == 1) {
    paste0("Hypothesis ", close_names)
  } else if (length(close_names) > 1) {
    paste0("Hypotheses ", paste(close_names[-length(close_names)], collapse = ", "),
          ", and ", close_names[length(close_names)])
  } else {
    NULL
  }

  # Where to find more details on interpreting the output: the vignette that
  # comes with the package (available without internet and belonging to the
  # installed version) and the decision tree in the tutorial repository. The
  # web address is written in full and is not directly followed by a
  # punctuation mark, such that consoles that turn web addresses into links
  # (e.g., RStudio) link to the right address.
  more_details_output <- paste0(
    "More details can be found in the vignette 'Guidelines_GORIC_output'",
    " (to open it, run vignette(\"Guidelines_GORIC_output\", package = \"restriktor\"))",
    " and in the decision tree on https://github.com/rebeccakuiper/Tutorials",
    " (the file 'Decision tree - Interpretation.pdf').")

  # These two findings can co-occur (the best hypothesis need not have the
  # top loglik among the genuine hypotheses AND still be close in loglik to
  # one or more of them) -- printed as ONE combined message when they do,
  # rather than two separate ones repeating much of the same context.

  if (!best_hypo_has_max_loglik && !is.null(close_hypo_text)) {
    add_info("Note: Hypothesis ", sQuote(best_hypo_name),
            " is the best hypothesis but note that it does not have the highest",
            " log-likelihood (loglik) value. This may indicate that the sample size",
            " might be too low to base a conclusion on. Additionally, its",
            " log-likelihood (loglik) value is close to the log-likelihood (loglik)",
            " value of ", close_hypo_text, ". You may want to use the benchmark()",
            " function to investigate whether this is the case. If so, then this",
            " indicates that there is support for their boundary. ", more_details_output)
  } else if (!best_hypo_has_max_loglik) {
    add_info("Note: Hypothesis ", sQuote(best_hypo_name),
            " is the best hypothesis but note that it does not have the highest",
            " log-likelihood (loglik) value. This may indicate that the sample size",
            " might be too low to base a conclusion on. ", more_details_output)
  } else if (!is.null(close_hypo_text)) {
    add_info("Note: The log-likelihood (loglik) value of the best hypothesis",
            " Hypothesis ", sQuote(best_hypo_name), " is close to the",
            " log-likelihood (loglik) value of ", close_hypo_text, ". You may want to",
            " use the benchmark() function to investigate whether this is the case.",
            " If so, then this indicates that there is support for their boundary. ",
            more_details_output)
  } else if (!overlap_note_printed && length(df$model) > 1) {
    # None of the loglik-related notes above fired (no exact tie, no
    # mismatch, no close ratio) -- so, unlike those cases, a general pointer
    # to check the loglik(.weights) values isn't redundant here and is shown
    # instead.
    add_info("It is advisable to compare the log-likelihood values",
            " (loglik) and/or weights (loglik.weights) of the best hypothesis",
            " with that of the other specified/informative hypotheses. ", more_details_output)
  }

  if (comparison == "unconstrained" && length(df$model) == 2 &&
      # If comparison = "complement" and ceq only, than comparison is set to unconstrained internally.
      nrow(x$objectList[[1]]$constraints) != x$objectList[[1]]$neq) { 
    add_info("Advice: Are you certain you wish to assess the order-restricted hypothesis", 
            " in comparison to the unconstrained one, rather than its complement?", 
            " Note that the order-restricted hypothesis overlaps (is contained in) the unconstrained,",
            " while it does not overlap with its complement (except for their boundary).")
  }

  
  if (length(df$model) > 1) {
    cat("\nConclusion:\n")
  }
  
  # (Also when the hypothesis and its complement have the same log-likelihood, 
  # i.e., the estimates lie on the boundary of the hypothesis: then, there is
  # a conclusion as well; the note on the overlap is given above.)
  if (comparison == "complement" && !x$Heq) {
    formatted_numbers <- sprintf("%.3f %.3f", x$result[[7]][1], x$result[[7]][2])
    numbers <- strsplit(formatted_numbers, " ")[[1]]
    if (as.numeric(numbers[1]) / as.numeric(numbers[2]) > 1) {
      if (x$ratio.gw[1, 2] > 10000) {
        support_ratio <- sprintf("%.2e", x$ratio.gw[1, 2])
      } else {
        support_ratio <- sprintf("%.2f", x$ratio.gw[1, 2])
      }
      cat(paste0("The order-restricted hypothesis ", sQuote(objectnames[1]), 
                 " has ", times_more_support(support_ratio), " than its complement",
                 ci_txt(objectnames[1], objectnames[2]), ".\n"))
    } else if (as.numeric(numbers[1]) / as.numeric(numbers[2]) < 1) {
      result <- paste(numbers[1], "/", numbers[2], "< 1", sep = " ")
      # the ratio of the (unrounded) weights, as stored in ratio.gw
      gw_c <- as.numeric(x$ratio.gw[2, 1])
      if (gw_c > 10000) {
        support_ratio_c <- sprintf("%.2e", gw_c)
      } else {
        support_ratio_c <- sprintf("%.2f", gw_c)
      }
      cat("The order-restricted hypothesis", sQuote(objectnames[1]), 
          "has less support (namely,", result, 
          "times more support) than its complement.",
      "That is, the complement has", times_more_support(support_ratio_c), "than", 
      paste0(sQuote(objectnames[1]), ci_txt(objectnames[2], objectnames[1]), ".\n"))      
    } else {
      result <- paste(numbers[1], "/", numbers[2], "= 1", sep = " ")
      cat("The order-restricted hypothesis", sQuote(objectnames[1]), "and the complement have (rounded to 3 decimals) equal support:", paste0(result, "\n"))
    }
  } else if (comparison == "complement" && x$Heq) { 
    modelnames <- x$result$model[!x$result$model == "Heq"]
    if (best_hypo_name != "Heq") {
      goric_weights_without_heq <- x$result[, 8][!is.na(x$result[, 8])]
      goric_rw_without_heq <- goric_weights_without_heq %*% t(1/goric_weights_without_heq)
      diag(goric_rw_without_heq) <- 1L
      colnames(goric_rw_without_heq) <- paste0("vs. ", modelnames)
      goric_rw_without_heq_best_hypo <- goric_rw_without_heq[best_hypo-1, ]
      # Filter on the name of the best hypothesis, not on the value 1 (a ratio 
      # can also equal 1 for another hypothesis, e.g., with equal weights)
      goric_rw_without_heq_best_hypo <- goric_rw_without_heq_best_hypo[names(goric_rw_without_heq_best_hypo) != paste0("vs. ", best_hypo_name)]
      goric_rw_without_heq_best_hypo <- sapply(goric_rw_without_heq_best_hypo, format_value)
      best_hypos_rest <- paste(df$model[!df$model %in% c(best_hypo_name, "Heq")])
      
      if (best_hypo_name == "complement") {
        message <- paste0("- The complement is the best in the set, as it has the highest ", IC_lab, " weight.",
                          " Since the complement has a higher ", IC_lab, " weight than the equality-restricted", 
                          " hypothesis Heq, we can now inspect the relative support for the complement",
                          " against the order-restricted hypothesis ", modelnames[modelnames != "complement"], ":")
      } else if (best_hypo_name != "complement") {
        message <- paste0("- The order-restricted hypothesis ", modelnames[modelnames != "complement"], " is the best",
                          " in the set, as it has the highest ", IC_lab, " weight. Since it has a higher ", IC_lab, " weight",
                          " than the equality-restricted hypothesis (Heq), we can now inspect the relative support for", 
                          " the order-restricted hypothesis against its complement:")
      } 

      for (i in seq_along(best_hypos_rest)) {
        message <- paste0(message, "\n  * ", support_bullet(best_hypo_name, best_hypos_rest[i], goric_rw_without_heq_best_hypo[i],
                                                        ci = ci_txt(best_hypo_name, best_hypos_rest[i])))

        message <- paste0(message, ".")
      }
      cat(paste0(message, "\n"))
    } else {
      message <- paste0("\n- The equality-constrained hypothesis (Heq) is the best in the set,", 
                        " as it has the highest ", IC_lab, " weight.")
      
      message <- paste0(message, "\n- Since the order-restricted hypotheses contain", 
                        " the equality-constrained hypothesis (Heq), inspecting", 
                         " the relative support is not meaningful.")
      
      cat(paste0(message, "\n"))
    }
  } else if (comparison == "none" && length(overlap_unique_combinations) == 0 && length(df$model) == 2) {
    class(x$ratio.gw) <- "numeric"
    if (x$ratio.gw[1, 2] > 10000) {
      support_ratio <- sprintf("%.2e", x$ratio.gw[1, 2])
    } else {
      support_ratio <- sprintf("%.2f", x$ratio.gw[1, 2])
    }
    # The sentence is formulated from the best of the two hypotheses (so, 
    # not, e.g., 'H1 has 0.13 times more support than H2').
    rw12 <- as.numeric(x$ratio.gw[1, 2])
    i_b <- if (is.finite(rw12) && rw12 < 1) 2L else 1L
    i_o <- 3L - i_b
    rw_b <- if (i_b == 1L) rw12 else 1 / rw12
    support_ratio <- if (rw_b > 10000) sprintf("%.2e", rw_b) else sprintf("%.2f", rw_b)
    if (isTRUE(as.numeric(support_ratio) == 1)) {
      cat(paste0("The order-restricted hypotheses ", sQuote(objectnames[1]), " and ", 
                 sQuote(objectnames[2]), " have (rounded to 2 decimals) equal support",
                 ci_txt(objectnames[1], objectnames[2]), ".\n\n"))
    } else {
      cat(paste0("The order-restricted hypothesis ", sQuote(objectnames[i_b]), 
                 " has ", times_more_support(support_ratio), " than ", sQuote(objectnames[i_o]),
                 ci_txt(objectnames[i_b], objectnames[i_o]), ".\n\n"))
    }
  } else if (comparison == "unconstrained" && length(overlap_unique_combinations) == 0 && length(df$model) == 2) { 
    formatted_numbers <- sprintf("%.3f %.3f", x$result[[7]][1], x$result[[7]][2])
    numbers <- strsplit(formatted_numbers, " ")[[1]]
    if (as.numeric(numbers[1]) / as.numeric(numbers[2]) > 1) {
      result <- paste(numbers[1], "/", numbers[2], "> 1", sep = " ")
      cat("The order-restricted hypothesis", sQuote(objectnames[1]), "has", result, 
          paste0("times more support than the unconstrained", ci_txt(objectnames[1], objectnames[2]), ".\n\n"))
    } else if (as.numeric(numbers[1]) / as.numeric(numbers[2]) < 1) {
      result <- paste(numbers[1], "/", numbers[2], "< 1", sep = " ")
      cat("The order-restricted hypothesis", sQuote(objectnames[1]), 
          "has less support (namely,", result, 
          paste0("times more support) than the unconstrained", ci_txt(objectnames[1], objectnames[2]), ".\n\n"))
    } else {
      result <- paste(numbers[1], "/", numbers[2], "= 1", sep = " ")
      cat("The order-restricted hypothesis", sQuote(objectnames[1]), "and the unconstrained have (rounded to 3 decimals) equal support:", result, "\n\n")      
    }
  } else if ( (comparison == "unconstrained" && length(df$model) > 2) )  {
    #best_hypo <- which.max(x$result[, 7])
    #best_hypo_name <- x$result$model[best_hypo]
    modelnames <- x$result$model[!x$result$model == "unconstrained"]
    if (best_hypo_name != "unconstrained") {
      goric_weights_without_unc <- x$result[, 8][!is.na(x$result[, 8])]
      goric_rw_without_unc <- goric_weights_without_unc %*% t(1/goric_weights_without_unc)
      diag(goric_rw_without_unc) <- 1L
      colnames(goric_rw_without_unc) <- paste0("vs. ", modelnames)
      goric_rw_without_unc_best_hypo <- goric_rw_without_unc[best_hypo, ]
      # Filter on the name of the best hypothesis, not on the value 1 (a ratio 
      # can also equal 1 for another hypothesis, e.g., with equal weights)
      goric_rw_without_unc_best_hypo <- goric_rw_without_unc_best_hypo[names(goric_rw_without_unc_best_hypo) != paste0("vs. ", best_hypo_name)]
      goric_rw_without_unc_best_hypo <- sapply(goric_rw_without_unc_best_hypo, format_value)
      best_hypos_rest <- paste(df$model[!df$model %in% c(best_hypo_name, "unconstrained")])
      # Step 1: Check if the best hypothesis in the set is not weak
      message <- paste0("- The order-restricted hypothesis ", sQuote(best_hypo_name), 
                        " is the best in the set, as it has the highest ", IC_lab, " weight.")
      
      # Step 2: if not weak, compare it against all other hypotheses in the set
      message <- paste0(message, "\n- Since ", sQuote(best_hypo_name), " has a higher", 
      " ", IC_lab, " weight than the unconstrained hypothesis, it is not considered weak.", 
      " We can now inspect the relative support for ", sQuote(best_hypo_name), " against",
      " the other order-restricted hypotheses:")
      
      for (i in seq_along(best_hypos_rest)) {
        if (best_hypo_overlap & best_hypos_rest[i] %in% overlap_hypo) {
          # Als er overlap is, voeg toe dat de relatieve support zijn maximum heeft bereikt
          message <- paste0(message, "\n  * ", support_bullet(best_hypo_name, best_hypos_rest[i], goric_rw_without_unc_best_hypo[i],
                                                        ci = ci_txt(best_hypo_name, best_hypos_rest[i]), note = " (This relative support reached its maximum, see Note)"))
        } else {
          # Als er geen overlap is, geef normale relatieve support
          message <- paste0(message, "\n  * ", support_bullet(best_hypo_name, best_hypos_rest[i], goric_rw_without_unc_best_hypo[i],
                                                        ci = ci_txt(best_hypo_name, best_hypos_rest[i])))
        }
        
        message <- paste0(message, ".")
      }
      cat(paste0(message, "\n"))
    } else {
      message <- paste0("\n- The unconstrained hypothesis is the best in the set,", 
                        " as it has the highest ", IC_lab, " weight. As a result, the order-restricted", 
                        " hypotheses are considered weak.")

      message <- paste0(message, "\n- Since all the order-restricted hypotheses are weak,",
                        " inspecting their relative support is not meaningful.")
            
      #cat(paste0("---\n", message, "\n"))
      cat(paste0(message, "\n"))
    }
  } else if (comparison == "none" && length(df$model) > 1) {
    #best_hypo <- which.max(x$result[, 7])
    #best_hypo_name <- x$result$model[best_hypo]
    modelnames <- x$result$model
    
    goric_rw <- x$ratio.gw
    goric_rw_best_hypo <- goric_rw[best_hypo, ]
    #goric_rw_best_hypo <- goric_rw_best_hypo[goric_rw_best_hypo != 1]
    # Should not filter on the value 1, but on the name 'best_hypo_name':
    filterout_best <- names(goric_rw[best_hypo, ]) != paste0("vs. ", best_hypo_name)
    goric_rw_best_hypo <- goric_rw_best_hypo[filterout_best]
    # 
    goric_rw_best_hypo <- sapply(goric_rw_best_hypo, format_value)
    best_hypos_rest <- paste(df$model[!df$model %in% best_hypo_name])
    
    message <- ""
    for (i in seq_along(best_hypos_rest)) {
      if (best_hypo_overlap & best_hypos_rest[i] %in% overlap_hypo) {
        # Als er overlap is, voeg toe dat de relatieve support zijn maximum heeft bereikt
        message <- paste0(message, "  * ", support_bullet(best_hypo_name, best_hypos_rest[i], goric_rw_best_hypo[i],
                                                        ci = ci_txt(best_hypo_name, best_hypos_rest[i]), note = " (This relative support reached its maximum, see Note)"))
      } else {
        # Als er geen overlap is, geef normale relatieve support
        message <- paste0(message, "  * ", support_bullet(best_hypo_name, best_hypos_rest[i], goric_rw_best_hypo[i],
                                                        ci = ci_txt(best_hypo_name, best_hypos_rest[i])))
      }
      # Voeg punt toe, behalve als het de laatste hypothese is
      if (i < length(best_hypos_rest)) {
        message <- paste0(message, ".\n")
      } else {
        message <- paste0(message, ".")
      }
    }
    cat(paste0(message, "\n"))
  } else if (length(overlap_unique_combinations) == 0 && length(df$model) > 2) {
    if (!is.null(x$ratio.gw)) {
      if (type == "goric") {
        cat("\nRatio GORIC-weights:\n")
      } else if (type == "gorica") {
        cat("\nRatio GORICA-weights:\n")
      } else if (type == "goricc") {
        cat("\nRatio GORICC-weights:\n")
      } else if (type == "goricac") {
        cat("\nRatio GORICAC-weights:\n") 
      }
      
      ratio.gw <- fmt_ratio_matrix(x$ratio.gw, dig)
      
      if (max(ratio.gw, na.rm = TRUE) >= 1e4) {
        print(format(ratio.gw, digits = digits, scientific = TRUE, trim = TRUE), 
              print.gap = 2, quote = FALSE, right = TRUE) 
      } else {
        print(format(ratio.gw, digits = digits, scientific = FALSE, trim = TRUE), 
              print.gap = 2, quote = FALSE, right = TRUE)
      }
    }
  }

  # Tip pointing at the benchmarks function, for labeling/interpreting the
  # quantified output above (the ratio(s) of GORIC(A)/loglik/penalty
  # weights): a ratio on its own (e.g. 5.2) doesn't say how strong that level
  # of support actually is in this specific setup -- benchmark_means()/
  # benchmark_asymp() simulate the ratio's own distribution under, among
  # others, a "no effect" population, which is what such labeling requires.
  # Shown once, whenever there is more than one hypothesis to compare (i.e.
  # whenever the Conclusion section above -- which is where a ratio of
  # weights gets reported -- was printed at all).
  if (length(df$model) > 1) {
    add_info("The benchmark() function can be used to label the height",
             " of the output, for example, the height of the ratio(s) of weights",
             " (e.g., to say whether that value denotes medium, high, or very",
             " large evidence). More details can be found in the vignette",
             " 'Guidelines_GORIC-benchmarks'; to open it, run",
             " vignette(\"Guidelines_GORIC-benchmarks\", package = \"restriktor\").")
  }

  # Above the best hypothesis is determined based on ICweights.
  # In the case of unequal priorICweights, this can differ from conclusion based on ICvalues.
  # Check and, if, give note:
  best_hypo_IC <- which.min(x$result[, 4])
  best_hypo_IC_name <- x$result$model[best_hypo_IC]
  if (best_hypo_IC != best_hypo) {
    add_info("Note: The best hypothesis ", sQuote(best_hypo_name), " is based on the highest IC weight. ",
             "Based on the (smallest) IC values, the best hypothesis is ", sQuote(best_hypo_IC_name), ". ",
             "This difference in conclusion is due to the specified priorICweights.",
             if (has_CI) paste0(" Likewise, conclusions based on the CIs of the IC values and on ",
                                "those of the IC weights (and their ratios) may differ, since only ",
                                "the latter include the prior IC weights (priorICweights).") else "")
  }
  
  if (x$penalty_factor != 2) {
    add_info(sprintf("Note: A penalty factor of %s (default is 2) is used in the calculation of the %s value, that is, -2 x log-likelihood + penalty_factor x penalty.",
                     x$penalty_factor, toupper(x$type)))
  }
  
  # Post-hoc analysis (if performed; see goric()'s argument posthoc): the best
  # hypothesis versus its complement; its results are not printed here, but 
  # can be obtained via <goric object>$posthoc (see goric_posthoc() in 
  # goric_posthoc.R).
  info <- c(info, posthoc_info(x, obj_name))
  
  # The warnings and messages that were given when running goric() (see 
  # goric() in goric.R): the warnings are repeated here, and for the messages
  # it is said how these can be seen (since both are easily missed, for 
  # example, in a long Rmd file).
  info <- c(info, run_output_info(x, obj_name))
  
  print_goric_info(info)
  invisible(x)
}


# The section 'Additional information' (after the conclusion): a white line, 
# a line with three dashes, and a white line, followed by the notes and tips,
# each as a bullet, separated by white lines.
print_goric_info <- function(info) {
  if (length(info) == 0) return(invisible(NULL))
  cat("\n---\n\nAdditional information:\n\n")
  cat(paste0("- ", info, collapse = "\n\n"), "\n", sep = "")
  invisible(NULL)
}

# Name of the goric object for the 'Additional information' section: the 
# name used in print(fit) or summary(fit); for automatic printing (typing 
# 'fit'), the object in the calling environment that is identical to x (if 
# exactly one); otherwise '<goric object>'.
goric_object_name <- function(expr, x, env) {
  internal <- c("x", "object")  # argument names of the print and summary methods
  if (is.name(expr)) {
    nm <- as.character(expr)
    if (!nm %in% internal) return(nm)
  }
  # search the calling environment(s) and the global environment (e.g., the 
  # user's workspace, also when knitting an Rmd file)
  envs <- list(env, globalenv())
  for (e in envs) {
    nms <- setdiff(tryCatch(ls(envir = e), error = function(err) character(0)), internal)
    hits <- character(0)
    for (nm in nms) {
      obj <- tryCatch(get(nm, envir = e, inherits = FALSE), error = function(err) NULL)
      if (inherits(obj, "con_goric") && identical(obj, x)) hits <- c(hits, nm)
      if (length(hits) > 1) break
    }
    if (length(hits) == 1) return(hits)
    if (length(hits) > 1) break
  }
  "<goric object>"
}

# Bullet on the post-hoc analysis (if performed)
posthoc_info <- function(x, obj_name = "<goric object>") {
  if (is.null(x$posthoc)) return(character(0))
  if (isTRUE(x$posthoc$applicable)) {
    paste0("The results (including the conclusion) of the post-hoc analysis, in which the ",
           "best hypothesis (", sQuote(x$posthoc$best), ") is evaluated against its ",
           if (identical(x$posthoc$comparison, "unconstrained")) "complement (here, the unconstrained hypothesis)" else "complement",
           ", are stored in the goric object. To see them, ", 
           name_hint(obj_name, paste0(name_or_example(obj_name), "$posthoc")))
  } else {
    paste0("Post-hoc analysis (the best hypothesis versus its complement): ", x$posthoc$reason)
  }
}

# Text on how to obtain extra output (post-hoc results, messages) from the goric
# object. If its name could not be determined (e.g., when the output of goric() 
# was not saved as an object, but printed directly), the user is first asked to
# save it as an object (named '<name goric object>' in the code shown).
name_or_example <- function(obj_name) {
  if (identical(obj_name, "<goric object>")) "<name goric object>" else obj_name
}
name_hint <- function(obj_name, code) {
  if (identical(obj_name, "<goric object>")) {
    paste0("first save the output of goric() as an object, and then use:\n  ", code)
  } else {
    paste0("use:\n  ", code)
  }
}

# Bullets on the warnings and messages given when running goric()
run_output_info <- function(x, obj_name = "<goric object>") {
  out <- character(0)
  n_w <- length(x$run_warnings)
  n_m <- length(x$run_messages)
  if (n_w > 0) {
    out <- c(out, paste0(n_w, " warning", if (n_w > 1) "s" else "", " ", 
                         if (n_w > 1) "were" else "was", " given when running goric():\n",
                         paste0("  ", seq_len(n_w), ". ", x$run_warnings, collapse = "\n")))
  }
  if (n_m > 0) {
    out <- c(out, paste0(n_m, " message", if (n_m > 1) "s" else "", " ", 
                         if (n_m > 1) "were" else "was", " given when running goric(). ",
                         "To see ", if (n_m > 1) "these" else "it", ", ",
                         name_hint(obj_name, paste0("cat(", name_or_example(obj_name),
                                                    "$run_messages, sep = \"\\n\\n\")"))))
  }
  out
}

# (kept for use elsewhere, e.g., summary(): prints the bullets above as a section)
print_run_output <- function(x, obj_name = "<goric object>") {
  print_goric_info(run_output_info(x, obj_name))
}




# One line of the conclusion: the relative support for the best hypothesis
# versus another hypothesis. 'ratio_txt' is the formatted ratio of IC weights.
# When this (rounded) ratio equals 1, the hypotheses have equal support (up
# to the number of decimals shown), which is stated as such (instead of
# '1.000 times more supported').
support_bullet <- function(best, other, ratio_txt, ci = "", note = "") {
  ratio_num <- suppressWarnings(as.numeric(ratio_txt))
  if (length(ratio_num) == 1L && !is.na(ratio_num) && ratio_num == 1) {
    decimals <- nchar(sub("^[^.]*\\.?([0-9]*).*$", "\\1", trimws(ratio_txt)))
    paste0(sQuote(best), " and ", sQuote(other), " have (rounded to ", decimals, 
           " decimals) equal support", ci, note)
  } else {
    if (isTRUE(is.infinite(ratio_num))) {
      # e.g., when the other hypothesis has a prior (and thus IC) weight of 0
      return(paste0(sQuote(best), " is infinitely more supported than ", sQuote(other), ci, note))
    }
    paste0(sQuote(best), " is ", ratio_txt, " times more supported than ", sQuote(other), ci, note)
  }
}

# '<x> times more support', or 'infinitely more support' when the (formatted)
# ratio of weights is infinite (e.g., when the other hypothesis has a prior,
# and thus IC, weight of 0).
times_more_support <- function(ratio_txt) {
  ratio_num <- suppressWarnings(as.numeric(ratio_txt))
  if (length(ratio_num) == 1L && isTRUE(is.infinite(ratio_num))) {
    "infinitely more support"
  } else {
    paste(ratio_txt, "times more support")
  }
}
