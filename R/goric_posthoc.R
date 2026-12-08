# Post-hoc analysis: the best hypothesis versus its complement ---------------
#
# After a goric(a) analysis with a set of hypotheses (e.g., several
# order-restricted hypotheses plus the unconstrained safeguard), the
# hypothesis with the highest GORIC(A) weight is the best in that set. This
# function evaluates that best hypothesis also against its own complement
# (by re-running goric() with only that hypothesis and comparison =
# "complement"). This gives:
#  - the ratio of GORIC(A) weights of the best hypothesis versus its
#    complement, and
#  - the conditional error probability, that is, the probability (given
#    the data) that choosing the best hypothesis is incorrect (i.e., the
#    GORIC(A) weight of the complement).
# Since the hypothesis is selected based on the data, this is a post-hoc
# (exploratory) analysis, which can be used as information for future
# research.
#
# The post-hoc analysis is performed (i.e., is applicable) when the best
# hypothesis is one of the specified hypotheses; not when the best is the
# unconstrained hypothesis, a complement, or Heq, and not when the output
# already contains the best hypothesis versus its complement (comparison =
# "complement", or add_Hc with the best hypothesis as reference).
#
# It can be called directly (goric_posthoc(goric_object)) or via goric()'s
# argument posthoc, in which case the result is stored in
# goric_object$posthoc and shown by print() and summary(). By default
# (posthoc = TRUE), goric() performs it only when there is more than one
# specified hypothesis and one of these is the best, and otherwise skips it
# silently; when the user explicitly specifies posthoc = TRUE, the reason
# for not performing it is reported. posthoc = FALSE switches it off (as
# done in all internal goric() calls, e.g., in benchmark() and evSyn()).

goric_posthoc <- function(object, priorICweights = NULL, ...) {

  if (!inherits(object, "con_goric")) {
    stop(paste0("\nrestriktor ERROR: the object should be of class 'con_goric' ",
                "(i.e., output from the goric() function). It now belongs to class(es): ",
                paste(class(object), collapse = ", "), "."), call. = FALSE)
  }
  if (!is.null(object$rerun_args)) {
    rerun_args <- object$rerun_args
  } else {
    stop(paste0("\nrestriktor ERROR: the goric object does not contain the information ",
                "needed for the post-hoc analysis (element 'rerun_args'). Please re-run ",
                "goric() with the current version of restriktor."), call. = FALSE)
  }

  type       <- object$type
  result     <- object$result
  comparison <- object$comparison
  Heq        <- isTRUE(object$Heq)

  # best hypothesis, based on the IC weights (as in the print output)
  best_idx  <- which.max(result_ic_weights(result))
  best_name <- as.character(result$model[best_idx])

  # names of the user-specified hypotheses (Heq excluded)
  hypo_names <- setdiff(object$objectNames, "Heq")

  out <- list(applicable = FALSE, reason = NULL, best = best_name, type = type)
  class(out) <- "goric_posthoc"

  # When is the post-hoc analysis (not) applicable?
  if (!(best_name %in% hypo_names)) {
    if (best_name == "unconstrained") {
      out$reason <- paste0("The unconstrained hypothesis is the best in the set. That is, ",
                           "none of the specified hypotheses is supported (enough); hence, ",
                           "a post-hoc analysis of the best hypothesis versus its complement ",
                           "is not meaningful.")
    } else if (best_name == "Heq") {
      out$reason <- paste0("The equality-restricted hypothesis Heq is the best in the set; ",
                           "hence, a post-hoc analysis of the best (order-restricted) hypothesis ",
                           "versus its complement is not performed.")
    } else {
      out$reason <- paste0("The best hypothesis in the set (", sQuote(best_name), ") is a ",
                           "complement; hence, a post-hoc analysis of the best (specified) ",
                           "hypothesis versus its complement is not performed.")
    }
    return(out)
  }
  if (comparison == "complement") {
    out$reason <- paste0("The output already contains the evaluation of the hypothesis ",
                         "versus its complement; hence, no post-hoc analysis is needed.")
    return(out)
  }
  # add_Hc: if the best hypothesis is the one whose complement is in the set, 
  # the output already contains it versus its complement (the ratio of their 
  # IC weights is the same as in the post-hoc analysis)
  if (!is.null(object$add_Hc) && identical(best_name, as.character(object$add_Hc))) {
    out$reason <- paste0("The best hypothesis (", sQuote(best_name), ") is the one whose ",
                         "complement was added (add_Hc); the output already contains it versus its ",
                         "complement (with the same ratio of IC weights); hence, no post-hoc ",
                         "analysis is needed.")
    return(out)
  }

  # (equality-restricted only?) If so, its complement is the unconstrained
  # hypothesis (as in goric()).
  best_pos <- match(best_name, object$objectNames)
  # (at least one equality: its complement is the unconstrained hypothesis)
  ceq_only <- isTRUE(object$neq[[best_pos]] > 0L)

  # prior IC weights for the best hypothesis and its complement: equal ones,
  # unless the user specifies them here. (Also when the prior weights in the
  # original set are unequal: the post-hoc comparison is a different one, and
  # the print output then says how to specify other prior weights.)
  pr <- object$priorICweights
  priorICweights_set_unequal <- !is.null(pr) && length(pr) == nrow(result) &&
    any(abs(pr - pr[1]) > 1e-12)
  if (!is.null(priorICweights)) {
    check_priorICweights_values(priorICweights)
    if (length(priorICweights) != 2L) {
      stop(paste0("\nrestriktor ERROR: The argument 'priorICweights' should consist of 2 ",
                  "elements, namely one for the best hypothesis and one for its complement. ",
                  "It now consists of ", length(priorICweights), " elements."), call. = FALSE)
    }
    priorICweights <- priorICweights / sum(priorICweights)
    priorICweights_set_unequal <- FALSE  # (no note needed: specified by the user)
  } else {
    priorICweights <- c(0.5, 0.5)
  }

  # re-run goric() with the best hypothesis versus its complement
  hypotheses_best <- rerun_args$hypotheses[best_pos - as.integer(Heq)]
  names(hypotheses_best) <- best_name
  if (is.null(rerun_args$object)) {
    obj <- object$model.org
    class(obj) <- setdiff(class(obj), "goric")
  } else {
    obj <- rerun_args$object
  }
  ldots <- rerun_args$ldots
  ldots <- ldots[setdiff(names(ldots), c("control", "comparison", "hypotheses", "posthoc",
                                         "CI", "add_Hc", "Heq", "priorICweights"))]
  args <- c(list(object = obj, hypotheses = hypotheses_best,
                 comparison = if (ceq_only) "unconstrained" else "complement",
                 type = type, VCOV = rerun_args$VCOV, sample_nobs = rerun_args$sample_nobs,
                 penalty_factor = object$penalty_factor, Heq = FALSE,
                 priorICweights = priorICweights,
                 nr_nuis_param = rerun_args$nr_nuis_param,
                 posthoc = FALSE, CI = FALSE,
                 control = rerun_args$control, debug = FALSE),
            ldots)
  # (messages are suppressed: they would repeat those of the original analysis,
  # e.g., that the complement of an equality-restricted hypothesis is the
  # unconstrained hypothesis)
  res <- suppressMessages(do.call(goric.default, args))

  out$applicable     <- TRUE
  out$hypothesis     <- if (!is.null(object$hypotheses_usr)) object$hypotheses_usr[[best_name]] else NULL
  out$comparison     <- res$comparison # "complement" (or "unconstrained" if equality-restricted only)
  out$result         <- res$result
  out$ratio.gw       <- unname(res$ratio.gw[1, 2])
  out$error_prob     <- unname(result_ic_weights(res$result)[2])
  out$priorICweights <- priorICweights
  out$priorICweights_set_unequal <- priorICweights_set_unequal
  out$goric          <- res

  out
}


print.goric_posthoc <- function(x, digits = max(3, getOption("digits") - 4), ...) {
  IC_lab <- toupper(x$type)
  # same layout as the output of goric(): title, Results (Values, Weights), 
  # Conclusion, and Note
  cat(sprintf("restriktor (%s): post-hoc analysis (information for future research), in which the best hypothesis is evaluated against its complement:\n\n",
              packageDescription("restriktor", fields = "Version")))
  if (!isTRUE(x$applicable)) {
    cat(paste0(x$reason, "\n"))
    return(invisible(x))
  }

  # Results: values and weights (columns with the same width in both tables, 
  # such that they line up, as in print.con_goric())
  df <- x$result[, 1:7]
  df[, -1] <- lapply(df[, -1], function(v) sprintf(paste0("%.", digits, "f"), v))
  pairs <- list(c(1, 1), c(2, 5), c(3, 6), c(4, 7))
  w <- integer(7)
  for (p in pairs) w[p] <- max(nchar(names(df)[p]), nchar(unlist(df[p])))
  pad <- function(cols) {
    out <- df[, cols]
    for (k in seq_along(cols)) {
      out[[k]] <- sprintf("%*s", w[cols[k]], out[[k]])
      names(out)[k] <- sprintf("%*s", w[cols[k]], names(df)[cols[k]])
    }
    out
  }
  cat("Results:\n\n")
  cat("Values:\n")
  print(pad(1:4), print.gap = 2, quote = FALSE)
  cat("\nWeights:\n")
  print(pad(c(1, 5:7)), print.gap = 2, quote = FALSE)

  # Conclusion
  compl_lab <- if (identical(x$comparison, "unconstrained")) {
    "the unconstrained hypothesis (which is the complement of a hypothesis with at least one equality restriction)"
  } else {
    "its complement"
  }
  ratio <- x$ratio.gw
  ratio_txt <- if (ratio > 10000) sprintf("%.2e", ratio) else sprintf("%.2f", ratio)
  cat("\nConclusion:\n")
  if (isTRUE(as.numeric(ratio_txt) == 1)) {
    cat(paste0("The best hypothesis in the set, ", sQuote(x$best), ", and ", compl_lab, 
               " have (rounded to 2 decimals) equal support.\n"))
  } else if (ratio >= 1) {
    cat(paste0("The best hypothesis in the set, ", sQuote(x$best), ", has ", 
               times_more_support(ratio_txt), " than ", compl_lab, ".\n"))
  } else {
    inv <- 1 / ratio
    inv_txt <- if (inv > 10000) sprintf("%.2e", inv) else sprintf("%.2f", inv)
    cat(paste0("Although ", sQuote(x$best), " is the best hypothesis in the set, ",
               compl_lab, " has ", inv_txt, " times more support than ", sQuote(x$best), ".\n"))
  }
  cat(paste0("The conditional error probability, that is, the probability (given the data) ",
             "that choosing ", sQuote(x$best), " (over ", compl_lab, ") is incorrect, is ",
             sprintf("%.3f", x$error_prob), ".\n"))

  # Note
  notes <- paste0("The hypothesis is selected based on the data; hence, this is a post-hoc ",
                  "(exploratory) result, which can be used to inform future research, ",
                  "but not as a confirmatory evaluation.")
  if (isTRUE(x$priorICweights_set_unequal)) {
    notes <- c(notes, paste0("The prior ", IC_lab, " weights (priorICweights) in the original ",
                             "set were unequal; here, equal prior weights are used for ",
                             sQuote(x$best), " and ", compl_lab, ". For other prior weights, use ",
                             "goric_posthoc(<goric object>, priorICweights = c(<", sQuote(x$best),
                             ">, <complement>))."))
  }
  cat(if (length(notes) > 1) "\nNotes:\n" else "\nNote:\n")
  cat(paste0(if (length(notes) > 1) "- " else "", notes, collapse = "\n"), "\n", sep = "")
  invisible(x)
}
