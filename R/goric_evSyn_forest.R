# =============================================================================
# Forest-type plot for a GORICA evidence synthesis based on (standardized)
# estimates and their covariance matrices (input type 'est_vcov' or 'escalc'):
# per study the ratio of GORICA weights (best hypothesis versus another one)
# with its confidence interval (CI; from goric_CI()), and at the bottom the
# aggregated (pooled) ratio with its CI (from evSyn_CI()).
# =============================================================================

evSyn_forest <- function(object, vs = NULL, best = NULL, level = 0.95,
                         method_study = c("invert", "boot", "delta"),
                         method_aggregated = c("boot", "delta", "mc"),
                         B = 1000L, seed = NULL, ...) {

  if (!inherits(object, "evSyn") || !inherits(object, c("evSyn_est", "evSyn_gorica")) ||
      is.null(object$goric_studies)) {
    stop("\nrestriktor ERROR: The forest plot is only available for an evSyn object based on ",
         "(standardized) estimates and their covariance matrices (input type 'est_vcov' or ",
         "'escalc') or on goric objects (input type 'gorica'); for the other input types, there is no information about the sampling variability.",
         call. = FALSE)
  }
  check_suggested("ggplot2", "evSyn_forest()")
  # Two-level evidence synthesis (evSyn(..., cluster = , dependence = "cluster")):
  # the order, names, and weights in the object are those of the clusters, 
  # while goric_studies contains the studies (in the input order). Then, one 
  # row per cluster is shown (the unit of the synthesis), with the studies of 
  # that cluster below it (in grey); cf. the forest plot with aggregated values
  # in metafor (aggregate per cluster, then plot with the multilevel result).
  ci_info <- object$cluster_info
  two_level <- !is.null(ci_info) && identical(ci_info$dependence, "cluster") &&
    ci_info$n_clusters < ci_info$n_studies
  method_study  <- match.arg(method_study)
  method_aggregated <- match.arg(method_aggregated)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
    stop("\nrestriktor ERROR: The argument 'level' should be a single number in between 0 and 1.",
         call. = FALSE)
  }
  .evSyn_check_count(B, "B", min = 2L, what = "the number of bootstrap draws")
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || is.na(seed))) {
    stop("\nrestriktor ERROR: The argument 'seed' should be a single number (or NULL).", call. = FALSE)
  }
  # The state of the random number generator of the user is restored on exit 
  # (also when 'seed' is used), see con_rng_state().
  old_rng <- con_rng_state()
  on.exit(con_rng_restore(old_rng), add = TRUE)
  if (!is.null(seed)) set.seed(seed)

  type_label <- toupper(object$type)
  type_ev <- object$type_ev
  unit_cap <- .evSyn_unit_label(type_ev)
  units    <- .evSyn_unit_label(type_ev, plural = TRUE, capital = FALSE)
  goric_list <- object$goric_studies            # input order of the studies
  S <- length(goric_list)
  hn <- colnames(object$LL_m)                   # hypothesis names (as in evSyn)
  M <- length(hn)
  if (M < 2L) {
    stop("\nrestriktor ERROR: At least two hypotheses are needed for ratios of weights.", call. = FALSE)
  }
  prior <- object$priorICweights
  if (is.null(prior) || length(prior) != M) prior <- rep(1 / M, M)
  prior <- prior / sum(prior)
  final_w <- object$Cumulative_GORICA_weights["Final", hn]

  # Best hypothesis (default: highest final weight) and the comparison hypotheses
  if (is.null(best)) best <- hn[which.max(final_w)]
  if (!best %in% hn) {
    stop("\nrestriktor ERROR: 'best' should be one of: ", paste(sQuote(hn), collapse = ", "), ".", call. = FALSE)
  }
  if (is.null(vs)) vs <- setdiff(hn, best)
  if (!all(vs %in% hn) || best %in% vs) {
    stop("\nrestriktor ERROR: 'vs' should consist of hypotheses (other than 'best') from: ",
         paste(sQuote(hn), collapse = ", "), ".", call. = FALSE)
  }
  b <- match(best, hn)

  # Study order and labels as in the evSyn object (possibly re-ordered)
  if (two_level) {
    # studies in the input order (the object's order and names are those of the clusters)
    ord <- seq_len(S)
    st_names <- ci_info$study_names
    if (is.null(st_names) || length(st_names) != S) st_names <- as.character(seq_len(S))
    sw <- ci_info$study_weights
  } else {
    ord <- object$order_studies
    if (is.null(ord)) ord <- seq_len(S)
    st_names <- object$study_names
    if (is.null(st_names)) st_names <- as.character(ord)
    sw <- object$study_weights
  }
  if (is.null(sw)) sw <- rep(1 / S, S)
  sw <- sw / sum(sw)
  # The labels of the rows must be unique (they are the levels of a factor), 
  # and differ from the label of the aggregated result.
  pooled_label <- "Aggregated (pooled)"
  if (anyDuplicated(as.character(st_names)) > 0L) {
    stop("\nrestriktor ERROR: The names of the ", units, " in the evSyn object must be unique for the ",
         "forest plot; the following name(s) are used more than once: ",
         paste(sQuote(unique(as.character(st_names)[duplicated(as.character(st_names))]), FALSE), collapse = ", "),
         ". Specify unique names via the argument 'study_names' of evSyn().", call. = FALSE)
  }
  if (pooled_label %in% trimws(as.character(st_names))) {
    stop("\nrestriktor ERROR: The name ", sQuote(pooled_label, FALSE), " is used for the aggregated ",
         "result in the forest plot, so it cannot be used as the name of one of the ", units, 
         ". Specify another name via the argument 'study_names' of evSyn().", call. = FALSE)
  }

  # Study-specific CIs (goric_CI); as the study-specific weights in evSyn, the 
  # study-specific ratios do not include the prior IC weights (priorICweights);
  # those are used in the aggregated ratio only. For goric objects as input, 
  # possible prior IC weights used in these objects are removed.
  study_rows <- list()
  for (pos in seq_len(S)) {
    s <- ord[pos]
    g <- goric_list[[s]]
    mg <- as.character(g$result$model)       # labels in the goric object (same order)
    ci <- suppressMessages(suppressWarnings(goric_CI(g, level = level, method = method_study, B = B)))
    rd <- ci$ratio_weights
    for (k in vs) {
      kk <- match(k, hn)
      j <- which(rd$model == mg[b] & rd$vs == mg[kk])
      # remove the ratio of the prior IC weights used in the goric object (if any)
      pg <- g$priorICweights
      if (is.null(pg) || length(pg) != M) pg <- rep(1 / M, M)
      pr <- 1 / (pg[b] / pg[kk])
      # priorICweights_study = TRUE: also use the prior IC weights in the study-specific ratios
      if (isTRUE(object$priorICweights_study)) pr <- pr * prior[b] / prior[kk]
      study_rows[[length(study_rows) + 1L]] <- data.frame(
        comparison = paste0(best, " vs. ", k), label = st_names[pos], kind = "study",
        ratio = rd$ratio[j] * pr, lower = rd$lower[j] * pr, upper = rd$upper[j] * pr,
        same_fit = isTRUE(rd$same_loglik[j]), study_weight = sw[s], study = s,
        stringsAsFactors = FALSE)
    }
  }
  df <- do.call(rbind, study_rows)
  row_levels <- st_names

  if (two_level) {
    # Cluster rows: as in the two-level synthesis, the studies within a cluster
    # are averaged (weighted by the study weights, rescaled within the cluster)
    # on the log scale. The studies within a cluster are treated as fully 
    # dependent (as in evSyn_CI()); then, the quantiles of the average are the 
    # averages of the quantiles, so the CI of a cluster consists of the 
    # (weighted) averages of the log CI bounds of its studies.
    cl <- ci_info$cluster
    c_ord <- object$order_studies
    if (is.null(c_ord) || length(c_ord) != ci_info$n_clusters) c_ord <- seq_len(ci_info$n_clusters)
    c_names <- ci_info$levels[c_ord]
    w_cl <- vapply(c_names, function(lv) sum(sw[cl == lv]), numeric(1))
    cl_rows <- list(); row_levels <- character(0)
    for (lv in c_names) {
      idx <- which(cl == lv)
      lab_c <- paste0("Cluster ", lv)
      lab_s <- paste0("   ", st_names[idx])
      row_levels <- c(row_levels, lab_c, lab_s)
      for (k in vs) {
        cmp <- paste0(best, " vs. ", k)
        dk <- df[df$comparison == cmp & df$study %in% idx, , drop = FALSE]
        ww <- sw[dk$study] / sum(sw[dk$study])
        wlog <- function(x) exp(sum(ww * log(x)))
        cl_rows[[length(cl_rows) + 1L]] <- data.frame(
          comparison = cmp, label = lab_c, kind = "cluster",
          ratio = wlog(dk$ratio), lower = wlog(dk$lower), upper = wlog(dk$upper),
          same_fit = all(dk$same_fit), study_weight = unname(w_cl[lv]), study = NA_integer_,
          stringsAsFactors = FALSE)
      }
      df$label[df$study %in% idx] <- paste0("   ", df$label[df$study %in% idx])
    }
    df <- rbind(df, do.call(rbind, cl_rows))
  }

  # Aggregated CIs (evSyn_CI; re-used from evSyn(..., CI = TRUE) when possible)
  pooled_note <- NULL
  ci_p <- NULL
  if (type_ev == "average") {
    # Deliberately no CI in the plot: the analyses (of the same data) are 
    # dependent, so the CI of the aggregated ratio rests on an assumption about 
    # that dependence (see evSyn_CI(), which gives such a CI; argument 'rho').
    pooled_note <- paste0("No CI is shown for the aggregated ratio, since the ", units,
                          " (multiple analyses of the same data) are dependent (see evSyn_CI()).")
  } else if (!is.null(object$CI) && isTRUE(all.equal(object$CI$level, level)) &&
             identical(object$CI$method, method_aggregated)) {
    ci_p <- object$CI
  } else {
    ci_p <- evSyn_CI(object, level = level, method = method_aggregated, B = B)
  }
  pooled_rows <- lapply(vs, function(k) {
    fin <- final_w[best] / final_w[k]
    lo <- up <- NA_real_
    if (!is.null(ci_p)) {
      j <- which(ci_p$ratio_weights$model == best & ci_p$ratio_weights$vs == k)
      if (length(j) == 1L) { lo <- ci_p$ratio_weights$lower[j]; up <- ci_p$ratio_weights$upper[j] }
    }
    data.frame(comparison = paste0(best, " vs. ", k), label = "Aggregated (pooled)", kind = "pooled",
               ratio = unname(fin), lower = lo, upper = up, same_fit = FALSE, study_weight = NA_real_,
               study = NA_integer_, stringsAsFactors = FALSE)
  })
  df <- rbind(df, do.call(rbind, pooled_rows))
  df$comparison <- factor(df$comparison, levels = paste0(best, " vs. ", vs))
  # first study on top, the aggregated result at the bottom
  df$label <- factor(df$label, levels = rev(c(row_levels, "Aggregated (pooled)")))
  df$point_type <- ifelse(df$kind == "pooled", "Aggregated (pooled)",
                          ifelse(df$kind == "cluster", "Cluster",
                                 ifelse(df$same_fit, paste0(unit_cap, ": same LL (ratio at a bound if nested)"),
                                        unit_cap)))

  weighted <- length(unique(round(sw, 12))) > 1 && !two_level
  pct <- paste0(format(100 * level), "%")
  cap <- paste0("Horizontal lines: ", pct, " CIs (", units, ": goric_CI(), method = '", method_study,
                if (is.null(ci_p)) "" else paste0("'; aggregated: evSyn_CI(), method = '", ci_p$method), "').\n",
                "Dashed line: ratio = 1 (equal support).")
  if (weighted) cap <- paste0(cap, "\nPoint size: study weight.")
  if (two_level) {
    cap <- paste0(cap, "\nTwo-level evidence synthesis: per cluster, the (weighted) average of its studies ",
                  "(grey) on the log scale; its CI treats these studies as fully dependent (as evSyn_CI()).")
  }
  if (length(unique(prior)) > 1) {
    cap <- paste0(cap, if (isTRUE(object$priorICweights_study)) {
      "\nThe ratios include the ratio of the prior IC weights (priorICweights)."
    } else {
      paste0("\nThe aggregated ratio includes the ratio of the prior IC weights (priorICweights); the ",
             .evSyn_unit_label(type_ev, capital = FALSE), "-specific ratios do not.")
    })
  }
  if (!is.null(pooled_note)) cap <- paste0(cap, "\n", pooled_note)

  shape_vals <- c(16, 1, 15, 18)
  names(shape_vals) <- c(unit_cap, paste0(unit_cap, ": same LL (ratio at a bound if nested)"), "Cluster",
                         "Aggregated (pooled)")
  shape_vals <- shape_vals[names(shape_vals) %in% unique(df$point_type)]

  p <- ggplot2::ggplot(df, ggplot2::aes(y = .data[["label"]], x = .data[["ratio"]])) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "gray50") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data[["lower"]], xmax = .data[["upper"]],
                       colour = .data[["kind"]]), linewidth = 0.8, na.rm = TRUE) +
    {
      if (weighted) {
        ggplot2::geom_point(ggplot2::aes(shape = .data[["point_type"]], colour = .data[["kind"]],
                       size = ifelse(.data[["kind"]] == "pooled", NA, .data[["study_weight"]])),
                   na.rm = TRUE)
      } else {
        ggplot2::geom_point(ggplot2::aes(shape = .data[["point_type"]], colour = .data[["kind"]]), size = 3)
      }
    } +
    {
      if (weighted) ggplot2::geom_point(data = df[df$kind == "pooled", , drop = FALSE],
                               ggplot2::aes(shape = .data[["point_type"]], colour = .data[["kind"]]), size = 5)
    } +
    ggplot2::scale_x_log10(labels = function(b) vapply(b, function(v) {
      if (is.na(v)) return(NA_character_)
      format(v, scientific = abs(log10(v)) > 5, drop0trailing = TRUE, trim = TRUE)
    }, character(1))) +
    ggplot2::scale_shape_manual(values = shape_vals, breaks = names(shape_vals)) +
    # legend symbols in the same colours as in the plot (aggregated result in orange)
    ggplot2::guides(shape = ggplot2::guide_legend(override.aes = list(
      colour = ifelse(names(shape_vals) == "Aggregated (pooled)", "#D95F02",
                      ifelse(two_level & names(shape_vals) != "Cluster", "gray60", "black")),
      size = ifelse(names(shape_vals) == "Aggregated (pooled)", 4, 3)))) +
    ggplot2::scale_colour_manual(values = c(study = if (two_level) "gray60" else "black",
                                            cluster = "black", pooled = "#D95F02"), guide = "none") +
    { if (weighted) ggplot2::scale_size_continuous(range = c(1.5, 5), guide = "none") } +
    ggplot2::facet_wrap(~ comparison, scales = "free_x") +
    ggplot2::labs(x = paste0("Ratio of ", type_label, " weights (log scale)"), y = NULL, shape = NULL,
         title = paste0("Ratio of ", type_label, " weights per ",
                        .evSyn_unit_label(type_ev, capital = FALSE), " and aggregated (pooled) ratio"),
         subtitle = paste(type_ev, "Evidence Synthesis results"),
         caption = cap) +
    ggplot2::theme(
      legend.position = "bottom",
      plot.margin = ggplot2::unit(c(1, 1, 1, 1), "cm"),
      legend.text = ggplot2::element_text(size = 11),
      axis.text = ggplot2::element_text(size = 11),
      axis.title.x = ggplot2::element_text(size = 13),
      panel.background = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_line(colour = "black"),
      strip.text = ggplot2::element_text(size = 12),
      plot.title = ggplot2::element_text(hjust = 0.5, size = 14),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 12),
      plot.caption = ggplot2::element_text(hjust = 0, size = 9)
    )

  attr(p, "forest_data") <- df
  p
}
