plot.benchmark <- function(x, output_type = c("rgw", "rlw", "gw", "ld"),
                           percentiles = NULL, x_lim = c(), log_scale = FALSE,
                           opacity = 0.50, nrow_grid = NULL, ncol_grid = 1,
                           distr_grid = FALSE, ...) {

  # Ensure the object is of class 'benchmark_means'
  if (!inherits(x, "benchmark")) {
    stop("\nrestriktor ERROR: Invalid object. The object should be of class 'benchmark'.", call. = FALSE)
  }
  check_suggested("ggplot2", "plot() for benchmark objects")

  # 'alpha' was the original name of this argument; renamed to 'opacity' since
  # 'alpha' is also (and more commonly) used for a statistical significance
  # level, which was confusing here where it means plotting transparency and
  # has nothing to do with significance. Still accepted for backward
  # compatibility with existing scripts, with a deprecation warning; 'opacity'
  # (if explicitly supplied) takes precedence over a simultaneously-supplied
  # 'alpha'.
  ldots <- list(...)
  if (!is.null(ldots$alpha)) {
    warning("The 'alpha' argument to plot.benchmark() has been renamed to 'opacity' ",
            "(it controls plotting transparency, not a statistical significance ",
            "level). 'alpha' still works for now but is deprecated and may be ",
            "removed in a future version; please switch to 'opacity'.", call. = FALSE)
    if (missing(opacity)) {
      opacity <- ldots$alpha
    }
    ldots$alpha <- NULL
  }

  # Check if the output_type is valid
  output_type <- match.arg(output_type, c("rgw", "rlw", "gw", "ld"))

  # Checks of the other arguments
  check_benchmark_probs(percentiles, "percentiles")
  for (nm in c("nrow_grid", "ncol_grid")) {
    val <- get(nm)
    if (!is.null(val) && (!is.numeric(val) || length(val) != 1L || is.na(val) ||
                          !is.finite(val) || val < 1 || val != round(val))) {
      stop("\nrestriktor ERROR: The argument '", nm, "' should be NULL or a single whole ",
           "number >= 1.", call. = FALSE)
    }
  }
  if (!is.numeric(opacity) || length(opacity) != 1L || is.na(opacity) ||
      opacity < 0 || opacity > 1) {
    stop("\nrestriktor ERROR: The argument 'opacity' should be a single number between 0 and 1.",
         call. = FALSE)
  }
  for (nm in c("log_scale", "distr_grid")) {
    val <- get(nm)
    if (!is.logical(val) || length(val) != 1L || is.na(val)) {
      stop("\nrestriktor ERROR: The argument '", nm, "' should be TRUE or FALSE.",
           call. = FALSE)
    }
  }
  # The differences in log-likelihood values (output_type = "ld") can be
  # negative or zero (zero means an equal fit), for which the logarithm is not
  # defined: a log10 x-axis would drop these values and the reference line at
  # zero (or fail in ggplot2 when no positive value is left).
  if (log_scale && output_type == "ld") {
    stop("\nrestriktor ERROR: log_scale = TRUE cannot be used with output_type = \"ld\": ",
         "the differences in log-likelihood values can be negative or zero, for which ",
         "the logarithm is not defined. Use log_scale = FALSE for output_type = \"ld\"; ",
         "a log10 x-axis is available for the ratios (output_type = \"rgw\" or \"rlw\") ",
         "and the weights (\"gw\").", call. = FALSE)
  }
  if (!is.null(x_lim) && (!is.numeric(x_lim) || length(x_lim) != 2L || anyNA(x_lim))) {
    stop("\nrestriktor ERROR: The argument 'x_lim' should be NULL or a numeric vector of ",
         "length 2 (the lower and upper limit of the x-axis).", call. = FALSE)
  }

  #legend_lab <- names(x$benchmarks$goric_weights)
  # first letter to upper-case
  #paste0(toupper(substring(x$type, 1, 1)), substring(x$type, 2))
  goric_type <- toupper(x$type)
  comparison <- x$comparison
  pref_hypo_name <- x$pref_hypo_name
  # Same "Reference Hypothesis" vs. "Preferred Hypothesis" distinction as
  # print.benchmark() (see its comment for the full rationale): only switches
  # when the user deliberately set 'Href'/'H_NE' to something other than the
  # best-supported hypothesis. Unlike print.benchmark(), the plot title does
  # NOT also name the best-supported hypothesis when they differ -- there is
  # no good place for a parenthetical in a one-line title -- so a reader who
  # needs that should check print(x) alongside the plot.
  href_is_custom <- isTRUE(x$href_is_custom)
  hypo_label <- if (href_is_custom) "Reference Hypothesis" else "Preferred Hypothesis"

  # x$benchmarks/x$pctl_Sample/x$pctl_medianRefPop/x$overlap are nested list
  # fields (each keyed by output_type, e.g. x$benchmarks$goric_weights) since
  # the output was restructured this way -- older benchmark_means()/
  # benchmark_asymp() objects (built before that change, e.g. still sitting
  # in an R session or loaded from a saved .RData/.rds file) instead have
  # flat fields like x$benchmarks_goric_weights, so x$benchmarks$goric_weights
  # silently evaluates to NULL for them (R's '$' does not error on a missing
  # list field). Left unchecked, that NULL propagates all the way down to
  # 'percentiles' becoming numeric(0) below, which only surfaces much later
  # as a cryptic "arguments imply differing number of rows" error out of
  # data.frame() -- so catch it here instead, with a message that actually
  # says what's wrong.
  if (is.null(x$benchmarks) || is.null(x$benchmarks$goric_weights)) {
    stop("\nrestriktor ERROR: 'x' does not have the expected x$benchmarks$goric_weights ",
         "field. This usually means 'x' is a benchmark object computed with an older ",
         "version of benchmark_means()/benchmark_asymp() (from before its output was ",
         "restructured into nested benchmarks/pctl_Sample/pctl_medianRefPop/overlap ",
         "lists) -- e.g. one still held in your R session, or reloaded from a saved ",
         ".RData/.rds file. Please rerun benchmark_means()/benchmark_asymp() to get a ",
         "fresh benchmark object, then call plot() on that.", call. = FALSE)
  }

  # values are extracted from benchmark
  if (is.null(percentiles)) {
    # exclude sample
    percentile_names <- colnames(x$benchmarks$goric_weights[[1]])[-1]
    percentiles <- as.numeric(sub("%", "", percentile_names)) / 100
  }
  
  # Define the labels based on the output_type
  if (output_type == "gw") {
    DATA <- x$combined_values$gw_combined
    sample_value <- x$benchmarks$goric_weights[[1]][1]
    xlabel <- paste(goric_type, "Weights")
    title <- paste0("Benchmark: ", goric_type, "-Weights Distribution for ", hypo_label, " ", pref_hypo_name)
  } else if (output_type == "rgw") {
    DATA <- x$combined_values$rgw_combined
    sample_value <- x$benchmarks$ratio_goric_weights[[1]][, 1, drop = FALSE]
    xlabel <- paste("Ratio", goric_type, "Weights")
    title <- paste0("Benchmark: Ratio-", goric_type, "-Weights Distribution for ", hypo_label, " ", pref_hypo_name)
  } else if (output_type == "rlw") {
    DATA <- x$combined_values$rlw_combined  
    sample_value <- x$benchmarks$ratio_ll_weights[[1]][, 1, drop = FALSE]
    xlabel <- "Ratio Log-likelihood Weights"
    title <- paste0("Benchmark: Ratio-Log-Likelihood-Weights Distribution for ", hypo_label, " ", pref_hypo_name)
  } else if (output_type == "ld") {
    DATA <- x$combined_values$ld_combined
    sample_value <- x$benchmarks$difLL[[1]][, 1, drop = FALSE]
    xlabel <- "Log-likelihood Difference"
    title <- paste0("Benchmark: Log-likelihood-Difference Distribution for ", hypo_label, " ", pref_hypo_name)
  }
  
  # A density needs at least two draws per population.
  n_draws <- vapply(DATA, function(m) {
    m <- as.matrix(m)
    if (ncol(m) == 0L) 0L else min(colSums(!is.na(m)))
  }, numeric(1))
  if (length(n_draws) == 0L || any(n_draws < 2)) {
    stop("\nrestriktor ERROR: The benchmark distributions cannot be plotted: there are fewer ",
         "than two draws for at least one population. Please rerun the ",
         "benchmark with a larger number of draws ('iter').", call. = FALSE)
  }

  # -------------------------------------------------------------------------
  # Per column of draws: the population it belongs to and the comparison of
  # hypotheses (preferred/reference hypothesis versus another one). These are
  # kept as such, instead of being parsed back from the combined label
  # "<population> (<comparison>)": the name of a population can contain
  # parentheses itself (e.g., "A (small)").
  pop_label <- function(list_name) {
    if (inherits(x, "benchmark_asymp")) {
      sub("^pop_est", "Population estimates", list_name)
    } else {
      sub("^pop_es", "Effect-size", list_name)
    }
  }
  comparison_names <- function(list_name) {
    cn <- colnames(DATA[[list_name]])
    # the labels of the rows with the sample values (same order as the columns
    # with the draws)
    rn <- rownames(sample_value)
    if (output_type != "gw" && !is.null(rn) && length(rn) == NCOL(DATA[[list_name]])) {
      rn
    } else {
      trimws(paste(pref_hypo_name, cn))
    }
  }
  group_info <- do.call(rbind, lapply(names(DATA), function(list_name) {
    data.frame(Group_pop_values = pop_label(list_name),
               Group_hypo_comparison = if (output_type == "gw") {
                 rep(pref_hypo_name, NCOL(DATA[[list_name]]))
               } else {
                 comparison_names(list_name)
               },
               stringsAsFactors = FALSE)
  }))

  new_combined_values <- lapply(names(DATA), function(list_name) { 
    colnames <- colnames(DATA[[list_name]])
    new_colnames <- construct_colnames(list_name, colnames, pref_hypo_name)
    colnames(DATA[[list_name]]) <- new_colnames
    DATA[[list_name]]
  })
  
  df <- combine_matrices_cbind(new_combined_values)
  # (unique labels; they are used to tell the columns apart below)
  names(df) <- make.unique(names(df))
  # the column of 'df' of each row of the long format below
  df_col <- rep(seq_len(ncol(df)), each = nrow(df))
  # -------------------------------------------------------------------------
  
  # Reshape the dataframe 
  df_long <- reshape(df, 
                     varying = list(1:length(df)),
                     v.names = "Value", 
                     timevar = "Group", 
                     times = names(df), 
                     direction = "long")
  row.names(df_long) <- NULL
  
  if (inherits(x, "benchmark_asymp")) {
    df_long$Group <- sub("^pop_est", "Population estimates", df_long$Group)
  } else {
    df_long$Group <- sub("^pop_es", "Effect-size", df_long$Group)
  } 
  
  # Rename the Group column to replace triple dots with equals sign
  df_long$Group <- factor(df_long$Group, levels = unique(df_long$Group))
  
  percentile_df <- aggregate(Value ~ Group, data = df_long, function(x) {
    quantile(x, probs = percentiles, names = TRUE, na.rm = TRUE)
  })
  
  # One column per percentile, also when there is only one percentile (then,
  # aggregate() returns a vector instead of a matrix).
  percentile_values <- matrix(percentile_df$Value, ncol = length(percentiles))
  colnames(percentile_values) <- paste0(percentiles * 100, "%")
  percentile_df <- data.frame(Group = percentile_df$Group, percentile_values, check.names = FALSE)
  
  n_plots <- ncol(DATA[[1]])
  first_group <- levels(factor(df_long$Group))[1:n_plots]
  first_group_data <- subset(df_long, Group %in% first_group)
  # first groups are the ones with no-effect or ES = 0 (at least when the default is used, otherwise the first population est./size)
  percentile_first_group <- percentile_df[percentile_df$Group %in% first_group, ]
  rownames(percentile_first_group) <- NULL
  
  # only the first colour of the ColorBrewer "Set3" palette is used (this was
  # scales::brewer_pal(palette = "Set3")(n)[1]; hard-coded to avoid a
  # dependency on 'scales' for a single colour)
  first_group_color <- "#8DD3C7"

  if (!output_type == "gw") {
    # sub plots per hypo, dus h1 vs h2, maar wel alle ES in dezelfde plot
    df_long$Group_pop_values <- group_info$Group_pop_values[df_col]
    df_long$Group_hypo_comparison <- group_info$Group_hypo_comparison[df_col]
    sample_value <- setNames(as.vector(t(sample_value)), rownames(sample_value))
    
    sample_value_df <- data.frame(
      Group_hypo_comparison = names(sample_value),
      sample_value = as.numeric(sample_value),
      first_group_color = first_group_color,
      stringsAsFactors = FALSE
    )
    sample_value_df <- cbind(sample_value_df, percentile_first_group[-1])
    df_long$id_Pop <- 1:dim(df_long)[1]
    df_long <- merge(df_long, sample_value_df, by = "Group_hypo_comparison", all.x = TRUE)
    # Re-order because of legend for Populations
    df_long <- df_long[order(df_long$id_Pop), ]
  } else {
    df_long$Group <- paste(df_long$Group, "()") 
    df_long$Group_pop_values <- group_info$Group_pop_values[df_col]
    df_long$Group_hypo_comparison <- group_info$Group_hypo_comparison[df_col]
    sample_value <- as.vector(sample_value)
    df_long <- suppressWarnings(cbind(df_long, sample_value, 
                                      percentile_first_group,
                                      first_group_color = first_group_color))
  }
  
  # Populations without any finite draw (e.g., all ratios of weights are 
  # infinite, because the weight of the other hypothesis is numerically 0 in 
  # every draw) cannot be shown as a distribution: they are left out of the
  # plot (of that comparison), with a message.
  pop_cmp <- paste(df_long$Group_pop_values, df_long$Group_hypo_comparison, sep = "\r")
  has_finite <- tapply(is.finite(df_long$Value), pop_cmp, any)
  no_finite <- names(has_finite)[!has_finite]
  if (length(no_finite) > 0L) {
    parts <- strsplit(no_finite, "\r", fixed = TRUE)
    txt <- vapply(parts, function(z) paste0(sQuote(z[1], FALSE), " (", z[2], ")"), character(1))
    message("\nrestriktor Message: The following population(s) have no finite draws ",
            "(e.g., all ratios of weights are infinite) and are left out of the plot: ",
            paste(txt, collapse = "; "), ".")
    df_long <- df_long[!pop_cmp %in% no_finite, , drop = FALSE]
    if (nrow(df_long) == 0L) {
      stop("\nrestriktor ERROR: None of the populations has finite draws for this ",
           "output_type, so there is nothing to plot. Try another output_type ",
           "(e.g., output_type = \"gw\").", call. = FALSE)
    }
  }
  
  attr(df_long, "output_type") <- output_type
  
  group <- unique(df_long$Group_hypo_comparison)
  # here we start to create the plot ----------------------------------------
  plot_list <- plot_all_groups(plot_df = df_long,
                               groups = group,
                               title = title,
                               xlabel = xlabel,
                               x_lim = x_lim,
                               opacity = opacity,
                               distr_grid = distr_grid,
                               percentiles = percentiles,
                               log_scale = log_scale)
  
  combined_plots <- list(
    plots = plot_list,
    ncol = ncol_grid,
    nrow = nrow_grid
  )
  
  #combined_plots <- do.call(gridExtra::arrangeGrob, c(plot_list, ncol = ncol_grid, nrow = nrow_grid))

  class(combined_plots) <- c("benchmark_plot", class(combined_plots))
  
  return(combined_plots)
}


# benchmark plots
create_density_plot <- function(plot_df, group_comparison, title, xlabel,
                                x_lim = NULL, opacity = 0.5, distr_grid = FALSE,
                                percentiles = NULL, log_scale = FALSE) {
  
  output_type <- attr(plot_df, "output_type")
  df_subset <- subset(plot_df, Group_hypo_comparison == group_comparison)
  
  if (!is.null(df_subset$Group_hypo_comparison) & output_type != "gw") {
    title <- paste(title, "vs.", sub(".*vs\\. ", "", unique(df_subset$Group_hypo_comparison)))
  }
  
  # Calculate densities for each group
  # density_data <- df_subset %>%
  #   group_by(Group_pop_values) %>%
  #   do(calculate_density(., "Value", unique(.$sample_value))) %>%
  #   ungroup()
  
  group_levels <- unique(df_subset$Group_pop_values)
  density_data <- do.call(rbind, lapply(group_levels, function(group) {
    data <- subset(df_subset, Group_pop_values == group)
    data$Group_pop_values <- factor(group)
    data$sample_value <- unique(data$sample_value)
    data
    # dens <- calculate_density(data, var = "Value", sample_value = data$sample_value[1])
    # dens$Group_pop_values <- factor(group)
    # dens$sample_value <- unique(data$sample_value)
    # dens
  }))
  
  # 
  percentile_values <- as.numeric(df_subset[, paste0(percentiles*100, "%"), drop = FALSE][1, ])
  #percentile_labels <- paste0("[", percentiles * 100, "]th Percentile = ", sprintf("%.3f", percentile_values))
  percentile_labels <- paste0(percentiles * 100, "th Percentile = ", sprintf("%.3f", percentile_values))
  formatted_sample_value <- sprintf("Sample Value = %.3f", unique(df_subset$sample_value)[1])
  
  
  percentile_df <- data.frame(
    percentile_value = percentile_values,
    percentile_label = percentile_labels, 
    color = df_subset$first_group_color[1],
    width = 2
  )
  # add sample value
  percentile_df <- rbind(data.frame(percentile_value = unique(df_subset$sample_value)[1], 
                                    percentile_label = formatted_sample_value, 
                                    color = "red", width = 2),  
                         percentile_df)
  
  # add segment: if gw or ld, then x = 0, else x = 1
  vert_line_width <- 1
  if (output_type == "ld") {
    vert_line_label <- "Equal Fit"
    percentile_df <- rbind(percentile_df, 
                           data.frame(percentile_value = 0, 
                                      percentile_label = vert_line_label, 
                                      color = "darkgrey", width = vert_line_width))
  } else if (output_type %in% c("rgw", "rlw")) {
    if (output_type == "rgw") {
      vert_line_label <- "Equal Support"  
    } else if (output_type == "rlw") {
      vert_line_label <- "Equal Fit"  
    }
    percentile_df <- rbind(percentile_df, 
                           data.frame(percentile_value = 1, 
                                      percentile_label = vert_line_label, 
                                      color = "darkgrey", width = vert_line_width))
  }
  
  percentile_df$Group_pop_values <- unique(df_subset$Group_pop_values)[1]
  # make sure the right order is preserved in the legend
  percentile_df$percentile_label <- factor(percentile_df$percentile_label, levels = percentile_df$percentile_label) 
  
  #sample_value_df <- percentile_df[percentile_df$percentile_label == "sample_value", ]
  
  # Plot maken
  p <- ggplot2::ggplot(density_data, ggplot2::aes(x = Value, fill = Group_pop_values)) +
      ggplot2::stat_density(
        ggplot2::aes(ymin = 0, ymax = ggplot2::after_stat(density)),
        geom = "ribbon",
        position = "identity",
        alpha = opacity, # ggplot2's own ggplot2::stat_density() parameter is named 'alpha' (its transparency aesthetic); fed from our 'opacity' argument
        adjust = 0.5,        # Pas aan als je de gladheid wilt veranderen
        trim = TRUE,
        bw = "nrd0",         # Bandwidth selector
        kernel = "gaussian", # Kernel voor dichtheidschatting
        na.rm = TRUE
      ) +
    #geom_ribbon(aes(ymin = 0, ymax = y), alpha = opacity) +
    ggplot2::geom_segment(data = percentile_df[nrow(percentile_df):1, ], ggplot2::aes(x = percentile_value, xend = percentile_value,
                                           y = 0, yend = Inf, linetype = percentile_label, 
                                           color = percentile_label),
                                            linewidth = 1) +
    ggplot2::ggtitle(title) +
    ggplot2::xlab(xlabel) + 
    ggplot2::ylab("Density") + 
    ggplot2::theme(axis.text = ggplot2::element_text(size = 11),
          axis.title.x = ggplot2::element_text(size = 12, margin = ggplot2::margin(t = 10)),
          axis.title.y = ggplot2::element_text(size = 12, margin = ggplot2::margin(r = 10)),
          plot.title = ggplot2::element_text(size = 12)) +
    ggplot2::scale_fill_brewer(palette = "Set2", name = "Distribution under:") +
    ggplot2::scale_linetype_manual(values = setNames(c("dotted", rep(c("dotted", "dotdash", 
                                                              "dashed", "twodash", "longdash"), 
                                                            length.out = length(percentiles)),
                                              "solid"), 
                                            percentile_df$percentile_label), 
                          name = "") +
    ggplot2::scale_color_manual(values = setNames(percentile_df$color, percentile_df$percentile_label),
                       name = "") +
    ggplot2::theme(legend.key = ggplot2::element_rect(fill = "white")) +
    ggplot2::labs(fill = "Distribution under:", linetype = "Legend", color = "Legend") +
    ggplot2::guides(fill = ggplot2::guide_legend(order = 1),
           linetype = ggplot2::guide_legend(order = 2),
           color = ggplot2::guide_legend(order = 2),
           size = "none") +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = "gray97", color = NA), 
      plot.background = ggplot2::element_rect(fill = "white", color = NA),   
      panel.grid.major = ggplot2::element_line(color = "gray90"),            
      panel.grid.minor = ggplot2::element_line(color = "gray90")             
    ) 
  # + geom_segment(data = sample_value_df,
  #                    aes(x = percentile_value, xend = percentile_value,
  #                        y = 0, yend = Inf, linetype = percentile_label, 
  #                        color = percentile_label),
  #                    size = 1)
  
  if (log_scale) {
    p <- p + ggplot2::scale_x_log10() + 
      ggplot2::labs(caption = "Note: The x-axis is on a log10 scale. The data values themselves are not transformed.")

  }
  
  if (distr_grid) {
    p <- p + ggplot2::facet_grid(. ~ Group_pop_values, scales = "free_x")
  }
  
  if (!is.null(x_lim) && length(x_lim) == 2) {
    if (log_scale & !x_lim[1] > 0) {
      x_lim[1] <- .001
      warning(paste("\nrestriktor WARNING: log_scale is set to TRUE, then the lower bound of x_lim must be greater than 0.", 
              "The lower bound of x_lim is adjusted to 0.001.", 
              "You can manually specify a value greater than 0 if needed."))
    }
    p <- p + ggplot2::coord_cartesian(xlim = x_lim)
  }
  
  return(p)
}


# 
plot_all_groups <- function(plot_df, groups, title, xlabel, x_lim = NULL,
                            opacity = 0.5, distr_grid = FALSE,
                            percentiles = NULL, log_scale = FALSE) {

  plot_list <- list()
  for (group in groups) {
    plot <- create_density_plot(plot_df, group, title, xlabel, x_lim, opacity,
                                distr_grid, percentiles, log_scale)
    plot_list[[group]] <- plot
  }
  return(plot_list)
}

# avoid printing the plot 
print.benchmark_plot <- function(x, ...) {
  plot_list <- x$plots
  ncol <- x$ncol
  nrow <- x$nrow
  
  check_suggested("ggplot2", "drawing benchmark plots")

  # Arrange the plots in a nrow x ncol grid and draw them (this replaces
  # gridExtra::grid.arrange(), which did the same: each plot in its own cell).
  # As in grid.arrange(), a missing nrow and/or ncol is derived from the
  # number of plots.
  n <- length(plot_list)
  if (n == 0L) {
    return(invisible(x))
  }
  if (is.null(nrow) && is.null(ncol)) {
    nm <- grDevices::n2mfrow(n)
    nrow <- nm[1]
    ncol <- nm[2]
  } else if (is.null(nrow)) {
    nrow <- ceiling(n / ncol)
  } else if (is.null(ncol)) {
    ncol <- ceiling(n / nrow)
  }
  if (nrow * ncol < n) {
    stop("restriktor ERROR: nrow_grid * ncol_grid (", nrow * ncol, ") is smaller ",
         "than the number of plots (", n, ").", call. = FALSE)
  }

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow, ncol)))
  for (i in seq_len(n)) {
    print(plot_list[[i]],
          vp = grid::viewport(layout.pos.row = (i - 1L) %/% ncol + 1L,
                              layout.pos.col = (i - 1L) %% ncol + 1L))
  }
  grid::popViewport()

  invisible(x)
}


