plot.evSyn <- function(x, output_type = "gorica_weights", 
                       xlab = NULL, 
                       xlab_unordered = NULL, 
                       angle_x = 30, # Sometimes the labels do not fit, then adjusting the angle can help.
                       ...) {
  if (!is.character(output_type) || length(output_type) != 1L || is.na(output_type) ||
      !output_type %in% c("gorica_weights", "ll_weights")) {
    stop("restriktor ERROR: output_type must be \"gorica_weights\" or \"ll_weights\" (a single character string).", 
         call. = FALSE)
  }
  
  
  # Log-likelihood weights are only available when the input contains the 
  # log-likelihood values (estimates and covariance matrices, log-likelihood 
  # and penalty values, or goric objects).
  if (output_type == "ll_weights" && 
      (is.null(x$LL_weights_m) || is.null(x$Cumulative_LL_weights))) {
    stop("restriktor ERROR: output_type = 'll_weights' is not available for this evSyn object: ",
         "log-likelihood weights can only be computed when the input consists of estimates ",
         "(and covariance matrices), log-likelihood and penalty values, or goric objects; ",
         "not when it consists of IC values, IC weights, or ratios of IC weights. ",
         "Use output_type = 'gorica_weights' instead.", call. = FALSE)
  }
  
  # Adjust code when output changes to (method) type specific output names
  # also adjust the Title and y-axis label accordingly
  
  type <- x$type
  
  ylabel_IC <- switch(
    type,
    goric   = "GORIC weights",
    goricc  = "GORICC weights",
    gorica  = "GORICA weights",
    goricac = "GORICAC weights"
  )
  
  
  if (inherits(x, "evSyn_est")) {
    data_list <- switch(output_type,
                        "gorica_weights" = list(weight_m = x$GORICA_weight_m, 
                                                cumulative_weights = x$Cumulative_GORICA_weights,
                                                y_label = ylabel_IC),
                        "ll_weights" = list(weight_m = x$LL_weights_m, 
                                            cumulative_weights = x$Cumulative_LL_weights,
                                            y_label = "Log-Likelihood weights")
    )
  } else if (inherits(x, "evSyn_LL")) {
    data_list <- switch(output_type,
                        "gorica_weights" = list(weight_m = x$GORICA_weight_m, 
                                                cumulative_weights = x$Cumulative_GORICA_weights,
                                                y_label = ylabel_IC),
                        "ll_weights" = list(weight_m = x$LL_weights_m, 
                                            cumulative_weights = x$Cumulative_LL_weights,
                                            y_label = "Log-Likelihood weights")
    )
  } else if (inherits(x, "evSyn_ICvalues")) {
    data_list <- switch(output_type,
                        "gorica_weights" = list(weight_m = x$GORICA_weight_m, 
                                                cumulative_weights = x$Cumulative_GORICA_weights,
                                                y_label = ylabel_IC)
    )
  } else if (inherits(x, c("evSyn_ICweights", "evSyn_ICratios", "evSyn_escalc"))) {
    data_list <- switch(output_type,
                        "gorica_weights" = list(weight_m = x$GORICA_weight_m, 
                                                cumulative_weights = x$Cumulative_GORICA_weights,
                                                y_label = ylabel_IC))
  } 
  
  # Base data and labels for the plot on selected data_list
  weight_m <- data_list$weight_m
  cumulative_weights <- data_list$cumulative_weights
  y_label <- data_list$y_label
  
  # 'studies' or, when type_ev = "average" (multiple analyses of one study), 'analyses'
  unit_low    <- .evSyn_unit_label(x$type_ev, capital = FALSE)
  units_low   <- .evSyn_unit_label(x$type_ev, plural = TRUE, capital = FALSE)
  units_cap   <- .evSyn_unit_label(x$type_ev, plural = TRUE)
  
  # Determine names of hypotheses and studies
  namesH <- colnames(weight_m)
  NrHypos_incl <- ncol(weight_m[,,drop = FALSE])
  S <- nrow(weight_m[,,drop = FALSE])
  if (!is.null(xlab)) {
    if (length(xlab) != S) {
      stop("restriktor ERROR: Length of xlab (", length(xlab), ") must match the number of ", units_low, " (", S, ").", call. = FALSE)
    }
    if (!is.null(xlab_unordered)) {
      message("restriktor Message: Both xlab and xlab_unordered are given, the plot will use xlab.",
              "Notably, it is assumed that xlab gives the names of the re-ordered ", units_low, ".")
    }
    if (!all(x$order_studies == 1:S)){
      # Then, re-ordering happened and xlab should be the names of studies on current x-axis, so the ordered studies.
      message("restriktor Message: It is assumed that xlab gives the names of the re-ordered ", units_low, ". ",
              "If re-ordering took place and you want to enter the names of the unordered ", units_low, ", then use the xlab_unordered argument.",
              "The order of the ", units_low, " can be found via $order_studies.")
    }
    
    Name_studies <- factor(xlab, levels = unique(xlab)) 
    #angle_x = 30
    vjust_x = 1 # 0: bottom-aligned to 1: is top-aligned
    hjust_x = 1 # right-aligned
  } else {
    #Name_studies <- as.factor(1:S)
    # Name_studies <- factor(x$order_studies, levels = x$order_studies)
    # angle_x = 0
    # vjust_x = 0.5 # centered vertically
    # hjust_x = 0.5 # centered horizontally
    Name_studies <- factor(x$study_names, levels = unique(x$study_names))
    #angle_x = 30
    vjust_x = 1 # 0: bottom-aligned to 1: is top-aligned
    hjust_x = 1 # right-aligned
  }
  if (!is.null(xlab_unordered) && is.null(xlab)) {
    if (length(xlab_unordered) != S) {
      stop("restriktor ERROR: Length of xlab_unordered (", length(xlab_unordered), ") must match the number of ", units_low, " (", S, ").", call. = FALSE)
    }
    Name_studies <- factor(xlab_unordered[x$order_studies], levels = unique(xlab_unordered[x$order_studies])) 
    #angle_x = 30
    vjust_x = 1 # 0: bottom-aligned to 1: is top-aligned
    hjust_x = 1 # right-aligned
  } 


  # The labels on the x-axis must be unique (they are the levels of a factor)
  if (anyDuplicated(as.character(Name_studies)) > 0L) {
    lab_src <- if (!is.null(xlab)) "xlab" else if (!is.null(xlab_unordered)) "xlab_unordered" else 
      "the study names in the evSyn object ($study_names)"
    stop("restriktor ERROR: The labels of the ", units_low, " on the x-axis must be unique, but ", 
         lab_src, " contains duplicates (", 
         paste(sQuote(unique(as.character(Name_studies)[duplicated(as.character(Name_studies))]), FALSE), 
               collapse = ", "), "). ",
         if (is.null(xlab) && is.null(xlab_unordered)) "Use the argument xlab to specify unique labels." else "",
         call. = FALSE)
  }

  # Create data frames for individual and cumulative weights
  if (all(is.na(weight_m))) {
    per_study_df <- NULL
    times <- 1
  } else {
    per_study_df <- data.frame(study = rep(Name_studies, NrHypos_incl),
                               weight = c(weight_m))
    per_study_df$weight_type <- paste("per", unit_low)
    times <- 2
  }
  
  cumulative_df <- data.frame(study = rep(Name_studies, NrHypos_incl),
                              weight = c(cumulative_weights[1:S, ]))
  cumulative_df$weight_type <- "cumulative"
  
  # Combine the data frames
  plot_data <- rbind(per_study_df, cumulative_df)
  plot_data$variable <- rep(rep(namesH, each = S), times = times)

  check_suggested("ggplot2", "plot() for evSyn objects")

  # Plot
  evSynPlot <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data[['study']],
                        y = .data[['weight']])) +
    ggplot2::geom_point(size = 3, ggplot2::aes(color = factor(.data[['variable']], levels = namesH), shape = .data[['weight_type']])) + 
    ggplot2::theme(legend.position = "bottom", 
          legend.box = "vertical",
          legend.margin=ggplot2::margin(ggplot2::unit(0, "cm"))) +
    ggplot2::geom_line(data = plot_data[plot_data[['weight_type']] == "cumulative", ],
              ggplot2::aes(group = .data[['variable']], color = .data[['variable']]), linewidth = 1) +
    ggplot2::theme(
      plot.margin = ggplot2::unit(c(1,1,1,1), "cm"),
      legend.text = ggplot2::element_text(size = 12),
      axis.text.x  = ggplot2::element_text(size = 12, 
                                  angle = angle_x, vjust = vjust_x, hjust = hjust_x), 
      axis.text.y = ggplot2::element_text(size = 12),
      axis.title.x = ggplot2::element_text(size = 14, vjust = -3), 
      axis.title.y = ggplot2::element_text(size = 14, vjust = 5),
      panel.background = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(colour = "black"),
      plot.title = ggplot2::element_text(hjust = 0.5, size = 14),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 12)
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 1), n.breaks = 10) +
    ggplot2::scale_x_discrete(expand = c(0, 0.05)) +
    ggplot2::labs(x = paste0(units_cap, "\n"), y = y_label,
         title = paste("Cumulative", y_label, "and", y_label, "per", unit_low),
         subtitle = paste(x$type_ev, "Evidence Synthesis results"),
         shape = "", color = "") + 
    ggplot2::guides(color = ggplot2::guide_legend(order = 2),
           shape = ggplot2::guide_legend(order = 1)) 
  
  evSynPlot_col <- evSynPlot +
    # Set colors:
    # ColorBrewer's most colorblind-friendly qualitative palette is "Set2". 
    #"Dark2" is also good for print.
    # Reverse colors such that unc or compl always has the same color
    # (the "Dark2" palette has 8 colors; with more hypotheses, the default 
    # color scale of ggplot2 is used)
    { 
      if (NrHypos_incl <= 8) {
        ggplot2::scale_color_brewer(type = 'qual', direction = -1, palette = 'Dark2') 
      } else {
        ggplot2::scale_color_hue(direction = -1)
      }
    }
    

  if (NrHypos_incl == 2) {
    # Add line at 0.5, which denotes Equal support
    #
    # Extract colors used
    cols <- unique(ggplot2::ggplot_build(evSynPlot_col)$data[[1]]$colour)
    #
    # Add 0.5 line in gray to plot and add also (in gray) to legend
    evSynPlot_col <- evSynPlot +
      ggplot2::geom_hline(ggplot2::aes(yintercept = .5, color = "Both 0.5 denotes equal support"),
                               linetype = "dashed", linewidth = 0.5) + 
                    ggplot2::scale_colour_manual(values = c(cols, "gray"))
  } 
  
  evSynPlot_col
    
}
