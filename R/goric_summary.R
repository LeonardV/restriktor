summary.con_goric <- function(object, brief = TRUE, 
                              digits = max(3, getOption("digits") - 4), ...) {
  
  x <- object
  # name of the goric object (for the 'Additional information' section)
  obj_name <- goric_object_name(substitute(object), object, parent.frame())
  type <- x$type
  comparison <- x$comparison
  dig <- paste0("%6.", digits, "f")
  
  ratio.gw <- x$ratio.gw
  rownames(ratio.gw) <- rownames(x$ratio.gw)
  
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

  # Confidence intervals (if computed by goric(); see goric_CI())
  has_CI <- !is.null(x$IC.CI) && !is.null(x$weights.CI) && !is.null(x$ratio.gw.lower)
  if (has_CI) {
    CI_pct <- paste0(format(100 * x$CI$level), "%")
    fmt_ci <- function(v) vapply(v, function(val) if (is.na(val)) "" else sprintf(dig, val), character(1))
    # CI columns right after the IC values (column 4) and the IC weights (column 7)
    df <- data.frame(df[, 1:4, drop = FALSE],
                     IC.lower = fmt_ci(x$IC.CI[, "lower"]), IC.upper = fmt_ci(x$IC.CI[, "upper"]),
                     df[, 5:7, drop = FALSE],
                     gw.lower = fmt_ci(x$weights.CI[, "lower"]),
                     gw.upper = fmt_ci(x$weights.CI[, "upper"]),
                     df[, -(1:7), drop = FALSE], check.names = FALSE, row.names = NULL)
    names(df)[5:6] <- c("g.lower", "g.upper")
  }
  # Prior IC weights (priorICweights; shown when they are unequal, i.e., when 
  # specified by the user): an extra column right before the IC weights.
  prior_w <- x$priorICweights
  show_prior <- !is.null(prior_w) && length(prior_w) == nrow(df) &&
    length(unique(round(prior_w, 12))) > 1
  if (show_prior) {
    icw_col <- which(names(df) == paste0(type, ".weights"))[1]
    if (!is.na(icw_col)) {
      pr_df <- data.frame(sprintf(dig, prior_w), stringsAsFactors = FALSE)
      names(pr_df) <- paste0("prior.", type, ".weights")   # e.g., prior.goric.weights
      df <- data.frame(df[, 1:(icw_col - 1), drop = FALSE], pr_df,
                       df[, icw_col:ncol(df), drop = FALSE], check.names = FALSE, row.names = NULL)
    }
  }
  
  Amat <- x$constraints
  meq  <- x$neq
  bvec <- x$rhs
  iact <- lapply(x$objectList, FUN = function(x) { x$iact } )
  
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
  
  # wt_bar <- sapply(x$objectList, function(x) attr(x$wt.bar, "method") == "boot")
  # # we need a check if the hypothesis is equalities only
  # ceq_only <- sapply(x$objectList, function(x) nrow(x$constraints) == x$neq)
  # wt_bar <- as.logical(wt_bar * !ceq_only)
  # 
  # if (sum(wt_bar) > 0) {
  #   wt_method_boot <- x$objectList[wt_bar]
  #   wt_bootstrap_draws  <- sapply(wt_method_boot, function(x) attr(x$wt.bar, "total_bootstrap_draws"))
  #   wt_bootstrap_errors <- lapply(wt_method_boot, function(x) attr(x$wt.bar, "error.idx"))
  #   max_nchar <- max(nchar(names(wt_method_boot)))
  #   
  #   len <- length(wt_method_boot)
  #   if (len > 0) { 
  #     cat("\n")
  #     cat("Bootstrap-based penalty term calculation:\n")
  #     cat("  Number of bootstrap draws", wt_bootstrap_draws[1], "\n")
  #     for (i in 1:len) {
  #       cat(paste0("  Number of successful bootstrap draws for ", sprintf(paste0("%", max_nchar, "s"), names(wt_method_boot)[i]), ": ", (wt_bootstrap_draws[1] - length(wt_bootstrap_errors[[i]])), "\n"))
  #     }
  #   }
  # }
  
  wt_bar_attributes <- lapply(x$objectList, function(obj) {
    list(
      method = attr(obj$wt.bar, "method"),
      converged = attr(obj$wt.bar, "converged"),
      total_draws = attr(obj$wt.bar, "total_bootstrap_draws"),
      errors = attr(obj$wt.bar, "error.idx")
    )
  })
  
  # Compute indicators
  wt_bar <- vapply(wt_bar_attributes, function(attr) attr$method == "boot", logical(1))
  # Equalities only, as used for the penalty (PT_Amat and PT_meq, in which 
  # range restrictions are treated as equalities); the same as in 
  # print.con_goric().
  ceq_only <- vapply(x$objectList, function(obj) {
    if (is.null(obj$PT_Amat) || is.null(obj$PT_meq)) {
      nrow(obj$constraints) == obj$neq
    } else {
      nrow(obj$PT_Amat) == obj$PT_meq
    }
  }, logical(1))
  wt_bar <- wt_bar & !ceq_only
  
  if (any(wt_bar)) {
    wt_bar_attributes <- wt_bar_attributes[wt_bar]
    wt_method_boot <- x$objectList[wt_bar]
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
      #cat("\n")
      successful_draws <- total_bootstrap_draws - sapply(wt_bootstrap_errors, length)
      has_errors <- vapply(wt_bootstrap_errors, function(errors) length(errors) > 0, logical(1))
      not_all_converged <- !all(converged)
      not_all_draws_successful <- !all(successful_draws == total_bootstrap_draws)
      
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
      }
    }
  }
  
  cat("Results:\n")  
  print(format(df, digits = digits, scientific = FALSE), 
        print.gap = 2, quote = FALSE, right = TRUE)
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
  cat("---\n")
  
  if (comparison == "complement") {
    # The order-restricted hypothesis (so, not Heq) versus its complement. 
    models <- as.character(x$result$model)
    i_c <- which(models == "complement")
    i_h <- which(!models %in% c("Heq", "complement"))[1]
    if (length(i_c) != 1L || is.na(i_h)) { i_h <- 1L; i_c <- 2L }
    with_Heq <- isTRUE(x$Heq) && "Heq" %in% models
    ci_c <- ""
    if (has_CI) {
      lo <- x$ratio.gw.lower[i_h, i_c]; up <- x$ratio.gw.upper[i_h, i_c]
      if (!is.na(lo) && !is.na(up)) {
        ci_c <- paste0(" (", CI_pct, "CI: [", format_value(lo), ", ", format_value(up), "])")
      }
    }
    if (with_Heq && models[which.max(result_ic_weights(x$result))] == "Heq") {
      cat("The equality-restricted hypothesis (Heq) is the best in the set, as it has the highest ",
          toupper(type), " weight.\n", sep = "")
    }
    # With Heq in the set, 'its complement' would be ambiguous; therefore,
    # the complement is then referred to as 'the complement of <hypothesis>'.
    compl_txt <- if (with_Heq) paste("the complement of", sQuote(models[i_h])) else "its complement"
    ratio_hc <- sprintf("%.2f", as.numeric(x$ratio.gw[i_h, i_c]))
    if (identical(ratio_hc, "1.00")) {
      cat("The order-restricted hypothesis", sQuote(models[i_h]), "and", compl_txt,
          paste0("have (rounded to 2 decimals) equal support", ci_c, ".\n\n"))
    } else {
      cat("The order-restricted hypothesis", sQuote(models[i_h]), "has", 
          times_more_support(ratio_hc), 
          paste0("than ", compl_txt, ci_c, ".\n\n"))
    }
  } 
  
  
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
    if (has_CI) {
      for (bound in c("lower", "upper")) {
        cat(sprintf("\n%s bounds of the %s confidence intervals for the ratio %s-weights:\n",
                    ifelse(bound == "lower", "Lower", "Upper"), CI_pct, toupper(type)))
        bm <- if (bound == "lower") x$ratio.gw.lower else x$ratio.gw.upper
        bm_f <- apply(bm, c(1, 2), function(v) if (is.na(v)) "" else format_value(v))
        dimnames(bm_f) <- dimnames(x$ratio.gw)
        print(bm_f, print.gap = 2, quote = FALSE, right = TRUE)
      }
    }
    cat("---\n")
  }
  
  if (!is.null(x$ratio.lw)) {
    cat("\nRatio loglik-weights:\n")
    ratio.lw <- fmt_ratio_matrix(x$ratio.lw, dig)
    
    if (max(ratio.lw, na.rm = TRUE) >= 1e4) {
      print(format(ratio.lw, digits = digits, scientific = TRUE, trim = TRUE), 
            print.gap = 2, quote = FALSE, right = TRUE)
    } else {
      print(format(ratio.lw, digits = digits, scientific = FALSE, trim = TRUE), 
            print.gap = 2, quote = FALSE, right = TRUE)
    }
    cat("---\n")
  }
  
  if (!is.null(x$ratio.pw)) {
    cat("\nRatio penalty-weights:\n")
    ratio.pw <- fmt_ratio_matrix(x$ratio.pw, dig)
    
    if (max(ratio.pw, na.rm = TRUE) >= 1e4) {
      print(format(ratio.pw, digits = digits, scientific = TRUE, trim = TRUE), 
            print.gap = 2, quote = FALSE, right = TRUE)
    } else {
      print(format(ratio.pw, digits = digits, scientific = FALSE, trim = TRUE), 
            print.gap = 2, quote = FALSE, right = TRUE)
    }
    cat("---\n")
  }
  
  if (!brief) {
    cat("\n\nOrder-restricted coefficients:\n")
    # (matrix(): apply() would drop the dimensions for a single hypothesis)
    b_restr <- as.matrix(x$ormle$b.restr)
    coefs <- matrix(trimws(sprintf(dig, b_restr)), nrow = nrow(b_restr), ncol = ncol(b_restr),
                    dimnames = dimnames(b_restr))
    coefs[coefs == "NA"] <- ""
    # print(format(coefs, digits = digits, scientific = TRUE, trim = TRUE), 
    #       print.gap = 2, quote = FALSE, right = TRUE) 
    # 
    print(coefs, scientific = TRUE, right = TRUE, quote = FALSE, print.gap = 2)
    cat("---\n")
    
    vnames <- names(x$ormle$b.restr)
    vnames_len <- length(x$objectList)
    first_na <- apply(x$ormle$b.restr[1:vnames_len, , drop = FALSE], 1, function(x) { which(is.na(x))[1] }) -1 
    first_na[is.na(first_na)] <- 0
    
    selected_names <- list()
    for (i in seq_len(length(first_na))) {
      if (first_na[i] == 0) {
        selected_names[[i]] <- vnames
      } else {
        selected_names[[i]] <- vnames[1:first_na[i]]
      }
    }
    
    fn <- function(Amat, bvec, meq, iact, vnames) {
      # The columns of the restriction matrix belong to the parameters; the
      # defined parameters (':=') are appended after these in b.restr and
      # have no column of their own. So, use the first ncol(Amat) names (and 
      # keep the column names of the matrix itself when it has them).
      if (!is.matrix(Amat)) Amat <- rbind(Amat)
      if (is.null(colnames(Amat))) {
        colnames(Amat) <- if (length(vnames) >= ncol(Amat)) {
          vnames[seq_len(ncol(Amat))]
        } else {
          paste0("V", seq_len(ncol(Amat)))
        }
      }
      out.rest <- cbind(round(Amat, 4), c(rep("   ==", meq), rep("   >=", nrow(Amat) - 
                                                                   meq)), bvec, " ")
      rownames(out.rest) <- paste(seq_len(nrow(out.rest)), ":", sep = "")
      colnames(out.rest)[(ncol(Amat) + 1):ncol(out.rest)] <- c("op", "rhs", "active")
      idx <- ncol(out.rest)
      out.rest[, idx] <- "no"
      out.rest[iact, idx] <- "yes"
      if (nrow(Amat) == meq) {
        out.rest[seq_len(nrow(Amat)), idx] <- "yes"
      }  
      out.rest <- as.data.frame(out.rest)
      
      out.rest
    }
    
    conMat <- list()
    for (i in 1:vnames_len) {
      conMat[[i]] <- fn(Amat = Amat[[i]], bvec = bvec[[i]], meq = meq[[i]], 
                        iact = iact[[i]], vnames = selected_names[[i]])  
    }
    names(conMat) <- x$objectNames
    
    if (comparison == "complement") {
      # the complement belongs to the order-restricted hypothesis (not to Heq)
      conMat$complement <- paste("not", setdiff(x$objectNames, if (isTRUE(x$Heq)) "Heq")) 
    }
    
    cat("\nRestriction matrices:\n")
    print(conMat, quote = FALSE, scientific = FALSE)
    
    #invisible(x)
  } else {
    if (!is.null(object$hypotheses_usr)) {
      cat("\norder-restricted hypotheses:\n\n")
      hypotheses_usr <- object$hypotheses_usr
      for (i in seq_len(length(x$objectList))) {
        text <- gsub("(\\n\\s+)+", "\n", hypotheses_usr[[i]])
        cat(paste0(objectnames[i],":\n", trimws(gsub("\\h+", " ", text, perl = TRUE))), "\n\n")
      }
    }
  }
  #cat("\n")
  #message(x$messages$mix_weights)
  
  # Additional information (see goric_print.R): where the results of the 
  # post-hoc analysis (if performed; see goric()'s argument posthoc) can be 
  # found, and the warnings and messages given when running goric()
  print_goric_info(c(posthoc_info(object, obj_name), run_output_info(object, obj_name)))
  
  # The goric object is returned (invisibly), such that the result of 
  # summary() can be stored and used further.
  invisible(object)
}


# The ratios of weights rounded as they are shown (a numeric matrix). The
# dimensions and names are kept, also when there is only one hypothesis in
# the set (apply() would then return a vector without dimensions).
fmt_ratio_matrix <- function(m, fmt) {
  m <- unclass(as.matrix(m))
  matrix(as.numeric(sprintf(fmt, m)), nrow = nrow(m), ncol = ncol(m), dimnames = dimnames(m))
}
