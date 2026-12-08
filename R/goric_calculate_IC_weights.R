# Calculating IC weights based on IC values (AIC, ORIC, GORIC(A), BIC, SIC, ...)
# This function transforms IC values into IC weights: IC values denote the ordering 
# of hypotheses/models, while IC weights quantify the relative strength of 
# hypotheses/models.
calc_ICweights <- calculate_IC_weights <- function(IC, hypo_names = NULL) {
  
  # Check if IC is a (numeric) vector or a matrix with one column
  if (is.list(IC) || (!is.vector(IC) && !(is.matrix(IC) && ncol(IC) == 1))) {
    stop("\nrestriktor ERROR: The argument IC should either be a vector or a matrix with one column.",
         call. = FALSE)
  }
  if (!is.numeric(IC)) {
    stop("\nrestriktor ERROR: The argument IC should be numeric (IC values).", 
         call. = FALSE)
  }
  # names of the IC values (if any), used as the default hypothesis names
  IC_names <- if (is.matrix(IC)) rownames(IC) else names(IC)
  # a matrix with one column is used as a vector
  IC <- as.vector(IC)
  
  NrHypos <- length(IC)
  if (NrHypos == 0L) {
    stop("\nrestriktor ERROR: The argument IC should contain at least one IC value.",
         call. = FALSE)
  }
  if (anyNA(IC)) {
    stop("\nrestriktor ERROR: The argument IC contains missing values (NA or NaN).",
         call. = FALSE)
  }
  if (all(IC == Inf)) {
    stop("\nrestriktor ERROR: All IC values are infinite (Inf), so IC weights ",
         "cannot be calculated.", call. = FALSE)
  }
  
  # Set default hypothesis names if not provided: the names of the IC values 
  # (if any), otherwise H1, H2, ...
  if (is.null(hypo_names)) {
    if (!is.null(IC_names) && !anyNA(IC_names) && all(IC_names != "")) {
      hypo_names <- IC_names
    } else {
      hypo_names <- paste0("H", seq_len(NrHypos))
    }
  }
  
  # Check if hypo_names has the correct number of elements and is all characters
  if (length(hypo_names) != NrHypos || any(!is.character(hypo_names))) {
    stop(paste("\nrestriktor ERROR: The argument 'hypo_names' should consist of NrHypos =", 
               NrHypos, " elements (all characters)."), call. = FALSE)
  }
  
  # Set names for IC vector
  names(IC) <- hypo_names
  
  # Calculate IC weights: exp(-0.5 * IC) / sum(exp(-0.5 * IC)), computed on 
  # the log scale (see ic_weights_log() in goric_utilities.R; as in goric()), 
  # such that large differences in IC values do not give NaN, and an IC 
  # value of -Inf gives a weight of 1.
  weight_m <- ic_weights_log(unname(IC))
  names(weight_m) <- hypo_names

  # Calculate ratio of IC weights (a hypothesis versus itself: 1)
  ratio_IC_weights <- weight_m %*% t(1/weight_m)
  diag(ratio_IC_weights) <- 1
  rownames(ratio_IC_weights) <- hypo_names
  colnames(ratio_IC_weights) <- paste0("vs_", hypo_names)
    
  out <- list(IC = IC, IC_weights = weight_m, ratio_IC_weights = ratio_IC_weights)
  class(out) <- c("goric_ICw", "list")
  
  return(out)
}


print.goric_ICw <- function(x, digits = max(3, getOption("digits") - 4), 
                            use_scientific = TRUE, ...) {
  df <- as.data.frame(x)
 
  # Format each column separately, with 'digits' decimals. If use_scientific 
  # = TRUE, a column is printed in scientific notation (with 'digits' 
  # decimals) only when it contains a non-zero value that would otherwise be
  # printed as zero (i.e., smaller than 0.5 x 10^-digits in absolute value) 
  # or a value of 1e5 or larger. (Formatting the data frame as a whole, as 
  # done before, gave more digits than requested for some columns.)
  formatted_df <- as.data.frame(lapply(df, function(v) {
    if (!is.numeric(v)) return(v)
    nz <- v[!is.na(v) & v != 0]
    use_sci <- isTRUE(use_scientific) && length(nz) > 0 &&
      (any(abs(nz) < 0.5 * 10^(-digits)) || any(abs(nz) >= 1e5))
    out <- formatC(v, format = if (use_sci) "e" else "f", digits = digits)
    out[is.na(v)] <- ""
    out
  }), row.names = rownames(df), check.names = FALSE, stringsAsFactors = FALSE)
  print(formatted_df, print.gap = 2, quote = FALSE, right = TRUE)
  invisible(x)
}
