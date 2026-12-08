extract_est_vcov_outcomes <- function(data, outcome_col = NULL, 
                                      yi_col = "yi", 
                                      vi_cols = "vi", 
                                      type = NULL,
                                      #type = c("gorica", "goricac"),
                                      study_sample_nobs = "ni",
                                      cluster_col = c("trial", "study", "author", "authors", "Trial", "Study", "Author", "Authors")) {
  
  if (!is.data.frame(data)) {
    stop("\nrestriktor ERROR: The data should be a data frame (e.g., output from escalc() of the ",
         "metafor package).", call. = FALSE)
  }
  one_string <- function(x) is.character(x) && length(x) == 1L && !is.na(x)
  if (!is.character(cluster_col) || length(cluster_col) == 0L || anyNA(cluster_col)) {
    stop("\nrestriktor ERROR: The argument 'cluster_col' should be a character string with the ",
         "name of the column that identifies the studies (or a vector with possible names).", 
         call. = FALSE)
  }
  if (!one_string(yi_col)) {
    stop("\nrestriktor ERROR: The argument 'yi_col' should be a single character string with the ",
         "name of the column that contains the estimates.", call. = FALSE)
  }
  if (!is.character(vi_cols) || length(vi_cols) == 0L || anyNA(vi_cols)) {
    stop("\nrestriktor ERROR: The argument 'vi_cols' should be a character vector with the name(s) ",
         "of the column(s) that contain the (co)variances.", call. = FALSE)
  }
  if (!is.null(outcome_col) && (!one_string(outcome_col) || !outcome_col %in% names(data))) {
    stop("\nrestriktor ERROR: The argument 'outcome_col' should be the name of a column in the data",
         if (one_string(outcome_col)) paste0("; the column ", sQuote(outcome_col, FALSE), " is not found.") else ".", 
         call. = FALSE)
  }
  if (!is.null(type) && !one_string(type)) {
    stop("\nrestriktor ERROR: The argument 'type' should be a single character string ",
         "(i.e., \"gorica\" or \"goricac\").", call. = FALSE)
  }
  
  cluster_col_sum <- sum(cluster_col %in% names(data))
  cluster_col_length <- length(cluster_col)
  if (cluster_col_sum == 0 && cluster_col_length > 1) {
    # The data set does not contain a variable with one of the possible cluster column names
    stop("\nrestriktor ERROR: The data does not contain a variable with one of the following names: ", 
         paste(sQuote(cluster_col, FALSE), collapse = ", "), 
         ". Make sure to either match that or to specify the name using the cluster_col argument.", 
         call. = FALSE)
  } else if (cluster_col_sum == 0 && cluster_col_length == 1) {
    # One specified column, which is not available in the data set
    stop("\nrestriktor ERROR: The specified cluster_col ", sQuote(cluster_col, FALSE), 
         " is not found in the data.", call. = FALSE)
  } else {
    # Thus, the data contains at least on of the cluster_col names;
    # either one of the pre-specified ones or one(s) user-specified
    cluster_col <- cluster_col[cluster_col %in% names(data)][1]
    if (cluster_col_sum > 1) {
      # If there are more matches, then use the first one
      message(paste("\nrestriktor Message: The data contains multiple variables with a 'cluster_col' name, the following one is used:", sQuote(cluster_col)))
    }
  }
  
  if (!yi_col %in% names(data)) {
    stop("\nrestriktor ERROR: The yi_col column called ", sQuote(yi_col, FALSE), 
         " is not found in the data.", call. = FALSE)
  }
  # The studies are identified by the values in 'cluster_col'; a missing 
  # value cannot be linked to a study.
  if (anyNA(data[[cluster_col]])) {
    stop("\nrestriktor ERROR: The column ", sQuote(cluster_col, FALSE), " (which identifies the ",
         "studies; see the argument cluster_col) contains missing values (row ", 
         paste(which(is.na(data[[cluster_col]])), collapse = ", "), 
         "). Please remove these rows or fill in the study they belong to.", call. = FALSE)
  }
  
  if (!is.null(type) && type %in% c("goric", "goricc", "gorica", "goricac")) {
    type_missing <- FALSE
  } else {
    type <- "gorica"
    type_missing <- TRUE
  }
  #
  if (type %in% c("goricc", "goricac") && !one_string(study_sample_nobs)) {
    stop("\nrestriktor ERROR: For input from escalc (a data frame), the argument 'study_sample_nobs' ",
         "should be a single character string with the name of the column that contains the ",
         "sample sizes (by default, \"ni\").", call. = FALSE)
  }
  if (type %in% c("goricc", "goricac") && !(study_sample_nobs %in% names(data))) {
    stop("\nrestriktor ERROR: The study_sample_nobs column called ", sQuote(study_sample_nobs, FALSE), 
         " is not found in the data. \n",
         "This is required to compute the GORICAC.", call. = FALSE)
  }
  # Note that later on 'goricc' will be changed to 'goricac'.
  
  # The (co)variance columns: the user-specified ones (by default, 'vi') or, 
  # as used below when these are not available, the escalc-type names v1i, 
  # v2i, ... (e.g., for multiple outcomes per study).
  if (all(!vi_cols %in% names(data)) && !("v1i" %in% names(data))) {
    stop("\nrestriktor ERROR: The vi_cols column(s) called ", 
         paste(sQuote(vi_cols, FALSE), collapse = ", "), 
         " are not found in the data (and neither are the columns 'v1i', 'v2i', ... that are ",
         "used for multiple outcomes per study).", call. = FALSE)
  }
  
  if (is.null(outcome_col) && "outcome" %in% names(data)) {
    # If no names specified, but there is a column with names, use that
    outcome_col <- "outcome" #unique(data$outcome)
  }
  
  yi_list <- list()
  if (type %in% c("goricc", "goricac")) {
    ni_list <- list()
  } else {
    ni_list <- NULL
  }
  vcov_blocks <- list()
  
  for (cluster_id in unique(data[[cluster_col]])) {
    cluster_data <- data[data[[cluster_col]] == cluster_id, ]
    
    # Extract outcomes and yi values for each trial
    if (is.null(outcome_col)) {
      # one outcome ('theta'), so one row per study
      if (nrow(cluster_data) > 1L) {
        stop("\nrestriktor ERROR: For ", cluster_col, " ", sQuote(cluster_id, FALSE), ", there are ", 
             nrow(cluster_data), " rows in the data, but there is no column that identifies the ",
             "outcomes. With multiple outcomes per study, specify that column via the argument ",
             "'outcome_col' (or call it 'outcome'); with one outcome, use one row per study (and ",
             "check the column that identifies the studies, cluster_col = ", sQuote(cluster_col, FALSE), ").", 
             call. = FALSE)
      }
      outcomes <- "theta" # "yi"
      yi_vals <- setNames(cluster_data[[yi_col]], outcomes)
      yi_list[[paste(cluster_col, cluster_id)]] <- yi_vals
    } else {
      outcomes <- as.character(cluster_data[[outcome_col]])
      if (anyNA(outcomes) || anyDuplicated(outcomes) > 0L) {
        stop("\nrestriktor ERROR: For ", cluster_col, " ", sQuote(cluster_id, FALSE), ", the outcomes (column ", 
             sQuote(outcome_col, FALSE), ") should be unique and non-missing; now, they are: ", 
             paste(outcomes, collapse = ", "), ".", call. = FALSE)
      }
      yi_vals <- setNames(cluster_data[[yi_col]], outcomes)
      yi_list[[paste(cluster_col, cluster_id)]] <- yi_vals
    }
    
    # If type == 'goricac' or 'goricc': Extract ni values for each trial
    if (type %in% c("goricc", "goricac")) {
      ni_list[[paste(cluster_col, cluster_id)]] <- cluster_data[[study_sample_nobs]][1]
    }
      
    # Determine the number of outcomes for this trial
    num_outcomes <- nrow(cluster_data)
    # Note: the columns used for this cluster are stored in 'vi_cols_s', such
    # that the user-specified 'vi_cols' is not overwritten (and is thus also
    # used for the next clusters).
    if (num_outcomes > 1) {
      # Multiple outcomes: use the user-specified vi_cols if these consist of
      # one column per outcome; otherwise, use the escalc-type names v1i, v2i, ...
      if (length(vi_cols) == num_outcomes && all(vi_cols %in% names(data))) {
        vi_cols_s <- vi_cols
      } else {
        vi_cols_s <- paste0("v", 1:num_outcomes, "i")
      }
      if (!all(vi_cols_s %in% names(data))) {
        stop(paste0("\nrestriktor ERROR: For ", cluster_col, " ", sQuote(cluster_id), ", there are ",
                    num_outcomes, " outcomes, but the (co)variance columns ",
                    paste(sQuote(vi_cols_s[!vi_cols_s %in% names(data)]), collapse = ", "),
                    " are not found in the data. Specify one (co)variance column per outcome ",
                    "in 'vi_cols' or use the names ", paste(sQuote(paste0("v", 1:num_outcomes, "i")), collapse = ", "), "."),
             call. = FALSE)
      }
    } else {
      # One outcome: use the first user-specified vi_col (by default, 'vi'); if
      # that one is not available (or missing) for this cluster, use 'v1i' (if available).
      if (vi_cols[1] %in% names(data) && !is.na(cluster_data[[vi_cols[1]]][1])) {
        vi_cols_s <- vi_cols[1]
      } else if ("v1i" %in% names(data) && !is.na(cluster_data[["v1i"]][1])) {
        vi_cols_s <- "v1i"
      } else {
        stop(paste0("\nrestriktor ERROR: For ", cluster_col, " ", sQuote(cluster_id),
                    ", no (non-missing) variance is found in column ", sQuote(vi_cols[1]), "."),
             call. = FALSE)
      }
    }

    # Fill in the variance-covariance matrix
    if (num_outcomes == 1) {
      # Only one outcome: single variance, no covariances
      vcov_matrix <- matrix(cluster_data[[vi_cols_s]][1], nrow = 1, ncol = 1)
    } else {
      # Multiple outcomes: fill diagonal with variances and off-diagonals with covariances
      # Row j of the study contains the (co)variances of outcome j with the 
      # outcomes of the columns (v1i, v2i, ...), so the rows of a study must 
      # be in the same order as these columns; then, the block is symmetric.
      vcov_matrix <- as.matrix(cluster_data[vi_cols_s])
      if (anyNA(vcov_matrix) || !isSymmetric(unname(vcov_matrix), tol = 1e-6)) {
        stop("\nrestriktor ERROR: For ", cluster_col, " ", sQuote(cluster_id, FALSE), ", the (co)variance ",
             "columns (", paste(sQuote(vi_cols_s, FALSE), collapse = ", "), ") do not form a symmetric ",
             "covariance matrix without missing values. The rows of a study should be in the same ",
             "order as the (co)variance columns: row j contains the (co)variances of outcome j with ",
             "the outcomes of column 1, 2, ... (so, the variance of outcome j is in column j).", 
             call. = FALSE)
      }
    }
    # Label the rows and columns by the outcomes (i.e., the parameter names)
    rownames(vcov_matrix) <- colnames(vcov_matrix) <- outcomes
    
    # Store the matrix in vcov_blocks list
    vcov_blocks[[paste(cluster_col, cluster_id)]] <- vcov_matrix
  }
  
  # Return both lists as a named list
  return(list(yi_list = yi_list, vcov_blocks = vcov_blocks, ni_list = ni_list))
}
