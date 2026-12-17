con_constraints <- function(model, VCOV, est, constraints, bvec = NULL, meq = 0L, 
                            debug = FALSE, hint_names = TRUE, ...) {
  
  # (est is not used; VCOV is only used for the scale in the reduction of
  # redundant restrictions, see below)
  
  if (!is.character(constraints) && !is.matrix(constraints) && !is.vector(constraints)) {
    stop("restriktor ERROR: 'constraints' must be character or a constraint matrix.", call. = FALSE)
  }
  
  ## build a bare-bones parameter table for this model
  # if model is a numeric vector
  if (is.numeric(model)) {
    parTable <- con_partable_est(model, est = TRUE, label = TRUE)
    parTable_org <- parTable
  } else {
    # if model is a fitted unrestricted object
    parTable <- con_partable(model, est = TRUE, label = TRUE)  
    parTable_org <- parTable
  }
  
  # unlist constraints
  constraints <- unlist(constraints, use.names = FALSE)
  
  if (is.character(constraints)) {
    
    # 'sd' in the hypotheses (e.g., 'g2 - g1 > 0.2*sd'): replaced by the 
    # (residual) standard deviation of the fitted model; see con_sd_substitute()
    constraints <- con_sd_substitute(constraints, model, parTable)
    
    constraints_usr <- constraints
    
    # The parameter names that can be used in the hypotheses (for the error
    # on unknown names below). If a name of the fitted model contains a ':'
    # (e.g., 'y1:x1' for a multivariate lm, or 'x1:x2' for an interaction),
    # it is explained that the ':' is replaced by a '.'.
    labs <- parTable$label[seq_along(parTable$lhs)]
    labs <- labs[labs != ""]
    org_names <- tryCatch(
      if (is.numeric(model)) names(model) else rownames(as.matrix(vcov(model))),
      error = function(e) NULL)
    colon_txt <- paste0(
      "In the parameter names to be used in the hypotheses, a ':' is replaced by a '.' ",
      "(e.g., 'y1:x1' becomes 'y1.x1' and 'y1:(Intercept)' becomes 'y1..Intercept.'; ",
      "the same holds for '(' and ')').")
    names_hint_txt <- paste0(
      "The parameter names that can be used are: ", paste(labs, collapse = ", "), ".",
      if (any(grepl(":", org_names, fixed = TRUE))) paste0(" ", colon_txt))
    
    # A name of the fitted model that contains a ':' (e.g., 'x1:x2' for an
    # interaction, or 'y1:x1' and 'y1:(Intercept)' for a multivariate lm) is
    # replaced by its label (with '.' instead of ':', '(' and ')'), as in the
    # labels of the parameters (see con_partable()); otherwise 'x1:x2' would be
    # evaluated as the R sequence operator. Longer names are replaced first.
    colon_names <- unique(org_names[grepl(":", org_names, fixed = TRUE)])
    colon_names <- colon_names[order(nchar(colon_names), decreasing = TRUE)]
    for (cn in colon_names) {
      pat <- paste0("(?<![A-Za-z0-9._])", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", cn),
                    "(?![A-Za-z0-9._])")
      constraints <- gsub(pat, gsub("[:()]", ".", cn), constraints, perl = TRUE)
    }

    # Any other ':' (other than in ':=') is not allowed in the hypotheses
    if (any(grepl(":(?!=)", constraints, perl = TRUE))) {
      stop(paste0(
        "restriktor ERROR: The hypotheses contain a ':', which cannot be used in ",
        "parameter names (and is only allowed in ':=', to define a parameter). ",
        colon_txt, if (hint_names) paste0(" The parameter names that can be used are: ",
                                          paste(labs, collapse = ", "), ".")),
        call. = FALSE)
    }
    
    # these operators are typical lavaan operators and are not allowed in the
    # restriktor syntax. If a lavaan model is fitted, the constraints are already
    # in the fitted object of class lavaan. 
    operators <- c("=~", "<~", "~*~", "~~", "~", "\\|", "%")
    
    if (any(grepl(paste(operators, collapse = "|"), constraints)) || any(grepl("[><]{2,}", constraints))) {
        stop(
        paste(
          "restriktor ERROR: error in constraint syntax.",
           "Only the operators \'<, >, ==, =, :=\' are allowed.",
           "See ?restriktor for details, or the website",
           "https://restriktor.org/tutorial/syntax.html (syntax tutorial)."
        ), call. = FALSE) 
    }
    
    # Initialize output
    OUT <- vector("list", length(constraints))
      
    # Process constraints
    for (i in seq_along(constraints)) {
      # Clean up the constraints
      constraint.syntax <- clean_constraints(constraints[i])
      
      # Process the constraint syntax
      syntax <- process_constraint_syntax(constraint.syntax)
      
      # Expand parentheses and compound constraints
      #expanded_list <- lapply(syntax, function(x) expand_parentheses(x))
      expanded_list <- lapply(syntax, process_abs_and_expand)
      expanded_list <- lapply(expanded_list, expand_compound_constraints)
      
      # Flatten and remove duplicates
      unLIST <- unique(unlist(expanded_list))
      
      # A range restriction written with abs() (e.g., abs(g2 - g3) < 0.2) 
      # becomes two inequalities; see rewrite_abs_range() (utilities.R).
      abs_rw <- lapply(unLIST, rewrite_abs_range)
      abs_done <- vapply(abs_rw, function(x) isTRUE(attr(x, "abs_range")), logical(1))
      if (any(abs_done)) {
        message("\nrestriktor Message: A range restriction with abs() is evaluated as ",
                "two inequalities: ",
                paste(sQuote(unLIST[abs_done], q = FALSE), "as", 
                      vapply(abs_rw[abs_done], attr, character(1), "abs_range_txt"),
                      collapse = "; "), ".")
        unLIST <- unique(unlist(lapply(abs_rw, as.vector)))
      }
      
      # Handle definitions and reformat equality
      def.idx <- grepl(":=", unLIST)
      unLIST[!def.idx] <- gsub("(?<![=:!])=(?!=)", "==",  unLIST[!def.idx], perl = TRUE) #gsub("=", "==", unLIST[!def.idx])
      
      # Store in output
      OUT[[i]] <- paste(unLIST, collapse = "\n")
    }
    
    constraints <- unlist(OUT)
    
    
    # parse the constraints 
    # An unknown name in the hypotheses gives an error, which then lists the
    # parameter names that can be used (unless hint_names = FALSE, e.g., when 
    # the calling function adds such a list itself, as for lavaan objects). 
    # If a name contains a ':' (e.g., for multivariate lm objects, with 
    # 'y1:x1', or interactions, with 'x1:x2'), it is explained that the ':' 
    # is replaced by a '.' in the names.
    CON <- tryCatch(
      lav_constraints_parse(constraints = constraints,
                            partable    = parTable,
                            debug       = debug,
                            theta       = parTable$est),
      error = function(e) {
        # (lavaan can wrap the text of its message over several lines)
        msg <- gsub("\\s+", " ", conditionMessage(e))
        if (!grepl("unknown label", msg, fixed = TRUE)) stop(e)
        unknown <- sub("^.*unknown label\\(s\\)[^:]*:\\s*", "", msg)
        # Older versions of lavaan separate the unknown names by a space 
        # (x1 x2), recent versions put them between quotes and separate them 
        # by a comma ("x1", "x2"); here, both give: x1, x2.
        unknown <- gsub("[\"'`\u201c\u201d\u2018\u2019]", "", unknown)
        unknown <- paste(strsplit(trimws(unknown), "[,[:space:]]+")[[1]], 
                         collapse = ", ")
        if (!hint_names) {
          stop(paste0("restriktor ERROR: unknown label(s) in the hypotheses: ", unknown, "."),
               call. = FALSE)
        }
        stop(paste0(
          "restriktor ERROR: The hypotheses contain one or more unknown parameter names: ",
          unknown, ". ", names_hint_txt), call. = FALSE)
      })
    CON$constraints <- constraints_usr
    FLAT <- lavParseModelString(constraints)
    CON_FLAT <- attr(FLAT, "constraints")
    LIST <- list()
    lhs <- unlist(lapply(CON_FLAT, "[[", "lhs"))
    op  <- unlist(lapply(CON_FLAT, "[[", "op"))
    rhs <- unlist(lapply(CON_FLAT, "[[", "rhs"))
    LIST$lhs <- lhs # names parameters used in hypotheses
    LIST$op  <- op
    LIST$rhs <- rhs #c(LIST$rhs, rhs) 
    
    # The constraints are added to the parameter table, such that (1) the check
    # below on unsupported constraint syntax (e.g., remaining '<', '>', or '='
    # in lhs or rhs) can be performed, and (2) the parameter table that is 
    # stored in the output (e.g., in restriktor objects) also contains them.
    parTable$lhs   <- c(parTable$lhs, LIST$lhs)
    parTable$op    <- c(parTable$op, LIST$op)
    parTable$rhs   <- c(parTable$rhs, LIST$rhs)
    parTable$label <- c(parTable$label, rep("", length(lhs)))

    # The constraint matrix, the rhs and the number of equalities are taken 
    # from the parsed constraints (CON) above. (Before, the constraints were 
    # parsed three more times, by con_constraints_ceq_amat(), 
    # con_constraints_rhs_bvec() and con_constraints_con_amat(), with the same
    # parameter table, constraints and theta, i.e., with the same result.)
    # nr of equality constraints
    meq  <- nrow(CON$ceq.JAC)
    # right-hand-side
    bvec <- c(CON$ceq.rhs, CON$cin.rhs)
    # Matrix with all (in)equality constraints,
    # with first meq rows are the equality contraints
    Amat <- rbind(CON$ceq.JAC, CON$cin.JAC)
    
    # check for not supported constraint syntax or an empty matrix. Only the
    # rows of the constraints are checked (LIST), not the rows of the model
    # parameters: the names of the coefficients or of the response may 
    # contain these characters (e.g., 'I(x2 > 0)TRUE' or a factor level '<30').
    nsc_lhs.idx <- sum(grepl("<|>|=", LIST$lhs))
    nsc_rhs.idx <- sum(grepl("<|>|=", LIST$rhs))
    
    if (all(Amat == 0) || nsc_lhs.idx > 0 || nsc_rhs.idx > 0) {
      stop(paste("restriktor ERROR: I have no idea how to deal with this constraint syntax.",
           "See ?restriktor for details on how to specify the constraint syntax, or the website", 
            "https://restriktor.org/tutorial/syntax.html (syntax tutorial)."), call. = FALSE
      )
    }
    
  
    ## In case of abs() the constraints may incorrectly be considered as non-linear. 
    ## Here, we remove the abs() from the constraint function which is redundant 
    ## for determining if the constraints are linear. 
    
    # check if any abs() function exists in string. 
    if (any(grepl("abs\\(.*\\)", c(LIST$lhs, LIST$rhs)))) {
      LIST2 <- LIST
      
      # remove abs from string (the parentheses are kept: 'abs(x1)' -> '(x1)')
      LIST2$lhs <- gsub("(?<![A-Za-z0-9._])abs\\(", "(", LIST2$lhs, perl = TRUE)
      LIST2$rhs <- gsub("(?<![A-Za-z0-9._])abs\\(", "(", LIST2$rhs, perl = TRUE)
      
      parTable_org$free <- seq_len(length(parTable_org$lhs))
      cin.function <- lav_partable_constraints_ciq(partable = parTable_org, con = LIST2)
      ceq.function <- lav_partable_constraints_ceq(partable = parTable_org, con = LIST2)
      
      CON$cin.nonlinear.idx <- lav_constraints_nonlinear_idx(func = cin.function, 
                                                             npar = length(parTable_org$est))
      CON$ceq.nonlinear.idx <- lav_constraints_nonlinear_idx(func = ceq.function, 
                                                             npar = length(parTable_org$est))
    }
  } else if (!is.character(constraints) && !is.null(constraints)) {
    if (is.vector(constraints) ) {
      constraints <- rbind(constraints)
    }
    CON <- NULL
    Amat <- constraints
    # check the constraint matrix, the rhs and the number of equalities
    if (!is.numeric(Amat) || anyNA(Amat)) {
      stop("\nrestriktor ERROR: the constraint matrix must be numeric and may not ",
           "contain missing values.", call. = FALSE)
    }
    bvec <- if (is.null(bvec)) { rep(0L, nrow(Amat)) } else { bvec }
    if (!is.numeric(bvec) || anyNA(bvec) || length(bvec) != nrow(Amat)) {
      stop("\nrestriktor ERROR: 'rhs' must be a numeric vector without missing values, ",
           "with one element for each row of the constraint matrix (nrow = ", 
           nrow(Amat), ").", call. = FALSE)
    }
    meq  <- if (is.null(meq)) { 0L } else { meq }
    if (!is.numeric(meq) || length(meq) != 1L || is.na(meq) || meq < 0 || 
        meq != round(meq)) {
      stop("\nrestriktor ERROR: 'neq' must be a single non-negative integer (the ",
           "number of equality restrictions; these are the first rows of the ",
           "constraint matrix).", call. = FALSE)
    }
  } else { 
    stop("restriktor ERROR: No restrictions were specified.", call. = FALSE) 
  }
  
  # Check before deleting redundant constraints
  if (meq > nrow(Amat)) { 
    stop(sprintf("restriktor ERROR: The number of equality restrictions (meq = %d) cannot exceed the number of constraints (nrow(Amat) = %d).", meq, nrow(Amat)),
         "\n There might be conflicting and perhaps redundant constraints. \n",
         "When deleting those, goric() should be able to evaluated the adjusted set of hypotheses.", call. = FALSE)
  }
  
  # correct user errors, like x1 < 2 & x1 < 1, x1 < 2 is removed to get a 
  # full row-rank matrix.
  # Note: this only deletes duplicated restrictions; 
  # so, not all redundant restrictions.
  rrc <- remove_redundant_constraints(Amat, bvec, meq)
  Amat <- rrc$constraints
  bvec <- rrc$rhs
  meq <- rrc$meq
  
  # Also linearly dependent restrictions (not only identical rows): the 
  # equality restrictions are reduced to a set of full row rank (e.g., 
  # 'a - b = 0.2; 0.1*a - 0.1*b = 0.02' or 'a = b; b = c; a = c'), an 
  # inequality restriction that follows from the equality restrictions is 
  # dropped (e.g., '2*a > 2*b' next to 'a = b'), and of inequality 
  # restrictions on the same combination of parameters up to a positive factor
  # (e.g., 'a > b; 2*a > 2*b') the most restrictive one is kept. Otherwise, 
  # solve.QP() could report conflicting restrictions, and the standard errors,
  # the mixing weights and the degrees of freedom of the tests depended on how
  # the hypothesis was written. Conflicting restrictions are never removed 
  # (then the error is the same as before). The comparisons are made on the
  # scale of the standard errors of the parameters (VCOV, if available), as
  # in goric_CI() (see goric_CI_reduce_constraints(), goric_CI.R). Without
  # redundant rows, nothing changes.
  if (nrow(Amat) > 1L) {
    s_par <- tryCatch(suppressWarnings(sqrt(diag(as.matrix(VCOV)))),
                      error = function(e) NULL)
    red <- goric_CI_reduce_constraints(Amat, bvec, meq, s = s_par)
    # (only if as many rows are redundant on the original scale of the 
    # parameters: with very different standard errors, rows that are not 
    # redundant can look so on the scale of the standard errors, e.g., 
    # 'a = 1000*b; a = 1000.001*b' with se(b) / se(a) = 1e-8. Only the 
    # numbers are compared: of two inequalities that are equal up to a factor,
    # rounding can make a different one the kept one on both scales.)
    red_org <- goric_CI_reduce_constraints(Amat, bvec, meq, s = NULL)
    if (nrow(red$Amat) < nrow(Amat) && nrow(red$Amat) > 0L &&
        nrow(red_org$Amat) == nrow(red$Amat) && red_org$neq == red$neq) {
      Amat <- red$Amat
      bvec <- red$rhs
      meq  <- red$neq
    }
  }
  
  if (!(nrow(Amat) == length(bvec))) {
    warning(paste("restriktor WARNING: The number of constraints does not match", 
                  "the \'rhs\' (nrow(Amat) != length(rhs))."))
  }
  if (meq > nrow(Amat)) { 
    stop(sprintf("restriktor ERROR: The number of equality restrictions (meq = %d) cannot exceed the number of constraints (nrow(Amat) = %d).", meq, nrow(Amat)),
         "\n There might be conflicting and perhaps redundant constraints. \n",
         "When deleting those, goric() should be able to evaluated the adjusted set of hypotheses.", call. = FALSE)
  }
  
  if (length(CON$ceq.nonlinear.idx) > 0L || length(CON$cin.nonlinear.idx) > 0L) {
    stop("restriktor ERROR: nonlinear (in)equality restrictions are not supported.", call. = FALSE)
  }
  
  if (debug && is.character(constraints)) {
    print(as.data.frame(parTable, stringsAsFactors = FALSE))
    print(CON)
  }
  
  OUT <- list(CON      = CON, 
              parTable = parTable,
              Amat     = Amat,
              bvec     = bvec, 
              meq      = meq)
  
  OUT
}


con_constraints_ceq_amat <- function(object, constraints = NULL) {

  # build a bare-bones parameter table for this object
  if ("numeric" %in% class(object)) {
    lavpartable <- con_partable_est(object, est = TRUE, label = TRUE)
  } else {
  # if object is a fitted unrestricted object
    lavpartable <- con_partable(object, est = TRUE, label = TRUE)  
  }

  #lavpartable <- con_partable(object, est = TRUE, label = TRUE)
  

  # parse the constraints
  CON <- lav_constraints_parse(constraints = constraints,
                               partable    = lavpartable,
                               theta       = lavpartable$est)

  CON$ceq.JAC
}


con_constraints_con_amat <- function(object, constraints = NULL) {
  
  # build a bare-bones parameter table for this object
  if ("numeric" %in% class(object)) {
    lavpartable <- con_partable_est(object, est = TRUE, label = TRUE)
  } else {
    # if object is a fitted unrestricted object
    lavpartable <- con_partable(object, est = TRUE, label = TRUE)  
  }
  
  #lavpartable <- con_partable(object, est = TRUE, label = TRUE)

  # parse the constraints
  CON <- lav_constraints_parse(constraints = constraints,
                               partable    = lavpartable, 
                               theta       = lavpartable$est)

  rbind(CON$ceq.JAC, CON$cin.JAC)
}



con_constraints_rhs_bvec <- function(object, constraints = NULL) {

  # build a bare-bones parameter table for this object
  #lavpartable <- con_partable(object, est = TRUE, label = TRUE)

  # build a bare-bones parameter table for this object
  if ("numeric" %in% class(object)) {
    lavpartable <- con_partable_est(object, est = TRUE, label = TRUE)
  } else {
    # if object is a fitted unrestricted object
    lavpartable <- con_partable(object, est = TRUE, label = TRUE)  
  }
  
  
  # parse the constraints
  CON <- lav_constraints_parse(constraints = constraints,
                               partable    = lavpartable,
                               theta       = lavpartable$est)

  c(CON$ceq.rhs, CON$cin.rhs)
}


# 'sd' in hypotheses ---------------------------------------------------------
# Hypotheses can be specified in terms of an effect size, like Cohen's d, 
# using 'sd': for example, 'g2 - g1 > 0.2*sd' denotes that the difference 
# between the means of groups 2 and 1 is at least small (d = (mu2 - mu1)/sd
# of at least 0.2). Here, 'sd' is replaced by the residual standard deviation
# of the fitted model, which (in an ANOVA model) is the pooled within-group 
# standard deviation used in Cohen's d. With covariates, it is the residual
# standard deviation given the covariates. For a multivariate model (mlm), 
# there is one per outcome, denoted by 'sd.<outcome>' (e.g., 'sd.y1').
# This is only available for fitted model objects (lm, aov, mlm, rlm, and 
# glm with family gaussian); with estimates as input, one can plug in the 
# value oneself (e.g., 'g2 - g1 > 0.2*1.5').
con_sd_substitute <- function(constraints, model, parTable = NULL) {
  pattern <- "(?<![A-Za-z0-9._])sd(\\.[A-Za-z0-9_]+)?(?![A-Za-z0-9._(])"
  if (!any(grepl(pattern, constraints, perl = TRUE))) return(constraints)
  tokens <- unique(unlist(regmatches(constraints, gregexpr(pattern, constraints, perl = TRUE))))
  # a parameter (label) called 'sd' (or 'sd.<...>') is not replaced
  labels <- if (!is.null(parTable)) parTable$label else character(0)
  tokens <- setdiff(tokens, labels)
  if (length(tokens) == 0L) return(constraints)
  
  # Check that 'sd' is used as an effect-size cut-off (as in Cohen's d): each 
  # (part of a) constraint with 'sd' should contain at least one parameter 
  # (so, not, e.g., 'sd > 2'), and 'sd' should not multiply a parameter (so,
  # not, e.g., 'g2 - g1 > sd*g3'); allowed are, e.g., 'g2 - g1 > 0.2*sd' and 
  # '(g2 - g1)/sd > 0.2'.
  params <- labels[!is.na(labels) & labels != ""]
  # Parameters defined in the hypothesis itself with ':=' (e.g.,
  # 'd := g2 - g1; d > 0.5*sd'), among which the group means that are added
  # automatically for a fitted lm object (e.g., 'mu_1'; see group_means()),
  # count as parameters as well.
  defined <- unlist(regmatches(constraints,
                               gregexpr("[^;\n]*:=", constraints, perl = TRUE)))
  defined <- trimws(sub(":=$", "", defined))
  defined <- defined[grepl("^[A-Za-z._][A-Za-z0-9._]*$", defined)]
  params <- unique(c(params, defined))
  esc <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
  par_core <- if (length(params) > 0) {
    paste0("(", paste(esc(params[order(-nchar(params))]), collapse = "|"), ")")
  } else NULL
  par_re <- if (!is.null(par_core)) paste0("(?<![A-Za-z0-9._])", par_core, "(?![A-Za-z0-9._])") else NULL
  tok_re <- paste0("(", paste(gsub(".", "\\\\.", tokens, fixed = TRUE), collapse = "|"), ")")
  parts <- trimws(unlist(strsplit(constraints, "[;\n]")))
  parts <- parts[grepl(paste0("(?<![A-Za-z0-9._])", tok_re, "(?![A-Za-z0-9._(])"), parts, perl = TRUE)]
  sd_use <- paste0("'sd' should be used as an effect-size cut-off (as in Cohen's d), that is, a ",
                   "number times sd (e.g., 'g2 - g1 > 0.2*sd') or a difference divided by sd ",
                   "(e.g., '(g2 - g1)/sd > 0.2').")
  for (p in parts) {
    if (!is.null(par_re) && !grepl(par_re, p, perl = TRUE)) {
      stop(paste0("restriktor ERROR: The constraint '", p, "' does not contain any parameter. ", sd_use),
           call. = FALSE)
    }
    if (!is.null(par_re)) {
      # sd * parameter (or '('), parameter (or ')') * sd, and sd / parameter (or '(');
      # a number times or divided by sd (e.g., 0.2*sd or sd/2) is fine
      mult <- c(paste0(tok_re, "\\s*\\*\\s*(\\(|", par_core, "(?![A-Za-z0-9._]))"),
                paste0("(\\)|(?<![A-Za-z0-9._])", par_core, ")\\s*\\*\\s*", tok_re),
                paste0(tok_re, "\\s*/\\s*(\\(|", par_core, "(?![A-Za-z0-9._]))"))
      if (any(vapply(mult, function(re) grepl(re, p, perl = TRUE), logical(1)))) {
        stop(paste0("restriktor ERROR: In the constraint '", p, "', 'sd' multiplies (or is divided by) ",
                    "a parameter. ", sd_use), call. = FALSE)
      }
    }
  }
  
  if (is.numeric(model)) {
    stop(paste0("restriktor ERROR: 'sd' in the hypotheses (", paste(tokens, collapse = ", "), 
                ") can only be used with a fitted model object (e.g., lm), from which the ",
                "(residual) standard deviation is taken. With estimates as input, please ",
                "plug in the value of the standard deviation yourself (e.g., 'g2 - g1 > 0.2*1.5')."),
         call. = FALSE)
  }
  # (residual) standard deviation(s) of the fitted model
  if (inherits(model, "rlm")) {
    sds <- model$s
  } else if (inherits(model, "glm") && !identical(family(model)$family, "gaussian")) {
    stop(paste0("restriktor ERROR: 'sd' in the hypotheses is only available for models with a ",
                "residual standard deviation, which is not the case for a glm with family '",
                family(model)$family, "'."), call. = FALSE)
  } else {
    sds <- tryCatch(stats::sigma(model), error = function(e) NULL)
  }
  if (is.null(sds) || !is.numeric(sds) || anyNA(sds)) {
    stop("restriktor ERROR: 'sd' in the hypotheses cannot be used for this model, since its ",
         "residual standard deviation cannot be obtained.", call. = FALSE)
  }
  multi <- length(sds) > 1L
  if (multi && is.null(names(sds))) names(sds) <- paste0("y", seq_along(sds))
  
  values <- vapply(tokens, function(tok) {
    if (tok == "sd") {
      if (multi) {
        stop(paste0("restriktor ERROR: The model has more than one outcome; please use 'sd.<outcome>' ",
                    "in the hypotheses, that is, one of: ", 
                    paste0("sd.", names(sds), collapse = ", "), "."), call. = FALSE)
      }
      return(unname(sds[1]))
    }
    outc <- sub("^sd\\.", "", tok)
    if (!multi || !(outc %in% names(sds))) {
      stop(paste0("restriktor ERROR: '", tok, "' in the hypotheses is unknown. ",
                  if (multi) paste0("Please use one of: ", paste0("sd.", names(sds), collapse = ", "), ".")
                  else "Please use 'sd'."), call. = FALSE)
    }
    unname(sds[outc])
  }, numeric(1))
  
  for (i in seq_along(tokens)) {
    pat_i <- paste0("(?<![A-Za-z0-9._])", gsub(".", "\\.", tokens[i], fixed = TRUE), 
                    "(?![A-Za-z0-9._(])")
    constraints <- gsub(pat_i, format(values[i], digits = 15), constraints, perl = TRUE)
  }
  message(paste0("\nrestriktor Message: In the hypotheses, ",
                 paste0("'", tokens, "' is replaced by ", format(values, digits = 4), collapse = "; "),
                 ", that is, the residual standard deviation of the model (as in Cohen's d)."))
  constraints
}
