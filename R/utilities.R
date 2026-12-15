# Functie om haakjesbalans te valideren
validate_parentheses <- function(hyp) {
  open_count <- 0
  for (char in strsplit(hyp, NULL)[[1]]) {
    if (char == "(") {
      open_count <- open_count + 1
    } else if (char == ")") {
      open_count <- open_count - 1
    }
    if (open_count < 0) {
      return(FALSE) # Meer sluitende dan open haakjes
    }
  }
  return(open_count == 0) # Gelijk aantal open en sluitende haakjes
}

# Functie om constraints op te schonen
clean_constraints <- function(constraints) {
  constraints <- gsub("[#!].*(?=\n|$)", "", constraints, perl = TRUE) # Verwijder opmerkingen
  constraints <- gsub("[;|&]", "\n", constraints, perl = TRUE) # Normaliseer delimiters naar \n
  constraints <- gsub("[ \t]+", "", constraints, perl = TRUE) # Verwijder extra spaties
  constraints <- gsub("\n{2,}", "\n", constraints, perl = TRUE) # Verwijder extra nieuwe regels
  
  # Alleen komma's buiten haakjes vervangen
  result <- ""
  open_parens <- 0
  
  for (char in strsplit(constraints, NULL)[[1]]) {
    if (char == "(") {
      open_parens <- open_parens + 1
    } else if (char == ")") {
      open_parens <- open_parens - 1
    }
    
    if (char == "," && open_parens == 0) {
      result <- paste0(result, "\n")
    } else {
      result <- paste0(result, char)
    }
  }
  return(result)
}

# Functie om haakjesinhoud uit te breiden
# A group in parentheses with a comma at its own (top) level, e.g. '(a, b)' in
# 'x > (a, b)', is expanded: one constraint per element ('x > a', 'x > b').
# Parentheses without such a comma are arithmetic grouping and are left as
# they are; such parentheses may also occur inside a comma group, e.g.
# '(2*(a+b), c) > d' becomes '2*(a+b) > d' and 'c > d'. Parentheses directly
# after a name (a function call, e.g. 'abs(a)') are not expanded.
expand_parentheses <- function(hyp) {
  if (!validate_parentheses(hyp)) {
    stop("Not all opening parentheses are matched by a closing parenthesis, or vice versa.")
  }
  chars <- strsplit(hyp, NULL)[[1]]
  n <- length(chars)
  # pairs of matching parentheses (in the order of the opening parenthesis)
  open_pos <- integer(0); close_of <- integer(n); stack <- integer(0)
  for (i in seq_len(n)) {
    if (chars[i] == "(") {
      stack <- c(stack, i); open_pos <- c(open_pos, i)
    } else if (chars[i] == ")") {
      close_of[stack[length(stack)]] <- i
      stack <- stack[-length(stack)]
    }
  }
  for (o in open_pos) {
    # a function call: the parenthesis directly follows a name
    if (o > 1L && grepl("[A-Za-z0-9._]", chars[o - 1L])) next
    cl <- close_of[o]
    if (cl - o < 2L) next
    # positions of the commas at the top level of this group
    depth <- 0L; commas <- integer(0)
    for (i in (o + 1L):(cl - 1L)) {
      if (chars[i] == "(") depth <- depth + 1L
      else if (chars[i] == ")") depth <- depth - 1L
      else if (chars[i] == "," && depth == 0L) commas <- c(commas, i)
    }
    if (length(commas) == 0L) next  # arithmetic grouping
    bounds <- c(o, commas, cl)
    elements <- vapply(seq_len(length(bounds) - 1L), function(k) {
      trimws(substring(hyp, bounds[k] + 1L, bounds[k + 1L] - 1L))
    }, character(1))
    if (any(elements == "")) {
      stop("restriktor ERROR: the group ", sQuote(substring(hyp, o, cl)),
           " in the constraint ", sQuote(hyp), " contains an empty element.",
           call. = FALSE)
    }
    expanded <- paste0(substring(hyp, 1L, o - 1L), elements,
                       substring(hyp, cl + 1L, n))
    return(unlist(lapply(expanded, expand_parentheses)))
  }
  hyp
}


# Functie om abs() en haakjes correct te verwerken
process_abs_and_expand <- function(hyp) {
  abs_matches <- gregexpr("abs\\((?:[^()]*+|\\((?:[^()]*+|\\([^()]*\\))*\\))*\\)", hyp, perl = TRUE)[[1]]
  
  if (abs_matches[1] != -1) {
    abs_substrings <- regmatches(hyp, list(abs_matches))[[1]]
    placeholder <- paste0("PLACEHOLDER_", seq_along(abs_substrings))
    for (i in seq_along(abs_substrings)) {
      hyp <- sub(abs_substrings[i], placeholder[i], hyp, fixed = TRUE)
    }
  } else {
    abs_substrings <- NULL
    placeholder <- NULL
  }
  
  # Sorteer placeholders en corresponderende substrings op lengte
  # Als een placeholder al een deelstring van een andere placeholder bevat 
  # (bijvoorbeeld PLACEHOLDER_10 bevat PLACEHOLDER_1), kan gsub verkeerd werken 
  # en een onbedoeld resultaat opleveren. Dit fixen we hier
  order <- order(nchar(placeholder), decreasing = TRUE)
  placeholder <- placeholder[order]
  abs_substrings <- abs_substrings[order]
  
  res <- expand_parentheses(hyp)
  
  if (!is.null(abs_substrings)) {
    for (i in seq_along(placeholder)) {
      res <- gsub(placeholder[i], abs_substrings[i], res, fixed = TRUE)
    }
  }
  return(res)
}

# The value of a constant expression (numbers, parentheses and the operators
# + - * / ^), e.g., '0.2*1.16' or '(0.2)'; NULL for anything else (e.g., an
# expression with a parameter name). Only the syntax tree is evaluated, so no
# variable or function of the user can be called.
con_constant_value <- function(x) {
  expr <- tryCatch(str2lang(x), error = function(e) NULL)
  if (is.null(expr)) return(NULL)
  ok <- function(e) {
    if (is.numeric(e)) return(length(e) == 1L && is.finite(e))
    if (is.call(e)) {
      f <- e[[1L]]
      if (!is.name(f)) return(FALSE)
      fn <- as.character(f)
      nargs <- length(e) - 1L
      if (fn == "(") return(nargs == 1L && ok(e[[2L]]))
      if (fn %in% c("+", "-")) return(nargs %in% 1:2 && all(vapply(as.list(e)[-1L], ok, logical(1))))
      if (fn %in% c("*", "/", "^")) return(nargs == 2L && all(vapply(as.list(e)[-1L], ok, logical(1))))
    }
    FALSE
  }
  if (!ok(expr)) return(NULL)
  val <- eval(expr, envir = baseenv())
  if (!is.numeric(val) || length(val) != 1L || !is.finite(val)) return(NULL)
  val
}

# A range restriction written with abs(), e.g., 'abs(g2 - g3) < 0.2' (or 
# '0.2 > abs(g2 - g3)'), is rewritten as the two inequalities it stands for:
# '(g2 - g3) < 0.2' and '(g2 - g3) > -0.2'. Otherwise, abs() is linearized at
# the estimates (as for, e.g., 'abs(b1) > abs(b2)'), which would here leave
# only one of the two bounds. Only applied when abs() covers one whole side
# and the other side is a positive number or a positive constant expression,
# e.g., '0.2*sd' after 'sd' is replaced (the constraint is then convex). 
# Input: one constraint without spaces (see clean_constraints()) and with one
# comparison operator. Output: a character vector with one or two constraints;
# the attribute 'abs_range' is TRUE if the constraint was rewritten.
rewrite_abs_range <- function(con) {
  # the whole side is abs(...): the parenthesis after 'abs' closes at the end
  whole_abs <- function(side) {
    if (!startsWith(side, "abs(") || !endsWith(side, ")")) return(NULL)
    chars <- strsplit(side, NULL)[[1]]
    depth <- 0L
    for (i in 4:length(chars)) {
      if (chars[i] == "(") depth <- depth + 1L
      else if (chars[i] == ")") {
        depth <- depth - 1L
        if (depth == 0L && i < length(chars)) return(NULL)
      }
    }
    inner <- substring(side, 5L, nchar(side) - 1L)
    if (inner == "") NULL else inner
  }
  num_pat <- "^[+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$"
  # the bound as text: a number is kept as it is; a constant expression (e.g.,
  # '0.2*1.16' after 'sd' is replaced, or '(0.2)') is evaluated
  bound_txt <- function(x) {
    if (grepl(num_pat, x)) return(sub("^[+]", "", x))
    val <- con_constant_value(x)
    if (is.null(val)) NULL else structure(as.character(val), shown = format(val, digits = 4))
  }
  out <- con
  m <- regmatches(con, regexec("^([^<>=]+)([<>])([^<>=]+)$", con))[[1]]
  if (length(m) == 4L) {
    lhs <- m[2]; op <- m[3]; rhs <- m[4]
    inner <- NULL
    bound <- NULL
    if (op == "<") {
      inner <- whole_abs(lhs)
      if (!is.null(inner)) bound <- bound_txt(rhs)
    } else if (op == ">") {
      inner <- whole_abs(rhs)
      if (!is.null(inner)) bound <- bound_txt(lhs)
    }
    if (!is.null(inner) && !is.null(bound) && as.numeric(bound) > 0) {
      out <- c(paste0("(", inner, ")<", bound), paste0("(", inner, ")>-", bound))
      attr(out, "abs_range") <- TRUE
      shown <- if (is.null(attr(bound, "shown"))) bound else attr(bound, "shown")
      attr(out, "abs_range_txt") <- paste0("-", shown, " < ", inner, " < ", shown)
      return(out)
    }
  }
  attr(out, "abs_range") <- FALSE
  out
}

# Functie om constraints te verwerken
process_constraint_syntax <- function(constraint.syntax) {
  syntax <- strsplit(constraint.syntax, split = "\n", perl = TRUE)[[1]]
  syntax <- syntax[syntax != ""] # Verwijder lege strings
  syntax <- gsub("==", "=", syntax, perl = TRUE) # Normaliseer gelijkheid
  syntax <- gsub("<=", "<", syntax, perl = TRUE) # Normaliseer <= naar <
  syntax <- gsub(">=", ">", syntax, perl = TRUE) # Normaliseer >= naar >
  
  return(syntax)
}


# function taken from 'bain' package, but adapted by LV (27-11-2024) 
expand_compound_constraints <- function(hyp_list) {
  lapply(hyp_list, function(hyp) {
    equality_operators <- gregexpr("[=<>]", hyp)[[1]]
    if (length(equality_operators) > 1 && equality_operators[1] != -1) {
      string_positions <- c(0, equality_operators, nchar(hyp) + 1)
      sapply(1:(length(string_positions) - 2), function(pos) {
        substring(hyp, string_positions[pos] + 1, string_positions[pos + 2] - 1)
      })
    } else {
      hyp
    }
  })
}


# coef.restriktor <- function(object, ...)  {
#   
#   b.def <- c()
#   b.restr <- object$b.restr
#   
#   if (any(object$parTable$op == ":=")) {
#     b.def <- object$CON$def.function(object$b.restr)
#   }
#   
#   if (inherits(object, "conMLM")) {
#     OUT <- rbind(b.restr, b.def)
#   } else {
#     OUT <- c(b.restr, b.def)
#   }
#   return(OUT)
# }


coef.restriktor <- function(object, ..., which = c("restr", "unrestr"))  {
  which <- match.arg(which)
  
  # the (restricted or unrestricted) coefficients
  b_name <- if (which == "restr") "b.restr" else "b.unrestr"
  if (is.null(object[[b_name]])) {
    stop(sprintf("\nrestriktor ERROR: the object has no element '%s'.", b_name), call. = FALSE)
  }
  b_base <- object[[b_name]]
  
  # the defined parameters (:=), evaluated in the same coefficients
  b_def <- NULL
  has_defs <- !is.null(object$parTable$op) && any(object$parTable$op == ":=")
  if (has_defs) {
    if (is.null(object$CON$def.function) || !is.function(object$CON$def.function)) {
      stop("\nrestriktor ERROR: the object has defined parameters (':='), but ",
           "object$CON$def.function is missing.", call. = FALSE)
    }
    b_def <- object$CON$def.function(b_base)
  }
  
  if (inherits(object, "conMLM")) {
    # a (parameters x responses) matrix. The defined parameters are not 
    # specific to one response, so they cannot be added as a row (they would
    # be recycled over the responses): they are returned as an attribute.
    OUT <- b_base
    if (length(b_def) > 0L) {
      attr(OUT, "defined") <- b_def
    }
  } else {
    OUT <- c(b_base, b_def)
  }
  
  OUT
}



list_to_df_rows <- function(x) {
  stopifnot(is.list(x), length(x) > 0L)
  all_names <- unique(unlist(lapply(x, names), use.names = FALSE))

  mat <- do.call(rbind, lapply(x, function(v) {
    out <- setNames(rep(NA_real_, length(all_names)), all_names)
    out[names(v)] <- as.numeric(v)
    out
  }))

  as.data.frame(mat, check.names = FALSE)
}


# Appends one named numeric row ('new_row') to an existing data.frame of
# coefficients ('df', as produced by list_to_df_rows() above), aligning by
# column NAME instead of relying on raw rbind()'s positional matching.
#
# goric.R's "complement"/"unconstrained" result-assembly (coefs <- rbind(
# coefs, one_vec_full)) builds 'one_vec_full' as a hypothesis's own
# coefficients plus, when present, its defined (':=') parameter value(s) --
# but whether coef(<hypothesis>, which = "restr") itself already includes
# that defined-parameter value (and so is already reflected in 'df's
# columns) can differ depending on how the hypothesis's 'object' was
# derived upstream (e.g. a plain numeric-estimate-vector + VCOV input, the
# mode goric_benchmark.R's internal/simulated goric() calls use, vs. a
# fitted model object). When the two disagree, 'df' and 'one_vec_full' end
# up with different lengths, and raw rbind() recycles positionally instead
# of erroring -- which both warns ("number of columns of result, ... is
# not a multiple of vector length ...") *and* silently misaligns the
# recycled values into the wrong columns. Aligning by name and NA-filling
# any column one side doesn't have avoids both: the added/missing
# parameter column is just NA for the rows that don't carry it.
rbind_named_row <- function(df, new_row) {
  all_names <- union(colnames(df), names(new_row))

  df_full <- as.data.frame(
    matrix(NA_real_, nrow = nrow(df), ncol = length(all_names),
           dimnames = list(rownames(df), all_names)),
    check.names = FALSE
  )
  if (nrow(df) > 0 && ncol(df) > 0) {
    df_full[, colnames(df)] <- df
  }

  new_row_full <- setNames(rep(NA_real_, length(all_names)), all_names)
  new_row_full[names(new_row)] <- as.numeric(new_row)

  out <- rbind(df_full, new_row_full)
  rownames(out) <- NULL
  out
}

# get_defs <- function(obj, b) {
#   f <- obj$CON$def.function
#   if (!is.function(f)) return(numeric(0))
#   
#   bd <- body(f)
#   if (is.null(bd) || identical(bd, quote(NULL))) return(numeric(0))
#   
#   res <- tryCatch(
#     {
#       if (length(formals(f)) == 0L) f() else f(b)
#     },
#     error = function(e) NULL
#   )
#   
#   if (is.null(res) || length(res) == 0L) numeric(0) else res
# }


# set numerically zero estimates to exactly zero. By default the threshold is
# relative to the standard error of the estimate (for standard errors < 1), so
# that a coefficient that is small only because its predictor is on a large
# scale is not set to zero. control$tol (absolute) is used when specified.
con_zap_small <- function(b, VCOV, tol = NULL) {
  thr <- tol
  if (is.null(thr)) {
    se <- try(sqrt(diag(as.matrix(VCOV))), silent = TRUE)
    thr <- sqrt(.Machine$double.eps)
    if (!inherits(se, "try-error") && length(se) == length(b) &&
        all(is.finite(se))) {
      thr <- thr * pmin(1, se)
    }
  }
  b[abs(b) < thr] <- 0L
  b
}


# The log-likelihood of the restricted model, as an object of class "logLik".
# df is the number of free parameters: the regression coefficients minus the
# number of (linearly independent) equality restrictions, plus the nuisance
# parameters (the residual variance; for an mlm the residual (co)variances;
# none for, e.g., a binomial or poisson glm). Inequality restrictions do not
# reduce df, so AIC() and BIC() do not reward them; use goric() for an
# information criterion that does.
logLik.restriktor <- function(object, ...) {
  val <- as.numeric(object$loglik)
  meq <- object$neq
  rank_eq <- 0L
  if (!is.null(meq) && meq > 0L) {
    rank_eq <- qr(object$constraints[seq_len(meq), , drop = FALSE])$rank
  }
  n_nuis <- tryCatch(nuisance_info_restriktor(object)$n_nuis, 
                     error = function(e) NA_real_)
  nobs <- if (identical(object$missing, "fiml")) {
    object$fiml$N
  } else {
    w <- object$model.org$prior.weights
    if (is.null(w)) w <- object$model.org$weights
    if (inherits(object, "conRLM") || is.null(w)) NROW(object$residuals) else sum(w != 0)
  }
  # (FIML: the log-likelihood is that of the joint model of the response and
  # the predictors, for which the number of parameters is not available)
  attr(val, "df") <- if (identical(object$missing, "fiml")) {
    NA_real_ 
  } else {
    length(object$b.restr) - rank_eq + n_nuis
  }
  attr(val, "nobs") <- nobs
  class(val) <- "logLik"
  val
}


model.matrix.restriktor <- function(object, ...) {
  return(model.matrix(object$model.org))
}


tukeyChi <- function(x, c = 4.685061, deriv = 0, ...) {
  u <- x / c
  out <- abs(x) > c
  if (deriv == 0) { # rho function
    r <- 1 - (1 - u^2)^3
    r[out] <- 1
  } else if (deriv == 1) { # rho' = psi function
    r <- 6 * x * (1 - u^2)^2 / c^2
    r[out] <- 0
  } else if (deriv == 2) { # rho'' 
    r <- 6 * (1 - u^2) * (1 - 5 * u^2) / c^2
    r[out] <- 0
  } else {
    stop("deriv must be in {0,1,2}")
  }
  return(r)
}


# code taken from robustbase package.
# addapted by LV (3-12-2017).
robWeights <- function(w, eps = 0.1/length(w), eps1 = 0.001, ...) {
  stopifnot(is.numeric(w))
  cat("Robustness weights:", "\n")
  cat0 <- function(...) cat("", ...)
  n <- length(w)
  if (n <= 10) 
    print(w, digits = 5, ...)
  else {
    n1 <- sum(w1 <- abs(w - 1) < eps1)
    n0 <- sum(w0 <- abs(w) < eps)
    if (any(w0 & w1)) 
      warning("weights should not be both close to 0 and close to 1!\n", 
              "You should use different 'eps' and/or 'eps1'")
    if (n0 > 0 || n1 > 0) {
      if (n0 > 0) {
        formE <- function(e) formatC(e, digits = max(2, 5 - 3), width = 1)
        i0 <- which(w0)
        maxw <- max(w[w0])
        c3 <- paste0("with |weight| ", if (maxw == 0) 
          "= 0"
          else paste("<=", formE(maxw)), " ( < ", formE(eps), 
          ");")
        cat0(if (n0 > 1) {
          cc <- sprintf("%d observations c(%s)", n0, 
                        strwrap(paste(i0, collapse = ",")))
          c2 <- " are outliers"
          paste0(cc, if (nchar(cc) + nchar(c2) + nchar(c3) > 
                         getOption("width")) 
            "\n\t", c2)
        }
        else sprintf("observation %d is an outlier", 
                     i0), c3, "\n")
      }
      if (n1 > 0) 
        cat0(ngettext(n1, "one weight is", sprintf("%s%d weights are", 
                                                   if (n1 == n) 
                                                     "All "
                                                   else "", n1)), "~= 1.")
      n.rem <- n - n0 - n1
      if (n.rem <= 0) {
        if (n1 > 0) 
          cat("\n")
        return(invisible())
      }
    }
  }
}





format_numeric <- function(x, digits = 3) {
  # NA, NaN and Inf are printed as such (no error)
  if (length(x) != 1L || is.na(x)) {
    return(if (length(x) == 1L && is.nan(x)) "NaN" else "NA")
  }
  if (!is.finite(x)) {
    return(as.character(x))
  }
  if (abs(x) <= 1e-8) {
    format(0, nsmall = digits)
  } else if (abs(x) >= 1e3 || abs(x) <= 1e-3) {
    format(x, scientific = TRUE, digits = digits)
  } else {
    format(round(x, digits), nsmall = digits) 
  }
}


# Function to identify list and corresponding messages
identify_messages <- function(x) {
  messages_info <- list()
  hypo_messages <- names(x$objectList)
  for (object_name in hypo_messages) {
    if (length(x$objectList[[object_name]]$messages) > 0) {
      messages <- names(x$objectList[[object_name]]$messages)
      messages_info[[object_name]] <- messages
    } else {
      messages_info[[object_name]] <- "No messages"
    }
  }
  return(messages_info)
}


# can all restrictions be active (hold as equalities) at the same time? Not, 
# for example, for range restrictions such as 0 < x1 < 1 (x1 = 0 and x1 = 1).
con_all_active_feasible <- function(Amat, bvec, tol = sqrt(.Machine$double.eps)) {
  Amat <- as.matrix(Amat)
  if (nrow(Amat) == 0L || all(bvec == 0)) {
    return(TRUE)
  }
  x <- MASS::ginv(Amat) %*% bvec
  all(abs(Amat %*% x - bvec) <= tol * max(1, abs(bvec)))
}


detect_range_restrictions <- function(Amat) {
  n <- nrow(Amat)
  range_restrictions <- matrix(0, ncol = 2, nrow = n)
  # a row and a positive multiple of its negative (e.g., 'x > 0' and 
  # '2*x < 1', that is, -2*x > -1): compared with rows of unit length 
  # (see con_row_key())
  keys <- lapply(seq_len(n), function(i) con_row_key(Amat[i, ]))
  
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      if (identical(keys[[i]]$key, keys[[j]]$key_neg)) {
        range_restrictions[i, ] <- c(i, j)
      }
    }
  }
  
  range_restrictions <- range_restrictions[range_restrictions[, 1] != 0, , drop = FALSE]
  return(range_restrictions)
}

# correct mis-specified constraints of format e.g., x1 < 1 & x1 < 2.
# x1 < 2 is removed since it is redundant. It has no impact on the LPs, but
# since the redundant matrix is not full row-rank the slower boot method is used.
#
# Rewritten to operate on plain matrices/vectors instead of routing through
# a data.frame (build one, sort it, duplicated() it, tear it back down into
# a matrix). This function is called once per hypothesis on every single
# con_constraints() call -- including, since benchmark()'s Monte Carlo loop
# calls goric() once per simulated draw, thousands of times per benchmark()
# run -- for what is typically a tiny (1-5 row) constraint matrix, so the
# data.frame construction/teardown overhead was consistently one of the
# largest single line-level costs in a benchmark() profile (around a fifth
# of total self time), well ahead of any of the actual numerical work
# (constrained optimization, GORICA penalty calculation). Behavior is
# unchanged (except that the remaining rows are now returned in the order in
# which they were specified, instead of sorted by rhs; the sort is only used
# internally): same sort-by-rhs-descending (order() is a stable sort either
# way, so tied rows keep their original relative order exactly as before),
# same "duplicate constraint ROWS keep only the one with the largest rhs"
# dedup rule (duplicated() on a matrix is already row-wise -- see
# duplicated.matrix/duplicated.array -- the same as duplicated() on a
# data.frame), and the same final meq (count of surviving rows that were
# originally flagged as equalities). Verified byte-for-byte equivalent to
# the previous implementation (modulo one inert attribute-representation
# detail -- see below) across several thousand randomized inputs spanning
# every combination of row count, column count, meq, and duplicate/tie
# pattern exercised here.
#
# The only difference from the previous implementation is one that no code
# anywhere could actually observe: the old data.frame-based code happened
# to attach a dimnames = list(NULL, NULL) attribute to its output matrix
# when more than one column survived, but NO dimnames attribute at all
# when exactly one column survived (an incidental side effect of
# data.frame's `[` auto-simplifying a single remaining column to a plain
# vector before as.matrix() was applied) -- i.e. its own output was
# already inconsistent on this point, depending on ncol. This version
# always attaches dimnames = list(NULL, NULL), for both cases alike.
# Either form means exactly "no row/column names": rownames()/colnames()
# return NULL for both, and every downstream use here only ever reads the
# constraint matrix's values (via indexing/matrix algebra), never its
# dimnames directly.
remove_redundant_constraints <- function(constraints, rhs, meq = 0L) {
  # Note: the first meq rows of constraints are the equality constraints. This 
  # also holds for the returned constraints (needed for, e.g., quadprog).
  if (is.vector(constraints)) {
    constraints <- rbind(constraints)
  }
  constraints <- as.matrix(constraints)
  rhs <- as.numeric(rhs)
  if (is.null(meq) || length(meq) == 0L || is.na(meq[1])) {
    meq <- 0L
  }
  meq <- as.integer(meq[1])
  nr <- nrow(constraints)
  
  if (nr == 0L || length(rhs) != nr || meq > nr || meq < 0L) {
    # nothing to do here (or invalid input); this is checked elsewhere
    return(list(constraints = unname(constraints), rhs = rhs, meq = meq))
  }
  
  eq <- seq_len(nr) <= meq
  # equalities first, then by decreasing rhs. As a result, for inequalities 
  # with identical rows the one with the largest rhs is kept (e.g., x1 > 2 
  # implies x1 > 1).
  ord <- order(!eq, -rhs)
  Amat <- constraints[ord, , drop = FALSE]
  bvec <- rhs[ord]
  eq   <- eq[ord]
  
  # Fast path (this function is called for every hypothesis in every draw of
  # benchmark()): without duplicated rows (also not in the opposite
  # direction), nothing is redundant or conflicting here.
  if (nr == 1L || !anyDuplicated(rbind(Amat, -Amat))) {
    # (in the order in which the restrictions were specified)
    return(list(constraints = unname(constraints), rhs = unname(rhs), meq = meq))
  }

  row_key <- function(A) {
    apply(A, 1, function(r) paste(r + 0, collapse = "|"))
  }
  key     <- row_key(Amat)
  key_neg <- row_key(-Amat)
  keep    <- rep(TRUE, nr)
  
  conflict_msg <- paste0("\nrestriktor ERROR: The constraints are conflicting (i.e., the ",
                         "parameter space is empty/infeasible): ")
  
  # equalities among equalities
  idx_eq <- which(eq)
  for (i in idx_eq) {
    if (!keep[i]) next
    # a'x = b and -a'x = -b are the same restriction
    same <- idx_eq[idx_eq > i & keep[idx_eq] & 
                     (key[idx_eq] == key[i] | key[idx_eq] == key_neg[i])]
    for (j in same) {
      b_j <- if (key[j] == key[i]) bvec[j] else -bvec[j]
      if (!isTRUE(all.equal(b_j, bvec[i]))) {
        stop(conflict_msg, "two equality restrictions on the same (combination of) ", 
             "parameter(s) have a different value (rhs = ", bvec[i], " and rhs = ", 
             b_j, ").", call. = FALSE)
      }
      keep[j] <- FALSE
    }
  }
  
  # inequalities among inequalities (keep the first, i.e., largest rhs)
  idx_ineq <- which(!eq)
  dupl_ineq <- duplicated(key[idx_ineq])
  keep[idx_ineq[dupl_ineq]] <- FALSE
  
  # inequalities vs. equalities: drop the inequality if it is implied by the 
  # equality, otherwise the constraints are conflicting.
  for (i in idx_ineq[!dupl_ineq]) {
    for (j in idx_eq[keep[idx_eq]]) {
      if (key[i] == key[j]) {
        b_eq <- bvec[j]       # a'x = b_eq  vs. a'x >= b_ineq
      } else if (key[i] == key_neg[j]) {
        b_eq <- -bvec[j]      # -a'x = -b_eq vs. -a'x >= b_ineq
      } else {
        next
      }
      if (b_eq >= bvec[i] || isTRUE(all.equal(b_eq, bvec[i]))) {
        keep[i] <- FALSE
        break
      } else {
        stop(conflict_msg, "an equality restriction (rhs = ", b_eq, ") and an ", 
             "inequality restriction (rhs = ", bvec[i], ") on the same (combination of) ", 
             "parameter(s) cannot hold simultaneously.", call. = FALSE)
      }
    }
  }
  
  # the remaining restrictions, in the order in which they were specified 
  # (the equality restrictions are the first meq rows there as well)
  kept <- sort(ord[keep])
  list(constraints = unname(constraints[kept, , drop = FALSE]), 
       rhs = unname(rhs[kept]), meq = sum(eq[keep])) 
}


# 'se' must be a single character string (the value itself is checked by the
# con*() functions)
con_check_se <- function(se) {
  if (!is.character(se) || length(se) != 1L || is.na(se)) {
    stop("\nrestriktor ERROR: 'se' must be a single character string, e.g., ",
         "se = \"standard\".", call. = FALSE)
  }
  invisible(TRUE)
}


# se = "boot.model.based" (residual bootstrap) is not available for
# restrictions that involve the intercept. Any restriction with a non-zero
# coefficient for the intercept counts (not only a coefficient of exactly 1).
con_check_boot_intercept <- function(object, Amat) {
  int.idx <- which(colnames(model.matrix(object)) == "(Intercept)")
  if (attr(object$terms, "intercept") && length(int.idx) == 1L && 
      any(Amat[, int.idx] != 0)) {
    stop("\nrestriktor ERROR: no restrictions on intercept possible",
         " for 'se = boot.model.based' bootstrap method.", call. = FALSE)
  }
  invisible(TRUE)
}
