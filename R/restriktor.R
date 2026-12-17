conLM  <- function(object, constraints, ...) UseMethod("conLM")
conRLM <- function(object, constraints, ...) UseMethod("conRLM")
conGLM <- function(object, constraints, ...) UseMethod("conGLM")
conMLM <- function(object, constraints, ...) UseMethod("conMLM")


restriktor <- function(object, constraints = NULL, ...) {
  # the arguments 'parallel', 'ncpus' and 'cl' have been removed: warn and
  # call again without them (see con_parallel.R)
  .mc_par <- con_strip_parallel_args(match.call())
  if (!is.null(.mc_par)) return(eval(.mc_par, parent.frame()))
  
  # check the class of object
  if (!inherits(object, c("lm","rlm","glm","mlm"))) {
    # Note: "aov" fit objects are also of class "lm"
    stop("Restriktor only works for aov(), lm(), mlm(), rlm(), and glm().")
  }
  
  arguments <- list(...)
  if (length(arguments)) {
    pnames <- c("se", "B", "rhs", "neq", "mix_weights",
                "missing", "auxiliary", "seed",
                "control", "verbose", "debug", "auto_bound",
                # for rtmvnorm() function
                "lower", "upper", "algorithm",
                "burn.in.samples", "start.values", "thinning")
    
    pm <- pmatch(names(arguments), pnames, nomatch = 0L)
    if (any(pm == 0L)) {
      pm.idx <- which(pm == 0L)
      stop("Restriktor Error: ", paste(sQuote(names(arguments[pm.idx])), collapse = " and "), " invalid argument(s).")
    }

    # 'missing' and 'auxiliary' are only available for objects of class lm
    # (conLM.lm() checks them there). For the other classes they were silently
    # ignored, also when invalid: check them here, and do not pass them on.
    if (!(class(object)[1] %in% c("lm", "aov"))) {
      # (the names may be abbreviated)
      arg.names <- pnames[pm]
      idx.miss <- which(arg.names == "missing")
      idx.aux  <- which(arg.names == "auxiliary")
      if (length(idx.miss) > 0L) {
        miss <- arguments[[idx.miss[1L]]]
        if (!is.character(miss) || length(miss) != 1L || is.na(miss) ||
            !(tolower(miss) %in% c("none", "listwise", "fiml", "em", 
                                   "two.stage", "twostage"))) {
          stop("restriktor ERROR: missing method ", 
               sQuote(paste(format(miss), collapse = ", ")),
               " unknown. Choose from \"none\" (listwise deletion) or \"fiml\"", 
               " (objects of class lm only).", call. = FALSE)
        }
        if (tolower(miss) != "none" && tolower(miss) != "listwise") {
          stop("restriktor ERROR: missing = \"fiml\" is currently only available for objects of class lm.",
               call. = FALSE)
        }
      }
      if (length(idx.aux) > 0L && length(arguments[[idx.aux[1L]]]) > 0L) {
        stop("restriktor ERROR: auxiliary variables are only used when missing = \"fiml\", ",
             "which is currently only available for objects of class lm.", call. = FALSE)
      }
      if (length(c(idx.miss, idx.aux)) > 0L) {
        # call again without them (they have no meaning for this class)
        mc <- match.call()
        mc[names(arguments)[c(idx.miss, idx.aux)]] <- NULL
        return(eval(mc, parent.frame()))
      }
    }
  }

  # aliased (NA) coefficients, e.g., because of linearly dependent predictors
  if (anyNA(coef(object))) {
    cf <- coef(object)
    nms <- if (is.matrix(cf)) rownames(cf)[rowSums(is.na(cf)) > 0] else names(cf)[is.na(cf)]
    stop("restriktor ERROR: the model has aliased (NA) coefficients: ", 
         paste(sQuote(nms), collapse = ", "), ". This is caused by linearly ",
         "dependent predictors; remove them from the model.", call. = FALSE)
  }

  out <- if (class(object)[1] %in% c("lm", "aov")) {
    conLM(object, constraints, ...)
  } else if (class(object)[1] == "rlm") {
    conRLM(object, constraints, ...)
  } else if (class(object)[1] == "glm") {
    conGLM(object, constraints, ...)
  } else if (class(object)[1] == "mlm") {
    conMLM(object, constraints, ...)
  } else {
    stop("restriktor ERROR: objects of class ", sQuote(class(object)[1]), 
         " are not supported (class: ", paste(class(object), collapse = ", "), 
         "). restriktor() works for objects fitted with aov(), lm() (including", 
         " multivariate lm), MASS::rlm() and glm().", call. = FALSE)
  } 
  # the call as given by the user (instead of the internal call, which shows
  # the arguments passed via '...' as ..1, ..2). Arguments that are objects 
  # themselves (e.g., via do.call(), or within goric() and conTest()) would 
  # make the call huge: see con_call_placeholders().
  out$call <- con_call_placeholders(match.call())
  out
}

# In a call, an argument that is a value instead of an expression (e.g., via 
# do.call(restriktor, list(fit, constraints = "x1 > 0"))) is kept as is, so
# that update() still works, unless it would make the call huge or cannot be
# written as R code. It is replaced by a placeholder with its class (e.g., 
# <lm>) when it is
#  - a fitted model (e.g., the 'object'), whatever its size;
#  - 1e4 bytes or more (as before), except one string (e.g., the constraints),
#    which is always kept;
#  - an environment, external pointer, or S4 object (deparse() cannot write
#    these as R code).
# A value with class "AsIs" (e.g., I("x1 > 0")) is shown as I(<value>); I() 
# gives the same value again. Expressions (names, such as 'fit', and calls)
# are kept as they are. A function itself (do.call(restriktor, ...) instead
# of do.call("restriktor", ...)) is shown by its name 'fname'.
con_call_placeholders <- function(cl, fname = "restriktor") {
  if (!is.call(cl)) return(cl)
  if (is.function(cl[[1L]])) cl[[1L]] <- as.name(fname)
  if (length(cl) < 2L) return(cl)
  for (k in seq_along(cl)[-1L]) {
    v <- cl[[k]]
    if (is.null(v) || is.language(v)) next
    cl[k] <- list(con_call_value(v))
  }
  cl
}

# The value 'v' as it is kept in the call (see con_call_placeholders()).
con_call_value <- function(v) {
  if (inherits(v, c("lm", "glm", "rlm", "mlm"))) {
    return(as.name(paste0("<", class(v)[1L], ">")))
  }
  writable <- !(is.environment(v) || typeof(v) %in% c("externalptr", "weakref") ||
                  isS4(v))
  # I(x): shown as I(x), if x itself is kept (I(x) gives the same value)
  if (writable && (is.atomic(v) || is.list(v)) && identical(oldClass(v), "AsIs")) {
    u <- v
    class(u) <- NULL
    if (identical(I(u), v)) {
      u2 <- con_call_value(u)
      if (!is.name(u2)) return(as.call(list(as.name("I"), u2)))
    }
  }
  one_string <- is.character(v) && length(v) == 1L && !is.object(v)
  if (one_string || (writable && utils::object.size(v) < 1e4)) {
    return(v)
  }
  as.name(paste0("<", class(v)[1L], ">"))
}
