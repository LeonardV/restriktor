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

    if (!is.null(arguments$missing) &&
        tolower(arguments$missing) %in% c("fiml", "em", "two.stage", "twostage") &&
        !(class(object)[1] %in% c("lm", "aov"))) {
      stop("restriktor ERROR: missing = \"fiml\" is currently only available for objects of class lm.",
           call. = FALSE)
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
    stop("Restriktor Error: I don't know how to handles objects of class", 
         paste(class(object), sep = ","), call. = FALSE)
  } 
  # the call as given by the user (instead of the internal call, which shows
  # the arguments passed via '...' as ..1, ..2); not when the arguments are 
  # objects themselves (e.g., via do.call()), which would make the call huge
  mc <- match.call()
  if (utils::object.size(mc) < 1e4) {
    out$call <- mc
  }
  out
}
