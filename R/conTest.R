conTestF        <- function(object, type = type, ...) UseMethod("conTestF")
conTestLRT      <- function(object, type = type, ...) UseMethod("conTestLRT")
conTestScore    <- function(object, type = type, ...) UseMethod("conTestScore")
conTestWald     <- function(object, type = type, ...) UseMethod("conTestWald")
conTest_summary <- function(object, ...) UseMethod("conTest_summary")
conTest_ceq     <- function(object, ...) UseMethod("conTest_ceq")
conTestC        <- function(object, ...) UseMethod("conTestC")
#conTestD        <- function(object, type = type, ...) UseMethod("conTestD")


conTest <- function(object, constraints = NULL, type = "summary", test = "F", 
                    rhs = NULL, neq = 0L, ...) {
  # the arguments 'parallel', 'ncpus' and 'cl' have been removed: warn and
  # call again without them (see con_parallel.R)
  .mc_par <- con_strip_parallel_args(match.call())
  if (!is.null(.mc_par)) return(eval(.mc_par, parent.frame()))
  
  test.missing <- missing(test)
  
  # check the object, type and test
  if (missing(object) || is.null(object)) {
    stop("\nrestriktor ERROR: no object found; object must be a fitted model ",
         "of class restriktor, lm, mlm, rlm or glm.", call. = FALSE)
  }
  if (!is.character(type) || length(type) != 1L || is.na(type) ||
      !(tolower(type) %in% c("global", "a", "b", "c", "summary"))) {
    stop("\nrestriktor ERROR: type must be one of \"A\", \"B\", \"C\", ",
         "\"global\" or \"summary\" (a single character string).", call. = FALSE)
  }
  if (!is.character(test) || length(test) != 1L || is.na(test)) {
    stop("\nrestriktor ERROR: test must be a single character string, ",
         "e.g., \"F\", \"LRT\", \"score\" or \"Wald\".", call. = FALSE)
  }
  
  if (inherits(object, "restriktor")) {
    if (!is.null(object$missing) && object$missing == "fiml") {
      stop(paste("restriktor ERROR: informative hypothesis tests are not (yet) available",
                 "for models fitted with missing = \"fiml\". Use goric() instead."),
           call. = FALSE)
    }
    test <- tolower(test)
    type <- tolower(type)
    # for multivariate linear models, only the LRT is available (yet)
    if (test.missing && inherits(object, "conMLM")) {
      test <- "lrt"
    }

    ldots <- list(...)
    # unknown arguments are not silently ignored (conTest_summary() checks 
    # them itself)
    if (type != "summary") {
      con_test_check_dots(ldots)
    }
    Amat <- object$constraints
    meq  <- object$neq
    
    if (all(Amat == 0)) {
      stop("restriktor ERROR: no constraints specified!")
    } else if (nrow(Amat) > meq && type %in% c("a", "global") &&
               !con_all_active_feasible(Amat, object$rhs)) {
      stop("restriktor ERROR: hypothesis test type ", 
           if (type == "a") "A" else "global", " is not available for these ",
           "restrictions: its null hypothesis sets all restrictions to equalities, ",
           "which is impossible here (e.g., for a range restriction such as ",
           "0 < x1 < 1, x1 would have to equal both bounds). Use type = \"B\" ",
           "(or \"C\").", call. = FALSE)
    } else if (nrow(Amat) > meq) {
      boot <- ldots$boot
      if (!is.null(boot) && boot == "no") {
        # Prevents long runs with late aborts because of too low memory.
        # acknowledgement: taken from the ic.infer package (Gromping, 2010)
        if (nrow(Amat) - meq - 2 > 2) {
          if (!is.numeric(try(matrix(0, floor((nrow(Amat) - meq -
                                               2)/2), choose(nrow(Amat) - meq, floor((nrow(Amat) - meq -
                                                                                      2)/2))), silent = TRUE)))
            stop(paste("test does not work, too many inequality restriktions, \n",
                       "interim matrix with ", floor((nrow(Amat) - meq)/2) *
                         choose(nrow(Amat) - meq, floor((nrow(Amat) - meq)/2)),
                       " elements cannot be created", sep = ""))
        }
      } 
      
      # check
      if (type %in% c("a","b","global")) {
        if (class(object)[2] %in% "conLM") {
          if (!(test %in% c("f","lrt","score"))) {
            stop("restriktor ERROR: test ", sQuote(test), " unknown. Choose F, LRT or score.")  
          } 
          if (test == "f") {
            conTestF(object, type = type, ...)
          } else if (test == "lrt") {
            conTestLRT(object, type = type, ...)
          } else if (test == "score") {
            conTestScore(object, type = type, ...)
          } 
        } else if (class(object)[2] %in% "conRLM") { 
          if (!(test %in% c("f","wald","score"))) {
            stop("restriktor ERROR: test ", sQuote(test), " unknown. Choose F, Wald or score.")  
          } 
          if (test == "f") {
            conTestF(object, type = type, ...)
          } else if (test == "wald") {
            conTestWald(object, type = type, ...)
          } else if (test == "score") {
            conTestScore(object, type = type, ...)
          } 
        } else if (class(object)[2] %in% "conGLM") {
          if (!(test %in% c("f","lrt","score"))) {
            stop("restriktor ERROR: test ", sQuote(test), " unknown. Choose F, LRT or score.")  
          } 
          if (test == "f") {
            conTestF(object, type = type, ...)
          } else if (test == "lrt") {
            conTestLRT(object, type = type, ...)
          } else if (test == "score") {
            conTestScore(object, type = type, ...)
          } 
        } else if (class(object)[2] %in% "conMLM") {
          if (!(test %in% c("lrt"))) {
            stop("restriktor ERROR: test ", sQuote(test), " unknown. Only LRT available for now.")  
          }
          if (test == "lrt") {
            conTestLRT(object, type = type, ...)
          } 
        }
      } else if (type == "c" && (inherits(object, c("conLM","conRLM","conGLM","conMLM")))) {
        if (inherits(object, "conMLM")) {
          stop("restriktor ERROR: hypothesis test type c not available (yet).")
        }
        conTestC(object, ...)
      } else if (type == "summary" && (inherits(object, c("conLM","conRLM","conGLM","conMLM")))) {
        conTest_summary(object, test = test, ...)
      } else {
        stop("type ", sQuote(type), " unknown.") 
      }
    } else if (nrow(Amat) == meq) {
      conTest_ceq(object, test = test, ...) 
    } else {
      stop("restriktor ERROR: constraints and neq do not match.")
    }
  } else if (inherits(object, c("lm","mlm","rlm","glm")) && !is.null(constraints)) {
    ldots <- list(...)
    # unknown arguments are not silently ignored
    con_test_check_dots(ldots, extra = c("se", "B", "mix_weights", "debug"))
    if (is.null(ldots$se)) { 
      ldots$se <- "none"
    }
    
    m.restr <- match(names(ldots), c("se", "B", "mix_weights", 
                                     "seed", "control", 
                                     "verbose", "debug"), 0L)
    
    CALL.restr <- c(list(object = object, constraints = constraints, rhs = rhs, 
                         neq = neq), ldots[m.restr > 0L])
    fit.restr <- do.call("restriktor", CALL.restr) 
    
    m.test <- match(names(ldots), c("neq.alt", "boot", "R", "p.distr", 
                                    "seed", "control", 
                                    "verbose"), 0L)
    # also forward the distributional parameters for p.distr (parametric bootstrap)
    p.distr <- ldots$p.distr
    if (is.null(p.distr)) {
      p.distr <- rnorm
    } else if (!is.function(p.distr)) {
      p.distr <- get(p.distr, mode = "function")
    }
    m.distr <- pmatch(names(ldots), setdiff(names(formals(p.distr)), "n"), 
                      nomatch = 0L)
    CALL.test <- c(list(object = fit.restr, type = type), 
                   if (!test.missing) list(test = test),
                   ldots[m.test > 0L | m.distr > 0L])
    do.call("conTest", CALL.test)
  } 
  # else if (inherits(object, "character") && !is.null(constraints)) {
  #   
  #   class(object) <- "conLavaan"
  #   conTestD(object, type = type, ...) 
  #   
  # } 
  else if (inherits(object, c("conTest", "conTestJoint", "conTestLavaan"))) { 
    stop("restriktor ERROR: object is already of class conTest.")
  } else if (inherits(object, c("lm","mlm","rlm","glm"))) {
    stop("restriktor ERROR: no constraints found.")
  } else {
    # do not return NULL silently
    stop("\nrestriktor ERROR: object must be of class restriktor, lm, mlm, rlm ",
         "or glm (found: ", paste(sQuote(class(object), FALSE), collapse = ", "), 
         "). For a lavaan model syntax, see conTestD().", call. = FALSE)
  }
}  


## internal helpers shared by the conTest*() methods ##########################

# merge the control list of the restriktor object with the control list of
# the user: the entries are matched by NAME and those of the user take
# precedence.
con_test_control <- function(control.object = NULL, control = NULL) {
  if (is.null(control.object)) {
    control.object <- list()
  }
  if (is.null(control)) {
    return(as.list(control.object))
  }
  if (!is.list(control) || (length(control) > 0L && 
                            (is.null(names(control)) || any(names(control) == "")))) {
    stop("\nrestriktor ERROR: control must be a named list.", call. = FALSE)
  }
  utils::modifyList(as.list(control.object), control)
}


# check the 'boot' argument; "residual" is an alias for "model.based".
con_test_boot <- function(boot = "no") {
  if (is.null(boot) || !is.character(boot) || length(boot) != 1L || is.na(boot) ||
      !(boot %in% c("no", "residual", "model.based", "parametric"))) {
    stop("\nrestriktor ERROR: boot method unknown. Choose from \"no\", ",
         "\"parametric\" or \"model.based\" (alias \"residual\").", call. = FALSE)
  }
  if (boot == "residual") {
    boot <- "model.based"
  }
  boot
}


# warn about arguments in '...' that are not used by the conTest*() functions
# (e.g., a misspelled argument name). Known are the arguments of the test
# functions, the distributional parameters of p.distr and 'extra'.
con_test_check_dots <- function(ldots, extra = character(0)) {
  if (length(ldots) == 0L) {
    return(invisible(logical(0)))
  }
  nms <- names(ldots)
  if (is.null(nms)) {
    nms <- rep("", length(ldots))
  }
  known <- c("neq.alt", "boot", "R", "p.distr", "seed", "verbose", "control", 
             extra)
  # distributional parameters of p.distr (partial matching is allowed)
  p.distr <- ldots$p.distr
  if (is.null(p.distr)) {
    p.distr <- rnorm
  } else if (!is.function(p.distr)) {
    p.distr <- tryCatch(get(p.distr, mode = "function"), 
                        error = function(e) NULL)
  }
  pnames <- if (is.function(p.distr)) {
    setdiff(names(formals(p.distr)), c("n", "...")) 
  } else {
    character(0)
  }
  ok <- nms %in% known | 
    (nms != "" & pmatch(nms, pnames, nomatch = 0L, duplicates.ok = TRUE) > 0L)
  # p.distr with a '...' argument accepts any named argument
  if (is.function(p.distr) && "..." %in% names(formals(p.distr))) {
    ok <- ok | nms != ""
  }
  if (any(!ok)) {
    unknown <- ifelse(nms[!ok] == "", "(unnamed)", sQuote(nms[!ok], FALSE))
    warning("\nrestriktor WARNING: unknown argument(s) ", 
            paste(unique(unknown), collapse = ", "), " ignored.", call. = FALSE)
  }
  # TRUE for the known arguments
  invisible(ok)
}


# check the number of bootstrap draws
con_test_check_R <- function(R) {
  if (!is.numeric(R) || length(R) != 1L || is.na(R) || !is.finite(R) || 
      R < 1 || abs(R - round(R)) > 0) {
    stop("\nrestriktor ERROR: R (the number of bootstrap draws) must be a ",
         "single positive whole number.", call. = FALSE)
  }
  invisible(TRUE)
}


# check the number of equality restrictions that are maintained under the
# alternative hypothesis (hypothesis test type B only).
con_test_check_neq_alt <- function(neq.alt, meq) {
  if (!is.numeric(neq.alt) || length(neq.alt) != 1L || is.na(neq.alt) ||
      neq.alt < 0 || abs(neq.alt - round(neq.alt)) > 0) {
    stop("\nrestriktor ERROR: neq.alt must be a single non-negative whole number.",
         call. = FALSE)
  }
  if (neq.alt > meq) {
    stop("\nrestriktor ERROR: neq.alt must not be larger than neq.", call. = FALSE)
  }
  invisible(TRUE)
}


# constraints of the null hypothesis of the global test: all regression
# coefficients (except the intercept) are equal to zero, or, for a model 
# without an intercept, equal to each other. The rows that are already implied 
# by the equality version of the user constraints are removed. If nothing is
# left, the global test equals the type A test (type = "A" with the attribute 
# type.org = "global").
con_test_global <- function(Amat, bvec, p, intercept, tol, nresp = 1L) {
  type <- "global"
  # number of parameters per response (multivariate linear model: nresp > 1)
  pk <- p / nresp
  if (intercept) { 
    AmatG <- cbind(rep(0, (pk - 1)), diag(rep(1, pk - 1))) 
  } else {
    AmatG <- diag(1, pk)
    for (i in seq_len(pk)[-1L]) {
      AmatG[i, i - 1] <- -1
    }
    AmatG <- AmatG[-1, , drop = FALSE]
  }
  if (nresp > 1L) {
    # the parameter vector stacks the coefficients of the responses; the
    # global null is built per response (every response has its own intercept)
    AmatG <- kronecker(diag(nresp), AmatG)
  }
  # (the projection on the row space of Amat does not depend on the length of
  # the rows; with rows of unit length, ginv() does not treat a restriction 
  # with small coefficients as numerically zero next to a restriction with 
  # very large coefficients, e.g., '1e6 * x1 > x2' for a rescaled predictor)
  Amat.n <- as.matrix(Amat)
  rnorm.A <- sqrt(rowSums(Amat.n^2))
  rnorm.A[!is.finite(rnorm.A) | rnorm.A == 0] <- 1
  Amat.n <- Amat.n / rnorm.A
  AmatX <- AmatG %*% (diag(rep(1, p)) - t(Amat.n) %*%            
                        MASS::ginv(Amat.n %*% t(Amat.n)) %*% Amat.n)
  
  if (all(abs(AmatX) < tol)) { 
    type <- "A"
    attr(type, "type.org") <- "global"
  } else {
    # remove all rows with only zeros
    AmatX  <- AmatX[!rowSums(abs(AmatX) < tol) == p,, drop = FALSE]
    rAmatX <- GaussianElimination(t(AmatX), tol = tol)
    AmatX  <- AmatX[rAmatX$pivot,, drop = FALSE]
  }
  AmatG <- rbind(AmatX, Amat)
  bvecG <- c(rep(0, nrow(AmatX)), bvec)
  attr(Amat, "Amat.global") <- AmatG
  attr(bvec, "bvec.global") <- bvecG
  
  list(type = type, Amat = Amat, bvec = bvec, AmatG = AmatG, bvecG = bvecG)
}


# rank of the equality restrictions
con_test_rank_meq <- function(Amat, meq) {
  if (meq == 0L) {
    return(0L)
  }
  con_rank_Amat(Amat[seq_len(meq), , drop = FALSE])
}
