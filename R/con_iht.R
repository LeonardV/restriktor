# iht() is a wrapper: conTestD() for a lavaan model syntax (argument 'model', 
# a character string) and conTest() for a fitted model (argument 'object').
# The dispatch is based on the argument names; only if neither 'model' nor
# 'object' is named, the first unnamed argument (i.e., the first argument of 
# conTestD() and conTest()) decides.
iht <- function(...) {
  ldots <- list(...)
  if (length(ldots) == 0L) {
    stop("\nrestriktor ERROR: no arguments found. Specify a fitted model ",
         "(object, see ?conTest) or a lavaan model syntax (model, see ",
         "?conTestD).", call. = FALSE)
  }
  nms <- names(ldots)
  if (is.null(nms)) {
    nms <- rep("", length(ldots))
  }
  if ("model" %in% nms) {
    conTestD(...)
  } else if ("object" %in% nms) {
    conTest(...)
  } else {
    idx <- which(nms == "")[1L]
    if (!is.na(idx) && is.character(ldots[[idx]])) {
      conTestD(...)
    } else {
      conTest(...)
    }
  }
}
