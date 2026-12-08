# refit the model on a (resampled) model frame. The columns of a model frame
# hold the evaluated variables (e.g. 'log(y)', 'I(x^2)', '(weights)'), so the
# original formula cannot be re-evaluated on it: the formula is rebuilt with
# the column names as (back-quoted) variable names.
con_boot_refit <- function(z, DATA) {
  tt <- terms(z)
  # (back-quoted; a back quote inside a name, e.g. log(`my var`), is escaped)
  bq <- function(v) paste0("`", gsub("`", "\\`", v, fixed = TRUE), "`")
  vars <- vapply(as.list(attr(tt, "variables"))[-1L],
                 function(v) paste(deparse(v, width.cutoff = 500L,
                                           backtick = !is.symbol(v) && is.language(v)),
                                   collapse = " "),
                 character(1))
  fac <- attr(tt, "factors")
  tl <- character(0)
  if (length(fac)) {
    tl <- apply(fac, 2L, function(col) paste(bq(vars[col > 0]), collapse = ":"))
  }
  off <- attr(tt, "offset")
  if (length(off)) {
    tl <- c(tl, paste0("offset(", bq(vars[off]), ")"))
  }
  rhs <- paste(c(if (attr(tt, "intercept")) "1" else "0", tl), collapse = " + ")
  env <- environment(formula(z))
  form <- as.formula(paste(bq(vars[attr(tt, "response")]), "~", rhs), env = env)
  cl <- getCall(z)
  cl$formula <- form
  cl$data <- DATA
  cl$subset <- NULL
  if ("(weights)" %in% names(DATA)) cl$weights <- as.name("(weights)")
  if ("(offset)"  %in% names(DATA)) cl$offset  <- as.name("(offset)")
  eval(cl, env)
}


con_boot_lm <- function(object, B = 999, fixed = FALSE, Amat,
                        bvec, meq, se = "none", mix_weights = "none") {

  DATA <- as.data.frame(object$model)
  # refit-able on a parallel worker as well (see con_freeze_call())
  object <- con_freeze_call(object)
  if (!fixed) { 
    # standard bootstrap
    # parallel according to the active future plan (see con_boot_future())
    bootout <- con_boot_future(DATA, con_boot_data, R = B, object = object, 
                    constraints = Amat, rhs = bvec, neq = meq, 
                    se = "none", mix_weights = "none")
  } else { 
    # model based bootstrap
    res <- object$residuals
    fit <- object$fitted.values
    bootout <- con_boot_future(data.frame(DATA, fit = fit, res = res, check.names = FALSE), 
                    con_boot_fixed, R = B, object = object, 
                    constraints = Amat, rhs = bvec, neq = meq, 
                    se = "none", mix_weights = "none")
  }
  
  bootout
}
