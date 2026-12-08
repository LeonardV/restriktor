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


# one bootstrap replicate: refit the model on DATA and compute the restricted
# estimates. A replicate that cannot be fitted (e.g., a resample in which a
# factor level does not occur, so that a coefficient is missing or aliased)
# returns NAs instead of aborting the whole bootstrap; con_boot_lm() reports
# the number of failed replicates.
con_boot_replicate <- function(z, DATA, ldots) {
  p <- length(coef(z))
  out <- tryCatch({
    ldots$object <- con_boot_refit(z, DATA)
    do.call("restriktor", ldots)$b.restr
  }, error = function(e) NULL)
  if (is.null(out) || length(out) != p) {
    out <- rep(NA_real_, p)
  }
  out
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
    # model based bootstrap: the residuals are resampled and added to the
    # fitted values; the design is fixed. The residuals (and not the model
    # frame) are the 'data' of boot(); the model frame, the fitted values and
    # the weights are passed separately ('boot_fixed'), so that they cannot
    # clash with variables in the model (e.g., a predictor called 'fit' or
    # 'res').
    res <- object$residuals
    fit <- object$fitted.values
    # prior weights (not padded with NAs in case of na.action = na.exclude)
    w <- if (inherits(object, "glm")) object$prior.weights else object$weights
    if (!is.null(w) && all(w == 1)) {
      w <- NULL
    }
    if (!is.null(w) && inherits(object, "rlm") &&
        identical(as.character(object$call[["wt.method"]]), "case")) {
      stop("\nrestriktor ERROR: se = \"boot.model.based\" (residual bootstrap) is not ",
           "available for an rlm with case weights (wt.method = \"case\"). ",
           "Use se = \"boot.standard\" instead.", call. = FALSE)
    }
    if (is.null(w)) {
      pos <- rep(TRUE, length(res))
      sqw <- rep(1, length(res))
    } else {
      # weighted fit: Var(e_i) = sigma^2 / w_i, so the weighted residuals
      # sqrt(w_i) * e_i are exchangeable. These are resampled and transformed
      # back: y*_i = fit_i + r*_i / sqrt(w_i). Observations with a zero weight
      # do not contribute to the fit and are left as they are.
      pos <- w > 0
      sqw <- sqrt(w)
    }
    boot_fixed <- list(frame = DATA, fit = fit, sqw = sqw, pos = pos)
    bootout <- con_boot_future(unname(res * sqw)[pos], 
                    con_boot_fixed, R = B, object = object, 
                    constraints = Amat, rhs = bvec, neq = meq, 
                    se = "none", mix_weights = "none", 
                    boot_fixed = boot_fixed)
  }
  
  # failed replicates (see con_boot_replicate())
  nfail <- sum(!stats::complete.cases(bootout$t))
  if (nfail == NROW(bootout$t)) {
    # the error of a replicate on the original data, if it fails as well
    msg <- tryCatch({
      restriktor(con_boot_refit(object, DATA), constraints = Amat, rhs = bvec, 
                 neq = meq, se = "none", mix_weights = "none")
      NULL
    }, error = function(e) conditionMessage(e))
    stop("\nrestriktor ERROR: the model could not be fitted in any of the ", 
         "bootstrap samples; no bootstrap standard errors can be computed.",
         if (!is.null(msg)) paste0(" Error on refitting the model: ", msg),
         call. = FALSE)
  } else if (nfail > 0L) {
    warning("\nrestriktor WARNING: the model could not be fitted in ", nfail, 
            " of the ", NROW(bootout$t), " bootstrap samples (e.g., because a ",
            "factor level does not occur in the resampled data). These ",
            "bootstrap samples are ignored in the standard errors and ",
            "confidence intervals.", call. = FALSE)
  }
  bootout$con_nfail <- nfail
  
  bootout
}
