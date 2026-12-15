conTest_ceq.conMLM <- function(object, test = "LRT", boot = "no", 
                               R = 9999, p.distr = rnorm, 
                               seed = 1234, verbose = FALSE, ...) {
  # the arguments 'parallel', 'ncpus' and 'cl' have been removed: warn and
  # call again without them (see con_parallel.R)
  .mc_par <- con_strip_parallel_args(match.call())
  if (!is.null(.mc_par)) return(eval(.mc_par, parent.frame()))
  
  if (!inherits(object, "conMLM")) {
    stop("object must be of class conMLM.")
  }
  
  test <- tolower(test)
  if (test == "default") {
    test <- "lrt"
  }
  if (test != "lrt") {
    stop("restriktor ERROR: test ", sQuote(test), " unknown. Only LRT available for now.",
         call. = FALSE)
  }
  # check boot method ("residual" is an alias for "model.based")
  boot <- con_test_boot(boot)
  if (boot != "no") {
    stop("restriktor ERROR: bootstrap p-values are not available (yet) for ",
         "multivariate linear models (mlm).", call. = FALSE)
  }
  
  CON  <- object$CON
  CON$Amat <- Amat <- object$constraints
  CON$bvec <- object$rhs
  CON$meq  <- meq <- object$neq
  
  if (nrow(Amat) != meq) {
    stop("test not applicable with inequality constraints.")
  }
  
  OUT <- CON
  OUT$test <- "LRT"
  # log-likelihood of the equality restricted and the unrestricted model
  ll0 <- object$loglik
  ll1 <- loglik_unrestr_lm(object$model.org)
  OUT$Ts <- -2*(ll0 - ll1)
  OUT$df <- con_rank_Amat(Amat)
  OUT$pvalue    <- 1 - pchisq(OUT$Ts, df = OUT$df)
  OUT$b.restr   <- object$b.restr
  OUT$b.unrestr <- object$b.unrestr
  OUT$boot      <- boot
  OUT$R2.org     <- object$R2.org
  OUT$R2.reduced <- object$R2.reduced
  OUT$model.org  <- object$model.org
  
  class(OUT) <- "conTest"
  
  OUT
}
