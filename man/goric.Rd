\name{goric}
\alias{goric}
\alias{goric.default}
\alias{goric.lm}
\alias{goric.numeric}
\alias{goric.lavaan}
\alias{goric.CTmeta}
\alias{goric.rma}
\alias{goric.ELR}
\alias{goric.effectlite}
\alias{print.con_goric}
\alias{summary.con_goric}
\alias{coef.con_goric}


\title{Generalized Order-Restricted Information Criterion (Approximation) Weights}
\description{The \code{goric} function computes GORIC(A) weights, which are
comparable to the Akaike weights.
}

\usage{goric(object, ...)

\method{goric}{default}(object, ..., hypotheses = NULL,
      comparison = NULL, type = "goric",
      VCOV = NULL, sample_nobs = NULL,
      penalty_factor = 2, Heq = FALSE,
      add_Hc = NULL, check_add_Hc = TRUE,
      priorICweights = NULL, nr_nuis_param = NULL, posthoc = TRUE,
      CI = FALSE, CI_level = 0.95, CI_B = 1000L,
      control = list(), debug = FALSE)

\method{goric}{lm}(object, ..., hypotheses = NULL,
      comparison = NULL, type = "goric",
      missing = "none", auxiliary = c(), emControl = list(),
      debug = FALSE)

\method{goric}{numeric}(object, ..., hypotheses = NULL,
      comparison = NULL, type = "gorica",
      VCOV = NULL, sample_nobs = NULL,
      debug = FALSE)

\method{goric}{lavaan}(object, ..., hypotheses = NULL,
      comparison = NULL, type = "gorica",
      standardized = FALSE, debug = FALSE)

\method{goric}{CTmeta}(object, ..., hypotheses = NULL,
      comparison = NULL, type = "gorica",
      sample_nobs = NULL, debug = FALSE)

\method{goric}{rma}(object, ..., hypotheses = NULL,
      comparison = NULL, type = "gorica",
      VCOV = NULL, sample_nobs = NULL,
      debug = FALSE)

\method{goric}{effectlite}(object, ..., hypotheses = NULL,
      comparison = NULL, type = "gorica",
      sample_nobs = NULL, debug = FALSE)


\method{print}{con_goric}(x, digits = max(3, getOption("digits") - 4), \dots)

\method{summary}{con_goric}(object, brief = TRUE, digits = max(3, getOption("digits") - 4), \dots)

\method{coef}{con_goric}(object, \dots)
}

\arguments{
  \item{object}{an object containing the outcome of an unconstrained statistical analysis.
  Currently, the following objects can be processed:
  \itemize{
    \item a fitted unconstrained object of class \code{aov}, \code{lm}, \code{glm}, \code{rlm} or \code{mlm}.
    \item a numeric (named) vector containing the unconstrained estimates resulting from any
    statistical analysis.
    \item a fitted object of class \code{lavaan}. See examples on how to specify the hypotheses: 
    using the labels of the parameters (e.g., \code{a} in \code{y ~ a*x1}), the names of 
    defined parameters (\code{:=}), or, for parameters without a label, lavaan's own names 
    (e.g., \code{y~x1}, \code{f1=~x2}, \code{x1~~x2}, \code{y~1}, with \code{.g2} etc. 
    added for the second and further groups, as in \code{coef()}), or the corresponding 
    names in restriktor (\code{y.on.x1}, \code{f1.by.x2}, \code{x1.with.x2}, \code{y.int}). 
    lavaan's own names can be used exactly as lavaan writes them, with or without spaces 
    around the operator (e.g., \code{y~x1} or \code{y ~ x1}, and \code{y~x1:x2} for an 
    interaction); in the names in restriktor, any ':' is replaced by '.' (e.g., 
    \code{y.on.x1.x2}). The available names are listed in the error message when an 
    unknown name is used.
    \item a fitted object of class \code{CTmeta}.
    \item a fitted object of class \code{rma}.
    \item a fitted object of class \code{nlmerMod}.
    \item a fitted object of class \code{glmerMod}.
    \item a fitted object of class \code{lmerMod}.
    \item a fitted object of class \code{effectlite} (from the EffectLiteR package). The 
    hypotheses are specified using the effectlite parameter names (e.g., \code{adjmean0}). 
    For a tutorial, see 'Tutorial_GORICA_restriktor_EffectLiteR' (html and pdf) and the 
    example R code in the folder 'GORICA for EffectLiteR' on 
    \url{https://github.com/rebeccakuiper/Tutorials}.
  }
  }

  \item{x}{an object of class \code{con_goric}.}

  \item{\ldots}{this depends on the class of the object. If object is of class
  \code{lavaan}, the standardized or unstandardized vcov can be used, using
  setting \code{standardized = TRUE}. See details for more information.

  \emph{Options for calculating the chi-bar-square weights:}

  Parameters passed to the truncated multivariate normal distribution. By default,
  restriktor (i.e. \code{con_weights_boot} function) uses no truncation points
  for calculating the chi-bar-square weights, which renders to the multivariate
  normal distribution. See the manual page of the \code{rtmvnorm} function from
  the \pkg{rtmvnorm} to see how to specify a truncated mvnorm distribution and
  the possible arguments.}

  \item{hypotheses}{a named list; Please note that the hypotheses argument in the given
  context serves the same purpose as the constraints argument utilized in the
  restriktor function. The distinction between them is solely semantic.
  The names \code{Heq}, \code{complement}, and \code{unconstrained} (and, when 
  \code{add_Hc} is used, \code{Complement of <name>}) cannot be used as names of the 
  hypotheses, since these are the names of the hypotheses that \code{goric} adds to the set. 
  Restrictions that cannot hold simultaneously (e.g., \code{"x1 == 0; x1 > 1"}) give an error.

  There are two ways to constrain parameters.
  First, the hypothesis syntax consists of one or more text-based
  descriptions, where the syntax can be specified as a literal
  string enclosed by single quotes. Only the names of \code{coef(model)} or
  \code{names(vector)} can be used as names. See details for more information.
  For objects of class "mlm", the parameter names are those of the row names
  of \code{vcov(model)} with ':' replaced by '.' (e.g., \code{y1.x1} for
  predictor \code{x1} of response \code{y1}).
  Hypotheses can also be specified in terms of an effect size like Cohen's d,
  using \code{sd}: for example, \code{'g2 - g1 > 0.2*sd'} denotes that the
  difference between the means of groups 2 and 1 is at least small (i.e., 
  (mu2 - mu1)/sd is at least 0.2). Then, \code{sd} is replaced by the residual 
  standard deviation of the fitted model (\code{sigma(model)}), which, in an 
  ANOVA model, is the pooled within-group standard deviation used in Cohen's d
  (with covariates, it is the residual standard deviation given the covariates).
  For an mlm, use \code{sd.<outcome>} (e.g., \code{sd.y1}); using \code{sd} for an mlm
  gives an error that lists these names. It is checked that \code{sd} is used as an 
  effect-size cut-off: a number times \code{sd} (e.g., \code{0.2*sd} or \code{sd/2}) or a 
  difference divided by \code{sd} (e.g., \code{'(g2 - g1)/sd > 0.2'}); a constraint without 
  parameters (e.g., \code{'sd > 2'}) or with \code{sd} times (or divided by) a parameter 
  (e.g., \code{'g2 - g1 > sd*g3'}) gives an error. This is available for
  fitted objects of class lm, aov, mlm, rlm, and glm with family gaussian; with 
  estimates as input, the value of the standard deviation can be used directly 
  (e.g., \code{'g2 - g1 > 0.2*1.5'}).
  For an mlm with q response variables, the GORIC(C) penalty counts the
  q(q+1)/2 parameters of the residual covariance matrix (instead of 1 variance
  parameter), and the GORICC uses the small sample correction of Bedrick and
  Tsai (1994, Biometrics, 50, 226-231); the GORICA(C) does not count these
  (nuisance) parameters.
  For objects of class "lm" (incl. "aov" and "glm"), the group means
  (e.g., \code{mu_12}) can also be used in the hypotheses, also when the
  model contains an intercept and/or multiple factors; their definitions in
  terms of the parameters are added automatically. Use
  \code{\link{group_means}(model)} to see the notation of these group means.

  Second, the hypothesis syntax consists of a matrix \eqn{R} (or a vector in
  case of one constraint) and defines the left-hand side of the constraint
  \eqn{R\theta \ge rhs}, where each row represents one constraint. The number of
  columns needs to correspond to the number of parameters estimated (\eqn{\theta})
  by model. The rows should be linear independent, otherwise the function gives an
  error. For more information about constructing the matrix \eqn{R} and \eqn{rhs}
  see details.}

  \item{comparison}{The default behavior depends on the number of user-specified
  order-restricted hypotheses. If a single hypothesis is specified, it is compared
  against its complement by default. When multiple order-restricted hypotheses are
  specified, the unconstrained model is added as a safeguard to the set of hypotheses.

  These default settings can be overridden. Use "\code{unconstrained}" to include
  the unconstrained model in the set of models. Use "\code{complement}" to compare
  the order-restricted object against its complement; note that the complement can
  only be computed for one model/hypothesis at a time for now. If "\code{none}"
  is chosen, the model is compared only against those provided by the user.}

  \item{type}{if \code{"goric"}, the generalized order-restricted
  information criterion value is computed.
  If \code{"gorica"}, a proxy for the log-likihood is calculated by assuming that
  the parameter estimates (of interest) are multivariate normally distributed.
  Then, either the unbiased covariance matrix of the estimates (based on 'N'; e.g., for an lm object) is used
  or the biased one obtained via the vcov function (e.g., for a \code{lavaan} object).
  In the latter case, a corresponding message will be printed.
  If \code{"goricc"} or \code{"goricac"},
  then the small-sample-size correction is applied.
  
  The penalties are (with \eqn{N} the sample size, \eqn{l} the number of
  free parameters in the estimate vector, averaged over with the level
  probabilities \eqn{LP_l}, \eqn{d} the number of nuisance parameters,
  i.e., parameters of the model that are not in the estimate vector, and
  \eqn{K_l = l + d}):
  GORIC: \eqn{\sum_l LP_l K_l}; 
  GORICC: \eqn{\sum_l LP_l N K_l / (N - K_l - 1)};
  GORICA: \eqn{\sum_l LP_l l};
  GORICAC: \eqn{\sum_l LP_l [N K_l / (N - K_l - 1) - d]}.
  So, the GORICA(C) penalty is the GORIC(C) penalty minus \eqn{d}: the
  nuisance parameters do not count (asymptotically), but they do affect the
  small-sample correction. For a (univariate) regression model, \eqn{d = 1}
  (the residual variance), giving the GORICC term \eqn{N (l + 1) / (N - l - 2)};
  for a binomial or poisson glm, \eqn{d = 0}. For a multivariate regression
  (mlm) with \eqn{q} response variables, \eqn{d = q(q+1)/2} (the residual
  covariance matrix) and \eqn{N - K_l - 1} is replaced by
  \eqn{N - l/q - q - 1} (Bedrick and Tsai, 1994, Biometrics, 50, 226-231).}

  \item{VCOV}{variance-covariance matrix. Only needed if object is of class 'numeric' (and, therefore,
  \code{type = "gorica"} or \code{type = "goricac"}).
  For many fit objects, one can use the function vcov() to obtain the VCOV.
  This renders the (biased) restricted sample covariance matrix and not the unbiased sample covariance matrix (based on 'N').
  To obtain the unbiased one, one should make an adjustment based on samples size and the rank of the model (i.e., number of predictors including intercept);
  as shown in an example below.
  }

  \item{sample_nobs}{the number of observations, only needed if \code{type = "goricac"}. Note that,
  for many fit objects and/or if \code{type = "goricc"},
  the number of observations are inherited from the fitted object.
  In case a vector is given, it is assumed that those are group sizes;
  then, their sum is used as the number of observations.}

  \item{nr_nuis_param}{the number of nuisance parameters, that is, the number
  of parameters in the model that are not in the estimate vector (e.g., the
  residual variance, other variance components, or regression coefficients
  that are not included in the estimate vector). Only used if
  \code{type = "goricac"} (see \code{type} for the penalty), and then needed
  if the input consists of estimates and their covariance matrix. For a fitted
  model object, it is derived from the model (lm, mlm, glm: the (co)variance or
  dispersion parameters; lmerMod, nlmerMod, glmerMod: the variance components
  (and residual variance or dispersion); rma.uni: tau^2; lavaan: the free
  parameters not involved in the hypotheses); for other objects (e.g., rma.mv,
  CTmeta, effectlite), it must be specified.}

  \item{penalty_factor}{The penalty factor adjusts the penalty in the GORIC(A) formula
  (GORIC(A) = -2 x log-likelihood + penalty_factor x penalty).
  By default, GORIC(A) uses a penalty factor of 2, but penalty factor allows this
  to be customized. Higher values of penalty factor place a stronger emphasis on
  model simplicity, helping to prevent overfitting by penalizing complex models
  more heavily.}

  \item{Heq}{If \code{TRUE}, the null hypothesis is added to the set of models.
  This means that all inequality constraints are replaced with equality constraints,
  effectively testing the hypothesis that the parameters satisfy exact equality
  rather than inequality. Defaults to \code{FALSE}. 
  It is only possible for one order-restricted hypothesis which is compared to its 
  complement; the hypothesis can be specified as text or as a constraint matrix. 
  If the hypothesis contains no inequality restrictions, \code{Heq} is ignored (with a message). 
  If the hypothesis contains a range restriction (e.g., \code{"x1 > 0; x1 < 2"}), 
  there is no equality version and an error is given.}

  \item{add_Hc}{\code{NULL} (default), or a number or name denoting one of the specified 
  (order-restricted) hypotheses, the reference hypothesis. If specified, the hypotheses are 
  evaluated against each other (i.e., as with \code{comparison = "none"}) and, in addition, 
  the complement of the reference hypothesis is added to the set, in place of the usual 
  unconstrained (failsafe) hypothesis. The output then contains one extra row, the complement 
  of the reference hypothesis. This requires at least two specified hypotheses (for one 
  hypothesis, use \code{comparison = "complement"}). It is only meaningful when all other 
  specified hypotheses are nested within (i.e., subsets of) the reference hypothesis: the 
  complement of the reference hypothesis is then also the complement of the whole set. 
  This is checked (best effort), and a warning is given when it cannot be confirmed 
  (see also \code{check_add_Hc}). If \code{priorICweights} are specified, they refer to this 
  final set of hypotheses (i.e., the specified hypotheses and the complement). 
  See the examples.}

  \item{check_add_Hc}{logical; if \code{TRUE} (default), it is checked (best effort) whether 
  the other specified hypotheses are nested within the reference hypothesis in \code{add_Hc}, 
  with a warning if this cannot be confirmed. It is set to \code{FALSE} only internally 
  (e.g., by \code{\link{benchmark}}), where the check was already done for the original 
  object (the check depends only on the hypotheses, not on the estimates); 
  users should keep the default.}

  \item{posthoc}{logical; if \code{TRUE} (default), a post-hoc analysis is performed in which
  the best hypothesis in the set (i.e., the one with the highest GORIC(A) weight) is also
  evaluated against its complement, via \code{\link{goric_posthoc}}. This gives the ratio of
  GORIC(A) weights of the best hypothesis versus its complement and the conditional error
  probability (the GORIC(A) weight of the complement). By default, this is only done when
  there is more than one specified hypothesis and one of these is the best (so, not the
  unconstrained hypothesis, a complement, or Heq); otherwise, it is skipped without a message.
  When \code{posthoc = TRUE} is specified explicitly, it is also done for a single specified
  hypothesis (if it is the best and is not already compared to its complement), and the
  reason is reported when it is not applicable. The result is stored in \code{$posthoc}; 
  \code{print()} and \code{summary()} refer to it (in the section 'Additional information'), 
  and \code{print(<goric object>$posthoc)} shows its results (values, weights, and conclusion). Since the hypothesis is selected based on the
  data, this is exploratory information (e.g., for future research). Use
  \code{posthoc = FALSE} to switch it off, for example, in simulations (it requires an
  additional analysis). The same analysis can be performed afterwards with
  \code{goric_posthoc(<goric object>)}.}

  \item{priorICweights}{vector of prior IC weights, which represent the prior belief for the specified hypotheses.
  By default, equal prior IC weights are used (i.e., 1/(#hypotheses)).
  The values are used in the order of the hypotheses in the output. Alternatively, a named vector 
  can be used, e.g., \code{c(H2 = .9, H1 = .1)}; then, the names determine to which hypothesis each value 
  belongs (the names should be exactly those of the hypotheses in the set, where the failsafe 
  hypothesis can be called \code{complement} or \code{unconstrained}). 
  A prior IC weight of 0 results in an IC weight of 0. 
  A matrix (or data frame) with one row or one column is used as a vector.
  In case the prior IC weights do not sum to 1, they will be rescaled such that they do;
  the prior IC weights thus reflect the relative a priori likeliness of the hypotheses, and can be seen as
  prior model 'probabilities'/likeliness.
  Notably, the priorICweights will be used in the determining the (ratios of) IC weights;
  so, not in the other output, like the IC values but also not the log likelihood weights or penalty weights.
  When the prior IC weights are unequal (i.e., specified by the user), they are shown in the print and 
  summary output as an extra column (e.g., \code{prior.goric.weights} or \code{prior.gorica.weights}) right 
  before the IC weights. When CIs are 
  computed (\code{CI = TRUE}), the CIs of the IC weights and their ratios include the prior IC weights, 
  those of the IC values do not; hence, conclusions based on these CIs may differ.}

  \item{missing}{the default setting for objects of class "lm" is \code{"none"}
  (listwise deletion): all cases with missing values are removed from the data
  before the analysis. This is only valid if the data are missing completely at
  random (MCAR). The alternative is \code{missing = "fiml"}: the model
  parameters are then estimated by full information maximum likelihood, which
  is valid if the data are missing at random (MAR). All variables are assumed
  to be jointly normal. The restriktor objects underlying the GORIC values are
  fitted with order-restricted FIML (an ECM algorithm), so both the
  log-likelihood based GORIC(C) and the GORICA(C) are available.}

  \item{auxiliary}{Vector with variable names. Auxiliary variables are
  (numeric) variables that are not part of the target model, but that are
  correlated with the model variables and/or their missingness. Including them
  improves the missing-data handling (the saturated-correlates approach); the
  target model itself is unchanged. Only used when \code{missing = "fiml"}.}

  \item{emControl}{a named list of control arguments for the EM/ECM algorithm
  used when \code{missing = "fiml"}: \code{max.iter} (default 5000) and
  \code{tol} (default 1e-09), the convergence tolerance for the relative
  parameter change.}

  \item{standardized}{if TRUE, standardized parameter estimates are used.
    Only used for objects of class \code{lavaan}. Parameters that share a 
    label in the lavaan model (e.g., \code{a} in \code{y ~ a*x1 + a*x2}) are
    equal in the unstandardized solution, but their standardized estimates 
    generally differ. With \code{standardized = TRUE}, all of these 
    standardized estimates are then used, each with its own name (here, 
    \code{y.on.x1} and \code{y.on.x2}, or \code{y~x1} and \code{y~x2}), and 
    the shared label cannot be used in the hypotheses. Note that their ratio 
    can be fixed (e.g., for exogenous observed predictors with 
    \code{fixed.x = TRUE} in lavaan); then, they cannot be evaluated jointly, 
    unless the lavaan model is fitted with \code{fixed.x = FALSE}.}

  \item{digits}{the number of significant digits to use when printing.}

  \item{CI}{if \code{TRUE}, confidence intervals (CIs) are computed for
  the GORIC(A) values, the GORIC(A) weights, and the ratios of GORIC(A) weights,
  using \code{\link{goric_CI}} with its recommended method (\code{method = "invert"}:
  inversion CIs where these apply, and parametric-bootstrap percentile CIs
  otherwise). They are printed as extra columns (lower and upper bound) in the
  results and, for the ratios of weights, in the conclusion. Defaults to
  \code{FALSE}; the CIs can also be computed afterwards with \code{goric_CI(object)}, see \code{\link{goric_CI}} for
  other options. The state of the random number generator is the same afterwards as
  without the CIs.}

  \item{CI_level}{the confidence level of the CIs (default 0.95).}

  \item{CI_B}{the number of draws used for the CIs (default 1000); a larger
  value reduces the Monte Carlo variability of the bounds, especially of the
  upper bounds of large ratios of weights.}

  \item{debug}{if TRUE, debugging information is printed out.}

  Control options for calculating the chi-bar-square weights:
  \item{control}{
    \itemize{
      \item \code{chunk_size} integer; the chi-bar-square weights are computed for samples
      of size \code{chunk_size = 5000L}. This process is repeated iteratively until the
      weights converges (see \code{convergenge_crit}) or the maximum is reached, i.e.,
      \code{mix_weights_bootstrap_limit}.

      \item \code{mix_weights_bootstrap_limit} integer; maximum number of bootstrap draws.
      The default value is set to 1e5.

      \item \code{convergence_crit} the target Monte Carlo precision of the
      chi-bar-square weights: sampling stops once the 95\% confidence
      half-width of every weight is below this value. Default is 5e-03.
    }
  }
  \item{brief}{if TRUE, a short overview is printed.}
}

\details{The GORIC(A) can be used to evaluate theory-based, informative hypotheses,
  that is, quantify the relative support of theory-based, informative hypotheses.
  The GORIC(A) values themselves are not interpretable and
  the interest lie in their differences. The GORIC(A) weights reflect
  the support of each hypothesis in the set. To compare two hypotheses
  (and not one to the whole set), one can examine the ratio of the
  two corresponding GORIC(A) weights. To avoid selecting a weakly supported
  hypothesis as the best one, the unconstrained hypothesis is usually
  included as safeguard.

  In case of one order-constrained hypothesis, say H1, the complement
  Hc can be used as competing hypothesis. The complement is defined
  as 'Hc: not H1'.

  The hypothesis syntax can be parsed via the hypotheses argument.
  If the object is an unconstrained model of class
  \code{aov}, \code{lm}, \code{glm}, \code{rlm}, or \code{mlm},
  then the hypotheses can be specified in two ways, see \code{\link{restriktor}}. Note
  that if the hypotheses are written in matrix notation, then the hypotheses
  for each model/hypothesis is put in a named list with specific names constraints, rhs,
  and neq. For example with three parameters x1, x2, x3, and x1 > 0:
  list(model1 = list(constraints = rbind(c(1, 0, 0)), rhs = 0, neq = 0))). The \code{rhs}
  and \code{neq} are not required if they are equal to 0. If \code{type = "gorica"},
  then the object might be a (named) numeric vector. The hypotheses can again be
  specified in two ways, see \code{\link{restriktor}}. For examples, see below.

  To determine the penalty term values, the chi-bar-square weights (a.k.a. level
  probabilities) must be computed. If \code{mix_weights = "pmvnorm"} (default),
  the chi-bar-square weights are computed based on the multivariate normal distribution
  function with additional Monte Carlo steps. If \code{mix_weights = "boot"}, the
  chi-bar-square weights are computed using parametric bootstrapping (see \code{\link{restriktor}}).

  For \code{mix_weights = "pmvnorm"} with about ten or more (in)equality
  constraints, the computation can be sped up by enabling a parallel
  \code{future} plan, e.g., \code{future::plan(multisession, workers = 4)}
  (on Linux/macOS \code{future::plan(multicore, workers = 4)} is more
  efficient). With the default sequential plan the results are unchanged;
  under a parallel plan the results are reproducible for a given seed and
  differ from the sequential results only within the Monte Carlo error of
  the multivariate normal probabilities.


  The \code{missing = "fiml"} approach estimates the joint distribution of the
  response and the predictors (plus any auxiliary variables) under a
  multivariate normal model, using an EM algorithm for the saturated model.
  The unrestricted regression estimates and their covariance matrix follow
  directly from the saturated estimates (with standard errors based on the
  observed information matrix); the order-restricted estimates are computed by
  maximizing the observed-data log-likelihood under the constraints with an
  ECM algorithm. This is valid when the data are missing at random (MAR) and
  the joint normality assumption is reasonable. Factor variables are
  dummy-coded and treated as jointly normal with the other variables, which is
  a common pragmatic strategy (the dummy variables are not rounded or
  re-categorized). Interaction terms are treated as just another variable.
  Note that models with weights or an offset, and models without an intercept,
  are not supported with \code{missing = "fiml"}.

  ### Note on not full row-rank ###

  If the restriction matrix is not of full row-rank, this means one of the following:
  \itemize{
   \item There is at least one redundant restriction specified in the hypothesis. Then, either
    \itemize{
      \item Leave the redundant one out, or
      \item Use another (more time-consuming) way of obtaining the level probabilities
      for the penalty term (goric function does this by default): Bootstrapping, as discussed above.
      }
   \item There is at least one range restriction (e.g., -2 < group1 < 2).
         Such a restriction can be evaluated but there is a sensitivity (of a scaling
         factor in the covariance matrix, like with a prior in a Bayes factor) which
         currently cannot be checked for.
   \item There is at least one conflicting restriction (e.g., 2 < group1 < -2).
  }
    Such a restriction can evidently never hold and is thus impossible to evaluate.
    To prevent this type of error delete the one that is incorrect.
}

\value{The function returns an object of class \code{con_goric}, for
which print, summary and coef methods are available. The object contains,
among other things, a dataframe (\code{$result}) with the log-likelihood,
penalty term, GORIC(A) values and the GORIC(A) weights, and a matrix
(\code{$ratio.gw}) with the relative GORIC(A) weights. In this matrix (and in 
\code{$ratio.lw} and \code{$ratio.pw}), the row of the best hypothesis is labelled 
with \code{" (best)"}; a row can be selected with or without that label, e.g., 
both \code{$ratio.gw["H1 (best)", ]} and \code{$ratio.gw["H1", ]} work.
If \code{CI = TRUE}, it also contains
\code{$IC.CI} and \code{$weights.CI} (matrices with the lower and upper bound
of the CIs for the GORIC(A) values and weights, one row per hypothesis),
\code{$ratio.gw.lower} and \code{$ratio.gw.upper} (the lower and upper bounds
of the CIs for the ratios of weights, in the same layout as \code{$ratio.gw}),
\code{$CI_methods} (a description of the CI method used for the GORIC(A)
values, the GORIC(A) weights, and the ratios of GORIC(A) weights), and
\code{$CI} (the full \code{\link{goric_CI}} object, including the CIs for
the differences in GORIC(A) values and the method used per CI).
If a post-hoc analysis is performed (see \code{posthoc}), it also contains \code{$posthoc}, an object of class
\code{goric_posthoc} (see \code{\link{goric_posthoc}}).
The output of \code{print()} consists of the results (values and weights), the 
conclusion, and, after a line with three dashes, the section 'Additional 
information' with notes and tips (e.g., on the interpretation and on the 
\code{benchmark()} function), a reference to the results of the post-hoc 
analysis (if performed), and the warnings and messages that were given when 
running \code{goric()}. These are stored in \code{$run_messages} and 
\code{$run_warnings}; \code{print()} and \code{summary()} repeat the warnings 
and say how the messages can be seen (e.g., via 
\code{cat(fit$run_messages, sep = "\n\n")}, where the name of the goric object 
is filled in when it can be determined).
Long lines of text in the output (e.g., in the conclusion, messages, and 
warnings) are wrapped at 76 characters, such that the output is fully 
visible in, for example, a pdf made from an Rmd file; this width can be 
changed with \code{options(restriktor.linewidth = ...)}, where 
\code{options(restriktor.linewidth = Inf)} switches it off.
}


\references{
Kuiper, R.M., Hoijtink, H., and Silvapulle, M.J. (2011). An Akaike-type
information criterion for model selection under inequality constraints.
\emph{Biometrika}, 98, 2, 495--501.
\doi{10.1093/biomet/asr002}

Vanbrabant, L., Van Loey, N., and Kuiper, R. M. (2020).
Evaluating a Theory-Based Hypothesis Against Its Complement Using an AIC-Type Information Criterion With an Application to Facial Burn Injury.
\emph{Psychological Methods}, 25(2), 129-142.
\doi{10.1037/met0000238}

Arbuckle, J. L. (1996). Full information estimation in the presence of
incomplete data. In G. A. Marcoulides and R. E. Schumacker (Eds.),
\emph{Advanced structural equation modeling: Issues and techniques}
(pp. 243-277). Mahwah, NJ: Erlbaum.

Graham, J. W. (2003). Adding missing-data-relevant variables to FIML-based
structural equation models. \emph{Structural Equation Modeling}, 10(1), 80-100.
\doi{10.1207/S15328007SEM1001_4}
}

\author{Leonard Vanbrabant and Rebecca M. Kuiper}


\examples{
## By following these examples, you can appropriately specify hypotheses based on
## your research questions and analytical framework.

# The hypotheses (i.e., constraints) have to be in a list. It is recommended to name
# each hypothesis in the list. Otherwise the hypotheses are named accordingly 'H1', 'H2', \ldots.
# Another option is to use the \code{llist()} function from the \pkg{Hmisc} package, where.

# text-based syntax (the labels x1, x2, and x2 are the names of coef(model) or names(vector))
h1 <- '(x1, x2, x3) > 0'
h2 <- '(x1, x3) > 0; x2 = 0'
h3 <- 'x1 > 0; x2 < 0; x3 = 0'
hypotheses = list(hypo1 = h1, hypo2 = h2, hypo3 = h3)

# define constraints matrix directly (note that the constraints have to be specified pairwise).
# the element names (i.e., constraints, rhs, neq) must be used.
h1 <- list(constraints = c(0,1,0))
h2 <- list(constraints = rbind(c(0,1,0), c(0,0,1)), rhs = c(0.5, 1), neq = 0)
hypotheses = list(H1 = h1, H2 = h2)

# mixed syntax:
hypotheses = list(Ha = h1, Hb = 'x1 = x2 > x3')

# lavaan object syntax:
# the recommended option for objects of class lavaan is to use labels (here a, b and c)
# to define our hypothesis.
model.lav <- "y ~ 1 + a*x1 + b*x2 + c*x3 + x4"
# fit lavaan model, for example
# library(lavaan)
# fit.lav <- sem(model, data = DATA)
# define hypothesis syntax
hypotheses = list(h1 = 'a > b > c')
# parameters without a label (here, the one of x4) can be used via their 
# lavaan name (or the corresponding name in restriktor):
hypotheses = list(h1 = 'a > y~x4')    # or: 'a > y.on.x4' 

# if needed absolute values can be used.
hypotheses = list(h1 = 'abs(a) > abs(b) > abs(c)')

library(MASS)
## lm
## unrestricted linear model for ages (in months) at which an
## infant starts to walk alone.

# prepare data
DATA <- subset(ZelazoKolb1972, Group != "Control")

# fit unrestricted linear model
fit1.lm <- lm(Age ~ Group, data = DATA)

# some artificial restrictions
H1 <- "GroupPassive > 0; GroupPassive < GroupNo"
H2 <- "GroupPassive > 0; GroupPassive > GroupNo"
H3 <- "GroupPassive = 0; GroupPassive < GroupNo"


# object is of class lm
goric(fit1.lm, hypotheses = list(H1 = H1, H2 = H2, H3 = H3))

# same result, but using the parameter estimates and covariance matrix as input
# Note, that in case of a numeric input only the gorica(c) can be computed.
goric(coef(fit1.lm), VCOV = vcov(fit1.lm), hypotheses = list(H1 = H1, H2 = H2, H3 = H3))


# hypothesis H1 versus the complement (i.e., not H1)
goric(fit1.lm, hypotheses = list(H1 = H1), comparison = "complement")


# Add complement of one of the hypotheses.
# Note: Only meaningfull when that hypothesis encompasses the other specified hypotheses.
goric(fit1.lm, hypotheses = list(H_large = H1, H_equal = H3), add_Hc = "H_large") # or: add_Hc = 1


## GORICA
# generate data
n <- 10
x1 <- rnorm(n)
x2 <- rnorm(n)
y <- 1 + x1 + x2 + rnorm(n)
# fit unconstrained linear model
fit.lm <- lm(y ~ x1 + x2)

# extract unconstrained estimates
est <- coef(fit.lm)
# unconstrained variance-covariance matrix
#biased VCOV
VCOV <- vcov(fit.lm)
#unbiased VCOV
N_min_k <- fit.lm$df.residual
N <- N_min_k + fit.lm$rank
VCOV_unbiased <- vcov(fit.lm) * N_min_k / N

## constraint syntax (character)
h1 <- "x1 > 0"
h2 <- "x1 > 0; x2 > 0"
# use fitted unconstrained linear model
goric(fit.lm, hypotheses = list(h1 = h1, h2 = h2), type = "gorica")
# use unconstrained estimates
# unbiased VCOV - then same result as with fit object above
goric(est, VCOV = VCOV_unbiased, hypotheses = list(h1 = h1, h2 = h2), type = "gorica")
# biased VCOV
goric(est, VCOV = VCOV, hypotheses = list(h1 = h1, h2 = h2), type = "gorica")

## constraint syntax (matrix notation)
h1 <- list(constraints = c(0,1,0))
h2 <- list(constraints = rbind(c(0,1,0), c(0,0,1)), rhs = c(0.5, 1), neq = 0)
goric(fit.lm, hypotheses = list(h1 = h1, h2 = h2), type = "gorica")
goric(est, VCOV = VCOV, hypotheses = list(h1 = h1, h2 = h2), type = "gorica")

}
