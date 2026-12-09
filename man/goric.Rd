\name{goric}
\alias{goric}
\alias{goric.default}
\alias{goric.lm}
\alias{goric.numeric}
\alias{goric.lavaan}
\alias{goric.CTmeta}
\alias{goric.rma}
\alias{goric.lmerMod}
\alias{goric.glmerMod}
\alias{goric.nlmerMod}
\alias{goric.effectlite}
\alias{print.con_goric}
\alias{summary.con_goric}
\alias{coef.con_goric}


\title{Generalized Order-Restricted Information Criterion (Approximation) Weights}
\description{The \code{goric} function evaluates theory-based, informative
hypotheses (i.e., hypotheses with equality and/or inequality restrictions on the
parameters) against each other. It computes the generalized order-restricted
information criterion (GORIC), its approximation (GORICA), and their
small-sample versions (GORICC and GORICAC), together with the corresponding
weights. These GORIC(A) weights quantify the relative support of each hypothesis
in the set and are comparable to the Akaike weights.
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

\method{goric}{lmerMod}(object, ..., hypotheses = NULL,
      comparison = NULL, type = "gorica",
      VCOV = NULL, sample_nobs = NULL,
      debug = FALSE)

\method{goric}{glmerMod}(object, ..., hypotheses = NULL,
      comparison = NULL, type = "gorica",
      VCOV = NULL, sample_nobs = NULL,
      debug = FALSE)

\method{goric}{nlmerMod}(object, ..., hypotheses = NULL,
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
    \item a fitted unconstrained object of class \code{aov}, \code{lm}, \code{glm},
    \code{rlm} or \code{mlm} (a multivariate linear model, e.g.,
    \code{lm(cbind(y1, y2) ~ x)}). For these objects, all four types are available
    (\code{"goric"}, \code{"goricc"}, \code{"gorica"}, and \code{"goricac"}).
    An \code{rlm} object must be fitted with \code{method = "MM"} (Tukey's bisquare
    loss function).
    \item a numeric (named) vector containing the unconstrained estimates resulting from any
    statistical analysis, together with their covariance matrix (\code{VCOV}). Then, only
    the \code{"gorica"} and \code{"goricac"} are available. If the vector has no names, 
    the row names of \code{VCOV} are used or, if these are absent, the names \code{V1}, 
    \code{V2}, \ldots (a message lists the names to use in the hypotheses).
    \item a fitted object of class \code{lavaan}. See examples on how to specify the hypotheses: 
    using the labels of the parameters (e.g., \code{a} in \code{y ~ a*x1}), the names of 
    defined parameters (\code{:=}), or, for parameters without a label, lavaan's own names 
    (e.g., \code{y~x1}, \code{f1=~x2}, \code{x1~~x2}, \code{y~1}, with \code{.g2} etc. 
    added for the second and further groups and \code{.l2} for the second level of a 
    multilevel model, as in \code{coef()}), or the corresponding 
    names in restriktor (\code{y.on.x1}, \code{f1.by.x2}, \code{x1.with.x2}, \code{y.int}). 
    lavaan's own names can be used exactly as lavaan writes them, with or without spaces 
    around the operator (e.g., \code{y~x1} or \code{y ~ x1}, and \code{y~x1:x2} for an 
    interaction); in the names in restriktor, any ':' is replaced by '.' (e.g., 
    \code{y.on.x1.x2}). The available names are listed in the error message when an 
    unknown name is used.
    \item a fitted object of class \code{CTmeta} (from the CTmeta package).
    \item a fitted object of class \code{rma} (\code{rma.uni} or \code{rma.mv}, from the
    \pkg{metafor} package).
    \item a fitted mixed model of class \code{lmerMod}, \code{glmerMod} or
    \code{nlmerMod} (from the \pkg{lme4} package). The hypotheses are about the
    fixed effects, using the names of \code{lme4::fixef(model)}.
    \item a fitted object of class \code{effectlite} (from the EffectLiteR package). The 
    hypotheses are specified using the effectlite parameter names (e.g., \code{adjmean0}). 
    For a tutorial, see 'Tutorial_GORICA_restriktor_EffectLiteR' (html and pdf) and the 
    example R code in the folder 'GORICA for EffectLiteR' on 
    \url{https://github.com/rebeccakuiper/Tutorials}.
    \item a fitted object of class \code{Arima} or \code{arme}; these have their own
    help files, see \code{\link{goric_arima}} and \code{\link{arme}}.
  }
  For the objects other than a fitted \code{aov}, \code{lm}, \code{glm}, \code{rlm}
  or \code{mlm} object, only the \code{"gorica"} and \code{"goricac"} are available
  (the log-likelihood is then approximated using the estimates and their covariance
  matrix); \code{type = "goric"} or \code{"goricc"} is converted, with a message.
  The estimates should be finite numbers (no \code{NA} or \code{Inf}). The results do 
  not depend on the scale of the parameters (e.g., on the unit of measurement of a 
  predictor).
  }

  \item{x}{an object of class \code{con_goric}.}

  \item{\ldots}{this depends on the class of the object. If object is of class
  \code{lavaan}, the standardized or unstandardized vcov can be used, using
  setting \code{standardized = TRUE}. See details for more information.
  All arguments in \ldots must be named; an unknown argument gives an error.
  For a fitted model, the arguments of \code{goric.default} can be used as well 
  (e.g., \code{penalty_factor}, \code{Heq}, \code{add_Hc}, \code{priorICweights}, 
  \code{posthoc}, \code{CI}, and \code{control}; and \code{sample_nobs} for the methods
  that do not have this argument themselves, e.g., for a \code{lavaan} object). 

  \emph{Options for calculating the chi-bar-square weights:}

  \code{mix_weights}: if \code{"pmvnorm"} (default), the chi-bar-square weights
  (a.k.a. level probabilities) are computed based on the multivariate normal
  distribution function with additional Monte Carlo steps; if \code{"boot"},
  they are computed using parametric bootstrapping (see \code{\link{restriktor}}).
  The option \code{mix_weights = "none"} of \code{\link{restriktor}} cannot be used 
  in \code{goric} (it gives an error), since the penalty term values are based on the 
  chi-bar-square weights.
  The accompanying argument \code{seed} is passed on as well. The (maximum)
  number of bootstrap draws for \code{mix_weights = "boot"} is set via
  \code{control = list(mix_weights_bootstrap_limit = ...)}, see below (not via
  \code{B}). For a fitted \code{lm}-type object, \code{B} is passed on to
  \code{\link{restriktor}}, but it has no effect on the results of
  \code{goric}; with estimates as input, it is not supported. (The former
  arguments \code{parallel}, \code{ncpus} and \code{cl} have been removed;
  when given, they are ignored with a warning. Parallel computing is done via a
  \pkg{future} plan, see below.)

  Parameters passed to the truncated multivariate normal distribution. By default,
  restriktor (i.e. \code{con_weights_boot} function) uses no truncation points
  for calculating the chi-bar-square weights, which renders to the multivariate
  normal distribution. See the manual page of the \code{rtmvnorm} function from
  the \pkg{tmvtnorm} package to see how to specify a truncated mvnorm distribution
  and the possible arguments. Truncated sampling requires the suggested package
  \pkg{tmvtnorm}, which is not installed together with \pkg{restriktor}.}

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
  by model. Linearly dependent rows are allowed (see the note on not full
  row-rank below). For more information about constructing the matrix \eqn{R}
  and \eqn{rhs} see details.}

  \item{comparison}{The default behavior depends on the number of user-specified
  order-restricted hypotheses. If a single hypothesis is specified, it is compared
  against its complement by default. When multiple order-restricted hypotheses are
  specified, the unconstrained model is added as a safeguard to the set of hypotheses.

  These default settings can be overridden. Use "\code{unconstrained}" to include
  the unconstrained model in the set of models. Use "\code{complement}" to compare
  the order-restricted object against its complement; note that the complement can
  only be computed for one model/hypothesis at a time for now (when more than one
  hypothesis is specified, \code{comparison} is set to "\code{unconstrained}" with
  a warning; to add the complement of one of several hypotheses, see \code{add_Hc}).
  The complement of a hypothesis with at least one equality restriction (with or without 
  inequality restrictions) is the unconstrained hypothesis: then, \code{comparison} is set to 
  "\code{unconstrained}" (with a message). Range restrictions do not count as equality 
  restrictions here. (With \code{Heq = TRUE}, the set is kept, and the complement gets the 
  log-likelihood and penalty of the unconstrained hypothesis.)
  If "\code{none}" is chosen, the model is compared only against those provided by
  the user; note that then there is no safeguard, so the best hypothesis in the set
  can still be a weakly supported one.}

  \item{type}{one of \code{"goric"}, \code{"goricc"}, \code{"gorica"}, or 
  \code{"goricac"} (not case sensitive); any other value gives an error. 
  If \code{"goric"}, the generalized order-restricted
  information criterion value is computed.
  If \code{"gorica"}, a proxy for the log-likelihood is calculated by assuming that
  the parameter estimates (of interest) are multivariate normally distributed.
  Then, either the unbiased covariance matrix of the estimates (based on 'N'; e.g., for an lm object) is used
  or the biased one obtained via the vcov function (e.g., for a \code{lavaan} object).
  In the latter case, a corresponding message will be printed.
  For a binomial or poisson \code{glm}, the covariance matrix obtained via the vcov function is used as is:
  it does not contain an estimated dispersion parameter, so there is no adjustment from 'N - k' to 'N'.
  If \code{"goricc"} or \code{"goricac"},
  then the small-sample-size correction is applied.
  The \code{"goric"} and \code{"goricc"} need the log-likelihood of the model, which is 
  not available for a \code{glm} with a quasi family (\code{quasi}, \code{quasibinomial}, 
  \code{quasipoisson}); then, an error is given and \code{"gorica"} or \code{"goricac"} 
  can be used.
  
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

  \item{VCOV}{variance-covariance matrix. Only needed (and only used) if object is of class 'numeric' (and, therefore,
  \code{type = "gorica"} or \code{type = "goricac"}). For a fitted model (e.g., an 
  \code{lm}, \code{lavaan}, \code{lmerMod}, or \code{rma} object), the covariance matrix 
  of the estimates is derived from the fitted model, and a specified \code{VCOV} is ignored, 
  with a warning (the methods for \code{rma} and \pkg{lme4} objects have this argument only for 
  backward compatibility). To use another covariance matrix for a fitted model (e.g., a 
  robust one, such as \code{sandwich::vcovHC(model)}), specify the estimates and that 
  covariance matrix as input: \code{goric(coef(model), VCOV = ..., hypotheses = ...)}.
  It should be a square, positive definite matrix with one row and column per estimate 
  (a (near-)singular matrix gives an error; this is checked on the correlation scale, so 
  it does not depend on the scale of the parameters).
  For many fit objects, one can use the function vcov() to obtain the VCOV.
  This renders the (biased) restricted sample covariance matrix and not the unbiased sample covariance matrix (based on 'N').
  To obtain the unbiased one, one should make an adjustment based on samples size and the rank of the model (i.e., number of predictors including intercept);
  as shown in an example below.
  If the estimates are named and the row and column names of \code{VCOV} are these names in another order, 
  \code{VCOV} is put in the order of the estimates. If the row or column names of \code{VCOV}
  (partly) differ from the names of the estimates, \code{VCOV} is used by position and a warning
  is given (e.g., after renaming the estimates only; check that the order is correct). Without names, 
  \code{VCOV} is used by position (in the order of the estimates).
  }

  \item{sample_nobs}{the number of observations, only needed if \code{type = "goricac"}. Note that,
  for many fit objects and/or if \code{type = "goricc"},
  the number of observations are inherited from the fitted object.
  If \code{sample_nobs} is specified for a fitted object (an lm-type object, but also, 
  e.g., a \code{lavaan}, \pkg{lme4}, \code{rma}, \code{CTmeta}, or \code{effectlite} object), 
  the specified
  value is used for all penalties (of the hypotheses, the complement, and the unconstrained
  hypothesis), also when it differs from the number of observations in the fitted object
  (then, a message gives both values); the covariance matrix of the estimates is based on the
  fitted object. The value used is stored in the output (\code{$sample_nobs}).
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

  \item{add_Hc}{\code{NULL} (default), or one number or name denoting one of the specified 
  (order-restricted) hypotheses, the reference hypothesis: a whole number in between 1 and 
  the number of specified hypotheses, or the name of one of them (any other value gives an 
  error). If the reference hypothesis contains an equality restriction, its complement is 
  the unconstrained hypothesis (it is still called \code{Complement of <name>} in the output). If specified, the hypotheses are 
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
  hypothesis can be called \code{complement} or \code{unconstrained}; with \code{add_Hc}, the added 
  complement can be called \code{Complement of <name>}, \code{complement}, \code{compl} or \code{Hc}, 
  where case is ignored). 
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

  \item{missing}{a single character string: \code{"none"} (or \code{"listwise"}) or 
  \code{"fiml"}. The default setting for objects of class "lm" is \code{"none"}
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

  \item{digits}{the number of decimals to use when printing.}

  \item{CI}{if \code{TRUE}, confidence intervals (CIs) are computed for
  the GORIC(A) values, the GORIC(A) weights, and the ratios of GORIC(A) weights,
  using \code{\link{goric_CI}} with its recommended method (\code{method = "invert"}:
  inversion CIs where these apply, and parametric-bootstrap percentile CIs
  otherwise). They are printed as extra columns (lower and upper bound) in the
  results and, for the ratios of weights, in the conclusion. Defaults to
  \code{FALSE}; the CIs can also be computed afterwards with \code{goric_CI(object)}, see \code{\link{goric_CI}} for
  other options. The state of the random number generator is the same afterwards as
  without the CIs.}

  \item{CI_level}{the confidence level of the CIs (default 0.95): a single number in 
  between 0 and 1.}

  \item{CI_B}{the number of draws used for the CIs (default 1000; a whole number of at 
  least 2); a larger
  value reduces the Monte Carlo variability of the bounds, especially of the
  upper bounds of large ratios of weights. \code{CI_level} and \code{CI_B} are checked 
  before the analysis is run (if \code{CI = TRUE}).}

  \item{debug}{if TRUE, debugging information is printed out.}

  \item{control}{a named list with control options, mainly for calculating the 
  chi-bar-square weights:
    \itemize{
      \item \code{chunk_size} integer; the chi-bar-square weights are computed for samples
      of size \code{chunk_size = 5000L}. This process is repeated iteratively until the
      weights have converged (see \code{convergence_crit}) or the maximum is reached, i.e.,
      \code{mix_weights_bootstrap_limit}.

      \item \code{mix_weights_bootstrap_limit} integer; maximum number of bootstrap draws.
      The default value is set to 1e5.

      \item \code{convergence_crit} the target Monte Carlo precision of the
      chi-bar-square weights: sampling stops once the 95\% confidence
      half-width of every weight is below this value. Default is 5e-03.

      \item \code{tolerance} and \code{ridge_constant} (for \code{mix_weights = "pmvnorm"}): 
      eigenvalues of the correlation matrix of the restrictions that are smaller than 
      \code{tolerance} (default 1e-15) are set to zero, and if that matrix cannot be 
      inverted, \code{ridge_constant} (default 1e-05) is added to its diagonal.

      \item \code{tol} estimates (and restricted estimates) that are smaller than 
      \code{tol} in absolute value are set to zero. By default (\code{tol} not specified), 
      this is done relative to the standard error of the estimate: only estimates smaller 
      than \code{sqrt(.Machine$double.eps)} times their standard error (or, for standard 
      errors larger than 1, smaller than \code{sqrt(.Machine$double.eps)}) are set to 
      zero, such that the results do not depend on the scale of the parameters.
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
  \code{future} plan (this requires the suggested packages \pkg{future} and
  \pkg{future.apply}), e.g., \code{future::plan(multisession, workers = 4)}
  (on Linux/macOS \code{future::plan(multicore, workers = 4)} is more
  efficient). With the default sequential plan the results are unchanged;
  under a parallel plan the results are reproducible for a given seed and
  differ from the sequential results only within the Monte Carlo error of
  the multivariate normal probabilities.

  Random numbers. \code{goric} uses random numbers for the chi-bar-square
  weights (\code{mix_weights = "boot"}, and \code{mix_weights = "pmvnorm"}
  with more than three restrictions), for the confidence intervals
  (\code{CI = TRUE}) and for robust linear models (\code{rlm}; the starting
  values of the MM-estimator). \code{goric} does not change the state of the
  random number generator of the session: the state is saved when
  \code{goric} is called and put back when it returns (also after an error).
  Hence, random numbers drawn after a call of \code{goric} do not depend on
  that call. The results of \code{goric} do depend on the state at the time
  of the call (unless \code{seed} is specified), so \code{set.seed} before
  \code{goric} works as usual. A consequence is that repeating exactly the
  same \code{goric} call, without drawing random numbers in between, gives
  identical results, also without \code{seed} and also for
  \code{mix_weights = "boot"}: the repeated call does not give an
  independent replication of the Monte Carlo approximation. To see the Monte
  Carlo error, use different seeds (\code{set.seed} or \code{seed}).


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
Other elements are: \code{$objectList} (the fitted object per hypothesis: of class 
\code{restriktor} for a fitted lm-type model, and otherwise a list with, among others, the 
unrestricted and restricted estimates and the chi-bar-square weights) and \code{$objectNames}; 
\code{$model.org} (the fitted model, for an lm-type object); \code{$b.unrestr} (the 
unrestricted estimates), \code{$ormle$b.restr} (the order-restricted estimates per hypothesis; 
also returned by \code{coef()}), and \code{$VCOV} (the covariance matrix of the estimates used); 
\code{$constraints}, \code{$rhs}, and \code{$neq} (the restriction matrix, right-hand side, 
and number of equalities per hypothesis) and \code{$hypotheses_usr} (the hypotheses as 
specified, for text-based hypotheses); \code{$sample_nobs}, \code{$nr_nuis_param}, 
\code{$comparison}, \code{$type}, \code{$penalty_factor}, \code{$Heq}, 
\code{$priorICweights} (as used; if applicable also \code{$add_Hc}), \code{$best_hypo}; 
and \code{$rerun_args} (the input needed to re-run the analysis for a subset of the 
hypotheses, as done by \code{\link{goric_posthoc}}). Note that the object thus contains 
copies of the fitted model (and, via the model, of the data).
\code{summary()} prints the summary and returns the goric object itself (invisibly), such 
that its result can be stored.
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

\seealso{
  \code{\link{restriktor}} for the constraint syntax and for order-restricted
  estimation and hypothesis testing;
  \code{\link{benchmark}} to label the height of the GORIC(A) weights and their
  ratios;
  \code{\link{goric_posthoc}} for the best hypothesis versus its complement;
  \code{\link{goric_CI}} for confidence intervals for the GORIC(A) values,
  weights, and ratios of weights;
  \code{\link{evSyn}} to aggregate the evidence of multiple studies;
  \code{\link{group_means}} for the notation of the group means that can be used
  in the hypotheses;
  \code{\link{calculate_IC_weights}} to compute IC weights from IC values;
  \code{\link{goric_arima}} and \code{\link{arme}} for (AR)(I)MA models and
  models with measurement error.
}

\examples{
## =========================================================================
## 1. Specifying the hypotheses
## =========================================================================
## The hypotheses are given in a (preferably named) list; unnamed hypotheses
## are called 'H1', 'H2', ... in the output.

## (a) text-based syntax: use the names of coef(model) or names(vector)
h1 <- '(x1, x2, x3) > 0'            # all three positive
h2 <- '(x1, x3) > 0; x2 = 0'        # equality and inequality restrictions
h3 <- 'x1 > x2 > x3'                # an ordering
hypotheses <- list(hypo1 = h1, hypo2 = h2, hypo3 = h3)

## (b) as a constraint matrix: the names constraints, rhs and neq must be used.
## Each row is one restriction R theta >= rhs; the first 'neq' rows are
## equality restrictions. 'rhs' and 'neq' may be left out when they are 0.
h1 <- list(constraints = c(0, 1, 0))                     # x2 > 0
h2 <- list(constraints = rbind(c(0, 1, 0), c(0, 0, 1)),  # x2 > 0.5 and x3 > 1
           rhs = c(0.5, 1), neq = 0)
hypotheses <- list(H1 = h1, H2 = h2)

## (c) the two forms cannot be combined in one set: use either text-based
## hypotheses or constraint matrices for all hypotheses, e.g.,
hypotheses <- list(Ha = 'x2 > 0', Hb = 'x1 = x2 > x3')

## (d) absolute values can be used as well
hypotheses <- list(h1 = 'abs(x1) > abs(x2) > abs(x3)')
## a range restriction with abs() is evaluated as two inequalities: 
## 'abs(x1 - x2) < 0.2' is the same as '-0.2 < x1 - x2 < 0.2'
hypotheses <- list(h1 = 'abs(x1 - x2) < 0.2')


## =========================================================================
## 2. A fitted model: the GORIC
## =========================================================================
## At what age (in months) do infants start to walk alone? The theory is
## that exercise helps: active exercise earlier than passive exercise, and
## passive exercise earlier than no exercise at all.
DATA <- subset(ZelazoKolb1972, Group != "Control")
fit.lm <- lm(Age ~ -1 + Group, data = DATA)
coef(fit.lm)   # the names to be used in the hypotheses

## the theory, and a competing hypothesis stating that exercise does not matter
H1 <- "GroupActive < GroupPassive < GroupNo"
H2 <- "GroupActive = GroupPassive = GroupNo"

## By default, the unconstrained hypothesis is added as a safeguard: it
## prevents selecting a weakly supported hypothesis as the best one.
fit.goric <- goric(fit.lm, hypotheses = list(H1 = H1, H2 = H2))
fit.goric

## the results in more detail (incl. the order-restricted estimates and the
## restriction matrices)
summary(fit.goric, brief = FALSE)

## the order-restricted estimates per hypothesis
coef(fit.goric)

## the ratio of GORIC weights of H1 versus H2: how much more support does
## H1 get than H2? (rows can be selected by hypothesis name)
fit.goric$ratio.gw["H1", "vs. H2"]


## =========================================================================
## 3. Estimates and their covariance matrix: the GORICA
## =========================================================================
## When only the estimates and their covariance matrix are available, the
## GORICA can be used. Note that vcov() gives the biased covariance matrix;
## for the same result as with the fitted object, use the unbiased one.
est   <- coef(fit.lm)
N     <- nobs(fit.lm)
VCOV  <- vcov(fit.lm) * fit.lm$df.residual / N   # unbiased (based on N)

goric(est, VCOV = VCOV, hypotheses = list(H1 = H1, H2 = H2))

## the GORICA on the fitted object gives the same values
goric(fit.lm, hypotheses = list(H1 = H1, H2 = H2), type = "gorica")


## =========================================================================
## 4. One hypothesis: against its complement
## =========================================================================
## With a single hypothesis, it is compared to its complement ('not H1') by
## default: is there more support for the theory than for everything else?
goric(fit.lm, hypotheses = list(H1 = H1))

## Heq = TRUE adds the equality-restricted version of the hypothesis
## (here: no difference between the groups) to the set.
goric(fit.lm, hypotheses = list(H1 = H1), Heq = TRUE)


## =========================================================================
## 5. Small samples and prior weights
## =========================================================================
## With a small sample (here, N = 18), the small-sample correction can be used.
goric(fit.lm, hypotheses = list(H1 = H1, H2 = H2), type = "goricc")

## Unequal prior belief in the hypotheses: the values can be given in the
## order of the output, or by name (then, the order does not matter).
goric(fit.lm, hypotheses = list(H1 = H1, H2 = H2),
      priorICweights = c(H1 = 0.5, H2 = 0.25, unconstrained = 0.25))


## =========================================================================
## 6. Several hypotheses and the complement of the most general one
## =========================================================================
## When the other hypotheses are nested within one of them, the complement of
## that hypothesis can be added in place of the unconstrained hypothesis.
H_order <- "GroupActive < GroupPassive < GroupNo"      # the ordering
H_strict <- "GroupActive < GroupPassive; GroupPassive + 2 < GroupNo"
goric(fit.lm, hypotheses = list(H_order = H_order, H_strict = H_strict),
      add_Hc = "H_order")   # or: add_Hc = 1


## =========================================================================
## 7. Group means, covariates, and effect sizes
## =========================================================================
## With a model that contains an intercept and/or covariates, the group means
## can be used directly in the hypotheses; group_means() shows their notation.
fit.anger <- lm(Anger ~ Group + Age, data = AngerManagement)
group_means(fit.anger)

## the theory: both treatments together work best, and each treatment on its
## own works better than no treatment
H.anger <- "mu_Both > (mu_Behavioral, mu_Physical) > mu_No"
goric(fit.anger, hypotheses = list(H.anger = H.anger))

## Hypotheses can also be formulated in terms of an effect size: here, the
## difference between the group means is at least medium (Cohen's d = 0.5),
## with 'sd' the (residual) standard deviation of the model.
H.es <- "mu_Both - mu_No > 0.5*sd"
goric(fit.anger, hypotheses = list(H.es = H.es))


## =========================================================================
## 8. Other models
## =========================================================================
## a robust linear model (note: method = "MM" is required)
fit.rlm <- MASS::rlm(Age ~ -1 + Group, data = DATA, method = "MM")
goric(fit.rlm, hypotheses = list(H1 = H1, H2 = H2))

## a generalized linear model
DATA$early <- as.numeric(DATA$Age < 11)
fit.glm <- glm(early ~ -1 + Group, data = DATA, family = binomial)
goric(fit.glm, hypotheses = list(H1 = "GroupActive > GroupPassive > GroupNo"))

## a multivariate linear model (mlm): the parameter names are those of
## vcov(model), with ':' replaced by '.'
fit.mlm <- lm(cbind(Age, early) ~ -1 + Group, data = DATA)
colnames(fit.mlm$coefficients)   # the response variables
goric(fit.mlm, hypotheses = list(H1 = "Age.GroupActive < Age.GroupNo"))

## a structural equation model (lavaan): use the labels of the parameters
model.lav <- "Age ~ a*GroupActive + b*GroupPassive"
DATA.lav <- data.frame(Age = DATA$Age,
                       GroupActive = as.numeric(DATA$Group == "Active"),
                       GroupPassive = as.numeric(DATA$Group == "Passive"))
fit.lav <- lavaan::sem(model.lav, data = DATA.lav)
goric(fit.lav, hypotheses = list(H1 = 'a < b'))
## parameters without a label can be used via their lavaan name (e.g.,
## 'Age~GroupActive') or the corresponding name in restriktor
## ('Age.on.GroupActive'); standardized = TRUE uses the standardized estimates.


## =========================================================================
## 9. After the analysis
## =========================================================================
\donttest{
## How high is a ratio of GORIC weights of, say, 3? benchmark() compares the
## results with what would be found under populations of interest.
benchmark(fit.goric, model_type = "means", iter = 100)

## Confidence intervals for the GORIC(A) values, weights, and their ratios.
goric(fit.lm, hypotheses = list(H1 = H1, H2 = H2), CI = TRUE)

## The best hypothesis versus its complement (exploratory, e.g., for future
## research); this is also done automatically, see the 'posthoc' argument.
goric_posthoc(fit.goric)

## Aggregating the evidence for a theory over multiple studies: see evSyn().
}
}
