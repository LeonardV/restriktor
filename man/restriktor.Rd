\name{restriktor}
\alias{restriktor}
\alias{conLM.lm}
\alias{conRLM.rlm}
\alias{conGLM.glm}
\alias{conMLM.mlm}

\title{Estimating linear regression models with (in)equality restrictions}
\description{Function \code{restriktor} estimates the parameters 
  of an univariate and a multivariate linear model (\code{lm}), a 
  robust estimation of the linear model (\code{rlm}) and a generalized 
  linear model (\code{glm}) subject to linear equality and linear 
  inequality restrictions. It is a convenience function. The real work 
  horses are the \code{conLM}, \code{conMLM}, \code{conRLM} and 
  the \code{conGLM} functions.}

\usage{
restriktor(object, constraints = NULL, \dots)

\method{conLM}{lm}(object, constraints = NULL, se = "standard",
      B = 999L, rhs = NULL, neq = 0L, mix_weights = "pmvnorm",
      missing = "none", auxiliary = c(), seed = NULL,
      control = list(), verbose = FALSE, debug = FALSE, \dots)
      
\method{conRLM}{rlm}(object, constraints = NULL, se = "standard", 
       B = 999, rhs = NULL, neq = 0L,
       mix_weights = "pmvnorm", seed = NULL, control = list(),
       verbose = FALSE, debug = FALSE, \dots)
       
\method{conGLM}{glm}(object, constraints = NULL, se = "standard", 
       B = 999L, rhs = NULL, neq = 0L,
       mix_weights = "pmvnorm", seed = NULL, control = list(),
       verbose = FALSE, debug = FALSE, \dots)

\method{conMLM}{mlm}(object, constraints = NULL, se = "none", 
       B = 999, rhs = NULL, neq = 0L,
       mix_weights = "pmvnorm", seed = NULL, control = list(),
       verbose = FALSE, debug = FALSE, \dots)
}

\arguments{
  \item{object}{a fitted linear model object of class "lm", "mlm",
  "rlm" or "glm". For class "rlm" only the loss function \code{bisquare} 
  is supported for now, otherwise the function gives an error.} 
  
  \item{constraints}{there are two ways to constrain parameters. 
  First, the constraint syntax consists of one or more text-based
  descriptions, where the syntax can be specified as a literal 
  string enclosed by single quotes. Only the names of \code{coef(model)}
  can be used as names. See details for more information. For objects of
  class "mlm" the parameters are named \code{<response>.<predictor>} (e.g., 
  \code{y1.x1 > y2.x1}; see the names of \code{vcov(model)}, with the colon 
  replaced by a dot). 
  Constraints can also be specified in terms of an effect size like Cohen's d, 
  using \code{sd} (the residual standard deviation of the fitted model), for 
  example, \code{'g2 - g1 > 0.2*sd'}; see the argument \code{hypotheses} in 
  \code{\link{goric}} for details.
  
  Second, the constraint syntax consists of a matrix \eqn{R} (or a vector in 
  case of one constraint) and defines the left-hand side of the 
  constraint \eqn{R\theta \ge rhs}, where each row represents one 
  constraint. The number of columns needs to correspond to the 
  number of parameters estimated (\eqn{\theta}) by model. Linearly 
  dependent rows are allowed (e.g., redundant restrictions, or a range 
  restriction such as \code{-1 < x1 < 1}). Standard errors can then only be 
  bootstrapped (\code{se = "boot.standard"} or \code{"boot.model.based"}; 
  otherwise no standard errors are computed, with a warning), and the 
  chi-bar-square weights are computed with \code{mix_weights = "boot"}. 
  For more information about constructing the matrix \eqn{R} and 
  \eqn{rhs} see details.}
  
  \item{se}{if "\code{standard}" (default), conventional standard errors 
  are computed based on inverting the observed augmented information 
  matrix. If "const", homoskedastic standard errors are computed. 
  If "\code{HC0}" or just "\code{HC}", heteroskedastic robust standard 
  errors are computed (a.k.a Huber White). The options "\code{HC1}", 
  "\code{HC2}", "\code{HC3}", "\code{HC4}", "\code{HC4m}", and 
  "\code{HC5}" are refinements of "\code{HC0}". For more details about
  heteroskedastic robust standard errors see the \pkg{sandwich}
  package. If "\code{HAC}", "\code{kernHAC}" or "\code{NeweyWest}",
  heteroskedasticity and autocorrelation consistent (HAC) standard
  errors are computed (requires the \pkg{sandwich} package). The meat
  is based on the estimating functions of the restricted model and the
  bread on the inverted augmented information matrix, so that the
  restrictions are taken into account; "\code{HAC}" corresponds to
  \code{sandwich::vcovHAC}, "\code{kernHAC}" to \code{sandwich::kernHAC}
  and "\code{NeweyWest}" to \code{sandwich::NeweyWest}. Additional
  arguments (e.g., \code{prewhite}, \code{bw}, \code{kernel},
  \code{lag}) can be passed via \code{summary()}, e.g.,
  \code{summary(fit.restr, bw = 2)}. Alternatively, these
  \pkg{sandwich} functions (and, e.g., \code{sandwich::vcovCL}) can be
  applied directly to the restricted model object, e.g.,
  \code{sandwich::vcovHAC(fit.restr)}. If "\code{boot.standard}", bootstrapped standard
  errors are computed using standard bootstrapping. If "\code{boot.model.based}" 
  or "\code{boot.residual}", bootstrapped standard errors are computed 
  using model-based bootstrapping, that is, the residuals of the unrestricted
  model are resampled and added to its fitted values (for \code{glm} objects
  only available for the gaussian family with identity link). For a weighted
  fit the weighted residuals (\eqn{\sqrt{w_i} e_i}{sqrt(w_i) * e_i}) are 
  resampled; it is not available for an \code{rlm} with case weights 
  (\code{wt.method = "case"}), nor for restrictions that involve the 
  intercept. A bootstrap sample in which the model cannot be fitted (e.g.,
  because a factor level does not occur in the resampled data) is ignored,
  with a warning. If "\code{none}", no standard errors
  are computed. Note that for objects of class "mlm" only "\code{none}"
  (default) and "\code{standard}" are available (yet).}
  \item{B}{integer; number of bootstrap draws for \code{se}. The 
  default value is set to 999. Parallel support is available.}
  \item{rhs}{vector on the right-hand side of the constraints; 
  \eqn{R\theta \ge rhs}. The length of this vector equals the 
  number of rows of the constraints matrix \eqn{R} and consists of 
  zeros by default. Note: only used if constraints input is a 
  matrix or vector.}
  \item{neq}{integer (default = 0) treating the number of 
  constraints rows as equality constraints instead of inequality 
  constraints. For example, if \code{neq = 2}, this means that the 
  first two rows of the constraints matrix \eqn{R} are treated as 
  equality constraints. Note: only used if constraints input is a 
  matrix or vector.}
  \item{mix_weights}{if \code{"pmvnorm"} (default), the chi-bar-square 
  weights are computed based on the multivariate normal distribution 
  function with additional Monte Carlo steps. If \code{"boot"}, the 
  chi-bar-square weights are computed using parametric bootstrapping. 
  If \code{"none"}, no chi-bar-square weights are computed. The 
  weights are necessary in the \code{summary} method 
  (\code{\link{summary.restriktor}}) for computing the GORIC. Moreover, the weights are re-used in the 
  \code{\link{iht}} function for computing the p-value for the 
  test-statistic, unless the p-value is computed directly via bootstrapping.}
  \item{missing}{the default setting for objects of class "lm" is \code{"none"}
  (listwise deletion; \code{"listwise"} is a synonym): all cases with missing 
  values are removed from the data before the analysis. This is only valid if the data are missing completely
  at random (MCAR). If \code{"fiml"}, the unrestricted and order-restricted
  estimates are obtained by full information maximum likelihood (valid under
  missing at random, MAR), assuming joint normality of the response and the
  predictors. The unrestricted estimates and standard errors are based on an
  EM algorithm for the saturated model and the observed information matrix;
  the order-restricted estimates maximize the observed-data log-likelihood
  under the constraints (ECM algorithm). Only available for objects of class
  "lm" (gaussian) with an intercept, without weights or offset, and with
  \code{se = "standard"} or \code{se = "none"}. The reported log-likelihood is
  the observed-data log-likelihood of the joint normal model; fitted values
  and residuals are only available for the cases with completely observed
  model variables (NA otherwise). The EM/ECM algorithm can be controlled via
  \code{control = list(fiml = list(max.iter = 1000, tol = 1e-09))} (the 
  defaults). The data are recovered from the call of the fitted model, so the
  data set must still be available and unchanged; an error is given if it has 
  changed since the model was fitted. The t-tests in the summary use 
  \eqn{N - p} degrees of freedom, with \eqn{N} the number of cases 
  (including the incomplete cases) and \eqn{p} the number of regression 
  coefficients; this is an approximation (the FIML standard errors are 
  asymptotic). For objects of another class than "lm", \code{missing = 
  "fiml"} and \code{auxiliary} give an error.}
  \item{auxiliary}{Vector with variable names. Auxiliary variables are
  (numeric) variables that are not part of the target model, but that are
  correlated with the model variables and/or their missingness. Including
  them improves the missing-data handling (the saturated-correlates
  approach); the target model itself is unchanged. Only used when
  \code{missing = "fiml"}.}
  \item{seed}{seed value, used for the bootstrapped standard errors and for
  the chi-bar-square weights computed with \code{mix_weights = "boot"}. The
  default (\code{NULL}) does not set a seed. With a seed the results are 
  reproducible, and the state of the random number generator of the session
  (\code{.Random.seed}) is put back afterwards, so the random numbers drawn 
  after the call do not depend on it. Without a seed, bootstrapped standard 
  errors use (and advance) the random number generator of the session; the 
  chi-bar-square weights (\code{mix_weights = "pmvnorm"} or \code{"boot"}) 
  and the parsing of the constraints never change its state.}
  \item{control}{a list of control arguments: 
    \itemize{
      \item \code{absval} tolerance criterion for convergence 
      (default = sqrt(.Machine$double.eps)). 
      \item \code{maxit} the maximum number of iterations for the 
      optimizer (default = 10000). 
      \item \code{tol} numerical tolerance value. Estimates smaller 
      (in absolute value) than \code{tol} are set to 0. By default, the 
      threshold is \code{sqrt(.Machine$double.eps)} times the standard error 
      of the estimate (if that is smaller than 1), so that a coefficient that 
      is small only because its predictor is on a large scale is not set to 0.
    }
    Control options for calculating the chi-bar-square weights:
    \itemize{
      \item \code{chunk_size} integer; the chi-bar-square weights are computed for samples
      of size \code{chunk_size = 5000L}. This process is repeated iteratively until the 
      weights converges (see \code{convergence_crit}) or the maximum is reached, i.e., 
      \code{mix_weights_bootstrap_limit}.
      
      \item \code{mix_weights_bootstrap_limit} integer; maximum number of bootstrap draws.
      The default value is set to 1e5.
      
      \item \code{convergence_crit} the target Monte Carlo precision of the
      chi-bar-square weights: sampling stops once the 95\% confidence
      half-width of every weight is below this value. Default is 5e-03.
    }
  }
  \item{verbose}{logical; if TRUE, information is shown at each bootstrap draw.}
  \item{debug}{if TRUE, debugging information about the constraints
  is printed out.}
  
  \emph{Options for calculating the chi-bar-square weights}:
  \item{\ldots}{parameters passed to the truncated multivariate normal distribution.
      By default, restriktor (i.e. \code{con_weights_boot} function) uses no 
      truncation points for calculating the chi-bar-square weights, which renders 
      to the multivariate normal distribution. See the manual page of the
      \code{rtmvnorm} function from the \pkg{tmvtnorm} package to see how to
      specify a truncated mvnorm distribution and the possible arguments. Truncated sampling requires the suggested package
      \pkg{tmvtnorm}, which is not installed together with \pkg{restriktor}.}
}

\details{
  The constraint syntax can be specified in two ways. First as a 
  literal string enclosed by single quotes as shown below: 
  
  \preformatted{myConstraints <- '
    # 1. inequality constraints
      x1 > 0
      x1 < x2
    # or
      0 < x1 < x2
    
    ! 2. equality constraints  
      x3 == x4; x4 == x5 
    # or 
      x3 = x4; x4 = x5 
    # or
      x3 = x4 = x5'
  }
  The variable names x1 to x5 refer to the corresponding regression
  coefficient. Thus, constraints are imposed on regression coefficients
  and not on the data.
  
  Second, the above constraints syntax can also be written in 
  matrix/vector notation as:
  
  (The first column refers to the intercept, the remaining five
  columns refer to the regression coefficients x1 to x5.)
  \preformatted{myConstraints <-
    rbind(c(0, 0, 0,-1, 1, 0), #equality constraint x3 = x4
          c(0, 0, 0, 0,-1, 1), #equality constraint x4 = x5
          c(0, 1, 0, 0, 0, 0), #inequality constraint x1 > rhs
          c(0,-1, 1, 0, 0, 0)) #inequality constraint x1 < x2
  
# the length of rhs is equal to the number of myConstraints rows.      
myRhs <- c(0,0,0,0) 
    
# the first two rows should be considered as equality constraints
myNeq <- 2  
}
  
Blank lines and comments can be used in between the constraints, 
and constraints can be split over multiple lines. Both the 
hashtag (#) and the exclamation (!) characters can be used to 
start a comment. Multiple constraints can be placed on a single 
line if they are separated by a semicolon (;), a comma (,) or the "&" sign. 

In addition compound constraints can be stated via one or more longer equality 
or inequality sentences e.g., 'x1 > x2 > x3; x3 < 4 < x4' or 
'x1 == x2 == x3 & x4 = 1'. Alternatively, the constraints can be specified
as '(x1, x2) > (x3, x4)' which is equivalent to 'x1 > x3; x1 > x4; x2 > x3; x2 > x4'.

There can be three types of text-based descriptions in the constraints 
syntax:
  \enumerate{
      \item Equality constraints: The "\code{==}" or "\code{=}" operator can be 
      used to define equality constraints (e.g., \code{x1 = 1} or 
      \code{x1 = x2}).
      
      \item Inequality constraints: The "\code{<}" or "\code{>}" 
      operator can be used to define inequality constraints 
      (e.g., \code{x1 > 1} or \code{x1 < x2}).
      
      \item Newly defined parameters: The "\code{:=}" operator can 
      be used to define new parameters, which take on values that 
      are an arbitrary function of the original model parameters. 
      The function must be specified in terms of the parameter names 
      in \code{coef(model)} (e.g., \code{new := x1 + 2*x2}). By 
      default, the standard errors for these defined parameters are 
      computed by using the so-called Delta method.
  }

  Variable names of interaction effects in objects of class lm,
  rlm and glm contain a colon (:) between the variables. To impose
  constraints on parameters of interaction effects, the colon
  must be replaced by a dot (.) (e.g., \code{x3:x4} becomes
  \code{x3.x4}). In addition, the intercept variable name is shown
  as "\code{(Intercept)}". To impose restrictions on the intercept 
  both parentheses must be replaced by a dot "\code{.Intercept.}" 
  (e.g.,\code{.Intercept. > 10}). Note: in most practical situations 
  we do not impose restrictions on the intercept because we do not 
  have prior knowledge about the intercept. Moreover, the sign of 
  the intercept can be changed arbitrarily by shifting the response 
  variable \eqn{y}.
  
  Each element can be modified using arithmetic operators. For example, 
  if \code{x2} is expected to be twice as large as \code{x1}, 
  then "\code{2*x2 = x1}". 
  
  If \code{constraints = NULL}, the unrestricted model is fitted.
  
  Limitations: 
  \itemize{
    \item only linear restrictions are supported; nonlinear restrictions 
    give an error.
    \item \code{rlm} objects: only Tukey's bisquare loss function; for 
    \code{method = "MM"} the right-hand side of the restrictions must be zero.
    The S-estimate of the scale of an MM fit is recomputed under equality
    restrictions that set coefficients to zero, but not under (active) 
    inequality restrictions, so both can give a slightly different scale.
    \item \code{mlm} objects: no weights, and only \code{se = "none"} or 
    \code{"standard"}.
    \item \code{missing = "fiml"} and \code{auxiliary}: objects of class 
    "lm" only (see the argument \code{missing}).
    \item \code{se = "boot.model.based"}: see the argument \code{se}.
    \item models with aliased (\code{NA}) coefficients give an error.
  }
  The restrictions are stored (\code{constraints}, \code{rhs}) in the order
  in which they were specified, with the equality restrictions first; 
  duplicated restrictions are removed.
  
  ### Note on not full row-rank ###
  
  If the restriction matrix is not of full row-rank, this means one of the following:
  \itemize{
   \item There is at least one redundant restriction. Then, either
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

\section{Parallel computing}{
  Bootstrap computations (bootstrap p-values, bootstrapped standard errors
  and the bootstrap of \code{conTestD}/\code{bootstrapD}) can run in
  parallel via the \pkg{future} framework: set a plan before the call, e.g.,
  \code{future::plan(future::multisession, workers = 4)} (on Linux/macOS,
  \code{future::plan(future::multicore, workers = 4)} has less overhead), and
  \code{future::plan(future::sequential)} to switch back. This requires the
  suggested packages \pkg{future} and \pkg{future.apply}; without them, or with
  the default sequential plan, everything runs sequentially, with the same
  results as before.

  Under a parallel plan, every bootstrap draw (or block of draws) gets its own
  random number stream, so results are reproducible for a given seed and do
  not depend on the number of workers. Bootstrap p-values with a \code{seed}
  give exactly the same results in parallel as sequentially (draw \code{b}
  uses \code{seed + b}). Bootstrapped standard errors are computed in 20 blocks
  under a parallel plan, which gives different (equally valid) draws than the
  sequential computation.

  The former arguments \code{parallel}, \code{ncpus} and \code{cl} have been
  removed; when given, they are ignored with a warning.
}

\value{
An object of class restriktor, for which a print and a summary method are available. 
More specifically, it is a list with the following items:

\item{CON}{a list with useful information about the restrictions.}
\item{call}{the matched call.}
\item{timing}{how much time several tasks take.}
\item{parTable}{a parameter table with information about the 
 observed variables in the model and the imposed restrictions.}
\item{b.unrestr}{unrestricted regression coefficients.}
\item{b.restr}{restricted regression coefficients.}
\item{residuals}{restricted residuals.}
\item{wresid}{a working residual, weighted for "inv.var" weights 
only (rlm only)}
\item{fitted}{restricted fitted mean values.}
\item{weights}{(only for weighted fits) the specified weights.}
\item{wgt}{the weights used in the IWLS process (rlm only).}
\item{scale}{the robust scale estimate used (rlm only).}
\item{stddev}{a scale estimate used for the standard errors.}
\item{R2.org}{unrestricted R-squared.}
\item{R2.reduced}{restricted R-squared.}
\item{df.residual}{the residual degrees of freedom (for an \code{rlm} with 
case weights, \code{wt.method = "case"}: the sum of the weights minus the 
number of parameters, as for the fit on the replicated rows).}
\item{s2}{mean squared error (residual variance) of the restricted model 
(lm; for mlm the residual covariance matrix).}
\item{dispersion}{the dispersion of the restricted model (glm only).}
\item{loglik}{restricted log-likelihood.}
\item{Sigma}{variance-covariance matrix of unrestricted model.}
\item{constraints}{matrix with restrictions.}
\item{rhs}{vector of right-hand side elements.}
\item{neq}{number of equality restrictions.}
\item{wt.bar}{chi-bar-square mixing weights or a.k.a. level probabilities.}
\item{iact}{the active restrictions (the row numbers of the restrictions
that hold with equality in the restricted estimates), or 0 if none.}
\item{converged}{did the IWLS converge (rlm and glm only)?}
\item{iter}{glm: the number of IWLS iterations. rlm: a vector with the 
value of the convergence criterion in each IWLS iteration (its length is the
number of iterations).}
\item{bootout}{object of class boot. Only available if bootstrapped
standard errors are requested, else bootout = NULL.} 
\item{control}{list with control options.}
\item{model.org}{original model.}
\item{se}{as input. This information is needed in the summary 
function.}
\item{information}{observed information matrix with the inverted 
information matrix and the augmented information matrix as attributes.}
}

\references{
Schoenberg, R. (1997). Constrained Maximum Likelihood. \emph{Computational 
Economics}, \bold{10}, 251--266.

Shapiro, A. (1988). Towards a unified theory of inequality-constrained 
testing in multivariate analysis. \emph{International Statistical Review} 
\bold{56}, 49--62.

Silvapulle, M.J. and Sen, P.K. (2005). \emph{Constrained Statistical Inference}. 
Wiley, New York
}

\author{Leonard Vanbrabant and Yves Rosseel}


\seealso{ 
  \code{\link{iht}},
  \code{\link{goric}}
}

\examples{
## lm
## unrestricted linear model for ages (in months) at which an 
## infant starts to walk alone.

# prepare data
DATA1 <- subset(ZelazoKolb1972, Group != "Control")

# fit unrestricted linear model
fit1.lm <- lm(Age ~ -1 + Group, data = DATA1)

# the variable names can be used to impose restrictions on
# the corresponding regression parameters.
coef(fit1.lm)

# restricted linear model with restrictions that the walking 
# exercises would not have a negative effect of increasing the 
# mean age at which a child starts to walk. 
fit1.con <- restriktor(fit1.lm, constraints = ' GroupActive  < GroupPassive < GroupNo ')
summary(fit1.con)

# Or in matrix notation.
myConstraints1 <- rbind(c(-1, 0,  1),
                        c( 0, 1, -1))
myRhs1 <- rep(0L, nrow(myConstraints1)) 
myNeq1 <- 0

fit1.con <- restriktor(fit1.lm, constraints = myConstraints1,
                       rhs = myRhs1, neq = myNeq1)
summary(fit1.con)

#########################
## Artificial examples ##
#########################
library(MASS)

## mlm
# generate data
n <- 30
mu <- rep(0, 4)
Sigma <- matrix(5,4,4)
  diag(Sigma) <- c(10,10,10,10)
# 4 Y's.
Y <- mvrnorm(n, mu, Sigma)

# fit unrestricted multivariate linear model
fit.mlm <- lm(Y ~ 1)

# constraints
myConstraints2 <- diag(0,4)
  diag(myConstraints2) <- 1

# fit restricted multivariate linear model
fit2.con <- restriktor(fit.mlm, constraints = myConstraints2)

summary(fit2.con)


## rlm
# generate data
n <- 10
means <- c(1,2,1,3)
nm <- length(means)
group <- as.factor(rep(1:nm, each = n))
y <- rnorm(n * nm, rep(means, each = n))
DATA2 <- data.frame(y, group)

# fit unrestricted robust linear model
fit3.rlm <- rlm(y ~ -1 + group, data = DATA2, method = "MM")
coef(fit3.rlm)

## increasing means
myConstraints3 <- ' group1 < group2 < group3 < group4 '

# fit restricted robust linear model and compute 
# Huber-White (robust) standard errors.
fit3.con <- restriktor(fit3.rlm, constraints = myConstraints3, 
                       se = "HC0")
summary(fit3.con)


## increasing means in matrix notation.
myConstraints3 <- rbind(c(-1, 1, 0, 0),
                        c( 0,-1, 1, 0),
                        c( 0, 0,-1, 1))
myRhs3 <- rep(0L, nrow(myConstraints3)) 
myNeq3 <- 0

fit3.con <- restriktor(fit3.rlm, constraints = myConstraints3,
                       rhs = myRhs3, neq = myNeq3, se = "HC0")
summary(fit3.con)

## equality restrictions only.
myConstraints4 <- ' group1 = group2 = group3 = group4 '
                    
fit4.con <- restriktor(fit3.rlm, constraints = myConstraints4)
summary(fit4.con)


## combination of equality and inequality restrictions.
myConstraints5 <- ' group1  = group2
                    group3  < group4 '

# fit restricted model and compute model-based bootstrapped 
# standard errors. We only generate 9 bootstrap samples in this 
# example; in practice you may wish to use a much higher number.
fit5.con <- restriktor(fit3.rlm, constraints = myConstraints5,
                       se = "boot.model.based", B = 9)
# (with so few bootstrap samples, the standard errors and confidence 
# intervals are not meaningful.)
summary(fit5.con)

# restriktor can also be used to define effects using the := operator 
# and impose restrictions on them. For example, compute the average 
# effect (AVE) and impose the restriction AVE > 0.
# generate data
n <- 30
b0 <- 10; b1 = 0.5; b2 = 1; b3 = 1.5
X <- c(rep(c(0), n/2), rep(c(1), n/2))
set.seed(90) 
Z <- rnorm(n, 16, 5)
y <- b0 + b1*X + b2*Z + b3*X*Z + rnorm(n, 0, sd = 10) 
DATA3 = data.frame(cbind(y, X, Z))

# fit linear model with interaction
fit6.lm <- lm(y ~ X*Z, data = DATA3)

fit6.con <- restriktor(fit6.lm, constraints = ' AVE := X + 16.86137*X.Z; 
                                                AVE > 0 ')
summary(fit6.con)
}