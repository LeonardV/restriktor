\name{restriktor-methods}
\alias{restriktor-methods}
\alias{print.restriktor}
\alias{summary.restriktor}
\alias{print.summary.restriktor}
\alias{coef.restriktor}
\alias{model.matrix.restriktor}
\alias{logLik.restriktor}

\title{Methods for restriktor}
\description{restricted estimation and confidence intervals for  
(robust) linear (in)equality restricted hypotheses.
}
\usage{

\method{print}{restriktor}(x, digits = max(3, getOption("digits") - 2), \dots)

\method{summary}{restriktor}(object, bootCIs = TRUE, 
        bty = "perc", level = 0.95, goric = "goric", \dots)

\method{print}{summary.restriktor}(x, digits = max(3, getOption("digits") - 2),
              signif.stars = getOption("show.signif.stars"), \dots)     

\method{coef}{restriktor}(object, \dots, which = c("restr", "unrestr"))

\method{model.matrix}{restriktor}(object, \dots)

\method{logLik}{restriktor}(object, \dots)
  
}
\arguments{
  \item{object}{an object of class \code{restriktor}.}
  
  \item{x}{an object of class \code{restriktor}.}
  
  \item{bootCIs}{if TRUE (default), nonparametric bootstrap 
  confidence intervals are generated. Only available if \code{object}
  contains \code{bootout} object.}
  
  \item{bty}{a character string representing the type of interval
  required. The value should be any of the values \code{"norm",
  "basic","perc","bca"}. The value \code{"stud"} is not supported. 
  The \code{"bca"} interval needs at least as many (successful) bootstrap 
  draws as observations (an error is given otherwise); at least 1000 draws 
  are advisable.
  For more details see \code{\link[boot]{boot.ci}}.}
  
  \item{level}{the confidence level of the interval (default = 0.95).}
  
  \item{goric}{if \code{"goric"} (default), the generalized order-restricted
  information criterion value is computed. If \code{"gorica"} the
  log-likelihood is computed using the multivariate normal distribution
  function. If \code{"goricc"} or \code{"goricac"}, a small sample version
  of the \code{"goric"} or \code{"gorica"} is computed. If \code{"none"},
  no information criterion is computed.}
  
  \item{which}{
    Character string indicating which coefficient vector to return:
    \code{"restr"} for restricted coefficients (\code{object$b.restr}) or
    \code{"unrestr"} for unrestricted coefficients (\code{object$b.unrestr}).
  }
  
  \item{digits}{the number of significant digits to use when printing.}
  
  \item{signif.stars}{If TRUE, significance stars are printed
  for each coefficient.}
  
  \item{\ldots}{\code{summary}: additional arguments for the HAC standard 
  errors (\code{se = "HAC"}, \code{"kernHAC"} or \code{"NeweyWest"} in 
  \code{\link{restriktor}}), e.g., \code{prewhite}, \code{bw}, \code{kernel} 
  and \code{lag}, which are passed to the \pkg{sandwich} package; and 
  \code{penalty_factor} (default 2), the factor with which the penalty is 
  multiplied in the GORIC. \code{print.summary}: passed to the print of the 
  residuals. Not used by the other methods.}
}
\details{
  The function \code{print} returns the restricted coefficients.
  The output from the \code{print.summary.conLM} function provides 
  information that is comparable with the output from 
  \code{print.summary.lm}. Additional information is provided 
  about the unrestricted and restricted R-square and by default 
  the output of the GORIC. If bootstrapped standard errors are 
  requested (e.g., option \code{se = "boot.model.based"} in the 
  \code{restriktor} function and \code{bootCIs = TRUE} in the
  summary function) standard errors and confidence intervals
  are provided. If all bootstrap values of a coefficient are equal (e.g., a
  coefficient that is on the boundary of its restriction in every bootstrap
  sample), its confidence interval is that single value. 
  
  For a \code{glm} with a fixed dispersion (binomial and poisson family) the
  coefficient table shows z-tests (standard normal), as \code{summary.glm} 
  does; otherwise t-tests. The residuals shown for a \code{glm} are the 
  working residuals. For a weighted (robust) linear model the residuals 
  shown under "Residuals:" are the unweighted residuals of the restricted 
  model (response minus fitted values), not the weighted residuals 
  (\eqn{\sqrt{w_i} e_i}{sqrt(w_i) * e_i}) that \code{summary.lm} shows 
  under "Weighted Residuals:".
  
  \code{coef} returns the coefficients, followed by the defined parameters
  (\code{:=}), if any. For objects of class "mlm" it returns the (predictors 
  x responses) matrix of coefficients; the defined parameters are then 
  returned as the attribute \code{"defined"}.
  
  \code{logLik} returns the log-likelihood of the restricted model as an 
  object of class \code{"logLik"}. Its \code{df} is the number of free 
  parameters: the number of regression coefficients minus the number of 
  (linearly independent) equality restrictions, plus the nuisance parameters 
  (e.g., the residual variance). Inequality restrictions do not reduce 
  \code{df}, so \code{AIC} and \code{BIC} do not take them into account; use 
  \code{\link{goric}} for an information criterion that does. For 
  \code{missing = "fiml"} the \code{df} is \code{NA}. 
}

\value{
  The function \code{summary} computes and returns a list of 
  summary statistics of the fitted unrestricted and restricted 
  (robust) linear model given in \code{object}, plus
  
  \item{se.type}{type of standard error computed, equal to input 
  \code{se} in the \code{restriktor} function.}
  
  \item{residuals}{the residuals of the restricted model (for a \code{glm} 
  the working residuals), without the observations with a zero weight.}
  
  \item{coefficients}{a p x 4 matrix with columns for the 
  estimated coefficient, its standard error, t-statistic (z-statistic for a
  binomial or poisson \code{glm}) and corresponding p-value. With 
  bootstrapped standard errors: a p x 4 matrix with the estimate, the 
  bootstrapped standard error and the lower and upper bound of the 
  bootstrap confidence interval (\code{bootCIs = TRUE}), or a p x 2 matrix 
  with the estimate and the bootstrapped standard error (\code{bootCIs = 
  FALSE}). With \code{se = "none"}: a one-column matrix with the estimates 
  (for objects of class "mlm" the predictors x responses matrix). Defined 
  parameters (\code{:=}) are added as rows.}
  
  \item{rdf}{residual degrees of freedom.}
  
  \item{R2.org}{unrestricted R-squared.}
  
  \item{R2.reduced}{restricted R-squared.}
  
  \item{goric}{goric value and attributed its penalty term and
  log-likelihood.}
}

\examples{
  # unrestricted linear model for ages (in months) at which an 
  # infant starts to walk alone.
  
  # prepare data
  DATA <- subset(ZelazoKolb1972, Group != "Control")
  
  # fit unrestricted linear model
  fit.lm <- lm(Age ~ -1 + Group, data = DATA)
  
  # restricted linear model with restrictions that the walking 
  # exercises would not have a negative effect of increasing the 
  # mean age at which a child starts to walk. 
  fit.con <- restriktor(fit.lm, constraints = ' GroupActive  < GroupPassive < GroupNo ')
  
  summary(fit.con)
}
