\name{conTest_ceq}
\alias{conTest_ceq}
\alias{conTest_ceq.conLM}
\alias{conTest_ceq.conRLM}
\alias{conTest_ceq.conGLM}
\alias{conTest_ceq.conMLM}

\title{Tests for iht with equality constraints only}
\description{\code{conTest_ceq} tests linear equality restricted hypotheses for
(robust) linear models and generalized linear models by F-, Wald-, LR- and score-tests. It can be used directly 
and is called by the \code{conTest} function if all restrictions are equalities.
}

\usage{

\method{conTest_ceq}{conLM}(object, test = "F", boot = "no", 
            R = 9999, p.distr = rnorm, seed = 1234, verbose = FALSE, \dots)

\method{conTest_ceq}{conRLM}(object, test = "F", boot = "no", 
            R = 9999, p.distr = rnorm, seed = 1234, verbose = FALSE, \dots)
            
\method{conTest_ceq}{conGLM}(object, test = "F", boot = "no", 
            R = 9999, p.distr = rnorm, seed = 1234, verbose = FALSE, \dots)            

\method{conTest_ceq}{conMLM}(object, test = "LRT", boot = "no", 
            R = 9999, p.distr = rnorm, seed = 1234, verbose = FALSE, \dots)
}

\arguments{
  \item{object}{an object of class \code{conLM}, \code{conRLM}, \code{conGLM} or 
  \code{conMLM}.} 
  
  \item{test}{test statistic; for information about the 
   null-distribution see details.
    \itemize{
      \item for object of class lm and glm; if "F" (default), the 
      classical F-statistic is computed. If "Wald", the classical 
      Wald-statistic is computed. If "LRT", the classical likelihood 
      ratio test statistic is computed. If "score", the classical score 
      test statistic is computed. 
      
      \item for object of class mlm; only "LRT" (default) is available, 
      and no bootstrap p-values. 
      
      \item for object of class rlm; if "F" (default), a robust 
      likelihood ratio type test statistic (Silvapulle, 1992a) is 
      computed. If "Wald", a robust Wald test statistic 
      (Silvapulle, 1992b) is computed. If "score", a score test 
      statistic (Silvapulle, 1996) is computed.
    }
  }
  
  \item{boot}{if \code{"no"} (default), the p-value is based on the 
  F- or chi-square distribution, see details. If \code{"parametric"}, the 
  p-value is computed based on the parametric bootstrap. See \code{p.distr} 
  for available distributions. If \code{"model.based"} (or its alias 
  \code{"residual"}), a model-based bootstrap method is used. 
  Model-based bootstrapping is not supported for the \code{conGLM} object yet, 
  and no bootstrap is available for the \code{conMLM} object. Any other value 
  gives an error.
  }
  
  \item{R}{integer; number of bootstrap draws for \code{boot}. 
  The default value is set to 9999. The bootstrap p-value is the proportion 
  of the (successful) bootstrap draws with a test statistic at least as large 
  as the observed one.}
  
  \item{p.distr}{random generation distribution for the parametric bootstrap. For
  all available distributions see \code{?distributions}. For example,
  if \code{rnorm}, samples are drawn from the normal distribution (default) 
  with mean zero and variance one. If \code{rt}, samples are drawn from 
  a t-distribution. If \code{rchisq}, samples are drawn from a chi-square 
  distribution. The distributional parameters will be passed in via \ldots.}
  
  
  \item{seed}{seed value for the bootstrap (draw \code{b} uses 
  \code{seed + b}). The default value is set to 1234. The random number state 
  of the user is restored afterwards.}
  
  \item{verbose}{logical; if TRUE, information is shown at each 
  bootstrap draw.}
  
  \item{\dots}{additional arguments to be passed to the p.distr function.}
}

\details{
The null-distribution of the (robust) F-test statistic is an F-distribution; 
the (robust) Wald-, the LR- and the (robust) score-test statistics are 
based on chi-square distributions.

Weights: \code{conTest_ceq.conLM} does not support a weighted linear model 
(yet); an error is given if the model was fitted with weights. For a robust 
linear model (rlm), the prior weights enter the robust test statistics in the 
same way as in \code{rlm} (\code{wt.method = "inv.var"} or \code{"case"}).

For a generalized linear model with a non-gaussian family, the parametric 
bootstrap needs a \code{p.distr} that generates valid responses for that 
family (e.g., \code{p.distr = rpois, lambda = 1}); the default \code{rnorm} 
gives an error.
}


\section{Parallel computing}{
  The bootstrap can run in parallel via the \pkg{future} framework, e.g.,
  \code{future::plan(future::multisession, workers = 4)} before the call (this
  requires the suggested packages \pkg{future} and \pkg{future.apply}). The
  former arguments \code{parallel}, \code{ncpus} and \code{cl} have been
  removed; when given, they are ignored with a warning. See the section
  'Parallel computing' in \code{\link{restriktor}}.
}

\value{
  An object of class conTest, for which a print is available. 
  More specifically, it is a list with the following items:
  \item{CON}{a list with useful information about the constraints.}
  \item{Amat}{constraints matrix.}
  \item{bvec}{vector of right-hand side elements.}
  \item{meq}{number of equality constraints.}
  \item{test}{the test statistic that is computed.}
  \item{Ts}{test-statistic value.}
  \item{df}{the degrees of freedom of the test (the number of non-redundant 
  equality constraints).}
  \item{df.residual}{the residual degrees of freedom (F-test only).}
  \item{pvalue}{tail probability for \code{Ts}.}
  \item{b.restr}{restricted regression coefficients.}
  \item{b.unrestr}{unrestricted regression coefficients.}
  \item{boot}{the bootstrap method that is used: \code{"no"}, 
  \code{"parametric"} or \code{"model.based"} (the alias \code{"residual"} 
  is returned as \code{"model.based"}).}
  \item{R2.org}{unrestricted R-squared, not available for objects of class 
  \code{conGLM}.}
  \item{R2.reduced}{restricted R-squared, not available for objects of class 
  \code{conGLM}.}
  \item{model.org}{original model.}
}

\references{
Silvapulle, M. (1992a). Robust tests of inequality constraints and 
one-sided hypotheses in the linear model. \emph{Biometrika}, 
\bold{79}, 621--630.

Silvapulle, M. (1996) Robust bounded influence tests against 
one-sided hypotheses in general parametric models. 
\emph{Statistics and probability letters}, \bold{31}, 45--50.

Silvapulle, M. (1992b). Robust Wald-Type Tests of One-Sided Hypotheses 
in the Linear Model. \emph{Journal of the American Statistical Association}, 
\bold{87}, 156--161.

Silvapulle, M. (1996) Robust bounded influence tests against one-sided hypotheses
in general parametric models. \emph{Statistics and probability letters}, 
\bold{31}, 45--50.

}

\author{Leonard Vanbrabant and Yves Rosseel}


\seealso{ 
  \link[quadprog:solve.QP]{quadprog}, 
  \code{\link{iht}}
}

\examples{
## example 1:
# the data consist of ages (in months) at which an 
# infant starts to walk alone.

# prepare data
DATA1 <- subset(ZelazoKolb1972, Group != "Control")

# fit unrestricted linear model
fit1.lm <- lm(Age ~ -1 + Group, data = DATA1)

# the variable names can be used to impose constraints on
# the corresponding regression parameters.
coef(fit1.lm)

# constraint syntax: assuming that the walking 
# exercises would not have a negative effect of increasing the 
# mean age at which a child starts to walk. 
myConstraints1 <- ' GroupActive = GroupPassive = GroupNo '

iht(fit1.lm, myConstraints1)


# another way is to first fit the restricted model
fit_restr1 <- restriktor(fit1.lm, constraints = myConstraints1)

iht(fit_restr1)

 
# Or in matrix notation.
Amat1 <- rbind(c(-1, 0,  1),
               c( 0, 1, -1))
myRhs1 <- rep(0L, nrow(Amat1)) 
myNeq1 <- 2

iht(fit1.lm, constraints = Amat1,
    rhs = myRhs1, neq = myNeq1)

}