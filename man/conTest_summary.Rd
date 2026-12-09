\name{conTest_summary}
\alias{conTest_summary}
\alias{conTest_summary.restriktor}

\title{function for computing all available hypothesis tests

}
\description{conTest_summary computes all available hypothesis tests and returns
an object of class \code{conTest} for which a print function is available. The
\code{conTest_summary} can be used directly and is called by the \code{conTest}
function if \code{type = "summary"}.

In addition to the marginal tests, the summary reports the joint tail
probability of the type B and type A statistics under the shared (least
favorable) null hypothesis \eqn{R\theta = rhs} (Wolak, 1989, Theorem 1; see
\code{\link{iht_joint}}). The joint element is only included when the
marginal p-values are based on the chi-bar-square weights (i.e., no
bootstrap, \code{neq.alt = 0}, and \code{mix_weights} not \code{"none"}).
}

\usage{

\method{conTest_summary}{restriktor}(object, test = "F", ...)

}

\arguments{
  \item{object}{an object of class \code{restriktor}.} 
  
  \item{test}{test statistic; for information about the 
   null-distribution see details.
    \itemize{
      \item for object of class lm; if "F" (default), the classical F-statistic
      is computed. If "Wald", the classical Wald-statistic is computed. If "score", 
      the classical score test statistic is computed. 
      
      \item for object of class rlm; if "F" (default), a robust 
      likelihood ratio type test statistic (Silvapulle, 1992a) is 
      computed. If "Wald", a robust Wald test statistic (Silvapulle, 1992b) 
      is computed. If "score", a score test statistic (Silvapulle, 1996) is 
      computed. 
    }
  }
  
  \item{\dots}{the same arguments as passed to the \code{\link{iht}} function,
  except for \code{type}, of course. Arguments that are not known are ignored 
  with a warning.}
}


\value{
  An object of class conTest, for which a print is available. It is a list 
  with one element per available hypothesis test:
  \item{global}{the global test, see \code{\link{conTestF}} for the items 
  of this list.}
  \item{A}{hypothesis test type A.}
  \item{B}{hypothesis test type B.}
  \item{C}{hypothesis test type C, see \code{\link{conTestC}}. Only if there 
  are no equality constraints, and not for objects of class \code{conMLM}.}
  \item{joint}{the joint test of type A and type B, see description: a list 
  with the items \code{pvalue} (the joint tail probability), \code{wt.bar} 
  (the chi-bar-square weights that are used), \code{Ts.A}, \code{Ts.B} and 
  \code{df.residual}. Only if available.}
  
  Each of the elements \code{global}, \code{A}, \code{B} and \code{C} is 
  itself a list with the results of that test (\code{Ts}, \code{pvalue}, 
  \code{df.residual}, \code{b.restr}, etc.), as returned by 
  \code{iht(object, type = "A")}, for example. If not all restrictions can 
  be active at the same time (e.g., range restrictions), the elements 
  \code{global}, \code{A} and \code{joint} are not available and the object 
  has the attribute \code{not.available}.
}


\references{
Shapiro, A. (1988). Towards a unified theory of inequality-constrained 
testing in multivariate analysis. \emph{International Statistical 
Review} \bold{56}, 49--62.

Silvapulle, M. (1992a). Robust tests of inequality constraints and 
one-sided hypotheses in the linear model. \emph{Biometrika}, 
\bold{79}, 621--630.

Silvapulle, M. (1992b). Robust Wald-Type Tests of One-Sided Hypotheses 
in the Linear Model. \emph{Journal of the American Statistical Association}, 
\bold{87}, 156--161.

Silvapulle, M. and Silvapulle, P. (1995). A score test against 
one-sided alternatives. \emph{American statistical association}, 
\bold{90}, 342--349.

Silvapulle, M. (1996) On an F-type statistic for testing one-sided 
hypotheses and computation of chi-bar-squared weights. 
\emph{Statistics and probability letters}, \bold{28}, 137--141.

Silvapulle, M. (1996) Robust bounded influence tests against 
one-sided hypotheses in general parametric models. 
\emph{Statistics and probability letters}, \bold{31}, 45--50.

Silvapulle, M.J. and Sen, P.K. (2005). \emph{Constrained 
Statistical Inference}. Wiley, New York

Wolak, F. (1987). An exact test for multiple inequality and 
equality constraints in the linear regression model. 
\emph{Journal of the American statistical association}, 
\bold{82}, 782--793.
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
myConstraints1 <- ' GroupActive  < GroupPassive < GroupNo '

iht(fit1.lm, myConstraints1)


# another way is to first fit the restricted model
fit.restr1 <- restriktor(fit1.lm, constraints = myConstraints1)

iht(fit.restr1)

# Or in matrix notation.
Amat1 <- rbind(c(-1, 0,  1),
               c( 0, 1, -1))
myRhs1 <- rep(0L, nrow(Amat1)) 
myNeq1 <- 0

fit1.con <- restriktor(fit1.lm, constraints = Amat1,
                       rhs = myRhs1, neq = myNeq1)
iht(fit1.con)

}