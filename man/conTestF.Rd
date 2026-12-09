\name{conTestF}
\alias{conTestF}
\alias{conTestF.conLM}
\alias{conTestF.conRLM}
\alias{conTestF.conGLM}

\title{F-bar test for iht}
\description{\code{conTestF} tests linear equality and/or 
inequality restricted hypotheses for linear models by F-tests. It can be 
used directly and is called by the \code{conTest} function if \code{test = "F"}.
}

\usage{

\method{conTestF}{conLM}(object, type = "A", neq.alt = 0, 
         boot = "no", R = 9999, p.distr = rnorm, seed = 1234,
         verbose = FALSE, control = NULL, \dots)

\method{conTestF}{conRLM}(object, type = "A", neq.alt = 0, 
         boot = "no", R = 9999, p.distr = rnorm, seed = 1234,
         verbose = FALSE, control = NULL, \dots)

\method{conTestF}{conGLM}(object, type = "A", neq.alt = 0, 
         boot = "no", R = 9999, p.distr = rnorm, seed = 1234,
         verbose = FALSE, control = NULL, \dots)

}

\arguments{
  \item{object}{an object of class \code{conLM}, \code{conRLM} or \code{conGLM}.} 
  
  \item{type}{hypothesis test type "A" (default), "B" or "global". See details 
  for more information. (Hypothesis test type "C" is computed by 
  \code{\link{conTestC}}, or by \code{conTest} with \code{type = "C"}.)}
  
    \item{neq.alt}{integer: number of equality constraints that 
    are maintained under the alternative hypothesis (for hypothesis 
    test type "B"), see example 3. The first 
  \code{neq.alt} equality constraints are maintained; it must be a whole 
  number between 0 (default) and the number of equality constraints. It is 
  not used for the other test types.}
  
    \item{boot}{the null-distribution of these test-statistics 
    (except under type "C") takes the form of a mixture of 
    F-distributions. The tail probabilities can be computed directly 
    via bootstrapping; if \code{"parametric"}, the p-value is 
    computed based on the parametric bootstrap. By default, samples 
    are drawn from a normal distribution with mean zero and variance 
    one. See \code{p.distr} for other distributional options. If 
  \code{"model.based"} (or its alias \code{"residual"}), a model-based 
  bootstrap method is used, in which the residuals of the model under the 
  null hypothesis are resampled. For type "B", the data are generated under 
  the model with all restrictions active (the least favourable null). If not 
  all restrictions can be active at the same time (e.g., the range 
  restriction \code{-1 < x1 < 1}), there is no such null model: both 
  bootstrap methods then generate the data under the restricted estimates 
  (parametric: restricted fitted values plus \code{p.distr} draws multiplied 
  by the residual standard deviation of the unrestricted model, so 
  \code{p.distr} should have variance one). See details. 
    Instead of computing the p-value via simulation, the p-value
    can also be computed using the chi-bar-square weights. If 
    \code{"no"}, the p-value is computed based on the weights 
    obtained via simulation (\code{mix_weights = "boot"}) or using the 
    multivariate normal distribution function (\code{mix_weights = "pmvnorm"}).
    Note that, these weights are already available in the restriktor object and
    do not need to be estimated again. However, there is one exception for objects 
    of class \code{conRLM}: for the p-value of the robust \code{"score"} test, 
    the weights are recalculated.
    }
  
    \item{R}{integer; number of bootstrap draws for \code{boot}. 
    The default value is set to 9999. The bootstrap p-value 
  is the proportion of the (successful) bootstrap draws with a test statistic 
  at least as large as the observed one, see details.}
    
    \item{p.distr}{random generation distribution for the parametric bootstrap. For 
    all available distributions see \code{?distributions}. For example, 
    if \code{rnorm}, samples are drawn from the normal distribution (default) 
    with mean zero and variance one. If \code{rt}, samples are drawn from 
    a t-distribution. If \code{rchisq}, samples are drawn from a chi-square 
    distribution. The distributional parameters will be passed in via \ldots.}
    
    
    \item{seed}{seed value for the bootstrap (draw \code{b} uses \code{seed + b}). 
    The default value is set to 1234. The random number state of the user is 
    restored afterwards.}
    
    \item{verbose}{logical; if TRUE, information is shown at each 
    bootstrap draw.}
    
    \item{control}{a named list of control arguments. It is combined with 
    the control list of the restriktor object; the entries given here take 
    precedence (matched by name). The list is also used for the bootstrap refits. 
      \itemize{
        \item \code{absval} tolerance criterion for convergence 
        (default = 1e-09). Only used for model 
        of class lm.
        \item \code{maxit} the maximum number of iterations for the 
        optimizer (default = 10000). Only used for model of class 
        mlm (not yet supported). 
        \item \code{tol} numerical tolerance value. Estimates 
        smaller than \code{tol} are set to 0.
        \item \code{chunk_size} the chi-bar-square weights are computed for samples 
        of size \code{chunk_size = 5000L}. This process is repeated iteratively 
        until the weights converge (see \code{convergence_crit}) or the maximum 
        is reached, i.e., mix_weights_bootstrap_limit.
        \item \code{convergence_crit} the target Monte Carlo precision of the
       chi-bar-square weights: sampling stops once the 95\% confidence
       half-width of every weight is below this value. The default is 5e-03.}
      }
    
  \item{\dots}{additional arguments that are passed to the \code{p.distr} 
  function (its distributional parameters, e.g., \code{df} for \code{rt}). 
  Note that the maximum number of bootstrap draws for the chi-bar-square 
  weights (\code{mix_weights_bootstrap_limit}) is set via the \code{control} 
  argument of \code{\link{restriktor}}. When called via \code{conTest} or 
  \code{iht}, arguments that are not known are ignored with a warning.}
}


\details{The following hypothesis tests are available:
\itemize{
  \item Type A: Test H0: all constraints with equalities ("=") 
  active against HA: at least one inequality restriction (">") 
  strictly true.
  \item Type B: Test H0: all constraints with inequalities (">") 
  (including some equalities ("=")) active against HA: at least 
  one restriction false (some equality constraints may be 
  maintained).
  \item Type C: Test H0: at least one restriction false ("<") 
  against HA: all constraints strictly true (">"). This test is 
  based on the intersection-union principle (Silvapulle and Sen, 
  2005, chp 5.3). Note that, this test only makes sense in case 
  of no equality constraints.
  \item Type global: equal to Type A but H0 contains additional 
  equality constraints. This test is analogue to the global 
  F-test in lm, where all coefficients but the intercept equal 0.
}

The null-distribution of hypothesis test Type C is based on a 
t-distribution (one-sided). Its power can be poor in case of many 
inequality constraints. Its main role is to prevent wrong 
conclusions from significant results from hypothesis test Type A.

The exact finite sample distribution of the non-robust F-bar 
statistic based on restricted OLS estimates and normally distributed 
errors is a mixture of F-distributions under the null hypothesis 
(Wolak, 1987). The same mixture is used for the LR- and score-test 
statistics, for which it is an approximation: in small samples the 
score-test is conservative, and the LR-test can be liberal or 
conservative depending on the significance level; use 
\code{test = "F"} or a bootstrap p-value for exact or more accurate 
results. In agreement with 
Silvapulle (1992), we found that the results based on these 
mixtures of F-distributions approximate the tail probabilities of 
the robust tests better than their asymptotic distributions. 
Therefore, all p-values for hypothesis test Type \code{"A"}, 
\code{"B"} and \code{"global"} are computed based on mixtures of 
F-distributions. 

Note that, in case of equality constraints only, the 
null-distribution of the (robust) F-test statistics is based on 
an F-distribution. The (robust) Wald- and (robust) score-test 
statistics are based on chi-square distributions.


The bootstrap p-value (\code{boot = "parametric"} or \code{"model.based"}) 
is computed as \eqn{(1 + \#\{T^*_b \ge T\}) / (1 + R)}, with 
\eqn{\#\{T^*_b \ge T\}} the number of successful bootstrap draws with a 
test statistic at least as large as the observed one and \eqn{R} the number 
of successful draws (Davison and Hinkley, 1997, eq. 4.12; the same definition 
as in \code{\link{bootstrapD}}). This estimate cannot be zero: its minimum 
is \eqn{1 / (1 + R)}. 
Bootstrap draws for which the test statistic cannot be computed are left out; 
in that case a warning with the number of successful draws is given. 

Range restrictions. If not all restrictions can be active at the same time, 
e.g., \code{-1 < x1 < 1}, hypothesis test type A and the global test are not 
available. For hypothesis test type B, the p-value based on the mixture of 
F-distributions is then conservative (the mixture is derived for a null 
hypothesis in which all restrictions are active, which cannot occur here); 
at one of the bounds the actual level is about half the nominal level. The 
bootstrap p-values are generated under the restricted estimates in this case 
(see \code{boot}).

Weights. For a weighted linear model, the prior weights enter the F-, LR- 
and score-test statistics. For a robust linear model (rlm), the prior weights 
enter the robust test statistics in the same way as in \code{rlm}: as 
inverse-variance weights (\code{wt.method = "inv.var"}, the default) or as 
case weights (\code{wt.method = "case"}). For a generalized linear model, 
the dispersion in the score-test statistic is the Pearson estimate (as in 
\code{summary.glm}); it is fixed to one for the binomial and poisson family. 

For a generalized linear model, the model-based bootstrap is only available 
for the gaussian family. For the other families, the parametric bootstrap 
needs a \code{p.distr} that generates valid responses for that family 
(e.g., \code{p.distr = rpois, lambda = 1}); the default \code{rnorm} gives an 
error.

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
  \item{meq.alt}{same as input neq.alt.}
  \item{iact}{indices of the active constraints.}
  \item{type}{same as input.}
  \item{test}{the test statistic that is computed.}
  \item{Ts}{test-statistic value.}
  \item{df.residual}{the residual degrees of freedom.}
  \item{pvalue}{tail probability for \code{Ts}. For the bootstrap, the 
  attribute \code{R} is the number of successful bootstrap draws and the 
  attribute \code{Ts.boot} holds the bootstrapped test statistics.}
  \item{b.eqrestr}{equality restricted regression coefficients. 
  Only available for \code{type = "A"} and \code{type = "global"}, 
  else \code{b.eqrestr = NULL}.}
  \item{b.unrestr}{unrestricted regression coefficients.}
  \item{b.restr}{restricted regression coefficients.}
  \item{b.restr.alt}{restricted regression coefficients under HA 
  if some equality constraints are maintained. Only available for 
  \code{type = "B"} else \code{b.restr.alt = NULL}.}
  \item{R2.org}{unrestricted R-squared, not available for objects of class \code{conGLM}.}
  \item{R2.reduced}{restricted R-squared, not available for objects of class \code{conGLM}.}
  \item{boot}{the bootstrap method that is used: \code{"no"}, 
  \code{"parametric"} or \code{"model.based"} (the alias \code{"residual"} 
  is returned as \code{"model.based"}).}
  \item{model.org}{original model.}
}

\references{
Davison, A.C. and Hinkley, D.V. (1997). \emph{Bootstrap Methods and their 
Application}. Cambridge University Press.

Kudo, A. (1963) A multivariate analogue of the one-sided test. 
\emph{Biometrika}, \bold{50}, 403--418.

Silvapulle, M. (1992a). Robust tests of inequality constraints and 
one-sided hypotheses in the linear model. \emph{Biometrika}, 
\bold{79}, 621--630.

Silvapulle, M. (1996) On an F-type statistic for testing one-sided 
hypotheses and computation of chi-bar-squared weights. 
\emph{Statistics and probability letters}, \bold{28}, 137--141.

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

\donttest{ 
  # Or in matrix notation.
  Amat1 <- rbind(c(-1, 0,  1),
                 c( 0, 1, -1))
  myRhs1 <- rep(0L, nrow(Amat1)) 
  myNeq1 <- 0
  
  iht(fit1.lm, constraints = Amat1,
      rhs = myRhs1, neq = myNeq1)
}            

#########################
## Artificial examples ##
#########################
# generate data
n <- 10
means <- c(1,2,1,3)
nm <- length(means)
group <- as.factor(rep(1:nm, each = n))
y <- rnorm(n * nm, rep(means, each = n))
DATA2 <- data.frame(y, group)

# fit unrestricted linear model
fit2.lm <- lm(y ~ -1 + group, data = DATA2)
coef(fit2.lm)

## example 2: increasing means
myConstraints2 <- ' group1 < group2 < group3 < group4 '

# compute F-test for hypothesis test Type A and compute the tail 
# probability based on the parametric bootstrap. We only generate 9 
# bootstrap samples in this example; in practice you may wish to 
# use a much higher number.
iht(fit2.lm, constraints = myConstraints2, type = "A", 
    boot = "parametric", R = 9)


# or fit restricted linear model
fit2.con <- restriktor(fit2.lm, constraints = myConstraints2)

iht(fit2.con)

# increasing means in matrix notation.
Amat2 <- rbind(c(-1, 1, 0, 0),
               c( 0,-1, 1, 0),
               c( 0, 0,-1, 1))
myRhs2 <- rep(0L, nrow(Amat2)) 
myNeq2 <- 0

iht(fit2.con, constraints = Amat2, rhs = myRhs2, neq = myNeq2, 
    type = "A", boot = "parametric", R = 9)

## example 3:
# combination of equality and inequality constraints.
myConstraints3 <- ' group1  = group2
                    group3  < group4 '

iht(fit2.lm, constraints = myConstraints3, type = "B", neq.alt = 1)

# fit restricted model and compute model-based bootstrapped 
# standard errors. We only generate 9 bootstrap samples in this 
# example; in practice you may wish to use a much higher number.
# Note that, a warning message may be thrown because the number of 
# bootstrap samples is too low.
fit3.con <- restriktor(fit2.lm, constraints = myConstraints3, 
                       se = "boot.model.based", B = 9)
iht(fit3.con, type = "B", neq.alt = 1)


## example 4:
# restriktor can also be used to define effects using the := operator 
# and impose constraints on them. For example, is the 
# average effect (AVE) larger than zero?
# generate data
n <- 30
b0 <- 10; b1 = 0.5; b2 = 1; b3 = 1.5
X <- c(rep(c(0), n/2), rep(c(1), n/2))
set.seed(90) 
Z <- rnorm(n, 16, 5)
y <- b0 + b1*X + b2*Z + b3*X*Z + rnorm(n, 0, sd = 10) 
DATA3 = data.frame(cbind(y, X, Z))

# fit linear model with interaction
fit4.lm <- lm(y ~ X*Z, data = DATA3)

# constraint syntax
myConstraints4 <- ' AVE := X + 16.86137*X.Z; 
                    AVE > 0 '

iht(fit4.lm, constraints = myConstraints4)

# or
fit4.con <- restriktor(fit4.lm, constraints = ' AVE := X + 16.86137*X.Z; 
                                                AVE > 0 ')
iht(fit4.con)
}