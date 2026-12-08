\name{benchmark_tsme}
\alias{benchmark_tsme}
\alias{print.benchmark_tsme}
\title{Parametric-Bootstrap Benchmark for the GORIC(A) of Time-Series Models}
\description{
  \code{benchmark_tsme} benchmarks the GORIC(A) weights of a \code{goric()}
  analysis of an arima or arme object (e.g., about measurement error, ME). Data
  sets are simulated from the fitted model under a population restriction
  (by default: no ME), the model is refitted and the analysis is redone. The
  observed weights are then located in this bootstrap distribution. Unlike
  \code{\link{benchmark}}, this does not assume that the estimates are
  normally distributed, which matters when the ME parameters are weakly
  identified (e.g., a small autoregressive parameter).
}
\usage{
benchmark_tsme(object, pop = NULL, B = 500L, seed = NULL,
               probs = c(0.05, 0.35, 0.50, 0.65, 0.95))

\method{print}{benchmark_tsme}(x, digits = 3, \dots)
}
\arguments{
  \item{object}{output of \code{goric()} for an object of class \code{Arima}
  (\code{\link{goric_arima}}) or \code{arme} (\code{\link{arme}}).}
  \item{pop}{the population restriction(s), in the syntax of the hypotheses,
  e.g., \code{"pme = 0"} or \code{"pme = 0.1"}. The model is fitted under these
  restrictions (order-restricted maximum likelihood) and the data are
  simulated from this fit. Default: no ME (\code{"pme = 0"}, or all
  \code{pmei = 0} for a VAR(1) model).}
  \item{B}{the number of bootstrap samples (a whole number of at least 10).}
  \item{seed}{a seed (optional). If a seed is given, the state of the random
  number generator of the R session is restored when the function is done.}
  \item{probs}{the quantiles of the bootstrap distribution that are reported
  (numbers between 0 and 1).}
  \item{x}{an object of class \code{benchmark_tsme}.}
  \item{digits}{the number of digits to print.}
  \item{...}{not used.}
}
\details{
  Per bootstrap sample, the same hypotheses, comparison, type (GORIC or
  GORICA) and \code{delta} are used as in \code{object}; the covariance matrix
  is obtained via the delta method. The \code{percentile} is the percentage of
  bootstrap samples in which the weight is smaller than or equal to the
  observed weight. With the default population (no ME), a percentile of, say,
  97 for the hypothesis with ME means that such a high weight occurs in only 3
  percent of the samples without ME. This can be used to calibrate a decision
  rule (e.g., conclude 'relevant ME' only above the 95th percentile), which
  keeps the rate of false conclusions at about 5 percent also when the ME
  parameters are weakly identified, at the cost of power.

  A bootstrap sample is dropped when the data cannot be simulated, the model
  cannot be refitted, or the analysis cannot be redone (e.g., because the
  covariance matrix of the estimates cannot be obtained). This need not happen
  at random: for an \code{arme} object, for instance, the covariance matrix
  cannot be obtained when the estimates lie on the bound \code{pme = -1}, so
  it is the samples with a clearly negative estimate of the ME variance that
  are dropped, which cuts off one side of the bootstrap distribution. (No
  covariance matrix is substituted for such a sample: at the bound, the model
  is close to not identified.) Therefore, a warning is given with the number
  of dropped samples and the step in which they were dropped, and, next to the
  percentile among the samples used, the range of the percentile is reported
  (\code{percentile_bounds}): its value if all dropped samples had a weight
  above (\code{lower}) or at or below (\code{upper}) the observed weight. For
  an AR(1) model with ME, the equivalent \code{arima(y, order = c(1, 0, 1))}
  object has no such bound and usually loses (almost) no samples.

  The data are needed: for an arima object, they are taken from the call of
  \code{arima()}, or from the arguments \code{y} (and \code{xreg}) of
  \code{goric()}.
}
\value{
  An object of class \code{benchmark_tsme}, a list with the population
  restriction and estimates (\code{pop}, \code{pop_estimates}), the number of
  bootstrap samples (\code{B}), the number of samples used (\code{B_ok}) and
  dropped (\code{B_dropped}; with \code{drop_reasons}, the number dropped per
  step: \code{simulate}, \code{refit}, \code{goric}), the observed weights
  (\code{observed}), their percentiles among the samples used
  (\code{percentile}) and the bounds of these percentiles when the dropped
  samples are taken into account (\code{percentile_bounds}), the quantiles of
  the bootstrap distribution (\code{quantiles}), and the bootstrap weights
  (\code{draws}).
}
\seealso{\code{\link{goric_arima}}, \code{\link{arme}}, \code{\link{benchmark}}}
\author{Rebecca M. Kuiper and Leonard Vanbrabant}
\examples{
\donttest{
set.seed(123)
n <- 200; phi <- 0.3; rel <- 0.7
sigma2_ME <- (1 / (1 - phi^2)) * (1 - rel) / rel
y <- as.numeric(arima.sim(model = list(ar = phi), n = n)) + rnorm(n, sd = sqrt(sigma2_ME))
fit <- arima(y, order = c(1, 0, 1), method = "ML")

out <- goric(fit, default_hypotheses = "minimum")   # H_ME: pme > 0.1 vs complement
out$result
benchmark_tsme(out, B = 200, seed = 1)              # population: no ME (pme = 0)
benchmark_tsme(out, pop = "pme = 0.1", B = 200, seed = 1)
}
}
\keyword{models}
\keyword{ts}
