\name{arme}
\alias{arme}
\alias{goric.arme}
\alias{print.arme}
\alias{coef.arme}
\alias{vcov.arme}
\alias{logLik.arme}
\alias{nobs.arme}
\title{AR(p) and VAR(1) Models with Measurement Error, and their GORIC(A)}
\description{
  \code{arme} fits an AR(p) model (one variable) or a VAR(1) model (two or more
  variables) with measurement error (ME) by exact Gaussian maximum likelihood.
  The ME variances are not restricted to be positive, such that hypotheses
  like 'the ME variance is positive' can be evaluated against their complement
  with \code{goric()}. For one variable and p = 1, the model is equivalent to
  an ARMA(1,1) model; see \code{\link{goric_arima}}. The notation follows
  Schuurman, Houtveen and Hamaker (2015).
}
\usage{
arme(y, p = 1L, start = NULL, control = list())

\method{goric}{arme}(object, ..., hypotheses = NULL, comparison = NULL,
      type = "gorica",
      default_hypotheses = c("relevance", "minimum", "zero", "sign"),
      delta = 0.1, sensitivity = FALSE,
      delta_values = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50),
      VCOV_method = c("delta", "bootstrap"),
      B = 1000L, seed = NULL, boot_trim = 0.025,
      sample_nobs = NULL, debug = FALSE)

\method{print}{arme}(x, digits = max(3, getOption("digits") - 4), \dots)
}
\arguments{
  \item{y}{a numeric vector or univariate time series (AR(p) model), or a
  numeric matrix or data frame with one column per variable (VAR(1) model). No
  missing values are allowed; the time points are assumed to be equally
  spaced. The number of observed values should exceed the number of
  parameters.}
  \item{p}{the order of the autoregressive part: a positive whole number (only
  \code{p = 1} for more than one variable).}
  \item{start}{optional starting values: a numeric vector with one (finite)
  value per parameter, in the order of the parameters (see 'Details').}
  \item{control}{a list of control parameters passed to
  \code{\link[stats]{optim}} (method \code{"BFGS"}).}
  \item{object}{an object of class \code{arme}.}
  \item{x}{an object of class \code{arme}.}
  \item{digits}{the number of significant digits to use when printing.}
  \item{...}{further arguments passed to \code{\link{goric}}.}
  \item{hypotheses, comparison, type, default_hypotheses, delta, sensitivity,
  delta_values, VCOV_method, B, seed, boot_trim, sample_nobs, debug}{as in
  \code{\link{goric_arima}}.}
}
\details{
  \bold{Model.} For one variable:
  \deqn{y_t = \mu + \tilde{y}_t + \omega_t, \quad \omega_t \sim N(0, \sigma^2_{ME}),
        \qquad \tilde{y}_t = \phi_1 \tilde{y}_{t-1} + \dots + \phi_p \tilde{y}_{t-p}
        + \epsilon_t, \quad \epsilon_t \sim N(0, \sigma^2_{DE}).}{y_t = mu + ytilde_t
        + omega_t, omega_t ~ N(0, sigma2_ME); ytilde_t = phi_1 ytilde_{t-1} + ...
        + phi_p ytilde_{t-p} + epsilon_t, epsilon_t ~ N(0, sigma2_DE).}
  For k variables:
  \deqn{y_t = \mu + \tilde{y}_t + \omega_t, \quad \omega_t \sim N(0,
        diag(\sigma^2_{ME,1}, \dots, \sigma^2_{ME,k})), \qquad
        \tilde{y}_t = \Phi \tilde{y}_{t-1} + \epsilon_t, \quad
        \epsilon_t \sim N(0, \Sigma_{DE}).}{y_t = mu + ytilde_t + omega_t,
        omega_t ~ N(0, diag(sigma2_ME1, ..., sigma2_MEk)); ytilde_t = Phi
        ytilde_{t-1} + epsilon_t, epsilon_t ~ N(0, Sigma_DE).}
  Here, \eqn{\tilde{y}_t}{ytilde_t} is the latent (true-score) process,
  \eqn{\epsilon_t}{epsilon_t} the dynamic error (DE; it carries over to later
  time points) and \eqn{\omega_t}{omega_t} the measurement error (ME; white
  noise). The variance of \eqn{\tilde{y}_t}{ytilde_t} is
  \eqn{\sigma^2_{state}}{sigma2_state}, that of \eqn{y_t} is
  \eqn{\sigma^2_{total} = \sigma^2_{state} + \sigma^2_{ME}}{sigma2_total =
  sigma2_state + sigma2_ME}, the proportion of ME variance is
  \eqn{pme = \sigma^2_{ME} / \sigma^2_{total}}{pme = sigma2_ME / sigma2_total}
  (\eqn{\lambda}{lambda} in Schuurman et al., 2015) and the reliability is
  \eqn{rel = 1 - pme}.
  The log-likelihood is computed with the Kalman filter, started from the
  stationary distribution of the latent process. The ME variances may be negative, as
  long as the implied covariance matrix of the data is positive definite and
  \code{pme >= -1} (i.e., the variance of the latent process is at most twice
  the variance of y). Without the latter bound, a large negative ME variance
  combined with a large variance of the latent process can mimic other dynamics and give
  degenerate solutions, especially for a VAR(1) model. The
  covariance matrix of the estimates is the inverse of the (numerical) Hessian;
  when it cannot be obtained (e.g., for estimates on the bound \code{pme = -1},
  or when the model is nearly not identified), a warning is given and
  \code{vcov} contains missing values. A warning is also given when the
  optimizer did not converge (the convergence code of
  \code{\link[stats]{optim}} is stored in \code{convergence}); the printed
  output then contains a note.

  \bold{Parameters} that can be used in hypotheses (\code{goric()}):
  \itemize{
    \item one variable: \code{mu}, \code{phi} (p = 1) or \code{phi1}, ...,
          \code{phip}, \code{sigma2_DE}, \code{sigma2_ME}; and the derived
          \code{sigma2_state}, \code{sigma2_total}, \code{pme} and \code{rel}.
    \item k variables: \code{mu1}, ..., \code{Phi11}, \code{Phi12}, ...
          (\code{Phiij}: the effect of variable j at t - 1 on variable i at t),
          \code{Sigma_DE11}, \code{Sigma_DE21}, \code{Sigma_DE22}, ...
          (the lower triangle of \eqn{\Sigma_{DE}}{Sigma_DE}),
          \code{sigma2_ME1}, ...; and the derived \code{sigma2_state1}, ...,
          \code{sigma2_total1}, ..., \code{pme1}, ... and \code{rel1}, ....
  }

  \bold{Default hypotheses} (see also \code{\link{goric_arima}}). For one
  variable, the same sets as for an ARMA(1,1) arima object. For k variables:
  \itemize{
    \item \code{"relevance"}: per pattern of variables with relevant ME
          (\code{pmei > delta}) and negligible ME (\code{-delta < pmei < delta}),
          e.g., for two variables \code{H_negl}, \code{H_ME1}, \code{H_ME2} and
          \code{H_ME12}, with the unconstrained hypothesis as failsafe;
    \item \code{"minimum"}: \code{H_ME}: all \code{pmei > delta}, versus its
          complement;
    \item \code{"zero"}: \code{H0}: all \code{sigma2_MEi = 0} and \code{Hpos}:
          all \code{sigma2_MEi > 0}, with the unconstrained hypothesis as
          failsafe;
    \item \code{"sign"}: \code{Hpos}: all \code{sigma2_MEi > 0}, versus its
          complement.
  }

  The GORIC (\code{type = "goric"}) uses the order-restricted maximum
  log-likelihood of the model (see \code{\link{goric_arima}}); the default is
  the GORICA. For a VAR(1) model, the GORIC takes some time (a constrained
  optimization per hypothesis).
}
\value{
  \code{arme} returns an object of class \code{arme}, a list with, a.o.,
  \code{coefficients}, \code{vcov}, \code{loglik}, \code{nobs}, \code{derived}
  (the derived parameters), \code{p} (the order, an integer), \code{convergence}
  (the convergence code of \code{optim}; 0 = converged) and the data. \code{goric.arme} returns an object
  of class \code{goric_arme} (see \code{\link{goric_arima}} for its
  elements).
}
\references{
  Schuurman, N. K., Houtveen, J. H., and Hamaker, E. L. (2015). Incorporating
  measurement error in n = 1 psychological autoregressive modeling.
  \emph{Frontiers in Psychology, 6}, 1038. \doi{10.3389/fpsyg.2015.01038}
}
\seealso{\code{\link{goric_arima}}, \code{\link{benchmark_tsme}}, \code{\link{goric}}}
\author{Rebecca M. Kuiper and Leonard Vanbrabant}
\examples{
## One variable: AR(1) with ME (reliability 0.7, sigma2_DE = 1)
set.seed(123)
n <- 300; phi <- 0.6; rel <- 0.7
sigma2_ME <- (1 / (1 - phi^2)) * (1 - rel) / rel
y <- 5 + as.numeric(arima.sim(model = list(ar = phi), n = n)) + rnorm(n, sd = sqrt(sigma2_ME))

fit1 <- arme(y)
fit1
goric(fit1)                      # default 'relevance' set, GORICA
goric(fit1, type = "goric")      # likelihood-based GORIC

## AR(2) with ME, own hypotheses
fit2 <- arme(y, p = 2)
goric(fit2, hypotheses = list(H1 = "phi1 > 0; phi2 < 0; pme > delta"))

\donttest{
## Two variables: VAR(1) with ME in the first variable only
Phi      <- matrix(c(0.5, 0.2, -0.1, 0.4), 2, byrow = TRUE)
Sigma_DE <- matrix(c(1, 0.3, 0.3, 1), 2)
n <- 300
x <- matrix(0, n + 100, 2)
for (t in 2:(n + 100)) x[t, ] <- Phi \%*\% x[t - 1, ] + t(chol(Sigma_DE)) \%*\% rnorm(2)
x <- x[-(1:100), ]
Y <- x + cbind(rnorm(n, sd = 0.8), 0)
colnames(Y) <- c("stress", "mood")

fit_v <- arme(Y)
fit_v
goric(fit_v)                     # which variables have relevant ME?
goric(fit_v, hypotheses = list(H1 = "Phi12 > 0; Phi21 < 0"))
}
}
\keyword{models}
\keyword{ts}
