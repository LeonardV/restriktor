\name{evSyn_forest}
\alias{evSyn_forest}
\title{Forest-type plot of the study-specific and final ratios of GORICA weights}
\description{
Creates a forest-type plot for a GORICA evidence synthesis (\code{\link{evSyn}}) based on
(standardized) estimates and their covariance matrices (input type \code{"est_vcov"} or
\code{"escalc"}) or on goric objects (input type \code{"gorica"}): per study, the ratio of GORICA weights of the best hypothesis versus another
hypothesis with its confidence interval (CI; from \code{\link{goric_CI}}), and, at the bottom,
the aggregated (pooled) ratio with its CI (from \code{\link{evSyn_CI}}).

Notably, the final interval regards the confidence interval of the aggregated evidence, not of pooled 
parameter estimates (as done in meta-analysis). Since aggregated evidence changes with the combined 
sample size, the aggregated evidence and its interval may be at another location than the study-/analysis-specific 
evidence and their intervals (it is not a weighted average, as it is for pooled parameter estimates; 
so, unlike in a forest plot of a meta-analysis, the final ratio does not need to lie in between the 
study-specific ratios).
}
\usage{
evSyn_forest(object, vs = NULL, best = NULL, level = 0.95,
             method_study = c("invert", "boot", "delta"),
             method_aggregated = c("boot", "delta", "mc"),
             B = 1000L, seed = NULL, \dots)
}
\arguments{
  \item{object}{an object of class \code{evSyn} from \code{\link{evSyn}}, with
  (standardized) estimates and their covariance matrices or goric objects as input.}
  \item{vs}{character vector with the hypotheses that the best hypothesis is compared
  with (one panel per hypothesis); by default, all other hypotheses in the set.}
  \item{best}{the hypothesis in the numerator of the ratios; by default, the hypothesis
  with the highest final GORICA weight.}
  \item{level}{the confidence level (a single number in between 0 and 1); by default, 0.95.}
  \item{method_study}{the method used for the study-specific CIs, see \code{\link{goric_CI}};
  by default, its recommended method \code{"invert"}.}
  \item{method_aggregated}{the method used for the CI of the aggregated (pooled) ratio, see
  \code{\link{evSyn_CI}}; by default, \code{"boot"}. When the evSyn object already contains
  CIs (\code{evSyn(..., CI = TRUE)}) with the same level and method, these are used.}
  \item{B}{the number of bootstrap draws (per study; a whole number of at least 2).}
  \item{seed}{optional seed for the random number generator. The state of the random number generator 
  of the user is restored afterwards (with and without \code{seed}), so calling this function does not 
  change the random numbers drawn after it.}
  \item{\dots}{not used.}
}
\details{
The studies are shown in the same order and with the same labels as in the evSyn object
(see \code{order_studies} and \code{study_names} in \code{\link{evSyn}}). The study names should be 
unique and differ from \code{"Aggregated (pooled)"}, the label of the aggregated result. The x-axis has a
log scale, and a dashed line denotes a ratio of 1 (equal support). With unequal study weights,
the size of the study points reflects the study weights. As the study-specific
weights in \code{evSyn}, the study-specific ratios do not include the prior IC weights
(\code{priorICweights}); the aggregated ratio does (for goric objects as input, possible prior IC
weights used in these objects are removed from the study-specific ratios).

Open points denote studies in which the two hypotheses have the same fit (i.e., the same 
maximum order-restricted log likelihood, LL in \code{\link{evSyn}}). If one of the two hypotheses is contained in the other (e.g., a
hypothesis in the unconstrained hypothesis), the ratio is then at its bound (determined by the
difference in penalties): its maximum if the best hypothesis is contained in the other one, and
its minimum otherwise; this bound also bounds the CI.

For \code{type_ev = "average"}, the final ratio is shown without a CI in the plot, since the analyses
(of the same data) are dependent. A CI for it, which rests on an assumption about that dependence (by 
default, fully dependent analyses), can be obtained with \code{\link{evSyn_CI}} (or 
\code{evSyn(..., CI = TRUE)}), see its argument \code{rho}.

For a two-level evidence synthesis of dependent studies (\code{evSyn(..., cluster = )} with the 
default \code{dependence = "cluster"}), the clusters are the units of the synthesis. Then, the plot 
shows one row per cluster (in the order of the clusters in the evSyn object), with the studies of 
that cluster below it (in grey). As in the two-level synthesis, the ratio of a cluster is the 
(weighted) geometric mean of the ratios of its studies (with the study weights rescaled within the 
cluster). Its CI treats the studies within a cluster as fully dependent (as \code{\link{evSyn_CI}} 
does); then, the bounds are the (weighted) geometric means of the bounds of its studies. A cluster 
with one study thus has the ratio and CI of that study. (Cf. the forest plot with aggregated 
values for a multilevel model in the metafor package.) For \code{dependence = "rve"}, the studies 
are shown as usual.
}
\value{
A \code{ggplot} object, which can be printed or adjusted further. The plotted data are
available as \code{attr(plot, "forest_data")}.
}
\seealso{\code{\link{evSyn}}, \code{\link{evSyn_CI}}, \code{\link{goric_CI}}}
\author{Rebecca M. Kuiper}
\examples{
est <- list(c(b1 = 0.32, b2 = 0.12, b3 = 0.01),
            c(b1 = 0.25, b2 = 0.15, b3 = 0.04),
            c(b1 = 0.38, b2 = 0.09, b3 = -0.02))
vcov <- rep(list(diag(c(0.010, 0.012, 0.011))), 3)
H <- list(H1 = "b1 > b2 > b3", H2 = "b1 > b2 = b3")
res <- evSyn(est, VCOV = vcov, hypotheses = H)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  evSyn_forest(res, B = 200, seed = 1)
}
}
