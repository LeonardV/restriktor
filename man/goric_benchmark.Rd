\name{benchmark_functions}
\alias{benchmark}
\alias{benchmark_means}
\alias{benchmark_asymp}
\alias{print.benchmark}
\alias{plot.benchmark}
\title{Benchmark Functions for GORIC(A) Analysis}
\description{
  The `benchmark` functions perform benchmarking for models using the 
  Generalized Order-Restricted Information Criterion (Approximation) (GORIC(A)). 
}
\usage{
  benchmark(object, model_type = c("asymp", "means"), \dots)
  
  benchmark_means(object, pop_es = NULL, ratio_pop_means = NULL,
                  group_size = NULL, alt_group_size = NULL, Href = NULL,
                  quant = NULL, iter = NULL,
                  control = list(),
                  ncpus = 1, seed = NULL,
                  iter_adequacy_band = c(0.495, 0.505),
                  iter_stability_tol = 1,
                  iter_min = 500, iter_step = 100, iter_max = 2000,
                  hypo_rate_threshold = 1,
                  threshold_rlw = 1, priorICweights = NULL, \dots)

  benchmark_asymp(object, pop_est = NULL, sample_size = NULL,
                  alt_sample_size = NULL, Href = NULL, H_NE = NULL,
                  quant = NULL, iter = NULL,
                  control = list(),
                  ncpus = 1, seed = NULL,
                  iter_adequacy_band = c(0.495, 0.505),
                  iter_stability_tol = 1,
                  iter_min = 500, iter_step = 100, iter_max = 2000,
                  hypo_rate_threshold = 1,
                  threshold_rlw = 1, priorICweights = NULL, \dots)
  
  \method{print}{benchmark}(x, output_type = c("rgw", "gw", "lw", "rlw", "ld",
                                               "rgw_log", "rlw_log", "all"),
                            hypo_rate_threshold = NULL, threshold_rlw = NULL,
                            color = NULL, percentiles = NULL, ...)
  
  \method{plot}{benchmark}(x, output_type = c("rgw", "rlw", "gw", "ld"), 
                           percentiles = NULL, x_lim = c(), log_scale = FALSE,
                           opacity = 0.50, nrow_grid = NULL, ncol_grid = 1, 
                           distr_grid = FALSE, ...)
}
\arguments{
  \item{object}{An object of class \code{con_goric} (a GORIC(A) object from the \code{goric} function).}
  \item{model_type}{If "means", the benchmarks are based on the (adjusted) group
  means, else model_type = "asymp" (default). For "means" with a GORIC(A) object
  based on an \code{lm} object, the model may contain an intercept, multiple
  factors and/or covariates: the group means are then derived from the
  parameters (see \code{\link{group_means}}). See details for more information.}
  \item{x}{An object of class \code{benchmark} (i.e., of class
  \code{benchmark_means} or \code{benchmark_asymp}).}
  \item{pop_es}{A scalar or a vector of population Cohen's f (effect-size) values
  (non-negative numbers; no missing values).
  By default, it benchmarks ES = 0 (labelled \code{"No effect"} in the output,
  since Cohen's f = 0 is a true absence of effect) and the observed Cohen's f.
  The values are used in increasing order (their names, if any, are kept): the
  populations in the output are sorted by effect size, whatever the order in which
  they were specified. Consequently, if none of the populations is named 
  \code{"Observed"}, the reference population for the overlap and for the
  \dQuote{Pctl. median ref. pop.} column is the one with the largest effect size
  (see \code{overlap$reference}). 
  \code{pop_es} is only used for \code{model_type = "means"}; for 
  \code{model_type = "asymp"}, use \code{pop_est} (specifying \code{pop_es} 
  there gives an error).}
  \item{pop_est}{A 1 x k vector or an n x k matrix (or data frame) of population
  estimates to benchmark; the row names are the names of the populations 
  (duplicated names are made unique). By default, estimates are determined based on replacing
  the inequalities by equalities for the best hypothesis (labelled
  \code{"No inequalities"} in the output -- not \code{"No effect"}, since setting
  the inequality constraints to equalities is not the same as a true absence of
  effect: the equality-constrained point can still represent a real, nonzero
  effect) and the observed estimates from the sample are used. It should contain
  at least one population and no missing or infinite values. Constants 
  (cut-offs) are kept: e.g., \code{b1 - b2 > 0.1} becomes \code{b1 - b2 = 0.1}.
  A range restriction becomes an equality at the middle of the range: e.g., 
  \code{-0.2 < b1 < 0.5} becomes \code{b1 = 0.15}. Equalities that are 
  implied by the others (e.g., \code{a = c} in \code{a > b > c; a > c}) are 
  left out.}
  \item{ratio_pop_means}{A 1 x k vector denoting the relative difference
  between the k group means. Note that a ratio of \code{c(3, 2, 1)} gives the 
  same as \code{c(1, 0, -1)}, as the consecutive relative differences are 1 in 
  both ratios. By default, the relative differences from the data are used.
  The order of the groups is that of \code{group_means(model)} (in the output:
  \code{names(group_means_observed)}).}
  \item{group_size}{If the GORICA object is based on estimates and their covariance 
  matrix (instead of on a model/fit object), this should be a 1 x k vector 
  or a scalar to denote the group sizes. If a scalar is specified, it is assumed 
  that each group is of that size. 
  If the GORICA object is based on a weighted fit (\code{lm(..., weights = )}), 
  the weights are rescaled to a mean of 1 and the group sizes are the effective 
  group sizes (the sums of the rescaled weights per group); the residual variance 
  is then that of an observation with an average weight. As a result, the effect 
  size (Cohen's f) and the benchmarks do not depend on the scale of the weights, 
  and equal weights give the same results as an unweighted fit.}
  \item{alt_group_size}{An 1 x k vector or a scalar to denote alternative 
  group sizes, if you want to use sizes different from those in the data. This 
  can be used, for example, to see the values to which the GORIC(A) weights will 
  converge (and thus to see the maximum value of the weights). If a scalar is 
  specified, it is assumed that each group is of that size. By default, the group 
  sizes from the data are used. The observed effect size (Cohen's f) in the output 
  is always based on the group sizes of the data; Cohen's f of the observed means 
  for the alternative group sizes is reported separately.}
  \item{sample_size}{A scalar to denote the (total) sample size, or a vector with 
  one sample size per parameter (e.g., the group sizes, when the parameters are 
  group means). Only used if 
  the GORIC object is based on estimates and their covariance matrix (instead 
  of on a model/fit object) or \code{alt_sample_size} is not \code{NULL}. 
  If the sample size is available from the GORIC object (for a fitted model: the 
  sample size of that model, or, when \code{missing = "fiml"} was used in
  \code{goric}, the number of cases used by FIML), that one is used and \code{sample_size} is ignored; 
  this is then reported in a message and in the printed output. 
  For a fitted model, the covariance matrix of the estimates is based on the sample size 
  of that model; if another \code{sample_nobs} was specified in \code{goric}, that value 
  is used for the penalties (\code{type = "goricac"}), as in \code{goric} itself.}
  \item{alt_sample_size}{A scalar to denote an alternative sample size if you 
  want to use a different sample size from the one in the data. This can be used, 
  for example, to see the values to which the GORIC(A) weights will converge 
  (and thus to see the maximum value of the weights). 
  Like \code{sample_size}, it can also be a vector with one value per parameter 
  (e.g., alternative group sizes); then, the covariance matrix of the estimates is 
  rescaled per parameter (\eqn{D V D}, with \eqn{D} the diagonal matrix with the 
  square roots of the ratios of the original and alternative sample sizes). 
  If \code{sample_size} contains one value per parameter and \code{alt_sample_size} 
  is a single number, that number is used for each parameter (e.g., each group).
  The reverse, a single original sample size (e.g., the total sample size of a 
  fitted model) with one alternative sample size per parameter, gives an error; 
  then, use the estimates and their covariance matrix as input to \code{goric} 
  and specify \code{sample_size} per parameter as well.}
  \item{Href}{The reference hypothesis the benchmark is computed relative to:
  either its name (as it appears in \code{object$result$model}, e.g.
  \code{"H1"}) or its 1-based row index in that same order. This includes the
  safeguard rows \code{"unconstrained"} and \code{"complement"} (or
  \code{"Complement of <add_Hc>"} for a \code{goric(..., add_Hc = ...)}
  object). By default (\code{NULL}), the best-supported hypothesis overall is
  used, exactly as before this argument existed. In \code{benchmark_asymp}
  (\code{model_type = "asymp"}), setting \code{Href} explicitly also determines
  the default \code{"No inequalities"} baseline population (see \code{pop_est}),
  unless overridden by \code{H_NE} (see below). In \code{benchmark_means}
  (\code{model_type = "means"}), \code{Href} does not affect the populations:
  the \code{"No effect"} baseline population (see \code{pop_es}) always has
  effect size 0, that is, equal group means, whatever the hypotheses are; there,
  \code{Href} only determines the hypothesis the output is computed relative to.
  Wherever the benchmark
  output would otherwise say \dQuote{Preferred Hypothesis}, it says
  \dQuote{Reference Hypothesis} instead whenever \code{Href} was set to a
  hypothesis other than the best-supported one -- and in that case
  \code{\link{print.benchmark}} reports both names, e.g.
  \code{"Reference Hypothesis: H2 (best-supported overall: H1)"}, so neither
  reading is left implicit. If \code{Href}/the best-supported hypothesis
  points at the \code{"unconstrained"} safeguard row, the \code{"No
  inequalities"} population falls back to the best-supported of the
  \emph{specified} hypotheses, with a message (since this may not be obvious);
  if it points at the \code{"complement"} (or \code{"Complement of
  <add_Hc>"}) safeguard row, the fallback is the (single, or \code{add_Hc})
  reference hypothesis itself, silently, since that is unambiguous.}
  \item{H_NE}{\code{benchmark_asymp} only. Overrides, independently of
  \code{Href}, which hypothesis the \code{"No inequalities"} baseline
  population is projected from -- accepting the same name-or-index values and
  safeguard-row eligibility as \code{Href}. Use this when you want the
  benchmark output itself computed relative to one hypothesis (via
  \code{Href}) while the \code{"No inequalities"} population is still built
  from a different one. By default (\code{NULL}), the baseline follows
  \code{Href} (or, if that is also \code{NULL}, the best-supported hypothesis
  overall), exactly as before \code{Href}/\code{H_NE} existed.}
  \item{quant}{Quantiles for benchmarking results: a numeric vector of proportions 
  between 0 and 1 (e.g., \code{c(0.05, 0.50, 0.95)}; not percentages). 
  Defaults 5\%, 35\%, 50\%, 65\%, 95\%.}
  \item{iter}{The number of iterations (draws) for benchmarking. By default
  (\code{NULL}), the number of draws is set automatically: the benchmark starts with
  \code{iter_min} draws and adds \code{iter_step} draws at a time (keeping the earlier
  ones), until the percentile of the sample value within the benchmark distribution of
  the \code{"Observed"} population has stabilized (see \code{iter_stability_tol}) or
  \code{iter_max} draws are reached. If a number is given, exactly that many draws are
  used; a message is then given if that percentile has not (yet) stabilized (see
  \code{iter_stability_tol}). If there is no \code{"Observed"} population (i.e., when
  \code{pop_es} or \code{pop_est} is specified without a population named
  \code{"Observed"}), the stopping rule cannot be applied and \code{iter_min} draws are
  used (when \code{iter = NULL}).}
  \item{iter_min}{The number of draws to start with when \code{iter = NULL}. Defaults to
  \code{500}.}
  \item{iter_step}{The number of draws added per round when \code{iter = NULL}.
  Defaults to \code{100}.}
  \item{iter_max}{The maximum number of draws when \code{iter = NULL}. Defaults to
  \code{2000}.}
  \item{iter_stability_tol}{The tolerance, in percentage points, used to decide whether
  the percentile has stabilized: this is the case when, for both the GORIC(A) weights
  and the log-likelihood weights, the percentile of the sample value changed by less
  than \code{iter_stability_tol} after the last \code{iter_step} draws (when
  \code{iter = NULL}) or over the last 20\% of the draws (when \code{iter} is given).
  Defaults to \code{1}.}
  \item{iter_adequacy_band}{A numeric vector of length 2 with the bounds of the band
  around the median (0.5) used in an informational check of whether the sample value
  lies at the median of the benchmark distribution of the \code{"Observed"} population
  (returned as \code{median_bias_check_gw} and \code{median_bias_check_lw}). It is not
  used to decide on the number of draws. Defaults to \code{c(0.495, 0.505)}.}
  \item{hypo_rate_threshold}{A numeric value (one number >= 0) specifying the threshold for the 
  hypothesis rate. The function calculates the proportion of ratio-of-goric-weights 
  that exceeds this threshold. Defaults to 1 in \code{benchmark_means} and
  \code{benchmark_asymp}. In \code{print}, the default (\code{NULL}) uses the threshold
  stored in the object; another value recomputes the rate for that print call only,
  without rerunning the benchmark. See the note on the hypothesis rate.}
  \item{threshold_rlw}{A numeric value (one number >= 0) specifying the threshold for the rlw rate: the
  proportion of ratio-of-log-likelihood-weights that exceeds this threshold. Defaults
  to 1 in \code{benchmark_means} and \code{benchmark_asymp}. In \code{print}, the
  default (\code{NULL}) uses the threshold stored in the object; another value
  recomputes the rate for that print call only. See the note on the hypothesis rate.}
  \item{control}{A list of control parameters. For more information, see details \link{goric}.}
  \item{ncpus}{Number of CPUs to use for parallel processing (a single whole number 
  >= 1). Defaults to \code{1}.
  To determine the number of cores of your machine, one can use
  \code{parallel::detectCores()}; then use (at most) that number minus one or two, 
  e.g., \code{ncpus = max(1, parallel::detectCores() - 2)} (the \code{max(1, ...)} 
  ensures at least one CPU on machines with only one or two cores).
  See details for more information.}
  \item{seed}{A seed for random number generation, to make the benchmark 
  reproducible. If a seed is given, the state of the random number generator of the 
  R session is restored when the function is done, so the random numbers drawn 
  afterwards are not affected by the benchmark. Without a seed (\code{NULL}), the 
  draws come from (and advance) the random number stream of the session.}
  \item{priorICweights}{Optional prior model probabilities used in the re-calculated and simulated 
  GORIC(A) values (and thus in the benchmark GORIC(A) weights and ratios of weights). 
  By default (\code{NULL}), the ones of \code{object} are used (i.e., \code{object$priorICweights}, 
  which are equal weights unless specified otherwise in \code{goric}), such that the benchmarks 
  are based on the same prior model probabilities as the sample values. 
  See \code{priorICweights} in \link{goric} for the required number of elements.}
  \item{output_type}{A character vector specifying the type of output to print 
  or plot. Options are \code{"gw"} (GORIC(A) weights), \code{"lw"} (log-likelihood
  weights; print only), \code{"rgw"} (ratio of GORIC(A) weights), \code{"rlw"} (ratio of
  log-likelihood weights, which equals the ratio of the likelihood values and
  \eqn{\exp}{exp} of the difference in log-likelihood values), \code{"ld"}
  (difference in log-likelihood values), \code{"rgw_log"} and \code{"rlw_log"} (natural
  logarithm of the ratio of GORIC(A) weights and of the ratio of log-likelihood weights,
  respectively; print only), and \code{"all"} (all of these; print only). Defaults to
  \code{"rgw"} for both print and plot. In \code{plot}, only one output type is plotted
  at a time; use \code{log_scale = TRUE} to plot the ratios on a log10 scale.}
  \item{color}{Should the printed output be coloured (ANSI colour codes)? By default 
  (\code{NULL}), colours are only used when the output goes to a console that is 
  expected to show them: in an interactive session, not within R Markdown / knitr, 
  not when the output is captured or diverted (\code{capture.output()}, 
  \code{sink()}), not in the Windows R GUI or a \code{"dumb"} terminal, and not 
  when the environment variable \code{NO_COLOR} is set. \code{color = TRUE} or 
  \code{color = FALSE} switches the colours on or off regardless; the default can 
  also be set with \code{options(restriktor.color = TRUE)} (or \code{FALSE}). 
  (Via the dots, \code{print} also accepts \code{output_format}: 
  \code{"console"} (default), \code{"html"} or \code{"latex"}, for the type of 
  colour markup; for \code{"html"} and \code{"latex"} the markup is used unless 
  \code{color = FALSE}.)}
  \item{opacity}{The opacity of the density curves in \code{plot}. Values range from 0
  to 1, with lower values corresponding to more transparent colors. Defaults to
  \code{0.50}. (This argument used to be called \code{alpha}; \code{alpha} still works
  for now, with a deprecation warning, but may be removed in a future version.)}
  \item{nrow_grid}{An integer value (>= 1) representing the number of rows in the grid 
  layout in which the plots are drawn; by default (\code{NULL}) it follows from the 
  number of plots and \code{ncol_grid}.}
  \item{ncol_grid}{An integer value (>= 1) representing the number of columns in the grid 
  layout (default 1). \code{nrow_grid * ncol_grid} should be at least the number of 
  plots (one per comparison of hypotheses).}
  \item{distr_grid}{If TRUE, the facet_grid function is used to create a grid of separate plots for each effect-size (estimates).}
  \item{percentiles}{A numeric vector specifying the percentiles to be shown (by
  \code{print} and \code{plot}), as proportions between 0 and 1 (e.g., 
  \code{c(0.05, 0.95)}). By default (\code{NULL}) the percentiles are inherited
  from the quantiles used for benchmarking, see \code{quant}; other values are
  recomputed from the stored draws, without rerunning the benchmark.}
  \item{x_lim}{A numeric vector of length 2 specifying the x-axis limits. Defaults to \code{c()}.}
  \item{log_scale}{logical, If TRUE, The x-axis is transformed using a base-10 logarithmic scale.
        This transformation adjusts the way the data is visualized on the x-axis, but does not 
        alter the underlying data values themselves. Not available for 
        \code{output_type = "ld"} (an error is given): the differences in 
        log-likelihood values can be negative or zero.}
  \item{\ldots}{See \link{goric}.}
}

\details{
  The function \code{benchmark_asymp} is named as such because it generates data from a 
  multivariate normal distribution with means equal to the population parameter 
  estimates and a covariance matrix derived from the original data. This is based 
  on the assumption that parameter estimates are asymptotically normally distributed. 
  This assumption is valid for many statistical models, including parameters from 
  a generalized linear model (GLM). In such models, as the sample size increases, 
  the distribution of the parameter estimates tends to a normal distribution, 
  allowing us to utilize the multivariate normal distribution for benchmarking.

  \code{benchmark_means} benchmarks the group means of a given GORIC(A) object 
  by evaluating various population effect sizes and comparing the observed 
  group means against these benchmarks.
  The effect size is Cohen's f of the group means \eqn{\mu_j} (with group
  sizes \eqn{N_j}): \eqn{f^2 = SSB / SSW = \sum_j N_j (\mu_j - \bar{\mu})^2 / \sum_j N_j s^2_j},
  with \eqn{\bar{\mu}} the weighted mean of the group means and \eqn{s^2_j}
  the residual variance (based on N, so that SSW is the residual sum of
  squares). If the GORIC(A) object is based on estimates and their covariance
  matrix, \eqn{s^2_j = N_j} times the variance of the j-th estimate, so then
  the covariance matrix should be based on N (not N - k).
  The population group means are \eqn{\bar{\mu} + c (\mu_j - \bar{\mu})}
  (or based on \code{ratio_pop_means}), with \eqn{c} such that their effect
  size equals \code{pop_es}. If the GORIC(A) object is based on an \code{lm}
  object, the group means are derived from the parameters via
  \code{\link{group_means}}, such that the model may contain an intercept,
  multiple factors (with or without interaction) and/or covariates (the group
  means are then adjusted means at 0 for the covariates). The data are then
  simulated for the parameters of the model (the ones in the hypotheses),
  where the population values of the parameters are such that they imply the
  population group means. If the GORIC(A) object is based on estimates and
  their covariance matrix, the estimates should be the group means (so, no
  intercept) and \code{group_size} should be specified.
  \code{benchmark_asymp} benchmarks the population estimates of a given 
  GORIC(A) object by evaluating various population estimates and comparing them 
  against the observed estimates.
  
  \code{print.benchmark} prints the results of benchmark analyses performed on 
  objects of class \code{benchmark}.
  
  \code{plot.benchmark} generates density plots for benchmark analyses of objects 
  of class \code{benchmark}. 
  
  The benchmark function leverages the \pkg{future} package for parallel processing, 
  allowing users to speed up computations by distributing tasks across multiple 
  cores or machines. If \code{ncpus > 1} and the user did not specify a 
  parallelization plan (i.e., the current plan is \code{sequential}, the default), 
  a plan with \code{ncpus} workers is set up for the duration of the call (and the 
  original plan is restored afterwards), based on the user's operating system: 
  on Windows, \code{multisession}, which creates separate R sessions for each 
  parallel task; on Unix-like systems (such as Linux and macOS), \code{multicore}, 
  which uses forked R processes to avoid the overhead of setting up separate R 
  sessions. Where forked processes are not supported (as reported by 
  \code{parallelly::supportsMulticore()}; e.g., within RStudio), \code{multisession} 
  is used as well. If the plan cannot be set up, the original plan is restored 
  before the error is given.
  
  Alternatively, the user can specify a plan before running the benchmark 
  function, e.g., \code{future::plan(future::multisession, workers = 4)}; such a 
  plan is then used as is (and \code{ncpus} is ignored).

  The packages \pkg{future} and \pkg{future.apply} (for parallel processing),
  \pkg{progressr} (for the progress bar) and \pkg{ggplot2} (for \code{plot()})
  are suggested packages, not installed together with \pkg{restriktor}.
  Without \pkg{future} and \pkg{future.apply} the benchmarks are computed
  sequentially (with a warning if \code{ncpus > 1}); without \pkg{progressr}
  there is no progress bar. Install them with, e.g.,
  \code{install.packages(c("future.apply", "progressr", "ggplot2"))}.

  The benchmarks compare the preferred (or reference) hypothesis with the other 
  hypotheses in the GORIC(A) object. Therefore, the object should contain at least 
  two hypotheses (rows in its result): for one hypothesis with 
  \code{comparison = "none"}, an error is given.

  If the weights of two hypotheses are both numerically zero (their GORIC(A) 
  values are both far above that of the best hypothesis, which can happen for a 
  poorly supported reference hypothesis \code{Href} with a lot of evidence against 
  it), the ratio of these weights is determined on the log scale, from the 
  difference in GORIC(A) values (or in log-likelihood values).

  While the benchmarks are computed, the progress is reported per population with a 
  message (\dQuote{Calculating benchmark for ...}); like the other messages, these 
  can be suppressed with \code{suppressMessages()}.

  The number of draws (iterations) per population is set by \code{iter}. By default
  (\code{iter = NULL}), it is determined automatically: starting with \code{iter_min}
  (500) draws, \code{iter_step} (100) draws are added at a time (keeping the earlier
  ones), until the percentile of the sample value within the benchmark distribution of
  the \code{"Observed"} population has stabilized, that is, changed by less than
  \code{iter_stability_tol} (1) percentage point after the last \code{iter_step} draws,
  for both the GORIC(A) weights and the log-likelihood weights; or until \code{iter_max}
  (2000) draws are reached. A message reports the number of draws used. Note that this
  percentile is not necessarily expected to be near 50; it is only used to check whether 
  the benchmarks have stabilized. 

  One might expect the weight based on the data to equal the median of the weights in
  the benchmark distribution of the \code{"Observed"} population, since that 
  distribution is centered on the sample estimates. This holds for a function of 
  one estimate that is monotone (e.g., increasing), but not necessarily for the 
  GORIC(A) weights, which are a nonlinear function of (possibly) several estimates.
  For example, for \code{H1: beta1 > 0; beta2 > 0} versus its complement, the weight
  of \code{H1} is driven by the smaller of the two (standardized) estimates. If these 
  are equal in the sample, the smaller one in a draw is below the sample value 
  unless both estimates in that draw are above it, which happens in 
  1/4 + asin(rho)/(2*pi) of the draws, with rho the correlation between the two 
  estimates. So, the percentile is about 75 for rho = 0, 67 for rho = 0.5, 83 for 
  rho = -0.5, and 50 for rho = 1 -- whether the estimates are close to 0 or far from 
  it. If only one of the restrictions is relevant (e.g., \code{beta1} close to 0 and 
  \code{beta2} far above 0), the percentile is about 50.
  }


\section{Note on the hypothesis rate}{
  The hypothesis rate (\code{hypothesis_rate}) denotes, per comparison (row), how often
  the preferred hypothesis is supported (ratio of GORIC(A) weights > threshold) if this
  population were true, with this sample size; that is, the power to support the
  preferred hypothesis under this population. Likewise, the rlw rate
  (\code{rate_rlw}) denotes how often the ratio of log-likelihood weights exceeds its
  threshold under this population. For the baseline population (\code{"No effect"}
  for \code{benchmark_means}, \code{"No inequalities"} for \code{benchmark_asymp}),
  the rates are not printed, but they are stored in the object.

  For the \code{"Observed"} population, the population values are the sample
  estimates. Since these vary from sample to sample, so does its rate. When the rate is
  close to 0 or 1, this hardly matters; when it is in between, the rate in another
  sample could be quite different (Preacher & Merkle, 2012).

  As a sensitivity check for the \code{"Observed"} population, the rates when the draws
  with a ratio of weights between threshold / 1.1 and threshold \eqn{\times}{x} 1.1 (near-ties) are
  discarded can be found in the output elements \code{hypothesis_rate_band} and
  \code{rate_rlw_band}: the number of draws with a ratio above threshold \eqn{\times}{x} 1.1 divided
  by the number of draws outside that band. Notably, this is not a corrected rate, but
  meant as a check: a clear difference with the rate based on all draws shows that the
  rate is driven by near-ties.

  The percentiles of the benchmark distributions are not affected by this, also for the
  \code{"Observed"} population: Preacher and Merkle found that percentile intervals of
  bootstrap distributions of (differences in) IC values perform well. For confidence
  intervals of the GORIC(A) values, their differences, weights, and ratios of weights,
  see \code{\link{goric_CI}}.
}


\references{
  Preacher, K. J., & Merkle, E. C. (2012). The problem of model selection uncertainty in 
  structural equation modeling. \emph{Psychological Methods, 17}(1), 1--14. 
  \doi{10.1037/a0026804}
}

\value{
  \code{benchmark_means} and \code{benchmark_asymp} return a list of 
  class \code{benchmark_means}, \code{benchmark}, and \code{list} or 
  \code{benchmark_asymp}, \code{benchmark}, and \code{list} containing the 
  results of the benchmark analysis.
  Among others, it contains \code{pref_hypo_name} (the hypothesis the
  benchmark output is actually computed relative to: \code{Href} if supplied,
  else the best-supported hypothesis overall) and \code{best_hypo_name} (the
  best-supported hypothesis overall, always computed regardless of whether
  \code{Href} was supplied); \code{href_is_custom} is \code{TRUE} only when
  \code{Href} was supplied and differs from \code{best_hypo_name} -- this is
  what determines whether \code{print.benchmark}/\code{plot.benchmark} label
  it "Reference Hypothesis" (and, for \code{print.benchmark}, also report
  \code{best_hypo_name}) instead of "Preferred Hypothesis".
  A draw for which \code{goric} gives an error is discarded (with a message per 
  draw; the printed output shows the number of successful draws). A draw for which 
  \code{goric} gives a warning is kept, in line with how the result based on the data 
  itself is used; \code{n_warned_draws} contains the number of such draws per 
  population and \code{draw_warnings} the first warning message per population 
  (both are shown in the printed output).
  It also contains \code{hypothesis_rate} and \code{rate_rlw} (per
  population, the rates at the thresholds \code{hypo_rate_threshold} and
  \code{threshold_rlw}), and \code{hypothesis_rate_band} and \code{rate_rlw_band}
  (per population, a matrix with, per comparison, \code{nr_draws_above}: the number
  of draws with a ratio of weights above threshold \eqn{\times}{x} 1.1; \code{nr_draws_outside}:
  the number of draws outside [threshold / 1.1, threshold \eqn{\times}{x} 1.1]; and \code{rate} =
  \code{nr_draws_above}/\code{nr_draws_outside}); see the note on the hypothesis rate.

  It also contains \code{overlap}, a list with the overlap coefficient (0-1; 1 =
  fully overlapping distributions, 0 = no overlap at all) between each
  population's benchmark distribution and the reference population's
  (\code{"Observed"} when that category is present, else the last population
  supplied -- see \code{overlap$reference}), with one entry per output type:
  \code{goric_weights}, \code{ll_weights}, \code{ratio_goric_weights},
  \code{ratio_ll_weights}, \code{ratio_goric_weights_log},
  \code{ratio_ll_weights_log}, and \code{difLL}. For \code{ratio_goric_weights}
  and \code{ratio_ll_weights}, this overlap is computed on the LOG-ratio draws
  rather than the raw-ratio draws shown in those same tables: a ratio of weights
  can span many orders of magnitude (especially under the \code{"Observed"}
  population, when the preferred hypothesis is strongly supported), which makes a
  density-based overlap computed on the raw scale numerically unreliable, while
  the log scale does not have this problem. This is why \code{print.benchmark}
  labels that column "Overlap with Observed (log scale)" for
  \code{output_type = "rgw"}/\code{"rlw"} -- its value is identical to
  \code{ratio_goric_weights_log}'s/\code{ratio_ll_weights_log}'s own overlap
  (which needs no such label, since that table is already on the log scale).

  \code{print.benchmark} prints formatted benchmark analysis results to the
  console and invisibly returns the benchmark object itself (so it can be 
  printed or plotted again), in which only the rates (\code{hypothesis_rate}, 
  \code{rate_rlw}, \code{hypothesis_rate_band} and \code{rate_rlw_band}; for all 
  populations) are recomputed at the thresholds used in that print call, and 
  \code{hypo_rate_threshold} and \code{threshold_rlw} are set to these thresholds. 
  With the default thresholds, the returned object is identical to \code{x}.
  
  \code{plot.benchmark} returns an object of class \code{benchmark_plot}: a list
  with the elements \code{plots} (a named list with one \pkg{ggplot2} plot per 
  comparison of hypotheses; one plot for \code{output_type = "gw"}), \code{ncol} 
  and \code{nrow} (the grid layout: \code{ncol_grid} and \code{nrow_grid}). 
  Printing this object (which happens automatically at the console) draws the 
  plots in a grid. Each plot is an ordinary ggplot object, so it can be 
  customized or saved separately, e.g., 
  \code{p <- plot(x); p$plots[[1]] + ggplot2::theme_minimal()}.
}

\author{Leonard Vanbrabant and Rebecca Kuiper}


\examples{
set.seed(1234)
# Generate data for 4 groups with different group sizes
group1 <- rnorm(10, mean = 5, sd = 0.1)
group2 <- rnorm(20, mean = 5.5, sd = 1)
group3 <- rnorm(30, mean = 6, sd = 0.5)
group4 <- rnorm(40, mean = 6.5, sd = 0.8)

# Combine data into a data frame
data <- data.frame(
  value = c(group1, group2, group3, group4),
  group = factor(rep(1:4, times = c(10,20,30,40)))
)

# Perform ANOVA
anova_result <- aov(value ~ -1 + group, data = data)

# model/hypothesis
h1 <- 'group1 < group2 < group3 < group4'
h2 <- 'group1 > group2 < group3 < group4'

# fit h1 and h2 model against the unconstrained model (i.e., failsafe to avoid
# selecting a weak hypothesis)
fit_goric <- goric(anova_result, hypotheses = list(H1 = h1, H2 = h2), 
                   comparison = "unconstrained", type = "goric")

# by default: ES = 0 \& ES = observed ES
# Note: In these examples, a very small number of iterations (iter) is used to
# limit the computing time. In practice, use the default (iter = NULL): the 
# number of iterations is then set automatically (from 500 up to at most 2000).
\donttest{
# Parallel computing: e.g., use ncpus = max(1, parallel::detectCores() - 2), or set a
# plan yourself beforehand:
# multisession supports windows machines
# future::plan(future::multisession, workers = 8)
# multicore supports unix machines
# future::plan(future::multicore, workers = 8)
benchmark_results_mean <- benchmark(fit_goric, iter = 10, model_type = "means")
print(benchmark_results_mean)
}

# by default the ratio of GORIC weights for the preferred hypothesis (here h1) is
# plotted against its competitors (i.e., h2 and the unconstrained). The
# readability of the plot can be improved by setting the x_lim option.
\donttest{
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(benchmark_results_mean, output_type = "rgw")
}
}

# specify custom effect-sizes
\donttest{
benchmark_results_mean_es <- benchmark(fit_goric, iter = 10,
                                       pop_es = c(0, 0.1),
                                       model_type = "means")
print(benchmark_results_mean_es)  
}  

# Benchmark asymptotic estimates
\donttest{
fit_gorica <- goric(anova_result, hypotheses = list(h1=h1), 
                    comparison = "complement", type = "gorica")

# by default: the "No inequalities" population \& estimates from the sample are used
benchmark_results_asymp <- benchmark(fit_gorica, sample_size = 30, iter = 5,
                                     model_type = "asymp")
print(benchmark_results_asymp)
}

\donttest{
# specify custom population estimates
my_pop_est <- rbind("no" = c(0,0,0,0), "observed"= coef(anova_result))

benchmark_results_asymp <- benchmark(fit_gorica, sample_size = 30, 
                                     iter = 5, pop_est = my_pop_est,
                                     model_type = "asymp")
print(benchmark_results_asymp)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(benchmark_results_asymp, x_lim = c(0, 75))
}
}
}
