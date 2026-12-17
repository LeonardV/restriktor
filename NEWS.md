# restriktor 0.7 (changes after the December 2026 package audit)

This section lists the corrections that follow from a full audit of the
package. Changes that alter numerical results are listed first.

## Follow-up to the external code review of December 15

* `conTest()` and `iht_joint()`: with redundant restrictions (e.g.,
  `g1 < g2; g2 < g3; g1 < g3`, or more restrictions than parameters) the
  degrees of freedom of the chi-bar-square/F-bar mixture are based on the rank
  of the constraint matrix instead of its number of rows. Before, the degrees
  of freedom were shifted (p-values too large), or an indexing error was given
  when there were more restrictions than parameters. This also applies to the
  score test and to the global test. The rank is computed with the rows of the
  constraint matrix scaled to unit length, so that it does not depend on how a
  restriction is written (`x + z > 0` or `1e8*x + 1e8*z > 0`).
  The same holds for the chi-bar-square weights (computed with rows of unit
  length, so that, e.g., `1e-8*z == 0; x > 0` no longer gives a singular
  covariance matrix) and for the GORIC penalty (`z == 0; 1e-8*x > 0` no longer
  loses the inequality as if it were implied by the equality).
* `conTest(..., boot = "parametric")`: the offset of a linear model is now
  part of the generated response (it was left out, while the refit included it,
  so that, e.g., an offset of `5*x` was simulated as a slope of -5).
* Score test for (g)lm: observations with weight zero no longer count in the
  residual degrees of freedom.
* `conTest()` for a weighted `lm` with `na.action = na.exclude` no longer
  fails (the weights were padded with `NA`).
* Hypotheses: a range restriction with `abs()` is also recognised when the
  bound is a positive constant expression, such as `abs(x) < 0.2*sd`,
  `abs(x) < (0.2)` or `0.2*sd > abs(x)`.
* `goric(..., Heq = TRUE)` gives the range-restriction error for a range
  restriction written with `abs()` (before, a meaningless Heq was added).
* Range restrictions are also recognised when a bound is rescaled (e.g.,
  `x > 0; 2*x < 1`), and identical inequalities when one is rescaled (e.g.,
  `x > 0.2; 2*x > 0.6`): rows are compared after scaling to unit length. For
  `Heq = TRUE` this gives the range-restriction error instead of an error
  about conflicting equalities, and the stricter of two rescaled duplicates is
  kept.
* `evSyn()`: a prior weight of zero combined with large differences in the IC
  values no longer gives `NaN` weights (the weights are computed on the log
  scale); also for the study-specific weights with
  `priorICweights_study = TRUE`.
* Hypotheses: an unknown parameter name gives an error that lists the
  parameter names that can be used; the messages about converted names are
  removed.
  Names of the fitted model that contain a `:` (e.g., `x1:x2`, `y1:x1` or
  `y1:(Intercept)`) still work; any other `:` (outside `:=`) gives an error, so
  that, e.g., `1:3` is no longer silently read as 1.3.

## Follow-up to the review of December 9

* `goric()` with one hypothesis and `comparison = "none"` gives a message that
  the weight is then 1 by definition and that another hypothesis or a failsafe
  is needed.
* `benchmark()`: a single (total) sample size combined with one
  `alt_sample_size` per parameter is an error (the variances would increase
  when the groups grow).
* `plot()` of a benchmark object leaves out populations without finite draws,
  with a message.
* `evSyn()`: the argument `type` is not case sensitive.
* `print()` and `summary()` of goric objects say "(rounded to ... decimals)
  equal support" for a hypothesis and its complement (or the unconstrained)
  with equal rounded weights.
* Vignette 'Guidelines_GORIC_output': the effect sizes are again the population
  Cohen's f with sigma = 1.
* `benchmark()`: a `sample_nobs` specified in `goric()` is now also used for the `goricac` penalties in the benchmark (as in `goric()` itself); the covariance matrix of the estimates remains based on the sample size of the fitted model (C6).
* `evSyn()`: named `study_weights` without `study_names` give a warning that the names are ignored and the weights are linked by position (C2).
* Hypotheses: a range restriction written with `abs()`, such as `abs(g2 - g3) < 0.2`, is now evaluated as the two inequalities `-0.2 < g2 - g3 < 0.2` (with a message). Before, `abs()` was linearized at the estimates, which left only one of the two bounds and gave the wrong penalties (and, depending on the estimates, the wrong log-likelihood). Other uses of `abs()`, such as `abs(b1) > abs(b2)` or `abs(b1 - b2) > 0.1`, are unchanged.

## Changed results (bug fixes)

* Coefficients of the restrictions are now exact. They were computed by a
  numerical (forward) difference at the estimates, which made them depend on
  the data: e.g., `0.1*ga - 0.1*gb = 0.02` became `0.0999999996*ga -
  0.1000000006*gb`, `0.001*x1 = 50*x2` gave a coefficient 0.00100048 (and
  different estimates than `x1 = 50000*x2`), and `1e-6*x1 = x2 - 1e4` lost the
  term with `x1`. Results change slightly (around the 8th digit) for
  restrictions with coefficients such as 0.1 or 1/3. Restrictions with `abs()`
  are treated as before.
* Linearly dependent restrictions are removed, not only identical ones:
  equality restrictions are reduced to a set of full row rank (e.g.,
  `ga - gb = 0.2; 0.1*ga - 0.1*gb = 0.02` or `ga = gb; gb = gc; ga = gc`), an
  inequality restriction implied by the equality restrictions is dropped, and
  of inequality restrictions that differ by a positive factor only the most
  restrictive one is kept. Such hypotheses gave "constraints are conflicting"
  (in `restriktor()`, `goric()`, `iht()`/`conTest()`, including the type A
  test of inequality restrictions such as `a < b; b < c; a < c` with a nonzero
  rhs, and `conTestD()`), refused standard errors, or gave the score and
  likelihood ratio tests too many degrees of freedom. The output now lists the
  remaining restrictions. Genuinely conflicting restrictions still give an
  error.
* `iht()`/`conTest()`: a test statistic that is zero up to rounding noise
  (below about 1.5e-8, e.g., the type A statistic when the restricted and the
  null estimates coincide) is treated as zero in the F-bar and chi-bar-square
  p-values. Before, such noise could give p = 1 - w0 instead of p = 1.
* `iht()`, `summary()` of `iht()` output and `iht_joint()`: the joint
  p-value of the type A and type B tests (`pfbar_joint()`) no longer fails with
  "the integral is probably divergent" for strong effects (joint p-values near
  1e-9), and very small joint p-values are now accurate (before, values below
  about 1e-9 could be many orders of magnitude too small). The expectation
  over the error variance is computed per mixture component: exactly with
  the F distribution when one of the two bounds is zero, and otherwise by
  integration around the maximum of the integrand on the log scale. Joint
  p-values above 1e-6 are unchanged up to small inaccuracies of the old
  computation (relative differences below 1e-4).
* `goric()` with estimates and their covariance matrix no longer depends on
  the scale of the parameters: very small estimates (e.g., slopes of predictors
  measured in counts) are no longer set to zero, and a covariance matrix with
  very small or very different variances is no longer rejected as
  (near-)singular. Penalties and confidence intervals are computed on a
  standardised scale. `restriktor()` and `goric()` on `lm` objects no longer
  fail with "constraints are conflicting" when predictors or the response are
  on a very large or very small scale, or for a perfect fit.
* `iht()`/`conTest()`: parametric bootstrap p-values of hypothesis test type B
  were far too small for range restrictions (e.g., `-1 < x < 1`); the bootstrap
  data are now generated under the restricted estimates.
* `iht()`/`conTest()`: bootstrap p-values (`boot = "parametric"` or
  `"model.based"`) are computed as `(1 + s) / (1 + R)`, with `s` the number
  of bootstrap statistics that are at least as large as the observed statistic
  and `R` the number of successful bootstrap draws (before: `s / R`). This is
  the definition that `conTestD()`/`bootstrapD()` already used; the p-value
  can no longer be exactly zero (its minimum is `1 / (1 + R)`).
* Robust linear models (`rlm`) with case weights (`wt.method = "case"`): the
  residual degrees of freedom are `sum(w) - p` (as for the fit on the
  replicated rows), also when `wt.method` is specified via a variable or is
  abbreviated; before, `n - p` was used in that case, which changed the
  standard errors and the p-values.
* `iht()`/`conTest()` for `lm` and `mlm`: estimates of the null model that are
  very small in absolute value (smaller than about 1.5e-8, e.g., for a
  response on a very small scale) were set to zero, which could change the
  test statistic; the threshold is now relative to the standard error.
* `conTestD()`/`bootstrapD()`: hypothesis test type B ignored equality
  constraints; they are now part of the null hypothesis and tested against the
  unrestricted model.
* `iht()`/`conTest()`: the score test for a weighted linear model only partly
  used the weights; results no longer depend on the scale of the weights. The
  score test for generalized linear models uses the Pearson estimate of the
  dispersion (affects Gamma with a non-log link, inverse.gaussian and quasi
  families).
* Robust tests (`rlm`): prior weights are used in the F, Wald and score
  statistics; the joint p-value of the robust score test uses the same weights
  as the marginal tests.
* `se = "boot.model.based"`: a predictor named `fit` or `res` no longer
  corrupts the bootstrap; weighted models resample weighted residuals.
* `goric()` works for lavaan models without fixed parameters (e.g.,
  `fixed.x = FALSE`) and keeps all parameters of two-level lavaan models.
* A specified `sample_nobs` is used in the penalties for all fitted objects
  (lavaan, lme4, rma, CTmeta, effectlite); group sizes are summed.
* `evSyn()` with log-likelihood and penalty values: when only one of `object`
  and `PT` is named, both are re-ordered in the same way (with a message).
  Before, they could be mismatched silently.
* `evSyn_PI()`: the heterogeneity measures based on the signed distance use the
  hypothesis of each study.
* `summary()` of binomial and poisson models reports z-tests, as
  `summary.glm()` does.
* `benchmark()` no longer stops when the weights of the reference hypothesis
  and another hypothesis are both numerically zero.
* `goric()` for arima/arme objects: the order-restricted maximum likelihood no
  longer returns a local maximum inside a hypothesis when the fit on its
  boundary is better; a parameter named `delta` is no longer replaced by the
  value of the argument `delta`.
* `goric_CI()`, `goric(CI = TRUE)`, `evSyn_CI()` and `evSyn_PI()` no longer
  depend on how a hypothesis is written. Redundant restrictions (e.g.,
  `a < b; 2*a < 2*b`, `a = b; 2*a = 2*b`, `a = b; b = c; a = c`, or `2*a > 2*b`
  next to `a = b`) made `goric_CI()` use bootstrap instead of inversion CIs,
  or fail with 'constraints are inconsistent' (then `goric(CI = TRUE)` gave no
  CIs). Such restrictions are now removed before the CIs are computed; the
  results for hypotheses without redundant restrictions are unchanged.

## Random numbers

* `goric()` does not change the random number stream of the session: the
  state of the random number generator is saved when `goric()` is called and
  put back when it returns (random numbers are used for the chi-bar-square
  weights, for `CI = TRUE` and for `rlm` objects). The results still depend on
  the state at the time of the call (use `set.seed()` or `seed`); repeating
  the same call without drawing random numbers in between gives identical
  results. Results of `benchmark()`, `evSyn()` and `goric_CI()` for a given
  seed are unchanged.
* `restriktor()`, `con_weights_boot()`, constraint parsing, `goric_CI()`,
  `evSyn_CI()`, `evSyn_PI()`, `evSyn_forest()`, `benchmark()`,
  `benchmark_tsme()`, `conTestD()` and `bootstrapD()` no longer change the
  random number stream of the session when `seed` is given (or when random
  numbers are only used internally). Results for a given seed are unchanged.

## Dependencies and parallel computing

* ggplot2, future, future.apply, progressr and tmvtnorm moved from Imports
  to Suggests; scales, gridExtra and parallel are no longer used. Without
  ggplot2, plots give a clear error; without tmvtnorm, truncated sampling
  for the chi-bar-square weights (arguments `lower` and `upper`) gives a
  clear error; without future/future.apply, computations run sequentially;
  without progressr, `benchmark()` shows no progress bar.
* All parallel computing uses the future framework: set a plan before the
  call, e.g., `future::plan(future::multisession, workers = 4)`. Results for
  a given seed do not depend on the number of workers or the type of plan.
* The arguments `parallel`, `ncpus` and `cl` are removed from `restriktor()`,
  `goric()`, `iht()`/`conTest()`, `conTestD()`, `bootstrapD()` and the other test
  functions; when given, they are ignored with a warning. `benchmark()` keeps
  its argument `ncpus`.
* `benchmark(..., ncpus > 1)` no longer gives a deprecation warning with
  future 1.83.0 or later: whether forked processes are supported is checked
  with `parallelly::supportsMulticore()` instead of the deprecated re-export
  `future::supportsMulticore()`. parallelly (a dependency of future) is added
  to Suggests.

## Input checks and messages

* Text constraints work when coefficient or response names contain `<`, `>`
  or `=` (e.g., `I(x > 0)`).
* `goric()`: an invalid `type` gives an error instead of silently using the
  GORICA; `add_Hc` is validated and works when the reference hypothesis
  contains an equality; a `VCOV` specified together with a fitted model gives a
  warning that it is not used; clear errors for quasi families with
  `type = "goric"`, `mix_weights = "none"`, missing or infinite estimates, a
  VCOV of the wrong dimension, duplicated hypothesis names and invalid
  `CI_level`/`CI_B`.
* `conTest()` gives an error for unsupported objects (was `NULL`), validates
  `type`, `test`, `neq.alt` and `R`, and warns about unknown arguments.
  `iht()` dispatches on the argument names. `control` entries override those of
  the restriktor object by name and are also used for the bootstrap.
* Bootstrap tests: the warning about unsuccessful draws is shown (with the
  first error), only the option `warn` is changed temporarily, and an error is
  given if no draw is successful. Clear errors for glm bootstraps that are not
  available.
* `restriktor()`: `missing`/`auxiliary` give an error for glm, rlm and mlm
  objects instead of being ignored; `rhs`, `neq`, `se` and the constraint
  matrix are validated; `missing = "fiml"` stops if the data changed since the
  model was fitted; models fitted with `na.action = na.exclude` and weights are
  supported; `glm`/`rlm` call arguments are taken from the fitted model.
* `restriktor()` and `iht()`/`conTest()` for multivariate linear models
  (`mlm`) no longer fail with "constraints are conflicting" when predictors or
  responses are on a very large or very small scale (the quadratic program is
  solved on a standardised scale, as for `lm`). The global test no longer
  fails for restrictions with coefficients of very different size (e.g.,
  `1e6 * x1 > x2`).
* Robust linear models (`rlm`) without an intercept: the global test, and
  tests in which all parameters are equality-constrained under the null
  hypothesis, no longer fail with "incompatible dimensions".
* `plot()` for benchmark objects: `log_scale = TRUE` with
  `output_type = "ld"` gives an informative error (differences in
  log-likelihood values can be negative or zero); `log_scale` and
  `distr_grid` must be `TRUE` or `FALSE`.
* `con_weights_boot()`: missing or infinite values in `VCOV` or `Amat` give
  an informative error.
* `summary()` of a restriktor object with bootstrapped standard errors:
  `bty = "bca"` with fewer bootstrap draws than observations gives an
  informative error (was "estimated adjustment 'a' is NA").
* `evSyn()`: clear errors instead of `NaN` results for degenerate input;
  `study_names` must be unique; several fixes for escalc-type input and for
  `cluster`/`dependence`.
* `benchmark()`, its `print()` and `plot()`: informative errors for invalid
  arguments; an invalid `ncpus` no longer leaves a broken `future` plan behind;
  progress is reported with messages (use `suppressMessages()`).
* `benchmark_tsme()` warns when bootstrap samples are dropped and stores how
  many and why. `arme()` warns when the optimizer did not converge.
* `goric()` for `arima(method = "CSS")` objects verifies that the data found
  are the data of the fit.

## Methods and output

* `print()` and `summary()` of a `restriktor` object: the call is only broken
  between two arguments (filled up to `getOption("restriktor.linewidth", 76)`
  characters, continuation lines indented by 4 spaces), and no longer within an
  argument (e.g., after `se =`). An argument that is longer than the line width
  is kept as is.
* The call stored in a `restriktor` object made via `do.call()` (or within
  `goric()`) is now `restriktor(...)` with the values of the arguments, where
  an object is shown by its class (e.g., `object = <lm>`). Before, it was the
  internal call (e.g., `conLM.lm(object = object, constraints = constraints)`).
  Only a fitted model, a value of 1e4 bytes or more (except one string, such
  as the constraints), and a value that cannot be written as R code (e.g., an
  environment) are shown by their class; other values (e.g., `I("x1 > 0")`,
  shown as such, a constraint matrix, or a list for `control`) are kept, so
  that `update()` still works. Data are not printed: in `print()` and
  `summary()`, a value with a class (e.g., a data.frame or a factor) is shown
  by its class, e.g., `<data.frame>`.
* In the call in `print()` and `summary()`, a name that is not syntactic
  (e.g., `` `my fit` ``) keeps its backticks, so that the call is valid R code.
* `summary()` of a goric object returns the object invisibly; `print()`
  methods of test, evSyn and benchmark objects return their argument invisibly.
* `summary()` of a restriktor object for a weighted (robust) linear model:
  the residuals are shown under "Residuals:" (they are the unweighted
  residuals; the former label "Weighted Residuals:" was wrong). The values are
  unchanged.
* Text constraints are parsed once instead of four times (`restriktor()` with
  text constraints is about three times as fast for small models; same
  results).
* `logLik()` of a restriktor object returns a `"logLik"` object.
* `coef()` for mlm with defined parameters returns them as attribute
  `"defined"`.
* `print()` for benchmark objects uses colours only where the console shows
  them; override with `color = TRUE/FALSE` or `options(restriktor.color = )`.
* `print()` of a goric object gives a conclusion when a hypothesis and its
  complement have equal support.
* `calculate_IC_weights()` validates its input, uses the names of `IC`, and no
  longer gives `NaN` for very large differences.
* `print()` of a `goric_CI` object (`method = "invert"`): the header states
  for which pairs the inversion CIs are used (a hypothesis with only equality
  constraints or a single inequality constraint, versus the unconstrained
  hypothesis or its complement). Before, it suggested that all hypotheses
  versus the unconstrained hypothesis or their complement got inversion CIs.
  The CIs are unchanged.

## Documentation, vignettes and tests

* Help pages were brought in line with the code (arguments, returned values,
  defaults, examples).
* The vignettes can be built without the suggested packages ggplot2, metafor
  and metadat. The text of 'Guidelines_GORIC_output' matches the output for
  hypotheses with an equality; the stated population effect sizes are
  corrected.
* Regression tests were added for all corrected defects.
* lme4 is listed in Suggests (used in the tests of `goric()` for lme4 models).
