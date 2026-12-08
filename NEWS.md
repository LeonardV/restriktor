# restriktor 0.7 (changes after the December 2026 package audit)

This section lists the corrections that follow from a full audit of the
package. Changes that alter numerical results are listed first.

## Changed results (bug fixes)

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

## Random numbers

* `restriktor()`, `con_weights_boot()`, constraint parsing, `goric_CI()`,
  `evSyn_CI()`, `evSyn_PI()`, `evSyn_forest()`, `benchmark()`,
  `benchmark_tsme()`, `conTestD()` and `bootstrapD()` no longer change the
  random number stream of the session when `seed` is given (or when random
  numbers are only used internally). Results for a given seed are unchanged.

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

* `summary()` of a goric object returns the object invisibly; `print()`
  methods of test, evSyn and benchmark objects return their argument invisibly.
* `logLik()` of a restriktor object returns a `"logLik"` object.
* `coef()` for mlm with defined parameters returns them as attribute
  `"defined"`.
* `print()` for benchmark objects uses colours only where the console shows
  them; override with `color = TRUE/FALSE` or `options(restriktor.color = )`.
* `print()` of a goric object gives a conclusion when a hypothesis and its
  complement have equal support.
* `calculate_IC_weights()` validates its input, uses the names of `IC`, and no
  longer gives `NaN` for very large differences.

## Documentation, vignettes and tests

* Help pages were brought in line with the code (arguments, returned values,
  defaults, examples).
* The vignettes can be built without the suggested packages ggplot2, metafor
  and metadat. The text of 'Guidelines_GORIC_output' matches the output for
  hypotheses with an equality; the stated population effect sizes are
  corrected.
* Regression tests were added for all corrected defects.
