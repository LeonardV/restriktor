# theses are originally a function from the lavaan package.
#
# A constraint function is linear when its Jacobian is the same in two
# different points. The two points are random draws; the state of the random
# number generator of the user is put back afterwards (see con_rng.R), so
# that parsing a constraint syntax does not change the random numbers that
# the user draws after it.
lav_constraints_jacobian_diff <- function(func, npar) {
  old_rng <- con_rng_state()
  on.exit(con_rng_restore(old_rng), add = TRUE)
  A0 <- lav_func_jacobian_complex(func = func, x = rnorm(npar))
  A1 <- lav_func_jacobian_complex(func = func, x = rnorm(npar))
  A0 - A1
}

lav_constraints_linear_idx <- function(func = NULL, npar = NULL) {
  if (is.null(func) || is.null(body(func))) 
    return(integer(0L))
  A0minA1 <- lav_constraints_jacobian_diff(func, npar)
  linear <- apply(A0minA1, 1, function(x) all(x == 0))
  which(linear)
}

lav_constraints_nonlinear_idx <- function (func = NULL, npar = NULL) {
  if (is.null(func) || is.null(body(func))) 
    return(integer(0L))
  A0minA1 <- lav_constraints_jacobian_diff(func, npar)
  linear <- apply(A0minA1, 1, function(x) all(x == 0))
  which(!linear)
}
