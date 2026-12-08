# State of the random number generator (RNG) of the user.
# Functions that draw random numbers for internal purposes only, or that set
# a seed via a 'seed' argument, should not change the RNG state of the user:
#   old_rng <- con_rng_state()
#   on.exit(con_rng_restore(old_rng), add = TRUE)
# con_rng_state() returns the current .Random.seed (NULL if there is none
# yet); con_rng_restore() puts it back (or removes a .Random.seed that did not
# exist before).
con_rng_state <- function() {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else {
    NULL
  }
}

con_rng_restore <- function(state) {
  if (is.null(state)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", state, envir = globalenv())
  }
  invisible(NULL)
}
