# Future plans in the tests.
#
# set_sequential_plan() makes the sequential plan the active one (when the
# 'future' package is installed; without it everything is sequential anyway)
# and returns the previous plan, to be restored with restore_plan():
#
#   old_plan <- set_sequential_plan()
#   on.exit(restore_plan(old_plan), add = TRUE)
#
# In this way a test does not depend on a plan set by the user (or by the
# environment variable R_FUTURE_PLAN), and does not change it.
set_sequential_plan <- function() {
  if (requireNamespace("future", quietly = TRUE)) {
    future::plan(future::sequential)
  } else {
    NULL
  }
}
restore_plan <- function(old_plan) {
  if (!is.null(old_plan)) {
    future::plan(old_plan)
  }
  invisible(NULL)
}
