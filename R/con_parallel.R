# Parallel computing in restriktor is done with the 'future' framework: the
# user chooses how (and whether) computations run in parallel by setting a
# plan, e.g., future::plan(future::multisession, workers = 4). The packages
# 'future' and 'future.apply' are suggested packages; without them, or with
# the default sequential plan, everything runs sequentially.
#
# (The former arguments 'parallel', 'ncpus' and 'cl', based on the 'parallel'
# package, have been removed; see con_removed_parallel_args().)


# TRUE when a non-sequential future plan is active (and future.apply is
# installed, so that it can be used).
con_use_future <- function() {
  has_suggested("future.apply") && !inherits(future::plan(), "sequential")
}


# lapply() over X, in parallel according to the active future plan.
#
# With the (default) sequential plan, or without future.apply, plain lapply()
# is used, so that sequential results are exactly the same as before the
# switch to future. Under a parallel plan, future.seed = TRUE gives each
# element its own (L'Ecuyer-CMRG) random number stream, derived from the
# current .Random.seed: results are reproducible for a given seed and do not
# depend on the number of workers or the type of plan.
con_lapply <- function(X, FUN, ...) {
  if (con_use_future()) {
    future.apply::future_lapply(X, FUN, ..., future.seed = TRUE)
  } else {
    lapply(X, FUN, ...)
  }
}


# boot::boot(), with the R bootstrap draws divided over the workers of the
# active future plan. The draws are split into (at most) 'n_chunks' chunks;
# each chunk is a boot::boot() call with its own random number stream
# (future.seed = TRUE), and the chunks are combined with c() (boot's c.boot
# method), so the result is an ordinary 'boot' object (e.g., for boot.ci()).
# Because the number of chunks does not depend on the number of workers, the
# result is reproducible for a given seed, whatever the plan or the number of
# workers. With a sequential plan (or without future.apply), boot::boot() is
# called once, exactly as before.
con_boot_future <- function(data, statistic, R, ..., n_chunks = 20L) {
  if (!con_use_future() || R < 2L) {
    return(boot(data, statistic, R = R, ...))
  }
  n_chunks <- min(as.integer(R), as.integer(n_chunks))
  R_chunks <- as.integer(diff(round(seq(0, R, length.out = n_chunks + 1L))))
  args <- list(...)
  res <- future.apply::future_lapply(R_chunks, function(r) {
    do.call(boot::boot, c(list(data = data, statistic = statistic, R = r), args))
  }, future.seed = TRUE)
  out <- do.call(c, res)
  # c.boot() keeps the call of the first chunk; report the total R
  out$call$R <- R
  out
}


# The arguments 'parallel', 'ncpus' and 'cl' have been removed. Old scripts
# that still pass them (they end up in '...') get a warning that explains how
# to compute in parallel now; the arguments are then dropped. Returns 'ldots'
# without them.
con_removed_parallel_args <- function(ldots) {
  old <- intersect(names(ldots), c("parallel", "ncpus", "cl"))
  if (length(old) > 0L) {
    warning("restriktor WARNING: the argument(s) ",
            paste(sQuote(old, FALSE), collapse = ", "),
            " no longer exist and are ignored. To compute in parallel, set ",
            "a plan with the 'future' package before the call, e.g., ",
            "future::plan(future::multisession, workers = 4); see ",
            "?restriktor for details.", call. = FALSE)
    ldots[old] <- NULL
  }
  ldots
}


# The same for a function's own call (match.call()): returns NULL when none of
# the removed arguments is in the call, otherwise (after the warning) the call
# without them, to be evaluated again by the caller.
con_strip_parallel_args <- function(mc) {
  old <- intersect(names(mc), c("parallel", "ncpus", "cl"))
  if (length(old) == 0L) {
    return(NULL)
  }
  con_removed_parallel_args(stats::setNames(vector("list", length(old)), old))
  mc[old] <- NULL
  mc
}
