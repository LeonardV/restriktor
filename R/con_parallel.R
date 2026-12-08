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
  # c.boot() also keeps only the random seed of the first chunk, so
  # boot::boot.array() (which regenerates the resampling indices from that
  # seed) does not give the indices of the combined object. The BCa
  # intervals of boot.ci() need these (for the empirical influence values),
  # so the frequency array of the combined draws is stored here, built from
  # the chunks themselves (see con_boot_L()).
  out$con_freq <- do.call(rbind, lapply(res, boot::boot.array))
  out
}


# Empirical influence values (regression method, as boot::empinf(type =
# "reg")) for the bootstrap draws 't' of a boot object made by
# con_boot_future(); to be passed as 'L' to boot.ci(type = "bca"). NULL for an
# ordinary boot object (boot.ci() then computes them itself) or with strata.
con_boot_L <- function(boot.out, t = NULL, index = 1L) {
  f <- boot.out$con_freq
  n <- NROW(boot.out$data)
  if (is.null(f) || length(unique(boot.out$strata)) > 1L) {
    return(NULL)
  }
  if (is.null(t)) {
    t <- boot.out$t[, index]
  }
  fins <- is.finite(t)
  X <- f[fins, , drop = FALSE] / n
  # (as boot:::empinf.reg: the first observation is the reference)
  X <- X[, -1L, drop = FALSE]
  beta <- stats::coefficients(stats::glm(t[fins] ~ X))[-1L]
  l <- c(0, beta)
  l[is.na(l)] <- 0
  unname(l - mean(l))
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


# Makes the call of a fitted model (lm, glm, rlm) independent of the
# environment in which it was fitted, so that the bootstrap can refit the model
# on a parallel worker (e.g., future::multisession), where that environment
# (usually the user's global environment, with attached packages such as
# MASS and the user's own variables) is not available. The function is
# written as pkg::fun (e.g., MASS::rlm), and the arguments other than the
# formula, data, subset, weights and offset (which the refit replaces) are
# evaluated now, e.g., family = fam becomes the family object itself. The
# values are the same, so sequential results are unchanged.
con_freeze_call <- function(z) {
  cl <- tryCatch(getCall(z), error = function(e) NULL)
  if (is.null(cl) || !is.call(cl)) {
    return(z)
  }
  env <- tryCatch(environment(formula(z)), error = function(e) NULL)
  if (is.null(env)) {
    env <- globalenv()
  }
  # the function, as pkg::fun
  if (is.symbol(cl[[1L]])) {
    fname <- as.character(cl[[1L]])
    f <- tryCatch(get(fname, envir = env, mode = "function"),
                  error = function(e) NULL)
    fenv <- if (is.function(f)) environment(f)
    if (!is.null(fenv) && isNamespace(fenv)) {
      cl[[1L]] <- call("::", as.name(getNamespaceName(fenv)), as.name(fname))
    } else if (is.null(f)) {
      # not visible there, e.g., rlm() with MASS not attached (rlm.formula
      # always stores the call as rlm(...)): the packages of the supported
      # model classes
      for (pkg in c("stats", "MASS")) {
        if (fname %in% getNamespaceExports(pkg)) {
          cl[[1L]] <- call("::", as.name(pkg), as.name(fname))
          break
        }
      }
    }
  }
  # the other arguments, evaluated (if possible)
  skip <- c("", "formula", "data", "subset", "weights", "offset")
  nms <- names(cl)
  if (!is.null(nms)) {
    for (k in seq_along(cl)[-1L]) {
      if (nms[k] %in% skip) next
      val <- tryCatch(list(eval(cl[[k]], env)), error = function(e) NULL)
      if (!is.null(val) && !is.null(val[[1L]])) {
        cl[[k]] <- val[[1L]]
      }
    }
  }
  z$call <- cl
  z
}

# set.seed() with the RNG kind 'kind' (as returned by RNGkind()) of the
# calling session: on a parallel worker (future.seed = TRUE) the kind is
# L'Ecuyer-CMRG, which would give other draws than a sequential run with the
# same seed. The kind is only passed when it differs (so no warnings, e.g.,
# about sample.kind = "Rounding", for every draw).
con_set_seed <- function(seed, kind) {
  if (identical(RNGkind(), kind)) {
    set.seed(seed)
  } else {
    suppressWarnings(set.seed(seed, kind = kind[1L], normal.kind = kind[2L],
                              sample.kind = kind[3L]))
  }
}
