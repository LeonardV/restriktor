# =============================================================================
# Tests: wrapping of long output text and collecting messages/warnings in goric()
# =============================================================================

test_that(".rk_wrap() wraps running text, but not tables or short lines", {
  wrap <- restriktor:::.rk_wrap
  long <- paste(rep("word", 40), collapse = " ")
  out <- wrap(long, width = 76)
  expect_true(all(nchar(strsplit(out, "\n")[[1]]) <= 76))
  expect_identical(gsub("\n", " ", out), long)
  # table-like line (aligned with several spaces): as is
  tab <- paste(rep("col     ", 15), collapse = "")
  expect_identical(wrap(tab, width = 76), tab)
  # short lines and trailing line breaks are kept
  expect_identical(wrap("short\n", width = 76), "short\n")
  expect_identical(wrap(paste0("\n", long, "\n"), width = 76), paste0("\n", out, "\n"))
  # bullets: continuation lines line up with the text of the bullet
  b <- wrap(paste("- ", long), width = 40)
  expect_true(all(startsWith(strsplit(b, "\n")[[1]][-1], "   ")))
  # Inf: no wrapping
  expect_identical(wrap(long, width = Inf), long)
})

test_that("messages, warnings, and errors of restriktor are wrapped (option restriktor.linewidth)", {
  old <- options(restriktor.linewidth = 50)
  on.exit(options(old))
  m <- tryCatch(restriktor:::message(paste(rep("word", 30), collapse = " ")),
                message = function(m) conditionMessage(m))
  expect_true(all(nchar(strsplit(m, "\n")[[1]]) <= 50))
  e <- tryCatch(restriktor:::stop(paste(rep("word", 30), collapse = " "), call. = FALSE),
                error = function(e) conditionMessage(e))
  expect_true(all(nchar(strsplit(e, "\n")[[1]]) <= 50))
  w <- tryCatch(restriktor:::warning(paste(rep("word", 30), collapse = " ")),
                warning = function(w) w)
  expect_true(all(nchar(strsplit(conditionMessage(w), "\n")[[1]]) <= 50))
  out <- capture.output(restriktor:::cat(paste(rep("word", 30), collapse = " "), "\n"))
  expect_true(all(nchar(out) <= 50))
  # conditions are passed on as they are
  cond <- simpleError("x")
  expect_error(restriktor:::stop(cond), "^x$")
})

test_that("the printed output of goric() is wrapped", {
  old <- options(restriktor.linewidth = 60)
  on.exit(options(old))
  set.seed(1)
  d <- data.frame(y = rnorm(60, rep(c(0, .3, .6), each = 20)), g = gl(3, 20))
  fit <- goric(lm(y ~ g - 1, data = d), hypotheses = list(H1 = "g1 < g2 < g3", H2 = "g1 < g2 = g3"))
  out <- capture.output(print(fit), type = "output")
  conclusion <- out[(grep("^Conclusion", out) + 1):(grep("^Conclusion", out) + 4)]
  expect_true(all(nchar(conclusion) <= 60))
})

test_that("goric() collects the messages and warnings; print() reports them", {
  est <- c(x1 = .5, x2 = .3, x3 = .1)
  set.seed(1)
  d <- data.frame(y = rnorm(60, rep(c(0, .3, .6), each = 20)), g = gl(3, 20))
  fit <- suppressMessages(goric(lm(y ~ g - 1, data = d), 
                                hypotheses = list(H1 = "g2 - g1 > 0.2*sd")))
  expect_true(any(grepl("residual standard deviation", fit$run_messages)))
  expect_length(fit$run_warnings, 0)
  out <- capture.output(print(fit))
  expect_true(any(grepl("message was given when running goric", out)))
  expect_true(any(grepl("run_messages", out)))
  # no messages or warnings: no note
  fit2 <- goric(est, VCOV = diag(3) * .01, hypotheses = list(H1 = "x1 > x2"))
  expect_length(fit2$run_messages, 0)
  expect_false(any(grepl("given when running goric", capture.output(print(fit2)))))
  # warnings are repeated by print()
  fit2$run_warnings <- "a test warning"
  out2 <- capture.output(print(fit2))
  expect_true(any(grepl("1 warning was given", out2)))
  expect_true(any(grepl("a test warning", out2)))
})

test_that("goric() still finds objects in the caller's environment (e.g., arima data)", {
  f <- function() {
    y_local <- as.numeric(arima.sim(list(ar = .5), n = 100))
    fit <- arima(y_local, order = c(1, 0, 0))
    suppressMessages(goric(fit, hypotheses = list(H1 = "ar1 > 0"), type = "goric"))
  }
  set.seed(5)
  expect_identical(f()$type, "goric")
})


test_that("print(): conclusion right after the results, then '---' and 'Additional information'", {
  set.seed(5)
  d <- data.frame(y = rnorm(60, rep(c(0, .25, .5), each = 20)), g = gl(3, 20))
  fit_lay <- goric(lm(y ~ g - 1, data = d), 
                   hypotheses = list(H1 = "g1 < g2 < g3", H2 = "g1 > g2 > g3"))
  out <- capture.output(print(fit_lay))
  i_w <- which(out == "Weights:"); i_c <- which(out == "Conclusion:")
  i_d <- which(out == "---"); i_a <- which(out == "Additional information:")
  expect_length(i_c, 1); expect_length(i_d, 1); expect_length(i_a, 1)
  expect_true(i_w < i_c && i_c < i_d && i_d < i_a)
  # white lines around '---', and before 'Conclusion:'
  expect_identical(out[c(i_d - 1, i_d + 1)], c("", ""))
  expect_identical(out[i_c - 1], "")
  # notes and tips as bullets, including the reference to the post-hoc analysis,
  # with the name of the goric object
  expect_true(any(startsWith(out, "- The benchmark() function")))
  expect_true(any(grepl("fit_lay$posthoc", out, fixed = TRUE)))
  # no notes or tips as messages
  expect_silent(capture.output(print(fit_lay)))
  # inside a function (name unknown in the workspace): a placeholder, or the name used in print()
  f <- function(obj) capture.output(print(obj))
  expect_true(any(grepl("obj$posthoc", f(fit_lay), fixed = TRUE)))
})

test_that("the call in print() and summary() is only broken between arguments", {
  fmt <- restriktor:::.rk_format_call
  cl <- quote(restriktor(object = fit, constraints = "x1 > 0; x2 > 0",
                         se = "boot.residual", verbose = TRUE))
  expect_identical(fmt(cl, width = 76),
                   paste0('restriktor(object = fit, constraints = "x1 > 0; x2 > 0",\n',
                          '    se = "boot.residual", verbose = TRUE)'))
  # each line ends with a complete argument; joined again, the one-line call
  one <- paste(trimws(deparse(cl, width.cutoff = 500L)), collapse = " ")
  for (w in c(20, 40, 60, 76)) {
    out <- fmt(cl, width = w)
    expect_identical(gsub("\n    ", " ", out, fixed = TRUE), one)
    expect_true(all(grepl("(,|\\))$", strsplit(out, "\n")[[1]])))
  }
  # Inf: one line
  expect_identical(fmt(cl, width = Inf), one)
  # an argument longer than the width is kept as is
  long <- quote(restriktor(object = fit, constraints = "x1 > 0; x2 > 0; x3 > 0; x1 - x2 > 0; x2 - x3 > 0"))
  expect_identical(strsplit(fmt(long, width = 40), "\n")[[1]],
                   c("restriktor(object = fit,",
                     '    constraints = "x1 > 0; x2 > 0; x3 > 0; x1 - x2 > 0; x2 - x3 > 0")'))
  # unnamed and non-syntactic names, and a line break in a string
  expect_identical(fmt(quote(f(a, `b c` = 1, d = "x\ny")), width = 76),
                   'f(a, `b c` = 1, d = "x\ny")')
  expect_identical(fmt(quote(f()), width = 76), "f()")
  expect_identical(fmt(NULL, width = 76), "NULL")
  # namespaced function: same layout; operators and bodies in braces: deparse()
  expect_identical(fmt(quote(restriktor::restriktor(object = fit)), width = 76),
                   "restriktor::restriktor(object = fit)")
  expect_identical(fmt(quote(a + b), width = 76), "a + b")
  brace <- quote(f(a = function(x) { x + 1; y <- 2 }, b = 2))
  expect_identical(fmt(brace, width = 76), paste(deparse(brace), collapse = "\n"))

  # print() and summary() of a fitted object (not wrapped again by cat())
  old <- options(restriktor.linewidth = 76)
  on.exit(options(old))
  set.seed(1)
  DATA <- data.frame(x1 = rnorm(30), x2 = rnorm(30))
  DATA$y <- DATA$x1 + rnorm(30)
  fit <- lm(y ~ x1 + x2, data = DATA)
  restr <- restriktor(fit, constraints = "x1 > 0; x2 > 0", se = "standard",
                      verbose = FALSE)
  expected <- paste0("Call:\nrestriktor(object = fit, constraints = \"x1 > 0; x2 > 0\", se = \"standard\",\n",
                     "    verbose = FALSE)\n")
  out1 <- paste(capture.output(print(restr)), collapse = "\n")
  out2 <- paste(capture.output(print(summary(restr))), collapse = "\n")
  expect_true(grepl(expected, out1, fixed = TRUE))
  expect_true(grepl(expected, out2, fixed = TRUE))
})

test_that("the call of restriktor() via do.call() and goric() shows placeholders for objects", {
  set.seed(1)
  DATA <- data.frame(x1 = rnorm(30), x2 = rnorm(30))
  DATA$y <- DATA$x1 + rnorm(30)
  fit <- lm(y ~ x1 + x2, data = DATA)
  fmt <- restriktor:::.rk_format_call
  r1 <- do.call(restriktor, list(fit, constraints = "x1 > 0", se = "none"))
  expect_identical(fmt(r1$call, width = Inf),
                   'restriktor(object = <lm>, constraints = "x1 > 0", se = "none")')
  r2 <- do.call("restriktor", list(object = quote(fit), constraints = rbind(c(0, 1, 0)), rhs = 0))
  expect_identical(fmt(r2$call, width = Inf),
                   "restriktor(object = fit, constraints = structure(c(0, 1, 0), dim = c(1L, 3L)), rhs = 0)")
  # one (long) string is always kept
  long <- paste(rep("x1 > 0", 100), collapse = "; ")
  r3 <- do.call(restriktor, list(fit, constraints = long))
  expect_identical(r3$call$constraints, long)
  # the estimates do not depend on how restriktor() was called
  expect_equal(coef(r1), coef(restriktor(fit, constraints = "x1 > 0", se = "none")))
  # the objects within goric()
  g <- goric(fit, hypotheses = list(H1 = "x1 > 0; x2 > 0"))
  cl <- g$objectList[[1]]$call
  expect_identical(cl[[1L]], as.name("restriktor"))
  expect_identical(cl$object, as.name("<lm>"))
  expect_identical(cl$constraints, "x1 > 0; x2 > 0")
  # direct calls: as given by the user
  r4 <- restriktor(fit, constraints = "x1 > 0", se = "none")
  expect_identical(r4$call, quote(restriktor(object = fit, constraints = "x1 > 0", se = "none")))
})

test_that("the call of restriktor() keeps small values, so that update() works", {
  set.seed(1)
  DATA <- data.frame(x1 = rnorm(30), x2 = rnorm(30))
  DATA$y <- DATA$x1 + rnorm(30)
  fit <- lm(y ~ x1 + x2, data = DATA)
  fmt <- restriktor:::.rk_format_call
  direct <- coef(restriktor(fit, constraints = "x1 > 0; x2 > 0", se = "none"))
  # mathematically the same constraints, given as different kinds of values
  # via do.call(): the call can be evaluated again (update()), and the
  # estimates are the same
  cases <- list(
    string  = list(constraints = "x1 > 0; x2 > 0"),
    asis    = list(constraints = I("x1 > 0; x2 > 0")),
    charvec = list(constraints = c("x1 > 0", "x2 > 0")),
    matrix  = list(constraints = rbind(c(0, 1, 0), c(0, 0, 1)), rhs = c(0, 0), neq = 0L),
    asismat = list(constraints = I(rbind(c(0, 2, 0), c(0, 0, 3))), rhs = c(0, 0)),
    control = list(constraints = "x1 > 0; x2 > 0", control = list(tol = 1e-10))
  )
  for (nm in names(cases)) {
    r <- do.call("restriktor", c(list(object = quote(fit), se = "none"), cases[[nm]]))
    expect_equal(coef(r), direct, info = nm)
    expect_false(grepl("<", fmt(r$call, width = Inf), fixed = TRUE), info = nm)
    u <- update(r, se = "standard")
    expect_equal(coef(u), direct, info = nm)
    expect_identical(u$se, "standard", info = nm)
  }
  # I() is shown as I()
  r <- do.call("restriktor", list(object = quote(fit), constraints = I("x1 > 0"), se = "none"))
  expect_identical(fmt(r$call, width = Inf),
                   'restriktor(object = fit, constraints = I("x1 > 0"), se = "none")')
  # data are not printed: a value with a class (e.g., a data.frame) is shown
  # by its class, but it is kept in the call, so update() still works
  d <- data.frame(a = 1:300, b = 300:1)
  r <- do.call("restriktor", list(object = quote(fit), constraints = "x1 > 0; x2 > 0",
                                  se = "none", control = list(tol = 1e-10, extra = d)))
  expect_identical(fmt(r$call, width = Inf),
                   paste0('restriktor(object = fit, constraints = "x1 > 0; x2 > 0", se = "none", ',
                          'control = list(tol = 1e-10, extra = <data.frame>))'))
  expect_identical(r$call$control$extra, d)
  expect_false(any(grepl("300", capture.output(print(r)), fixed = TRUE)))
  expect_equal(coef(update(r, se = "standard")), direct)
  expect_identical(fmt(as.call(list(as.name("f"), a = factor("u"), b = as.Date("2026-01-01"),
                                    c = c(1, 2), d = "<lm> x", e = y ~ x)), width = Inf),
                   'f(a = <factor>, b = <Date>, c = c(1, 2), d = "<lm> x", e = y ~ x)')
  # placeholders only for fitted models, large values (except one string) and
  # values that cannot be written as R code
  ph <- restriktor:::con_call_placeholders
  cl <- as.call(list(as.name("restriktor"), object = fit, a = numeric(2000),
                     b = new.env(), c = data.frame(u = 1:3), d = factor("a"),
                     e = I(numeric(2000)), f = y ~ x1))
  out <- ph(cl)
  expect_identical(out$object, as.name("<lm>"))
  expect_identical(out$a, as.name("<numeric>"))
  expect_identical(out$b, as.name("<environment>"))
  expect_identical(out$c, data.frame(u = 1:3))
  expect_identical(out$d, factor("a"))
  expect_identical(out$e, as.name("<AsIs>"))
  expect_true(inherits(out$f, "formula"))
  # I() of an environment: a placeholder (and the environment is unchanged)
  e <- new.env()
  out <- ph(as.call(list(as.name("restriktor"), x = I(e))))
  expect_identical(out$x, as.name("<AsIs>"))
  expect_identical(oldClass(e), "AsIs")
})

test_that("non-syntactic names in the call keep their backticks", {
  set.seed(1)
  DATA <- data.frame(x1 = rnorm(30), x2 = rnorm(30))
  DATA$y <- DATA$x1 + rnorm(30)
  `my fit` <- lm(y ~ x1 + x2, data = DATA)
  fit <- `my fit`
  fmt <- restriktor:::.rk_format_call
  r1 <- restriktor(`my fit`, constraints = "x1 > 0", se = "none")
  r2 <- restriktor(fit, constraints = "x1 > 0", se = "none")
  expect_equal(coef(r1), coef(r2))
  for (w in c(20, 76, Inf)) {
    out <- fmt(r1$call, width = w)
    expect_true(grepl("object = `my fit`,", out, fixed = TRUE))
    # valid R code, which gives the same call again
    expect_identical(str2lang(out), r1$call)
  }
  expect_true(any(grepl("`my fit`", capture.output(print(r1)), fixed = TRUE)))
  expect_identical(fmt(quote(f(`a b`, x = `c d` + 1)), width = 76), "f(`a b`, x = `c d` + 1)")
})
