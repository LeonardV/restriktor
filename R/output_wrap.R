# Line breaks in output text -------------------------------------------------
#
# Much of the output of restriktor (e.g., conclusions, notes, messages, and
# warnings) is running text. Without line breaks, only part of it is visible
# in, for example, a pdf made from an Rmd file. Therefore, the text that
# restriktor writes via message(), warning(), stop(), and cat() is wrapped at
# getOption("restriktor.linewidth", 76) characters. Use
# options(restriktor.linewidth = Inf) to switch this off.
#
# Only lines of running text are wrapped; lines that look like (part of) a
# table (i.e., with two or more consecutive spaces after the indentation,
# used for aligning columns), lines with ANSI color codes, and lines without
# spaces are left as they are.
#
# The functions below mask base::message(), base::warning(), base::stop(),
# and base::cat() within the restriktor namespace only (so, only for the code
# of restriktor itself, not for the user or for other packages).

.rk_linewidth <- function() {
  w <- getOption("restriktor.linewidth", 76)
  if (!is.numeric(w) || length(w) != 1L || is.na(w) || w < 20) w <- 76
  w
}

# Wrap the long lines of running text in 'txt' (a single string, possibly
# with line breaks).
.rk_wrap <- function(txt, width = .rk_linewidth()) {
  if (!is.finite(width) || length(txt) != 1L || is.na(txt) || nchar(txt) <= width) {
    return(txt)
  }
  # trailing line break(s) are removed first and added again at the end 
  # (strsplit() would drop trailing empty lines)
  n_trailing <- nchar(txt) - nchar(sub("\n+$", "", txt))
  lines <- strsplit(sub("\n+$", "", txt), "\n", fixed = TRUE)[[1]]
  wrapped <- vapply(lines, function(line) {
    if (nchar(line) <= width) return(line)
    lead <- nchar(line) - nchar(sub("^ +", "", line))
    body <- substring(line, lead + 1L)
    # table-like lines, lines with color codes, and lines without spaces: as is
    if (grepl("  ", body, fixed = TRUE) || grepl("\033", line, fixed = TRUE) ||
        !grepl(" ", body, fixed = TRUE)) {
      return(line)
    }
    # continuation lines of a bullet ('- ', '* ', or '1. ') are indented
    # such that they line up with the text of the bullet
    bullet <- regmatches(body, regexpr("^([-*]|[0-9]+\\.) ", body))
    ex <- lead + if (length(bullet) == 1L) nchar(bullet) else 0L
    paste(strwrap(body, width = width, indent = lead, exdent = ex), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
  out <- paste(wrapped, collapse = "\n")
  paste0(out, strrep("\n", n_trailing))
}

message <- function(..., domain = NULL, appendLF = TRUE) {
  args <- list(...)
  if (length(args) == 1L && inherits(args[[1L]], "condition")) {
    return(base::message(args[[1L]]))
  }
  msg <- .makeMessage(..., domain = domain)
  base::message(.rk_wrap(msg), appendLF = appendLF)
}

warning <- function(..., call. = TRUE, immediate. = FALSE, noBreaks. = FALSE,
                    domain = NULL) {
  args <- list(...)
  if (length(args) == 1L && inherits(args[[1L]], "condition")) {
    return(base::warning(args[[1L]]))
  }
  msg <- .rk_wrap(.makeMessage(..., domain = domain))
  # the call of the function that gave the warning (not of this function)
  cl <- if (isTRUE(call.)) sys.call(-1L) else NULL
  if (isTRUE(immediate.)) {
    old <- options(warn = 1L)
    on.exit(options(old))
  }
  invisible(base::warning(simpleWarning(msg, call = cl)))
}

stop <- function(..., call. = TRUE, domain = NULL) {
  args <- list(...)
  if (length(args) == 1L && inherits(args[[1L]], "condition")) {
    base::stop(args[[1L]])
  }
  msg <- .rk_wrap(.makeMessage(..., domain = domain))
  # the call of the function that gave the error (not of this function)
  cl <- if (isTRUE(call.)) sys.call(-1L) else NULL
  base::stop(simpleError(msg, call = cl))
}

cat <- function(..., file = "", sep = " ", fill = FALSE, labels = NULL,
                append = FALSE) {
  args <- list(...)
  # only output to the console (or a sink), and only plain (character or
  # numeric) arguments are wrapped; otherwise, base::cat() as is
  plain <- all(vapply(args, function(a) is.null(a) || (is.atomic(a) && !is.factor(a)),
                      logical(1)))
  if (!identical(file, "") || !isFALSE(fill) || !is.null(labels) || !plain ||
      !is.finite(.rk_linewidth())) {
    return(base::cat(..., file = file, sep = sep, fill = fill, labels = labels,
                     append = append))
  }
  # as base::cat(): if (an element of) 'sep' contains a line break, the output
  # ends with a line break
  nlsep <- any(grepl("\n", sep, fixed = TRUE))
  args <- Filter(function(a) length(a) > 0L, args)
  if (length(args) == 0L) {
    if (nlsep) base::cat("\n")
    return(invisible(NULL))
  }
  # as base::cat(): numbers are shown with (at most) getOption("digits")
  # significant digits
  pieces <- unlist(lapply(args, function(a) {
    if (is.double(a) || is.complex(a)) {
      vapply(unclass(a), format, character(1), digits = getOption("digits"),
             USE.NAMES = FALSE)
    } else {
      as.character(a)
    }
  }), use.names = FALSE)
  # as base::cat(): the elements are separated by 'sep' (recycled)
  sep <- rep_len(sep, length(pieces))
  txt <- paste0(paste0(pieces[-length(pieces)], sep[-length(pieces)], collapse = ""),
                pieces[length(pieces)])
  if (nlsep) txt <- paste0(txt, "\n")
  base::cat(.rk_wrap(txt), sep = "")
}

# The call of a fitted object (as in print() and summary()) ------------------
#
# The arguments are put on a line as long as they fit within 'width'
# characters; a line break is only placed between two arguments, never 
# within an argument (an argument that is longer than 'width' is kept as is).
# For a call that is not of the form f(...), or that has an argument that
# deparse() puts on more than one line (e.g., a function with a body in 
# braces), the layout of deparse() is used.
# Continuation lines are indented by 4 spaces. A line break ('\n') within a 
# string (e.g., in the constraints) is shown as a line break. The result is 
# printed with base::cat(), so that it is not wrapped again by cat() above.
.rk_format_call <- function(cl, width = .rk_linewidth()) {
  cl <- .rk_hide_data(cl)
  markers <- attr(cl, "rk_markers")
  if (!is.null(markers)) attr(cl, "rk_markers") <- NULL
  unmark <- function(txt) {
    for (m in names(markers)) txt <- gsub(m, markers[[m]], txt, fixed = TRUE)
    txt
  }
  dep1 <- function(e) {
    # backtick = TRUE: a name that is not syntactic (e.g., `my fit`) keeps its
    # backticks (deparse() leaves them out for a name by default)
    unmark(paste(trimws(deparse(e, width.cutoff = 500L, backtick = TRUE)), collapse = " "))
  }
  # the old (deparse) layout for anything other than f(...), pkg::f(...), or 
  # with an argument that has a body in braces (its lines cannot be joined)
  head <- if (is.call(cl)) cl[[1L]] else NULL
  plain_head <- (is.name(head) && make.names(as.character(head)) == as.character(head)) ||
    (is.call(head) && (identical(head[[1L]], quote(`::`)) || identical(head[[1L]], quote(`:::`))))
  braces <- is.call(cl) && any(vapply(as.list(cl)[-1L], function(a) {
    !identical(a, quote(expr = )) && length(deparse(a, width.cutoff = 500L)) > 1L
  }, logical(1)))
  if (!is.call(cl) || length(cl) < 2L || !plain_head || braces) {
    out <- unmark(paste(deparse(cl), collapse = "\n"))
  } else {
    args <- as.list(cl)[-1L]
    nms  <- names(args)
    if (is.null(nms)) nms <- rep("", length(args))
    pieces <- vapply(seq_along(args), function(i) {
      val <- if (identical(args[[i]], quote(expr = ))) "" else dep1(args[[i]])
      if (!nzchar(nms[i])) return(val)
      nm <- if (make.names(nms[i]) == nms[i]) nms[i] else paste0("`", nms[i], "`")
      paste(nm, "=", val)
    }, character(1))
    n <- length(pieces)
    pieces <- paste0(pieces, c(rep(",", n - 1L), ")"))
    pieces[1L] <- paste0(dep1(cl[[1L]]), "(", pieces[1L])
    lines <- pieces[1L]
    for (p in pieces[-1L]) {
      last <- lines[length(lines)]
      if (nchar(last) + 1L + nchar(p) <= width) {
        lines[length(lines)] <- paste(last, p)
      } else {
        lines <- c(lines, paste0("    ", p))
      }
    }
    out <- paste(lines, collapse = "\n")
  }
  gsub("\\n", "\n", out, fixed = TRUE)
}

# Data are not shown in the call: a value with a class (e.g., a data.frame,
# a factor, or a Date) that is kept in the call (see con_call_placeholders(),
# so that update() works) is shown by its class, e.g., <data.frame>. The
# call itself (x$call) is not changed. Plain values (e.g., a constraint
# matrix, or a list for 'control') and formulas are shown as they are.
# Each placeholder (also those of con_call_placeholders(), e.g., <lm>) is
# first replaced by a syntactic marker name, so that deparse() does not add
# backticks; .rk_format_call() puts the placeholders back afterwards. The
# markers are returned in attribute "rk_markers" (marker -> placeholder).
.rk_hide_data <- function(cl) {
  markers <- character(0)
  mark <- function(txt) {
    m <- sprintf("..rk%dq..", length(markers) + 1L)
    markers[m] <<- txt
    as.name(m)
  }
  hide <- function(e) {
    if (is.null(e)) return(e)
    if (is.name(e)) {
      nm <- as.character(e)
      return(if (grepl("^<.+>$", nm)) mark(nm) else e)
    }
    if (is.call(e)) {
      # (a function definition is kept as is)
      if (identical(e[[1L]], as.name("function"))) return(e)
      for (k in seq_along(e)) {
        if (!identical(e[[k]], quote(expr = )) && !is.null(e[[k]])) {
          e[k] <- list(hide(e[[k]]))
        }
      }
      return(e)
    }
    if (is.object(e) && !inherits(e, "formula")) {
      return(mark(paste0("<", class(e)[1L], ">")))
    }
    if (is.list(e) && !is.pairlist(e)) {
      for (i in seq_along(e)) {
        if (!is.null(e[[i]])) e[i] <- list(hide(e[[i]]))
      }
    }
    e
  }
  if (!is.call(cl)) return(cl)
  out <- hide(cl)
  attr(out, "rk_markers") <- markers
  out
}

# The version of restriktor as it is shown in the header of the output, e.g., 
# "restriktor (0.7): restricted linear model:". The version is taken from the
# DESCRIPTION file of the installed package (the Version field as is).
.rk_version <- function() {
  packageDescription("restriktor", fields = "Version")
}

# The start of a header line: "restriktor (<version>): ". It is printed with
# a cat() call of its own, so that the masked cat() wraps the rest of the 
# header line (if needed) as before, without the version.
.rk_header <- function() {
  sprintf("restriktor (%s): ", .rk_version())
}
