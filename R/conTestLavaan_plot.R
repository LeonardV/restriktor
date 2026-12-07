plot.conTestLavaan <- function(x, ...,
                               type       = c("test", "ppv"),
                               main       = "main",
                               xlab       = "xlabel",
                               ylab       = "Frequency",
                               freq       = TRUE,
                               breaks     = 15,
                               cex.main   = 1,
                               cex.lab    = 1,
                               cex.axis   = 1,
                               col        = "grey",
                               border     = par("fg"),
                               vline      = TRUE,
                               vline.col  = c("red", "blue"),
                               lty        = c(1,2),
                               lwd        = 1,
                               legend     = TRUE,
                               bty        = "o",
                               cex.legend = 1,
                               loc.legend = "topright") {
  object <- x
  type.missing <- missing(type)
  type <- match.arg(type, several.ok = TRUE)

  # hypothesis test types (A and/or B) available in the object
  boots <- list(A = object$bootA, B = object$bootB)
  boots <- boots[!vapply(boots, is.null, logical(1L))]
  if (length(boots) == 0L) {
    stop("restriktor ERROR: no bootstrap results found in the object.")
  }

  # bootstrapped D values are only available if return.test = TRUE
  has.test <- isTRUE(object$return.test) &&
    all(vapply(boots, function(b) !is.null(attr(b, "D")), logical(1L)))
  # plug-in p-values are only available for the standard double bootstrap
  has.ppv <- identical(object$double.bootstrap, "standard") &&
    all(vapply(boots, function(b) !is.null(attr(b, "plugin.pvalues")), logical(1L)))

  if (!has.test && "test" %in% type) {
    if (!type.missing) {
      stop("restriktor ERROR: type = \"test\" requires bootstrapped D values; ",
           "use conTestD(..., return.test = TRUE).")
    }
    type <- setdiff(type, "test")
  }
  if (!has.ppv && "ppv" %in% type) {
    if (!type.missing) {
      stop("restriktor ERROR: type = \"ppv\" requires plug-in p-values; ",
           "use conTestD(..., double.bootstrap = \"standard\").")
    }
    type <- setdiff(type, "ppv")
  }
  if (length(type) == 0L) {
    stop("restriktor ERROR: nothing to plot; use conTestD(..., return.test = TRUE) ",
         "and/or double.bootstrap = \"standard\".")
  }

  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))
  par(mfrow = c(length(type), length(boots)))

  draw_hist <- function(values, main.i, xlab.i, at = NULL) {
    values <- values[is.finite(values)]
    if (length(values) == 0L) {
      stop("restriktor ERROR: no successful bootstrap draws to plot.")
    }
    h <- hist(values, plot = FALSE, breaks = breaks)
    plot(h, ...,
         freq     = freq,
         main     = main.i,
         xlab     = xlab.i,
         ylab     = ylab,
         cex.axis = cex.axis,
         cex.main = cex.main,
         cex.lab  = cex.lab,
         col      = col,
         border   = border,
         axes     = FALSE,
         xaxt     = "n")
    if (is.null(at)) {
      axis(side = 1)
    } else {
      axis(side = 1, at = at)
    }
    axis(side = 2)
    box(lty = 1, col = "black")
  }

  if ("test" %in% type) {
    xlab.D <- if (xlab == "xlabel") "Bootstrapped D values" else xlab
    for (i in names(boots)) {
      b <- boots[[i]]
      main.D <- if (main == "main") paste("Distr. of D values - Type", i) else main
      D.obs <- attr(b, "D.original")
      draw_hist(attr(b, "D"), main.D, xlab.D)

      if (vline) {
        abline(v   = D.obs,
               col = vline.col[1],
               lty = lty[1],
               lwd = lwd)
      }
      if (legend) {
        legend.obj <- c(paste0("observed D = ", sprintf("%.2f", D.obs)),
                        paste0("bootstrap p-value = ", sprintf("%.2f", b[1])))
        legend(loc.legend, legend.obj,
               lty = if (vline) c(lty[1], 0) else c(0, 0),
               col = vline.col[1],
               lwd = lwd,
               cex = cex.legend,
               bty = bty)
      }
    }
  }

  if ("ppv" %in% type) {
    xlab.ppv <- if (xlab == "xlabel") "Bootstrapped plug-in p-values" else xlab
    for (i in names(boots)) {
      b <- boots[[i]]
      main.ppv <- if (main == "main") {
        paste("Distr. of plug-in p-values - Type", i)
      } else {
        main
      }
      adj.a   <- attr(b, "adj.alpha")
      adj.ppv <- attr(b, "adj.pvalue")
      draw_hist(attr(b, "plugin.pvalues"), main.ppv, xlab.ppv,
                at = seq(0, 1, 0.1))

      if (vline) {
        abline(v   = adj.a,
               col = vline.col[1],
               lty = lty[1],
               lwd = lwd)
        abline(v   = adj.ppv,
               col = vline.col[2],
               lty = lty[2],
               lwd = lwd)
      }
      if (legend) {
        legend.obj <- c(paste0("Adjusted alpha = ", sprintf("%.2f", adj.a)),
                        paste0("Adjusted p-value = ", sprintf("%.2f", adj.ppv)))
        legend(loc.legend, legend.obj,
               lty = if (vline) lty[1:2] else 0,
               col = vline.col[1:2],
               lwd = lwd,
               cex = cex.legend,
               bty = bty)
      }
    }
  }

  invisible(x)
}
