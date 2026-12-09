# model based bootstrap
# 'data' are the (weighted) residuals of the observations with a positive
# weight; the model frame, fitted values and weights are in 'boot_fixed' (see
# con_boot_lm()).
con_boot_fixed <- function(data, indices, ...) {
  ldots <- list(...)
  z <- ldots$object
  bf <- ldots$boot_fixed
  ldots$boot_fixed <- NULL
  DATA <- bf$frame
  # the response is the first column of a model frame
  y <- DATA[[1L]]
  y[bf$pos] <- bf$fit[bf$pos] + data[indices] / bf$sqw[bf$pos]
  DATA[[1L]] <- y
  
  con_boot_replicate(z, DATA, ldots)
}
