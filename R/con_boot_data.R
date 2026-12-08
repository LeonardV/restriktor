# standard bootstrap
con_boot_data <- function(data, indices, ...) {
  ldots <- list(...)
  z <- ldots$object
  # in case of weights, the data.frame includes the weights
  # resample data
  DATA <- data[indices, , drop = FALSE]
  # update lm object with boot data and call restriktor
  con_boot_replicate(z, DATA, ldots)
}
