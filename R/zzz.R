.onAttach <- function(libname, pkgname) {
    version <- read.dcf(file=system.file("DESCRIPTION", package=pkgname),
                      fields="Version")
    packageStartupMessage("This is ",paste(pkgname, version))
    packageStartupMessage("Please report any bugs to info@restriktor.org")
}

utils::globalVariables(c("green", "reset", "Value", 
                         "Group_hypo_comparison", "Group_pop_values", 
                         "sample_value", "percentile_value",
                         "percentile_label", "Group", "OverallGoric",
                         "GORICA_weight_m",
                         # rlang/ggplot2 data pronoun, used inside aes()
                         ".data"
                         ))

# Packages in Suggests (ggplot2, future, future.apply, progressr, tmvtnorm)
# are only needed for specific features. check_suggested() stops with a clear
# message when such a package is not installed; has_suggested() is for the
# places with a fallback (e.g., sequential instead of parallel).
check_suggested <- function(pkg, what) {
  if (!has_suggested(pkg)) {
    stop("restriktor ERROR: ", what, " requires the '", pkg, "' package, ",
         "which is not installed. Please install it with ",
         "install.packages(\"", pkg, "\").", call. = FALSE)
  }
  invisible(TRUE)
}

# (a separate function, so that tests can mock a package as not installed)
has_suggested <- function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}
