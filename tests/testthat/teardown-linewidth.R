# Restores the option that was set in setup-linewidth.R, such that running the
# tests does not change the options of the session (e.g., with the devtools test function).
if (exists(".restriktor_test_old_options", inherits = TRUE)) {
  options(.restriktor_test_old_options)
}
