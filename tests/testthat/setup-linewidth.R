# Long output text is wrapped at getOption("restriktor.linewidth", 76) characters
# (see R/output_wrap.R). In the tests, this is switched off, such that the
# expected (error) messages can be matched as one line; the wrapping itself is
# tested in test-output-wrap-messages.R.
# The previous value is restored in teardown-linewidth.R, which testthat runs
# after the tests (base R only: withr is not a declared dependency).
.restriktor_test_old_options <- options(restriktor.linewidth = Inf)
