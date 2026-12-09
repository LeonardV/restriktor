# S3 methods for mock classes in the tests.
#
# UseMethod() does not look in the environment of a test, so a method for a
# mock class has to be registered. registerS3method() alone would leave the
# method in the S3 registry of the session after the tests; this helper
# registers the method and returns a function that removes it again (or puts
# back the method that was registered before):
#
#   unregister <- register_s3_for_test("coef", "myclass", function(object, ...) 1)
#   on.exit(unregister(), add = TRUE)
register_s3_for_test <- function(generic, class, method) {
  ns    <- topenv(environment(get(generic, mode = "function")))
  table <- get(".__S3MethodsTable__.", envir = ns, inherits = FALSE)
  name  <- paste(generic, class, sep = ".")
  had   <- exists(name, envir = table, inherits = FALSE)
  old   <- if (had) get(name, envir = table, inherits = FALSE)
  registerS3method(generic, class, method, envir = ns)
  invisible(function() {
    if (had) {
      assign(name, old, envir = table)
    } else if (exists(name, envir = table, inherits = FALSE)) {
      rm(list = name, envir = table)
    }
    invisible(NULL)
  })
}
