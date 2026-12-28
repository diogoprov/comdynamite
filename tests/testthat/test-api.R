# The interface frozen for 1.0.0: every exported function with its arguments and defaults, and
# the arguments of the S3 methods, compared with api.txt. A difference is not always an error:
# a new function, or a new argument at the end with a default that keeps the old results, is
# allowed. A name that is removed, renamed or moved needs a deprecation first. After a change
# that is meant, write the file again with
#   writeLines(api_lines(), "tests/testthat/api.txt")
# and say in NEWS.md what changed.

api_lines <- function() {
  ns <- asNamespace("comdynamite")
  signature_of <- function(name, f) {
    args <- formals(f)
    text <- vapply(names(args), function(a) {
      default <- paste(deparse(args[[a]], width.cutoff = 500L), collapse = " ")
      if (nzchar(default)) paste(a, "=", default) else a
    }, "")
    paste0(name, "(", paste(text, collapse = ", "), ")")
  }
  exports <- sort(getNamespaceExports(ns), method = "radix")
  exports <- exports[vapply(exports, function(x) is.function(get(x, ns)), NA)]
  methods <- getNamespaceInfo(ns, "S3methods")
  methods <- sort(unique(paste(methods[, 1], methods[, 2], sep = ".")), method = "radix")
  methods <- methods[vapply(methods, exists, NA, envir = ns, inherits = FALSE)]
  c("# exported functions",
    vapply(exports, function(x) signature_of(x, get(x, ns)), "", USE.NAMES = FALSE),
    "# S3 methods",
    vapply(methods, function(x) signature_of(x, get(x, ns)), "", USE.NAMES = FALSE))
}

test_that("the interface is the one frozen for 1.0.0", {
  skip_on_covr()  # covr writes its counters into the defaults
  frozen <- readLines(test_path("api.txt"), encoding = "UTF-8")
  now <- api_lines()
  expect_identical(setdiff(frozen, now), character(0))
  expect_identical(setdiff(now, frozen), character(0))
})

test_that("methods warn about an argument they do not have", {
  set.seed(1)
  x <- data.frame(a = stats::rnorm(12), b = stats::rnorm(12))
  fit <- structure(list(fit = stats::lm(b ~ a, x)), class = "drift_test")
  expect_silent(stats::confint(fit, level = 0.5))
  expect_warning(stats::confint(fit, levels = 0.5), "levels")
})
