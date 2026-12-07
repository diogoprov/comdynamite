# Fixtures of the regression test M0 of the measurement error and the sessions by groups of
# sites of sample_individuals() (#233): the outputs of the cases of
# tests/testthat/helper-measurement.R with the code of commit 7d6d8c1b
# (c8-sample-snapshots), before the arguments `measurement_var`, `measurement_icc`,
# `replicates` and `true_trait` and the vector `session` existed. The test in
# tests/testthat/test-measurement.R and data-raw/validation_measurement.R compare the
# current code with them (identical() in the validation, on the machine that wrote them).
#
# Run once, from an export of 7d6d8c1b (git archive) with only the helper file of the cases
# added (helper-individuals-natal.R is already there), the output path given as argument:
#   Rscript data-raw/sample_pre_measurement_fixtures.R <path to sample_pre_measurement.rds>
# Do not run it again with a later code: the fixtures would then test nothing.

if (sys.nframe() == 0) {
  out_file <- commandArgs(trailingOnly = TRUE)[1]
  stopifnot("give the path of the fixture file" = !is.na(out_file))
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  # the code before the option has no measurement error
  stopifnot(!"measurement_var" %in% names(formals(sample_individuals)))
  source("tests/testthat/helper-individuals-natal.R")
  source("tests/testthat/helper-measurement.R")
  cases <- sample_pre_measurement_cases()
  saveRDS(lapply(cases, function(run) run()), out_file, compress = "xz")
}
