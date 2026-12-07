# Fixtures of the regression test P0 of sample_individuals(source = "snapshot") (#232): the
# outputs of the cases of tests/testthat/helper-sample-snapshot.R with the code of commit
# 6b62360b (natal-plasticity), before the source "snapshot" existed. The test in
# tests/testthat/test-sample-snapshot.R and data-raw/validation_sample_snapshots.R compare
# the current code with them, bit for bit.
#
# Run once, from an export of 6b62360b (git archive) with only the helper file of the cases
# added (helper-individuals-natal.R is already there), the output path given as argument:
#   Rscript data-raw/sample_pre_snapshot_fixtures.R <path to sample_pre_snapshot.rds>
# Do not run it again with a later code: the fixtures would then test nothing.

if (sys.nframe() == 0) {
  out_file <- commandArgs(trailingOnly = TRUE)[1]
  stopifnot("give the path of the fixture file" = !is.na(out_file))
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  # the code before the option has no source "snapshot"
  stopifnot(!"snapshot" %in% eval(formals(sample_individuals)$source))
  source("tests/testthat/helper-individuals-natal.R")
  source("tests/testthat/helper-sample-snapshot.R")
  cases <- sample_pre_snapshot_cases()
  saveRDS(lapply(cases, function(run) run()), out_file, compress = "xz")
}
