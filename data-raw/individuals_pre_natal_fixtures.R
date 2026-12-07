# Fixtures of the regression test N0 of natal plasticity (#229): the outputs of the cases of
# tests/testthat/helper-individuals-natal.R with the engine of commit 0bccb18f (site-scales),
# before `individual_control(plasticity = "natal")` existed. The test in
# tests/testthat/test-individuals-natal.R compares the current engine with them, bit for bit
# (without the element `control`, as in the fixtures of individuals_v0).
#
# Run once, from a checkout of 0bccb18f (with only the two helper files of the cases added:
# helper-individuals-v0.R, already there, and helper-individuals-natal.R):
#   Rscript data-raw/individuals_pre_natal_fixtures.R
# Do not run it again with a later engine: the fixtures would then test nothing.

if (sys.nframe() == 0) {
  devtools::load_all(quiet = TRUE)
  source("tests/testthat/helper-individuals-v0.R")
  source("tests/testthat/helper-individuals-natal.R")
  cases <- individuals_pre_natal_cases()
  out <- lapply(cases, function(run) individuals_v0_strip(run()))
  saveRDS(out, "tests/testthat/fixtures/individuals_pre_natal.rds", compress = "xz")
}
