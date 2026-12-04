# Fixtures of the regression test V0 of simulate_individuals(): the outputs of the cases of
# tests/testthat/helper-individuals-v0.R with the engine of commit afd362c9, before
# plasticity, an environment that varies in time and several traits were added. The test in
# tests/testthat/test-individuals-mv.R compares the current engine with them, bit for bit
# (the element `control`, which gained settings, is left out).
#
# Run once, from a checkout of afd362c9 (with only the helper file added):
#   Rscript data-raw/individuals_v0_fixtures.R
# Do not run it again with a later engine: the fixtures would then test nothing.

if (sys.nframe() == 0) {
  devtools::load_all(quiet = TRUE)
  source("tests/testthat/helper-individuals-v0.R")
  cases <- individuals_v0_cases()
  out <- lapply(cases, function(run) individuals_v0_strip(run()))
  saveRDS(out, "tests/testthat/fixtures/individuals_v0.rds", compress = "xz")
}
