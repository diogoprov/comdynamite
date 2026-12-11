# Validation of unequal visits in observe_detection() (`visits` by step or by site and step,
# issue #271). All data are simulated.
#
# Background. Long-term data sets combine surveys of different effort (for example 3 visits in
# one season and 2 in the others), but `visits` of observe_detection() was one whole number,
# so unequal effort needed one call per effort level and slicing of `series` by hand.
#
# Design (fixed with these criteria, 2026-12-11). `visits` takes one whole number (as before),
# a vector with one value per recorded step (the third dimension of `series`), or a matrix of
# sites x recorded steps; every value is 1 or more (a site that was not surveyed is not a site
# where nothing was found, and is left to the user to set to NA). Each step of `series` is
# surveyed with its own visits. `comm`, the community at the end of the run, is surveyed with
# the visits of the last recorded step. Visits are drawn for all sites up to the largest
# number, and the counts of the visits beyond the number of a site are dropped, so with the
# same number everywhere the run is that of the code before the option for a seed.
#
# Criteria, fixed and committed before implementing and running (2026-12-11):
#   B0. Defaults unchanged: with one number, and with a vector or a matrix that repeat it,
#       outputs are identical() to those of the code before the option (R/detection.R of
#       branch detection-availability at 20b7e1c8, the parent of this change) for 4 cases
#       (counts and presence; with availability 1 and 0.5).
#   B1. By step: 20000 sites, one species, N = 5, p = 0.2, availability 0.5, 4 recorded steps
#       with visits c(1, 2, 3, 5), presence, seed 27201: the share of sites with the species
#       recorded at each step is within 0.012 of 1 - (1 - a (1 - (1 - p)^N))^V.
#   B2. By site and step: 20000 sites in two halves with visits 1 and 4 at step 1 and 4 and 1
#       at step 2, seed 27202: the share in each half and step is within 0.015 of its
#       expectation; `comm` follows the visits of the last step (within 0.015).
#   Tests of the package: a vector of the wrong length, a matrix of the wrong dimensions,
#   values below 1, NA or not whole, and a vector or matrix without `series` stop.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Run from the root of the package: Rscript data-raw/validation_detection_visits.R
# The results are saved in data-raw/validation_detection_visits.rds.
