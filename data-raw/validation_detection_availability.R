# Validation of species availability in observe_detection() (`availability`, issue #270).
# All data are simulated.
#
# Background. observe_detection() detects each individual in each visit with probability
# `detection`, so a population of tens of individuals is found in almost every visit and
# simulated surveys are close to the true community. Anurans and other taxa surveyed by
# calling or activity are missed mostly because a species is not active on a given night.
#
# Design (fixed with these criteria, 2026-12-11). New argument
# `observe_detection(availability = 1)`: one probability, or one per species named by species.
# In each visit, each species present in a site is available with probability `availability`,
# independently among sites, species and visits; the count of an available species is
# binomial(N, detection) as before and that of an unavailable species is 0. The record keeps
# the largest count over visits (or detected at least once). With N individuals, detection p,
# availability a and V visits, a species is recorded with probability
#     1 - (1 - a (1 - (1 - p)^N))^V,
# and with one visit its mean count is a N p. With availability 1 no random number is drawn
# for it, so the run is that of the code before the option.
#
# Criteria, fixed and committed before implementing and running (2026-12-11):
#   A0. Defaults unchanged: for 4 cases (counts and presence; one detection and one per
#       species; mc_data with series), outputs with the default and with availability = 1 are
#       identical() to those of the code before the option (R/detection.R at origin/main
#       a53256c6), for the same seed.
#   A1. Presence: 20000 sites per cell, one species, N in (1, 5, 50), p in (0.1, 0.5),
#       a in (0.2, 0.6), V in (1, 3) (24 cells), seed 27001 + cell. The share of sites with
#       the species recorded is within 0.012 of 1 - (1 - a (1 - (1 - p)^N))^V (at most 3.4
#       standard errors of a binomial share of 20000).
#   A2. Counts: one visit, N = 50, p = 0.2, a in (0.2, 0.6), 20000 sites, seed 27101 + cell:
#       the mean recorded count is within 2% of a N p.
#   A3. Availability per species: a = c(sp1 = 0, sp2 = 1) records nothing of sp1 and gives for
#       sp2 the record of availability 1 (test of the package).
#   Tests of the package: availability outside [0, 1], NA, or per species without the names
#   of all species stop.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Run from the root of the package: Rscript data-raw/validation_detection_availability.R
# The results are saved in data-raw/validation_detection_availability.rds.
