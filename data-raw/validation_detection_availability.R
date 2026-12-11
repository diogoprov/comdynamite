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

# ⚙️ Settings ----
# =================================================================================================
old_ref <- "a53256c6"    # the code before the option (origin/main when the criteria were fixed)
n_sites <- 20000         # sites per cell of A1 and A2
tol_a1 <- 0.012          # A1: absolute tolerance on the share of sites with the species recorded
tol_a2 <- 0.02           # A2: relative tolerance on the mean count

devtools::load_all(quiet = TRUE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
cat("⏱️", stamp(), "start\n")

# 1. A0: defaults against the code before the option ----
# =================================================================================================
# the old R/detection.R is evaluated in an environment whose parent is the package namespace,
# so that it finds the same helpers
old <- new.env(parent = asNamespace("comdynamite"))
eval(parse(text = system(paste0("git show ", old_ref, ":R/detection.R"), intern = TRUE)),
     envir = old)
comm <- matrix(c(5, 0, 2, 10, 1, 0, 30, 4, 7, 3, 0, 12), 3,
               dimnames = list(paste0("s", 1:3), c("a", "b", "c", "d")))
data <- mc_data(comm, series = array(c(comm, comm * 2, comm + 1), c(3, 4, 3),
                                     dimnames = c(dimnames(comm), list(NULL))))
cases <- list(
  counts_one = list(detection = 0.3, record = "counts"),
  presence_one = list(detection = 0.3, record = "presence"),
  counts_species = list(detection = c(a = 0.1, b = 0.5, c = 0.9, d = 0.2), record = "counts"),
  presence_species = list(detection = c(a = 0.1, b = 0.5, c = 0.9, d = 0.2),
                          record = "presence"))
a0 <- vapply(seq_along(cases), function(i) {
  arg <- cases[[i]]
  set.seed(27000 + i)
  before <- old$observe_detection(data, arg$detection, visits = 3, record = arg$record)
  set.seed(27000 + i)
  default <- observe_detection(data, arg$detection, visits = 3, record = arg$record)
  set.seed(27000 + i)
  one <- observe_detection(data, arg$detection, visits = 3, record = arg$record,
                           availability = 1)
  same <- function(new) identical(new$comm, before$comm) && identical(new$series, before$series)
  same(default) && same(one)
}, logical(1))
names(a0) <- names(cases)
cat("A0 identical:", a0, "\n")

# 2. A1: share of sites with the species recorded ----
# =================================================================================================
grid <- expand.grid(N = c(1, 5, 50), p = c(0.1, 0.5), a = c(0.2, 0.6), V = c(1, 3))
grid$expected <- with(grid, 1 - (1 - a * (1 - (1 - p)^N))^V)
grid$observed <- vapply(seq_len(nrow(grid)), function(i) {
  set.seed(27001 + i)
  one <- mc_data(matrix(grid$N[i], n_sites, 1, dimnames = list(NULL, "sp")))
  mean(observe_detection(one, grid$p[i], visits = grid$V[i], record = "presence",
                         availability = grid$a[i])$comm)
}, numeric(1))
grid$pass <- abs(grid$observed - grid$expected) <= tol_a1
print(grid)
cat("A1 passes:", sum(grid$pass), "of", nrow(grid), "; largest deviation",
    signif(max(abs(grid$observed - grid$expected)), 3), "\n")

# 3. A2: mean count with one visit ----
# =================================================================================================
a2 <- data.frame(a = c(0.2, 0.6))
a2$expected <- a2$a * 50 * 0.2
a2$observed <- vapply(seq_len(nrow(a2)), function(i) {
  set.seed(27101 + i)
  one <- mc_data(matrix(50, n_sites, 1, dimnames = list(NULL, "sp")))
  mean(observe_detection(one, 0.2, visits = 1, availability = a2$a[i])$comm)
}, numeric(1))
a2$pass <- abs(a2$observed / a2$expected - 1) <= tol_a2
print(a2)

results <- list(a0 = a0, a1 = grid, a2 = a2, all_pass = all(a0, grid$pass, a2$pass))
saveRDS(results, "data-raw/validation_detection_availability.rds")
cat("✅ all pass:", results$all_pass, "\n⏱️", stamp(), "end\n")

# RUN LOG 2026-12-11 17:42 America/Campo_Grande: A0 identical() in the 4 cases; A1 24 of 24 cells
# within 0.012 (largest deviation 0.0092); A2 mean counts 1.999 (expected 2) and 5.969 (6), within
# 2%. All criteria pass.
