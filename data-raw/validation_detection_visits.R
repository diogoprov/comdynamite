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

# ⚙️ Settings ----
# =================================================================================================
old_ref <- "20b7e1c8"    # the code before the option (branch detection-availability)
n_sites <- 20000         # sites of B1 and B2
tol_b1 <- 0.012          # B1: absolute tolerance on the share of sites with the species recorded
tol_b2 <- 0.015          # B2: the same, for each half of the sites (10000 sites)

devtools::load_all(quiet = TRUE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
cat("⏱️", stamp(), "start\n")
expected <- function(N, p, a, V) 1 - (1 - a * (1 - (1 - p)^N))^V

# 1. B0: equal visits against the code before the option ----
# =================================================================================================
old <- new.env(parent = asNamespace("comdynamite"))
eval(parse(text = system(paste0("git show ", old_ref, ":R/detection.R"), intern = TRUE)),
     envir = old)
comm <- matrix(c(5, 0, 2, 10, 1, 0, 30, 4, 7, 3, 0, 12), 3,
               dimnames = list(paste0("s", 1:3), c("a", "b", "c", "d")))
data <- mc_data(comm, series = array(c(comm, comm * 2, comm + 1), c(3, 4, 3),
                                     dimnames = c(dimnames(comm), list(NULL))))
cases <- expand.grid(record = c("counts", "presence"), availability = c(1, 0.5),
                     stringsAsFactors = FALSE)
b0 <- vapply(seq_len(nrow(cases)), function(i) {
  run <- function(f, visits) {
    set.seed(27200 + i)
    f(data, 0.3, visits = visits, record = cases$record[i],
      availability = cases$availability[i])
  }
  before <- run(old$observe_detection, 3)
  same <- function(new) identical(new$comm, before$comm) && identical(new$series, before$series)
  same(run(observe_detection, 3)) && same(run(observe_detection, c(3, 3, 3))) &&
    same(run(observe_detection, matrix(3, 3, 3)))
}, logical(1))
cat("B0 identical:", b0, "\n")

# 2. B1: visits by step ----
# =================================================================================================
one <- mc_data(matrix(5, n_sites, 1, dimnames = list(NULL, "sp")),
               series = array(5, c(n_sites, 1, 4), dimnames = list(NULL, "sp", NULL)))
set.seed(27201)
seen <- observe_detection(one, 0.2, visits = c(1, 2, 3, 5), record = "presence",
                          availability = 0.5)
b1 <- data.frame(visits = c(1, 2, 3, 5), expected = expected(5, 0.2, 0.5, c(1, 2, 3, 5)),
                 observed = colMeans(seen$series[, 1, ]))
b1$pass <- abs(b1$observed - b1$expected) <= tol_b1
print(b1)

# 3. B2: visits by site and step ----
# =================================================================================================
two <- mc_data(matrix(5, n_sites, 1, dimnames = list(NULL, "sp")),
               series = array(5, c(n_sites, 1, 2), dimnames = list(NULL, "sp", NULL)))
half <- rep(1:2, each = n_sites / 2)
visits <- cbind(c(1, 4)[half], c(4, 1)[half])
set.seed(27202)
seen <- observe_detection(two, 0.2, visits = visits, record = "presence", availability = 0.5)
b2 <- expand.grid(half = 1:2, step = 1:2)
b2$visits <- visits[cbind(match(b2$half, half), b2$step)]
b2$expected <- expected(5, 0.2, 0.5, b2$visits)
b2$observed <- mapply(function(h, t) mean(seen$series[half == h, 1, t]), b2$half, b2$step)
b2 <- rbind(b2, data.frame(half = 1:2, step = "comm", visits = c(4, 1),
                           expected = expected(5, 0.2, 0.5, c(4, 1)),
                           observed = c(mean(seen$comm[half == 1, 1]),
                                        mean(seen$comm[half == 2, 1]))))
b2$pass <- abs(b2$observed - b2$expected) <= tol_b2
print(b2)

results <- list(b0 = b0, b1 = b1, b2 = b2, all_pass = all(b0, b1$pass, b2$pass))
saveRDS(results, "data-raw/validation_detection_visits.rds")
cat("✅ all pass:", results$all_pass, "\n⏱️", stamp(), "end\n")

# RUN LOG 2026-12-11 17:43 America/Campo_Grande: B0 identical() in the 4 cases (one number, a
# vector and a matrix that repeat it); B1 4 of 4 steps within 0.012 (largest deviation 0.0048);
# B2 6 of 6 within 0.015 (largest 0.0095), comm with the visits of the last step. All pass.
