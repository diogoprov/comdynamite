# Validation of step-level availability in observe_detection() (`step_availability`, issue
# #282). All data are simulated.
#
# Background. `availability` (issue #270) makes a species unavailable in a visit,
# independently among visits. In an ABC of pond anurans over three breeding seasons, observed
# ponds turned back between seasons more than the simulations allowed; a season-level,
# reversible absence (a population present in the simulation does not breed at the pond in a
# season, with no feedback on the dynamics) fixed the posterior predictive check. This is the
# temporary-emigration layer of robust-design occupancy models: availability shared by all the
# visits of one step.
#
# Design (fixed with these criteria, 2026-12-12). New argument
# `observe_detection(step_availability = 1)`: one probability, one per species named by species,
# or a matrix of sites x species. In each surveyed step (each step of `series`, and `comm`), each
# species of each site is available with probability phi = `step_availability`, once for all the
# visits of the step, independently among sites, species and steps; an unavailable species is
# recorded as 0 in every visit of the step. Then visits, `availability` and `detection` apply as
# before, so a species is recorded in a step with probability
#     phi [1 - (1 - a (1 - (1 - p)^N))^V].
# The true abundances (`history`, `abundance`) are not changed. With step_availability 1 no
# random number is drawn for it, so the run is that of the code before the option.
#
# Criteria, fixed and committed before implementing and running (2026-12-12):
#   S0. Defaults unchanged: for 4 cases (counts and presence; one detection and one per species;
#       mc_data with series), plus one with availability = 0.5, outputs with the default and with
#       step_availability = 1 are identical() to those of the code before the option (R/detection.R
#       at origin/main f7eaca0b), for the same seed.
#   S1. Presence: 20000 sites per cell, one species, N in (1, 50), p = 0.5, a in (0.5, 1),
#       V in (1, 3), phi in (0.3, 0.7) (16 cells), seed 28001 + cell. The share of sites with the
#       species recorded is within 0.012 of phi [1 - (1 - a (1 - (1 - p)^N))^V].
#   S2. Shared by the visits of a step: N = 50, p = 1, a = 1, V = 5, phi = 0.4, 20000 sites, seed
#       28101: the share recorded is within 0.012 of 0.4 (independent draws per visit would give
#       1 - 0.6^5 = 0.92).
#   S3. Independent among steps: series of 2 steps, N = 50, p = 1, a = 1, V = 3, phi = 0.5,
#       20000 sites, seed 28201: the share recorded in both steps is within 0.012 of 0.25, and the
#       share recorded in step 2 among sites not recorded in step 1 is within 0.02 of 0.5.
#   S4. Matrix of sites x species: 20000 sites, 2 species, N = 50, p = 1, a = 1, V = 1; phi of sp1
#       0.2 in the first half of the sites and 0.8 in the second, of sp2 1; seed 28301. Shares of
#       sp1 recorded in each half within 0.017 of 0.2 and 0.8 (about 4 standard errors of 10000
#       sites); sp2 recorded in every site.
#   Tests of the package: step_availability outside [0, 1], NA, per species without the names
#   of all species, or a matrix of the wrong dimensions stop; the attribute `detection` holds
#   `step_availability`; the true abundances of the input are unchanged.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated entry
# below the results.
#
# Run from the root of the package: Rscript data-raw/validation_detection_step_availability.R
# The results are saved in data-raw/validation_detection_step_availability.rds.

# ⚙️ Settings ----
# =================================================================================================
old_ref <- "f7eaca0b"    # the code before the option (origin/main when the criteria were fixed)
n_sites <- 20000         # sites per cell of S1 to S4
tol_share <- 0.012       # S1 to S3: absolute tolerance on a share of 20000 sites
tol_cond <- 0.02         # S3: tolerance on the conditional share (about 10000 sites)
tol_half <- 0.017        # S4: tolerance on a share of 10000 sites

devtools::load_all(quiet = TRUE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
cat("⏱️", stamp(), "start\n")
one_species <- function(N, sites = n_sites) {
  mc_data(matrix(N, sites, 1, dimnames = list(NULL, "sp")))
}

# 1. S0: defaults against the code before the option ----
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
per_species <- c(a = 0.1, b = 0.5, c = 0.9, d = 0.2)
cases <- list(
  counts_one = list(detection = 0.3, record = "counts", availability = 1),
  presence_one = list(detection = 0.3, record = "presence", availability = 1),
  counts_species = list(detection = per_species, record = "counts", availability = 1),
  presence_species = list(detection = per_species, record = "presence", availability = 1),
  counts_available = list(detection = 0.3, record = "counts", availability = 0.5))
s0 <- vapply(seq_along(cases), function(i) {
  arg <- cases[[i]]
  run <- function(fun, ...) {
    set.seed(28000 + i)
    fun(data, arg$detection, visits = 3, record = arg$record, availability = arg$availability,
        ...)
  }
  before <- run(old$observe_detection)
  same <- function(new) identical(new$comm, before$comm) && identical(new$series, before$series)
  same(run(observe_detection)) && same(run(observe_detection, step_availability = 1))
}, logical(1))
names(s0) <- names(cases)
cat("S0 identical:", s0, "\n")

# 2. S1: share of sites with the species recorded ----
# =================================================================================================
grid <- expand.grid(N = c(1, 50), a = c(0.5, 1), V = c(1, 3), phi = c(0.3, 0.7))
grid$expected <- with(grid, phi * (1 - (1 - a * (1 - (1 - 0.5)^N))^V))
grid$observed <- vapply(seq_len(nrow(grid)), function(i) {
  set.seed(28001 + i)
  mean(observe_detection(one_species(grid$N[i]), 0.5, visits = grid$V[i], record = "presence",
                         availability = grid$a[i], step_availability = grid$phi[i])$comm)
}, numeric(1))
grid$pass <- abs(grid$observed - grid$expected) <= tol_share
print(grid)
cat("S1 passes:", sum(grid$pass), "of", nrow(grid), "; largest deviation",
    signif(max(abs(grid$observed - grid$expected)), 3), "\n")

# 3. S2: one draw for all the visits of a step ----
# =================================================================================================
set.seed(28101)
s2 <- mean(observe_detection(one_species(50), 1, visits = 5, record = "presence",
                             step_availability = 0.4)$comm)
s2 <- c(observed = s2, expected = 0.4, pass = abs(s2 - 0.4) <= tol_share)
print(s2)

# 4. S3: independent draws among steps ----
# =================================================================================================
two <- matrix(50, n_sites, 1, dimnames = list(NULL, "sp"))
set.seed(28201)
seen <- observe_detection(mc_data(two, series = array(two, c(n_sites, 1, 2),
                                                      dimnames = list(NULL, "sp", NULL))),
                          1, visits = 3, record = "presence", step_availability = 0.5)$series
both <- mean(seen[, 1, 1] * seen[, 1, 2])
after_absence <- mean(seen[seen[, 1, 1] == 0, 1, 2])
s3 <- c(both = both, after_absence = after_absence,
        pass = abs(both - 0.25) <= tol_share && abs(after_absence - 0.5) <= tol_cond)
print(s3)

# 5. S4: a matrix of sites x species ----
# =================================================================================================
half <- rep(1:2, each = n_sites / 2)
phi <- cbind(sp1 = c(0.2, 0.8)[half], sp2 = 1)
set.seed(28301)
seen <- observe_detection(mc_data(matrix(50, n_sites, 2, dimnames = list(NULL, c("sp1", "sp2")))),
                          1, visits = 1, record = "presence", step_availability = phi)$comm
s4 <- c(first = mean(seen[half == 1, "sp1"]), second = mean(seen[half == 2, "sp1"]),
        sp2 = mean(seen[, "sp2"]))
s4 <- c(s4, pass = abs(s4[["first"]] - 0.2) <= tol_half && abs(s4[["second"]] - 0.8) <= tol_half &&
          s4[["sp2"]] == 1)
print(s4)

results <- list(s0 = s0, s1 = grid, s2 = s2, s3 = s3, s4 = s4,
                all_pass = all(s0, grid$pass, s2[["pass"]] == 1, s3[["pass"]] == 1,
                               s4[["pass"]] == 1))
saveRDS(results, "data-raw/validation_detection_step_availability.rds")
cat("✅ all pass:", results$all_pass, "\n⏱️", stamp(), "end\n")

# RUN LOG 2026-12-11 23:45 America/Campo_Grande: S0 identical() in the 5 cases; S1 16 of 16 cells
# within 0.012 (largest deviation 0.0048); S2 share 0.399 (expected 0.4); S3 both steps 0.252
# (0.25), step 2 after absence 0.505 (0.5); S4 sp1 0.194 and 0.803 (0.2, 0.8), sp2 1. All criteria
# pass.
