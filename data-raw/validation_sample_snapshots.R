# Validation of sample_individuals(source = "snapshot"): per-site samples drawn from the
# individuals of simulate_individuals() (issue #232). All data are simulated.
#
# Background. sample_individuals() takes one `n` for every population and, for the output of
# simulate_individuals(), draws individuals around the means and variances of the
# populations instead of taking the individuals of the snapshots, which carry the realised
# covariance, linkage disequilibrium and drift. Field data have a different sample size per
# site (e.g. 30-50 individuals in each of 21 ponds). Item C8 of the second IBM pilot of a
# study of within-pond phenotypic variance.
#
# Design (fixed with these criteria, 2026-12-07). With `source = "snapshot"` (only for
# simulate_individuals() run with snapshots):
#   - `step`: one or more recorded steps (NULL: the last recorded step); several steps give
#     allochronic samples, with a column `step`, each date drawn on its own.
#   - `n`: one whole number, or one per site (a vector named with the sites, in any order, or
#     unnamed in the order of the sites); it applies to each population (site and species)
#     of that site. Individuals are drawn without replacement within each population. A
#     population with fewer individuals than asked gives all of them; the shortfall is
#     reported in an attribute `shortfall` (a data frame of step, site, species, asked, got)
#     and in one warning. `fraction` (each individual kept with that probability) and
#     `min_n` work as for the other sources.
#   - `visits`: each visit draws its own sample from the same snapshot (an individual can
#     be measured in two visits). `session_sd` and `session` work as for the other sources.
#   - `intraspecific_sd`, when given, adds a normal error to the phenotype (one value or one
#     per trait). The other arguments of the trait model (local_adaptation, population_sd,
#     displacement, displacement_width, env, cover, founder_sd, monopolization, gene_flow)
#     must keep their defaults, otherwise it stops.
#   - Output: one row per individual measured, with `step`/`visit` as for the other sources,
#     `site`, `species`, `individual` (its identifier in the snapshot), `abundance` (of the
#     population in the snapshot) and the phenotype, named `trait` with one trait or after
#     the axes with several (with the trait names in the attribute "traits", as for
#     source = "evolution"). With `oracle = TRUE`, also the columns of the snapshot that the
#     field does not see, prefixed with `oracle_`: breeding values, plastic parts,
#     microsite_env and, when present, natal_site.
#   - It stops when `x` is not from simulate_individuals(), has no snapshots, or has none at
#     a requested step.
#
# Criteria, fixed and committed before implementing and running (2026-12-07):
#   P0. Other sources unchanged: for "traits" and "evolution", outputs identical() to the
#       code before the option (natal-plasticity at 6b62360b) for a seed, in 6 cases (one
#       and several steps, visits, session_sd, one and several traits).
#   P1. Sample sizes: a simulation of 21 sites with unequal populations (snapshot sizes from
#       about 20 to 400) and n drawn from 30:50 per site (seed 11101): for every site,
#       rows = min(n_j, population size); the attribute `shortfall` lists exactly the sites
#       where n_j exceeds the population, and one warning is given. Also with a named n in
#       shuffled order. Criterion: equality.
#   P2. Without replacement: no `individual` is repeated within a site, step and visit in
#       200 samples of P1. Criterion: no duplicate.
#   P3. Exhaustive sample: with n at least the size of every population, the sample is the
#       snapshot itself: the set of identifiers and the phenotypes equal those of the
#       snapshot. Criterion: identical() after ordering by identifier.
#   P4. Unbiased draws: one site of 400 individuals, n = 100, 2000 samples (seed 11401). (a)
#       The mean over samples of the sample variance of the phenotype is within 1% of the
#       variance of the snapshot (both with divisor n - 1; for sampling without replacement
#       this is exact in expectation for the finite-population variance with divisor N - 1).
#       (b) The inclusion count of each individual is consistent with uniform inclusion:
#       chi-square test against 2000 x 100 / 400 = 500 per individual, p > 0.001. (c) With
#       two traits, the mean of the sample covariance matrices is within 0.01 of the
#       snapshot covariance on the correlation scale.
#   P5. Several steps: with step = c(10, 20, 30) every row comes from the snapshot of its
#       step (its identifier and phenotype are found in that snapshot) and the per-site sizes
#       of P1 hold at each step.
#   P6. Errors: x without snapshots, a step without snapshot, a vector n of wrong length or
#       with unknown site names, a trait-model argument away from its default.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Results (2026-12-07, full run, 6 s on one core, with the code of commit 2b96210d and the
# criteria of commit 536edba2). No criterion was changed. All of P0 to P6 passed. The script
# was run in full twice, before and after the commit of the code, with identical results;
# before them it was run with SNAPSHOT_SMOKE=1 (5 samples in P2, 50 in P4), to check that it
# runs: P4 (a) and (c) then failed, as expected of 50 samples (ratio 0.981, departure 0.029),
# and the rest passed.
# Choices left to the implementation: the fixture of P0 for the code before the option
# (tests/testthat/fixtures/sample_pre_snapshot.rds) was written by
# data-raw/sample_pre_snapshot_fixtures.R in an export of commit 6b62360b, with the cases of
# tests/testthat/helper-sample-snapshot.R. The simulations: 21 sites of an implicit
# landscape, one species (optimum 50, sigma 20, r_max 5), selection on fecundity with 20 to
# 400 microsites per site (steps of 19), environment 50 (90 in sites 5, 10 and 15, which
# are then not always full), dispersal 0.05, G = 4 and E = 2 (two traits: G = [4, 1.5; 1.5,
# 2], E = diag(2, 1), second axis with optimum 0 and sigma 5), 30 steps, snapshots at steps
# 10, 20 and 30; seeds 11001 (one trait) and 11002 (two traits). Seeds where the header
# gives none: 11201 (P2), 11301 (P3), 11402 (P4 c), 11501 (P5). P1 to P4 use the snapshot of
# step 30; the site of 400 individuals of P4 is site 21, taken from samples of n = 100 of
# every site. P4 (c): the difference between the mean of the sample covariance matrices and
# the covariance matrix of the snapshot, divided by the products of the standard deviations
# of the snapshot. Design: `n = Inf` asks for all and gives no shortfall; the shortfall
# lists populations present in the snapshot only; within a population the rows keep the
# order of the snapshot; `oracle = TRUE` carries every column of the snapshot other than
# the identifier, site, species and phenotype, the realised fitness included.
# P0: the six cases (sources "traits" and "evolution": one step; steps 6 and 12 with
#    `fraction`, `min_n` and `cover`; 3 visits with session_sd and session = "visit"; one
#    step; two steps with 2 visits, session_sd and intraspecific_sd; the same with two
#    traits; 84 to 420 rows) were identical to the outputs of the code of 6b62360b.
# P1: sizes of the snapshot 20, 39, 58, ..., 400 (site 15: 138 of 286 microsites); n drawn:
#    40 36 32 34 30 46 50 37 47 41 46 39 35 39 43 44 40 44 46 44 42. Rows per site equal to
#    min(n_j, size) at the 21 sites (835 rows), with n unnamed and with n named in shuffled
#    order; n exceeded the population in site 1 only (asked 40, got 20), which is the only
#    row of `shortfall`; one warning in each call.
# P2: 200 samples of steps 10, 20 and 30 with 2 visits (1 002 000 rows): none with an
#    individual repeated within a site, step and visit. Not a criterion: in all 200 some
#    individual was measured in both visits of a step.
# P3: with n equal to the sizes, n = 1000 and n = Inf, with one trait (4262 individuals)
#    and two (4223), the identifiers, sites and phenotypes of the sample were identical to
#    those of the snapshot, ordered by identifier (6 of 6).
# P4, site 21 (400 individuals), n = 100, 2000 samples:
#    (a) mean sample variance 5.5272 against 5.5500 in the snapshot: ratio 0.9959 (limit 1
#    +- 0.01).
#    (b) inclusion counts from 453 to 555 against 500 expected: chi-square 307.8 with 399
#    degrees of freedom, p = 0.9998 (limit p > 0.001). The counts of a sample without
#    replacement have variance 2000 x 0.25 x 0.75 = 375, less than the 500 of the test, so
#    the test is conservative: 307.8 / 399 = 0.77.
#    (c) two traits (correlation 0.290 in the snapshot): departures on the correlation
#    scale +0.0011 (variance of axis 1), -0.0016 (variance of axis 2) and -0.00001
#    (covariance), limit 0.01.
# P5: 835 rows at each of steps 10, 20 and 30; every identifier was found in the snapshot of
#    its step with its phenotype and site, and the rows per site were min(n_j, size) at each
#    step (sizes that changed: site 10, 191, 182, 191; site 15, 185, 139, 138); one
#    shortfall (site 1) at each step.
# P6: the 15 calls stopped with their message: x without snapshots; x from
#    simulate_metacommunity(); step 15; n of length 2; n named with an unknown site; n
#    named for 3 of the 21 sites; and each of local_adaptation, population_sd,
#    displacement, displacement_width, env, cover, founder_sd, monopolization and gene_flow
#    away from its default.
#
# Run from the root of the package: Rscript data-raw/validation_sample_snapshots.R
# The results are saved in data-raw/validation_sample_snapshots.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).

# Settings ----
smoke <- nzchar(Sys.getenv("SNAPSHOT_SMOKE"))
out_file <- "data-raw/validation_sample_snapshots.rds"
fixture_file <- "tests/testthat/fixtures/sample_pre_snapshot.rds"
n_sites <- 21
# microsites of each site: with selection on fecundity a site that fits its species is full
site_sizes <- round(seq(20, 400, length.out = n_sites))
# sites whose environment is far from the optimum, so that they are not full and their
# numbers change between the recorded steps (P5)
poor_sites <- c(5, 10, 15)
record <- c(10, 20, 30)
seed_sim <- 11001      # the two simulations
seed_p1 <- 11101       # n of each site (header) and the draws of P1
seed_p2 <- 11201
seed_p3 <- 11301
seed_p4 <- 11401       # header; P4 (c) uses seed_p4 + 1
seed_p5 <- 11501
n_p2 <- 200            # samples of P2 (header)
n_p4 <- 2000           # samples of P4 (header)
n_p4_ind <- 100        # individuals per sample in P4 (header)

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
size <- function(full, tiny) if (smoke) tiny else full

# The simulations: 21 sites, one species, one and two traits ----
snapshot_sims <- function() {
  ls <- landscape_implicit(n_sites)
  ls$env <- rep(50, n_sites)
  ls$env[poor_sites] <- 90
  tr <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  initial <- cbind(sp1 = site_sizes)
  control <- individual_control(selection = "fecundity", microsites = site_sizes,
                                snapshots = TRUE)
  set.seed(seed_sim)
  one <- simulate_individuals(ls, tr, initial, dispersal = 0.05, n_steps = max(record),
                              record_steps = record,
                              evolution = evolution_control(genetic_var = 4, env_var = 2),
                              control = control)
  axis2 <- data.frame(optimum = 0, sigma = 5, r_max = 1, row.names = "sp1")
  set.seed(seed_sim + 1)
  two <- simulate_individuals(
    ls, list(axis1 = tr, axis2 = axis2), initial, dispersal = 0.05, n_steps = max(record),
    record_steps = record, env = data.frame(axis1 = ls$env, axis2 = 0),
    evolution = evolution_control(genetic_var = matrix(c(4, 1.5, 1.5, 2), 2),
                                  env_var = diag(c(2, 1))),
    control = control)
  list(one = one, two = two, sites = rownames(one$abundance))
}
# the number of individuals of each site in the snapshot of a step
snapshot_sizes <- function(sim, step, sites) {
  as.vector(table(factor(sim$individuals[[paste0("step", step)]]$site, sites)))
}
# a call that gives its value and its warnings
with_warnings <- function(expr) {
  warned <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warned)
}
# the message of the error of a call, NA when it does not stop
error_of <- function(expr) tryCatch({
  expr
  NA_character_
}, error = function(e) conditionMessage(e))

# P0: the other sources against the code before the option ----
p0 <- function() {
  source("tests/testthat/helper-individuals-natal.R", local = TRUE)
  source("tests/testthat/helper-sample-snapshot.R", local = TRUE)
  old <- readRDS(fixture_file)
  cases <- sample_pre_snapshot_cases()
  same <- vapply(names(cases), function(case) identical(cases[[case]](), old[[case]]),
                 logical(1))
  list(same = same, rows = vapply(old, nrow, integer(1)),
       sources = vapply(names(cases), function(case) sub("_.*", "", case), ""),
       pass = setequal(names(cases), names(old)) && length(cases) == 6 && all(same))
}

# P1: the number of individuals of each site ----
p1 <- function(s) {
  set.seed(seed_p1)
  n <- sample(30:50, n_sites, replace = TRUE)
  sizes <- snapshot_sizes(s$one, max(record), s$sites)
  expected <- pmin(n, sizes)
  lacking <- s$sites[n > sizes]
  check <- function(n_arg) {
    got <- with_warnings(sample_individuals(s$one, n = n_arg, source = "snapshot"))
    short <- attr(got$value, "shortfall")
    rows <- as.vector(table(factor(got$value$site, s$sites)))
    list(rows = rows, short = short, warnings = got$warnings,
         pass = identical(rows, as.integer(expected)) &&
           identical(short$site, lacking) &&
           identical(as.numeric(short$asked), as.numeric(n[n > sizes])) &&
           identical(as.numeric(short$got), as.numeric(sizes[n > sizes])) &&
           all(short$step == max(record)) && length(got$warnings) == 1)
  }
  unnamed <- check(n)
  # the same numbers named with the sites, in another order
  named <- check(stats::setNames(n, s$sites)[sample(n_sites)])
  list(n = n, sizes = sizes, expected = expected, lacking = lacking,
       rows_unnamed = unnamed$rows, rows_named = named$rows,
       shortfall = unnamed$short, warnings = c(unnamed$warnings, named$warnings),
       pass_unnamed = unnamed$pass, pass_named = named$pass,
       pass = unnamed$pass && named$pass && length(lacking) > 0 &&
         length(lacking) < n_sites)
}

# P2: no individual twice in a site, step and visit ----
p2 <- function(s, n) {
  set.seed(seed_p2)
  reps <- size(n_p2, 5)
  repeated <- vapply(seq_len(reps), function(i) {
    ind <- suppressWarnings(sample_individuals(s$one, n = n, step = record, visits = 2,
                                               source = "snapshot"))
    c(within = anyDuplicated(ind[c("step", "visit", "site", "individual")]) > 0,
      # not a criterion: an individual can be measured in two visits
      between = anyDuplicated(ind[c("step", "site", "individual")]) > 0,
      rows = nrow(ind))
  }, numeric(3))
  list(samples = reps, with_duplicate = sum(repeated["within", ]),
       with_repeat_between_visits = sum(repeated["between", ]),
       rows = sum(repeated["rows", ]), pass = sum(repeated["within", ]) == 0)
}

# P3: with n of the size of the populations or more, the sample is the snapshot ----
p3 <- function(s) {
  set.seed(seed_p3)
  whole <- function(sim, n, traits) {
    snap <- sim$individuals[[paste0("step", max(record))]]
    snap <- snap[order(snap$id), ]
    ind <- suppressWarnings(sample_individuals(sim, n = n, source = "snapshot"))
    ind <- ind[order(ind$individual), ]
    columns <- if (length(traits) == 1) "phenotype" else paste0("phenotype_", traits)
    identical(ind$individual, snap$id) && identical(ind$site, snap$site) &&
      identical(unname(as.list(ind[traits])), unname(as.list(snap[columns])))
  }
  sizes <- snapshot_sizes(s$one, max(record), s$sites)
  sizes2 <- snapshot_sizes(s$two, max(record), s$sites)
  same <- c(one_exact = whole(s$one, sizes, "trait"),
            one_larger = whole(s$one, 1000, "trait"),
            one_inf = whole(s$one, Inf, "trait"),
            two_exact = whole(s$two, sizes2, c("axis1", "axis2")),
            two_larger = whole(s$two, 1000, c("axis1", "axis2")),
            two_inf = whole(s$two, Inf, c("axis1", "axis2")))
  list(same = same, individuals = c(one = sum(sizes), two = sum(sizes2)), pass = all(same))
}

# P4: unbiased draws from the site of 400 individuals ----
p4 <- function(s) {
  reps <- size(n_p4, 50)
  site <- s$sites[n_sites]
  draw <- function(sim) {
    ind <- suppressWarnings(sample_individuals(sim, n = n_p4_ind, source = "snapshot"))
    ind[ind$site == site, ]
  }
  # (a) and (b): one trait
  snap <- s$one$individuals[[paste0("step", max(record))]]
  snap <- snap[snap$site == site, ]
  set.seed(seed_p4)
  counts <- integer(nrow(snap))
  variances <- numeric(reps)
  for (i in seq_len(reps)) {
    ind <- draw(s$one)
    stopifnot(nrow(ind) == n_p4_ind)
    variances[i] <- stats::var(ind$trait)
    at <- match(ind$individual, snap$id)
    counts[at] <- counts[at] + 1L
  }
  target <- stats::var(snap$phenotype)
  ratio <- mean(variances) / target
  # the test of the header: equal expected counts, reps x 100 / 400 per individual
  test <- stats::chisq.test(counts)
  # (c): two traits; the departure of the mean covariance matrix from that of the snapshot,
  # divided by the product of the standard deviations of the snapshot (correlation scale)
  snap2 <- s$two$individuals[[paste0("step", max(record))]]
  snap2 <- as.matrix(snap2[snap2$site == site, c("phenotype_axis1", "phenotype_axis2")])
  set.seed(seed_p4 + 1)
  total <- matrix(0, 2, 2)
  for (i in seq_len(reps)) {
    ind <- draw(s$two)
    total <- total + stats::cov(as.matrix(ind[c("axis1", "axis2")]))
  }
  target2 <- stats::cov(snap2)
  scale <- sqrt(diag(target2))
  departure <- unname((total / reps - target2) / outer(scale, scale))
  list(samples = reps, site = site, population = nrow(snap), n = n_p4_ind,
       var_snapshot = target, var_mean = mean(variances), var_ratio = ratio,
       expected_count = reps * n_p4_ind / nrow(snap), count_range = range(counts),
       chisq = unname(test$statistic), df = unname(test$parameter), p = test$p.value,
       population_two = nrow(snap2), cov_snapshot = unname(target2),
       cov_mean = unname(total / reps), cor_snapshot = stats::cov2cor(target2)[1, 2],
       cov_departure = departure,
       pass_a = abs(ratio - 1) <= 0.01, pass_b = test$p.value > 0.001,
       pass_c = max(abs(departure)) <= 0.01,
       pass = nrow(snap) == 400 && nrow(snap2) == 400 && abs(ratio - 1) <= 0.01 &&
         test$p.value > 0.001 && max(abs(departure)) <= 0.01)
}

# P5: several steps ----
p5 <- function(s, n) {
  set.seed(seed_p5)
  ind <- suppressWarnings(sample_individuals(s$one, n = n, step = record,
                                             source = "snapshot"))
  by_step <- lapply(record, function(step) {
    snap <- s$one$individuals[[paste0("step", step)]]
    d <- ind[ind$step == step, ]
    at <- match(d$individual, snap$id)
    sizes <- snapshot_sizes(s$one, step, s$sites)
    list(sizes = sizes, rows = as.vector(table(factor(d$site, s$sites))),
         found = !anyNA(at) && identical(d$trait, snap$phenotype[at]) &&
           identical(d$site, snap$site[at]),
         sizes_hold = identical(as.vector(table(factor(d$site, s$sites))),
                                as.integer(pmin(n, sizes))))
  })
  names(by_step) <- paste0("step", record)
  short <- attr(ind, "shortfall")
  list(rows = vapply(by_step, function(b) sum(b$rows), numeric(1)),
       sizes = vapply(by_step, function(b) b$sizes, numeric(n_sites)),
       found = vapply(by_step, function(b) b$found, logical(1)),
       sizes_hold = vapply(by_step, function(b) b$sizes_hold, logical(1)),
       shortfall_by_step = table(factor(short$step, record)),
       steps = sort(unique(ind$step)),
       pass = identical(sort(unique(ind$step)), record) &&
         all(vapply(by_step, function(b) b$found && b$sizes_hold, logical(1))))
}

# P6: errors ----
p6 <- function(s) {
  tr <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  ls <- landscape_implicit(4)
  set.seed(seed_sim + 2)
  plain <- simulate_individuals(ls, tr, cbind(sp1 = rep(20, 4)), n_steps = 5,
                                record_steps = 5,
                                evolution = evolution_control(genetic_var = 4, env_var = 2),
                                control = individual_control(selection = "fecundity",
                                                             microsites = 20))
  set.seed(seed_sim + 3)
  other <- simulate_metacommunity(ls, tr, matrix(0.01, dimnames = list("sp1", "sp1")),
                                  n_steps = 5)
  snap <- function(...) sample_individuals(s$one, ..., source = "snapshot")
  messages <- c(
    no_snapshots = error_of(sample_individuals(plain, source = "snapshot")),
    not_individuals = error_of(sample_individuals(other, source = "snapshot")),
    step_without_snapshot = error_of(snap(step = 15)),
    n_wrong_length = error_of(snap(n = c(30, 40))),
    n_unknown_sites = error_of(snap(n = stats::setNames(rep(30, n_sites),
                                                        c(s$sites[-1], "pond")))),
    n_named_incomplete = error_of(snap(n = stats::setNames(rep(30, 3), s$sites[1:3]))),
    local_adaptation = error_of(snap(local_adaptation = 0.5)),
    population_sd = error_of(snap(population_sd = 1)),
    displacement = error_of(snap(displacement = 1)),
    displacement_width = error_of(snap(displacement_width = 2)),
    env = error_of(snap(env = rep(50, n_sites))),
    cover = error_of(snap(cover = 0.8)),
    founder_sd = error_of(snap(founder_sd = 1)),
    monopolization = error_of(snap(monopolization = 0.1)),
    gene_flow = error_of(snap(gene_flow = 0.5)))
  expected <- c(no_snapshots = "no snapshots", not_individuals = "simulate_individuals",
                step_without_snapshot = "no snapshot at step 15",
                n_wrong_length = "one per site", n_unknown_sites = "not sites",
                n_named_incomplete = "for each site")
  expected[setdiff(names(messages), names(expected))] <- "must keep their defaults"
  stopped <- !is.na(messages) & mapply(grepl, expected[names(messages)], messages,
                                       MoreArgs = list(fixed = TRUE))
  list(messages = messages, stopped = stopped, pass = all(stopped))
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()
  stamp(if (smoke) "smoke run" else "full run")
  s <- snapshot_sims()
  set.seed(seed_p1)
  n <- sample(30:50, n_sites, replace = TRUE)
  tasks <- list(p0 = function() p0(), p1 = function() p1(s), p2 = function() p2(s, n),
                p3 = function() p3(s), p4 = function() p4(s), p5 = function() p5(s, n),
                p6 = function() p6(s))
  res <- lapply(names(tasks), function(name) {
    out <- tryCatch(tasks[[name]](), error = function(e) list(error = conditionMessage(e),
                                                              pass = FALSE))
    stamp(toupper(name), if (isTRUE(out$pass)) " passed" else " FAILED")
    out
  })
  names(res) <- names(tasks)
  res$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  stamp("done in ", round(res$minutes, 2), " min")
  if (!smoke) saveRDS(res, out_file)
  print(res)
  stamp("all passed: ", all(vapply(res[names(res) != "minutes"], function(r) isTRUE(r$pass),
                                   logical(1))))
}
