# Validation of measurement error and user-defined measurement sessions in
# sample_individuals() (issue #233). All data are simulated.
#
# Background. Simulated samples have no measurement error, whereas field morphometrics have
# repeatability below 1. sample_individuals() already has a session effect (`session_sd`,
# shared by a date or by a visit to a site), but not one shared by groups of sites measured
# together (e.g. by one observer or on one date per group of ponds). ABC statistics computed
# on error-free simulated samples and compared with error-containing observed ones bias
# variance-based statistics (within-site SD, among-site ICC, B ~ W slopes). Item C9 of the
# second IBM pilot of a study of within-pond phenotypic variance.
#
# Design (fixed with these criteria, 2026-12-07). New arguments of sample_individuals(), for
# every source:
#   - `measurement_var`: variance of an independent normal error added to each measurement,
#     one value or one per trait; 0 (the default) for none.
#   - `measurement_icc`: repeatability in (0, 1], one value or one per trait, as an
#     alternative to `measurement_var` (giving both stops): the error variance of trait k is
#     P_k (1 - icc_k) / icc_k, with P_k the variance of the true trait within populations,
#     pooled over the populations of the call (all dates and visits), before any error.
#   - `replicates`: number of measurements of each individual (1, the default); with more,
#     each individual gets that many rows, with a column `replicate`, sharing the true trait
#     and the session shift and with independent measurement errors.
#   - `session` also accepts a vector of session labels, one per site (named with the sites,
#     or unnamed in their order): the sites with the same label share one shift per date
#     (step) and trait; "step" and "visit" keep their meaning.
#   - With `oracle = TRUE` (the argument of source "snapshot") or a new `true_trait = TRUE`
#     for every source, the true value of each trait before measurement error and session
#     shift is returned in a column `true_<trait>` (`true_trait` with one trait).
# The order of the existing random draws is not changed when the new arguments keep their
# defaults.
#
# Criteria, fixed and committed before implementing and running (2026-12-07):
#   M0. Defaults unchanged: outputs identical() to the code before the option
#       (c8-sample-snapshots at 7d6d8c1b) for 6 cases over the three sources (one and
#       several steps, visits, session_sd, one and several traits).
#   M1. Error variance: source "snapshot", 21 sites x 300 individuals, one trait, all
#       individuals measured, measurement_var = 0.5, seed 13101: var(trait - true_trait)
#       within 2% of 0.5; the same per trait with two traits and measurement_var = c(0.5, 2).
#   M2. Repeatability: measurement_icc in (0.5, 0.8, 0.95), replicates = 2, the design of M1
#       (seed 13201 + cell). The intraclass correlation of the two replicates within
#       individuals, computed from the within-population deviations (one-way ANOVA estimator
#       over individuals), is within 0.02 of the icc asked.
#   M3. Sessions: 50 sites x 40 recorded steps, 30 individuals per population, session =
#       a vector assigning sites to 10 groups, session_sd = 1, seed 13301 (2000 sessions of
#       step x group). The variance over sessions of the mean of (trait - true_trait) of each
#       session is within 10% of session_sd^2 = 1 (no measurement error); two sites of the same
#       group at the same step get the same shift (exact, to 1e-12), sites of different
#       groups different shifts.
#   M4. Errors: both measurement_var and measurement_icc; icc outside (0, 1]; negative or NA
#       variances; wrong length of per-trait values; a session vector of wrong length or
#       with unknown site names; replicates below 1.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Results (2026-12-07, full run, 1 s on one core, with the code of commit 8014e9a9 and the
# criteria of commit 31addecd). No criterion was changed. M0, M2, M3 and M4 passed; M1
# FAILED in one of its three checks (one trait: ratio 0.964, limit 1 +- 0.02). The script
# was run in full twice, before and after the commit of the code, with identical results;
# before them it was run with MEASUREMENT_SMOKE=1 (30 individuals per site in M1 and M2, 5
# steps in M3), to check that it runs: M1 and the variance of M3 then failed, as expected of
# those sizes (ratios 1.050, 0.895 and 1.001 in M1; 1.573 over 50 sessions in M3), and the
# rest passed.
# Choices left to the implementation: the fixture of M0 for the code before the option
# (tests/testthat/fixtures/sample_pre_measurement.rds) was written by
# data-raw/sample_pre_measurement_fixtures.R in an export of commit 7d6d8c1b, with the cases
# of tests/testthat/helper-measurement.R. The simulations: an implicit landscape, one
# species (optimum 50, sigma 20, r_max 5), selection on fecundity, sites of equal size with
# environment 50 (all full), dispersal 0.05, G = 4 and E = 2 (two traits: G = [4, 1.5; 1.5,
# 2], E = diag(2, 1), second axis with optimum 0 and sigma 5). M1 and M2: 21 sites of 300
# microsites, 30 steps, the snapshot of step 30, n = Inf; seeds 13001 (one trait) and 13002
# (two traits). M3: 50 sites of 60 microsites, 40 steps, all recorded, n = 30, sites
# assigned to the groups in turn (5 sites per group); seed 13003. Seeds where the header
# gives none: 13102 for the call of M1 with two traits. Design: the true trait is the trait
# before the session shift and the measurement error (with `intraspecific_sd` it includes
# that variation, which is drawn once per individual); the replicates of an individual are
# consecutive rows, with `replicate` after `individual`; the `true_` columns come last;
# with `measurement_icc` the error variances used are in the attribute "measurement_var",
# and the populations pooled are species x site x date (visits of a date together); a
# session of a vector `session` is a group of sites at a date, shared by the visits of that
# date.
# M0: the six cases (source "traits": one step with session_sd and session = "visit"; steps
#    6 and 12 with 3 visits and session_sd; source "evolution": two steps, 2 visits,
#    session_sd, session = "visit" and intraspecific_sd; the same with two traits and
#    session = "step"; source "snapshot": one step and one trait with n per site; two
#    traits, two steps, 2 visits, session_sd, session = "visit" and intraspecific_sd; 83 to
#    420 rows) were identical to the outputs of the code of 7d6d8c1b.
# M1: 6300 individuals in each call (300 in each of the 21 sites); the true traits were the
#    phenotypes of the snapshot.
#    One trait, measurement_var = 0.5: var(trait - true_trait) = 0.48198, ratio 0.9640:
#    FAILED (limit 1 +- 0.02); mean error -0.0010.
#    Two traits, measurement_var = c(0.5, 2): 0.50731 (ratio 1.0146) and 2.02854 (ratio
#    1.0143): passed; correlation between the errors of the two traits -0.013.
#    Investigation of the failure (not criteria): the variance of 6300 independent normal
#    errors has a relative standard error of sqrt(2 / 6299) = 1.78%, so the limit of 2% is
#    1.1 standard errors and the departure of -3.6% is 2.0 (chi-square with 6299 degrees of
#    freedom, two-sided p = 0.041). Over 2000 other seeds (20001 to 22000) the ratio of the
#    same call had mean 0.99994 and standard deviation 0.01771, and was within 2% in 73.3%
#    of them; with replicates = 100 and seed 13101 (630 000 measurements) the ratio was
#    1.0014. The error variance is therefore unbiased and the failure is of the tolerance,
#    which is too narrow for 6300 measurements (about 40% chance of the three checks
#    passing together). The criterion was not changed and the result stands as a failure.
# M2: 6300 individuals with 2 replicates (12 600 rows) in each cell; variance of the true
#    trait within sites 5.9289. Repeatability asked, estimated, error variance used and
#    realised: 0.50, 0.4910, 5.9289, 5.9574; 0.80, 0.8023, 1.4822, 1.4829; 0.95, 0.9492,
#    0.3120, 0.3146. Largest departure 0.0090 (limit 0.02).
# M3: 60 000 rows, 30 in each of the 2000 populations (site x step), no shortfall. The
#    sessions of step x group were 400 (40 steps x 10 groups), not the 2000 of the header,
#    which is the number of site x step populations: the design of the header (50 sites, 40
#    steps, 10 groups) was kept and the count is reported as found. Variance of the 400
#    session means of (trait - true_trait) 0.9439, ratio 0.9439 (limit 1 +- 0.10; the
#    standard error with 400 sessions is 7.1%); mean -0.091. Within a session every
#    individual was within 3.8e-15 of the mean of its session, and the largest difference
#    between two sites of the same group at a step was 1.7e-15 (limit 1e-12); the smallest
#    difference between two sites of different groups at a step was 3.7e-4.
# M4: the 17 calls stopped with their message: measurement_var with measurement_icc; icc 0,
#    -0.2, 1.01 and NA; variance -0.5, NA and c(0.5, -2); 2 variances for one trait and 3
#    for two; 2 repeatabilities for one trait and 3 for two; a session vector of length 3,
#    named with an unknown site, and named for 3 of the 21 sites; replicates 0 and -1.
#
# Amendment (2026-12-07, after the results above; fixed and committed before running it).
# Two errors of the pre-registration, not of the code. (i) M1: a relative tolerance of 2% on
# a variance estimated from 6300 normal deviates is 1.1 standard errors, so the three checks
# had about a 40% chance of passing together even with an exact error variance. (ii) M3: the
# header said 2000 sessions, but 40 steps x 10 groups give 400 (2000 is the number of site x
# step populations); with 400 sessions the 10% tolerance is 1.4 standard errors. The results
# of M1 (failed) and M3 (passed) above stand as reported. Added criteria, with new seeds so
# that no value already seen is reused:
#   M1'. The simulations of M1 with replicates = 20 (126 000 measurements per trait; relative
#        standard error of the variance 0.40%): var(trait - true_trait) within 2% of 0.5 with
#        one trait (seed 13111), and of 0.5 and 2 with two traits (seed 13112).
#   M3'. The design of M3 with 200 recorded steps instead of 40 (2000 sessions of step x
#        group; standard error 3.2%), simulation seed 13005, sampling seed 13311: the variance
#        over sessions of the mean of (trait - true_trait) within 10% of 1, and the exact
#        same-group and different-group checks of M3.
# Results of the amendment (2026-12-07, run with the code of 8014e9a9 and the run code for
# M1' and M3'; M0 to M4 rerun alongside with the same numbers): M1' passed: ratios of the
# error variance 0.9990 (one trait), 0.9952 and 1.0079 (two traits), 126 000 measurements
# each (limit 1 +- 0.02). M3' passed: 2000 sessions, variance of the session means 1.0435
# (limit 1 +- 0.10); largest difference between sites of the same group at a step 3.1e-15
# (limit 1e-12), smallest between groups 1.5e-4.
#
# Run from the root of the package: Rscript data-raw/validation_measurement.R
# The results are saved in data-raw/validation_measurement.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).

# Settings ----
smoke <- nzchar(Sys.getenv("MEASUREMENT_SMOKE"))
out_file <- "data-raw/validation_measurement.rds"
fixture_file <- "tests/testthat/fixtures/sample_pre_measurement.rds"
n_sites <- 21          # sites of M1 and M2 (header)
n_ind <- 300           # individuals per site of M1 and M2 (header)
var_m1 <- 0.5          # measurement_var of M1 with one trait (header)
var_m1_two <- c(0.5, 2)  # and with two traits (header)
tol_m1 <- 0.02         # relative tolerance of the error variance (header)
icc_m2 <- c(0.5, 0.8, 0.95)  # repeatabilities of M2 (header)
tol_m2 <- 0.02         # absolute tolerance of the repeatability (header)
n_sites_m3 <- 50       # sites of M3 (header)
n_steps_m3 <- 40       # recorded steps of M3 (header)
n_ind_m3 <- 30         # individuals measured per population in M3 (header)
n_groups_m3 <- 10      # groups of sites of M3 (header)
session_sd_m3 <- 1     # header
tol_m3 <- 0.10         # relative tolerance of the variance among sessions (header)
exact_m3 <- 1e-12      # tolerance of "the same shift" (header)
microsites_m3 <- 60    # size of the populations of M3, twice the sample
seed_sim <- 13001      # the simulations: one trait, two traits (+ 1), M3 (+ 2), M4 (+ 3)
seed_m1 <- 13101       # header; the call with two traits uses seed_m1 + 1
seed_m2 <- 13201       # header: seed_m2 + cell
seed_m3 <- 13301       # header

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
size <- function(full, tiny) if (smoke) tiny else full

# The simulations: one species in sites of equal size that fit it ----
measurement_sim <- function(sites, microsites, steps, record, seed, two = FALSE) {
  ls <- landscape_implicit(sites)
  ls$env <- rep(50, sites)
  tr <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  initial <- cbind(sp1 = rep(microsites, sites))
  control <- individual_control(selection = "fecundity", microsites = microsites,
                                snapshots = TRUE)
  set.seed(seed)
  if (!two) {
    return(simulate_individuals(ls, tr, initial, dispersal = 0.05, n_steps = steps,
                                record_steps = record,
                                evolution = evolution_control(genetic_var = 4, env_var = 2),
                                control = control))
  }
  axis2 <- data.frame(optimum = 0, sigma = 5, r_max = 1, row.names = "sp1")
  simulate_individuals(
    ls, list(axis1 = tr, axis2 = axis2), initial, dispersal = 0.05, n_steps = steps,
    record_steps = record, env = data.frame(axis1 = ls$env, axis2 = 0),
    evolution = evolution_control(genetic_var = matrix(c(4, 1.5, 1.5, 2), 2),
                                  env_var = diag(c(2, 1))),
    control = control)
}
measurement_sims <- function() {
  per_site <- size(n_ind, 30)
  list(one = measurement_sim(n_sites, per_site, 30, 30, seed_sim),
       two = measurement_sim(n_sites, per_site, 30, 30, seed_sim + 1, two = TRUE),
       per_site = per_site)
}
# the message of the error of a call, NA when it does not stop
error_of <- function(expr) tryCatch({
  expr
  NA_character_
}, error = function(e) conditionMessage(e))

# M0: the defaults against the code before the option ----
m0 <- function() {
  source("tests/testthat/helper-individuals-natal.R", local = TRUE)
  source("tests/testthat/helper-measurement.R", local = TRUE)
  old <- readRDS(fixture_file)
  cases <- sample_pre_measurement_cases()
  same <- vapply(names(cases), function(case) identical(cases[[case]](), old[[case]]),
                 logical(1))
  sources <- vapply(names(cases), function(case) sub("_.*", "", case), "")
  list(same = same, rows = vapply(old, nrow, integer(1)), sources = sources,
       pass = setequal(names(cases), names(old)) && length(cases) == 6 &&
         setequal(sources, c("traits", "evolution", "snapshot")) && all(same))
}

# M1: the variance of the measurement error ----
# M1' of the amendment: replicates = 20 and seeds 13111 and 13112
m1 <- function(s, replicates = 1, seed = seed_m1) {
  expected <- n_sites * s$per_site * replicates
  set.seed(seed)
  one <- sample_individuals(s$one, n = Inf, source = "snapshot", measurement_var = var_m1,
                            true_trait = TRUE, replicates = replicates)
  error <- one$trait - one$true_trait
  set.seed(seed + 1)
  two <- sample_individuals(s$two, n = Inf, source = "snapshot",
                            measurement_var = var_m1_two, true_trait = TRUE,
                            replicates = replicates)
  error_two <- cbind(axis1 = two$axis1 - two$true_axis1, axis2 = two$axis2 - two$true_axis2)
  # the true traits are the phenotypes of the snapshot
  snap <- s$one$individuals$step30
  true_is_snapshot <- identical(one$true_trait,
                                snap$phenotype[match(one$individual, snap$id)])
  var_one <- stats::var(error)
  var_two <- apply(error_two, 2, stats::var)
  ratio <- c(one = var_one / var_m1, var_two / var_m1_two)
  list(rows = c(one = nrow(one), two = nrow(two)), expected_rows = expected,
       per_site = range(table(one$site)), var_one = var_one, var_two = var_two,
       mean_error = c(one = mean(error), colMeans(error_two)),
       cor_errors_two = stats::cor(error_two)[1, 2], ratio = ratio,
       true_is_snapshot = true_is_snapshot, pass_each = abs(ratio - 1) <= tol_m1,
       pass = nrow(one) == expected && nrow(two) == expected && true_is_snapshot &&
         all(abs(ratio - 1) <= tol_m1))
}

# M2: the repeatability of two replicates ----
# the intraclass correlation of the measurements within individuals, from the deviations
# from the mean of the population of each individual (`pop`): one-way ANOVA over
# individuals, with the degrees of freedom among individuals within populations
anova_icc <- function(z, individual, pop) {
  k <- unique(table(individual))
  stopifnot(length(k) == 1)
  z <- z - stats::ave(z, pop)
  mean_ind <- stats::ave(z, individual)
  n <- length(unique(individual))
  ms_among <- sum(mean_ind^2) / (n - length(unique(pop)))
  ms_within <- sum((z - mean_ind)^2) / (n * (k - 1))
  (ms_among - ms_within) / (ms_among + (k - 1) * ms_within)
}
m2 <- function(s) {
  cells <- lapply(seq_along(icc_m2), function(cell) {
    set.seed(seed_m2 + cell)
    ind <- sample_individuals(s$one, n = Inf, source = "snapshot", replicates = 2,
                              measurement_icc = icc_m2[cell], true_trait = TRUE)
    got <- anova_icc(ind$trait, paste(ind$site, ind$individual), ind$site)
    first <- ind[ind$replicate == 1, ]
    within <- sum((first$true_trait - stats::ave(first$true_trait, first$site))^2) /
      (nrow(first) - n_sites)
    list(icc = icc_m2[cell], estimate = got, rows = nrow(ind),
         individuals = nrow(unique(ind[c("site", "individual")])),
         var_within = within, var_error = unname(attr(ind, "measurement_var")),
         var_error_realised = stats::var(ind$trait - ind$true_trait),
         pass = abs(got - icc_m2[cell]) <= tol_m2 &&
           nrow(ind) == 2 * n_sites * s$per_site)
  })
  table <- do.call(rbind, lapply(cells, as.data.frame))
  list(cells = table, pass = all(table$pass))
}

# M3: sessions shared by groups of sites ----
# M3' of the amendment: 200 steps, simulation seed 13005, sampling seed 13311
m3 <- function(n_steps = n_steps_m3, sim_seed = seed_sim + 2, seed = seed_m3) {
  steps <- size(n_steps, 5)
  sim <- measurement_sim(n_sites_m3, microsites_m3, steps, seq_len(steps), sim_seed)
  sites <- rownames(sim$abundance)
  groups <- stats::setNames(paste0("group", rep(seq_len(n_groups_m3), length.out = n_sites_m3)),
                            sites)
  set.seed(seed)
  ind <- sample_individuals(sim, n = n_ind_m3, step = seq_len(steps), source = "snapshot",
                            session = groups, session_sd = session_sd_m3, true_trait = TRUE)
  shift <- ind$trait - ind$true_trait
  group <- groups[ind$site]
  # the mean shift of each session (step x group) and of each site at each step
  by_session <- tapply(shift, list(ind$step, group), mean)
  by_site <- tapply(shift, list(ind$step, ind$site), mean)[, sites, drop = FALSE]
  # the same shift within a session: every individual against the mean of its session
  spread_within <- max(abs(shift - by_session[cbind(as.character(ind$step), group)]))
  # pairs of sites at each step: the largest difference within groups, the smallest among
  same_group <- outer(groups, groups, "==")
  pair_diff <- vapply(seq_len(steps), function(t) {
    d <- abs(outer(by_site[t, ], by_site[t, ], "-"))
    c(max(d[same_group & upper.tri(d)]), min(d[!same_group]))
  }, numeric(2))
  variance <- stats::var(as.vector(by_session))
  ratio <- variance / session_sd_m3^2
  per_population <- range(table(ind$step, ind$site))
  list(sessions = length(by_session), rows = nrow(ind), per_population = per_population,
       shortfall = nrow(attr(ind, "shortfall")), sites_per_group = range(table(groups)),
       var_sessions = variance, ratio = ratio, mean_sessions = mean(by_session),
       spread_within = spread_within, max_diff_same_group = max(pair_diff[1, ]),
       min_diff_other_group = min(pair_diff[2, ]),
       pass_variance = abs(ratio - 1) <= tol_m3,
       pass_same = spread_within <= exact_m3 && max(pair_diff[1, ]) <= exact_m3,
       pass_different = min(pair_diff[2, ]) > exact_m3,
       pass = length(by_session) == steps * n_groups_m3 &&
         all(per_population == n_ind_m3) && abs(ratio - 1) <= tol_m3 &&
         spread_within <= exact_m3 && max(pair_diff[1, ]) <= exact_m3 &&
         min(pair_diff[2, ]) > exact_m3)
}

# M4: errors ----
m4 <- function(s) {
  sites <- rownames(s$one$abundance)
  snap <- function(...) sample_individuals(s$one, ..., source = "snapshot")
  snap_two <- function(...) sample_individuals(s$two, ..., source = "snapshot")
  messages <- c(
    var_and_icc = error_of(snap(measurement_var = 0.5, measurement_icc = 0.8)),
    icc_zero = error_of(snap(measurement_icc = 0)),
    icc_negative = error_of(snap(measurement_icc = -0.2)),
    icc_above_one = error_of(snap(measurement_icc = 1.01)),
    icc_na = error_of(snap(measurement_icc = NA_real_)),
    var_negative = error_of(snap(measurement_var = -0.5)),
    var_na = error_of(snap(measurement_var = NA_real_)),
    var_negative_one_of_two = error_of(snap_two(measurement_var = c(0.5, -2))),
    var_wrong_length = error_of(snap(measurement_var = c(0.5, 2))),
    var_wrong_length_two = error_of(snap_two(measurement_var = c(0.5, 2, 1))),
    icc_wrong_length = error_of(snap(measurement_icc = c(0.5, 0.8))),
    icc_wrong_length_two = error_of(snap_two(measurement_icc = c(0.5, 0.8, 0.9))),
    session_wrong_length = error_of(snap(session = c("a", "b", "c"), session_sd = 1)),
    session_unknown_sites = error_of(snap(
      session = stats::setNames(rep(c("a", "b", "c"), 7), c(sites[-1], "pond")),
      session_sd = 1)),
    session_named_incomplete = error_of(snap(session = stats::setNames(c("a", "b", "a"),
                                                                     sites[1:3]),
                                             session_sd = 1)),
    replicates_zero = error_of(snap(replicates = 0)),
    replicates_negative = error_of(snap(replicates = -1)))
  expected <- c(
    var_and_icc = "not both", icc_zero = "greater than 0 and up to 1",
    icc_negative = "greater than 0 and up to 1", icc_above_one = "greater than 0 and up to 1",
    icc_na = "greater than 0 and up to 1", var_negative = "finite and not negative",
    var_na = "finite and not negative", var_negative_one_of_two = "finite and not negative",
    var_wrong_length = "one value or one per trait (1)",
    var_wrong_length_two = "one value or one per trait (2)",
    icc_wrong_length = "one value or one per trait (1)",
    icc_wrong_length_two = "one value or one per trait (2)",
    session_wrong_length = "one label per site", session_unknown_sites = "not sites",
    session_named_incomplete = "for each site",
    replicates_zero = "`replicates` must be one whole number",
    replicates_negative = "`replicates` must be one whole number")
  stopped <- !is.na(messages) & mapply(grepl, expected[names(messages)], messages,
                                       MoreArgs = list(fixed = TRUE))
  list(messages = messages, stopped = stopped,
       pass = setequal(names(messages), names(expected)) && all(stopped))
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()
  stamp(if (smoke) "smoke run" else "full run")
  s <- measurement_sims()
  tasks <- list(m0 = function() m0(), m1 = function() m1(s), m2 = function() m2(s),
                m3 = function() m3(), m4 = function() m4(s),
                m1_amended = function() m1(s, replicates = 20, seed = 13111),
                m3_amended = function() m3(n_steps = 200, sim_seed = 13005, seed = 13311))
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
