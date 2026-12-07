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
# Run from the root of the package: Rscript data-raw/validation_measurement.R
# The results are saved in data-raw/validation_measurement.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).
