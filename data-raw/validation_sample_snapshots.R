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
# Run from the root of the package: Rscript data-raw/validation_sample_snapshots.R
# The results are saved in data-raw/validation_sample_snapshots.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).
