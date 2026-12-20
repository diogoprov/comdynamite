# Validation of dormancy_control() with evolution_control(), phase 2 (criterion E3 of the
# article "Experimental functions and how they become stable"). All data are simulated.
#
# Background. Phase 1 (data-raw/validation_dormancy_evolution.R, V1-V6 pass) gave the bank of
# each population its own genetic mean, for one trait with a fixed genetic variance. Phase 2
# extends it to the other options of evolution_control() that phase 1 refused: a genetic
# variance that changes (`mutation_var`, with or without `variance_selection`), explicit loci
# (`loci`), several traits, and `immigrant_selection` (TRUE and "two_class"). With these,
# dormancy works with every option of evolution_control(), and criterion E3 of
# dormancy_control() is met except for refusals that are design decisions.
#
# Model (fixed with these criteria, 2026-12-20). The rule of phase 1 is kept: at the start of
# each step, active (N) and dormant (D) individuals pool, the split passes the pooled state to
# both parts without drift from the split, and only the active individuals are selected, drift,
# mutate and receive gene flow; the bank keeps its state until the next step. The pooled state,
# for each option, follows the rule the engine already uses to mix residents and immigrants in
# gene flow (mc_flow_merge() and the loci and several-trait equivalents), with the bank in the
# place of the immigrants:
#   - genetic variance that changes: the pooled variance is the mean of the variances of the two
#     parts weighted by their numbers, (N G + D Gb) / (N + D), without a term for the difference
#     between their means (as in gene flow; documented); the same for the linkage
#     disequilibrium with sexual variance dynamics;
#   - loci: the pooled allele frequency at each locus is the weighted mean (N p + D pb) / (N + D),
#     and the mean and variance follow from the frequencies, as elsewhere in the engine;
#   - several traits: the pooled mean vector is the weighted mean of the two vectors;
#   - immigrant_selection = TRUE: immigrants are selected before they join the active
#     individuals, as without a bank; the bank is not affected;
#   - immigrant_selection = "two_class": the bank counts as residents, so the share of
#     immigrants after pooling is q N / (N + D), with q the share among the active individuals,
#     and the mean of the immigrant class is unchanged.
# A population whose active individuals are lost but whose bank persists is founded again from
# its bank, with the bank's mean, variance, frequencies or mean vector, not those of the pool.
#
# Criteria, fixed and committed before implementing and running (2026-12-20):
#   P1. An empty bank changes nothing: with germination = 1, for each of `mutation_var` (with and
#       without `variance_selection`), `loci`, several traits (two axes, fixed G matrix),
#       `immigrant_selection = TRUE` and `immigrant_selection = "two_class"`, runs with dormancy
#       give identical() abundance, history and the elements of `evolution` that runs without
#       dormancy also return, with the same seed.
#   P2. Variance that changes, engine = recursion: in the deterministic design of V2 of phase 1
#       (two uncoupled sites, E = 60 and 42, g = 0.3, s = 0.9, no drift of the mean), with
#       `mutation_var` > 0 and a finite effective size, so that the variance changes, over 200
#       steps the genetic means and variances of the active individuals and of the bank follow a
#       recursion written apart in this script (pooling by the rule above, split, the Lande step
#       and variance_update() of the active, the bank unchanged) within 1e-10 (absolute).
#   P3. Several traits, engine = recursion: the same design with two traits (two niche axes) and
#       a fixed G matrix with a non-zero covariance: the mean vectors of the active individuals
#       and of the bank follow a recursion written apart within 1e-10 (absolute), over 200 steps.
#   P4. Loci: (a) in one step of a run with random draws (mc_state() and mc_step()), the allele
#       frequencies of active and bank after pooling equal the weighted mean of those before,
#       within 1e-12, in every population with both parts; (b) genetic memory: after an abrupt
#       change of the optimum, as in V3 of phase 1 with loci (20 loci, 20 replicate runs with
#       drift), the median number of steps until the lag of the pooled mean falls to half is
#       larger with a bank (g = 0.3, s = 0.9) than without one.
#   P5. Refounding and classes (unit tests): (a) a population left only with its bank comes back
#       with the bank's variance (mutation_var), frequencies (loci) and mean vector (several
#       traits), not those of the pool; (b) with "two_class", the share of immigrants after
#       pooling is q N / (N + D) within 1e-12 and the mean of the immigrant class is unchanged;
#       (c) with immigrant_selection = TRUE, the genetic mean of the bank is the same as in a run
#       with immigrant_selection = FALSE over one step from the same state.
#   P6. Package: the refusals of phase 1 are removed (tests that each combination now runs);
#       help pages of dormancy_control() and evolution_control(), NEWS, tests of P1, P2 (short),
#       P4 (a), P5, every new line covered by tests; the experimental article (E3) updated.
# Not covered: drift in the split between active and dormant; a between-means term in the
# pooled variance; the lottery (refused by design) and habitat selection with evolution
# (refused for evolution, with or without a bank).
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated entry
# below the results.
#
# References: Hairston, N. G., Jr., & De Stasio, B. T., Jr. (1988). Rate of evolution slowed by
# a dormant propagule pool. Nature, 336, 239-242. doi:10.1038/336239a0
# Templeton, A. R., & Levin, D. A. (1979). Evolutionary consequences of seed pools. The American
# Naturalist, 114, 232-249. doi:10.1086/283471
#
# Run from the root of the package: Rscript data-raw/validation_dormancy_evolution_2.R
# The results are saved in data-raw/validation_dormancy_evolution_2.rds.
