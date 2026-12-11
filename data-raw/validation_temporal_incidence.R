# Validation of the incidence-based temporal statistics of summary_stats() (issue #272):
# pairwise dissimilarity of each site between steps, within-step baseline between two
# observations, and trajectory statistics (path length, net change, directionality).
# All data are simulated (random incidence and abundance arrays, labelled as such).
#
# Design (fixed with these criteria, 2026-12-11). New arguments of summary_stats(), all off
# by default: `temporal_pairs` (NULL, "consecutive", "all" or a two-column matrix of steps),
# `temporal_index` ("sorensen" or "jaccard"), `replicate` (a second observation of the same
# sites, species and steps) and `trajectory` (FALSE or TRUE). Abundances are turned into
# presences (> 0). The dissimilarity of a site between two steps in which it has no species
# is undefined (0 / 0): it is NA, left out of the means, and the share of comparisons left
# out is itself a statistic. The directionality follows the definition of the R package
# ecotraj 1.2.2 (trajectoryDirectionality(), add = TRUE), written anew from the definition
# (ecotraj is GPL and this package is MIT, so no code is copied): for every triplet of steps
# i < j < k of a site, with a = d_ij, b = d_jk and c = d_ik, when the triangle inequality
# fails the smallest constant that restores it is added to the three, the angle is
# theta = 180 - acos((a^2 + b^2 - c^2) / (2 a b)) in degrees, triplets in which a, b or c is
# zero after the correction are left out, and the directionality is
# sum((a + b) (180 - theta) / 180) / sum(a + b) with the uncorrected a and b as weights.
#
# Criteria, fixed and committed before implementing and running (2026-12-11):
#   T0. Defaults unchanged. For the inputs below, summary_stats() without the new arguments
#       is identical() (names and values) to the vector of the commit before this branch
#       (40209988), saved by this script before the implementation as
#       data-raw/validation_temporal_incidence_baseline.rds: (a) a matrix of 8 sites x 10
#       species (rpois, lambda 1, seed 27201); (b) an array of 8 x 10 x 5 (rpois, lambda 1,
#       seed 27202); (c) an mc_sim (landscape_grid(side = 3), 4-species tree
#       "((t1:1,t2:1):2,(t3:2,t4:2):1);", n_steps = 12, seed_steps = 1:3, record_steps =
#       c(8, 10, 12), set.seed(27203)) with its tree and n_null = 5 after set.seed(27204);
#       (d) mc_data(comm, series) of (b).
#   T1. Pairwise dissimilarity against vegan. Array of 12 sites x 15 species x 6 steps,
#       rbinom(prob 0.3), seed 27211, no site empty in two steps (checked; otherwise the
#       next seed is used and reported). For every pair of steps and both indices, the
#       statistic equals the mean over sites of vegan::vegdist(binary = TRUE) between the
#       two rows of the site ("bray" for Sorensen, "jaccard" for Jaccard), to 1e-12.
#       "consecutive", "all" and a matrix of pairs give the same values for the same pairs.
#   T2. Empty sites. In the array of T1, site 1 is emptied in steps 2 and 3 and site 2 in
#       step 2. The pair (2, 3) then averages the other 11 sites, site 2 counts as 1 in the
#       pairs with step 2, and the share left out is 1 / (12 x number of pairs).
#   T3. Baseline. Two arrays of 12 x 15 x 6 (seeds 27221 and 27222): `sor_within` equals
#       the mean over sites and steps of the vegan dissimilarity between the two
#       observations of each site and step, to 1e-12, both indices.
#   T4. Trajectories against ecotraj 1.2.2. 20 arrays of 6 sites x 12 species x n steps,
#       n in (3, 4, 5, 7), 5 arrays each, rbinom(prob 0.35), seeds 27231 to 27250, both
#       indices (the Sorensen dissimilarity is not a metric, so the triangle correction is
#       exercised; the number of triplets corrected is reported). Arrays in which a site is
#       empty in two or more steps are replaced by the next seed (reported). Per site,
#       against ecotraj::defineTrajectories() of the vegan dissimilarity among the steps of
#       all sites: path length equals trajectoryLengths()$Path, net change equals the last
#       column of trajectoryLengths(relativeToInitial = TRUE), both to 1e-12, and
#       directionality equals trajectoryDirectionality(add = TRUE) to 1e-6 (the angles of
#       ecotraj are summed from two arc cosines, which differ from one in the last digits).
#       The statistics of summary_stats() are the means over sites.
#   T5. Degenerate trajectories. A site that does not change has path length 0, net change
#       0 and directionality NA (no triplet with positive segments), and is left out of the
#       mean directionality only; with two steps the directionality is NA; a site empty in
#       two or more steps has undefined dissimilarities and is left out of the three
#       trajectory statistics, and the share of sites left out is a statistic.
#   T6. Names. With the same arguments, the names are the same for arrays with the same
#       steps whatever their values (all zero included), and the steps are named by the
#       third dimnames when present.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.

# ⚙️ Settings ----
# =========================================================================================
baseline_path <- file.path("data-raw", "validation_temporal_incidence_baseline.rds")
results_path <- file.path("data-raw", "validation_temporal_incidence.rds")

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}

# 1. Inputs of T0 and the baseline of the commit before the implementation ----
# =========================================================================================
baseline_inputs <- function() {
  set.seed(27201)
  flat <- matrix(rpois(80, 1), 8, dimnames = list(paste0("s", 1:8), paste0("t", 1:10)))
  set.seed(27202)
  series <- array(rpois(400, 1), c(8, 10, 5),
                  dimnames = list(paste0("s", 1:8), paste0("t", 1:10), NULL))
  tree <- ape::read.tree(text = "((t1:1,t2:1):2,(t3:2,t4:2):1);")
  set.seed(27203)
  sim <- simulate_metacommunity(landscape_grid(side = 3), species_traits(tree),
                                competition_matrix(tree, "phylo"), n_steps = 12,
                                seed_steps = 1:3, record_steps = c(8, 10, 12))
  list(flat = flat, series = series, sim = sim, tree = tree,
       data = mc_data(series[, , 5], series = series))
}

baseline_stats <- function(inputs) {
  set.seed(27204)
  list(flat = summary_stats(inputs$flat), series = summary_stats(inputs$series),
       sim = summary_stats(inputs$sim, inputs$tree, n_null = 5),
       data = summary_stats(inputs$data))
}

# The baseline is written once, from the code before the implementation, and never again.
if (!file.exists(baseline_path)) {
  devtools::load_all(quiet = TRUE)
  saveRDS(baseline_stats(baseline_inputs()), baseline_path)
  stamp("📦 baseline of summary_stats() saved to ", baseline_path)
}
