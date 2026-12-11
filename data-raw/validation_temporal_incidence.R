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
#
# Results (run of 2026-12-11 17:46 America/Campo_Grande, vegan and ecotraj 1.2.2 as recorded
# in the saved results; under a second): T0, T1, T2, T3, T5 and T6 passed; T4 passed for the
# path length and the net change with both indices and for the directionality with Jaccard,
# and FAILED for the directionality with Sorensen.
#   T0. identical() to the baseline for the four inputs.
#   T1. Largest difference from vegan 1.1e-16 (both indices); "consecutive" and a matrix of
#       pairs identical() to "all" for the same pairs; seed 27211 kept.
#   T2. Pair (2, 3) equal to the mean of the other 11 sites; site 2 at 1 in every pair with
#       step 2; share left out 1 / 180 exactly.
#   T3. Largest difference from vegan 0 (both indices).
#   T4. Path length 1.8e-15 and net change 1.1e-16 from ecotraj (both indices, 20 arrays, no
#       seed replaced). Directionality: 2.8e-16 with Jaccard (no triplet corrected); with
#       Sorensen, 6 of the 20 arrays differed by more than 1e-6, up to 0.090 for one site and
#       0.015 for the mean over sites (31 triplets corrected).
#   T5. All six checks TRUE. T6. All three checks TRUE.
#
# Diagnosis of the failure of T4 (2026-12-11). Among the 31 corrected triplets, 22 had the
# first or the second segment longer than the sum of the other two sides. After the
# correction such a triangle is flat and the path turns back fully (angle 180, straightness
# 0). ecotraj computes the angle as the sum of two arc cosines; in this flat case the
# argument of the first is -1 up to rounding, and when rounding puts it below -1 the angle is
# NaN and ecotraj leaves the triplet out, weight included. It gave 180 in 10 of these
# triplets and NaN in 12, and which ones are dropped changes with the last digit of the
# dissimilarities (with the dissimilarities of this package, which differ from those of
# vegan by 1e-16, other triplets were dropped). summary_stats() computes the angle from one
# arc cosine with its argument bounded to [-1, 1], so it gives 180 to all of them. Every other
# triplet agreed, including the 9 in which the direct side was the long one (angle 0). The
# criterion as written is therefore not met, and the difference is kept on purpose: matching
# it would make the statistic depend on rounding.
#
# Amendment of 2026-12-11 (after the results, T4 itself is not changed): T4b. With the
# directionality of ecotraj recomputed triplet by triplet from its own angle function
# (`ecotraj:::.angleConsecutiveC`, add = TRUE) on the vegan dissimilarities, (i) the loop
# reproduces trajectoryDirectionality() to 1e-12, and (ii) once the triplets of the flat
# kind above for which ecotraj returns NaN are given 180 degrees, the directionality of
# every site equals that of summary_stats() to 1e-6, for the same 20 arrays and both indices.
# Result of T4b (same run): (i) 2.2e-16; (ii) 2.0e-9, with 12 triplets restored: passed.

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

# 2. Run (added after the commit of the criteria above) ----
# =========================================================================================
devtools::load_all(quiet = TRUE)
stopifnot(requireNamespace("vegan", quietly = TRUE), requireNamespace("ecotraj", quietly = TRUE))
vegan_method <- c(sorensen = "bray", jaccard = "jaccard")
prefix <- c(sorensen = "sor", jaccard = "jac")
results <- list(versions = c(vegan = as.character(utils::packageVersion("vegan")),
                             ecotraj = as.character(utils::packageVersion("ecotraj"))))

# all steps of all sites as rows, site by site, for vegan and ecotraj
long_rows <- function(x) do.call(rbind, lapply(seq_len(dim(x)[1]), function(s) t(x[s, , ])))
# vegan dissimilarity of each site between steps a and b; NA when both are empty
site_pair <- function(x, a, b, index) {
  vapply(seq_len(dim(x)[1]), function(s) {
    if (!sum(x[s, , a]) && !sum(x[s, , b])) return(NA_real_)
    suppressWarnings(as.numeric(vegan::vegdist(rbind(x[s, , a], x[s, , b]), vegan_method[[index]],
                                               binary = TRUE)))
  }, numeric(1))
}
twice_empty <- function(x) any(rowSums(apply(x, c(1, 3), sum) == 0) > 1)

## T0 ----
results$T0 <- identical(baseline_stats(baseline_inputs()), readRDS(baseline_path))
stamp("T0 defaults identical to the baseline: ", results$T0)

## T1 ----
seed <- 27211
repeat {
  set.seed(seed)
  x1 <- array(rbinom(12 * 15 * 6, 1, 0.3), c(12, 15, 6))
  if (!twice_empty(x1)) break
  seed <- seed + 1
}
all_pairs <- t(utils::combn(6, 2))
results$T1 <- list(seed = seed)
for (index in names(prefix)) {
  ours <- summary_stats(x1, temporal_pairs = "all", temporal_index = index)
  theirs <- apply(all_pairs, 1, function(p) mean(site_pair(x1, p[1], p[2], index)))
  labels <- paste(prefix[[index]], all_pairs[, 1], all_pairs[, 2], sep = "_")
  consecutive <- summary_stats(x1, temporal_pairs = "consecutive", temporal_index = index)
  chosen <- summary_stats(x1, temporal_pairs = rbind(c(1, 6), c(2, 3)), temporal_index = index)
  results$T1[[index]] <- c(
    max_difference = max(abs(ours[labels] - theirs)),
    undefined = ours[[paste0(prefix[[index]], "_undefined")]],
    consecutive_same = identical(consecutive[paste(prefix[[index]], 1:5, 2:6, sep = "_")],
                                 ours[paste(prefix[[index]], 1:5, 2:6, sep = "_")]),
    matrix_same = identical(chosen[paste0(prefix[[index]], c("_1_6", "_2_3"))],
                            ours[paste0(prefix[[index]], c("_1_6", "_2_3"))]))
}
stamp("T1 largest difference from vegan: ",
      signif(max(results$T1$sorensen[["max_difference"]], results$T1$jaccard[["max_difference"]]), 3))

## T2 ----
x2 <- x1
x2[1, , 2:3] <- 0
x2[2, , 2] <- 0
ours <- summary_stats(x2, temporal_pairs = "all")
results$T2 <- c(
  pair_2_3 = abs(ours[["sor_2_3"]] - mean(site_pair(x2, 2, 3, "sorensen")[-1])),
  site_2_is_1 = all(step_dissimilarity(x2, "sorensen")[2, 2, -2] == 1),
  undefined = abs(ours[["sor_undefined"]] - 1 / (12 * 15)),
  only_one_na = sum(is.na(step_dissimilarity(x2, "sorensen"))) == 2)
stamp("T2 empty sites: ", paste(names(results$T2), signif(results$T2, 3), collapse = ", "))

## T3 ----
set.seed(27221)
first <- array(rbinom(12 * 15 * 6, 1, 0.3), c(12, 15, 6))
set.seed(27222)
second <- array(rbinom(12 * 15 * 6, 1, 0.3), c(12, 15, 6))
results$T3 <- vapply(names(prefix), function(index) {
  theirs <- vapply(1:6, function(t) vapply(1:12, function(s) {
    if (!sum(first[s, , t]) && !sum(second[s, , t])) return(NA_real_)
    suppressWarnings(as.numeric(vegan::vegdist(rbind(first[s, , t], second[s, , t]),
                                               vegan_method[[index]], binary = TRUE)))
  }, numeric(1)), numeric(12))
  ours <- summary_stats(first, baseline = second, temporal_index = index)
  c(difference = abs(ours[[paste0(prefix[[index]], "_within")]] - mean(theirs, na.rm = TRUE)),
    undefined_difference = abs(ours[[paste0(prefix[[index]], "_within_undefined")]] -
                                 mean(is.na(theirs))))
}, numeric(2))
stamp("T3 largest difference from vegan: ", signif(max(results$T3), 3))

## T4 ----
n_steps <- rep(c(3, 4, 5, 7), each = 5)
seed <- 27230
t4 <- list()
for (case in seq_along(n_steps)) {
  repeat {
    seed <- seed + 1
    set.seed(seed)
    x4 <- array(rbinom(6 * 12 * n_steps[case], 1, 0.35), c(6, 12, n_steps[case]))
    if (!twice_empty(x4)) break
    t4$replaced <- c(t4$replaced, seed)
  }
  for (index in names(prefix)) {
    d <- suppressWarnings(vegan::vegdist(long_rows(x4), vegan_method[[index]], binary = TRUE))
    traj <- ecotraj::defineTrajectories(d, sites = rep(1:6, each = n_steps[case]),
                                        surveys = rep(seq_len(n_steps[case]), 6))
    theirs <- cbind(ecotraj::trajectoryLengths(traj)$Path,
                    ecotraj::trajectoryLengths(traj, relativeToInitial = TRUE)[, n_steps[case] - 1],
                    ecotraj::trajectoryDirectionality(traj, add = TRUE))
    among <- step_dissimilarity(x4, index)
    ours <- trajectory_sites(among)
    stats <- summary_stats(x4, trajectory = TRUE, temporal_index = index)
    triplets <- utils::combn(n_steps[case], 3)
    broken <- sum(apply(triplets, 2, function(v) {
      ab <- among[, v[1], v[2]]; bc <- among[, v[2], v[3]]; ac <- among[, v[1], v[3]]
      sum(ac > ab + bc + 1e-12 | ab > bc + ac + 1e-12 | bc > ab + ac + 1e-12)
    }))
    t4$ecotraj[[paste(seed, index)]] <- theirs[, 3]
    t4$rows[[length(t4$rows) + 1]] <- data.frame(
      seed = seed, steps = n_steps[case], index = index,
      length = max(abs(ours[, "length"] - theirs[, 1])),
      net = max(abs(ours[, "net"] - theirs[, 2])),
      directionality = max(abs(ours[, "directionality"] - theirs[, 3])),
      means = max(abs(stats[c("traj_length", "traj_net", "traj_directionality")] - colMeans(theirs))),
      triplets_corrected = broken)
  }
}
results$T4 <- list(table = do.call(rbind, t4$rows), replaced = t4$replaced, ecotraj = t4$ecotraj)
stamp("T4 largest differences from ecotraj: length ", signif(max(results$T4$table$length), 3),
      ", net ", signif(max(results$T4$table$net), 3), ", directionality ",
      signif(max(results$T4$table$directionality), 3), ", means ",
      signif(max(results$T4$table$means), 3), "; triplets corrected (Sorensen, Jaccard): ",
      paste(tapply(results$T4$table$triplets_corrected, results$T4$table$index, sum)[c("sorensen", "jaccard")],
            collapse = ", "), "; seeds replaced: ", length(results$T4$replaced))

## T5 ----
x5 <- x1[1:4, , 1:4]
x5[1, , ] <- x5[1, , 1]                    # never changes
x5[2, , 2:3] <- 0                          # empty in two steps
sites5 <- trajectory_sites(step_dissimilarity(x5, "sorensen"))
stats5 <- summary_stats(x5, trajectory = TRUE)
results$T5 <- c(
  still = identical(unname(sites5[1, ]), c(0, 0, NA_real_)),
  empty_twice = all(is.na(sites5[2, ])),
  mean_length = isTRUE(all.equal(stats5[["traj_length"]], mean(sites5[c(1, 3, 4), "length"]))),
  mean_directionality = isTRUE(all.equal(stats5[["traj_directionality"]],
                                         mean(sites5[3:4, "directionality"]))),
  undefined = stats5[["traj_undefined"]] == 1 / 4,
  two_steps = is.na(summary_stats(x1[, , 1:2], trajectory = TRUE)[["traj_directionality"]]))
stamp("T5 degenerate trajectories: ", paste(names(results$T5), results$T5, collapse = ", "))

## T6 ----
named <- x1
dimnames(named) <- list(NULL, NULL, c(2018, 2019, 2020, 2021, 2022, 2023))
arguments <- list(temporal_pairs = rbind(c("2018", "2021"), c("2021", "2023")), baseline = second,
                  trajectory = TRUE)
full <- do.call(summary_stats, c(list(named), arguments))
empty <- do.call(summary_stats, c(list(named * 0), arguments))
results$T6 <- c(same_names = identical(names(full), names(empty)),
                labels = all(c("sor_2018_2021", "sor_2021_2023") %in% names(full)),
                by_position = identical(unname(full[c("sor_2018_2021", "sor_2021_2023")]),
                                        unname(summary_stats(x1, temporal_pairs = rbind(c(1, 4), c(4, 6)))[
                                          c("sor_1_4", "sor_4_6")])))
stamp("T6 names: ", paste(names(results$T6), results$T6, collapse = ", "))

## T4b (amendment of 2026-12-11, see the end of the header) ----
# ecotraj's directionality of one site, triplet by triplet with its own angle function; when
# `repair` is TRUE, the triplets in which the first or the second segment is longer than the
# sum of the other two sides and the angle of ecotraj is NaN get the angle of 180 degrees
# that ecotraj gives to the other triplets of that kind
reference_directionality <- function(d, repair) {
  steps <- nrow(d)
  num <- den <- dropped <- 0
  for (i in 1:(steps - 2)) for (j in (i + 1):(steps - 1)) for (k in (j + 1):steps) {
    theta <- ecotraj:::.angleConsecutiveC(d[i, j], d[j, k], d[i, k], TRUE)
    reversed <- d[i, j] > d[j, k] + d[i, k] || d[j, k] > d[i, j] + d[i, k]
    if (is.na(theta) && reversed) {
      dropped <- dropped + 1
      if (repair) theta <- 180
    }
    if (!is.na(theta)) {
      den <- den + d[i, j] + d[j, k]
      num <- num + (d[i, j] + d[j, k]) * (180 - theta) / 180
    }
  }
  c(directionality = num / den, dropped = dropped)
}
seed <- 27230
t4b <- list()
for (case in seq_along(n_steps)) {
  seed <- seed + 1  # no seed was replaced in T4
  set.seed(seed)
  x4 <- array(rbinom(6 * 12 * n_steps[case], 1, 0.35), c(6, 12, n_steps[case]))
  for (index in names(prefix)) {
    ours <- trajectory_sites(step_dissimilarity(x4, index))[, "directionality"]
    # the dissimilarities that ecotraj received, from vegan: which triplets it drops depends
    # on their last digits
    d <- as.matrix(suppressWarnings(vegan::vegdist(long_rows(x4), vegan_method[[index]],
                                                   binary = TRUE)))
    of_site <- function(s) d[(s - 1) * n_steps[case] + seq_len(n_steps[case]),
                             (s - 1) * n_steps[case] + seq_len(n_steps[case])]
    as_is <- t(vapply(1:6, function(s) reference_directionality(of_site(s), FALSE), numeric(2)))
    repaired <- t(vapply(1:6, function(s) reference_directionality(of_site(s), TRUE), numeric(2)))
    t4b[[length(t4b) + 1]] <- data.frame(
      seed = seed, steps = n_steps[case], index = index,
      loop_as_ecotraj = max(abs(as_is[, 1] - results$T4$ecotraj[[paste(seed, index)]])),
      repaired = max(abs(ours - repaired[, 1])), triplets_dropped = sum(as_is[, 2]))
  }
}
results$T4b <- do.call(rbind, t4b)
stamp("T4b largest difference from ecotraj with the dropped triplets restored: ",
      signif(max(results$T4b$repaired), 3), "; triplets dropped by ecotraj: ",
      sum(results$T4b$triplets_dropped), "; the loop reproduces trajectoryDirectionality() to ",
      signif(max(results$T4b$loop_as_ecotraj), 3))

saveRDS(results, results_path)
stamp("💾 results saved to ", results_path)
