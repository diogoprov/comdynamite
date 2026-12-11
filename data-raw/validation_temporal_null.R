# Validation of temporal_null() (issue #273): null models for the temporal change in
# composition of each site, by permuting or shifting the series in time within sites.
# All data are simulated (random series generated under stated models, labelled as such).
#
# Design (fixed with these criteria, 2026-12-11).
# temporal_null(x, algorithm = c("permute", "shift", "communities"), statistic = NULL,
#               n = 999, pairs = "consecutive", index = c("sorensen", "jaccard"),
#               alternative = c("two.sided", "greater", "less"))
# `x` is an array of sites x species x steps (or an mc_data with series, or an mc_sim with
# history). Algorithms, all within sites: "permute" permutes the series of each species of
# each site in time, independently; "shift" rotates the series of each species of each site
# by an offset drawn uniformly from 0 to steps - 1 (0 included), independently, with
# wrap-around; "communities" permutes the whole communities of each site in time,
# independently among sites. The statistics are those of summary_stats() of #272 (mean
# dissimilarity between `pairs` of steps, traj_length, traj_net, traj_directionality) or
# those of a user function of the array. Result: observed, mean and sd of the null, SES =
# (observed - mean) / sd, and p from the n draws with the observed value counted:
# greater = (sum(null >= observed) + 1) / (n + 1), less the same with <=, and two.sided =
# min(1, 2 min(greater, less)); values within sqrt(.Machine$double.eps) of the observed
# count as equal. With two steps the three algorithms cannot change an incidence
# dissimilarity between the two steps (N3), so the built-in statistics need three steps.
#
# Criteria, fixed and committed before implementing and running (2026-12-11):
#   N1. Exact properties of the algorithms. Array of 5 sites x 6 species x 7 steps of
#       rpois(lambda 0.8), seed 27301; 200 draws of each algorithm (seed 27302).
#       (a) "permute": the sorted series of every site and species is identical() to the
#           observed in every draw.
#       (b) "shift": every series is a rotation of the observed; so its total, and the
#           circular lag-1 product sum_t x_t x_(t+1), with step 1 after the last, are
#           identical in every draw, and the number of consecutive steps (without
#           wrap-around) in which the species is present in both differs from the observed
#           by at most 1.
#       (c) "communities": the communities (columns) of every site are a permutation of the
#           observed ones in every draw, and the mean over all pairs of steps of the
#           Sorensen dissimilarity of each site equals the observed to 1e-12.
#       (d) Uniform draws. One site, two species with series (1, 2, 3, 4) and (5, 6, 7, 8),
#           24000 draws of each algorithm (seed 27303). Chi-square tests of equal
#           frequencies have p > 0.001 for: the 24 orders of the first species under
#           "permute"; its 4 rotations under "shift", and nothing but rotations occurs; the
#           16 pairs of rotations of the two species under "shift" (independence); the 24
#           orders of the communities under "communities", in which the two species always
#           move together.
#   N2. Arithmetic. Array of N1 with the default statistics, n = 199, seed 27304: mean, sd,
#       SES and the three p values recomputed from the returned draws equal those of the
#       table to 1e-12; the same seed gives an identical() result; a user function that
#       returns the built-in statistics gives the same table as the built-in ones with the
#       same seed.
#   N3. Two steps. For 200 arrays of 6 sites x 8 species x 2 steps of rbinom(prob 0.4)
#       (seeds 27305 + 1:200), one draw of each algorithm leaves the Sorensen and the
#       Jaccard dissimilarity of every site between the two steps equal to the observed to
#       1e-12 (or both undefined). temporal_null() stops with two steps and the built-in
#       statistics.
#   N4. Type I error, series exchangeable in time. 1000 data sets (seed 27400 + i) of 20
#       sites x 15 species x 6 steps: each species in each site has a probability of
#       presence p ~ Beta(1, 1.5) and is present in each step independently with that
#       probability. Two-sided tests at the 5% level with n = 199, for sor_1_2, traj_length,
#       traj_net and traj_directionality (pairs = "consecutive"). For each of the three
#       algorithms and four statistics, the rate of rejection is between 0.030 and 0.065
#       (0.05 +- 1.96 binomial standard errors is 0.0365 to 0.0635; the lower limit allows
#       for the discreteness of the statistics, which makes the tests conservative).
#   N5. Type I error, series autocorrelated in time. Each species in each site is a
#       two-state Markov chain with stationary probability of presence p ~ Beta(1, 1.5)
#       bounded to [0.05, 0.95] and lag-1 autocorrelation 0.6 (P(1 | 1) = p + 0.6 (1 - p),
#       P(1 | 0) = 0.4 p), started from its stationary distribution; 20 sites x 15 species
#       x 12 steps; 1000 data sets; n = 199; same tests and statistics as N4.
#       (a) Rotated chains (seed 27500 + i): every chain is rotated by an independent
#           uniform offset after it is generated, which is the null hypothesis of "shift"
#           (series whose distribution does not change under independent rotations). For
#           "shift", the rate of the four statistics is between 0.030 and 0.065.
#       (b) Chains as generated (seed 27600 + i), which are stationary but not circular: a
#           rotation joins the two ends of a series and separates two neighbours. No rate
#           is required to be nominal. Expected, and checked as criteria: for traj_length
#           the rate of "permute" is above 0.50 (it rejects exchangeability, since
#           autocorrelated series change less between consecutive steps) and that of
#           "shift" is lower than that of "permute"; for traj_net the rate of "shift" is
#           above 0.50 (after a rotation the first and the last step are neighbours of the
#           original series, so the null net change is too small), so "shift" must not be
#           used for the net change or for pairs of steps far apart in autocorrelated
#           series. The rates of every algorithm and statistic are reported and go to the
#           documentation.
#       (c) As (b) with 24 steps (seed 27700 + i), 500 data sets, "permute" and "shift":
#           reported, no criterion (how the rates of (b) change with the number of steps).
#   N6. Power against directional change. 500 data sets (seed 27800 + i) of 20 x 15 x 6 as
#       in N4, except that each species of each site, with probability 0.3, has a
#       directional series: absent up to a step drawn uniformly from 1 to 5 and present
#       after it (colonisation), or the reverse (extinction), with equal probability.
#       Two-sided tests at the 5% level, n = 199. For each algorithm, the rate of rejection
#       is 0.80 or more for traj_net and for traj_directionality, with the observed value
#       above the null mean in the rejections (direction reported). The rates of sor_1_2 and
#       traj_length are reported without a criterion.
#   Tests of the package: the minimum number of steps, the number of distinct null
#   configurations, the warning when they are fewer than n, wrong inputs.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Results (run of 2026-12-11 17:56 to 18:02 America/Campo_Grande, 8 cores, about 5 min; with
# TEMPORAL_NULL_SMOKE set the blocks N4 to N6 use 16 data sets and nothing is saved). Every
# criterion was met as written; one of them, the second of N5b, only on the letter.
#   N1. (a), (b) and (c) held in the 200 draws: sorted series identical; every series a
#       rotation, totals and circular lag-1 products identical, largest change of the number
#       of consecutive joint presences 1; communities a permutation of the observed, largest
#       change of the mean over all pairs 5.6e-17. (d) chi-square p: 0.176 (24 orders,
#       "permute"), 0.573 (4 rotations, "shift", nothing but rotations), 0.128 (16 pairs of
#       rotations), 0.572 (24 orders, "communities", species always together).
#   N2. Largest differences: mean 1.3e-15, sd 0, SES 6.6e-15, the three p values 0; the same
#       seed gave an identical() object, and the user function the same table.
#   N3. Largest change of the dissimilarity between the two steps 0 in the 200 arrays, both
#       indices, three algorithms; undefined in the same sites; temporal_null() stopped.
#   N4. Rates of rejection (1000 data sets), all within 0.030 to 0.065:
#                              permute  shift  communities
#         sor_1_2                0.052  0.048        0.052
#         traj_length            0.049  0.049        0.050
#         traj_net               0.050  0.052        0.051
#         traj_directionality    0.055  0.053        0.044
#   N5a. Rotated Markov chains, 12 steps, "shift": 0.036, 0.047, 0.061 and 0.044 for the four
#       statistics in the order above, within 0.030 to 0.065. ("permute" 0.997 to 1.000 and
#       "communities" 0.992 to 1.000: they reject exchangeability, as they should.)
#   N5b. Markov chains as generated, 12 steps (1000 data sets):
#                              permute  shift  communities
#         sor_1_2                1.000  0.126        1.000
#         traj_length            1.000  0.995        1.000
#         traj_net               0.774  1.000        0.711
#         traj_directionality    1.000  0.996        1.000
#       "permute" on traj_length above 0.50: met (1.000). "shift" on traj_net above 0.50: met
#       (1.000). "shift" below "permute" on traj_length: met on the letter only (0.995
#       against 1.000). The expectation behind it, that "shift" would stay much closer to the
#       nominal level than "permute" for the path length, was WRONG: with series that are
#       stationary but not circular, "shift" rejects almost always for the path length and
#       the directionality as well, since every rotated series has one junction between the
#       two ends of the observed one, where it changes more than between true neighbours,
#       and 300 series make this small excess detectable. Only the dissimilarity between two
#       neighbouring steps stays near the nominal level, and it is still liberal (0.126).
#   N5c. 24 steps (500 data sets), reported without a criterion: "shift" 0.080 (sor_1_2),
#       0.954 (traj_length), 1.000 (traj_net), 0.718 (traj_directionality); "permute" 1.000,
#       1.000, 0.316 and 1.000. Doubling the number of steps does not bring "shift" to the
#       nominal level for the trajectory statistics.
#   N6. Power (500 data sets): traj_net and traj_directionality 1.000 for the three
#       algorithms, always with the observed value above the null mean; without a criterion,
#       traj_length 1.000 for the three, and sor_1_2 0.812 ("permute"), 0.354 ("shift") and
#       0.738 ("communities"), in both always with the observed value below the null mean
#       (directional series change less between consecutive steps than rearranged ones).
# Consequence for the documentation: "shift" is described as a test for series that are
# circular (whose distribution does not change under rotation, such as whole seasonal
# cycles), not as a general way of keeping temporal autocorrelation; for other
# autocorrelated series none of the three algorithms has a nominal type I error, and the
# rejections of "permute" and "communities" then mean only that the series are not
# exchangeable in time.

# ⚙️ Settings ----
# =========================================================================================
n_cores <- 8          # workers of parallel::mclapply (each data set sets its own seed)
n_draws <- 199        # null draws per test
level <- 0.05         # two-sided tests
smoke <- nzchar(Sys.getenv("TEMPORAL_NULL_SMOKE"))  # small sizes, nothing saved
results_path <- file.path("data-raw", "validation_temporal_null.rds")
tested <- c("sor_1_2", "traj_length", "traj_net", "traj_directionality")

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}

devtools::load_all(quiet = TRUE)
results <- list()

# 1. N1: exact properties of the algorithms ----
# =========================================================================================
set.seed(27301)
x1 <- array(rpois(5 * 6 * 7, 0.8), c(5, 6, 7))
flat1 <- matrix(x1, ncol = 7)
circular <- function(flat) rowSums(flat * flat[, c(2:ncol(flat), 1)])
joint <- function(flat) rowSums(flat[, -1] > 0 & flat[, -ncol(flat)] > 0)
is_rotation <- function(a, b) any(vapply(seq_along(a), function(h) {
  identical(a[c(seq_along(a)[-seq_len(h)], seq_len(h))], b)
}, logical(1)))
mean_all_pairs <- function(x) apply(step_dissimilarity(x, "sorensen"), 1, function(d) mean(d[lower.tri(d)]))
set.seed(27302)
n1 <- list(permute = TRUE, shift_rotation = TRUE, shift_total = TRUE, shift_circular = TRUE,
           shift_joint = 0, communities_columns = TRUE, communities_pairs = 0)
for (draw in 1:200) {
  moved <- matrix(temporal_draw(x1, "permute"), ncol = 7)
  n1$permute <- n1$permute && identical(t(apply(moved, 1, sort)), t(apply(flat1, 1, sort)))
  moved <- matrix(temporal_draw(x1, "shift"), ncol = 7)
  n1$shift_rotation <- n1$shift_rotation &&
    all(vapply(seq_len(nrow(flat1)), function(r) is_rotation(flat1[r, ], moved[r, ]), logical(1)))
  n1$shift_total <- n1$shift_total && identical(rowSums(moved), rowSums(flat1))
  n1$shift_circular <- n1$shift_circular && identical(circular(moved), circular(flat1))
  n1$shift_joint <- max(n1$shift_joint, abs(joint(moved) - joint(flat1)))
  moved <- temporal_draw(x1, "communities")
  n1$communities_columns <- n1$communities_columns && all(vapply(1:5, function(s) {
    identical(sort(apply(moved[s, , ], 2, paste, collapse = " ")),
              sort(apply(x1[s, , ], 2, paste, collapse = " ")))
  }, logical(1)))
  n1$communities_pairs <- max(n1$communities_pairs, abs(mean_all_pairs(moved) - mean_all_pairs(x1)))
}
# (d) uniform draws
tiny <- array(c(1, 5, 2, 6, 3, 7, 4, 8), c(1, 2, 4))
n_uniform <- if (smoke) 2400 else 24000
set.seed(27303)
drawn <- lapply(c(permute = "permute", shift = "shift", communities = "communities"), function(a) {
  t(vapply(seq_len(n_uniform), function(i) as.vector(temporal_draw(tiny, a)[1, , ]), numeric(8)))
})
key <- function(m) apply(m, 1, paste, collapse = "")
first <- function(m) m[, c(1, 3, 5, 7)]
second <- function(m) m[, c(2, 4, 6, 8)]
chisq_p <- function(keys, cells) {
  counts <- table(keys)
  stats::chisq.test(c(counts, rep(0, cells - length(counts))))$p.value
}
n1$uniform <- c(
  permute_orders = chisq_p(key(first(drawn$permute)), 24),
  permute_n_orders = length(unique(key(first(drawn$permute)))),
  shift_rotations = chisq_p(key(first(drawn$shift)), 4),
  shift_n = length(unique(key(first(drawn$shift)))),
  shift_only_rotations = all(apply(first(drawn$shift), 1, is_rotation, a = c(1, 2, 3, 4))),
  shift_pairs = chisq_p(paste(key(first(drawn$shift)), key(second(drawn$shift))), 16),
  communities_orders = chisq_p(key(first(drawn$communities)), 24),
  communities_together = all(second(drawn$communities) == first(drawn$communities) + 4))
results$N1 <- n1
stamp("N1 ", paste(names(unlist(n1)), signif(unlist(n1), 3), collapse = ", "))

# 2. N2: arithmetic of the table ----
# =========================================================================================
set.seed(27304)
out <- temporal_null(x1, "permute", n = n_draws)
set.seed(27304)
again <- temporal_null(x1, "permute", n = n_draws)
builtin <- function(series) {
  stats <- incidence_stats(series, "consecutive", "sorensen", NULL, TRUE)
  stats[!endsWith(names(stats), "_undefined")]
}
set.seed(27304)
by_function <- temporal_null(x1, "permute", statistic = builtin, n = n_draws)
tolerance <- sqrt(.Machine$double.eps)
by_hand <- function(alternative) {
  greater <- (colSums(sweep(out$null, 2, out$table$observed) >= -tolerance) + 1) / (n_draws + 1)
  less <- (colSums(sweep(out$null, 2, out$table$observed) <= tolerance) + 1) / (n_draws + 1)
  unname(switch(alternative, greater = greater, less = less, two.sided = pmin(1, 2 * pmin(greater, less))))
}
p_of <- function(alternative) {
  set.seed(27304)
  temporal_null(x1, "permute", n = n_draws, alternative = alternative)$table$p
}
results$N2 <- c(
  mean = max(abs(out$table$null_mean - colMeans(out$null))),
  sd = max(abs(out$table$null_sd - apply(out$null, 2, stats::sd))),
  ses = max(abs(out$table$ses - (out$table$observed - colMeans(out$null)) / apply(out$null, 2, stats::sd))),
  p_two_sided = max(abs(p_of("two.sided") - by_hand("two.sided"))),
  p_greater = max(abs(p_of("greater") - by_hand("greater"))),
  p_less = max(abs(p_of("less") - by_hand("less"))),
  same_seed = identical(out, again), user_function = isTRUE(all.equal(out$table, by_function$table)))
stamp("N2 ", paste(names(results$N2), signif(results$N2, 3), collapse = ", "))

# 3. N3: two steps ----
# =========================================================================================
two_steps <- function(x, index) step_dissimilarity(x, index)[, 1, 2]
n3 <- 0
n3_undefined <- TRUE
for (i in 1:200) {
  set.seed(27305 + i)
  x3 <- array(rbinom(6 * 8 * 2, 1, 0.4), c(6, 8, 2))
  for (algorithm in c("permute", "shift", "communities")) for (index in c("sorensen", "jaccard")) {
    before <- two_steps(x3, index)
    after <- two_steps(temporal_draw(x3, algorithm), index)
    n3_undefined <- n3_undefined && identical(is.na(before), is.na(after))
    n3 <- max(n3, abs(before - after), na.rm = TRUE)
  }
}
results$N3 <- c(max_change = n3, undefined_same = n3_undefined,
                stops = inherits(try(temporal_null(x3, n = 9), silent = TRUE), "try-error"))
stamp("N3 ", paste(names(results$N3), signif(results$N3, 3), collapse = ", "))

# 4. Generators of N4 to N6 (simulated data) ----
# =========================================================================================
exchangeable <- function(sites, species, steps) {
  p <- stats::rbeta(sites * species, 1, 1.5)
  array(stats::rbinom(sites * species * steps, 1, p), c(sites, species, steps))
}
markov <- function(sites, species, steps, rho = 0.6, rotate = FALSE) {
  p <- pmin(pmax(stats::rbeta(sites * species, 1, 1.5), 0.05), 0.95)
  flat <- matrix(0, sites * species, steps)
  flat[, 1] <- stats::rbinom(length(p), 1, p)
  for (t in seq_len(steps)[-1]) {
    flat[, t] <- stats::rbinom(length(p), 1, ifelse(flat[, t - 1] == 1, p + rho * (1 - p), (1 - rho) * p))
  }
  if (rotate) {
    offset <- sample.int(steps, nrow(flat), replace = TRUE) - 1
    from <- (outer(-offset, seq_len(steps) - 1, "+") %% steps) + 1
    flat <- matrix(flat[cbind(rep(seq_len(nrow(flat)), steps), as.vector(from))], nrow(flat))
  }
  array(flat, c(sites, species, steps))
}
directional <- function(sites, species, steps, share = 0.3) {
  x <- exchangeable(sites, species, steps)
  flat <- matrix(x, ncol = steps)
  chosen <- which(stats::runif(nrow(flat)) < share)
  for (r in chosen) {
    after <- as.numeric(seq_len(steps) > sample.int(steps - 1, 1))
    flat[r, ] <- if (stats::runif(1) < 0.5) after else 1 - after
  }
  array(flat, dim(x))
}

# rates of rejection of each algorithm and statistic over the data sets of a generator
rates <- function(generator, seed, n_sets, algorithms = c("permute", "shift", "communities")) {
  if (smoke) n_sets <- 16
  one <- function(i) {
    set.seed(seed + i)
    x <- generator()
    vapply(algorithms, function(algorithm) {
      table <- temporal_null(x, algorithm, n = n_draws)$table
      at <- match(tested, table$statistic)
      c(p = table$p[at], ses = table$ses[at])
    }, numeric(2 * length(tested)))
  }
  runs <- parallel::mclapply(seq_len(n_sets), one, mc.cores = n_cores)
  failed <- vapply(runs, function(run) inherits(run, "try-error") || !is.numeric(run), logical(1))
  if (any(failed)) stop(sum(failed), " data sets failed: ", runs[[which(failed)[1]]])
  all_runs <- simplify2array(runs)  # (p and ses of each statistic) x algorithms x data sets
  p <- all_runs[seq_along(tested), , , drop = FALSE]
  ses <- all_runs[length(tested) + seq_along(tested), , , drop = FALSE]
  dimnames(p)[[1]] <- dimnames(ses)[[1]] <- tested
  list(rejection = apply(p <= level, 1:2, mean, na.rm = TRUE),
       above = apply(p <= level & ses > 0, 1:2, mean, na.rm = TRUE),
       mean_ses = apply(ses, 1:2, mean, na.rm = TRUE), undefined = apply(is.na(p), 1:2, sum),
       n_sets = n_sets)
}
show <- function(label, r) {
  stamp(label, " (", r$n_sets, " data sets) rate of rejection:")
  print(round(r$rejection, 3))
}

# 5. N4 to N6 ----
# =========================================================================================
stamp("🚀 N4 to N6 on ", n_cores, " cores; progress is printed after each block")
results$N4 <- rates(function() exchangeable(20, 15, 6), 27400, 1000)
show("N4 exchangeable, 6 steps", results$N4)
results$N5a <- rates(function() markov(20, 15, 12, rotate = TRUE), 27500, 1000)
show("N5a rotated Markov chains, 12 steps", results$N5a)
results$N5b <- rates(function() markov(20, 15, 12), 27600, 1000)
show("N5b Markov chains, 12 steps", results$N5b)
results$N5c <- rates(function() markov(20, 15, 24), 27700, 500, c("permute", "shift"))
show("N5c Markov chains, 24 steps", results$N5c)
results$N6 <- rates(function() directional(20, 15, 6), 27800, 500)
show("N6 directional change, 6 steps", results$N6)
stamp("N6 share of the data sets rejected with the observed value above the null mean:")
print(round(results$N6$above, 3))

within <- function(r, rows, columns) all(r[rows, columns] >= 0.030 & r[rows, columns] <= 0.065)
results$criteria <- c(
  N4 = within(results$N4$rejection, tested, c("permute", "shift", "communities")),
  N5a = within(results$N5a$rejection, tested, "shift"),
  N5b_permute_length = results$N5b$rejection["traj_length", "permute"] > 0.50,
  N5b_shift_below_permute = results$N5b$rejection["traj_length", "shift"] <
    results$N5b$rejection["traj_length", "permute"],
  N5b_shift_net = results$N5b$rejection["traj_net", "shift"] > 0.50,
  N6 = all(results$N6$rejection[c("traj_net", "traj_directionality"), ] >= 0.80))
stamp("criteria: ", paste(names(results$criteria), results$criteria, collapse = ", "))

if (!smoke) {
  saveRDS(results, results_path)
  stamp("💾 results saved to ", results_path)
}
