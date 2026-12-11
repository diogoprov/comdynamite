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
