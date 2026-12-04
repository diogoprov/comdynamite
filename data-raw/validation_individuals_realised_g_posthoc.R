# Post hoc: why the realised covariance of breeding values within demes exceeds the genic
# matrix in simulate_individuals() with loci (data-raw/validation_individuals_loci.R: by 5.4%
# to 6.2% with N = 10 and 1.7% to 2.7% with N = 25). This analysis was added after seeing
# those results; it is not part of a validation. All data are simulated.
#
# Hypothesis, fixed and committed before running (2026-12-04). Fathers are drawn among the
# adults of the mother's population, the mother included, so with no selection each of the
# 2N gene copies of a locus in the N offspring is an independent draw from the frequency pi
# of the parents. Then:
#   - the realised variance (n - 1 in the denominator) of the dosage at a locus is unbiased
#     for its variance 2 pi (1 - pi);
#   - the genic variance 2 p (1 - p), with p the frequency in the offspring themselves, has
#     expectation 2 pi (1 - pi) (1 - 1 / (2N));
#   - covariances between loci (linkage disequilibrium) have expectation zero under neutral
#     drift from frequency 0.5.
#   So E[realised] / E[genic] = 2N / (2N - 1): the genic matrix from the frequencies of the
#   current individuals carries one more round of sampling than the realised covariance, and
#   the excess is a property of the estimators, not of the model.
#
# Design: as in validation_individuals_loci.R (two traits, the same effects, no selection,
# selection on fecundity, sexual inheritance, isolated demes, founders from frequency 0.5, no
# mutation), with L = 20 loci and t = 10 generations (fewer than 50, so that fewer demes fix;
# the hypothesis does not depend on t). N = 5, 10, 25, 50 and 100, with 8 runs of 500, 500,
# 250, 125 and 125 demes; run i of N has the seed 9000 + 10 * (index of N) + i.
# Statistic: tr(mean realised covariance) / tr(mean genic matrix), over all demes.
# Criterion H1: for every N, the ratio is within 1% of 2N / (2N - 1).
# Also reported, without a criterion: the same ratio for each diagonal element and for the
# off-diagonal element, and the standard error of the ratio over the 8 runs.
# Everything is reported, failures included.
#
# Run from the root of the package: Rscript data-raw/validation_individuals_realised_g_posthoc.R
# The results are saved in data-raw/validation_individuals_realised_g_posthoc.rds.
#
# Follow-up, fixed and committed before running (2026-12-04, after the first run above). H1
# failed at N = 10 (+1.6%), and the tolerance of 1% was smaller than the standard error over
# runs (0.5% to 1.3%), so it had no power; four of the five deviations were positive (mean
# +0.7%). The follow-up asks whether that residual is real, and whether it comes from linkage
# disequilibrium, with about 50 times more demes:
#   - part A: L = 20 loci and the same effects as above;
#   - part B: L = 1 locus with effect 0.5 on both traits, where there is no linkage
#     disequilibrium, so the ratio has to be 2N / (2N - 1) if the hypothesis is right;
#   - both parts: the same N, t = 10, 40 runs of 5000, 5000, 2500, 1250 and 1250 demes; run i
#     of N (index k) in part A has the seed 20000 + 100 * k + i, in part B 30000 + 100 * k + i.
# Statistic: the relative deviation dev = ratio / (2N / (2N - 1)) - 1, with ratio as above and
# its standard error se over the 40 runs.
# Criterion H2: in each part and for every N, |dev| <= 3 se.
# Criterion H3: in each part, the inverse-variance weighted mean of dev over N is within 2 of
#   its standard errors of zero.
# If H2 and H3 pass in both parts, the residual of the first run is read as noise; if they fail
# in part A only, the residual is read as coming from linkage disequilibrium; if they fail in
# part B, the hypothesis misses something at a single locus.

library(parallel)

# Settings ----
n_cores <- 8
out_file <- "data-raw/validation_individuals_realised_g_posthoc.rds"
L <- 20
deme_n <- c(5, 10, 25, 50, 100)
demes <- c(500, 500, 250, 125, 125)  # demes per run, for each N
runs <- 8
t <- 10

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
trace <- function(m) sum(diag(m))
one_species <- function(sigma = Inf, r_max = 1) {
  data.frame(optimum = 0, sigma = sigma, r_max = r_max, row.names = "sp1")
}
effect_all <- cbind(rep(0.5, L), rep(c(0.5, 0.5, -0.5, 0), L / 4))

# follow-up settings
runs_follow <- 40
demes_follow <- c(5000, 5000, 2500, 1250, 1250)
effect_one <- cbind(0.5, 0.5)

# one run of one N: sums over demes of the realised covariance and of the genic matrix
one_run <- function(inn, i, d = demes[inn], seed = 9000 + 10 * inn + i, effect = effect_all) {
  n <- deme_n[inn]
  L <- nrow(effect)
  set.seed(seed)
  sim <- simulate_individuals(
    landscape_implicit(d), list(axis1 = one_species(r_max = 4), axis2 = one_species()),
    matrix(n, d, 1, dimnames = list(NULL, "sp1")),
    dispersal = 0, n_steps = t, env = matrix(0, d, 2),
    evolution = evolution_control(loci = list(n = L, effect = effect, mutation = 0,
                                              frequency = 0.5)),
    control = individual_control(selection = "fecundity", microsites = n))
  p <- matrix(sim$evolution$allele_frequency[, 1, ], nrow = d)  # keeps one column with L = 1
  genic <- Reduce(`+`, lapply(seq_len(d), function(j) 2 * crossprod(effect * sqrt(p[j, ] * (1 - p[j, ])))))
  realised <- apply(sim$evolution$genetic_covariance[, 1, , , drop = FALSE], c(3, 4), sum)
  list(genic = genic, realised = realised, abundance = range(sim$abundance))
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()
  res <- do.call(rbind, lapply(seq_along(deme_n), function(inn) {
    n <- deme_n[inn]
    stamp("N = ", n)
    out <- mclapply(seq_len(runs), function(i) one_run(inn, i), mc.cores = n_cores)
    failed <- vapply(out, inherits, logical(1), what = "try-error")
    if (any(failed)) stop("a run failed: ", out[[which(failed)[1]]])
    genic <- Reduce(`+`, lapply(out, `[[`, "genic"))
    realised <- Reduce(`+`, lapply(out, `[[`, "realised"))
    by_run <- vapply(out, function(o) trace(o$realised) / trace(o$genic), numeric(1))
    expected <- 2 * n / (2 * n - 1)
    ratio <- trace(realised) / trace(genic)
    data.frame(n = n, demes = demes[inn] * runs, expected = expected, ratio = ratio,
               se = stats::sd(by_run) / sqrt(runs), relative = ratio / expected - 1,
               ratio_11 = realised[1, 1] / genic[1, 1], ratio_22 = realised[2, 2] / genic[2, 2],
               ratio_12 = realised[1, 2] / genic[1, 2],
               abundance_min = min(vapply(out, function(o) o$abundance[1], numeric(1))),
               pass_h1 = abs(ratio / expected - 1) <= 0.01)
  }))
  print(res, digits = 4)
  saveRDS(list(results = res, pass = c(H1 = all(res$pass_h1)),
               elapsed_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
          out_file)
  stamp("H1 ", if (all(res$pass_h1)) "passes" else "fails")

  # follow-up: parts A (20 loci) and B (1 locus)
  follow <- do.call(rbind, lapply(c(A = 1, B = 2), function(part) {
    eff <- if (part == 1) effect_all else effect_one
    do.call(rbind, lapply(seq_along(deme_n), function(inn) {
      n <- deme_n[inn]
      stamp("part ", c("A", "B")[part], ", N = ", n)
      out <- mclapply(seq_len(runs_follow), function(i) {
        one_run(inn, i, d = demes_follow[inn], seed = 10000 * (part + 1) + 100 * inn + i,
                effect = eff)
      }, mc.cores = n_cores)
      failed <- vapply(out, inherits, logical(1), what = "try-error")
      if (any(failed)) stop("a run failed: ", out[[which(failed)[1]]])
      expected <- 2 * n / (2 * n - 1)
      genic <- Reduce(`+`, lapply(out, `[[`, "genic"))
      realised <- Reduce(`+`, lapply(out, `[[`, "realised"))
      by_run <- vapply(out, function(o) trace(o$realised) / trace(o$genic), numeric(1)) / expected - 1
      dev <- trace(realised) / trace(genic) / expected - 1
      se <- stats::sd(by_run) / sqrt(runs_follow)
      data.frame(part = c("A", "B")[part], loci = nrow(eff), n = n,
                 demes = demes_follow[inn] * runs_follow, expected = expected,
                 dev = dev, se = se, z = dev / se, pass_h2 = abs(dev) <= 3 * se)
    }))
  }))
  pooled <- do.call(rbind, lapply(split(follow, follow$part), function(f) {
    w <- 1 / f$se^2
    m <- sum(w * f$dev) / sum(w)
    se <- 1 / sqrt(sum(w))
    data.frame(part = f$part[1], pooled_dev = m, pooled_se = se, z = m / se,
               pass_h2 = all(f$pass_h2), pass_h3 = abs(m / se) <= 2)
  }))
  print(follow, digits = 4)
  print(pooled, digits = 4)
  saveRDS(list(results = res, pass = c(H1 = all(res$pass_h1)), follow = follow, pooled = pooled,
               pass_follow = c(H2 = all(pooled$pass_h2), H3 = all(pooled$pass_h3)),
               elapsed_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
          out_file)
  stamp("H2 ", if (all(pooled$pass_h2)) "passes" else "fails", "; H3 ",
        if (all(pooled$pass_h3)) "passes" else "fails")
}
