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
effect <- cbind(rep(0.5, L), rep(c(0.5, 0.5, -0.5, 0), L / 4))

# one run of one N: sums over demes of the realised covariance and of the genic matrix
one_run <- function(inn, i) {
  n <- deme_n[inn]
  d <- demes[inn]
  set.seed(9000 + 10 * inn + i)
  sim <- simulate_individuals(
    landscape_implicit(d), list(axis1 = one_species(r_max = 4), axis2 = one_species()),
    matrix(n, d, 1, dimnames = list(NULL, "sp1")),
    dispersal = 0, n_steps = t, env = matrix(0, d, 2),
    evolution = evolution_control(loci = list(n = L, effect = effect, mutation = 0,
                                              frequency = 0.5)),
    control = individual_control(selection = "fecundity", microsites = n))
  p <- sim$evolution$allele_frequency[, 1, ]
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
}
