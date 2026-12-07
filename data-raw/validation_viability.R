# Validation of viability selection at recruitment in simulate_individuals()
# (`individual_control(selection = "fecundity", recruitment = "viability")`, issue #228).
# All data are simulated; no empirical data are used.
#
# Background. With `selection = "fecundity"` selection acts on the Poisson number of offspring
# of each adult, and the recruits kept in a snapshot have not been selected in their own
# generation. Their phenotypic variance is the pre-selection variance P, so a narrower fitness
# function lowers the sampled variance only through the loss of genetic variance across
# generations (Bulmer effect). Field samples of adults (e.g. calling males) are survivors of
# larval and juvenile viability selection.
#
# The option (design fixed with these criteria, 2026-12-06). With `recruitment = "viability"`:
#   1. Reproduction is neutral: each adult leaves Poisson(r_max) offspring. Fathers are drawn
#      uniformly among the adults of the species of the mother in her site.
#   2. Dispersal as now.
#   3. Viability: each offspring develops in the site it reached (breeding value, a new
#      environmental deviation and, with plasticity, the plastic part of that site at that
#      step, as recruits get now) and survives with probability f(z, E_j), the same Gaussian
#      fitness function (sigma of each axis, or `omega`) that weights fecundity in the lottery
#      mode, evaluated in the site it reached.
#   4. Lottery: the microsites are filled by a uniform draw without replacement among the
#      survivors; with fewer survivors than microsites, all recruit.
# Selection is thus moved from the fecundity of the parents to the survival of the offspring,
# with the same width: the product of the two stages over a generation is the same Gaussian
# as in the lottery mode, so the evolutionary equilibrium does not change (V3), while the
# recruits in a snapshot are post-selection.
#
# Why viability by independent survival and not a lottery weighted by f (the wording of the
# issue). A weighted draw without replacement of `cap` recruits among `n` candidates gives the
# f-weighted distribution only as cap / n -> 0; at larger shares it is weaker. The realised
# strength of selection would then depend on the ratio of candidates to microsites, and so on
# r_max and on microsites, which C3 (#227) makes vary among sites: a habitat effect on Ne would
# leak into the strength of selection. Survival with probability f followed by a uniform
# lottery gives recruits distributed exactly as f-weighted candidates, whatever the ratio
# (V1b), because survival is independent of the draw. The selection is hard, as fecundity
# selection already is: the expected number of survivors of an adult is r_max times the mean
# fitness of its offspring, as the expected number of offspring is r_max f(z) now.
#
# Criteria, fixed and committed before implementing and running (2026-12-06):
#   V0. Unchanged default: `recruitment = "lottery"` (the default) gives outputs identical, bit
#       for bit, to main at d97d672d: the cases of tests/testthat/helper-individuals-v0.R
#       against tests/testthat/fixtures/individuals_v0.rds, and an explicit
#       `recruitment = "lottery"` identical to leaving it out. Criterion: identical().
#   V1. One generation, one trait, clonal inheritance, no plasticity, isolated demes. Founders
#       have breeding values N(0, G) (optimum 0); candidates have z ~ N(0, P), P = G + E, since
#       reproduction is neutral. In a site with environment e and width w, the recruits have
#       mean P e / (P + w^2) and variance P w^2 / (P + w^2). G = 1, E = 1 (P = 2). Cells
#       (w^2, e / sqrt(P)): 1 (2, 0); 2 (8, 0); 3 (50, 0); 4 (2, 1); 5 (8, 1). 50 demes of
#       2000 founders, r_max = 10, microsites = 50000 (all survivors recruit), seed 7100 + cell.
#       Statistics on the recruits of step 1, pooled over demes. Criteria: variance within 2%
#       of P w^2 / (P + w^2); |mean - expected mean| <= 0.01 sqrt(P).
#   V1b. Cell 4 with microsites = 2000 (fewer than the survivors, so the lottery binds),
#       seed 7110: the same two criteria.
#   V1c. Cell 4 with developmental plasticity b = 0.5 and G = 1, E = 1. The demes alternate
#       between environments e and -e, so the reference E0 (the mean environment) is 0; in the
#       demes at e candidates have mean b e, so recruits have mean (b e w^2 + P e) / (P + w^2)
#       and the same variance. Statistics on the demes at e only; seed 7111; same criteria.
#   V2. One generation, two traits, the multivariate Gaussian. G = [1, 0.5; 0.5, 1.5],
#       E = [0.5, -0.2; -0.2, 1], axis 1 sigma^2 = 4 and e1 = 1, axis 2 sigma^2 = 9 and
#       e2 = -1 (Omega = diag(4, 9), theta = (1, -1)); otherwise as V1, seed 7200. Expected
#       recruits: P* = (P^-1 + Omega^-1)^-1, mean P* Omega^-1 theta (candidates have mean 0).
#       Criteria: |S_ij - P*_ij| <= 0.02 sqrt(P*_ii P*_jj) for every i, j, with S the pooled
#       covariance of the recruits; |mean_i - expected_i| <= 0.01 sqrt(P*_ii).
#   V3. Equilibrium under stabilizing selection, sexual inheritance, infinitesimal model
#       (segregation variance G / 2, constant), one trait, e = optimum = 0, 4 isolated demes of
#       5000 microsites, r_max = 5, 300 generations, statistics averaged over steps 101 to 300
#       and demes; G = 1, E = 1; w^2 in {2, 8, 50}; both recruitment modes, seeds 7300 + cell
#       (lottery) and 7310 + cell (viability). The Bulmer (1971) recursion for the breeding
#       variance of the candidates, V' = G / 2 + (V - V^2 / (V + E + w^2)) / 2, is iterated to
#       its fixed point V*, with P = V* + E. Criteria, in every cell:
#       (a) lottery: variance of the breeding values in the snapshots within 3% of V*, and
#           phenotypic variance within 3% of P (pre-selection);
#       (b) viability: variance of the breeding values within 3% of V* - V*^2 / (P + w^2), and
#           phenotypic variance within 3% of P w^2 / (P + w^2) (post-selection);
#       (c) viability over lottery: the ratio of the phenotypic variances within 3% of
#           w^2 / (P + w^2), so that the sampled variance decreases with selection strength.
#   Errors (tests of the package): `recruitment = "viability"` with `selection = "survival"`
#   stops; an unknown value stops.
# Everything is reported, failures included. Plumbing of this script (names of output
# elements, landscape construction) may be fixed while implementing without changing the
# numbers above; any change to a criterion is a new dated entry below the results.
#
# Results (2026-12-06, single full run, 9 s on 8 cores, with the code of commit 34b1d524 and
# the criteria of commit b47a80fe; before it the script was run with VIABILITY_SMOKE=1 only,
# to check that it runs). No criterion was changed and the plumbing of the script needed no
# change. All of V0 to V3 passed.
# V0: the eight cases were identical to the fixtures of main, and the run with an explicit
#    `recruitment = "lottery"` was identical to the run without it.
# V1 (variance against P w^2 / (P + w^2), limit 2%; mean against the expected mean, in units
#    of sqrt(P), limit 0.01), by cell:
#    1 (w^2 = 2, e = 0): variance 1.0015 against 1 (+0.15%), mean 0.0014 against 0 (+0.0010),
#      706401 recruits;
#    2 (8, 0): variance 1.5968 against 1.6 (-0.20%), mean 0.0023 against 0 (+0.0016), 892836;
#    3 (50, 0): variance 1.9116 against 1.9231 (-0.60%), mean -0.0027 against 0 (-0.0019),
#      981598;
#    4 (2, 1): variance 0.9994 against 1 (-0.06%), mean 0.7049 against 0.7071 (-0.0016),
#      549890;
#    5 (8, 1): variance 1.6010 against 1.6 (+0.06%), mean 0.2801 against 0.2828 (-0.0019),
#      807111.
# V1b (cell 4, 2000 microsites, every deme full: 100000 recruits): variance 0.9942 against 1
#    (-0.58%), mean 0.7112 against 0.7071 (+0.0029).
# V1c (cell 4, developmental plasticity 0.5; the 25 demes at e, 332308 recruits): variance
#    0.9980 against 1 (-0.20%), mean 1.0637 against 1.0607 (+0.0022).
# V2 (654899 recruits): S = [1.0854, 0.1719; 0.1719, 1.9490] against
#    P* = [1.0868, 0.1710; 0.1710, 1.9465]; the largest |S_ij - P*_ij| / sqrt(P*_ii P*_jj) was
#    0.0013 (limit 0.02). Means (0.2484, -0.1744) against (0.2527, -0.1735): -0.0041 and
#    -0.0007 in units of sqrt(P*_ii) (limit 0.01).
# V3 (limit 3% in every comparison), by w^2:
#    2: V* = 0.8229, P = 1.8229. (a) lottery: breeding variance 0.8226 (-0.04%), phenotypic
#       variance 1.8226 (-0.02%). (b) viability: breeding variance 0.6462 against 0.6458
#       (+0.06%), phenotypic variance 0.9540 against 0.9537 (+0.03%). (c) ratio 0.5234
#       against 0.5232 (+0.05%).
#    8: V* = 0.9155, P = 1.9155. (a) 0.9137 (-0.20%) and 1.9127 (-0.14%). (b) 0.8317 against
#       0.8310 (+0.09%) and 1.5463 against 1.5454 (+0.06%). (c) 0.8084 against 0.8068
#       (+0.20%).
#    50: V* = 0.9815, P = 1.9815. (a) 0.9805 (-0.10%) and 1.9798 (-0.08%). (b) 0.9638 against
#       0.9629 (+0.09%) and 1.9059 against 1.9059 (-0.00%). (c) 0.9627 against 0.9619
#       (+0.08%).
# The mean of V1b (+0.0029 sqrt(P)) is the comparison closest to its limit (0.01). With
# 100000 recruits of variance 1, the standard error of that mean is at least
# sqrt(1 / 100000) = 0.0022 sqrt(P) (more with clonal sibs among the recruits; not computed),
# so the difference is of the size of the sampling noise.
#
# Rerun (2026-12-07), after the offspring of a site were made in batches until its microsites
# are full (same distribution, other random draws; .rds overwritten). All criteria passed
# again. V1 variances (cells 1-5, V1b, V1c): 1.0013, 1.5946, 1.9149, 0.9994, 1.6032, 1.0006,
# 0.9991 against 1, 1.6, 1.9231, 1, 1.6, 1, 1 (largest -0.43%; limit 2%); mean differences
# within 0.0017 sqrt(P) (limit 0.01). V2: largest scaled deviation 0.0021 (limit 0.02). V3,
# viability, w^2 = 2, 8, 50: breeding variance 0.6464, 0.8316, 0.9641 against 0.6458,
# 0.8310, 0.9629; phenotypic variance 0.9539, 1.5439, 1.9058 against 0.9537, 1.5454, 1.9059;
# ratio to the lottery 0.5234, 0.8071, 0.9626 against 0.5232, 0.8068, 0.9619 (all within
# 0.2%; limit 3%). On 21 sites, 250 microsites, r_max 5, 20 loci and 3 traits, a run with
# viability took 1.25 times the lottery (4.3 times before the batches); the offspring made
# were 1.2 times those of the lottery, in one batch per step.
#
# Run from the root of the package: Rscript data-raw/validation_viability.R
# The results are saved in data-raw/validation_viability.rds.

library(parallel)

# Settings ----
n_cores <- 8
smoke <- nzchar(Sys.getenv("VIABILITY_SMOKE"))
out_file <- "data-raw/validation_viability.rds"

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
size <- function(full, tiny) if (smoke) tiny else full
one_species <- function(sigma = Inf, r_max = 1) {
  data.frame(optimum = 0, sigma = sigma, r_max = r_max, row.names = "sp1")
}
demes_ls <- function(demes, env) {
  ls <- landscape_implicit(demes)
  ls$env <- rep_len(env, demes)
  ls
}
start <- function(demes, n) matrix(n, demes, 1, dimnames = list(NULL, "sp1"))
fec <- function(n, recruitment, ...) {
  individual_control(selection = "fecundity", microsites = n, recruitment = recruitment,
                     snapshots = TRUE, ...)
}

# V0 ----
v0 <- function() {
  source("tests/testthat/helper-individuals-v0.R", local = TRUE)
  old <- readRDS("tests/testthat/fixtures/individuals_v0.rds")
  cases <- individuals_v0_cases()
  same <- vapply(names(cases), function(case) {
    identical(individuals_v0_strip(cases[[case]]()), old[[case]])
  }, logical(1))
  run <- function(...) {
    set.seed(1)
    simulate_individuals(demes_ls(3, 0), one_species(2, 5), start(3, 50), dispersal = 0.1,
                         n_steps = 20, record_steps = c(10, 20),
                         evolution = evolution_control(genetic_var = 1, env_var = 1),
                         control = individual_control(selection = "fecundity",
                                                      microsites = 50, snapshots = TRUE, ...))
  }
  explicit <- identical(run(), run(recruitment = "lottery"))
  list(identical = c(same, explicit = explicit), pass = all(same) && explicit)
}

# V1: one generation, one trait ----
one_generation <- function(w2, e_sd, seed, microsites = 50000, b = 0) {
  G <- 1
  E <- 1
  P <- G + E
  demes <- size(50, 2)
  e <- e_sd * sqrt(P)
  set.seed(seed)
  # with plasticity, demes alternate between e and -e so that the reference is 0
  env <- if (b != 0) c(e, -e) else e
  sim <- simulate_individuals(
    demes_ls(demes, env), one_species(sqrt(w2), 10), start(demes, size(2000, 200)),
    dispersal = 0, n_steps = 1, record_steps = 1,
    evolution = evolution_control(genetic_var = G, env_var = E, plasticity = b),
    control = fec(size(microsites, 5000), "viability", inheritance = "clonal"))
  snap <- sim$individuals[[1]]
  z <- snap$phenotype[snap$microsite_env == e]
  mu <- b * e
  list(w2 = w2, e = e, n = length(z), mean = mean(z), var = stats::var(z),
       expected_mean = (mu * w2 + P * e) / (P + w2), expected_var = P * w2 / (P + w2),
       sd_p = sqrt(P))
}
judge_1 <- function(r) {
  r$pass <- abs(r$var / r$expected_var - 1) <= 0.02 &&
    abs(r$mean - r$expected_mean) <= 0.01 * r$sd_p
  r
}
v1 <- function() {
  cells <- data.frame(w2 = c(2, 8, 50, 2, 8), e_sd = c(0, 0, 0, 1, 1))
  out <- lapply(seq_len(nrow(cells)), function(i) {
    judge_1(one_generation(cells$w2[i], cells$e_sd[i], 7100 + i))
  })
  out$v1b <- judge_1(one_generation(2, 1, 7110, microsites = 2000))
  out$v1c <- judge_1(one_generation(2, 1, 7111, b = 0.5))
  out
}

# V2: one generation, two traits ----
v2 <- function() {
  G <- matrix(c(1, 0.5, 0.5, 1.5), 2)
  E <- matrix(c(0.5, -0.2, -0.2, 1), 2)
  P <- G + E
  Omega <- diag(c(4, 9))
  theta <- c(1, -1)
  demes <- size(50, 2)
  niche <- list(axis1 = one_species(2, 10), axis2 = one_species(3))
  ls <- landscape_implicit(demes)
  env <- data.frame(axis1 = rep(theta[1], demes), axis2 = rep(theta[2], demes))
  set.seed(7200)
  sim <- simulate_individuals(
    ls, niche, start(demes, size(2000, 200)), dispersal = 0, n_steps = 1, record_steps = 1,
    env = env, evolution = evolution_control(genetic_var = G, env_var = E),
    control = fec(size(50000, 5000), "viability", inheritance = "clonal"))
  snap <- sim$individuals[[1]]
  Z <- cbind(snap$phenotype_axis1, snap$phenotype_axis2)
  P_star <- solve(solve(P) + solve(Omega))
  mu_star <- drop(P_star %*% solve(Omega) %*% theta)
  S <- stats::cov(Z)
  m <- colMeans(Z)
  scale <- sqrt(outer(diag(P_star), diag(P_star)))
  list(n = nrow(Z), S = S, P_star = P_star, mean = m, expected_mean = mu_star,
       pass = all(abs(S - P_star) <= 0.02 * scale) &&
         all(abs(m - mu_star) <= 0.01 * sqrt(diag(P_star))))
}

# V3: equilibrium, both modes ----
bulmer <- function(G, E, w2) {
  V <- G
  for (i in 1:10000) V <- G / 2 + (V - V^2 / (V + E + w2)) / 2
  V
}
equilibrium <- function(w2, recruitment, seed) {
  G <- 1
  E <- 1
  demes <- size(4, 2)
  t_end <- size(300, 30)
  keep <- size(101:300, 11:30)
  set.seed(seed)
  sim <- simulate_individuals(
    demes_ls(demes, 0), one_species(sqrt(w2), 5), start(demes, size(5000, 300)),
    dispersal = 0, n_steps = t_end, record_steps = keep,
    evolution = evolution_control(genetic_var = G, env_var = E),
    control = fec(size(5000, 300), recruitment))
  per_step <- vapply(sim$individuals, function(s) {
    c(va = mean(tapply(s$breeding_value, s$site, stats::var)),
      vp = mean(tapply(s$phenotype, s$site, stats::var)))
  }, numeric(2))
  rowMeans(per_step)
}
v3 <- function() {
  G <- 1
  E <- 1
  w2s <- c(2, 8, 50)
  out <- mclapply(seq_along(w2s), function(i) {
    w2 <- w2s[i]
    V <- bulmer(G, E, w2)
    P <- V + E
    lot <- equilibrium(w2, "lottery", 7300 + i)
    via <- equilibrium(w2, "viability", 7310 + i)
    exp_va_via <- V - V^2 / (P + w2)
    exp_vp_via <- P * w2 / (P + w2)
    list(w2 = w2, V_star = V, P = P, lottery = lot, viability = via,
         pass_a = abs(lot[["va"]] / V - 1) <= 0.03 && abs(lot[["vp"]] / P - 1) <= 0.03,
         pass_b = abs(via[["va"]] / exp_va_via - 1) <= 0.03 &&
           abs(via[["vp"]] / exp_vp_via - 1) <= 0.03,
         ratio = via[["vp"]] / lot[["vp"]], expected_ratio = w2 / (P + w2),
         pass_c = abs((via[["vp"]] / lot[["vp"]]) / (w2 / (P + w2)) - 1) <= 0.03)
  }, mc.cores = min(3, n_cores))
  out
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()
  stamp("V0")
  res <- list(v0 = v0())
  stamp("V1")
  res$v1 <- v1()
  stamp("V2")
  res$v2 <- v2()
  stamp("V3")
  res$v3 <- v3()
  res$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  stamp("done in ", round(res$minutes, 1), " min")
  if (!smoke) saveRDS(res, out_file)
  print(res)
}
