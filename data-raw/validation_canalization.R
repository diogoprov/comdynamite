# Validation of canalizing plasticity in simulate_individuals() (`canalization`, issue #231).
# All data are simulated.
#
# Background. Plasticity is a linear reaction norm z = a + b (e - E0) + epsilon: it shifts the
# mean phenotype of a site but never changes how much of the genetic and environmental
# variation is expressed. Canalization (developmental buffering that pulls phenotypes towards
# a target and reduces expressed variance) cannot be simulated, so a habitat-dependent
# reduction of within-population variance can only come from selection, drift or a scaled
# environmental variance. Item C6 (optional module V_kappa) of the second IBM pilot of a
# study of within-pond phenotypic variance.
#
# Design (fixed with these criteria, 2026-12-07). `simulate_individuals(canalization = NULL)`:
# NULL (the default), a matrix of sites x steps of kappa in [0, 1), or one such matrix per
# niche axis (a list named with the axes or an array sites x steps x axes), following the
# input pattern of `omega_scale`. At development the phenotype becomes
#     z = theta_jt + (1 - kappa_jt) (a + plastic + epsilon - theta_jt),
# with theta_jt the environment of the site on that axis (the optimum of the fitness
# function there) and j, t the site and step whose environment sets the plastic part under
# the `plasticity` option of individual_control() ("developmental": settlement; "labile":
# every step; "natal": the site of the mother at birth). Without plasticity the timing is
# that of "developmental". The breeding value is not changed, so the response to selection
# falls because less genetic variance is expressed. Snapshots record the canalized
# phenotype; no random draw is added or moved.
#
# Criteria, fixed and committed before implementing and running (2026-12-07):
#   K0. Defaults unchanged: the fixtures of tests/testthat (v0, pre-natal) identical() after
#       dropping natal_site; canalization = NULL and a matrix of zeros give identical()
#       outputs in both life cycles and both recruitment modes, one and two traits.
#   K1. Exact expression: no selection (sigma = Inf), G = 1, E = 1, 4 isolated demes at
#       environments (-2, 0, 2, 4) with kappa_j = (0, 0.2, 0.5, 0.8), 2000 microsites,
#       10 generations, every step recorded with snapshots, plasticity b = 0.5
#       ("developmental"), fecundity lottery, seed 12101. Against a run with canalization =
#       NULL and the same seed: the breeding values are identical() and every phenotype
#       equals theta_j + (1 - kappa_j) (z0 - theta_j), with z0 the phenotype of the run
#       without canalization, to 1e-10. The same with survival (1000 microsites, 30 steps,
#       seed 12102) and with viability (seed 12103).
#   K2. Expressed variance: the design of K1 without plasticity, 5000 microsites, 30
#       generations, statistics over steps 11-30, seed 12201. For every deme, the mean
#       within-deme phenotypic variance is within 3% of (1 - kappa_j)^2 (V_A + E), with V_A
#       the within-deme variance of the breeding values at the same steps.
#   K3. Response to directional selection: one trait, G = 1, E = 1 (P = 2), sigma^2 = 20,
#       200 isolated demes of 1000 per value of kappa in (0, 0.3, 0.6), fecundity lottery,
#       sexual, infinitesimal; the environment is 0 (the optimum of the founders) at step 1
#       and D = 3 from step 2 on; seed 12301 + cell. The change of the mean breeding value
#       between the snapshots of steps 1 and 2, averaged over demes, is within 10% of
#       (1 - kappa) G D / (sigma^2 + (1 - kappa)^2 P). The adults that reproduce at step 2
#       developed at step 1, in environment 0, so canalization pulls them to 0 (their mean
#       breeding value): their phenotype is (1 - kappa) u with u = a + epsilon, the gradient
#       on it is D / (sigma^2 + (1 - kappa)^2 P) (Gaussian selection, exact), and the
#       covariance of a with the phenotype is (1 - kappa) G.
#   Tests of the package: kappa outside [0, 1), NA, wrong dimensions stop.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Results (2026-12-07): K0 to K3 passed, and so did the checks of the input. Run of
# 2026-12-07 00:50 America/Campo_Grande, 0.02 min on 8 cores; with CANALIZATION_SMOKE set
# the sizes are small and nothing is saved (K3 then has 20 demes of 200 and is not expected
# to stay within its limit).
# Choices left to the implementation: each individual keeps the share 1 - kappa and the
# shift kappa x theta of the site and step in which it developed, and its phenotype is
# computed as (1 - kappa) u + kappa theta, with u = a + plastic + epsilon, which is the
# expression of the design and gives u to the last bit when kappa = 0; with "labile" both
# are set again at each step for every individual. On survival theta is the environment of
# the site, without the deviation of the microsite (`microsite_sd`). The `plastic` of the
# snapshots and of `evolution` stays the plastic part before canalization. The output has
# `canalization` when it was given, as it has `omega_scale`, so that K0 compares the run
# with zeros to the run with NULL without that element. Where the header gives no value:
# founders at the optimum 0, r_max = 5, dispersal 0, every site full at the start
# (survival: 500 founders per site, 1000 microsites, births stop at 750, mortality 0.1);
# K0 with zeros on a 3 x 3 torus with two species and selection (sigma = 20; 3 on the
# second axis), G = 4, E = 2, plasticity 0.3 (0.1 on the second axis), dispersal 0.1, 12
# steps, seeds 12001 to 12006; K2 with the lottery; K3 with r_max = 5, one run of 200
# demes per kappa (cells 1 to 3 for kappa = 0, 0.3, 0.6) and a matrix of kappa also for
# kappa = 0.
# K0: the eight cases of helper-individuals-v0.R and the twelve of
#    helper-individuals-natal.R were identical to their fixtures once `natal_site` was
#    dropped; NULL and zeros gave identical outputs in the six cells (survival, lottery,
#    viability, with one and two traits, all with snapshots).
# K1: against the run with canalization = NULL and the same seed, the breeding values
#    (and the identifiers, sites and plastic parts) were identical and the largest
#    |z - (theta + (1 - kappa) (z0 - theta))| was 8.9e-16 in the three cells (limit 1e-10):
#    lottery, 80 000 rows; survival, 94 512 rows; viability, 80 000 rows. Every phenotype
#    of a site with kappa > 0 differed from that of the run without canalization.
# K2: steps 11 to 30, kappa = 0, 0.2, 0.5, 0.8. Mean phenotypic variance within demes
#    1.9900, 1.2815, 0.5003, 0.0807; mean V_A 0.9915, 1.0007, 0.9997, 1.0073; expected
#    (1 - kappa)^2 (V_A + 1) 1.9915, 1.2804, 0.4999, 0.0803; ratios 0.9993, 1.0008, 1.0008,
#    1.0045 (limit 3%).
# K3: mean change of the mean breeding value between the snapshots of steps 1 and 2 over
#    200 demes of 1000 (standard error among demes): kappa = 0, 0.1346 (0.0024), expected
#    0.1364, ratio 0.987; kappa = 0.3, 0.0942 (0.0022), expected 0.1001, ratio 0.941;
#    kappa = 0.6, 0.0598 (0.0021), expected 0.0591, ratio 1.012 (limit 10%). Not criteria:
#    the adults that reproduce at step 2 had a mean variance of breeding values within
#    demes of 0.981, 0.989 and 0.992 (the selection of the founders at step 1 removes a
#    little of G = 1, which the expected values do not count) and of phenotypes of 1.984,
#    0.978 and 0.319 ((1 - kappa)^2 P = 2, 0.98, 0.32).
# Checks of the input: kappa of 1, above 1, negative, NA and Inf, a matrix with the wrong
#    number of sites or fewer columns than steps, one number and a list of two matrices for
#    one axis stopped; 0.5 and zeros were accepted. The tests of the package are in
#    tests/testthat/test-individuals-canalization.R.
#
# Run from the root of the package: Rscript data-raw/validation_canalization.R
# The results are saved in data-raw/validation_canalization.rds.
#
# The run code was written with the implementation (the criteria above are what is fixed).

library(parallel)

# Settings ----
n_cores <- 8
smoke <- nzchar(Sys.getenv("CANALIZATION_SMOKE"))
out_file <- "data-raw/validation_canalization.rds"

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
size <- function(full, tiny) if (smoke) tiny else full
# the three cycles: selection on survival, and on fecundity with each kind of recruitment;
# `n` is the number of microsites of a site (on survival, half of them hold founders and
# births stop at three quarters)
modes <- list(
  survival = function(n, ...) {
    individual_control(microsites = n, capacity = 0.75 * n, snapshots = TRUE, ...)
  },
  lottery = function(n, ...) {
    individual_control(selection = "fecundity", microsites = n, snapshots = TRUE, ...)
  },
  viability = function(n, ...) {
    individual_control(selection = "fecundity", recruitment = "viability", microsites = n,
                       snapshots = TRUE, ...)
  })
founders <- function(mode, n) if (mode == "survival") n / 2 else n
# a run without `canalization` in the output, which is there only when it was given
strip <- function(sim) {
  sim <- unclass(sim)
  sim[setdiff(names(sim), "canalization")]
}

# the design of K1 and K2: 4 isolated demes of one species at the environments (-2, 0, 2, 4)
# with kappa (0, 0.2, 0.5, 0.8), no selection, G = 1, E = 1, founders at the optimum 0
deme_env <- c(-2, 0, 2, 4)
deme_kappa <- c(0, 0.2, 0.5, 0.8)
deme_run <- function(mode, n, steps, seed, plasticity, canalized) {
  ls <- landscape_implicit(4)
  ls$env <- deme_env
  traits <- data.frame(optimum = 0, sigma = Inf, r_max = 5, row.names = "sp1")
  set.seed(seed)
  simulate_individuals(
    ls, traits, matrix(founders(mode, n), 4, 1, dimnames = list(NULL, "sp1")), dispersal = 0,
    disturbance = 0, n_steps = steps, record_steps = seq_len(steps),
    evolution = evolution_control(genetic_var = 1, env_var = 1, plasticity = plasticity),
    control = modes[[mode]](n, plasticity = "developmental"),
    canalization = if (canalized) matrix(deme_kappa, 4, steps))
}

# K0: defaults unchanged ----
k0_torus <- function(mode, two, canalization, seed) {
  n <- 30
  steps <- 12
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  initial <- cbind(sp1 = (ls$env == 40) * n / 2, sp2 = (ls$env == 60) * n / 2)
  kappa <- if (canalization) matrix(0, 9, steps)
  set.seed(seed)
  if (!two) {
    return(simulate_individuals(
      ls, traits, initial, dispersal = 0.1, n_steps = steps, record_steps = c(6, 12),
      evolution = evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.3),
      control = modes[[mode]](n), canalization = kappa))
  }
  axis2 <- data.frame(optimum = c(0, 1), sigma = 3, r_max = 1, row.names = sp)
  simulate_individuals(
    ls, list(axis1 = traits, axis2 = axis2), initial, dispersal = 0.1, n_steps = steps,
    record_steps = c(6, 12), env = data.frame(axis1 = ls$env, axis2 = rep(c(0, 1, 2), 3)),
    evolution = evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2),
                                  env_var = matrix(c(2, -0.5, -0.5, 1), 2),
                                  plasticity = c(0.3, 0.1)),
    control = modes[[mode]](n), canalization = kappa)
}
k0 <- function() {
  source("tests/testthat/helper-individuals-v0.R", local = TRUE)
  source("tests/testthat/helper-individuals-natal.R", local = TRUE)
  against <- function(cases, file) {
    old <- readRDS(file)
    vapply(names(cases), function(case) {
      identical(individuals_v0_strip(cases[[case]]()), old[[case]])
    }, logical(1))
  }
  v0 <- against(individuals_v0_cases(), "tests/testthat/fixtures/individuals_v0.rds")
  pre_natal <- against(individuals_pre_natal_cases(),
                       "tests/testthat/fixtures/individuals_pre_natal.rds")
  # NULL against a matrix of zeros: the three cycles with one and two traits
  cells <- expand.grid(mode = names(modes), two = c(FALSE, TRUE), stringsAsFactors = FALSE)
  zeros <- vapply(seq_len(nrow(cells)), function(cell) {
    base <- k0_torus(cells$mode[cell], cells$two[cell], FALSE, 12000 + cell)
    zero <- k0_torus(cells$mode[cell], cells$two[cell], TRUE, 12000 + cell)
    is.null(base$canalization) && !is.null(zero$canalization) &&
      identical(strip(zero), strip(base)) && !is.null(base$individuals)
  }, logical(1))
  names(zeros) <- paste(cells$mode, ifelse(cells$two, "two", "one"), sep = "_")
  list(v0 = v0, pre_natal = pre_natal, zeros = zeros,
       pass = all(v0) && all(pre_natal) && all(zeros))
}

# K1: exact expression ----
k1_cell <- function(mode) {
  n <- switch(mode, survival = size(1000, 100), size(2000, 100))
  steps <- switch(mode, survival = size(30, 6), size(10, 4))
  seed <- c(lottery = 12101, survival = 12102, viability = 12103)[[mode]]
  plain <- deme_run(mode, n, steps, seed, 0.5, FALSE)
  canalized <- deme_run(mode, n, steps, seed, 0.5, TRUE)
  z0 <- do.call(rbind, plain$individuals)
  z1 <- do.call(rbind, canalized$individuals)
  same_rows <- nrow(z0) == nrow(z1) && identical(z0$id, z1$id) && identical(z0$site, z1$site)
  site <- match(z1$site, rownames(canalized$abundance))
  theta <- deme_env[site]
  expected <- theta + (1 - deme_kappa[site]) * (z0$phenotype - theta)
  error <- if (same_rows) max(abs(z1$phenotype - expected)) else NA_real_
  list(mode = mode, seed = seed, microsites = n, steps = steps, rows = nrow(z1),
       by_site = table(z1$site), same_rows = same_rows,
       breeding_identical = same_rows && identical(z0$breeding_value, z1$breeding_value),
       plastic_identical = same_rows && identical(z0$plastic, z1$plastic),
       max_error = error, limit = 1e-10,
       # the canalization is not trivial: the phenotypes differ where kappa > 0
       changed = same_rows && all(z1$phenotype[deme_kappa[site] > 0] !=
                                    z0$phenotype[deme_kappa[site] > 0]),
       pass = same_rows && identical(z0$breeding_value, z1$breeding_value) &&
         isTRUE(error <= 1e-10) && nrow(z1) > 0)
}

# K2: expressed variance ----
k2 <- function() {
  n <- size(5000, 300)
  steps <- size(30, 12)
  window <- if (smoke) 5:12 else 11:30
  sim <- deme_run("lottery", n, steps, 12201, 0, TRUE)
  by_step <- vapply(sim$individuals[window], function(ind) {
    c(tapply(ind$phenotype, ind$site, stats::var),
      tapply(ind$breeding_value, ind$site, stats::var))
  }, numeric(8))
  var_z <- rowMeans(by_step[1:4, , drop = FALSE])
  var_a <- rowMeans(by_step[5:8, , drop = FALSE])
  # E = 1
  expected <- (1 - deme_kappa)^2 * (var_a + 1)
  ratio <- var_z / expected
  list(seed = 12201, microsites = n, steps = range(window), kappa = deme_kappa,
       var_phenotype = var_z, var_breeding = var_a, expected = expected, ratio = ratio,
       limit = 0.03, by_step = by_step, pass = all(abs(ratio - 1) <= 0.03))
}

# K3: response to directional selection ----
k3_kappa <- c(0, 0.3, 0.6)
k3_cell <- function(cell) {
  kappa <- k3_kappa[cell]
  demes <- size(200, 20)
  n <- size(1000, 200)
  shift <- 3
  omega2 <- 20
  ls <- landscape_implicit(demes)
  ls$env <- rep(0, demes)
  traits <- data.frame(optimum = 0, sigma = sqrt(omega2), r_max = 5, row.names = "sp1")
  set.seed(12301 + cell)
  sim <- simulate_individuals(
    ls, traits, matrix(n, demes, 1, dimnames = list(NULL, "sp1")), dispersal = 0,
    disturbance = 0, n_steps = 2, record_steps = 1:2,
    # the environment is the optimum of the founders at step 1 and D from step 2 on
    env_time = cbind(rep(0, demes), rep(shift, demes)),
    evolution = evolution_control(genetic_var = 1, env_var = 1),
    control = modes$lottery(n, inheritance = "sexual"),
    canalization = matrix(kappa, demes, 2))
  mean_a <- vapply(sim$individuals, function(ind) {
    tapply(ind$breeding_value, factor(ind$site, rownames(sim$abundance)), mean)
  }, numeric(demes))
  response <- mean_a[, 2] - mean_a[, 1]
  expected <- (1 - kappa) * 1 * shift / (omega2 + (1 - kappa)^2 * 2)
  first <- sim$individuals[[1]]
  list(kappa = kappa, seed = 12301 + cell, demes = demes, per_deme = n,
       response = mean(response), se = stats::sd(response) / sqrt(demes),
       expected = expected, ratio = mean(response) / expected, limit = 0.1,
       # not criteria: the variances of the adults that reproduce at step 2, within demes
       var_breeding = mean(tapply(first$breeding_value, first$site, stats::var)),
       var_phenotype = mean(tapply(first$phenotype, first$site, stats::var)),
       pass = abs(mean(response) / expected - 1) <= 0.1)
}

# the checks of the input (tests of the package) ----
k_checks <- function() {
  half <- matrix(0.5, 4, 3)
  stops <- function(kappa) {
    ls <- landscape_implicit(4)
    ls$env <- deme_env
    traits <- data.frame(optimum = 0, sigma = 5, r_max = 5, row.names = "sp1")
    inherits(try(simulate_individuals(
      ls, traits, matrix(10, 4, 1, dimnames = list(NULL, "sp1")), n_steps = 3,
      evolution = evolution_control(genetic_var = 1),
      control = individual_control(selection = "fecundity", microsites = 10),
      canalization = kappa), silent = TRUE), "try-error")
  }
  errors <- c(one = stops(replace(half, 2, 1)), above = stops(replace(half, 2, 1.2)),
              negative = stops(replace(half, 2, -0.1)), missing = stops(replace(half, 2, NA)),
              infinite = stops(replace(half, 2, Inf)), sites = stops(half[-1, ]),
              steps = stops(half[, -1]), scalar = stops(0.5), two_axes = stops(list(half, half)))
  list(errors = errors, accepted = !stops(half) && !stops(half * 0),
       pass = all(errors) && !stops(half) && !stops(half * 0))
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()
  stamp("K0")
  res <- list(k0 = k0())
  stamp("K0", if (isTRUE(res$k0$pass)) " passed" else " FAILED")
  # the other criteria are independent runs, each with its own seed
  tasks <- c(
    stats::setNames(lapply(c("lottery", "survival", "viability"), function(mode) {
      function() k1_cell(mode)
    }), paste0("k1_", c("lottery", "survival", "viability"))),
    list(k2 = k2),
    stats::setNames(lapply(seq_along(k3_kappa), function(cell) function() k3_cell(cell)),
                    paste0("k3_kappa", k3_kappa)),
    list(checks = k_checks))
  stamp("K1 to K3: ", length(tasks), " runs on ", n_cores, " cores")
  done <- mclapply(names(tasks), function(name) {
    t1 <- Sys.time()
    out <- tryCatch(tasks[[name]](), error = function(e) list(error = conditionMessage(e),
                                                              pass = FALSE))
    out$seconds <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
    stamp(name, if (isTRUE(out$pass)) " passed" else " FAILED")
    out
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  res <- c(res, stats::setNames(done, names(tasks)))
  res$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  stamp("done in ", round(res$minutes, 2), " min")
  if (!smoke) saveRDS(res, out_file)
  # the variances by step of K2 are in the saved file
  print(lapply(res, function(r) if (is.list(r)) r[names(r) != "by_step"] else r))
  stamp("all passed: ", all(vapply(res[names(res) != "minutes"], function(r) isTRUE(r$pass),
                                   logical(1))))
}
