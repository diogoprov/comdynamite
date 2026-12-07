# Validation of `natal_site` in the snapshots of simulate_individuals() and of the helper
# loci_effects_for_G() (issue #230). All data are simulated.
#
# Background. Snapshots of the individual engine do not say which individuals are
# immigrants; `demography` only counts them. Validating statistics about gene flow (whether a
# connectivity statistic tracks the immigrant share) needs the origin of each individual.
# Building `loci$effect` that reproduces a target G0 (any matrix, not necessarily
# proportional to E or P) takes several lines of linear algebra that every user rewrites.
# Item C7 of the second IBM pilot of a study of within-pond phenotypic variance.
#
# Design (fixed with these criteria, 2026-12-07).
#   natal_site: a column of every snapshot data frame, added after the existing columns: the
#     site of the mother when the individual was born (on survival, the site of the
#     microsite of the mother; on fecundity, her site at reproduction, before dispersal).
#     Founders have their own site. No random draw is added or moved, so every other element
#     of the output is unchanged.
#   loci_effects_for_G(G0, n_loci, frequency = 0.5): exported; returns the matrix of effects
#     (n_loci x traits, a vector for one trait) such that 2 sum_l p (1 - p) e_l e_l' = G0 at
#     founder frequency p, for `loci = list(n = n_loci, effect = <it>, frequency = p, ...)` of
#     evolution_control(). Construction: Q R, with R = chol(G0 / (2 p (1 - p))) and Q an
#     n_loci x traits matrix with orthonormal columns orthogonal to the vector of ones (so
#     that the effects of each trait sum to 0), built deterministically (no random draw).
#     Stops when G0 is not a symmetric positive definite matrix (a positive number for one
#     trait), when n_loci <= number of traits, or when frequency is not in (0, 1).
#
# Criteria, fixed and committed before implementing and running (2026-12-07):
#   L0. Unchanged otherwise: the cases of tests/testthat/helper-individuals-v0.R and
#       tests/testthat/helper-individuals-natal.R against their fixtures are identical() once
#       the column `natal_site` is dropped from the snapshots.
#   L1. Immigrants. Both life cycles (survival; fecundity with lottery and with viability),
#       one and two traits, 9 sites on a torus, dispersal 0.1, disturbance 0, every step
#       recorded with snapshots, 30 steps, seed 10101 + case. At every step, the number of
#       individuals born in that step (on fecundity, all recruits; on survival, identifiers
#       not present in the previous snapshot) whose natal_site differs from site equals the
#       `immigrants` of `demography` at that step. Criterion: equality at every step.
#   L2. No dispersal: with dispersal 0, natal_site equals site for every individual of every
#       snapshot, in all cycles. Criterion: identical().
#   L3. Founders: in a survival run with snapshots from step 1, every founder still alive
#       (identifiers 1 to the number of founders) has natal_site equal to its site.
#   L4. The helper, exactly: for G0 drawn as Wishart matrices of dimension q = 1 to 6 (seed
#       10401), n_loci in {q + 1, 20, 100} and frequency in {0.5, 0.2}:
#       max |2 sum_l p (1 - p) e_l e_l' - G0| / max(diag(G0)) <= 1e-10 and the column sums of
#       the effects are within 1e-10 of 0. Errors as in the design.
#   L5. The helper in a simulation: G0 = [1, 0.6, -0.3; 0.6, 2, 0.4; -0.3, 0.4, 1.5], 20 loci,
#       frequency 0.5, fecundity, clonal inheritance, no selection, no mutation, 50 isolated
#       demes of 2000, one step, seed 10501. The covariance of the breeding values within each
#       deme in the snapshot of step 1, averaged over demes, is within 0.05 of G0 on the
#       scale |V_ij - G0_ij| / sqrt(G0_ii G0_jj), for every i, j.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Results (2026-12-07): L0 to L5 passed. Run of 2026-12-07 00:36 America/Campo_Grande, 0.02
# min on 8 cores; with NATAL_SITE_SMOKE set the sizes are small and nothing is saved (L5
# then has 5 demes of 200 and is not expected to stay within its limit).
# Choices left to the implementation: the column is written by the recorder after the
# columns of realised fitness; `natal_site` is kept per microsite on survival and per
# individual on fecundity, only with snapshots. The columns of Q of the helper are the
# cosines of the discrete cosine transform, Q[l, j] = sqrt(2 / n) cos(pi (l - 1/2) j / n),
# j = 1 to the number of traits; the Cholesky factor is taken of G0 and divided by
# sqrt(2 p (1 - p)), and a G0 that is singular to rounding is refused by the rank of the
# pivoted factor. Where the header gives no value: L1 to L3 on a 3 x 3 torus with two
# species, 100 founders per site (survival: 200 microsites, capacity 150), G = 4, E = 2,
# sigma = 20 (3 on the second axis), r_max 5; cases of L1 numbered 1 to 6 (survival,
# lottery, viability with one trait, then with two; seeds 10102 to 10107), seeds 10202 to
# 10207 (L2) and 10301 (L3, one trait, dispersal 0.1); Wishart matrices of L4 with q + 2
# degrees of freedom and the identity as scale; L5 with sigma = Inf on the three axes.
# L0: the eight cases of helper-individuals-v0.R and the twelve of
#    helper-individuals-natal.R were identical to their fixtures once `natal_site` was
#    dropped; the column was in the snapshots of the 14 cases that have them.
# L1: recruits with natal_site different from site equalled `immigrants` at each of the 30
#    steps in the six cells: survival, one trait, 519 of 5266 recruits; lottery, 2782 of
#    27 000; viability, 2346 of 27 000; survival, two traits, 865 of 8695; lottery, 2701
#    of 27 000; viability, 2266 of 27 000.
# L2: natal_site was identical to site in the 30 snapshots of the six cells (42 585 and
#    43 750 rows on survival, 27 000 in each of the four on fecundity).
# L3: the founders alive (806 of 900 at step 1, 34 at step 30) had natal_site equal to
#    their site in the 30 snapshots. Not a criterion: 2377 rows of individuals born in the
#    run were outside their natal site.
# L4: over the 36 combinations (q = 1 to 6, n_loci q + 1, 20 and 100, frequency 0.5 and
#    0.2) the largest error was 7.8e-16 and the largest absolute sum of the effects of a
#    trait 8.7e-15 (limits 1e-10). The twelve calls that must stop stopped: G0 not
#    symmetric, not positive definite, singular, 0 and negative for one trait; n_loci equal
#    to and smaller than the number of traits (also 1 locus for one trait); frequency 0, 1,
#    1.5 and -0.1. Two calls with the same arguments gave identical effects.
# L5: 50 demes of 2000 recruits, all in their natal site. Mean covariance within demes:
#    [1.0081, 0.6026, -0.3040; 0.6026, 2.0123, 0.4092; -0.3040, 0.4092, 1.5094]; the largest
#    departure on the scale of the criterion was 0.0081 (limit 0.05).
# Note on the helper with one trait: it returns the vector of the design, but `loci` of
# evolution_control() takes one number as `effect` for one trait (the same for every
# locus), and a matrix of effects needs a niche of several axes; the vector cannot be
# passed to a simulation with one trait as the engine stands.
#
# Amendment (2026-12-07, after the results above, before the PR). For one trait,
# loci_effects_for_G() returned a vector of n_loci effects, which `loci` of
# evolution_control() does not take for one trait (one effect, the same at every locus). It
# now returns that one effect, sqrt(G0 / (2 p (1 - p) n_loci)). In L4 the cases with q = 1
# then check 2 n p (1 - p) e^2 = G0, and the criterion on the column sums applies to q >= 2
# only (a sum of n equal effects cannot be 0). No other criterion changes. Rerun the same
# day: L0 to L5 passed again (L4 max error 1.9e-15, max column sum 8.7e-15, q >= 2).
#
# Run from the root of the package: Rscript data-raw/validation_natal_site.R
# The results are saved in data-raw/validation_natal_site.rds.
#
# The run code was written with the implementation (the criteria above are what is fixed).

library(parallel)

# Settings ----
n_cores <- 8
smoke <- nzchar(Sys.getenv("NATAL_SITE_SMOKE"))
out_file <- "data-raw/validation_natal_site.rds"

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
size <- function(full, tiny) if (smoke) tiny else full
# the three cycles: selection on survival, and on fecundity with each kind of recruitment
modes <- list(
  survival = function(n, ...) {
    individual_control(microsites = 2 * n, capacity = 1.5 * n, snapshots = TRUE, ...)
  },
  lottery = function(n, ...) {
    individual_control(selection = "fecundity", microsites = n, snapshots = TRUE, ...)
  },
  viability = function(n, ...) {
    individual_control(selection = "fecundity", recruitment = "viability", microsites = n,
                       snapshots = TRUE, ...)
  })
# the cells of L1 and L2: the three cycles with one and two traits; the case number of the
# seed of L1 is the row
cells <- expand.grid(mode = names(modes), two = c(FALSE, TRUE), stringsAsFactors = FALSE)
cell_names <- paste(cells$mode, ifelse(cells$two, "two", "one"), sep = "_")
# 9 sites on a torus, two species, every step recorded with snapshots, no disturbance
torus_n <- size(100, 20)
torus_steps <- size(30, 8)
torus_founders <- 9 * torus_n
torus_run <- function(mode, two, dispersal, seed) {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  initial <- cbind(sp1 = (ls$env == 40) * torus_n, sp2 = (ls$env == 60) * torus_n)
  control <- modes[[mode]](torus_n)
  set.seed(seed)
  if (!two) {
    return(simulate_individuals(
      ls, traits, initial, dispersal = dispersal, disturbance = 0, n_steps = torus_steps,
      record_steps = seq_len(torus_steps),
      evolution = evolution_control(genetic_var = 4, env_var = 2), control = control))
  }
  axis2 <- data.frame(optimum = c(0, 1), sigma = 3, r_max = 1, row.names = sp)
  simulate_individuals(
    ls, list(axis1 = traits, axis2 = axis2), initial, dispersal = dispersal, disturbance = 0,
    n_steps = torus_steps, record_steps = seq_len(torus_steps),
    env = data.frame(axis1 = ls$env, axis2 = rep(c(0, 1, 2), 3)),
    evolution = evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2),
                                  env_var = matrix(c(2, -0.5, -0.5, 1), 2)),
    control = control)
}

# L0: unchanged otherwise ----
l0 <- function() {
  source("tests/testthat/helper-individuals-v0.R", local = TRUE)
  source("tests/testthat/helper-individuals-natal.R", local = TRUE)
  against <- function(cases, file) {
    old <- readRDS(file)
    out <- lapply(names(cases), function(case) {
      sim <- cases[[case]]()
      # the comparison drops `natal_site` (individuals_v0_strip()); the column is there
      # in the cases with snapshots
      c(same = identical(individuals_v0_strip(sim), old[[case]]),
        snapshots = !is.null(sim$individuals),
        column = !is.null(sim$individuals) &&
          all(vapply(sim$individuals, function(ind) "natal_site" %in% names(ind),
                     logical(1))))
    })
    do.call(rbind, stats::setNames(out, names(cases)))
  }
  v0 <- against(individuals_v0_cases(), "tests/testthat/fixtures/individuals_v0.rds")
  pre_natal <- against(individuals_pre_natal_cases(),
                       "tests/testthat/fixtures/individuals_pre_natal.rds")
  both <- rbind(v0, pre_natal)
  list(v0 = v0, pre_natal = pre_natal, with_column = sum(both[, "column"]),
       pass = all(both[, "same"]) && identical(both[, "snapshots"], both[, "column"]))
}

# L1: immigrants ----
l1_cell <- function(cell) {
  mode <- cells$mode[cell]
  sim <- torus_run(mode, cells$two[cell], 0.1, 10101 + cell)
  by_step <- vapply(seq_len(torus_steps), function(step) {
    ind <- sim$individuals[[step]]
    # born in the step: on fecundity every individual of the snapshot; on survival, the
    # identifiers that the previous snapshot (the founders before step 1) does not have
    if (mode == "survival") {
      before <- if (step == 1L) seq_len(torus_founders) else sim$individuals[[step - 1L]]$id
      ind <- ind[!ind$id %in% before, ]
    }
    c(born = nrow(ind), foreign = sum(ind$natal_site != ind$site),
      immigrants = sim$demography[[step, "immigrants"]],
      recruits = sim$demography[[step, "recruits"]])
  }, numeric(4))
  list(mode = mode, two = cells$two[cell], seed = 10101 + cell, steps = torus_steps,
       born = sum(by_step["born", ]), recruits = sum(by_step["recruits", ]),
       foreign = sum(by_step["foreign", ]), immigrants = sum(by_step["immigrants", ]),
       steps_equal = sum(by_step["foreign", ] == by_step["immigrants", ]),
       by_step = by_step,
       pass = identical(by_step["foreign", ], by_step["immigrants", ]) &&
         sum(by_step["immigrants", ]) > 0)
}

# L2: no dispersal ----
l2_cell <- function(cell) {
  mode <- cells$mode[cell]
  sim <- torus_run(mode, cells$two[cell], 0, 10201 + cell)
  same <- vapply(sim$individuals, function(ind) identical(ind$natal_site, ind$site),
                 logical(1))
  list(mode = mode, two = cells$two[cell], seed = 10201 + cell, snapshots = length(same),
       individuals = sum(vapply(sim$individuals, nrow, integer(1))),
       same = sum(same), pass = all(same) && all(vapply(sim$individuals, nrow, integer(1)) > 0))
}

# L3: founders ----
l3 <- function() {
  sim <- torus_run("survival", FALSE, 0.1, 10301)
  by_step <- vapply(sim$individuals, function(ind) {
    founders <- ind[ind$id <= torus_founders, ]
    c(founders = nrow(founders), same = identical(founders$natal_site, founders$site),
      # not a criterion: the others, born in the run, are not all in their natal site
      others_foreign = sum(ind$natal_site != ind$site & ind$id > torus_founders))
  }, numeric(3))
  list(seed = 10301, founders_start = torus_founders, founders = by_step["founders", ],
       same = sum(by_step["same", ]), others_foreign = by_step["others_foreign", ],
       pass = all(by_step["same", ] == 1) && by_step[["founders", 1]] > 0)
}

# L4: the helper, exactly ----
l4 <- function() {
  set.seed(10401)
  grid <- do.call(rbind, lapply(1:6, function(q) {
    # a Wishart matrix with q + 2 degrees of freedom and the identity as scale
    G0 <- stats::rWishart(1, q + 2, diag(q))[, , 1]
    cases <- expand.grid(n_loci = c(q + 1, 20, 100), frequency = c(0.5, 0.2))
    cases$q <- q
    cases$error <- cases$sums <- NA_real_
    for (i in seq_len(nrow(cases))) {
      p <- cases$frequency[i]
      effect <- loci_effects_for_G(if (q == 1) as.numeric(G0) else G0, cases$n_loci[i], p)
      # one trait (amendment of 2026-12-07): one effect, the same at every locus, and no
      # sum to check
      effect <- if (q == 1) matrix(effect, cases$n_loci[i], 1) else matrix(effect, ncol = q)
      got <- 2 * p * (1 - p) * crossprod(effect)
      cases$error[i] <- max(abs(got - G0)) / max(diag(as.matrix(G0)))
      cases$sums[i] <- if (q == 1) 0 else max(abs(colSums(effect)))
    }
    cases
  }))
  stops <- function(...) inherits(try(loci_effects_for_G(...), silent = TRUE), "try-error")
  G0 <- matrix(c(1, 0.6, 0.6, 2), 2)
  errors <- c(
    not_symmetric = stops(matrix(c(1, 0.5, 0.2, 1), 2), 10),
    not_positive_definite = stops(matrix(c(1, 2, 2, 1), 2), 10),
    singular = stops(matrix(1, 2, 2), 10),
    not_positive_one_trait = stops(0, 10), negative_one_trait = stops(-1, 10),
    loci_equal_traits = stops(G0, 2), loci_fewer_than_traits = stops(G0, 1),
    loci_equal_one_trait = stops(1, 1),
    frequency_0 = stops(G0, 10, 0), frequency_1 = stops(G0, 10, 1),
    frequency_above_1 = stops(G0, 10, 1.5), frequency_negative = stops(G0, 10, -0.1))
  list(grid = grid, max_error = max(grid$error), max_sums = max(grid$sums),
       deterministic = identical(loci_effects_for_G(G0, 20), loci_effects_for_G(G0, 20)),
       errors = errors,
       pass = all(grid$error <= 1e-10) && all(grid$sums <= 1e-10) && all(errors))
}

# L5: the helper in a simulation ----
l5 <- function() {
  G0 <- matrix(c(1, 0.6, -0.3, 0.6, 2, 0.4, -0.3, 0.4, 1.5), 3)
  demes <- size(50, 5)
  n <- size(2000, 200)
  axes <- c("t1", "t2", "t3")
  ls <- landscape_implicit(demes)
  # no selection: an infinite breadth on every axis
  sp <- data.frame(optimum = 0, sigma = Inf, r_max = 5, row.names = "sp1")
  set.seed(10501)
  sim <- simulate_individuals(
    ls, stats::setNames(list(sp, sp, sp), axes), matrix(n, demes, 1, dimnames = list(NULL, "sp1")),
    dispersal = 0, disturbance = 0, n_steps = 1, record_steps = 1,
    env = as.data.frame(matrix(0, demes, 3, dimnames = list(NULL, axes))),
    evolution = evolution_control(loci = list(
      n = 20, effect = loci_effects_for_G(G0, 20, 0.5), mutation = 0, frequency = 0.5)),
    control = individual_control(selection = "fecundity", inheritance = "clonal",
                                 microsites = n, snapshots = TRUE))
  ind <- sim$individuals[[1]]
  by_deme <- lapply(split(ind[paste0("breeding_value_", axes)], ind$site), stats::cov)
  v <- unname(Reduce(`+`, by_deme) / length(by_deme))
  departure <- abs(v - G0) / sqrt(outer(diag(G0), diag(G0)))
  list(seed = 10501, demes = length(by_deme), per_deme = range(table(ind$site)),
       isolated = identical(ind$natal_site, ind$site), G0 = G0, covariance = v,
       departure = departure, max_departure = max(departure), limit = 0.05,
       pass = all(departure <= 0.05) && length(by_deme) == demes)
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()
  stamp("L0")
  res <- list(l0 = l0())
  stamp("L0", if (isTRUE(res$l0$pass)) " passed" else " FAILED")
  # the other criteria are independent runs, each with its own seed
  per_cell <- function(f, prefix) {
    stats::setNames(lapply(seq_len(nrow(cells)), function(cell) function() f(cell)),
                    paste0(prefix, "_", cell_names))
  }
  tasks <- c(per_cell(l1_cell, "l1"), per_cell(l2_cell, "l2"), list(l3 = l3, l4 = l4, l5 = l5))
  stamp("L1 to L5: ", length(tasks), " runs on ", n_cores, " cores")
  done <- mclapply(names(tasks), function(name) {
    out <- tryCatch(tasks[[name]](), error = function(e) list(error = conditionMessage(e),
                                                              pass = FALSE))
    stamp(name, if (isTRUE(out$pass)) " passed" else " FAILED")
    out
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  res <- c(res, stats::setNames(done, names(tasks)))
  res$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  stamp("done in ", round(res$minutes, 2), " min")
  if (!smoke) saveRDS(res, out_file)
  # the tables by step of L1 are in the saved file
  print(lapply(res, function(r) if (is.list(r)) r[names(r) != "by_step"] else r))
  stamp("all passed: ", all(vapply(res[names(res) != "minutes"], function(r) isTRUE(r$pass),
                                   logical(1))))
}
