# Validation of dispersal_lineages() with the other options of the engines (criterion E3 of
# the article "Experimental functions and how they become stable"). All data are simulated.
#
# Background. dispersal_lineages() splits each species into clonal lineages that differ only
# in dispersal propensity; the engines receive the lineages as their "species". The function
# is right only if the lineages of a species behave as one species in everything but
# dispersal. An audit of the code at 68bf0d52 (2026-12-20, read only) ran the whole species
# against the sum of its lineages with every lineage at the same propensity. The two agree
# to rounding in deterministic runs with Beverton-Holt and Ricker growth, consumers and
# handling times, habitat selection, the mean-field lottery, dormancy, `pool_from`, kernels,
# `disp_matrix`, `dispersal_time`, `dispersal_site`, growth rates that change in time and
# disturbance with sensitivity 1, and in distribution in runs with random draws, including
# simulate_individuals(). Five cases ran without an error and were wrong:
#   1. `interference` of trophic_control(): the term c_i N_i of the functional response took
#      the abundance of the lineage, not that of the species.
#   2. `extirpation`, and `disturbance` with `disturbance_sensitivity` below 1: one draw per
#      column of the engine, so the lineages of a species in a site were lost independently.
#   3. Seeds (`seed_steps` and `seed_mean`, and the start without `initial`): every lineage
#      received `seed_mean`, so a species with L lineages received L times its seeds.
#   4. `threshold` of trophic_control(): applied to each lineage, not to the species.
#   5. simulate_evolving_metacommunity() without `evolution`: the lineages of a species
#      competed with `inter_max`, not with the coefficient of the species on itself, and
#      speciated as separate species.
# This script fixes the model of each fix and the criteria that the lineages must meet with
# every option. With them, criterion E3 of dispersal_lineages() is met except for refusals
# that are design decisions (listed below).
#
# Model of the fixes (decisions of the user, 2026-12-20).
#   Map. dispersal_lineages() records the species of each lineage in the inputs it returns,
#   and mc_dynamics() reads it. With N_is = sum of N_il over the lineages l of species s in
#   site i:
#   Interference. The denominator of the functional response of lineage l is
#   1 + sum_j a_lj h_lj N_ij + c_s(l) N_i,s(l): the consumers of its whole species interfere.
#   Losses. `extirpation` and `disturbance` with a sensitivity below 1 take one draw per
#   species and site: the lineages of a species in a site are lost together.
#   Threshold. A population is set to 0 when N_is < threshold: all the lineages of the
#   species in the site, or none.
#   Seeds. `seed_mean` is the mean of the species: dispersal_lineages() takes `seed_mean`
#   and returns it divided by the number of lineages of each species, for `seed_mean` of the
#   engine, so that the species receives its seeds once. mc_dynamics() stops when it is
#   given lineages and seeds with a `seed_mean` that does not come from
#   dispersal_lineages().
#   Evolving engine. simulate_evolving_metacommunity() stops with lineages, with or without
#   `evolution`: its competition comes from the separation times of the species and the
#   lineages would speciate.
#
# Design (values chosen with the probes of the audit and with short runs of this script on
# the code before the fixes, where the parts that involve a fix fail: the interference of
# L1 and L2, L7, L8, L9 and two refusals of L11).
#   Two modules, in 4 sites, 3 lineages per species.
#   R-N (a resource and its consumer): attack of N on R 0.5, efficiency 0.1, mortality of N
#     0.2, alpha of R on R 0.2, r of R exp(c(2, 2, 1, 1)) by site and 1 for N, start
#     R = c(3, 4, 5, 6), N = c(1, 2, 1, 2).
#   A-B-N (two competitors and their consumer): attack of N on A 0.05 and on B 0.02,
#     efficiency 0.5, mortality of N 0.2, alpha among A and B
#     matrix(c(0.02, 0.01, 0.01, 0.025), 2), r of A c(3, 2.5, 2, 1.5), of B c(1.5, 2, 2.5, 3)
#     and 1 for N, start A = c(10, 12, 8, 6), B = c(5, 9, 11, 7), N = c(2, 3, 1, 2).
#   "Whole" is the run with the species; "split" is the run with the inputs expanded by
#   dispersal_lineages() and its total is the sum of the lineages of each species.
#   Equal propensities: the lineages are built with propensities 0.1, 0.2 and 0.4 (which
#   only name them) and the engine receives `dispersal = 0.2` for all, in both runs.
#   Deterministic runs: trophic_control(deterministic = TRUE, threshold = 0), no seeds
#   (seed_steps = numeric(0)), 200 steps unless stated.
#   Relative difference of a run: max over site x species of |split - whole| / whole in the
#   cells where whole >= 1e-6; in the other cells |split - whole| must be below the same
#   tolerance in absolute value (fixed now, for every criterion that compares totals).
#   Unequal frequencies: the start of the three lineages of each species is multiplied by
#   0.5, 1 and 1.5, so that their frequencies are 1/6, 1/3 and 1/2 in every site.
#   Options of L1: BH (the settings above); ricker (basal = "ricker"); handling 0.1;
#   interference 0.3 for N; disperser_survival 0.7; disp_matrix (`dm` below, rows sum to 1);
#   kernels (dm and its transpose with rows scaled to 1, alternating by step);
#   dispersal_time rep(c(1, 0.5)); dispersal_site with one multiplier per site,
#   seq(0.5, 2, length.out = 4); r as a function of the step, r * (1 + 0.3 * sin(step));
#   disturbance 0.1 (sensitivity 1; the same seed in both runs); dormancy
#   dormancy_control(0.6, 0.8); pool_from (site 4 opens to the first species at step 10 and
#   site 3 to the consumer at step 20, and their start there is 0).
#   Lottery: 40, 50, 60 and 70 microsites in the four sites, mortality of the adults 0.3,
#   and in R-N an attack of N on R of 0.05. Two reasons, both found with the probes before
#   these criteria were fixed, and neither is about lineages. (i) With the attack of 0.5 the
#   consumer takes R below the smallest double (R is exactly 0 in a site and returns from
#   subnormal numbers), where relative precision is lost. (ii) Sites whose microsites are
#   all taken offer a consumer the same food when they have the same number of microsites,
#   so that its rates in them are equal and the strict comparison of habitat selection is
#   decided by rounding, in the whole run as in the split one (the caveat on equal starts
#   of the help page, arising during the run). One step from the same state then differs
#   between whole and split by the direction of the flow between two tied sites. The run
#   with 50 microsites in every site is reported next to L4 (not a criterion).
#   Runs with random draws (L6, L7, L8 b): the common design at 30 times its abundances, so
#   that the start is a whole number per lineage and the totals are not a few individuals:
#   the start and the microsites times 30, and alpha, attack and interference divided by
#   30, which leaves the expected dynamics as they were; 30 steps, 1000 replicates;
#   replicate i of the whole run has seed s + i and that of the split run s + 100000 + i
#   (the runs draw different numbers of random values, so a shared seed would not pair
#   them). Statistic: the total of each
#   species over the sites at the end; z = (mean_split - mean_whole) /
#   sqrt(var_split / n + var_whole / n) and the ratio var_split / var_whole. Degenerate
#   totals (fixed now, after the probes): when the species is absent at the end in more than
#   half of the replicates of either run, or its total has a coefficient of variation below
#   0.01 in both runs (all the microsites taken), the ratio of two variances near 0 says
#   nothing: the species is then tested by |z| alone, and with variance 0 in both runs it
#   passes when the means are equal. These cases are marked in the results.
#   Individuals (L10), after the probes: 3 species (optima 20, 50 and 80, sigma 30, r_max 4,
#   a coalescent tree), landscape_implicit(4), alpha 0.02 within and 0.01 among species,
#   start c(9, 6, 12) per site, dispersal 0.2, 30 steps; `selection` "survival" with
#   individual_control(microsites = 60, capacity = 40) and "fecundity" with
#   individual_control(selection = "fecundity", microsites = 60).
#   Tolerances: tol_exact = 1e-10; tol_step = 1e-12 (one step); |z| < 3 and variance ratio
#   in [0.8, 1.25].
#   Seeds: 60101 (L1), 60201 (L2), 60301 (L3), 60401 (L4), 60601 (L6), 60701 (L7),
#   60801 (L8), 60901 (L9), 61001 (L10), 61201 (L12); L5 and L11 draw nothing.
#
# Criteria, fixed and committed before implementing and running (2026-12-20):
#   L1. Exact equivalence. Equal propensities, deterministic, 200 steps, both modules, each
#       option of the list above: the relative difference between split and whole is below
#       tol_exact in all of them.
#   L2. Shared fitness. As L1 with unequal frequencies at the start: at the end, the
#       frequency of each lineage in its species, in each site where the species is
#       present, is within tol_exact of its value at the start (1/6, 1/3, 1/2), in every
#       option and both modules.
#   L3. Habitat selection. L1 and L2 with dispersal_rule = "habitat_selection" and each of
#       BH, ricker, dormancy, pool_from, disp_matrix and disperser_survival 0.9; same
#       tolerances.
#   L4. Mean-field lottery. L1 and L2 with recruitment = "lottery", with the consumer and
#       without it (attack 0), passive dispersal and habitat selection, at 1, 5 and 200
#       steps, both modules; same tolerances (the restriction to cells with 1e-6 or more is
#       that of the definition above).
#   L5. Different propensities. One step, deterministic, propensities 0.1, 0.2 and 0.4 with
#       equal frequencies: the total equals the whole species with dispersal 0.7 / 3 (the
#       mean propensity), with passive dispersal and with habitat selection, both modules;
#       relative difference below tol_step.
#   L6. Random draws. Equal propensities, each of: BH with Poisson reproduction (an
#       implicit landscape, where the emigrants are placed by a multinomial draw whatever
#       `immigration`); disp_matrix `dm` with immigration "poisson"; `dm` with immigration
#       "multinomial"; lottery with draws; dormancy dormancy_control(0.6, 0.8);
#       disperser_survival 0.7; both modules: |z| < 3 and variance ratio in [0.8, 1.25] for
#       every species.
#   L7. Losses by species (after the fix). (a) The design of L6 (its first option) with
#       extirpation = 0.05, and with disturbance = 0.1 and disturbance_sensitivity = 0.5:
#       the tolerances of L6. (b) Deterministic expected values with the same two settings,
#       200 replicates of 30 steps recorded at every step: in every site, step and species
#       the lineages are all 0 or all above 0 (lost together in 100% of the events), and
#       there is at least one loss. (c) In the runs of (b), whole and split with the same
#       seed take the same draws (one per species and site): relative difference below
#       tol_exact in every replicate.
#   L8. Seeds (after the fix). (a) Deterministic, seed_steps = c(5, 10), seed_mean = 0.5 of
#       the species (split: `seed_mean` from dispersal_lineages()), 60 steps, both modules:
#       relative difference below tol_exact. (b) The start without `initial` and the seeds
#       of steps 5 and 10 with random draws, BH, seed_mean = 30: the tolerances of L6.
#   L9. Threshold. threshold = 0.5, deterministic, both modules, 200 steps and also 1 step:
#       relative difference below tol_exact. The start has lineages below 0.5 whose species
#       is above it (N in sites 1 and 3 of R-N: 1 / 3 per lineage), reported.
#   L10. Individuals. simulate_individuals() with "survival" and with "fecundity", equal
#       propensities, 500 replicates: the tolerances of L6 for every species; and with the
#       propensities of the lineages, the frequencies of summary() sum to 1 in every species
#       and group of sites, within tol_step.
#   L11. Refusals. Each of these stops with an informative error and is in the help page of
#       dispersal_lineages(): `evolution` in simulate_metacommunity(), mc_dynamics(),
#       simulate_individuals() and simulate_evolving_metacommunity(); habitat selection
#       without `deterministic = TRUE`; `dormancy` with a lottery; a start that is not a
#       whole number per lineage in a run with random draws; lineages in
#       simulate_evolving_metacommunity() without `evolution`; seeds with lineages and a
#       `seed_mean` that does not come from dispersal_lineages().
#   L12. Neutrality. Propensities 0, 0.2 and 0.4, disperser_survival = 1, passive dispersal,
#       four identical sites (r and start of site 1 of each module) with constant r,
#       deterministic: the frequency of each lineage in its species over all sites is within
#       tol_exact of 1 / 3 after 100, 300 and 500 steps, both modules.
#   L13. Package. Unit tests for each fix and for L1 (short), L5, L8, L9 and L11; every new
#       line covered; results without lineages unchanged (the tests that existed pass, and
#       R0 of data-raw/replication_mcpeek2024.R stays at 8.4e-14); help, NEWS and roadmap.
#
# Refusals that stay, by design: `evolution` with lineages in every engine (each lineage
# would evolve its own trait); habitat selection without `deterministic = TRUE`; `dormancy`
# with a lottery; a start that is not a whole number per lineage in runs with random draws;
# lineages in simulate_evolving_metacommunity().
# Not covered: lineages that differ in anything but dispersal; mutation among lineages;
# habitat selection in L12 (with equal sites its strict comparison is decided by rounding,
# the caveat in the help page); simulate_individuals() beyond its two modes of selection.
# Declared before the run: L6, L7 (a), L8 (b) and L10 are 51 tests of |z| < 3 and as many
# variance ratios, so that at least one failure by chance has a probability of the order
# of 0.15 even if the code is right; a failure is reported as a failure, with a rerun under
# other seeds reported next to it and not in its place.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Reference: McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The evolution of
# passive dispersal versus habitat selection have differing emergent consequences in
# metacommunities. Philosophical Transactions of the Royal Society B, 379, 20230126.
# doi:10.1098/rstb.2023.0126
#
# Run from the root of the package: Rscript data-raw/validation_lineages_e3.R
# The results are saved in data-raw/validation_lineages_e3.rds.

# ⚙️ Settings ----
# =================================================================================================
m <- 4                    # sites
props <- c(0.1, 0.2, 0.4) # propensities of the lineages (names only when dispersal is equal)
d_equal <- 0.2            # dispersal of every lineage in the runs with equal propensities
n_exact <- 200            # steps of the deterministic runs
n_draws <- 30             # steps of the runs with random draws
scale_draws <- 30         # runs with random draws: abundances times this
n_rep <- 1000             # replicates of L6, L7 (a), L8 (b)
n_rep_ibm <- 500          # replicates of L10
n_rep_loss <- 200         # replicates of L7 (b), (c)
microsites <- c(40, 50, 60, 70) # lottery: microsites of each site
attack_lottery_rn <- 0.05 # lottery: attack of N on R in the module R-N
mortality_lottery <- 0.3  # lottery: mortality of the adults
tol_exact <- 1e-10        # deterministic runs
tol_step <- 1e-12         # one step
floor_rel <- 1e-6         # cells below this are compared in absolute value
z_max <- 3                # runs with random draws: |z| of the means
ratio_range <- c(0.8, 1.25) # runs with random draws: ratio of the variances
seed_l1 <- 60101
seed_l2 <- 60201
seed_l3 <- 60301
seed_l4 <- 60401
seed_l6 <- 60601
seed_l7 <- 60701
seed_l8 <- 60801
seed_l9 <- 60901
seed_l10 <- 61001
seed_l12 <- 61201

devtools::load_all(quiet = TRUE)
options(comdynamite.cite = FALSE)
stamp <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
}

# 🧩 Modules and helpers ----
# =================================================================================================
sq <- function(sp) matrix(0, length(sp), length(sp), dimnames = list(sp, sp))
mod_rn <- local({
  sp <- c("R", "N")
  a <- sq(sp)
  a["N", "R"] <- 0.5
  alpha <- sq(sp)
  alpha["R", "R"] <- 0.2
  pf <- cbind(R = c(1, 1, 1, 10), N = c(1, 1, 20, 1))
  list(sp = sp, attack = a, alpha = alpha, r = cbind(R = exp(c(2, 2, 1, 1)), N = 1),
       initial = cbind(R = c(3, 4, 5, 6), N = c(1, 2, 1, 2)), efficiency = 0.1,
       mortality = 0.2, interference = c(R = 0, N = 0.3), pool_from = pf)
})
mod_abn <- local({
  sp <- c("A", "B", "N")
  a <- sq(sp)
  a["N", c("A", "B")] <- c(0.05, 0.02)
  alpha <- sq(sp)
  alpha[1:2, 1:2] <- c(0.02, 0.01, 0.01, 0.025)
  pf <- cbind(A = c(1, 1, 1, 10), B = 1, N = c(1, 1, 20, 1))
  list(sp = sp, attack = a, alpha = alpha,
       r = cbind(A = c(3, 2.5, 2, 1.5), B = c(1.5, 2, 2.5, 3), N = 1),
       initial = cbind(A = c(10, 12, 8, 6), B = c(5, 9, 11, 7), N = c(2, 3, 1, 2)),
       efficiency = 0.5, mortality = 0.2, interference = c(A = 0, B = 0, N = 0.3),
       pool_from = pf)
})
modules <- list("R-N" = mod_rn, "A-B-N" = mod_abn)
dm <- matrix(c(0, .6, .3, .1, .5, 0, .25, .25, .2, .2, 0, .6, .1, .1, .8, 0), m, byrow = TRUE)
dm2 <- t(dm) / rowSums(t(dm))

# the inputs of one run: the species (`split = FALSE`) or their lineages; `set` names what
# changes in the module (lottery, no_consumer, pool, times, unequal, seed_mean, props)
inputs <- function(mod, split, set = list()) {
  if (isTRUE(set$lottery) && "R" %in% mod$sp) mod$attack["N", "R"] <- attack_lottery_rn
  if (isTRUE(set$no_consumer)) mod$attack[] <- 0
  if (!is.null(set$times)) {
    mod$initial <- mod$initial * set$times
    for (part in c("alpha", "attack", "interference")) mod[[part]] <- mod[[part]] / set$times
  }
  if (isTRUE(set$pool)) mod$initial[mod$pool_from > 1] <- 0
  if (!split) {
    mod$species <- mod$sp
    mod$seed_mean <- set$seed_mean
    return(mod)
  }
  args <- list(mod$sp, if (is.null(set$props)) props else set$props, alpha = mod$alpha,
               attack = mod$attack, r = mod$r, initial = mod$initial,
               interference = mod$interference)
  if (!is.null(set$seed_mean)) args$seed_mean <- set$seed_mean
  lin <- do.call(dispersal_lineages, args)
  idx <- match(lin$lineages$species, mod$sp)
  x <- lin[c("species", "attack", "alpha", "r", "initial", "interference", "seed_mean")]
  x <- x[!vapply(x, is.null, logical(1))]
  if (isTRUE(set$unequal)) {
    w <- stats::ave(idx, idx, FUN = function(i) c(0.5, 1, 1.5)[seq_along(i)])
    x$initial <- sweep(x$initial, 2, w, "*")
  }
  # arguments of the engine with one column per species are expanded here by hand
  x$pool_from <- mod$pool_from[, idx, drop = FALSE]
  colnames(x$pool_from) <- lin$species
  c(x, list(lin = lin, idx = idx, sp = mod$sp, efficiency = mod$efficiency,
            mortality = mod$mortality))
}

# one run of mc_dynamics(): `tc` changes trophic_control(), `set` the module, `...` the
# engine; `use` names the per-species arguments of the engine taken from the inputs
run <- function(mod, split, tc = list(), set = list(), use = character(0), seed = NULL,
                d = d_equal, r_step = FALSE, ...) {
  x <- inputs(mod, split, set)
  tc_args <- utils::modifyList(list(attack = x$attack, efficiency = x$efficiency,
                                    mortality = x$mortality, deterministic = TRUE,
                                    threshold = 0), tc)
  if (isTRUE(tc$interference)) tc_args$interference <- x$interference
  r_in <- x$r
  r <- if (r_step) function(step) r_in * (1 + 0.3 * sin(step)) else r_in
  args <- utils::modifyList(list(r = r, alpha = x$alpha, dispersal = if (is.null(d)) {
    if (split) x$lin$dispersal else stop("whole runs need `d`")
  } else d, n_steps = n_exact, seed_steps = numeric(0), initial = x$initial,
  species = x$species, trophic = do.call(trophic_control, tc_args)), list(...))
  if ("pool_from" %in% use) args$pool_from <- x$pool_from
  if (!is.null(x$seed_mean)) args$seed_mean <- x$seed_mean
  if (isTRUE(set$no_initial)) args$initial <- NULL
  if (!is.null(seed)) set.seed(seed)
  out <- do.call(mc_dynamics, args)
  out$total <- if (split) total(out$abundance, x$idx, x$sp) else out$abundance
  out$idx <- x$idx
  out
}
total <- function(n, idx, sp) {
  out <- t(rowsum(t(n), idx))
  colnames(out) <- sp[sort(unique(idx))]
  out
}
# relative difference of the definition: relative in the cells of `whole` at or above
# `floor_rel`, absolute in the others
rel_diff <- function(split, whole) {
  d <- abs(unname(split) - unname(whole))
  big <- unname(whole) >= floor_rel
  max(c(d[big] / unname(whole)[big], d[!big]), 0)
}
# largest departure of the frequencies of the lineages from those of the start, over the
# sites where the species is present
freq_diff <- function(out) {
  tot <- out$total[, as.character(out$idx_names), drop = FALSE]
  f <- out$abundance / tot
  target <- stats::ave(out$idx, out$idx, FUN = function(i) c(1, 2, 3)[seq_along(i)] / 6)
  dev <- abs(sweep(f, 2, target, "-"))
  max(dev[tot > 0], 0)
}
# whole against split for one option: the relative difference of the totals (L1) and the
# departure of the frequencies with unequal starts (L2)
both <- function(mod, seed, ...) {
  w <- run(mod, FALSE, seed = seed, ...)
  s <- run(mod, TRUE, seed = seed, ...)
  dots <- list(...)
  dots$set <- c(dots$set, list(unequal = TRUE))
  u <- do.call(run, c(list(mod, TRUE, seed = seed), dots))
  u$idx_names <- mod$sp[u$idx]
  data.frame(rel = rel_diff(s$total, w$abundance), freq = freq_diff(u),
             whole_min = min(w$abundance), whole_sum = sum(w$abundance))
}
table_of <- function(options, seed) {
  out <- do.call(rbind, lapply(names(modules), function(mn) {
    do.call(rbind, lapply(names(options), function(on) {
      res <- do.call(both, c(list(modules[[mn]], seed), options[[on]]))
      cbind(module = mn, option = on, res)
    }))
  }))
  out$pass_total <- out$rel < tol_exact
  out$pass_freq <- out$freq < tol_exact
  out
}
# runs with random draws: totals of each species at the end, by replicate, and the test
draws <- function(mod, split, seed, n = n_rep, set = list(times = scale_draws), ...) {
  out <- t(vapply(seq_len(n), function(i) {
    out <- run(mod, split, seed = seed + (if (split) 100000 else 0) + i, set = set,
               n_steps = n_draws, ...)
    colSums(out$total)
  }, numeric(length(mod$sp))))
  colnames(out) <- mod$sp
  out
}
z_test <- function(whole, split) {
  n <- nrow(whole)
  vw <- apply(whole, 2, stats::var)
  vs <- apply(split, 2, stats::var)
  z <- (colMeans(split) - colMeans(whole)) / sqrt(vs / n + vw / n)
  ratio <- vs / vw
  flat <- vw == 0 & vs == 0
  cv <- function(x) sqrt(apply(x, 2, stats::var)) / colMeans(x)
  absent <- pmax(colMeans(whole == 0), colMeans(split == 0)) > 0.5
  degenerate <- flat | absent | (cv(whole) < 0.01 & cv(split) < 0.01)
  ok <- ifelse(flat, colMeans(split) == colMeans(whole),
               abs(z) < z_max & (degenerate | (ratio >= ratio_range[1] &
                                                 ratio <= ratio_range[2])))
  data.frame(species = colnames(whole), mean_whole = colMeans(whole),
             mean_split = colMeans(split), z = z, ratio = ratio, degenerate = degenerate,
             pass = ok, row.names = NULL)
}
draw_table <- function(options, seed, ...) {
  do.call(rbind, lapply(names(modules), function(mn) {
    do.call(rbind, lapply(names(options), function(on) {
      a <- c(list(modules[[mn]], seed = seed), options[[on]], list(...))
      w <- do.call(draws, c(a, list(split = FALSE)))
      s <- do.call(draws, c(a, list(split = TRUE)))
      stamp("  draws:", mn, on)
      cbind(module = mn, option = on, z_test(w, s))
    }))
  }))
}
res <- list()

# 1️⃣ L1 and L2: exact equivalence and shared fitness ----
# =================================================================================================
stamp("L1, L2")
opt_l1 <- list(
  BH = list(),
  ricker = list(tc = list(basal = "ricker")),
  handling = list(tc = list(handling = 0.1)),
  interference = list(tc = list(interference = TRUE)),
  disperser_survival = list(disperser_survival = 0.7),
  disp_matrix = list(disp_matrix = dm),
  kernels = list(disp_matrix = dm, kernels = list(dm, dm2),
                 kernel_step = rep(1:2, n_exact / 2)),
  dispersal_time = list(dispersal_time = rep(c(1, 0.5), n_exact / 2)),
  dispersal_site = list(dispersal_site = matrix(seq(0.5, 2, length.out = m), m, n_exact)),
  r_step = list(r_step = TRUE),
  disturbance = list(disturbance = 0.1),
  dormancy = list(dormancy = dormancy_control(0.6, 0.8)),
  pool_from = list(set = list(pool = TRUE), use = "pool_from")
)
res$l1 <- table_of(opt_l1, seed_l1)
print(res$l1, digits = 3)

# 3️⃣ L3: habitat selection ----
# =================================================================================================
stamp("L3")
hab <- function(x) c(x, list(dispersal_rule = "habitat_selection"))
opt_l3 <- lapply(c(opt_l1[c("BH", "ricker", "dormancy", "pool_from", "disp_matrix")],
                   list(disperser_survival = list(disperser_survival = 0.9))), hab)
res$l3 <- table_of(opt_l3, seed_l3)
print(res$l3, digits = 3)

# 4️⃣ L4: mean-field lottery ----
# =================================================================================================
stamp("L4")
lot <- list(recruitment = "lottery", microsites = microsites, mortality = mortality_lottery)
opt_l4 <- list()
for (steps in c(1, 5, n_exact)) {
  for (cons in c("consumer", "no consumer")) {
    for (rule in c("passive", "habitat_selection")) {
      opt_l4[[paste(cons, rule, steps, sep = ", ")]] <-
        c(lot, list(n_steps = steps, dispersal_rule = rule,
                    set = list(lottery = TRUE, no_consumer = cons == "no consumer")))
    }
  }
}
res$l4 <- table_of(opt_l4, seed_l4)
print(res$l4, digits = 3)
# reported, not a criterion: the same number of microsites in every site (ties, see Design)
tie <- opt_l4[[paste("consumer", "habitat_selection", n_exact, sep = ", ")]]
tie$microsites <- 50
res$l4_ties <- do.call(rbind, lapply(names(modules), function(mn) {
  cbind(module = mn, do.call(both, c(list(modules[[mn]], seed_l4), tie)))
}))
print(res$l4_ties, digits = 3)

# 5️⃣ L5: different propensities ----
# =================================================================================================
stamp("L5")
res$l5 <- do.call(rbind, lapply(names(modules), function(mn) {
  do.call(rbind, lapply(c("passive", "habitat_selection"), function(rule) {
    w <- run(modules[[mn]], FALSE, d = mean(props), n_steps = 1, dispersal_rule = rule)
    s <- run(modules[[mn]], TRUE, d = NULL, n_steps = 1, dispersal_rule = rule)
    data.frame(module = mn, rule = rule, rel = rel_diff(s$total, w$abundance))
  }))
}))
res$l5$pass <- res$l5$rel < tol_step
print(res$l5, digits = 3)

# 6️⃣ L6: random draws ----
# =================================================================================================
stamp("L6")
sto <- list(tc = list(deterministic = FALSE))
opt_l6 <- list(
  BH = sto,
  poisson = c(sto, list(disp_matrix = dm, immigration = "poisson")),
  multinomial = c(sto, list(disp_matrix = dm, immigration = "multinomial")),
  lottery = c(sto, utils::modifyList(lot, list(microsites = scale_draws * microsites)),
              list(set = list(lottery = TRUE, times = scale_draws))),
  dormancy = c(sto, list(dormancy = dormancy_control(0.6, 0.8))),
  disperser_survival = c(sto, list(disperser_survival = 0.7))
)
res$l6 <- draw_table(opt_l6, seed_l6)
print(res$l6, digits = 3)

# 7️⃣ L7: losses by species ----
# =================================================================================================
stamp("L7")
loss <- list(extirpation = list(extirpation = 0.05),
             disturbance = list(disturbance = 0.1, disturbance_sensitivity = 0.5))
res$l7a <- draw_table(lapply(loss, function(x) c(sto, x)), seed_l7)
print(res$l7a, digits = 3)
res$l7b <- do.call(rbind, lapply(names(modules), function(mn) {
  do.call(rbind, lapply(names(loss), function(on) {
    per <- vapply(seq_len(n_rep_loss), function(i) {
      a <- c(list(modules[[mn]], seed = seed_l7 + 500000 + i, n_steps = n_draws,
                  record_steps = seq_len(n_draws)), loss[[on]])
      w <- do.call(run, c(a, list(split = FALSE)))
      s <- do.call(run, c(a, list(split = TRUE)))
      # by step, site and species: how many lineages are present
      h <- s$history > 0
      present <- apply(h, 3, function(x) t(rowsum(t(x + 0), s$idx)))
      size <- rep(rep(as.vector(table(s$idx)), each = m), dim(h)[3])
      c(mixed = sum(present > 0 & present < size), lost = sum(present == 0),
        rel = rel_diff(s$total, w$abundance))
    }, numeric(3))
    data.frame(module = mn, option = on, mixed = sum(per["mixed", ]),
               lost = sum(per["lost", ]), rel = max(per["rel", ]))
  }))
}))
res$l7b$pass_together <- res$l7b$mixed == 0 & res$l7b$lost > 0
res$l7b$pass_same <- res$l7b$rel < tol_exact
print(res$l7b, digits = 3)

# added after the criteria (2026-12-20, see the note at the end): the bank of dormancy under
# `bank_disturbance`, as (b) and (c); reported, not a criterion
res$l7d <- do.call(rbind, lapply(names(modules), function(mn) {
  per <- vapply(seq_len(n_rep_loss), function(i) {
    a <- list(modules[[mn]], seed = seed_l7 + 600000 + i, n_steps = n_draws,
              record_steps = seq_len(n_draws), disturbance = 0.1,
              disturbance_sensitivity = 0.5,
              dormancy = dormancy_control(0.6, 0.8, bank_disturbance = 0.5))
    w <- do.call(run, c(a, list(split = FALSE)))
    s <- do.call(run, c(a, list(split = TRUE)))
    h <- s$bank_history > 0
    present <- apply(h, 3, function(x) t(rowsum(t(x + 0), s$idx)))
    size <- rep(rep(as.vector(table(s$idx)), each = m), dim(h)[3])
    c(mixed = sum(present > 0 & present < size), lost = sum(present == 0),
      rel = rel_diff(s$total, w$abundance),
      rel_bank = rel_diff(total(s$bank, s$idx, modules[[mn]]$sp), w$bank))
  }, numeric(4))
  data.frame(module = mn, mixed = sum(per["mixed", ]), lost = sum(per["lost", ]),
             rel = max(per["rel", ]), rel_bank = max(per["rel_bank", ]))
}))
print(res$l7d, digits = 3)

# 8️⃣ L8: seeds ----
# =================================================================================================
stamp("L8")
res$l8a <- do.call(rbind, lapply(names(modules), function(mn) {
  a <- list(modules[[mn]], set = list(seed_mean = 0.5), seed_steps = c(5, 10), n_steps = 60)
  w <- do.call(run, c(a, list(split = FALSE)))
  s <- do.call(run, c(a, list(split = TRUE)))
  data.frame(module = mn, rel = rel_diff(s$total, w$abundance))
}))
res$l8a$pass <- res$l8a$rel < tol_exact
print(res$l8a, digits = 3)
res$l8b <- draw_table(list(seeds = c(sto, list(seed_steps = c(5, 10)))), seed_l8,
                      set = list(seed_mean = 30, no_initial = TRUE, times = scale_draws))
print(res$l8b, digits = 3)

# 9️⃣ L9: threshold ----
# =================================================================================================
stamp("L9")
res$l9 <- do.call(rbind, lapply(names(modules), function(mn) {
  do.call(rbind, lapply(c(1, n_exact), function(steps) {
    a <- list(modules[[mn]], tc = list(threshold = 0.5), n_steps = steps, seed = seed_l9)
    w <- do.call(run, c(a, list(split = FALSE)))
    s <- do.call(run, c(a, list(split = TRUE)))
    x <- inputs(modules[[mn]], TRUE)
    below <- x$initial < 0.5 & modules[[mn]]$initial[, x$idx] >= 0.5
    data.frame(module = mn, steps = steps, rel = rel_diff(s$total, w$abundance),
               lineages_below_at_start = sum(below), whole_sum = sum(w$abundance))
  }))
}))
res$l9$pass <- res$l9$rel < tol_exact
print(res$l9, digits = 3)

# 🔟 L10: individuals ----
# =================================================================================================
stamp("L10")
land <- landscape_implicit(m)
set.seed(seed_l10)
sp_i <- c("A", "B", "C")
tr <- species_traits(ape::rcoal(3, tip.label = sp_i), optima = c(20, 50, 80),
                     sigma = rep(30, 3), r_max = rep(4, 3), rescale_optima = FALSE)
al_i <- matrix(0.01, 3, 3, dimnames = list(sp_i, sp_i))
diag(al_i) <- 0.02
init_i <- matrix(c(9, 6, 12), m, 3, byrow = TRUE, dimnames = list(NULL, sp_i))
lin_i <- dispersal_lineages(sp_i, props, alpha = al_i, initial = init_i, traits = tr)
idx_i <- match(lin_i$lineages$species, sp_i)
ctl <- list(survival = individual_control(microsites = 60, capacity = 40),
            fecundity = individual_control(selection = "fecundity", microsites = 60))
res$l10 <- do.call(rbind, lapply(names(ctl), function(sel) {
  w <- t(vapply(seq_len(n_rep_ibm), function(i) {
    set.seed(seed_l10 + i)
    colSums(simulate_individuals(land, tr, init_i, dispersal = d_equal, n_steps = n_draws,
                                 control = ctl[[sel]])$abundance)[sp_i]
  }, numeric(3)))
  colnames(w) <- sp_i
  s <- t(vapply(seq_len(n_rep_ibm), function(i) {
    set.seed(seed_l10 + 100000 + i)
    out <- simulate_individuals(land, lin_i$traits, lin_i$initial,
                                dispersal = rep(d_equal, length(idx_i)), n_steps = n_draws,
                                control = ctl[[sel]])
    colSums(total(out$abundance, idx_i, sp_i))
  }, numeric(3)))
  stamp("  individuals:", sel)
  cbind(selection = sel, z_test(w, s))
}))
print(res$l10, digits = 3)
set.seed(seed_l10)
out_i <- simulate_individuals(land, lin_i$traits, lin_i$initial, dispersal = lin_i$dispersal,
                              n_steps = n_draws, control = ctl$survival)
fr <- summary(lin_i, out_i, groups = c("a", "a", "b", "b"))$frequency
sums <- tapply(fr$frequency, list(fr$species, fr$group), sum)
res$l10_summary <- data.frame(max_dev = max(abs(sums - 1), na.rm = TRUE),
                              cells = sum(!is.na(sums)))
res$l10_summary$pass <- res$l10_summary$max_dev < tol_step
print(res$l10_summary)

# 1️⃣1️⃣ L11: refusals ----
# =================================================================================================
stamp("L11")
x_rn <- inputs(mod_rn, TRUE)
tc_det <- trophic_control(x_rn$attack, efficiency = 0.1, mortality = 0.2,
                          deterministic = TRUE, threshold = 0)
tc_sto <- trophic_control(x_rn$attack, efficiency = 0.1, mortality = 0.2)
spc <- speciation_control(mode = "point", rate = 0.01)
# the help page as text, without the marks of code and with single spaces
help_file <- tempfile()
tools::Rd2txt("man/dispersal_lineages.Rd", out = help_file,
              options = list(underline_titles = FALSE))
plain <- function(x) gsub("\\s+", " ", gsub("[`\u2018\u2019']", "", x))
help_text <- plain(paste(readLines(help_file), collapse = " "))
refusals <- list(
  "evolution, simulate_metacommunity" = list(
    quote(simulate_metacommunity(land, lin_i$traits, lin_i$alpha, lin_i$dispersal,
                                 n_steps = 2, evolution = evolution_control(1))),
    "stop when `evolution` is given together with lineages"),
  "evolution, mc_dynamics" = list(
    quote(mc_dynamics(x_rn$r, x_rn$alpha, x_rn$lin$dispersal, n_steps = 2,
                      species = x_rn$species, evolution = evolution_control(1))),
    "stop when `evolution` is given together with lineages"),
  "evolution, simulate_individuals" = list(
    quote(simulate_individuals(land, lin_i$traits, lin_i$initial,
                               dispersal = lin_i$dispersal, n_steps = 2,
                               evolution = evolution_control(1), control = ctl$survival)),
    "stop when `evolution` is given together with lineages"),
  "evolution, simulate_evolving_metacommunity" = list(
    quote(simulate_evolving_metacommunity(land, lin_i$traits, spc,
                                          evolution = evolution_control(1),
                                          dispersal = lin_i$dispersal, n_steps = 2)),
    "simulate_evolving_metacommunity"),
  "habitat selection without deterministic" = list(
    quote(mc_dynamics(x_rn$r, x_rn$alpha, x_rn$lin$dispersal, n_steps = 2,
                      seed_steps = numeric(0), initial = x_rn$initial * 3,
                      species = x_rn$species, trophic = tc_sto,
                      dispersal_rule = "habitat_selection")),
    "needs `trophic` with `deterministic = TRUE`"),
  "dormancy with a lottery" = list(
    quote(mc_dynamics(x_rn$r, x_rn$alpha, x_rn$lin$dispersal, n_steps = 2,
                      seed_steps = numeric(0), initial = x_rn$initial,
                      species = x_rn$species, trophic = tc_det, recruitment = "lottery",
                      microsites = microsites, mortality = mortality_lottery,
                      dormancy = dormancy_control(0.6, 0.8))),
    "`dormancy` with `recruitment = \"lottery\"`"),
  "start not whole with draws" = list(
    quote(mc_dynamics(x_rn$r, x_rn$alpha, x_rn$lin$dispersal, n_steps = 2,
                      seed_steps = numeric(0), initial = x_rn$initial,
                      species = x_rn$species, trophic = tc_sto)),
    "not a whole number per lineage"),
  "lineages in simulate_evolving_metacommunity" = list(
    quote(simulate_evolving_metacommunity(land, lin_i$traits, spc,
                                          dispersal = lin_i$dispersal, n_steps = 2)),
    "with or without `evolution`"),
  "seeds without seed_mean of the lineages" = list(
    quote(mc_dynamics(x_rn$r, x_rn$alpha, x_rn$lin$dispersal, n_steps = 12,
                      seed_steps = c(5, 10), seed_mean = 0.5, initial = x_rn$initial,
                      species = x_rn$species, trophic = tc_det)),
    "`seed_mean` that does not come from")
)
res$l11 <- do.call(rbind, lapply(names(refusals), function(nm) {
  msg <- tryCatch({
    eval(refusals[[nm]][[1]])
    NA_character_
  }, error = function(e) conditionMessage(e))
  data.frame(refusal = nm, stops = !is.na(msg), message = substr(msg, 1, 110),
             in_help = grepl(plain(refusals[[nm]][[2]]), help_text, fixed = TRUE))
}))
res$l11$pass <- res$l11$stops & res$l11$in_help
print(res$l11, right = FALSE)

# 1️⃣2️⃣ L12: neutrality ----
# =================================================================================================
stamp("L12")
res$l12 <- do.call(rbind, lapply(names(modules), function(mn) {
  mod <- modules[[mn]]
  mod$r <- mod$r[rep(1, m), , drop = FALSE]
  mod$initial <- mod$initial[rep(1, m), , drop = FALSE]
  do.call(rbind, lapply(c(100, 300, 500), function(steps) {
    s <- run(mod, TRUE, d = NULL, set = list(props = c(0, 0.2, 0.4)), n_steps = steps,
             disperser_survival = 1, seed = seed_l12)
    glob <- colSums(s$abundance)
    f <- glob / stats::ave(glob, s$idx, FUN = sum)
    data.frame(module = mn, steps = steps, max_dev = max(abs(f - 1 / 3)),
               species_min = min(colSums(s$total)))
  }))
}))
res$l12$pass <- res$l12$max_dev < tol_exact
print(res$l12, digits = 3)

# 💾 Results ----
# =================================================================================================
res$summary <- c(
  L1 = all(res$l1$pass_total), L2 = all(res$l1$pass_freq),
  L3 = all(res$l3$pass_total, res$l3$pass_freq),
  L4 = all(res$l4$pass_total, res$l4$pass_freq), L5 = all(res$l5$pass),
  L6 = all(res$l6$pass), L7 = all(res$l7a$pass, res$l7b$pass_together, res$l7b$pass_same),
  L8 = all(res$l8a$pass, res$l8b$pass), L9 = all(res$l9$pass),
  L10 = all(res$l10$pass, res$l10_summary$pass), L11 = all(res$l11$pass),
  L12 = all(res$l12$pass)
)
res$session <- list(date = format(Sys.time(), "%Y-%m-%d %H:%M %Z", tz = "America/Campo_Grande"),
                    version = as.character(utils::packageVersion("comdynamite")))
print(res$summary)
tmp <- tempfile(tmpdir = "data-raw", fileext = ".rds")
saveRDS(res, tmp)
file.rename(tmp, "data-raw/validation_lineages_e3.rds")
stamp("saved data-raw/validation_lineages_e3.rds")

# 📝 Notes after the run ----
# =================================================================================================
# Results (2026-12-20 America/Campo_Grande; version 0.19.0.9000 with the fixes): all of L1
# to L12 pass at the first run with the fixes. The criteria above are as they were fixed
# (commit 5c8789a2, before any change to the package); the run code was not changed after
# that commit except for the part L7 (d) below and the wrapping of one comment line.
#
# Added after the criteria (2026-12-20): a sixth case of the same kind, found while writing
# the unit tests and not in the audit. `bank_disturbance` of dormancy_control() drew the
# loss of the bank of each lineage separately in a disturbed site. It now takes one draw per
# species and site, as the losses of L7. No criterion was fixed for it beforehand: part
# L7 (d) repeats (b) and (c) for the bank and is reported, not counted.
#
# Choices that the approved criteria left open, filled in the header before the run: the
# parameters of the two modules; that "equal propensities" means lineages named by 0.1, 0.2
# and 0.4 that all receive dispersal 0.2; the definition of the relative difference (cells
# below 1e-6 compared in absolute value); the microsites and the attack of the lottery, and
# the two reasons for them; the scaling by 30 of the runs with random draws; the rule for
# degenerate totals; the three options of immigration of L6 (the argument `immigration`
# acts only with `disp_matrix`); L7 (b) and (c); L8 (b) with seed_mean = 30; the steps of
# L12 and its restriction to passive dispersal; the guard on `seed_mean` as a ninth
# refusal of L11.
# What the runs cover, to weigh the results:
#   L1 to L3: in A-B-N the consumer excludes A in most options (the smallest abundance of
#     the whole run goes from 1e-140 to 16), so species A tests the equivalence mostly on
#     its way out; B and N persist.
#   L4: holds with 40, 50, 60 and 70 microsites. With 50 in every site (reported, not a
#     criterion) whole and split differ at 200 steps by 0.67 (R-N) and 1.00 (A-B-N) in
#     relative value, with frequencies still within 5e-16 of the start: a tie between
#     saturated sites decided by rounding, not a difference between lineages and species.
#     It is a limit of habitat selection with a lottery, now in the help page.
#   L6, L7 (a), L8 (b), L10: 51 tests; the largest |z| are 2.91 (N of R-N, disturbance,
#     L7 a) and 2.80 (N of R-N, `dm` with Poisson immigration, L6), both below 3. Reruns of
#     these two settings under other seeds (seed + 1e6, 1000 replicates, not saved) gave
#     |z| of 0.05 and 0.80. Ten of the 51 totals are degenerate by the rule fixed
#     beforehand and were tested by |z| alone: A of A-B-N in 8 settings (excluded or nearly
#     so), R of R-N under the lottery (all the microsites taken) and C of the individuals
#     with fecundity selection (absent at the end in most replicates, ratio 0.78).
#   L7 (c): the equality with the same seed holds because the engine takes one draw per
#     species and site with lineages, the number of draws of the whole run.
#   L9: after one step every lineage of N in sites 1 and 3 survives a threshold above its
#     own abundance; at 200 steps in A-B-N the run passed before the fix too (no population
#     is then near the threshold), so that row does not test the fix.
#   L11: "in the help page" is a search for a phrase of each refusal in the text of
#     man/dispersal_lineages.Rd.
#
# RUN LOG 2026-12-20 22:25 America/Campo_Grande (second run, after L7 (d) was added; every
# result of the first run, at 22:18, is identical(); a snapshot, the saved results are the
# record): L1 largest relative difference 1.7e-15 over 26 runs (interference 2.0e-16 and
# 5.2e-16; before the fix 0.34 and 0.72); L2 frequencies within 8.9e-16; L3 1.7e-15 and
# 1.3e-15 over 12 runs; L4 1.6e-14 and 7.8e-16 over 24 runs; L5 3.6e-16 over 4 runs; L6 30
# tests, largest |z| 2.80, variance ratios of the 24 that are not degenerate from 0.86 to
# 1.09; L7 (a) 10 tests, largest |z| 2.91, ratios 0.94 to 1.08; (b) 0 mixed cells and 2469,
# 2468, 3761 and 3789 losses; (c) 7.3e-15; (d) 0 mixed cells in the bank, 3383 and 5213
# losses, 2.3e-15 (abundances) and 2.1e-15 (bank); L8 (a) 2.6e-16 and 4.5e-15, (b) largest
# |z| 2.31; L9 6.9e-16 (before the fix 1.0 at one step); L10 largest |z| 0.83, ratios 0.91
# to 1.18 and 0.78 for the degenerate one, frequencies of summary() sum to 1 exactly in 8
# cells; L11 9 of 9 stop and are in the help; L12 2.3e-15 at 500 steps.
#
# Rerun after a correction of the engine ----
# =================================================================================================
# Recorded 2026-12-27 America/Campo_Grande. No criterion and no tolerance was changed; the
# notes above are left as they were written.
# Until this date a consumer whose prey were all extinct stopped paying its mortality and
# grew by its growth rate as a basal species (trophic_lambda() returned the basal
# expectation untouched when no link was left among the species alive); it now declines by
# exp(-m dt), as the help of trophic_control() says. The replicates with random draws in
# which the prey of N went extinct met that defect (in L6 with whole species and with
# lineages, in L7 (a) with lineages only). Rerun with the correction, two rows of the saved
# results change and every other element is identical() to that of the second run (apart from the
# date and the version); L1 to L12 pass as before:
#   L6, N of A-B-N under the lottery: means 9828.6 (whole) and 9965.9 (split) instead of
#       9973.8 and 10082.5, z 0.75 instead of 0.63, ratio 0.913 instead of 0.924.
#   L7 (a), N of R-N with disturbance: mean of the split runs 205.794 instead of 205.914,
#       z 2.87 instead of 2.91, ratio 1.074 instead of 1.067. It is still the largest |z|
#       of the 51 tests, below 3.
#
# RUN LOG 2026-12-27 13:58 America/Campo_Grande (third run, after the correction; a
# snapshot, the saved results are the record): L1 to L12 pass; largest |z| 2.80 (L6) and
# 2.87 (L7 a).
