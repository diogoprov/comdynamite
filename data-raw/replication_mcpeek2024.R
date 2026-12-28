# Replication of the simulation design of McPeek, Resetarits & Holt (2024), Phil. Trans. R.
# Soc. B 379: 20230126, doi 10.1098/rstb.2023.0126, with the engine (roadmap, block I, item
# (b)). The comparison targets are their Tables 1 (evolved dispersal propensities) and 2
# (abundance distortions). data-raw/validation_mcpeek2024.R holds the model, the reference in
# plain R (ref_*) and V1 and V2; this file sources it and reuses its functions. V2 took its
# criteria from the abstract and ran a landscape constant in time with two types of patch,
# which is not the design of the article; this file runs the design of the article.
#
# Design (as in the article and in the defaults of the authors' Java code, CC BY 4.0).
#   Landscape: 16 patches with the same mean parameters (no types of patch). Dispersers go to
#   every other patch equally (the directed extent, (1 - diag(16)) / 15), with survival 1.
#   Lineages: 21 per species, with propensities 0 to 1 by 0.05.
#   Parameters: c = 2, d = 0.2, a1 = 0.5, a2 = 0.45, b1 = b2 = 0.1, f1 = f2 = 0.2, m1 = 0.32,
#   m2 = 0.2, n = 0.1, x = 0.05, in every module (m1 = 0.32 also in P-N1-R).
#   Modules: R alone, N1-R, P-N1-R, P-N2-R and the diamond (P-N1-N2-R).
#   Noise: in each run one parameter varies, drawn independently for each patch and
#   generation: c ~ N(2, 0.5) for R, f_k ~ N(0.2, 0.1) for N_k, or x ~ N(0.05, 0.025) for P;
#   f and x are set to 0.001 where the draw is below it, as in the Java code (c has no floor).
#   The draws of a run are made beforehand (generations x patches), so that `r` and
#   `mortality` of the engine are functions of the step.
#   Scenarios: 13 cells (source of variation x module), each with passive dispersal and with
#   habitat selection, 26 in all: c in R, N1-R, P-N1-R, P-N2-R and the diamond; f in N1-R (f1),
#   P-N1-R (f1), P-N2-R (f2), and f1 and f2 in the diamond; x in P-N1-R, P-N2-R and the diamond.
#   Replicates: 100 per scenario, of 50000 generations each.
#   Start: as in the Java code, one value 1 + N(0, 0.2) per species and replicate, given to
#   every patch and lineage.
#   Mode: engine in deterministic mode with threshold 0.
#   Baseline: the same module without noise, mean over the last 5000 of 50000 generations.
#   With equal patches dispersal has no effect there.
#
# Order of events. In each iteration the Java code draws the parameters, computes the
# fitnesses that habitat selection compares, disperses, and regulates with the same
# parameters. The engine reproduces and then disperses, and habitat selection compares the
# sites with the parameters of the next step (`r` and `mortality` at step + 1; those of the
# last step in the last one). An engine run of T steps with the parameters p_1 ... p_T is, in
# the reference: one regulation with p_1; for g = 2 ... T, dispersal and regulation with p_g;
# and one dispersal with p_T. The census of the engine is after dispersal and that of the
# Java code after regulation; with survival 1 dispersal keeps the total of each lineage over
# the patches, so the statistics below, all of them totals or means over the 16 patches, are
# the same at both.
#
# Statistics.
#   Abundance of a species: its mean per patch over the 16 patches and the last 5000
#   generations, then the mean over replicates. A species is absent if this is below 1e-3.
#   Distortion ratio: the abundance with noise over the abundance in the baseline.
#   Mean propensity of a species: at generation 50000, the propensities weighted by the
#   total abundance of each lineage over the patches, then the mean over replicates.
#   Reported without a criterion: the mean over replicates of the frequencies of the 21 types.
#
# Targets. `rep_targets()` holds Tables 1 and 2 of the article as data ("ns" for no
# selection, "ext" for extinct, "e2p" for extinct without noise and present with it,
# "a,b|fa,fb" for a polymorphism of the propensities a and b at the frequencies fa and fb).
# Correction of a transcription error, made before committing the targets (declared): the
# list of targets received for this replication gave, for variation in f with passive
# dispersal, R = 0.983 in P-N1-R and R = 1.028 in P-N2-R, and no values for the diamond. The
# row of R in Table 2a reads 0.982, 1.000, 0.983, 1.028 and 0.950 over N1-R, P-N1-R, P-N2-R,
# diamond (f1) and diamond (f2); the targets here follow the table: P-N1-R: P 1.034, N1
# 1.000, R 1.000; P-N2-R: P extinct, N2 1.015, R 0.983; diamond f1: P 1.153, N1 1.142, N2
# 0.760, R 1.028; diamond f2: P 0.812, N1 0.749, N2 1.424, R 0.950. All the other cells were
# checked against the two tables and agree.
#
# Criteria (fixed and committed before any run of R0 to R3).
#   R0, equivalence with noise. In the diamond, with noise in c, f1 and x and with both
#   strategies (6 cases), the engine and the reference take the same draws; after 500
#   generations the relative difference of every patch x lineage is below 1e-8 over the cells
#   where the reference is 1e-12 or more, and the absolute difference below 1e-12 in the
#   others, as in V1.
#   R1, Table 1. Each target becomes a mean propensity: a single value is itself, a
#   polymorphism is the sum of propensity x frequency, "ns" is 0.5; "ext" cells are left out.
#   R1 passes for a strategy if |ours - target| <= 0.1 in at least 80% of its cells.
#   R2, Table 2. For each strategy the three hold:
#     R2a: at least 80% of the numeric cells agree in category, inflated (> 1.02), depressed
#          (< 0.98) or unchanged;
#     R2b: at least 80% of the numeric cells are within 0.1 of the target;
#     R2c: every "ext" and "e2p" cell matches; ext: absent with noise; e2p: absent in the
#          baseline and present with noise.
#   R3, the claim that habitat selection causes "more frequent and larger" distortions. Over
#   the numeric cells of both strategies, for ours: the mean of |ratio - 1| is larger with
#   habitat selection than with passive dispersal, and the number of cells outside
#   [0.98, 1.02] is larger with habitat selection. Both statistics are also computed on the
#   targets of the article and reported.
# Everything is reported, failures included. An analysis added after seeing the results is
# marked post hoc.
#
# Choices not fixed by the criteria above, declared before running.
#   (1) Seeds. Replicate i of cell j uses the seed 20240000 + 1000 j + i for the start and
#       for the draws, with both strategies, so that the two strategies of a cell are paired.
#       R0 uses the seed 1 for the start and the draws of each of its 6 cases, and the start
#       of the design (equal in all patches and lineages), with 21 lineages per species.
#   (2) The baseline starts from 1 in every patch and lineage, with passive dispersal.
#   (3) The ratio is the mean of the abundance over replicates divided by the baseline (a
#       ratio of means, as in the caption of Table 2). Where the species is absent in the
#       baseline the ratio is not defined; a numeric cell of Table 2 without a defined ratio
#       of ours counts as a disagreement in R2a and R2b, and is left out of the statistics of
#       ours in R3 (the number of cells used is reported).
#   (4) The mean propensity of a replicate is not defined if the total of the species at
#       generation 50000 is exactly 0; the mean is over the replicates where it is defined,
#       and a cell of Table 1 with none counts as a disagreement in R1.
#   (5) The categories of the targets in R2a come from the same thresholds as ours (a target
#       of 1.021 is inflated, one of 0.990 unchanged), not from the significance marks of the
#       table.
#   (6) "Present with noise" in e2p is an abundance of 1e-3 or more.
#   (7) The cells of R3 are those with a number in Table 2 for both strategies (36: all but P
#       in P-N2-R, which is "ext" or "e2p" in every source of variation).
#
# Result (2026-12-02, single run; 4.7 hours on 8 cores). No criterion or code was changed
# after the criteria were committed.
# R0 passed in the 6 cases: the largest relative difference was 8.4e-14 (f1, habitat
# selection) and the largest absolute difference in the cells below 1e-12 was 8.7e-19.
# Baseline: R = 10 alone; N1-R: R 4.00, N1 2.40; P-N1-R: R 6.09, N1 1.56, P 0.33; P-N2-R:
# R 4.44, N2 2.47, P absent (5.9e-23); diamond: R 5.45, N1 0.98, N2 0.93, P 0.23, the
# abundances without dispersal of the article.
# R1 passed for both strategies. Habitat selection: 39 of 39 cells within 0.1 of the target
# (largest difference 0.024). Passive dispersal: 31 of 37 (84%); the 13 cells with a value in
# the table (0.80 to 0.94) differ by at most 0.003, and the 6 that disagree are "no
# selection" cells where the mean propensity moved away from 0.5: N1 in the diamond with
# noise in c (0.28) and in x (0.25), N2 in the diamond with noise in x (0.38), N1 in P-N1-R
# with noise in x (0.34), and R with noise in f in P-N1-R (0.63) and P-N2-R (0.61).
# R2 passed for both strategies. R2a: 35 of 36 numeric cells with passive dispersal (N2 in
# the diamond with noise in x: 1.005 against 1.021, unchanged against inflated) and 36 of 36
# with habitat selection. R2b: 36 of 36 for both; the largest difference from a target was
# 0.016. R2c: the 3 cells of each strategy match (passive: P extinct in P-N2-R with noise in
# f and in x, and extinct to present with noise in c; habitat selection: P extinct to present
# in P-N2-R with the three sources of variation).
# R3 passed: over the 36 cells, the mean of |ratio - 1| was 0.308 with habitat selection
# against 0.102 with passive dispersal (article: 0.308 against 0.104), and 30 cells against
# 16 were outside [0.98, 1.02] (article: 30 against 17).
# The frequencies of the types (no criterion) show the polymorphisms of R under habitat
# selection, e.g. with noise in f in N1-R, 0.61 at the propensity 0.15 and 0.37 at 1
# (article: 0.60 at 0.15 and 0.40 at 1).
#
# Run again on 2026-12-27 with the code of 1.0.0 after the fix for a consumer without prey
# (PR #354): R0, summary and criteria equal to the saved results (only the time differs);
# the .rds was not replaced. The 26 scenarios were split between two processes, which does
# not change them, because each replicate has its own seed.
#
# Usage, from the root of the package: Rscript data-raw/replication_mcpeek2024.R [dir]
# [r0|main|eval ...]; `dir` receives one rds per scenario, so that a run can be resumed.

if (!exists("ref_run")) source("data-raw/validation_mcpeek2024.R")

# ---- targets: Tables 1 and 2 of the article ----

# one row per cell x species: t1 and t2 with passive dispersal, then with habitat selection
rep_targets <- function() {
  rows <- c(
    "c_R R 0.94 1.058 0.53 1.023",
    "c_N1R N1 ns 1.097 0 1.075",
    "c_N1R R 0.94 1.000 0.84 1.000",
    "c_PN1R P ns 1.278 1 1.225",
    "c_PN1R N1 ns 1.000 0.02 0.940",
    "c_PN1R R 0.94 1.096 0.66 1.080",
    "c_PN2R P ns e2p 0,1|0.02,0.98 e2p",
    "c_PN2R N2 ns 1.013 0,1|0.98,0.02 0.942",
    "c_PN2R R 0.94 1.115 0.77 1.148",
    "c_D P ns 1.000 1 1.002",
    "c_D N1 ns 0.461 0.05 0.397",
    "c_D N2 ns 1.911 0.04 1.836",
    "c_D R 0.94 1.000 0.75 1.004",
    "f_N1R N1 0.83 1.012 1 1.196",
    "f_N1R R ns 0.982 0.15,1|0.60,0.40 0.719",
    "f_PN1R P ns 1.034 0 1.571",
    "f_PN1R N1 0.82 1.000 1 1.000",
    "f_PN1R R ns 1.000 0.37,1|0.77,0.23 1.021",
    "f_PN2R P ext ext 0 e2p",
    "f_PN2R N2 0.82 1.015 1 1.013",
    "f_PN2R R ns 0.983 0.23,1|0.75,0.25 0.994",
    "f1_D P ns 1.153 0 1.964",
    "f1_D N1 0.80 1.142 1 1.232",
    "f1_D N2 ns 0.760 1 0.609",
    "f1_D R ns 1.028 0.35,1|0.83,0.17 1.062",
    "f2_D P ns 0.812 0 1.216",
    "f2_D N1 ns 0.749 1 0.000",
    "f2_D N2 0.80 1.424 1 2.689",
    "f2_D R ns 0.950 0.23,1|0.74,0.26 0.810",
    "x_PN1R P ns 1.002 1 1.335",
    "x_PN1R N1 ns 0.999 1 0.953",
    "x_PN1R R ns 1.001 0.24,0.97|0.56,0.44 1.056",
    "x_PN2R P ext ext 1 e2p",
    "x_PN2R N2 ns 1.000 1 0.951",
    "x_PN2R R ns 1.001 0.24,0.89|0.45,0.55 1.076",
    "x_D P ns 0.990 1 1.027",
    "x_D N1 ns 0.987 1 0.035",
    "x_D N2 ns 1.021 1 2.467",
    "x_D R ns 0.998 0.25,0.90|0.44,0.56 0.883")
  x <- do.call(rbind, strsplit(rows, " "))
  long <- function(strategy, t1, t2) {
    data.frame(cell = x[, 1], species = x[, 2], strategy = strategy, t1 = x[, t1],
               t2 = x[, t2])
  }
  rbind(long("passive", 3, 4), long("habitat", 5, 6))
}

# a target of Table 1 as a mean propensity (NA for "ext")
rep_t1_value <- function(t1) {
  vapply(t1, function(s) {
    if (s == "ext") return(NA_real_)
    if (s == "ns") return(0.5)
    if (!grepl("|", s, fixed = TRUE)) return(as.numeric(s))
    part <- lapply(strsplit(strsplit(s, "|", fixed = TRUE)[[1]], ","), as.numeric)
    sum(part[[1]] * part[[2]])
  }, numeric(1), USE.NAMES = FALSE)
}

# ---- the design ----

rep_cells <- function() {
  data.frame(cell = c("c_R", "c_N1R", "c_PN1R", "c_PN2R", "c_D", "f_N1R", "f_PN1R", "f_PN2R",
                      "f1_D", "f2_D", "x_PN1R", "x_PN2R", "x_D"),
             what = c("c", "c", "c", "c", "c", "f1", "f1", "f2", "f1", "f2", "x", "x", "x"),
             module = c("R", "N1R", "PN1R", "PN2R", "D", "N1R", "PN1R", "PN2R", "D", "D",
                        "PN1R", "PN2R", "D"))
}

rep_modules <- list(R = "R", N1R = c("R", "N1"), PN1R = c("R", "N1", "P"),
                    PN2R = c("R", "N2", "P"), D = mcp_species)

# the configuration of a module, in the form that ref_*() take: every patch is its own
# "type", so that c, f1, f2 and x hold one value per patch
rep_config <- function(module, strategy = c("passive", "habitat"), np = 16,
                       prop = seq(0, 1, 0.05)) {
  strategy <- match.arg(strategy)
  present <- stats::setNames(mcp_species %in% rep_modules[[module]], mcp_species)
  par <- list(module = module, c = rep(2, np), d = 0.2, a11 = 0.5, a12 = 0.45, b1 = 0.1,
              b2 = 0.1, f1 = rep(0.2, np), f2 = rep(0.2, np), m11 = 0.32, m21 = 0.2, n = 0.1,
              x = rep(0.05, np), present = present)
  list(par = par, type = seq_len(np), rows = 4, cols = np / 4, extent = "directed",
       strategy = strategy, surv = 1,
       prop = lapply(present, function(here) if (here) prop else 0))
}

# the start of a replicate and the draws of the parameter `what` (generations x patches)
rep_draw <- function(what, n_gen, seed, np = 16) {
  set.seed(seed)
  start <- stats::setNames(1 + stats::rnorm(4, 0, 0.2), mcp_species)
  value <- switch(what,
                  c = matrix(stats::rnorm(n_gen * np, 2, 0.5), n_gen, np),
                  f1 = , f2 = pmax(matrix(stats::rnorm(n_gen * np, 0.2, 0.1), n_gen, np), 0.001),
                  x = pmax(matrix(stats::rnorm(n_gen * np, 0.05, 0.025), n_gen, np), 0.001))
  list(start = start, what = what, value = value)
}

# abundances at the start: one value per species in every patch and lineage
rep_start <- function(cfg, value) {
  np <- length(cfg$type)
  lapply(stats::setNames(mcp_species, mcp_species), function(s) {
    if (!cfg$par$present[[s]]) return(matrix(0, np, 1))
    matrix(value[[s]], np, length(cfg$prop[[s]]))
  })
}

# ---- the reference with parameters by generation ----

# the state of the engine after n_gen steps, by ref_*(): one regulation with the parameters
# of generation 1, dispersal and regulation with those of each generation from 2 to n_gen,
# and one dispersal with those of n_gen
rep_reference <- function(state, cfg, draws, n_gen) {
  at <- function(g) {
    cfg$par[[draws$what]] <- draws$value[g, ]
    cfg
  }
  state <- ref_regulate(state, at(1))
  for (g in seq_len(n_gen)[-1]) {
    now <- at(g)
    state <- ref_regulate(ref_disperse_all(state, now), now)
  }
  ref_disperse_all(state, at(n_gen))
}

# ---- the engine ----

# a run of the design in mc_dynamics(); `draws` from rep_draw(), or NULL without noise.
# Returns the species of each lineage, the abundances at the end (patches x lineages) and,
# with `last`, the history of the last `last` steps
rep_engine <- function(start, cfg, draws = NULL, n_gen, last = 0) {
  par <- cfg$par
  sp <- mcp_species[par$present]
  attack <- eff <- alpha <- matrix(0, 4, 4, dimnames = list(mcp_species, mcp_species))
  attack["N1", "R"] <- par$a11
  attack["N2", "R"] <- par$a12
  attack["P", "N1"] <- par$m11
  attack["P", "N2"] <- par$m21
  eff["N1", "R"] <- par$b1
  eff["N2", "R"] <- par$b2
  eff["P", c("N1", "N2")] <- par$n
  alpha["R", "R"] <- par$d
  mort <- cbind(R = 0, N1 = par$f1, N2 = par$f2, P = par$x)
  r <- cbind(R = exp(par$c), N1 = 1, N2 = 1, P = 1)
  lin <- dispersal_lineages(sp, cfg$prop[sp], alpha = alpha[sp, sp, drop = FALSE],
                            attack = attack[sp, sp, drop = FALSE],
                            efficiency = eff[sp, sp, drop = FALSE],
                            mortality = mort[, sp, drop = FALSE], r = r[, sp, drop = FALSE])
  owner <- lin$lineages$species
  r_arg <- lin$r
  m_arg <- lin$mortality
  if (!is.null(draws)) {
    cols <- which(owner == c(c = "R", f1 = "N1", f2 = "N2", x = "P")[[draws$what]])
    value <- draws$value
    if (draws$what == "c") {
      base_r <- lin$r
      r_arg <- function(step) {
        base_r[, cols] <- exp(value[step, ])
        base_r
      }
    } else {
      base_m <- lin$mortality
      m_arg <- function(step) {
        base_m[, cols] <- value[step, ]
        base_m
      }
    }
  }
  troph <- trophic_control(lin$attack, efficiency = lin$efficiency, mortality = m_arg,
                           basal = "ricker", deterministic = TRUE, threshold = 0)
  initial <- do.call(cbind, start[sp])
  colnames(initial) <- lin$species
  out <- mc_dynamics(r_arg, lin$alpha, dispersal = lin$dispersal, n_steps = n_gen,
                     seed_steps = numeric(0),
                     disp_matrix = mcp_kernel(cfg$extent, cfg$rows, cfg$cols),
                     record_steps = if (last > 0) seq(n_gen - last + 1, n_gen),
                     initial = initial, species = lin$species, trophic = troph,
                     dispersal_rule = if (cfg$strategy == "passive") "passive" else
                       "habitat_selection",
                     disperser_survival = cfg$surv)
  list(owner = owner, propensity = lin$lineages$propensity, abundance = out$abundance,
       history = out$history)
}

# the statistics of one run: abundance per patch of each species over the last steps, and
# the mean propensity and the frequencies of the types at the end (NA where not defined)
rep_statistics <- function(run, prop = seq(0, 1, 0.05)) {
  np <- nrow(run$abundance)
  last <- dim(run$history)[3]
  per_lineage <- rowSums(aperm(run$history, c(2, 1, 3)), dims = 1) / (np * last)
  abundance <- propensity <- stats::setNames(rep(NA_real_, 4), mcp_species)
  frequency <- matrix(NA_real_, 4, length(prop), dimnames = list(mcp_species, format(prop)))
  for (s in unique(run$owner)) {
    mine <- run$owner == s
    abundance[s] <- sum(per_lineage[mine])
    total <- colSums(run$abundance[, mine, drop = FALSE])
    if (sum(total) > 0) {
      frequency[s, ] <- total / sum(total)
      propensity[s] <- sum(frequency[s, ] * run$propensity[mine])
    }
  }
  list(abundance = abundance, propensity = propensity, frequency = frequency)
}

# ---- R0 ----

rep_r0 <- function(n_gen = 500, cores = 6) {
  g <- expand.grid(what = c("c", "f1", "x"), strategy = c("passive", "habitat"),
                   stringsAsFactors = FALSE)
  diff <- parallel::mclapply(seq_len(nrow(g)), function(i) {
    cfg <- rep_config("D", g$strategy[i])
    draws <- rep_draw(g$what[i], n_gen, seed = 1)
    start <- rep_start(cfg, draws$start)
    eng <- rep_engine(start, cfg, draws, n_gen)$abundance
    ref <- do.call(cbind, rep_reference(start, cfg, draws, n_gen)[mcp_species])
    small <- abs(ref) < 1e-12
    c(rel = max(abs(eng - ref)[!small] / abs(ref)[!small]),
      abs_small = max(abs(eng - ref)[small], 0), cells_small = sum(small))
  }, mc.cores = cores)
  g <- cbind(g, do.call(rbind, diff))
  g$pass <- g$rel < 1e-8 & g$abs_small < 1e-12
  g
}

# ---- the runs ----

rep_baseline <- function(module, n_gen = 50000, last = 5000) {
  cfg <- rep_config(module, "passive")
  start <- rep_start(cfg, stats::setNames(rep(1, 4), mcp_species))
  rep_statistics(rep_engine(start, cfg, NULL, n_gen, last))$abundance
}

rep_one <- function(cell, strategy, replicate, n_gen = 50000, last = 5000) {
  cells <- rep_cells()
  j <- match(cell, cells$cell)
  cfg <- rep_config(cells$module[j], strategy)
  draws <- rep_draw(cells$what[j], n_gen, seed = 20240000 + 1000 * j + replicate)
  rep_statistics(rep_engine(rep_start(cfg, draws$start), cfg, draws, n_gen, last))
}

# all the scenarios, one rds per scenario in `dir`; those already there are not run again
rep_main <- function(dir, replicates = 100, n_gen = 50000, last = 5000, cores = 8,
                     log = file.path(dir, "progress.log")) {
  say <- function(...) cat(format(Sys.time()), ..., "\n", file = log, append = TRUE)
  file <- file.path(dir, "baseline.rds")
  if (!file.exists(file)) {
    base <- parallel::mclapply(names(rep_modules), rep_baseline, n_gen = n_gen, last = last,
                               mc.cores = min(cores, 5))
    saveRDS(stats::setNames(base, names(rep_modules)), file, version = 2)
    say("baseline done")
  }
  sc <- merge(rep_cells(), data.frame(strategy = c("passive", "habitat")))
  for (i in seq_len(nrow(sc))) {
    file <- file.path(dir, paste0(sc$cell[i], "_", sc$strategy[i], ".rds"))
    if (file.exists(file)) next
    started <- Sys.time()
    out <- parallel::mclapply(seq_len(replicates), function(k) {
      rep_one(sc$cell[i], sc$strategy[i], k, n_gen, last)
    }, mc.cores = cores, mc.preschedule = FALSE)
    failed <- !vapply(out, is.list, logical(1))
    if (any(failed)) {
      say(sc$cell[i], sc$strategy[i], "FAILED in", sum(failed), "replicates:",
          as.character(out[failed][[1]]))
      next
    }
    saveRDS(out, file, version = 2)
    say(sc$cell[i], sc$strategy[i], "done in",
        format(round(difftime(Sys.time(), started, units = "mins"), 1)))
  }
  invisible(dir)
}

# ---- summaries and criteria ----

# one row per cell x species x strategy, with the targets and ours
rep_summary <- function(dir) {
  base <- readRDS(file.path(dir, "baseline.rds"))
  cells <- rep_cells()
  tg <- rep_targets()
  tg$t1_value <- rep_t1_value(tg$t1)
  tg$t2_value <- suppressWarnings(as.numeric(tg$t2))
  tg$baseline <- tg$abundance <- tg$propensity <- tg$replicates <- NA_real_
  frequency <- list()
  for (key in unique(paste(tg$cell, tg$strategy))) {
    rows <- which(paste(tg$cell, tg$strategy) == key)
    runs <- readRDS(file.path(dir, paste0(sub(" ", "_", key), ".rds")))
    ab <- rowMeans(vapply(runs, `[[`, numeric(4), "abundance"))
    pr <- vapply(runs, `[[`, numeric(4), "propensity")
    fr <- Reduce(`+`, lapply(runs, function(x) replace(x$frequency, is.na(x$frequency), 0)))
    defined <- rowSums(!is.na(pr))
    frequency[[sub(" ", "_", key)]] <- fr / defined
    s <- tg$species[rows]
    tg$abundance[rows] <- ab[s]
    tg$propensity[rows] <- ifelse(defined[s] > 0, rowMeans(pr, na.rm = TRUE)[s], NA)
    tg$replicates[rows] <- defined[s]
    tg$baseline[rows] <- base[[cells$module[match(tg$cell[rows[1]], cells$cell)]]][s]
  }
  tg$ratio <- ifelse(tg$baseline >= 1e-3, tg$abundance / tg$baseline, NA)
  list(table = tg, frequency = frequency, baseline = do.call(rbind, base))
}

rep_category <- function(ratio) {
  ifelse(ratio > 1.02, "inflated", ifelse(ratio < 0.98, "depressed", "unchanged"))
}

# the criteria R1 to R3 from the table of rep_summary()
rep_criteria <- function(tg) {
  tg$r1_diff <- abs(tg$propensity - tg$t1_value)
  tg$r1_ok <- ifelse(is.na(tg$t1_value), NA, !is.na(tg$r1_diff) & tg$r1_diff <= 0.1)
  numeric_cell <- !is.na(tg$t2_value)
  tg$category <- rep_category(tg$ratio)
  tg$t2_category <- rep_category(tg$t2_value)
  tg$r2a_ok <- ifelse(numeric_cell, !is.na(tg$ratio) & tg$category == tg$t2_category, NA)
  tg$r2b_ok <- ifelse(numeric_cell, !is.na(tg$ratio) & abs(tg$ratio - tg$t2_value) <= 0.1, NA)
  absent <- tg$abundance < 1e-3
  tg$r2c_ok <- ifelse(tg$t2 == "ext", absent,
                      ifelse(tg$t2 == "e2p", tg$baseline < 1e-3 & !absent, NA))
  by_strategy <- do.call(rbind, lapply(c("passive", "habitat"), function(s) {
    x <- tg[tg$strategy == s, ]
    out <- data.frame(strategy = s,
                      r1_cells = sum(!is.na(x$r1_ok)), r1_share = mean(x$r1_ok, na.rm = TRUE),
                      r2_cells = sum(!is.na(x$r2a_ok)),
                      r2a_share = mean(x$r2a_ok, na.rm = TRUE),
                      r2b_share = mean(x$r2b_ok, na.rm = TRUE),
                      r2c_cells = sum(!is.na(x$r2c_ok)),
                      r2c_match = sum(x$r2c_ok, na.rm = TRUE))
    out$R1 <- out$r1_share >= 0.8
    out$R2a <- out$r2a_share >= 0.8
    out$R2b <- out$r2b_share >= 0.8
    out$R2c <- out$r2c_match == out$r2c_cells
    out$R2 <- out$R2a && out$R2b && out$R2c
    out
  }))
  # R3: the cells with a number in Table 2 for both strategies
  pas <- tg[tg$strategy == "passive", ]
  hab <- tg[tg$strategy == "habitat", ]
  hab <- hab[match(paste(pas$cell, pas$species), paste(hab$cell, hab$species)), ]
  both <- !is.na(pas$t2_value) & !is.na(hab$t2_value)
  distortion <- function(p, h, use) {
    c(cells = sum(use), mean_passive = mean(abs(p[use] - 1)),
      mean_habitat = mean(abs(h[use] - 1)),
      outside_passive = sum(p[use] < 0.98 | p[use] > 1.02),
      outside_habitat = sum(h[use] < 0.98 | h[use] > 1.02))
  }
  ours <- distortion(pas$ratio, hab$ratio, both & !is.na(pas$ratio) & !is.na(hab$ratio))
  article <- distortion(pas$t2_value, hab$t2_value, both)
  list(table = tg, by_strategy = by_strategy, r3 = rbind(ours = ours, article = article),
       R3_larger = unname(ours["mean_habitat"] > ours["mean_passive"]),
       R3_more_frequent = unname(ours["outside_habitat"] > ours["outside_passive"]),
       R3 = unname(ours["mean_habitat"] > ours["mean_passive"] &&
                     ours["outside_habitat"] > ours["outside_passive"]))
}

if (sys.nframe() == 0) {
  suppressMessages(devtools::load_all(quiet = TRUE))
  options(comdynamite.cite = FALSE)
  args <- commandArgs(trailingOnly = TRUE)
  dir <- args[1]
  what <- args[-1]
  file <- "data-raw/replication_mcpeek2024.rds"
  res <- if (file.exists(file)) readRDS(file) else list()
  if ("r0" %in% what) {
    res$R0 <- rep_r0()
    print(res$R0)
    cat("R0:", all(res$R0$pass), "\n")
  }
  if ("main" %in% what) {
    started <- Sys.time()
    rep_main(dir)
    res$elapsed_hours <- as.numeric(difftime(Sys.time(), started, units = "hours"))
  }
  if ("eval" %in% what) {
    res$summary <- rep_summary(dir)
    res$criteria <- rep_criteria(res$summary$table)
    print(res$criteria)
  }
  saveRDS(res, file, version = 2)
}
