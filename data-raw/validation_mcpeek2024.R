# Validation of habitat selection and of the evolution of dispersal propensity in the engine
# (roadmap, block I, item (b)) against McPeek, Resetarits & Holt (2024), Phil. Trans. R. Soc. B
# 379: 20230126, doi 10.1098/rstb.2023.0126.
#
# Model. Discrete time; the per capita fitness of a species in a patch is shared by its
# lineages and depends on the totals of the species there:
#   R:  exp(c - d R - a11 N1 - a12 N2)
#   Ni: exp(bi a1i R - mi1 P - fi)
#   P:  exp(n (m11 N1 + m21 N2) - x)
# on a torus of rows x cols patches of two types, with c, f and x by type of patch. Each
# generation: fitnesses, dispersal of every species, fitnesses again, regulation. Dispersers
# of a lineage are its abundance times its propensity. Extents: pool (all patches, the source
# included), local (the 8 neighbours) and directed (every other patch). With habitat
# selection, the dispersers that test a patch settle there only if the fitness of their
# species, before dispersal, is strictly greater than in their patch, and otherwise return;
# all pay the survival of dispersers. This file holds (i) ref_*(), a transcription in plain R
# loops of those dynamics from the authors' Java code (CC BY 4.0; modules Disperse1R1N,
# Disperse1R1N1P and Disperse1R2N1P), independent of the engine, and (ii) the same model in
# mc_dynamics(), with dispersal_lineages(), trophic_control(basal = "ricker") and
# dispersal_rule. Environmental noise (SD 0 by default in the Java code) is not modelled.
#
# Order of events. The Java code disperses and then regulates; the engine reproduces and
# then disperses. An engine run of T steps from y equals, in the reference, one regulation of
# y, T - 1 generations and one dispersal, which is how V1 compares them; the census of the
# engine is after dispersal and that of the Java code after regulation.
#
# V1, equivalence (criterion fixed before running): in deterministic mode (threshold 0), the
# abundance of every patch x lineage after 500 steps of the engine differs from the reference
# by less than 1e-8 in relative value, |engine - reference| / |reference|, in each of 30
# cases: modules 1R1N, 1R1N1P and diamond; passive dispersal with the
# extents local, directed and pool, and habitat selection with local and directed; survival of
# dispersers 1 and 0.9. Each species has four lineages (propensities 0, 0.05, 0.3 and 1). Grid
# of 4 x 4, half of the patches of type 2 (layout drawn with seed 1), parameters of the
# diamond (c = 2 and 1, d = 0.2, a11 = 0.5, a12 = 0.45, b = 0.1, f = 0.2, m11 = 0.32,
# m21 = 0.2, n = 0.1, x = 0.05 and 2.8; m11 = 0.3 in 1R1N1P, as in its module). Abundances at
# the start are drawn from U(0.5, 1.5) for each patch and lineage (seed 2), and not equal in
# all patches as in the Java code: with equal starts, patches of the same type stay equal and
# the strict comparison of their fitnesses then depends on the order of floating-point sums,
# in the Java code as in any other implementation. V1b repeats the 30 cases with the start of
# the Java code (1 in every patch and lineage); it is reported with the same threshold but is
# not part of the criterion, for that reason.
# Amendment to the measure of V1, made after a development run of a few cases and before the
# full run (declared): where the exact abundance is 0 (the lineage with propensity 1 in a patch
# that all its dispersers leave, and extinct populations), the engine gives 0 and the
# reference, which sums the dispersers destination by destination as the Java code does,
# leaves cancellation residues of up to 4e-16, so that the relative difference there is 1 or
# undefined. The relative difference is therefore taken over the cells where the reference is
# 1e-12 or more, and in the other cells the absolute difference must be below 1e-12. The same
# development run showed that V1b fails with the directed extent and habitat selection, for
# the reason given above: in the reference, patches of the same type differ by 1e-16 after
# one generation and by 0.1 after four, while in the engine they stay equal.
#
# V2, the claims of the abstract (criteria fixed before running; committed before the first
# run of V2). Diamond with its defaults on the 4 x 4 grid above, extents local and directed,
# survival 1 and 0.9 (4 scenarios for each strategy), starts from U(0.5, 1.5) as in V1
# (seed 3), 20000 generations, engine in deterministic mode with threshold 0.
#   Distortion. With one lineage per species (propensity 0.1), D of species s in patches of
#   type t is (A - I) / I, with A the abundance per patch of type t in the metacommunity and I
#   that of the same patches without dispersal (propensity 0), both averaged over the last
#   5000 generations. D is not defined where the species does not persist in isolation
#   (I < 1e-6); those cells are left out of the maximum and of the mean below, and listed.
#   V2a: with passive dispersal, max |D| > 0.05 in each of the 4 scenarios.
#   V2b: the mean of |D| over species and types of patch is larger with habitat selection
#        than with passive dispersal in at least 3 of the 4 scenarios.
#   V2c: with 21 lineages per species (propensities 0 to 1 by 0.05), the mean propensity of a
#        species (weighted by abundance, over all patches, at generation 20000) differs
#        between the two strategies by more than 0.1 in at least two of the four species, in
#        both extents (survival 0.9).
# The criteria are evaluated on the engine, at its census (after dispersal). Declared before
# running, as a check and with no criterion of its own: the same statistics from the
# reference, at the census of the Java code (after regulation). Everything is reported,
# failures included; any analysis added after seeing the results is marked post hoc.
#
# Result (2026-12-02, single run; V2 took 1.7 minutes on 8 cores).
# V1 passed in the 30 cases: the largest relative difference was 6.1e-14 (directed extent,
# habitat selection, survival 1, module 1R1N) and the largest absolute difference in the cells
# below 1e-12 was 4.4e-16. V1b passed in the 24 cases with passive dispersal or the local
# extent (at most 1.4e-14) and failed in the 6 with the directed extent and habitat selection
# (relative differences from 0.77 to 3.7e3), as the development run had shown.
# V2a passed: with passive dispersal, max |D| was 1.57 (local) and 1.54 (directed) with
# survival 1, and 1.31 and 1.28 with survival 0.9. N2 and the predator went extinct in the
# patches of type 1 (D = -1), where they persist in isolation, and N1 more than doubled in
# both types of patch. D was not defined for N2 and P in the patches of type 2, where neither
# persists in isolation.
# V2b failed, in the direction opposite to the criterion: the mean |D| was smaller with
# habitat selection in the 4 scenarios, 0.022 against 0.866 (local) and 0.023 against 0.863
# (directed) with survival 1, and 0.416 against 0.796 and 0.427 against 0.793 with survival
# 0.9. With survival 1 no species changed by more than 5% under habitat selection; with
# survival 0.9, N2 went extinct in the patches of type 1 and N1 rose there by 91%.
# V2c failed: no species differed by more than 0.1 between the strategies, in either extent.
# With passive dispersal the mean propensity fell below 1e-17 in the four species; with
# habitat selection it stayed at 0.037 in N1 and 0.050 in N2 (both extents) and fell below
# 1e-39 in R and P, so the differences were 0.037 and 0.050.
# The reference at the census of the Java code gave the same outcome for the three criteria:
# max |D| with passive dispersal from 1.16 to 1.41; mean |D| of 0.022, 0.025, 0.410 and 0.420
# with habitat selection against 0.851, 0.848, 0.786 and 0.784 with passive dispersal;
# differences in mean propensity of 0.037 (N1) and 0.050 (N2).

mcp_species <- c("R", "N1", "N2", "P")

# parameters of a module; c, f and x by type of patch
mcp_par <- function(module = c("diamond", "1R1N1P", "1R1N")) {
  module <- match.arg(module)
  list(module = module, c = c(2, 1), d = 0.2, a11 = 0.5, a12 = 0.45, b1 = 0.1, b2 = 0.1,
       f1 = c(0.2, 0.2), f2 = c(0.2, 0.2), m11 = if (module == "1R1N1P") 0.3 else 0.32,
       m21 = 0.2, n = 0.1, x = c(0.05, 2.8),
       present = c(R = TRUE, N1 = TRUE, N2 = module == "diamond", P = module != "1R1N"))
}

# types of the patches (1 or 2), by row of the grid
mcp_layout <- function(rows = 4, cols = 4, fraction2 = 0.5, seed = 1) {
  set.seed(seed)
  np <- rows * cols
  sample(rep(2:1, c(round(fraction2 * np), np - round(fraction2 * np))))
}

# patches that the dispersers of patch i test with the local extent: the 8 neighbours on the
# torus, as in the Java code (a neighbour that wraps onto the source is skipped)
mcp_neighbours <- function(i, rows, cols) {
  r0 <- (i - 1) %/% cols
  c0 <- (i - 1) %% cols
  out <- integer(0)
  for (dr in -1:1) {
    for (dc in -1:1) {
      j <- ((r0 + dr) %% rows) * cols + (c0 + dc) %% cols + 1
      if (j != i) out <- c(out, j)
    }
  }
  out
}

# ---- reference: plain R, independent of the engine ----

# fitness of each species in each patch (patches x 4) from the state (a list of patches x
# lineages matrices, one per species)
ref_fitness <- function(state, par, type) {
  tot <- vapply(state, rowSums, numeric(length(type)))
  w <- matrix(0, length(type), 4, dimnames = list(NULL, mcp_species))
  for (i in seq_along(type)) {
    w[i, "R"] <- exp(par$c[type[i]] - par$d * tot[i, "R"] - par$a11 * tot[i, "N1"] -
                       par$a12 * tot[i, "N2"])
    w[i, "N1"] <- exp(par$b1 * (par$a11 * tot[i, "R"]) - par$m11 * tot[i, "P"] -
                        par$f1[type[i]])
    w[i, "N2"] <- exp(par$b2 * (par$a12 * tot[i, "R"]) - par$m21 * tot[i, "P"] -
                        par$f2[type[i]])
    w[i, "P"] <- exp(par$n * (par$m11 * tot[i, "N1"] + par$m21 * tot[i, "N2"]) -
                       par$x[type[i]])
  }
  w
}

# dispersal of one species: `pop` (patches x lineages), propensities, survival and the
# fitness `w` of the species in each patch before dispersal
ref_disperse <- function(pop, prop, surv, w, extent, strategy, rows, cols) {
  np <- rows * cols
  if (extent == "pool") {
    pool <- numeric(length(prop))
    for (i in seq_len(np)) {
      num <- prop * pop[i, ]
      pop[i, ] <- pop[i, ] - num
      pool <- pool + surv * num
    }
    for (i in seq_len(np)) pop[i, ] <- pop[i, ] + pool / np
    return(pop)
  }
  em <- imm <- matrix(0, np, length(prop))
  for (i in seq_len(np)) {
    dispersers <- prop * pop[i, ]
    dest <- if (extent == "local") mcp_neighbours(i, rows, cols) else seq_len(np)[-i]
    share <- if (extent == "local") dispersers / 8 else dispersers / (np - 1)
    if (strategy == "passive") em[i, ] <- em[i, ] + dispersers
    for (j in dest) {
      if (strategy == "passive") {
        imm[j, ] <- imm[j, ] + surv * share
      } else if (w[j] > w[i]) {
        imm[j, ] <- imm[j, ] + surv * share
        em[i, ] <- em[i, ] + share
      } else {
        imm[i, ] <- imm[i, ] + surv * share
        em[i, ] <- em[i, ] + share
      }
    }
  }
  pop + imm - em
}

ref_disperse_all <- function(state, cfg) {
  w <- ref_fitness(state, cfg$par, cfg$type)
  for (s in mcp_species) {
    state[[s]] <- ref_disperse(state[[s]], cfg$prop[[s]], cfg$surv, w[, s], cfg$extent,
                               cfg$strategy, cfg$rows, cfg$cols)
  }
  state
}

ref_regulate <- function(state, cfg) {
  w <- ref_fitness(state, cfg$par, cfg$type)
  for (s in mcp_species) state[[s]] <- state[[s]] * w[, s]
  state
}

# n_gen generations of the Java code from `state`; with `last`, also the abundance of each
# species in each patch averaged over the last `last` generations, after regulation.
# With census = "engine": one regulation, n_gen - 1 generations and one dispersal, i.e. the
# state of the engine after n_gen steps
ref_run <- function(state, cfg, n_gen, last = 0, census = c("java", "engine")) {
  census <- match.arg(census)
  total <- matrix(0, length(cfg$type), 4, dimnames = list(NULL, mcp_species))
  if (census == "engine") state <- ref_regulate(state, cfg)
  for (g in seq_len(n_gen - (census == "engine"))) {
    state <- ref_regulate(ref_disperse_all(state, cfg), cfg)
    if (g > n_gen - last) total <- total + vapply(state, rowSums, numeric(length(cfg$type)))
  }
  if (census == "engine") state <- ref_disperse_all(state, cfg)
  list(state = state, mean = if (last > 0) total / last)
}

# ---- the configuration shared by the reference and the engine ----

# prop: propensities of the lineages of each present species (the same for all)
mcp_config <- function(module = "diamond", extent = "local", strategy = "passive", surv = 1,
                       prop = 0.1, rows = 4, cols = 4, type = mcp_layout(rows, cols)) {
  par <- mcp_par(module)
  list(par = par, type = type, rows = rows, cols = cols, extent = extent, strategy = strategy,
       surv = surv,
       prop = lapply(stats::setNames(par$present, mcp_species),
                     function(here) if (here) prop else 0))
}

# abundances at the start: a list of patches x lineages matrices; absent species are one
# lineage of zeros. `equal`: 1 everywhere, as in the Java code; otherwise U(0.5, 1.5)
mcp_start <- function(cfg, seed, equal = FALSE) {
  set.seed(seed)
  np <- length(cfg$type)
  lapply(stats::setNames(mcp_species, mcp_species), function(s) {
    k <- length(cfg$prop[[s]])
    if (!cfg$par$present[[s]]) return(matrix(0, np, 1))
    if (equal) matrix(1, np, k) else matrix(stats::runif(np * k, 0.5, 1.5), np, k)
  })
}

# the dispersal matrix of an extent
mcp_kernel <- function(extent, rows, cols) {
  np <- rows * cols
  if (extent == "pool") return(matrix(1 / np, np, np))
  if (extent == "directed") return((1 - diag(np)) / (np - 1))
  d <- matrix(0, np, np)
  for (i in seq_len(np)) for (j in mcp_neighbours(i, rows, cols)) d[i, j] <- d[i, j] + 1 / 8
  d
}

# ---- the engine ----

# the same run in mc_dynamics(); returns the lineages, the abundances at the end and, with
# `last`, their mean over the last `last` steps (patches x lineages)
engine_run <- function(start, cfg, n_gen, last = 0) {
  par <- cfg$par
  sp <- mcp_species[par$present]
  np <- length(cfg$type)
  attack <- eff <- alpha <- matrix(0, 4, 4, dimnames = list(mcp_species, mcp_species))
  attack["N1", "R"] <- par$a11
  attack["N2", "R"] <- par$a12
  attack["P", "N1"] <- par$m11
  attack["P", "N2"] <- par$m21
  eff["N1", "R"] <- par$b1
  eff["N2", "R"] <- par$b2
  eff["P", c("N1", "N2")] <- par$n
  alpha["R", "R"] <- par$d
  mort <- cbind(R = 0, N1 = par$f1[cfg$type], N2 = par$f2[cfg$type], P = par$x[cfg$type])
  r <- cbind(R = exp(par$c[cfg$type]), N1 = 1, N2 = 1, P = 1)
  lin <- dispersal_lineages(sp, cfg$prop[sp], alpha = alpha[sp, sp, drop = FALSE],
                            attack = attack[sp, sp, drop = FALSE],
                            efficiency = eff[sp, sp, drop = FALSE],
                            mortality = mort[, sp, drop = FALSE], r = r[, sp, drop = FALSE])
  troph <- trophic_control(lin$attack, efficiency = lin$efficiency,
                           mortality = lin$mortality, basal = "ricker",
                           deterministic = TRUE, threshold = 0)
  initial <- do.call(cbind, start[sp])
  colnames(initial) <- lin$species
  out <- mc_dynamics(lin$r, lin$alpha, dispersal = lin$dispersal, n_steps = n_gen,
                     seed_steps = numeric(0),
                     disp_matrix = mcp_kernel(cfg$extent, cfg$rows, cfg$cols),
                     record_steps = if (last > 0) seq(n_gen - last + 1, n_gen),
                     initial = initial, species = lin$species, trophic = troph,
                     dispersal_rule = if (cfg$strategy == "passive") "passive" else
                       "habitat_selection",
                     disperser_survival = cfg$surv)
  list(lineages = lin, abundance = out$abundance,
       mean = if (last > 0) apply(out$history, 1:2, mean))
}

# ---- V1 ----

v1_cases <- function() {
  g <- rbind(expand.grid(extent = c("local", "directed", "pool"), strategy = "passive",
                         stringsAsFactors = FALSE),
             expand.grid(extent = c("local", "directed"), strategy = "habitat",
                         stringsAsFactors = FALSE))
  g <- merge(merge(g, data.frame(surv = c(1, 0.9))),
             data.frame(module = c("1R1N", "1R1N1P", "diamond")))
  g[order(g$module, g$strategy, g$extent, -g$surv), ]
}

# the largest relative difference between the engine and the reference in one case, over the
# cells where the reference is 1e-12 or more, and the largest absolute one in the others
v1_case <- function(module, extent, strategy, surv, equal = FALSE, n_gen = 500) {
  cfg <- mcp_config(module, extent, strategy, surv, prop = c(0, 0.05, 0.3, 1))
  start <- mcp_start(cfg, seed = 2, equal = equal)
  eng <- engine_run(start, cfg, n_gen)$abundance
  ref <- do.call(cbind, ref_run(start, cfg, n_gen, census = "engine")$state[
    mcp_species[cfg$par$present]])
  small <- abs(ref) < 1e-12
  c(rel = max(abs(eng - ref)[!small] / abs(ref)[!small]),
    abs_small = max(abs(eng - ref)[small], 0))
}

v1_run <- function(equal = FALSE, cores = 8) {
  g <- v1_cases()
  diff <- parallel::mclapply(seq_len(nrow(g)), function(i) {
    v1_case(g$module[i], g$extent[i], g$strategy[i], g$surv[i], equal = equal)
  }, mc.cores = cores)
  g$max_rel_diff <- vapply(diff, `[[`, numeric(1), "rel")
  g$max_abs_diff_small <- vapply(diff, `[[`, numeric(1), "abs_small")
  g$pass <- g$max_rel_diff < 1e-8 & g$max_abs_diff_small < 1e-12
  rownames(g) <- NULL
  g
}

# ---- V2 ----

# abundance per patch of each type (types x species) from patches x lineages means
v2_by_type <- function(x, species, type) {
  tot <- vapply(mcp_species, function(s) rowSums(x[, species == s, drop = FALSE]),
                numeric(nrow(x)))
  rbind(type1 = colMeans(tot[type == 1, , drop = FALSE]),
        type2 = colMeans(tot[type == 2, , drop = FALSE]))
}

# one run of the diamond by the engine and by the reference: abundances by type of patch
# averaged over the last `last` generations, and the mean propensity of each species at the
# end
v2_one <- function(extent, strategy, surv, prop, n_gen = 20000, last = 5000) {
  cfg <- mcp_config("diamond", extent, strategy, surv, prop = prop)
  start <- mcp_start(cfg, seed = 3)
  eng <- engine_run(start, cfg, n_gen, last)
  ref <- ref_run(start, cfg, n_gen, last)
  sp <- eng$lineages$lineages$species
  weighted <- function(n, p) sum(colSums(n) * p) / sum(n)
  list(engine = v2_by_type(eng$mean, sp, cfg$type),
       reference = v2_by_type(ref$mean, mcp_species, cfg$type),
       propensity_engine = vapply(mcp_species, function(s) {
         weighted(eng$abundance[, sp == s, drop = FALSE], cfg$prop[[s]])
       }, numeric(1)),
       propensity_reference = vapply(mcp_species, function(s) {
         weighted(ref$state[[s]], cfg$prop[[s]])
       }, numeric(1)))
}

v2_run <- function(cores = 8, n_gen = 20000, last = 5000) {
  sc <- expand.grid(extent = c("local", "directed"), surv = c(1, 0.9),
                    strategy = c("passive", "habitat"), stringsAsFactors = FALSE)
  runs <- rbind(data.frame(sc, lineages = 1),
                data.frame(extent = "local", surv = 1, strategy = "passive", lineages = 0),
                data.frame(sc[sc$surv == 0.9, ], lineages = 21))
  out <- parallel::mclapply(seq_len(nrow(runs)), function(i) {
    prop <- switch(as.character(runs$lineages[i]), "0" = 0, "1" = 0.1, seq(0, 1, 0.05))
    v2_one(runs$extent[i], runs$strategy[i], runs$surv[i], prop, n_gen, last)
  }, mc.cores = cores)
  list(runs = runs, out = out)
}

# the criteria of V2 from the runs, on the engine (`which = "engine"`) or on the reference
v2_criteria <- function(v2, which = c("engine", "reference")) {
  which <- match.arg(which)
  runs <- v2$runs
  iso <- v2$out[[match(0, runs$lineages)]][[which]]
  defined <- iso >= 1e-6
  one <- which(runs$lineages == 1)
  dist <- do.call(rbind, lapply(one, function(i) {
    d <- (v2$out[[i]][[which]] - iso) / iso
    d[!defined] <- NA
    data.frame(runs[i, c("extent", "surv", "strategy")], max_abs = max(abs(d), na.rm = TRUE),
               mean_abs = mean(abs(d), na.rm = TRUE),
               stats::setNames(as.list(c(t(d))), paste0(rep(mcp_species, 2), "_type",
                                                        rep(1:2, each = 4))))
  }))
  rownames(dist) <- NULL
  pas <- dist[dist$strategy == "passive", ]
  hab <- dist[dist$strategy == "habitat", ]
  hab <- hab[match(paste(pas$extent, pas$surv), paste(hab$extent, hab$surv)), ]
  v2b <- data.frame(pas[c("extent", "surv")], passive = pas$mean_abs, habitat = hab$mean_abs,
                    larger = hab$mean_abs > pas$mean_abs)
  many <- which(runs$lineages == 21)
  key <- paste0("propensity_", which)
  prop <- do.call(rbind, lapply(many, function(i) {
    data.frame(runs[i, c("extent", "strategy")], as.list(v2$out[[i]][[key]]))
  }))
  rownames(prop) <- NULL
  v2c <- do.call(rbind, lapply(unique(prop$extent), function(e) {
    x <- prop[prop$extent == e, ]
    diff <- abs(unlist(x[x$strategy == "habitat", mcp_species]) -
                  unlist(x[x$strategy == "passive", mcp_species]))
    data.frame(extent = e, as.list(diff), species_above = sum(diff > 0.1))
  }))
  list(isolated = iso, undefined = which(!defined, arr.ind = TRUE), distortion = dist,
       V2a = all(pas$max_abs > 0.05), V2b_table = v2b, V2b = sum(v2b$larger) >= 3,
       propensity = prop, V2c_table = v2c, V2c = all(v2c$species_above >= 2))
}

if (sys.nframe() == 0) {
  suppressMessages(devtools::load_all(quiet = TRUE))
  options(comdynamite.cite = FALSE)
  args <- commandArgs(trailingOnly = TRUE)
  file <- "data-raw/validation_mcpeek2024.rds"
  res <- if (file.exists(file)) readRDS(file) else list()
  if (!length(args) || "v1" %in% args) {
    res$V1 <- v1_run()
    res$V1b <- v1_run(equal = TRUE)
    print(res$V1)
    cat("V1:", all(res$V1$pass), "\n")
    print(res$V1b)
  }
  if (!length(args) || "v2" %in% args) {
    started <- Sys.time()
    res$V2_runs <- v2_run()
    res$V2 <- v2_criteria(res$V2_runs)
    res$V2_reference <- v2_criteria(res$V2_runs, "reference")
    res$V2_elapsed <- format(Sys.time() - started)
    print(res$V2)
    print(res$V2_reference)
  }
  saveRDS(res, file, version = 2)
}
