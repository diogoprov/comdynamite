# The model of Leibold et al. (2019, PNAS 116: 2612-2617, doi:10.1073/pnas.1808615116) with
# the individual-based engine of the package, simulate_individuals(), block L of dev/ROADMAP.md.
#
# Why. data-raw/ibm_demography.R ran their demography in a prototype engine with 10
# replicates and gave their local dominance. simulate_individuals() reproduces that prototype
# seed by seed (roadmap 2zh), so this study runs their model with the function of the package,
# with 30 replicates, a control without evolution, and sweeps of dispersal and patch
# extinction, as the article "Replicating Leibold et al. (2019)" does for the population engine.
#
# Design, fixed before running (2026-12-01).
# * Landscape: landscape_grid(side = 10, disp_scale = 0.5, torus = TRUE), the kernel
#   exp(-2 distance) of their model (rho = 2) on a torus, as in their code; the kernel is
#   symmetric, so every patch draws a share m of its parental weight from the others. Patch
#   types 40 and 60, half each, placed by set.seed(1000 + replicate) and
#   sample(rep(c(40, 60), 50)), the layouts of data-raw/ibm_demography.R.
# * Species: two, with optima 40 and 60 (sigma = omega = 20); each patch starts with 400
#   individuals of its pre-adapted species.
# * Life cycle: individual_control(selection = "survival", inheritance = "sexual",
#   microsites = 600, capacity = 400, birth = 2, mortality = 0.1, microsite_sd = 2), their
#   demography; one generation is 10 time steps.
# * Genetics: evolution_control(env_var = 4, loci = list(n = 10, effect = 5, mutation =
#   1e-4)), their 10 diploid loci with founders homozygous at 4 (type 40) or 6 (type 60) loci,
#   so there is no genetic variance at the start. Control without evolution: mutation = 0.
# * Patch extinction per time step 1 - (1 - e)^(1 / 10), with e per generation.
# * Runs of 100,000 time steps (10,000 generations), recorded every 1000 steps (100
#   generations); 30 replicates per setting, replicate r with seed 1000 + r in every setting.
# Settings (m is the dispersal of simulate_individuals(); their Nm = b K m / d = 8000 m):
#   main:       m = 1.25e-3 (Nm = 10), e = 0.01, with evolution;
#   none:       as main, without evolution;
#   dispersal:  m = 1.25e-4, 3.75e-4, 3.75e-3 and 1.25e-2 (Nm = 1, 3, 30 and 100), e = 0.01;
#   extinction: e = 0, 0.001 and 0.05, m = 1.25e-3.
# 270 runs in all.
#
# Statistics.
# * Patch classes, as in data-raw/ibm_demography.R: an occupied patch is held by its
#   pre-adapted species or switched when one species has 90% or more of its individuals, and
#   shared otherwise. Pooled shares = patches of a class summed over the runs that keep both
#   species at that generation / occupied patches summed over the same runs.
# * Regional neutrality: at each record, over the occupied patches, the adjusted R^2 of patch
#   type (i) in an RDA of the Hellinger-transformed abundances (vegan::rda(),
#   vegan::RsquareAdj()) and (ii) in a linear regression of the community mean breeding value
#   (the mean over its individuals). On a torus there are no edge patches to leave out, and
#   space is not partitioned out.
# * Persistence: a run keeps both species when each has at least one individual.
#
# Hypotheses and criteria, fixed before running, on the main setting:
#   H-L1 local dominance: at generation 5000, shared patches are less than 10% of the occupied
#        patches;
#   H-L2 evolution-mediated priority effects: at generation 5000, switched patches are at
#        least 25% of the occupied patches;
#   H-L3 regional neutrality: over the records of generations 4000 to 5000, the mean adjusted
#        R^2 of patch type is below 0.2 for composition and above 0.8 for the community mean
#        breeding value (means over the runs that keep both species at each record);
#   H-L4 persistence: both species persist to generation 10,000 in at least 24 of the 30 runs
#        (80%, the prototype kept both in 9 of 10);
#   H-L5 control: without evolution, at generation 5000, the pre-adapted species holds at least
#        80% of the occupied patches.
# H-L1 to H-L3 are judged on the runs that keep both species, and are not evaluable with fewer
# than three. The sweeps are descriptive: the same statistics are reported for every setting,
# without criteria. A failure is not rescued by changing the thresholds afterwards; any
# further analysis is labelled post hoc.
#
# Results (2026-12-01, 270 runs, 5.5 h on 16 cores). All five hypotheses were supported.
#   main (28 of 30 runs kept both species at generation 5000): 50.0% of the occupied patches
#     held by the pre-adapted species, 44.0% switched and 6.0% shared (H-L1, H-L2); mean
#     adjusted R^2 of patch type 0.023 for composition and 0.943 for the community mean
#     breeding value over generations 4000 to 5000 (H-L3); both species to generation 10,000 in
#     28 of 30 runs (H-L4); 0.58 immigrant recruits per patch and generation, 418 individuals
#     per occupied patch, mean genetic variance 2.18 at the end.
#   none: the pre-adapted species held 97.6% of the occupied patches (H-L5), R^2 0.91 for
#     composition, both species in 30 of 30 runs.
#   Dispersal sweep (pre-adapted / switched / shared at generation 5000; R^2 of composition;
#   runs with both species at generation 10,000; immigrants per patch and generation):
#     Nm = 1: 49.0 / 50.6 / 0.3%, 0.008, 4 of 30, 0.05; Nm = 3: 48.7 / 49.4 / 1.9%, 0.011,
#     12 of 30, 0.17; Nm = 30: 60.1 / 27.9 / 12.0%, 0.34, 30 of 30, 1.7; Nm = 100: 98.7 /
#     0.6 / 0.8%, 0.97, 30 of 30, 5.8.
#   Extinction sweep: e = 0: 100 / 0 / 0%, R^2 1.00, 30 of 30; e = 0.001: 66.1 / 24.2 / 9.7%,
#     0.26, 30 of 30; e = 0.05: one species lost in all 30 runs (median generation 1250,
#     range 400 to 3200), so the classes at generation 5000 are not defined.
# Post hoc (not among the criteria): in main the switched share rose from 9.8% at generation
# 100 to 43.2% at generation 2000 and stayed at 44% to 47% to generation 10,000; the two runs
# that lost a species lost it at generations 3500 and 4800; with Nm = 1 the median generation
# of loss was 4300 (26 runs) and with Nm = 3 4800 (18 runs). The printout of H-L3 was changed
# after the run to show both R^2 values; the verdicts are unchanged.
#
# Run from the root of the package: Rscript data-raw/ibm_leibold_study.R. CORES, REPS, STEPS
# and SETTINGS (comma-separated names of settings) change the run for smoke tests; the
# results go to data-raw/ibm_leibold_study.rds only with the registered design.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
cores <- as.integer(Sys.getenv("CORES", max(1, parallel::detectCores() - 2)))
reps <- as.integer(Sys.getenv("REPS", "30"))
n_steps <- as.integer(Sys.getenv("STEPS", "100000"))
every <- n_steps / 100
gen_mid <- n_steps / 20   # generation 5000 of 10,000, in generations
gen_end <- n_steps / 10

settings <- rbind(
  data.frame(setting = "main", m = 1.25e-3, e = 0.01, evolve = TRUE),
  data.frame(setting = "none", m = 1.25e-3, e = 0.01, evolve = FALSE),
  data.frame(setting = paste0("Nm", c(1, 3, 30, 100)), m = c(1.25e-4, 3.75e-4, 3.75e-3, 1.25e-2),
             e = 0.01, evolve = TRUE),
  data.frame(setting = paste0("e", c(0, 0.001, 0.05)), m = 1.25e-3, e = c(0, 0.001, 0.05),
             evolve = TRUE))
only <- Sys.getenv("SETTINGS", "")
if (nzchar(only)) settings <- settings[settings$setting %in% strsplit(only, ",")[[1]], ]
registered <- reps == 30 && n_steps == 100000 && !nzchar(only)

base_landscape <- landscape_grid(side = 10, disp_scale = 0.5, torus = TRUE)
traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = c("sp1", "sp2"))
control <- individual_control(selection = "survival", inheritance = "sexual", microsites = 600,
                              capacity = 400, birth = 2, mortality = 0.1, microsite_sd = 2)

run_one <- function(s, r) {
  seed <- 1000 + r
  set.seed(seed)
  env <- sample(rep(c(40, 60), 50))
  ls <- base_landscape
  ls$env <- env
  initial <- cbind(sp1 = (env == 40) * 400L, sp2 = (env == 60) * 400L)
  evo <- evolution_control(env_var = 4, loci = list(n = 10, effect = 5,
                                                     mutation = if (s$evolve) 1e-4 else 0))
  sim <- simulate_individuals(ls, traits, initial, dispersal = s$m, n_steps = n_steps,
                              record_steps = seq(every, n_steps, by = every),
                              disturbance = 1 - (1 - s$e)^(1 / 10), evolution = evo,
                              control = control)
  list(setting = s$setting, rep = r, env = env, preadapted = ifelse(env == 40, 1L, 2L),
       history = sim$history, genetic = sim$evolution$history,
       variance = sim$evolution$variance_history, demography = sim$demography)
}

classes <- function(n, preadapted) {
  occ <- rowSums(n) > 0
  if (!any(occ)) return(c(preadapted = 0, switched = 0, shared = 0, occupied = 0))
  share <- n[occ, , drop = FALSE] / rowSums(n[occ, , drop = FALSE])
  dom <- max.col(share, ties.method = "first")
  cls <- ifelse(apply(share, 1, max) < 0.9, "shared",
                ifelse(dom == preadapted[occ], "preadapted", "switched"))
  c(table(factor(cls, c("preadapted", "switched", "shared"))), occupied = sum(occ))
}

neutrality <- function(n, g, env) {
  occ <- rowSums(n) > 0
  if (sum(occ) < 4 || length(unique(env[occ])) < 2) return(c(r2_comp = NA, r2_trait = NA))
  type <- factor(env[occ])
  hel <- sqrt(n[occ, , drop = FALSE] / rowSums(n[occ, , drop = FALSE]))
  r2c <- if (all(apply(hel, 2, stats::var) == 0)) 0 else
    vegan::RsquareAdj(vegan::rda(hel ~ type))$adj.r.squared
  w <- n[occ, , drop = FALSE]
  gm <- g[occ, , drop = FALSE]
  gm[is.na(gm)] <- 0
  cm <- rowSums(w * gm) / rowSums(w)
  r2t <- summary(stats::lm(cm ~ type))$adj.r.squared
  c(r2_comp = r2c, r2_trait = r2t)
}

summarise_run <- function(run) {
  steps <- seq(every, n_steps, by = every)
  do.call(rbind, lapply(seq_along(steps), function(i) {
    n <- run$history[, , i]
    data.frame(setting = run$setting, rep = run$rep, generation = steps[i] / 10,
               both = all(colSums(n) > 0), t(classes(n, run$preadapted)),
               t(neutrality(n, run$genetic[, , i], run$env)),
               individuals_per_occupied = sum(n) / max(sum(rowSums(n) > 0), 1),
               variance = mean(run$variance[, , i], na.rm = TRUE))
  }))
}

design <- expand.grid(i = seq_len(nrow(settings)), rep = seq_len(reps))
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(design)), function(k) {
  run <- run_one(settings[design$i[k], ], design$rep[k])
  list(summary = summarise_run(run), demography = run$demography,
       setting = run$setting, rep = run$rep)
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop("runs failed: ", res[[which(bad)[1]]])
message("runs: ", format(Sys.time() - t0))
d <- do.call(rbind, lapply(res, `[[`, "summary"))
immigrants <- do.call(rbind, lapply(res, function(x) {
  dm <- x$demography
  data.frame(setting = x$setting, rep = x$rep,
             immigrants_per_patch_generation = sum(dm[, "immigrants"]) / (100 * n_steps / 10))
}))

# summaries by setting
pooled <- function(x) {
  b <- x[x$both, ]
  c(runs_both = nrow(b), preadapted = sum(b$preadapted) / sum(b$occupied),
    switched = sum(b$switched) / sum(b$occupied), shared = sum(b$shared) / sum(b$occupied))
}
by_setting <- do.call(rbind, lapply(split(d, d$setting), function(x) {
  mid <- x[x$generation == gen_mid, ]
  end <- x[x$generation == gen_end, ]
  win <- x[x$generation >= 0.8 * gen_mid & x$generation <= gen_mid & x$both, ]
  allmid <- c(preadapted_all = sum(mid$preadapted) / sum(mid$occupied))
  data.frame(setting = x$setting[1], t(pooled(mid)), t(allmid),
             r2_comp = mean(win$r2_comp, na.rm = TRUE),
             r2_trait = mean(win$r2_trait, na.rm = TRUE),
             both_end = sum(end$both), runs = nrow(end),
             individuals_per_occupied = mean(x$individuals_per_occupied[
               x$generation > 0.9 * gen_end]),
             variance_end = mean(end$variance, na.rm = TRUE))
}))
by_setting <- merge(by_setting, aggregate(immigrants_per_patch_generation ~ setting,
                                          immigrants, mean))
rownames(by_setting) <- by_setting$setting
print(by_setting)

if (all(c("main", "none") %in% by_setting$setting)) {
  mn <- by_setting["main", ]
  ok <- mn$runs_both >= 3
  hyp <- data.frame(
    hypothesis = paste0("H-L", 1:5),
    value = c(format(mn$shared, digits = 3), format(mn$switched, digits = 3),
              paste(format(mn$r2_comp, digits = 3), format(mn$r2_trait, digits = 3), sep = " / "),
              mn$both_end, format(by_setting["none", "preadapted_all"], digits = 3)),
    supported = c(if (ok) mn$shared < 0.10 else NA, if (ok) mn$switched >= 0.25 else NA,
                  if (ok) mn$r2_comp < 0.2 && mn$r2_trait > 0.8 else NA,
                  mn$both_end >= 0.8 * mn$runs,
                  by_setting["none", "preadapted_all"] >= 0.8))
  print(hyp)
} else {
  hyp <- NULL
}
out <- list(records = d, immigrants = immigrants, by_setting = by_setting, hypotheses = hyp,
            settings = settings)
saveRDS(out, if (registered) "data-raw/ibm_leibold_study.rds" else
  file.path(tempdir(), "ibm_leibold_study.rds"))
