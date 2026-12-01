# Explicit loci with mutation from zero variance in the prototype individual-based engine
# (data-raw/ibm_prototype.R), block L of dev/ROADMAP.md: with the genetic architecture of
# Leibold et al. (2019, PNAS 116: 2612-2617, doi:10.1073/pnas.1808615116) carried by
# individuals, does the engine give their local dominance, which neither the population engine
# with loci (data-raw/loci_leibold2019.R) nor the individual engine with the infinitesimal
# model (data-raw/ibm_validation.R, V3) gave?
#
# Design, fixed before running (2026-11-30). Architecture as in data-raw/loci_leibold2019.R:
# 10 diploid loci with two alleles (0 and 1) of additive effect 5 each (the trait multiplied
# by 100), so the breeding value is 5 times the number of 1 alleles among the 20 copies; no
# standing variation at the start: the species of patch type 40 is homozygous for allele 1 at
# 4 loci and for allele 0 at the other 6, and the species of type 60 for allele 1 at 6 loci;
# free recombination (each parent passes one of its two copies of each locus, drawn
# independently); mutation flips each copy passed to an offspring with probability mu;
# phenotype = breeding value + N(0, 4). Sexual reproduction as in the sexual mode of the
# prototype (mother by Poisson fecundity, father drawn in her patch and species with weight
# equal to the growth rate of his phenotype). Landscape and demography as in
# data-raw/ibm_validation.R (V3): 10 x 10 grid, patch types 40 and 60 at random, sigma = 20,
# r_max = 5, 400 microsites per patch with lottery and non-overlapping generations, Nm = 10
# (dispersal 0.025), kernel exp(-distance / 0.5), patch extinction 0.01 per generation.
# mu in {1e-4 (theirs), 1e-3, 1e-2}, 5000 generations, 10 replicates per value, patch classes
# at generation 5000 as in data-raw/replication_leibold2019.R (dominated by the pre-adapted
# species, switched, or shared). The population engine runs the same cases with
# evolution_control(env_var = 4, loci = list(n = 10, effect = 5, mutation = mu)), lottery,
# 400 microsites, mortality 1, same seeds and patch layouts, 10 replicates per value.
#
# Hypotheses, judged for each mu separately on the runs that keep both species at generation
# 5000, with classes pooled over runs:
#   H-M1 local dominance: shared patches make up less than 10% of the occupied patches in the
#        individual engine;
#   H-M2 evolution-mediated priority effects: switched patches make up at least 25% of the
#        occupied patches in the individual engine (our reading of the regional neutrality of
#        their model, in which patch type stops predicting which species holds a patch; 25% is
#        half of the share expected if holders were independent of patch type);
#   H-M3 the share of switched patches of the individual engine is higher than that of the
#        population engine.
# The local dominance of their model requires H-M1 and H-M2 together. A hypothesis with fewer
# than three runs keeping both species in the engine it concerns is reported as not
# evaluable. Not a criterion, but checked: with mu = 0 and no dispersal, every individual
# keeps the breeding value of its species (40 or 60) for 50 generations.
#
# Result (2026-11-30, 8.6 min on 12 cores): local dominance was not obtained at any mu. All
# runs of both engines kept both species, so every hypothesis was evaluable. H-M1 was
# supported only with mu = 1e-4 (6.0% of shared patches; 13.3% with 1e-3 and 99.6% with
# 1e-2), H-M2 was not supported at any mu (switched patches 0%, 0% and 0.2%), and H-M3 was not
# supported (0% against 0%, 0% against 0.1%, 0.2% against 0.3%). The two engines gave nearly
# the same classes: with mu = 1e-4, 94.0% and 94.7% of the patches were held by the
# pre-adapted species, with a genetic variance of 2.0 at the end in both; with 1e-3, 86.7% and
# 89.7% (variance 24.3 and 19.8); with 1e-2 nearly all patches were shared (variance 105 and
# 117). The sanity check passed, and the settings without loci gave identical results before
# and after the change to the engine. With loci the individual engine took 0.024 s per
# generation on one core. Carrying the loci of Leibold et al. (2019) in individuals therefore
# seems not to explain their local dominance: at their mutation rate, stabilising selection
# removed almost all the variance in both engines and each species stayed in its own patch
# type (interpretation). The population runs used ne_ratio = 1, not the 0.5 of
# data-raw/loci_leibold2019.R.

# ---- implementation ----------------------------------------------------------------------------
#
# Choices where the design above is silent, fixed while writing the script and before the main
# run:
# * the individual engine is simulate_individuals_proto() of data-raw/ibm_prototype.R with its
#   new argument `loci` (choices on genotypes, gametes and mutation in the comment block of
#   that file), inheritance = "sexual", env_var = 4; `genetic_var` is not used with loci. The
#   initial genotypes are given explicitly: allele 1 at the first 4 (species of type 40) or 6
#   (species of type 60) loci, in both copies, allele 0 at the others;
# * the population engine is simulate_metacommunity() called as in data-raw/ibm_validation.R
#   (V3): alpha = 0.01, seed_steps = integer(0), immigration = "poisson" and, in
#   evolution_control(), ne_ratio = 1 and founder = TRUE (their defaults; not the ne_ratio =
#   0.5 of data-raw/loci_leibold2019.R). `origin` of the loci keeps its default 0, with which
#   loci_initial() of R/loci.R fixes allele 1 at the first 4 or 6 loci of the two species, the
#   same homozygous start as in the individual engine;
# * replicate r uses seed 1000 + r in both engines and for every mu: set.seed(seed), then the
#   patch types by sample(rep(c(40, 60), 50)), then the run (leibold_case() of
#   data-raw/ibm_validation.R), so a replicate has the same layout in both engines and for
#   every mu;
# * abundances recorded every 500 generations, classes from generation 5000 with
#   patch_classes() of data-raw/ibm_validation.R (dominance at 90% of the individuals of the
#   patch). A run "keeps both species" when both have at least one individual at generation
#   5000. Pooled share = sum of the patches of a class / sum of the occupied patches over
#   those runs. H-M1 and H-M2 concern the individual engine and are evaluable with at least
#   three such runs of it; H-M3 concerns both engines and needs at least three in each.
#   H-M1: shared share < 0.10; H-M2: switched share >= 0.25; H-M3: switched share of the
#   individual engine > that of the population engine (strict). "Local dominance" is supported
#   when H-M1 and H-M2 are both supported, and not evaluable when they are not evaluable;
# * mean genetic variance at the end: unweighted mean over the populations present at
#   generation 5000 of evolution$genetic_variance (individual engine: variance, n - 1, of the
#   breeding values of the individuals, NA for a population of one individual; population
#   engine: 2 effect^2 sum of p (1 - p) from the allele frequencies), then the mean over the
#   runs that keep both species (the mean over all runs is saved too);
# * sanity check: individual engine, layout of seed 1001, mu = 0, dispersal = 0, every other
#   setting as in the design (patch extinction 0.01 included), 50 generations recorded at
#   every step; it passes when the breeding value of every individual of every snapshot equals
#   the optimum of its species;
# * timing of the individual engine with loci: one run on one core before the main runs (seed
#   1001, mu = 1e-3, 200 generations, recorded once), and the seconds of every job of the main
#   run, which share the 12 cores;
# * the environment variables CORES (default 12), REPS (default 10), GENS (default 5000) and
#   TIME_GENS (default 200) exist for smoke tests. The file data-raw/ibm_loci.rds is written
#   only with the registered settings; any other run goes to a temporary file.

source("data-raw/ibm_validation.R")

loci_n <- 10
loci_effect <- 5
# allele for which the founders of each species are homozygous (species x loci)
loci_start <- rbind(sp1 = rep(c(1L, 0L), c(4, 6)), sp2 = rep(c(1L, 0L), c(6, 4)))

run_loci_individual <- function(seed, mu, n_steps, record_steps, nm = 10, disturbance = 0.01,
                                snapshots = FALSE) {
  case <- leibold_case(seed)
  sim <- simulate_individuals_proto(case$landscape, case$traits, case$initial,
                                    n_steps = n_steps, record_steps = record_steps,
                                    dispersal = nm / 400, disturbance = disturbance,
                                    microsites = 400, env_var = 4, inheritance = "sexual",
                                    loci = list(n = loci_n, effect = loci_effect,
                                                mutation = mu, initial = loci_start))
  list(case = case, history = sim$history,
       variance = mean(sim$evolution$genetic_variance, na.rm = TRUE),
       genetic = sim$evolution$genetic, allele_frequency = sim$evolution$allele_frequency,
       individuals = if (snapshots) sim$individuals)
}

run_loci_population <- function(seed, mu, n_steps, record_steps, nm = 10) {
  case <- leibold_case(seed)
  alpha <- matrix(0.01, 2, 2, dimnames = list(species, species))
  evolution <- evolution_control(env_var = 4, loci = list(n = loci_n, effect = loci_effect,
                                                          mutation = mu))
  sim <- simulate_metacommunity(case$landscape, case$traits, alpha, dispersal = nm / 400,
                                n_steps = n_steps, seed_steps = integer(0),
                                initial = case$initial, record_steps = record_steps,
                                disturbance = 0.01, recruitment = "lottery",
                                microsites = 400, mortality = 1, evolution = evolution)
  list(case = case, history = sim$history,
       variance = mean(sim$evolution$genetic_variance, na.rm = TRUE),
       genetic = sim$evolution$genetic, allele_frequency = sim$evolution$allele_frequency)
}

# one row per engine and mu: runs, runs with both species and, pooled over those, the
# occupied patches, the shares of the three classes and the mean genetic variance at the end
loci_summary <- function(runs) {
  keys <- unique(runs[, c("engine", "mu")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    sub <- runs[runs$engine == keys$engine[i] & runs$mu == keys$mu[i], ]
    both <- sub[sub$both, ]
    occ <- sum(both$occupied)
    share <- function(x) if (occ > 0) sum(x) / occ else NA_real_
    data.frame(engine = keys$engine[i], mu = keys$mu[i], runs = nrow(sub),
               runs_both = nrow(both), occupied = occ, preadapted = share(both$preadapted),
               switched = share(both$switched), shared = share(both$shared),
               variance = if (nrow(both)) mean(both$variance, na.rm = TRUE) else NA_real_,
               variance_all_runs = mean(sub$variance, na.rm = TRUE))
  }))
  out <- out[order(out$engine, out$mu), ]
  rownames(out) <- NULL
  out
}

# H-M1 to H-M3 for each mu, from the table of loci_summary()
loci_hypotheses <- function(table, min_runs = 3) {
  verdict <- function(ok, evaluable) if (!evaluable) "not evaluable" else
    if (isTRUE(ok)) "supported" else "not supported"
  do.call(rbind, lapply(sort(unique(table$mu)), function(mu) {
    ind <- table[table$engine == "individual" & table$mu == mu, ]
    pop <- table[table$engine == "population" & table$mu == mu, ]
    e_ind <- ind$runs_both >= min_runs
    e_both <- e_ind && pop$runs_both >= min_runs
    h1 <- verdict(ind$shared < 0.1, e_ind)
    h2 <- verdict(ind$switched >= 0.25, e_ind)
    data.frame(mu = mu, runs_both_individual = ind$runs_both,
               runs_both_population = pop$runs_both, shared_individual = ind$shared,
               switched_individual = ind$switched, switched_population = pop$switched,
               h_m1 = h1, h_m2 = h2, h_m3 = verdict(ind$switched > pop$switched, e_both),
               local_dominance = verdict(h1 == "supported" && h2 == "supported", e_ind))
  }))
}

# ---- main block --------------------------------------------------------------------------------

if (sys.nframe() == 0) {
  suppressMessages(devtools::load_all(".", quiet = TRUE))
  options(comdynamite.cite = FALSE)
  env_int <- function(name, default) {
    v <- Sys.getenv(name, "")
    if (nzchar(v)) as.integer(v) else as.integer(default)
  }
  cores <- env_int("CORES", 12)
  reps <- env_int("REPS", 10)
  gens <- env_int("GENS", 5000)
  time_gens <- env_int("TIME_GENS", 200)
  registered <- reps == 10L && gens == 5000L && time_gens == 200L
  mu_values <- c(1e-4, 1e-3, 1e-2)
  engines <- c("individual", "population")
  t0 <- Sys.time()

  # (a) sanity check: mu = 0, no dispersal, 50 generations
  s <- run_loci_individual(1001, mu = 0, n_steps = 50, record_steps = 1:50, nm = 0,
                           snapshots = TRUE)
  optimum <- c(sp1 = 40, sp2 = 60)
  sanity <- list(
    breeding_fixed = all(vapply(s$individuals, function(d) {
      all(d$breeding_value == optimum[d$species])
    }, logical(1))),
    individuals_checked = sum(vapply(s$individuals, nrow, integer(1))),
    individuals_end = sum(s$history[, , 50]))
  cat(sprintf("sanity (mu = 0, no dispersal, 50 generations): breeding values stay at 40 / 60 = %s (%d individuals checked over the 50 generations, %d at the end)\n",
              sanity$breeding_fixed, sanity$individuals_checked, sanity$individuals_end))

  # (b) timing of the individual engine with loci, one core
  time <- system.time(run_loci_individual(1001, mu = 1e-3, n_steps = time_gens,
                                          record_steps = time_gens))
  timing <- c(generations = time_gens, elapsed_s = unname(time["elapsed"]),
              s_per_generation = unname(time["elapsed"]) / time_gens)
  cat(sprintf("individual engine with loci, one core: %.4f s per generation (%d generations, mu = 1e-3)\n",
              timing[["s_per_generation"]], time_gens))

  # (c) both engines, three values of mu
  record <- sort(unique(c(seq_len(gens %/% 500) * 500, gens)))
  design <- expand.grid(rep = seq_len(reps), mu = mu_values, engine = engines,
                        stringsAsFactors = FALSE)
  results <- run_design(design, function(d) {
    seed <- 1000 + d$rep
    t1 <- Sys.time()
    run <- if (d$engine == "individual") {
      run_loci_individual(seed, d$mu, gens, record)
    } else {
      run_loci_population(seed, d$mu, gens, record)
    }
    seconds <- as.numeric(Sys.time() - t1, units = "secs")
    list(row = cbind(d, seed = seed, run_stats(run), seconds = seconds),
         env = run$case$env, totals = apply(run$history, c(2, 3), sum),
         final = run$history[, , dim(run$history)[3]], genetic = run$genetic,
         allele_frequency = run$allele_frequency)
  }, cores)
  runs <- do.call(rbind, lapply(results, `[[`, "row"))
  rownames(runs) <- NULL
  table <- loci_summary(runs)
  hypotheses <- loci_hypotheses(table)
  job_time <- stats::aggregate(seconds ~ engine + mu, runs, mean)
  job_time$s_per_generation <- job_time$seconds / gens

  cat(sprintf("\nLoci with mutation from zero variance (Nm = 10, %d generations, %d replicates per engine and mu; shares of occupied patches and mean genetic variance at the end, pooled over the runs with both species)\n",
              gens, reps))
  print(format(table[, c("engine", "mu", "runs", "runs_both", "occupied", "preadapted",
                         "switched", "shared", "variance")], digits = 3), row.names = FALSE)
  cat("\nHypotheses (H-M1: shared < 10% in the individual engine; H-M2: switched >= 25% in the individual engine; H-M3: switched of the individual engine above that of the population engine)\n")
  print(format(hypotheses, digits = 3), row.names = FALSE)
  cat("\nmean seconds per job (jobs share the cores)\n")
  print(format(job_time, digits = 3), row.names = FALSE)

  elapsed <- difftime(Sys.time(), t0, units = "mins")
  cat(sprintf("\nrun time: %.1f min on %d cores\n", as.numeric(elapsed), cores))

  settings <- list(side = side, sigma = 20, r_max = 5, microsites = 400, nm = 10,
                   dispersal = 10 / 400, disp_scale = 0.5, disturbance = 0.01, env_var = 4,
                   loci = list(n = loci_n, effect = loci_effect, initial = loci_start),
                   mu = mu_values, reps = reps, generations = gens, record_steps = record,
                   cores = cores, seeds = "1000 + rep",
                   population_defaults = c(immigration = "poisson", ne_ratio = "1",
                                           founder = "TRUE", origin = "0"),
                   sanity = c(seed = 1001, mu = 0, dispersal = 0, disturbance = 0.01,
                              generations = 50),
                   timing = c(seed = 1001, mu = 1e-3, generations = time_gens),
                   registered = registered, r_version = R.version.string,
                   machine = Sys.info()[["machine"]],
                   cpu = tryCatch(system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
                                  error = function(e) NA_character_))
  out <- list(settings = settings, sanity = sanity, timing = timing, job_time = job_time,
              runs = runs,
              replicates = lapply(results, function(r) r[c("env", "totals", "final", "genetic",
                                                           "allele_frequency")]),
              table = table, hypotheses = hypotheses,
              run_time_min = as.numeric(elapsed))
  out_file <- if (registered) "data-raw/ibm_loci.rds" else
    file.path(tempdir(), "ibm_loci_pilot.rds")
  saveRDS(out, out_file, compress = "xz")
  cat("saved", out_file, "\n")
}
