# Validation of the prototype individual-based engine of data-raw/ibm_prototype.R, item (iii)
# of block L of dev/ROADMAP.md: does it agree with the population engine where both are the
# same model, does it respond to selection as the quantitative-genetic engine predicts, and does
# it give the local dominance of Leibold et al. (2019, PNAS 116: 2612-2617,
# doi:10.1073/pnas.1808615116) that the population engine did not
# (vignettes/articles/replication-leibold.Rmd)?
#
# Design and criteria, fixed before running (2026-11-30). The case is that of
# data-raw/ibm_prototype.R and data-raw/replication_leibold2019.R: a 10 x 10 grid with patch
# types 40 and 60 at random, half each (drawn anew in each replicate), two species with optima
# 40 and 60, each filling the patches of its type at the start, Gaussian niche sigma = 20,
# r_max = 5, 400 microsites per patch, dispersal kernel exp(-distance / 0.5), whole-patch
# extinction 0.01 per generation, non-overlapping generations. The population engine is
# simulate_metacommunity() with recruitment = "lottery", microsites = 400 and mortality = 1,
# so that both engines draw Poisson offspring and fill microsites by lottery. Patch classes as
# in data-raw/replication_leibold2019.R: an occupied patch is dominated when one species holds
# at least 90% of its individuals (by the pre-adapted species, or "switched" to the other) and
# shared otherwise.
#
# V1 equivalence without evolution. Nm = 10 (dispersal 0.025), 1000 generations, 20
#    replicates per engine. Individual engine with genetic_var = 0 and env_var = 0, so that
#    every individual has the phenotype of the optimum of its species; population engine
#    without evolution. Statistics at generation 1000: proportion of species 1 among
#    individuals, share of shared patches among occupied patches, and mean abundance per
#    occupied patch. Criterion: for each of the three statistics, the difference between the
#    means of the two engines is below two standard errors of that difference, and a
#    two-sample Kolmogorov-Smirnov test gives p > 0.01.
# V2 response to selection with many microsites. One patch of environment 60 with 4000
#    microsites, no dispersal and no extinction; one species with optimum 40 filling it at the
#    start; individual engine in the sexual mode with genetic_var = 20 and env_var = 4; 50
#    generations recorded at every step; 10 replicates. The population engine runs the same
#    case with evolution_control(genetic_var = G_bar, env_var = 4), where G_bar is the mean
#    over generations and replicates of the realised variance of breeding values of the
#    individual engine. Criterion: at every recorded step, the mean breeding value of the
#    individual engine and the mean genetic optimum of the population engine (each averaged
#    over replicates) differ by less than 10% of the total change of the individual engine
#    between generation 0 and generation 50.
# V3 local dominance. Individual engine in the sexual mode with env_var = 4, genetic_var in
#    {20, 200} and Nm in {1, 10, 100} (dispersal Nm / 400), 5000 generations, 10 replicates
#    per setting, patch classes at generation 5000 in the runs that still have both species.
#    The population engine runs Nm = 10 with the same two values of a constant G
#    (evolution_control(genetic_var = G, env_var = 4)), 10 replicates. Hypotheses, judged for
#    each value of G separately:
#    H-L1 with Nm = 10, shared patches make up less than 10% of the occupied patches, pooled
#         over the runs with both species (our reading of "rare" local co-occurrence in their
#         model at Nm = 10);
#    H-L2 with Nm = 10, the share of shared patches of the individual engine is below that of
#         the population engine.
#    A hypothesis with fewer than three runs keeping both species in either engine is
#    reported as not evaluable.
# Not tested here: the model of Urban & De Meester (2009), which needs overlapping
# generations and explicit loci, and the loci with mutation from zero variance of Leibold et
# al. (2019); the sexual mode is infinitesimal, with a constant segregation variance G / 2.
#
# Result (2026-11-30, 8.6 min on 12 cores): V1 and V2 passed; H-L1 was supported only for
# G = 20, and H-L2 was not supported.
# V1: at generation 1000 the two engines gave a proportion of species 1 of 0.497 and 0.500,
#    6.6% and 5.9% of shared patches, and 395.4 and 393.0 individuals per occupied patch
#    (differences of 1.1, 0.85 and 1.8 standard errors, Kolmogorov-Smirnov p from 0.34 to
#    0.57), so without evolution the individual engine reproduces the population engine.
# V2: with a realised genetic variance of 19.2, the mean breeding value of the individual
#    engine and the mean optimum of the population engine differed at most by 0.37% of the
#    total change (17.96), so with many microsites the individual engine responds to
#    selection as Lande's equation predicts.
# V3: with Nm = 10 and G = 20, 9.4% of the occupied patches were shared in the individual
#    engine and 9.0% in the population engine (10 runs each with both species), so H-L1 was
#    supported by a narrow margin and H-L2 was not supported. With G = 200, 52.5% were shared
#    in the individual engine (6 runs with both species), so H-L1 was not supported, and the
#    population engine lost one species in all 10 runs, so H-L2 was not evaluable (and H-L1
#    too under the strict reading of "either engine", which is also saved). Shared patches in
#    the individual engine were 21.8%, 9.4% and 97.2% with Nm = 1, 10 and 100 for G = 20, and
#    27.4%, 52.5% and 43.8% for G = 200. Removing maladapted immigrants one by one therefore
#    seems not to produce the local dominance of Leibold et al. (2019) with the infinitesimal
#    model; with G = 200, however, the individual engine kept both species in 6 of 10 runs
#    where the population engine kept them in none, consistent with drift of the population
#    means as the cause of the fast loss of species in the population engine
#    (vignettes/articles/replication-leibold.Rmd; interpretation). The V3 population runs used
#    ne_ratio = 1, not the 0.5 of data-raw/replication_leibold2019.R.

# ---- implementation ----------------------------------------------------------------------------
#
# Choices where the design above is silent, fixed while writing the script and before the main
# run:
# * the individual engine is simulate_individuals_proto() of data-raw/ibm_prototype.R, sourced
#   unchanged; the population engine is called through simulate_metacommunity() directly (not
#   run_leibold(), which always passes evolution_control()). Arguments that the design does
#   not name keep their defaults: immigration = "poisson" (the emigrants are binomial and the
#   immigrants of each patch Poisson with the mean given by the kernel, so they are conserved
#   only on average, whereas the individual engine places each disperser) and, in
#   evolution_control(), ne_ratio = 1 and founder = TRUE. seed_steps = integer(0) and alpha =
#   0.01 as in run_leibold() (alpha is not used by the lottery);
# * V1, population engine "without evolution": evolution = NULL, so that the growth rate of a
#   population is r_max * exp(-(env - optimum)^2 / (2 sigma^2)), the same as that of every
#   individual of the individual engine with genetic_var = 0 and env_var = 0. The individual
#   engine runs in the clonal mode (with genetic_var = 0 the two modes are the same model);
# * replicate r of V1 and V3 uses seed 1000 + r in both engines and in every setting:
#   set.seed(seed), then the patch types by sample(rep(c(40, 60), 50)), then the run. A
#   replicate therefore has the same layout of patch types in both engines and all settings.
#   V2 uses seed 2000 + r;
# * V1 statistics from the abundances recorded at generation 1000. The standard error of the
#   difference between means is sqrt(var_1 / n_1 + var_2 / n_2) (n - 1 variances); the
#   Kolmogorov-Smirnov test is stats::ks.test() with its defaults, two-sided (its warning about
#   ties, which the share of shared patches can have, is silenced). If a statistic has the
#   same constant value in every run of both engines (difference 0, standard error 0), the
#   criterion for it is counted as met and flagged as degenerate;
# * V2 "one patch": landscape_points() needs two sites, so both engines get two sites of
#   environment 60 with dispersal 0 and disturbance 0, the species filling the first (4000
#   individuals) and the second left empty; only the first is read. The mean breeding value is
#   evolution$history and the realised variance evolution$variance_history (n - 1) of the
#   individual engine, recorded at generations 1 to 50; G_bar is their mean over the 50
#   generations and the 10 replicates. Generation 0 is not recorded by either engine, so the
#   value at generation 0 is taken as 40, the optimum of the species (the expected mean of the
#   founders; the realised mean differs from it by a standard deviation of about 0.07 in a
#   run). The mean genetic optimum of the population engine is evolution$history. Total change
#   = replicate mean of the individual engine at generation 50 minus 40;
# * V3: abundances recorded every 500 generations, classes from generation 5000. A run "still
#   has both species" when both have at least one individual at generation 5000. Pooled share
#   = sum of shared patches / sum of occupied patches over those runs. H-L1 uses only the
#   individual engine and is evaluable with at least three such runs of it at Nm = 10; H-L2
#   needs at least three in each engine. The numbers of runs are saved, so the stricter reading
#   (both engines for H-L1 too) can be checked;
# * the environment variables CORES (default 12), REPS (overrides the numbers of replicates of
#   V1, V2 and V3), GENS_V1 and GENS_V3 (override 1000 and 5000) exist for smoke tests. The
#   file data-raw/ibm_validation.rds is written only with the registered settings; any other
#   run goes to a temporary file.

source("data-raw/ibm_prototype.R")

side <- 10
xy <- expand.grid(x = seq_len(side) - 1, y = seq_len(side) - 1)
species <- c("sp1", "sp2")

# the case of one replicate: patch types drawn after set.seed(seed)
leibold_case <- function(seed) {
  set.seed(seed)
  env <- sample(rep(c(40, 60), side^2 / 2))
  list(env = env, landscape = landscape_points(xy, env, disp_scale = 0.5),
       traits = data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = species),
       initial = cbind(sp1 = (env == 40) * 400L, sp2 = (env == 60) * 400L),
       preadapted = ifelse(env == 40, 1L, 2L))
}

run_individual <- function(seed, nm, n_steps, record_steps, genetic_var, env_var, inheritance) {
  case <- leibold_case(seed)
  sim <- simulate_individuals_proto(case$landscape, case$traits, case$initial,
                                    n_steps = n_steps, record_steps = record_steps,
                                    dispersal = nm / 400, disturbance = 0.01,
                                    microsites = 400, env_var = env_var,
                                    genetic_var = genetic_var, inheritance = inheritance)
  list(case = case, history = sim$history,
       variance = mean(sim$evolution$genetic_variance, na.rm = TRUE))
}

run_population <- function(seed, nm, n_steps, record_steps, evolution = NULL) {
  case <- leibold_case(seed)
  alpha <- matrix(0.01, 2, 2, dimnames = list(species, species))
  sim <- simulate_metacommunity(case$landscape, case$traits, alpha, dispersal = nm / 400,
                                n_steps = n_steps, seed_steps = integer(0),
                                initial = case$initial, record_steps = record_steps,
                                disturbance = 0.01, recruitment = "lottery",
                                microsites = 400, mortality = 1, evolution = evolution)
  list(case = case, history = sim$history, variance = NA_real_)
}

# numbers of patches of each class (dominance at 90%), from abundances patches x species
patch_classes <- function(n, preadapted) {
  occ <- rowSums(n) > 0
  share <- n[occ, , drop = FALSE] / rowSums(n[occ, , drop = FALSE])
  dom <- max.col(share, ties.method = "first")
  monop <- apply(share, 1, max) >= 0.9
  cls <- ifelse(!monop, "shared", ifelse(dom == preadapted[occ], "preadapted", "switched"))
  c(table(factor(cls, c("preadapted", "switched", "shared"))), occupied = sum(occ))
}

# statistics of one run from its last recorded abundances
run_stats <- function(run) {
  n <- run$history[, , dim(run$history)[3]]
  cl <- patch_classes(n, run$case$preadapted)
  occ <- cl[["occupied"]]
  data.frame(prop_sp1 = if (sum(n) > 0) sum(n[, 1]) / sum(n) else NA_real_,
             shared_share = if (occ > 0) cl[["shared"]] / occ else NA_real_,
             abundance_occupied = if (occ > 0) sum(n) / occ else NA_real_,
             both = all(colSums(n) > 0), preadapted = cl[["preadapted"]],
             switched = cl[["switched"]], shared = cl[["shared"]], occupied = occ,
             n_sp1 = sum(n[, 1]), n_sp2 = sum(n[, 2]), variance = run$variance)
}

# all jobs of a design (data frame, one row per run) in parallel; stops on any failure
run_design <- function(design, fun, cores) {
  out <- parallel::mclapply(seq_len(nrow(design)), function(i) fun(design[i, , drop = FALSE]),
                            mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(out, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(bad)) stop("runs failed: ", format(out[[which(bad)[1]]]))
  out
}

# ---- V2: one patch, response to selection ------------------------------------------------------

v2_case <- function() {
  list(landscape = landscape_points(cbind(c(0, 1), c(0, 0)), c(60, 60), disp_scale = 0.5),
       traits = data.frame(optimum = 40, sigma = 20, r_max = 5, row.names = "sp1"),
       initial = matrix(c(4000L, 0L), 2, 1, dimnames = list(NULL, "sp1")))
}

v2_individual <- function(seed, n_steps = 50) {
  case <- v2_case()
  set.seed(seed)
  sim <- simulate_individuals_proto(case$landscape, case$traits, case$initial,
                                    n_steps = n_steps, record_steps = seq_len(n_steps),
                                    dispersal = 0, disturbance = 0, microsites = 4000,
                                    env_var = 4, genetic_var = 20, inheritance = "sexual")
  list(mean = unname(sim$evolution$history[1, 1, ]),
       variance = unname(sim$evolution$variance_history[1, 1, ]),
       abundance = unname(sim$history[1, 1, ]), other = sum(sim$history[2, 1, ]))
}

v2_population <- function(seed, genetic_var, n_steps = 50) {
  case <- v2_case()
  set.seed(seed)
  sim <- simulate_metacommunity(case$landscape, case$traits,
                                matrix(0.01, 1, 1, dimnames = list("sp1", "sp1")),
                                dispersal = 0, n_steps = n_steps, seed_steps = integer(0),
                                initial = case$initial, record_steps = seq_len(n_steps),
                                disturbance = 0, recruitment = "lottery", microsites = 4000,
                                mortality = 1,
                                evolution = evolution_control(genetic_var = genetic_var,
                                                              env_var = 4))
  list(mean = unname(sim$evolution$history[1, 1, ]),
       abundance = unname(sim$history[1, 1, ]), other = sum(sim$history[2, 1, ]))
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
  reps <- c(v1 = env_int("REPS", 20), v2 = env_int("REPS", 10), v3 = env_int("REPS", 10))
  gens <- c(v1 = env_int("GENS_V1", 1000), v2 = 50L, v3 = env_int("GENS_V3", 5000))
  registered <- identical(unname(reps), c(20L, 10L, 10L)) &&
    identical(unname(gens), c(1000L, 50L, 5000L))
  t0 <- Sys.time()
  engines <- c("individual", "population")

  # ---- V1 ----
  d1 <- expand.grid(rep = seq_len(reps[["v1"]]), engine = engines, stringsAsFactors = FALSE)
  r1 <- run_design(d1, function(d) {
    seed <- 1000 + d$rep
    run <- if (d$engine == "individual") {
      run_individual(seed, nm = 10, n_steps = gens[["v1"]], record_steps = gens[["v1"]],
                     genetic_var = 0, env_var = 0, inheritance = "clonal")
    } else {
      run_population(seed, nm = 10, n_steps = gens[["v1"]], record_steps = gens[["v1"]])
    }
    cbind(d, seed = seed, run_stats(run))
  }, cores)
  v1_runs <- do.call(rbind, r1)
  stats_v1 <- c("prop_sp1", "shared_share", "abundance_occupied")
  v1_table <- do.call(rbind, lapply(stats_v1, function(s) {
    x <- v1_runs[v1_runs$engine == "individual", s]
    y <- v1_runs[v1_runs$engine == "population", s]
    se <- function(v) stats::sd(v) / sqrt(length(v))
    diff <- mean(x) - mean(y)
    se_diff <- sqrt(stats::var(x) / length(x) + stats::var(y) / length(y))
    degenerate <- diff == 0 && se_diff == 0
    ks <- if (degenerate) 1 else suppressWarnings(stats::ks.test(x, y)$p.value)
    data.frame(statistic = s, mean_individual = mean(x), se_individual = se(x),
               mean_population = mean(y), se_population = se(y), difference = diff,
               se_difference = se_diff, within_2se = degenerate || abs(diff) < 2 * se_diff,
               ks_p = ks, ks_pass = ks > 0.01, degenerate = degenerate)
  }))
  v1_table$pass <- v1_table$within_2se & v1_table$ks_pass
  v1_pass <- all(v1_table$pass)
  cat(sprintf("\nV1 equivalence without evolution (Nm = 10, %d generations, %d replicates per engine)\n",
              gens[["v1"]], reps[["v1"]]))
  print(format(v1_table, digits = 4), row.names = FALSE)
  cat(sprintf("V1: %s\n", if (v1_pass) "pass" else "FAIL"))

  # ---- V2 ----
  d2 <- data.frame(rep = seq_len(reps[["v2"]]))
  v2_ind <- run_design(d2, function(d) v2_individual(2000 + d$rep, gens[["v2"]]), cores)
  ind_mean <- vapply(v2_ind, `[[`, numeric(gens[["v2"]]), "mean")
  ind_var <- vapply(v2_ind, `[[`, numeric(gens[["v2"]]), "variance")
  g_bar <- mean(ind_var)
  v2_pop <- run_design(d2, function(d) v2_population(2000 + d$rep, g_bar, gens[["v2"]]), cores)
  pop_mean <- vapply(v2_pop, `[[`, numeric(gens[["v2"]]), "mean")
  v2_steps <- data.frame(generation = seq_len(gens[["v2"]]), individual = rowMeans(ind_mean),
                         population = rowMeans(pop_mean),
                         variance_individual = rowMeans(ind_var))
  v2_steps$difference <- v2_steps$individual - v2_steps$population
  total_change <- v2_steps$individual[gens[["v2"]]] - 40
  v2_max <- max(abs(v2_steps$difference))
  v2_pass <- v2_max < 0.1 * abs(total_change)
  cat(sprintf("\nV2 response to selection (one patch, 4000 microsites, %d generations, %d replicates)\n",
              gens[["v2"]], reps[["v2"]]))
  cat(sprintf("G_bar = %.3f; mean breeding value at generation %d: individual %.3f, population %.3f; total change %.3f\n",
              g_bar, gens[["v2"]], v2_steps$individual[gens[["v2"]]],
              v2_steps$population[gens[["v2"]]], total_change))
  cat(sprintf("max |difference| = %.4f at generation %d = %.2f%% of the total change (limit 10%%)\n",
              v2_max, which.max(abs(v2_steps$difference)), 100 * v2_max / abs(total_change)))
  cat(sprintf("V2: %s\n", if (v2_pass) "pass" else "FAIL"))

  # ---- V3 ----
  g_values <- c(20, 200)
  record3 <- sort(unique(c(seq_len(gens[["v3"]] %/% 500) * 500, gens[["v3"]])))
  d3 <- rbind(expand.grid(rep = seq_len(reps[["v3"]]), G = g_values, nm = c(1, 10, 100),
                          engine = "individual", stringsAsFactors = FALSE),
              expand.grid(rep = seq_len(reps[["v3"]]), G = g_values, nm = 10,
                          engine = "population", stringsAsFactors = FALSE))
  # longest jobs first
  d3 <- d3[order(d3$engine, -d3$nm), ]
  r3 <- run_design(d3, function(d) {
    seed <- 1000 + d$rep
    run <- if (d$engine == "individual") {
      run_individual(seed, nm = d$nm, n_steps = gens[["v3"]], record_steps = record3,
                     genetic_var = d$G, env_var = 4, inheritance = "sexual")
    } else {
      run_population(seed, nm = d$nm, n_steps = gens[["v3"]], record_steps = record3,
                     evolution = evolution_control(genetic_var = d$G, env_var = 4))
    }
    list(row = cbind(d, seed = seed, run_stats(run)),
         totals = apply(run$history, c(2, 3), sum))
  }, cores)
  v3_runs <- do.call(rbind, lapply(r3, `[[`, "row"))
  rownames(v3_runs) <- NULL
  v3_totals <- lapply(r3, `[[`, "totals")
  keys <- unique(v3_runs[, c("engine", "G", "nm")])
  v3_table <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    key <- keys[i, ]
    sub <- v3_runs[v3_runs$engine == key$engine & v3_runs$G == key$G & v3_runs$nm == key$nm, ]
    both <- sub[sub$both, ]
    occ <- sum(both$occupied)
    share <- function(x) if (occ > 0) sum(x) / occ else NA_real_
    cbind(key, runs = nrow(sub), runs_both = nrow(both), occupied = occ,
          preadapted = share(both$preadapted), switched = share(both$switched),
          shared = share(both$shared))
  }))
  v3_table <- v3_table[order(v3_table$engine, v3_table$G, v3_table$nm), ]
  rownames(v3_table) <- NULL
  v3_hyp <- do.call(rbind, lapply(g_values, function(g) {
    ind <- v3_table[v3_table$engine == "individual" & v3_table$G == g & v3_table$nm == 10, ]
    pop <- v3_table[v3_table$engine == "population" & v3_table$G == g & v3_table$nm == 10, ]
    verdict <- function(ok, evaluable) if (!evaluable) "not evaluable" else
      if (ok) "supported" else "not supported"
    e1 <- ind$runs_both >= 3
    e2 <- ind$runs_both >= 3 && pop$runs_both >= 3
    data.frame(G = g, runs_both_individual = ind$runs_both, runs_both_population = pop$runs_both,
               shared_individual = ind$shared, shared_population = pop$shared,
               h_l1 = verdict(isTRUE(ind$shared < 0.1), e1),
               h_l2 = verdict(isTRUE(ind$shared < pop$shared), e2),
               h_l1_evaluable_strict = e2)
  }))
  cat(sprintf("\nV3 local dominance (%d generations, %d replicates per setting; shares of occupied patches, pooled over the runs with both species)\n",
              gens[["v3"]], reps[["v3"]]))
  print(format(v3_table, digits = 3), row.names = FALSE)
  cat("\nHypotheses at Nm = 10 (H-L1: shared < 10% in the individual engine; H-L2: shared of the individual engine below that of the population engine)\n")
  print(format(v3_hyp, digits = 3), row.names = FALSE)

  elapsed <- difftime(Sys.time(), t0, units = "mins")
  cat(sprintf("\nrun time: %.1f min on %d cores\n", as.numeric(elapsed), cores))

  settings <- list(side = side, sigma = 20, r_max = 5, microsites = 400, disp_scale = 0.5,
                   disturbance = 0.01, reps = reps, generations = gens, cores = cores,
                   seeds = c(v1_v3 = "1000 + rep", v2 = "2000 + rep"),
                   v1 = list(nm = 10, genetic_var = 0, env_var = 0, inheritance = "clonal",
                             population = "evolution = NULL"),
                   v2 = list(microsites = 4000, environment = 60, optimum = 40,
                             genetic_var = 20, env_var = 4, inheritance = "sexual",
                             generation_0 = 40),
                   v3 = list(genetic_var = g_values, nm_individual = c(1, 10, 100),
                             nm_population = 10, env_var = 4, inheritance = "sexual",
                             record_steps = record3),
                   population_defaults = c(immigration = "poisson", ne_ratio = "1",
                                           founder = "TRUE"),
                   registered = registered, r_version = R.version.string,
                   machine = Sys.info()[["machine"]],
                   cpu = tryCatch(system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
                                  error = function(e) NA_character_))
  out <- list(settings = settings,
              v1 = list(runs = v1_runs, table = v1_table),
              v2 = list(individual = v2_ind, population = v2_pop, g_bar = g_bar,
                        steps = v2_steps, total_change = total_change,
                        max_abs_difference = v2_max,
                        relative = v2_max / abs(total_change)),
              v3 = list(runs = v3_runs, totals = v3_totals, table = v3_table,
                        hypotheses = v3_hyp),
              criteria = list(v1 = v1_pass, v1_detail = v1_table[, c("statistic", "within_2se",
                                                                    "ks_pass", "pass")],
                              v2 = v2_pass, h_l1 = stats::setNames(v3_hyp$h_l1, v3_hyp$G),
                              h_l2 = stats::setNames(v3_hyp$h_l2, v3_hyp$G)),
              run_time_min = as.numeric(elapsed))
  out_file <- if (registered) "data-raw/ibm_validation.rds" else
    file.path(tempdir(), "ibm_validation_pilot.rds")
  saveRDS(out, out_file, compress = "xz")
  cat("saved", out_file, "\n")
}
