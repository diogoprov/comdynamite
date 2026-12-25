# Pilot of phase 1 of the plan for question 27 (dev/plano-pergunta-27.md): how long one run
# takes, which rate of change gives rescue worth partitioning, and how many replicates the
# factorial of phase 2 needs. Nothing here is a result about rescue; it sizes the experiment.
#
# The scenario is that of phase 2: 25 sites in one of three topologies (grid, random points,
# river), with the kernel tuned so that every topology has the same mean effective number of
# destinations of an emigrant, exp(entropy) of its row of the dispersal matrix; an
# environmental gradient from 0 to 100; species with optima spread along it, competing by the
# overlap of their niches; assembly with seeds in the first 10 steps; change from step `T0` on,
# gradual (a trend) or abrupt (the same total shift at once), measured `HORIZON` steps later.
# The rate of change is a multiple `k` of the median critical rate of the species
# (critical_rate(), Burger & Lynch 1995), so that it means the same for both genetic variances.
#
# Three parts:
#   1. timing: one run with every mechanism on, for each richness x topology x dispersal
#      (lowest and highest) x genetic variance, `N_TIME` runs each;
#   2. calibration: rescue_partition() over the multiples `k` of the critical rate, for the
#      middle of the design (15 species, grid, middle dispersal, both variances, gradual change);
#      a rate is informative if, at the population level, v(none) <= 0.8 and v(ADFT) >= 0.2;
#   3. replicates: from the replicates of part 2, the standard deviation of each phi per
#      replicate (the partition is linear in v, so phi is the mean of the phi of the replicates)
#      and the replicates needed for a 95% half-width of `HALF_WIDTH`;
#   4. a fixed rate: the critical rate grows with the genetic variance, so a multiple of it
#      changes the rate together with the variance. The same middle scenario with the rates
#      `RATE` (units of the environment per step) for both variances, `N_REP` replicates;
#   5. realised richness: species present and mean local richness at `T0` for each pool,
#      5 runs each.
# The cost of phase 2 is then projected from the time per run and the replicates needed.
#
# Run from the root of the package. CORES, N_TIME, N_REP, HALF_WIDTH and OUTPUT change it.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
cores <- as.integer(Sys.getenv("CORES", "6"))
n_time <- as.integer(Sys.getenv("N_TIME", "3"))
n_rep <- as.integer(Sys.getenv("N_REP", "20"))
half_width <- as.numeric(Sys.getenv("HALF_WIDTH", "0.05"))
output <- Sys.getenv("OUTPUT", "data-raw/rescue_pilot.rds")

N_SITES <- 25
CONNECTIVITY <- 4 # mean effective number of destinations of an emigrant
T0 <- 101
HORIZON <- 50
N_STEPS <- T0 + HORIZON - 1
DISPERSAL <- c(0.001, 0.005, 0.02, 0.1, 0.3) # five levels on a log scale
GENETIC_VAR <- c(low = 2, high = 10)
RICHNESS <- c(5, 15, 30)
INTER <- c(weaker = 0.5, equal = 1) # interspecific relative to intraspecific
K <- c(0.5, 1, 2, 4) # multiples of the median critical rate tried in part 2
RATE <- c(0.3, 0.45, 0.6) # fixed rates tried in part 4

# --- scenario ---------------------------------------------------------------------------------

effective_destinations <- function(p) {
  h <- -rowSums(ifelse(p > 0, p * log(p), 0))
  mean(exp(h))
}

# the scale of the kernel that gives the target connectivity, found on a log scale
tune <- function(make) {
  f <- function(log_s) effective_destinations(make(exp(log_s))$dispersal) - CONNECTIVITY
  exp(stats::uniroot(f, c(-6, 6), tol = 1e-4)$root)
}

rescale <- function(x) 100 * (x - min(x)) / (max(x) - min(x))

make_landscape <- function(topology) {
  side <- sqrt(N_SITES)
  switch(topology,
    grid = {
      make <- function(s) landscape_grid(side, disp_scale = s, torus = FALSE)
      env <- make(1)$env
      ls <- make(tune(make))
      ls$env <- rescale(env)
      ls
    },
    points = {
      xy <- cbind(x = stats::runif(N_SITES, 0, side), y = stats::runif(N_SITES, 0, side))
      env <- rescale(xy[, "x"] + stats::rnorm(N_SITES, 0, side / 10))
      make <- function(s) landscape_points(xy, env, disp_scale = s)
      make(tune(make))
    },
    river = {
      net <- river_network(N_SITES)
      make <- function(s) landscape_river(net, scale_down = s)
      env <- make(1)$env
      ls <- make(tune(make))
      ls$env <- rescale(env)
      ls
    })
}

make_traits <- function(n_species) {
  species_traits(n_species, optima = seq(10, 90, length.out = n_species), sigma_mean = 15,
                 sigma_sd = 3)
}

# the rate of change, k times the median critical rate of the species
change_rate <- function(traits, evolution, k) {
  k * stats::median(critical_rate(evolution, traits))
}

env_change <- function(env, rate, change) {
  e <- env_over_time(env, N_STEPS, sd = 0, trend = rate, start = T0)
  if (change == "abrupt") {
    shift <- rate * HORIZON
    e[, T0:N_STEPS] <- env + shift
  }
  e
}

# one scenario as the function of a counterfactual that rescue_partition() runs
scenario <- function(n_species = 15, topology = "grid", dispersal = 0.02,
                     genetic_var = GENETIC_VAR[["high"]], change = "gradual", inter = 0.5,
                     k = 1) {
  force(list(n_species, topology, dispersal, genetic_var, change, inter, k))
  function(cf) {
    ls <- make_landscape(topology)
    tr <- make_traits(n_species)
    ev <- evolution_control(genetic_var)
    rate <- change_rate(tr, ev, k)
    simulate_metacommunity(ls, tr, competition_matrix(type = "trait", traits = tr,
                                                      inter_max = inter),
                           dispersal = dispersal, n_steps = N_STEPS, seed_steps = 1:10,
                           env_time = env_change(ls$env, rate, change), evolution = ev,
                           counterfactual = cf)
  }
}

# --- 1. timing --------------------------------------------------------------------------------

set.seed(20261225)
grid <- expand.grid(n_species = RICHNESS, topology = c("grid", "points", "river"),
                    dispersal = range(DISPERSAL), genetic_var = GENETIC_VAR,
                    stringsAsFactors = FALSE)
timing <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  run <- scenario(g$n_species, g$topology, g$dispersal, g$genetic_var)
  secs <- vapply(seq_len(n_time), function(r) {
    set.seed(r)
    system.time(run(counterfactual_control(T0)))[["elapsed"]]
  }, numeric(1))
  data.frame(g, seconds = mean(secs), seconds_max = max(secs))
}))
cat("\n1. Seconds per run (mean of", n_time, "runs)\n")
print(stats::aggregate(seconds ~ n_species + topology, timing, mean))

# --- 2. calibration and 3. replicates ---------------------------------------------------------

future::plan(future::multicore, workers = cores)
calibration <- list()
partitions <- list()
started <- Sys.time()
for (g in names(GENETIC_VAR)) {
  for (k in K) {
    rp <- rescue_partition(scenario(genetic_var = GENETIC_VAR[[g]], k = k), step = T0,
                           horizon = HORIZON, n_rep = n_rep, seed = 7, n_boot = 0)
    key <- paste(g, k)
    partitions[[key]] <- rp
    calibration[[key]] <- cbind(genetic_var = g, k = k, rp$total[, c("outcome", "n_rep", "all",
                                                                     "none", "total")])
  }
}
future::plan(future::sequential)
minutes_partition <- as.numeric(difftime(Sys.time(), started, units = "mins"))
calibration <- do.call(rbind, calibration)
pop <- calibration$outcome == "population"
calibration$informative <- NA
calibration$informative[pop] <- calibration$none[pop] <= 0.8 & calibration$all[pop] >= 0.2
rownames(calibration) <- NULL
cat("\n2. Calibration (middle of the design)\n")
print(calibration, digits = 3)

# --- 4. a fixed rate --------------------------------------------------------------------------

fixed_rate <- function(genetic_var, rate) {
  function(cf) {
    ls <- make_landscape("grid")
    tr <- make_traits(15)
    simulate_metacommunity(ls, tr, competition_matrix(type = "trait", traits = tr,
                                                      inter_max = INTER[["weaker"]]),
                           dispersal = 0.02, n_steps = N_STEPS, seed_steps = 1:10,
                           env_time = env_change(ls$env, rate, "gradual"),
                           evolution = evolution_control(genetic_var), counterfactual = cf)
  }
}
future::plan(future::multicore, workers = cores)
fixed <- do.call(rbind, lapply(RATE, function(rate) {
  do.call(rbind, lapply(names(GENETIC_VAR), function(g) {
    rp <- rescue_partition(fixed_rate(GENETIC_VAR[[g]], rate), step = T0, horizon = HORIZON,
                           n_rep = n_rep, seed = 7, n_boot = 0, outcome = "population")
    phi <- stats::setNames(rp$shapley$phi, paste0("phi_", rp$shapley$mechanism))
    data.frame(rate = rate, genetic_var = g, none = rp$total$none, all = rp$total$all,
               as.list(phi))
  }))
}))
future::plan(future::sequential)
fixed$informative <- fixed$none <= 0.8 & fixed$all >= 0.2
cat("\n4. A fixed rate for both variances (population level)\n")
print(fixed, digits = 3)

# --- 5. realised richness ---------------------------------------------------------------------

richness <- do.call(rbind, lapply(RICHNESS, function(s) {
  do.call(rbind, lapply(1:5, function(r) {
    set.seed(r)
    occ <- scenario(s)(counterfactual_control(T0))$counterfactual$occupied
    data.frame(pool = s, run = r, species = sum(colSums(occ) > 0),
               local = mean(rowSums(occ)))
  }))
}))
cat("\n5. Richness at T0 (grid, middle dispersal)\n")
print(stats::aggregate(cbind(species, local) ~ pool, richness, mean))

# phi of each replicate, from the values of the 12 combinations in that replicate
replicate_phi <- function(rp) {
  out <- list()
  for (o in unique(rp$replicates$outcome)) {
    x <- rp$replicates[rp$replicates$outcome == o, ]
    for (r in unique(x$replicate)) {
      v <- stats::setNames(x$value[x$replicate == r], x$combination[x$replicate == r])
      if (anyNA(v)) next
      out[[length(out) + 1]] <- data.frame(outcome = o, replicate = r,
                                           mechanism = c("A", "D", "F", "T"),
                                           phi = unname(rescue_shapley(v)))
    }
  }
  do.call(rbind, out)
}
spread <- do.call(rbind, lapply(names(partitions), function(key) {
  ph <- replicate_phi(partitions[[key]])
  s <- stats::aggregate(phi ~ outcome + mechanism, ph, stats::sd)
  names(s)[3] <- "sd"
  cbind(setting = key, s)
}))
spread$n_needed <- ceiling((stats::qnorm(0.975) * spread$sd / half_width)^2)
cat("\n3. Replicates needed for a 95% half-width of", half_width, "\n")
print(stats::aggregate(n_needed ~ outcome + mechanism, spread[spread$setting %in%
                         paste(calibration$genetic_var, calibration$k)[which(
                           calibration$informative)], ], max))

# --- projection -------------------------------------------------------------------------------

cells <- 3 * length(DISPERSAL) * length(GENETIC_VAR) * 2 * length(RICHNESS) * length(INTER)
per_richness <- stats::aggregate(seconds ~ n_species, timing, mean)
informative <- spread$setting %in% paste(calibration$genetic_var,
                                         calibration$k)[which(calibration$informative)]
n_design <- if (any(informative)) max(spread$n_needed[informative]) else NA
cpu_hours <- sum(per_richness$seconds) / length(RICHNESS) * 12 * n_design * cells / 3600
cat("\nProjection: ", cells, " cells x 12 combinations x ", n_design, " replicates = ",
    format(cpu_hours, digits = 3), " CPU hours (",
    format(cpu_hours / cores, digits = 3), " hours on ", cores, " cores)\n", sep = "")

saveRDS(list(timing = timing, calibration = calibration, spread = spread, fixed = fixed,
             richness = richness, cells = cells,
             n_design = n_design, cpu_hours = cpu_hours, minutes_partition = minutes_partition,
             settings = list(cores = cores, n_time = n_time, n_rep = n_rep,
                             half_width = half_width, n_sites = N_SITES,
                             connectivity = CONNECTIVITY, t0 = T0, horizon = HORIZON,
                             dispersal = DISPERSAL, genetic_var = GENETIC_VAR,
                             richness = RICHNESS, inter = INTER, k = K, rate = RATE),
             session = utils::sessionInfo()),
        output)
cat("Saved to", output, "\n")
