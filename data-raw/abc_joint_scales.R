# Do trait measurements of individuals help ABC tell community assembly models apart when niches
# evolve? Joint inference at two scales, community and population, on simulated data. Item D7
# (ii) of paper/esqueleto-v2.md and entry 2zzb of dev/ROADMAP.md.
#
# In the case studies so far, the community models were chosen from abundances or incidences
# alone (summary_stats()), and the evolutionary parameters were estimated from the traits of
# individuals (population_stats()) with the community model fixed. When population means track
# the environment by Lande's equation, the trait-environment relation of populations is set by
# the same niche that sorts species, so measurements of individuals might carry information on
# the assembly model too. When niches are fixed, the populations of a species differ only by
# chance, and they should not.
#
# Design. Twelve species on the 10 x 10 grid of the first case study (landscape_grid(10,
# env_bandwidth = 3, disp_scale = 1.5)), optima drawn from U(10, 90) in each run, 400 steps,
# competition coefficients scaled by 0.02 (intraspecific 0.02). Two community models, as in the
# community ABC of the anurans chapter of Leandro (make_alpha, symmetric matrices):
#   SS  species sorting: interspecific coefficients 0.02 * U(0, inter);
#   PM  priority effects: each pair, with probability p_pri, gets 0.02 * U(1, 1.5) (stronger
#       than intraspecific, so the first to arrive excludes the other); the rest 0.02 * U(0, inter).
# Crossed with two worlds:
#   evolving  population optima evolve by Lande's equation, evolution_control(G, Ne/N, V_E);
#             individuals are sampled with source = "evolution" (genetic mean plus plastic
#             deviation, variance G + V_E);
#   fixed     no evolution; individuals sampled around the species optimum with
#             intraspecific_sd = sqrt(V_E), so that the within variance has the same prior.
# Priors (uniform): log10 dispersal (-3, -0.5), sigma (8, 25), inter (0.2, 1), log10 V_E (-0.5,
# 1.5); PM adds p_pri (0.05, 0.5); evolving adds log10 G (-1, 1.5) and log10 Ne/N (-1.3, 0),
# the priors of data-raw/abc_identifiability.R. Four tables (SS and PM in each world) of 10,000
# reference runs plus 1,000 held out for testing.
#
# Statistic sets, all from the last step:
#   C        community: summary_stats() of abundances, with the optima as trait, the environment
#            and the coordinates;
#   C+P5     C plus population_stats() of 5 individuals per occupied population (all sites);
#   C+P20    C plus the same with 20 individuals (the first 5 are those of C+P5);
#   C+oracle C plus population_stats() of the true population means and within variances (two
#            individuals per population at mean +/- sqrt(variance / 2), whose sample mean and
#            variance are exact; populations of one individual are left out).
# Statistics that are missing in more than 5% of the runs of a comparison are left out of it
# (the phylogenetic, temporal and Blomberg statistics are always missing in this design: no
# tree and one recorded step), and so are constant ones; runs with a missing value in the rest are dropped by abc_choose()
# and abc_recovery(), and the numbers kept are reported.
#
# Hypotheses, fixed before running (errors on the 2,000 held-out runs of each world):
#   J1  evolving world: the error of the choice SS vs PM falls by at least 5 percentage points
#       from C to C+P5;
#   J2  evolving world: C+P20 is at least 2 points below C+P5;
#   J3  fixed world (control): the fall from C to C+P5 is below 2 points;
#   J4  evolving world, PM runs with p_pri <= 0.25 (weak priority effects, the hardest to tell
#       from sorting): their misclassification falls by at least 5 points from C to C+P5;
#   J5  log10 G is recovered (R2 >= 0.5, 200 pseudo-observations) with C+P5 and not with C alone,
#       in both evolving tables.
# C+oracle bounds what any sampling design could add; it has no criterion.
#
# Run from the root of the package, with abcrf installed: Rscript data-raw/abc_joint_scales.R.
# N_REF, N_TEST, CORES and NTREE change the size; OUTPUT the file; OUTPUT_DIR keeps each table as
# it finishes, and a table already there is read instead of simulated again (RESUME = "false"
# simulates all of them again).

# ⚙️ Settings ----
# ==============================================================================
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
n_ref <- as.integer(Sys.getenv("N_REF", "10000"))
n_test <- as.integer(Sys.getenv("N_TEST", "1000"))     # held out per table, for the choice
n_recovery <- as.integer(Sys.getenv("N_RECOVERY", "200"))   # pseudo-observations for J5
cores <- as.integer(Sys.getenv("CORES", "16"))
ntree <- as.integer(Sys.getenv("NTREE", "500"))
resume <- Sys.getenv("RESUME", "true") == "true"
output <- Sys.getenv("OUTPUT", "data-raw/abc_joint_scales.rds")
output_dir <- Sys.getenv("OUTPUT_DIR", file.path(tempdir(), "abc_joint_scales"))
max_missing <- 0.05                                      # share of runs a statistic may miss
stamp <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
}

# 🗺️ Landscape and species ----
# ==============================================================================
set.seed(20261207)
side <- 10
land <- landscape_grid(side, env_bandwidth = 3, disp_scale = 1.5)
n_sp <- 12
species <- paste0("sp", seq_len(n_sp))
site_coords <- land$coords
rownames(site_coords) <- paste0("site", seq_len(side^2))

base_prior <- list(log_dispersal = c(-3, -0.5), sigma = c(8, 25), inter = c(0.2, 1),
                   log_VE = c(-0.5, 1.5))
make_prior <- function(model, world) {
  c(base_prior,
    if (model == "PM") list(p_pri = c(0.05, 0.5)),
    if (world == "evolving") list(log_G = c(-1, 1.5), log_ne_ratio = c(-1.3, 0)))
}

make_alpha <- function(inter, p_pri) {
  a <- matrix(0, n_sp, n_sp)
  up <- upper.tri(a)
  k <- sum(up)
  v <- stats::runif(k, 0, inter)
  if (!is.null(p_pri)) {
    priority <- stats::runif(k) < p_pri
    v[priority] <- stats::runif(sum(priority), 1, 1.5)
  }
  a[up] <- v
  a <- a + t(a)
  diag(a) <- 1
  dimnames(a) <- list(species, species)
  0.02 * a
}

one_run <- function(scenario, shared) {
  traits <- data.frame(optimum = stats::runif(n_sp, 10, 90), sigma = scenario$sigma, r_max = 5,
                       row.names = species)
  evolution <- if (!is.null(scenario$log_G)) {
    evolution_control(10^scenario$log_G, ne_ratio = 10^scenario$log_ne_ratio,
                      env_var = 10^scenario$log_VE)
  }
  sim <- simulate_metacommunity(land, traits, make_alpha(scenario$inter, scenario$p_pri),
                                dispersal = 10^scenario$log_dispersal, n_steps = 400,
                                record_steps = 400, evolution = evolution)
  sim$within_var <- 10^scenario$log_VE + if (is.null(scenario$log_G)) 0 else 10^scenario$log_G
  sim
}

# 📊 Statistics ----
# ==============================================================================
pop_stats <- function(individuals) {
  out <- population_stats(individuals, abundance = "abundance", coords = site_coords)
  out <- out[!startsWith(names(out), "temporal")]       # one survey
  out[!is.finite(out)] <- NA
  out
}

summarise_run <- function(sim, shared) {
  community <- summary_stats(sim$abundance, trait = stats::setNames(sim$traits$optimum, species),
                             env = land$env, coords = land$coords, n_null = 19)
  ind <- if (is.null(sim$evolution)) {
    sample_individuals(sim, n = 20, intraspecific_sd = sqrt(sim$within_var))
  } else {
    sample_individuals(sim, n = 20, source = "evolution")
  }
  # oracle: two individuals at mean +/- sqrt(v / 2) have sample mean and variance exactly the
  # population mean and the within variance v
  pairs <- ind[ind$individual <= 2, ]
  pairs <- pairs[ave(pairs$individual, pairs$site, pairs$species, FUN = length) == 2, ]
  pairs$trait <- pairs$population_mean +
    ifelse(pairs$individual == 1, -1, 1) * sqrt(sim$within_var / 2)
  p5 <- pop_stats(ind[ind$individual <= 5, ])
  p20 <- pop_stats(ind)
  oracle <- pop_stats(pairs)
  c(stats::setNames(community, paste0("c_", names(community))),
    stats::setNames(p5, paste0("p5_", names(p5))),
    stats::setNames(p20, paste0("p20_", names(p20))),
    stats::setNames(oracle, paste0("or_", names(oracle))))
}

sets_of <- function(stats) {
  community <- stats[startsWith(stats, "c_")]
  list(C = community,
       `C+P5` = c(community, stats[startsWith(stats, "p5_")]),
       `C+P20` = c(community, stats[startsWith(stats, "p20_")]),
       `C+oracle` = c(community, stats[startsWith(stats, "or_")]))
}

# statistics of a set that are present in at least 95% of the runs of every table given and are
# not constant (the slope of the within variance on abundance is exactly 0 in the oracle)
usable <- function(statistics, tables) {
  ok <- vapply(statistics, function(s) {
    all(vapply(tables, function(t) mean(is.finite(t[[s]])) >= 1 - max_missing, TRUE)) &&
      stats::sd(unlist(lapply(tables, `[[`, s)), na.rm = TRUE) > 1e-10
  }, TRUE)
  statistics[ok]
}

keep_rows <- function(t, rows) {
  out <- t[rows, ]
  attributes(out)[c("prior", "parameters", "statistics", "class")] <-
    attributes(t)[c("prior", "parameters", "statistics", "class")]
  out
}

cases <- expand.grid(model = c("SS", "PM"), world = c("evolving", "fixed"),
                     stringsAsFactors = FALSE)

# 🚀 Run ----
# ==============================================================================
if (sys.nframe() == 0) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  stamp("tables in", output_dir)

  # 1. reference tables
  future::plan(future::multicore, workers = cores)
  tables <- list()
  minutes <- c()
  for (i in seq_len(nrow(cases))) {
    key <- paste(cases$model[i], cases$world[i], sep = "_")
    file <- file.path(output_dir, paste0(key, ".rds"))
    if (resume && file.exists(file)) {
      tables[[key]] <- readRDS(file)
      stamp("read", key)
      next
    }
    started <- Sys.time()
    tab <- abc_table(make_prior(cases$model[i], cases$world[i]), one_run, n = n_ref + n_test,
                     summarise = summarise_run, seed = 4100 + i)
    minutes[key] <- as.numeric(difftime(Sys.time(), started, units = "mins"))
    tmp <- paste0(file, ".tmp")
    saveRDS(tab, tmp, compress = "xz")
    file.rename(tmp, file)
    tables[[key]] <- tab
    stamp("simulated", key, "in", round(minutes[key], 1), "min")
  }
  future::plan(future::sequential)

  # 2. choice SS vs PM in each world, with each statistic set, on held-out runs
  ref <- lapply(tables, keep_rows, rows = seq_len(n_ref))
  test <- lapply(tables, function(t) as.data.frame(t)[n_ref + seq_len(n_test), ])
  choice <- list()
  per_run <- list()
  for (w in c("evolving", "fixed")) {
    pair <- ref[paste0(c("SS_", "PM_"), w)]
    names(pair) <- c("SS", "PM")
    held <- rbind(data.frame(model = "SS", test[[paste0("SS_", w)]][c("log_dispersal", "sigma",
                                                                       "inter", "log_VE")],
                             p_pri = NA_real_, test[[paste0("SS_", w)]][attr(tables[[1]], "statistics")]),
                  data.frame(model = "PM", test[[paste0("PM_", w)]][c("log_dispersal", "sigma",
                                                                       "inter", "log_VE", "p_pri")],
                             test[[paste0("PM_", w)]][attr(tables[[1]], "statistics")]))
    for (s in names(sets <- sets_of(attr(tables[[1]], "statistics")))) {
      stats_used <- usable(sets[[s]], pair)
      fit <- abc_choose(pair, statistics = stats_used, ntree = ntree, ncores = cores)
      complete <- stats::complete.cases(held[stats_used])
      pred <- predict(fit, held[complete, stats_used], ntree = ntree, ncores = cores)
      correct <- pred$model == held$model[complete]
      key <- paste(w, s, sep = "|")
      choice[[key]] <- data.frame(world = w, set = s, n_statistics = length(stats_used),
                                  n_train = nrow(fit$training), n_test = sum(complete),
                                  oob_error = fit$error, test_error = mean(!correct),
                                  error_SS = mean(!correct[held$model[complete] == "SS"]),
                                  error_PM = mean(!correct[held$model[complete] == "PM"]))
      per_run[[key]] <- data.frame(world = w, set = s, held[complete, c("model", "p_pri")],
                                   chosen = pred$model, probability = pred$probability)
      stamp("choice", key, ": test error", round(mean(!correct), 3), "with",
            length(stats_used), "statistics")
    }
  }
  choice <- do.call(rbind, choice)
  rownames(choice) <- NULL
  per_run <- do.call(rbind, per_run)
  rownames(per_run) <- NULL
  print(choice, digits = 3)

  # 3. recovery of the parameters of the evolving tables with C and C+P5 (J5)
  recovery <- list()
  for (key in c("SS_evolving", "PM_evolving")) {
    sets <- sets_of(attr(tables[[key]], "statistics"))[c("C", "C+P5")]
    for (s in names(sets)) {
      stats_used <- usable(sets[[s]], tables[key])
      r <- abc_recovery(tables[[key]], statistics = stats_used, n_test = n_recovery,
                        ntree = ntree, ncores = cores, seed = 7)
      recovery[[paste(key, s)]] <- data.frame(table = key, set = s,
                                              r[, c("parameter", "r2", "bias", "coverage",
                                                    "width")])
      stamp("recovery", key, s, ":", paste(sprintf("%s %.2f", r$parameter, r$r2),
                                           collapse = "; "))
    }
  }
  recovery <- do.call(rbind, recovery)
  rownames(recovery) <- NULL

  # 4. hypotheses
  err <- function(w, s) choice$test_error[choice$world == w & choice$set == s]
  weak <- function(s) {
    d <- per_run[per_run$world == "evolving" & per_run$set == s & per_run$model == "PM" &
                   per_run$p_pri <= 0.25, ]
    c(error = mean(d$chosen != "PM"), n = nrow(d))
  }
  r2 <- function(key, s) recovery$r2[recovery$table == key & recovery$set == s &
                                       recovery$parameter == "log_G"]
  hypotheses <- data.frame(
    hypothesis = paste0("J", 1:5),
    value = c(err("evolving", "C") - err("evolving", "C+P5"),
              err("evolving", "C+P5") - err("evolving", "C+P20"),
              err("fixed", "C") - err("fixed", "C+P5"),
              weak("C")[["error"]] - weak("C+P5")[["error"]],
              min(r2("SS_evolving", "C+P5"), r2("PM_evolving", "C+P5"))),
    criterion = c(">= 0.05", ">= 0.02", "< 0.02", ">= 0.05",
                  "log_G R2 >= 0.5 with C+P5 and < 0.5 with C, both tables"))
  hypotheses$supported <- c(hypotheses$value[1] >= 0.05, hypotheses$value[2] >= 0.02,
                            hypotheses$value[3] < 0.02, hypotheses$value[4] >= 0.05,
                            hypotheses$value[5] >= 0.5 &&
                              max(r2("SS_evolving", "C"), r2("PM_evolving", "C")) < 0.5)
  print(hypotheses, digits = 3)

  saveRDS(list(choice = choice, per_run = per_run, recovery = recovery, hypotheses = hypotheses,
               weak = rbind(C = weak("C"), `C+P5` = weak("C+P5"), `C+P20` = weak("C+P20"),
                            `C+oracle` = weak("C+oracle")),
               minutes = minutes, n_ref = n_ref, n_test = n_test, date = Sys.Date()),
          output, compress = "xz")
  stamp("saved", output)
}
