# Genetic dilution: why residents adapt better when the same number of immigrants is divided among
# more species. Gene flow happens within species, so the load of a species should depend on its own
# immigrants over its own residents, m = I / N, and on nothing else. Experiment on islands.
# Criteria: dev/criterios-diluicao-genetica.md. All communities are simulated.
#
#   Rscript data-raw/genetic_dilution.R     PILOT=1 for its own seeds
#
# Each island has its own sources, one per species, with a single species at its optimum. Every
# source is at the same distance from the environment of the island. Three sets of islands:
#   curve     one species, a ladder of immigrants: the reference, lag as a function of m
#   split     a focal species with a head start and fixed immigrants; the others bring a fixed
#             total, divided among 1, 3 or 15 species
#   supply    1 to 16 species, no head start, with the total of immigrants fixed or with the
#             immigrants of each species fixed
source("data-raw/mono_engine.R")

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "16"))
reps <- as.integer(Sys.getenv("REPS", if (pilot) "8" else "224"))
seed0 <- 13e6 + if (pilot) 5e5 else 0
sigma <- 10
h2 <- 0.3
dispersal <- 0.1               # emigration of the islands and of the sources
island_env <- 50
source_dist <- 15
n_last <- 20L                  # steps over which abundances are averaged
inters <- c(1, 0.8, 0.5)       # competition between species relative to within
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("dilution", if (pilot) "_pilot" else ""))
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)

# Islands: immigrants per step of the focal species (the first) and of each of the others ----
curve <- data.frame(set = "curve", species = 1, focal = c(0.1 * 2^(seq(0, 16) / 2), 31), other = 0,
                    head = FALSE)
split <- expand.grid(set = "split", species = c(1, 2, 4, 16), focal = c(0.4, 1.6, 6.4))
split$other <- ifelse(split$species > 1, 25.6 / pmax(split$species - 1, 1), 0)
split$head <- TRUE
supply <- expand.grid(set = c("total", "each"), species = c(1, 2, 4, 8, 16), level = c(1.6, 6.4))
supply$focal <- ifelse(supply$set == "total", supply$level * 4 / supply$species, supply$level)
supply$other <- supply$focal
supply$head <- FALSE
supply$level <- NULL
plan <- rbind(curve, split[names(curve)], supply[names(curve)])
plan$island <- seq_len(nrow(plan))

run_islands <- function(inter, seed) {
  n_sp <<- as.integer(max(plan$species))
  n_i <- nrow(plan)
  src <- data.frame(island = rep(plan$island, plan$species), sp = sequence(plan$species))
  src$immigrants <- ifelse(src$sp == 1, plan$focal[src$island], plan$other[src$island])
  n <- n_i + nrow(src) + 1L                                # the last one is an empty sink
  from <- n_i + seq_len(nrow(src))
  size_source <- ((1 - dispersal) * fit_gauss(0, 0, sigma) - 1) / alpha_intra
  w <- src$immigrants / (size_source * dispersal)
  stopifnot(w <= 1)
  kernel <- matrix(0, n, n)
  kernel[cbind(from, src$island)] <- w
  kernel[cbind(from, n)] <- 1 - w
  kernel[seq_len(n_i), n] <- 1
  kernel[n, 1] <- 1
  env <- c(rep(island_env, n_i), rep(island_env + source_dist, nrow(src)), 1000)
  land <- landscape_matrix(kernel, env)
  sp <- paste0("s", seq_len(n_sp))
  traits <- data.frame(optimum = rep(island_env + source_dist, n_sp), sigma = sigma,
                       r_max = r_max, row.names = sp)
  alpha <- matrix(alpha_intra * inter, n_sp, n_sp, dimnames = list(sp, sp))
  diag(alpha) <- alpha_intra
  initial <- matrix(0L, n, n_sp, dimnames = list(NULL, sp))
  initial[cbind(from, src$sp)] <- as.integer(size_source)
  initial[plan$island[plan$head], 1] <- as.integer(size_source)
  set.seed(seed)
  sim <- simulate_metacommunity(
    land, traits, alpha, dispersal = dispersal, n_steps = steps_default, seed_steps = numeric(0),
    seed_mean = 0, initial = initial, immigration = "multinomial",
    record_steps = seq(steps_default - n_last + 1, steps_default),
    evolution = evolution_control(genetic_var = h2 * var_p, env_var = (1 - h2) * var_p))
  size <- apply(sim$history, c(1, 2), mean)
  at <- cbind(src$island, src$sp)
  data.frame(inter = inter, plan[src$island, ], sp = src$sp, immigrants = src$immigrants,
             size = size[at], total = rowSums(size)[src$island],
             lag = ifelse(sim$abundance[at] > 0,
                          (sim$evolution$genetic[at] - island_env) / source_dist, NA),
             row.names = NULL)
}

run_job <- function(i) {
  file <- file.path(jobs_dir, sprintf("job_%05d.rds", i))
  if (file.exists(file)) return("skipped")
  tryCatch({
    out <- do.call(rbind, lapply(inters, run_islands, seed = (seed0 + i) * 10))
    save_job(cbind(job = i, out), file)
    "done"
  }, error = function(e) paste("ERROR job", i, conditionMessage(e)))
}
stamp("start dilution", if (pilot) "(pilot)", reps, "jobs,", nrow(plan), "islands,", cores, "cores")
status <- unlist(parallel::mclapply(seq_len(reps), run_job, mc.cores = cores,
                                    mc.preschedule = FALSE))
failed <- !status %in% c("done", "skipped")
stamp("end", sum(status == "done"), "done,", sum(status == "skipped"), "skipped,", sum(failed),
      "failed")
if (any(failed)) {
  print(utils::head(unique(status[failed]), 5))
  quit(status = 1)
}
