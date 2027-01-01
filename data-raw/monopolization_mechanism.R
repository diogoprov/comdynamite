# Why more immigrants mean less monopolization (M) in some communities and more in others. Two parts:
#   islands   one island per treatment, with the number of immigrants and the number of species among
#             them set apart (an experiment on the mechanism)
#   networks  whole metacommunities, where both change together (the pattern to be explained)
# Criteria: dev/criterios-mecanismo-monopolizacao.md. All communities are simulated.
#
#   FIELD=<folder with the data> Rscript data-raw/monopolization_mechanism.R     PILOT=1: own seeds
#
# DECOMPOSITION, exact, per site. N is the number of residents, p their shares, S = 1 / sum(p^2) the
# effective number of species, c the competition between species relative to within, a the
# competition within, d the emigration and r the mean growth of the residents, weighted by p.
#   load on a rare invader   L = 1 + a c N
#   mean load on residents   l = 1 + a N (c + (1 - c) / S)
#   L - 1 = packing * (subsidy * (1 - d) * r - 1)
#   packing = c / (c + (1 - c) / S)     1 if c = 1, whatever the number of species
#   subsidy = l / ((1 - d) r)           1 for a closed site in equilibrium, > 1 if fed by immigrants
source("data-raw/mono_engine.R")
source("data-raw/stream_design.R")
source("data-raw/tributary_design.R")

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
part <- strsplit(Sys.getenv("PART", "islands,networks"), ",")[[1]]
cores <- as.integer(Sys.getenv("CORES", "16"))
reps <- as.integer(Sys.getenv("REPS", if (pilot) "16" else "224"))
field_dir <- Sys.getenv("FIELD", "data-raw/mono_empirical")
sigma <- 10
seed0 <- 12e6 + if (pilot) 5e5 else 0
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("mechanism", if (pilot) "_pilot" else ""))
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)

# Components of the load on a rare invader, from the last step ----
components <- function(sim, dispersal, inter) {
  now <- sim$history[, , dim(sim$history)[3]]
  size <- rowSums(now)
  p <- now / size
  env <- as.numeric(sim$landscape$env)
  growth <- fit_gauss(env, sim$evolution$genetic, sigma)
  growth[now == 0] <- 0                                    # absent species have no trait
  r_bar <- rowSums(p * growth)
  s_eff <- 1 / rowSums(p^2)
  load_res <- 1 + alpha_intra * size * (inter + (1 - inter) / s_eff)
  data.frame(size = size, rich = rowSums(now >= 1), s_eff = s_eff, r_bar = r_bar,
             packing = inter / (inter + (1 - inter) / s_eff),
             subsidy = load_res / ((1 - dispersal) * r_bar),
             load = 1 + alpha_intra * inter * size)
}

# Islands ----
# Each island has its own sources, one per species, each with a single species at its optimum. The
# sources receive nobody; what the islands and the sources send elsewhere is lost in a sink.
# All the immigrants come from environments at the same distance from that of the island, so more
# species do not bring better adapted ones. The invader has its optimum closer to the island. With
# `arrival` it has its own source and sends as many immigrants as each of the other species, which
# are added to theirs; without it, it never comes, and only its growth when rare is computed.
island_plan <- expand.grid(species = c(1, 2, 4, 8, 16), immigrants = c(0.1, 0.4, 1.6, 6.4, 25.6),
                           arrival = c(FALSE, TRUE))
island_cells <- expand.grid(inter = c(1, 0.95, 0.8), h2 = c(0, 0.3))
island_dist <- 15
invader_dist <- 5
island_d <- 0.1
run_islands <- function(cell, seed) {
  n_sp <<- max(island_plan$species) + 1L                   # the last one is the invader
  n_i <- nrow(island_plan)
  src <- data.frame(island = rep(seq_len(n_i), island_plan$species),
                    sp = sequence(island_plan$species))
  src <- rbind(src, data.frame(island = which(island_plan$arrival), sp = n_sp))
  optimum <- 50 + c(rep(island_dist, n_sp - 1L), invader_dist)
  n <- n_i + nrow(src) + 1L
  sink <- n
  env <- c(rep(50, n_i), optimum[src$sp], 1000)
  size_source <- ((1 - island_d) * fit_gauss(0, 0, sigma) - 1) / alpha_intra
  kernel <- matrix(0, n, n)
  w <- (island_plan$immigrants / island_plan$species)[src$island] / (size_source * island_d)
  stopifnot(w <= 1)
  from <- n_i + seq_len(nrow(src))
  kernel[cbind(from, src$island)] <- w
  kernel[cbind(from, sink)] <- 1 - w
  kernel[seq_len(n_i), sink] <- 1
  kernel[sink, 1] <- 1                                     # the sink is always empty
  land <- landscape_matrix(kernel, env)
  land$env <- env
  sp <- paste0("s", seq_len(n_sp))
  alpha <- matrix(alpha_intra * cell$inter, n_sp, n_sp, dimnames = list(sp, sp))
  diag(alpha) <- alpha_intra
  traits <- data.frame(optimum = optimum, sigma = sigma, r_max = r_max,
                       row.names = sp)
  initial <- matrix(0L, n, n_sp, dimnames = list(NULL, sp))
  initial[cbind(from, src$sp)] <- as.integer(size_source)
  set.seed(seed)
  sim <- simulate_metacommunity(
    land, traits, alpha,
    dispersal = island_d, n_steps = steps_default, seed_steps = numeric(0), seed_mean = 0,
    initial = initial, immigration = "multinomial", record_steps = steps_default - c(1, 0),
    evolution = evolution_control(genetic_var = cell$h2 * var_p, env_var = (1 - cell$h2) * var_p))
  g <- components(sim, island_d, cell$inter)[seq_len(n_i), ]
  end <- sim$history[seq_len(n_i), , dim(sim$history)[3]]
  data.frame(island_plan, g, share_b = end[, n_sp] / g$size,
             igr = log((1 - island_d) * fit_gauss(0, invader_dist, sigma) / g$load))
}

# Networks ----
par_real <- list(width = 70, rho_env = 0.75, asymmetry = 2, flight = 0.07, fly_scale = 4.5)
grid <- function(network, pool, inter, dispersal, h2) {
  expand.grid(network = network, pool = pool, inter = inter, dispersal = dispersal, h2 = h2,
              stringsAsFactors = FALSE)
}
network_cells <- rbind(
  grid(c("river", "plane"), c(10, 25, 50, 100), c(1, 0.95, 0.8), c(0.01, 0.03, 0.1), 0.3),
  grid(c("river", "plane"), c(10, 100), c(1, 0.95, 0.8), c(0.01, 0.1), 0),
  grid(c("green", "milesi"), c(10, 100), c(1, 0.8), c(0.01, 0.1), 0.3))
network_cells$cell <- seq_len(nrow(network_cells))

# The functions that build the two real landscapes, taken from their own scripts ----
take <- function(file, names, into) {
  for (e in as.list(parse(file))) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% names) {
      eval(e, into)
    }
  }
  into
}
if ("networks" %in% part) {
  green <- take("data-raw/stream_run.R", c("spacing", "share_tributary", "make_network",
                                           "make_streams"), new.env())
  green$field <- read_streams(field_dir)
  milesi <- take("data-raw/tributary_run.R", c("n_sites", "make_streams"), new.env())
  milesi$field <- read_tributaries(field_dir)
  milesi$net <- read_network(field_dir)
}

make_place <- function(network, seed) {
  if (network == "river") {
    com <- make_community(seed)
    return(list(kernel = make_landscape(com)$dispersal, env = com$env))
  }
  set.seed(seed)
  if (network == "plane") {                                # 50 sites at random in a square
    n <- 50L
    gap <- as.matrix(stats::dist(cbind(stats::runif(n), stats::runif(n))))
    kernel <- exp(-gap / 0.1)
    diag(kernel) <- 0
    return(list(kernel = kernel / rowSums(kernel), env = stats::runif(n, 0, 100)))
  }
  design <- if (network == "green") green else milesi
  s <- design$make_streams(c(par_real, scale = if (network == "green") 1000 else 1), FALSE)
  list(kernel = s$land$dispersal, env = as.numeric(s$land$env))
}

run_network <- function(place, cell, seed) {
  n_sp <<- as.integer(cell$pool)
  n <- nrow(place$kernel)
  set.seed(seed)
  com <- list(n = n, env = place$env, founder = sample(n_sp, n, replace = TRUE),
              optimum = (seq_len(n_sp) - stats::runif(n_sp)) / n_sp * 100)
  land <- landscape_matrix(place$kernel, place$env)
  land$env <- place$env
  sim <- run_mono(com, land, cell$h2, cell$dispersal, seed + 1e9, sigma = sigma,
                  inter = cell$inter)
  x <- site_index(sim, cell$dispersal, sigma = sigma, inter = cell$inter)
  g <- components(sim, cell$dispersal, cell$inter)
  data.frame(cell = cell$cell, env = place$env, m = x$monopolized, share_b = x$share_b,
             igr = x$igr, igr0 = x$igr0,
             r_b = fit_gauss(place$env, com$optimum[x$best], sigma), g,
             immigrants = expected_immigrants(sim, land, cell$dispersal))
}

run_job <- function(i) {
  file <- file.path(jobs_dir, sprintf("%s_%05d.rds", paste(part, collapse = "_"), i))
  if (file.exists(file)) return("skipped")
  tryCatch({
    t0 <- proc.time()[["elapsed"]]
    out <- list()
    if ("islands" %in% part) {
      out$islands <- do.call(rbind, lapply(seq_len(nrow(island_cells)), function(j) {
        data.frame(job = i, island_cells[j, ], row.names = NULL,
                   run_islands(island_cells[j, ], (seed0 + i) * 10))
      }))
    }
    if ("networks" %in% part) {
      out$networks <- do.call(rbind, lapply(unique(network_cells$network), function(k) {
        place <- make_place(k, seed0 + i)
        do.call(rbind, lapply(which(network_cells$network == k), function(j) {
          cbind(job = i, run_network(place, network_cells[j, ], (seed0 + i) * 10))
        }))
      }))
    }
    out$seconds <- proc.time()[["elapsed"]] - t0
    save_job(out, file)
    "done"
  }, error = function(e) paste("ERROR job", i, conditionMessage(e)))
}
saveRDS(list(islands = island_cells, networks = network_cells), file.path(jobs_dir, "cells.rds"))
stamp("start mechanism", paste(part, collapse = " and "), if (pilot) "(pilot)", reps, "jobs,",
      cores, "cores")
status <- unlist(parallel::mclapply(seq_len(reps), run_job, mc.cores = cores,
                                    mc.preschedule = FALSE))
failed <- !status %in% c("done", "skipped")
stamp("end", sum(status == "done"), "done,", sum(status == "skipped"), "skipped,", sum(failed),
      "failed")
if (any(failed)) {
  print(utils::head(unique(status[failed]), 5))
  quit(status = 1)
}
