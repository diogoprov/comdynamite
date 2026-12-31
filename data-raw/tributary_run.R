# Package A, question 16: simulations of nine basins with a headwater tributary (HT) and a
# mainstem tributary (MT) of the same size, on the real network traced from their Figure S1, with
# the real environment of the tributaries and of the streams that receive them. Criteria: dev/criterios-riachos-pergunta-16.md.
#
#   FIELD=<folder with the data> Rscript data-raw/tributary_run.R     PILOT=1 for its own seeds
#
# One job: the six models (twice the two with evolution) on the rivers, and the control without
# position, sorting and evolution with the same dispersal among all the sites.
source("data-raw/mono_engine.R")
source("data-raw/tributary_design.R")

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "16"))
reps <- as.integer(Sys.getenv("REPS", if (pilot) "4" else "600"))
field_dir <- Sys.getenv("FIELD", "data-raw/mono_empirical")
n_sites <- 180L                      # points of the network in each simulation
models <- c("sorting", "priority", "broad", "plastic", "evolution", "evolution", "both", "both")
seed0 <- 9e6 + if (pilot) 5e5 else 0
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("tributaries", if (pilot) "_pilot" else ""))
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)
field <- read_tributaries(field_dir)
net <- read_network(field_dir)

# The 18 tributaries, the 18 streams that receive them and other points of the real network,
# drawn anew in each simulation, more often close to the tributaries ----
make_streams <- function(par, implicit) {
  others <- sample(seq_along(net$near)[-(1:36)], n_sites - 36L,
                   prob = exp(-net$near[-(1:36)] / 5000))
  i <- c(1:36, others)
  straight <- net$straight[i, i] / 1000                               # km
  down <- net$down[i, i] / 1000
  along <- exp(-down / par$scale - t(down) * par$asymmetry / par$scale)
  fly <- exp(-straight / par$fly_scale)
  diag(along) <- diag(fly) <- 0
  empty <- rowSums(along) < 1e-300                        # no other point of its drainage near
  along[empty, ] <- fly[empty, ]
  kernel <- (1 - par$flight) * along / rowSums(along) + par$flight * fly / rowSums(fly)
  # environment: measured in the 36 sites; elsewhere that of the measured sites of the same size,
  # weighted by distance, with variation of its own
  z <- c(field$x, field$x_into)
  z <- (z - mean(field$x)) / stats::sd(field$x)
  known <- list(small = 1:27, large = 28:36)
  v <- c(z, vapply(37:n_sites, function(k) {
    j <- if (net$large[i[k]]) known$large else known$small
    stats::weighted.mean(z[j], exp(-straight[k, j] / 5) + 1e-9) + stats::rnorm(1, 0, 0.7)
  }, 1))
  real <- par$rho_env * v + sqrt(1 - par$rho_env^2) * stats::rnorm(n_sites)
  env <- unname(50 + real * par$width / sqrt(12))
  land <- if (implicit) landscape_implicit(n_sites) else landscape_matrix(kernel, env)
  land$env <- env
  list(land = land, sites = 1:18, n = n_sites)
}

draw <- function(model) {
  evolves <- model %in% c("evolution", "both")
  list(h2 = if (evolves) stats::runif(1, 0.1, 0.6) else 0,
       plasticity = switch(model, plastic = stats::runif(1, 0.1, 0.6),
                           both = stats::runif(1, -0.4, 0.6), 0),
       dispersal = 10^stats::runif(1, -3, -1),
       sigma = if (model == "broad") stats::runif(1, 40, 80) else stats::runif(1, 7, 15),
       width = stats::runif(1, 40, 100),
       inter = if (model == "priority") stats::runif(1, 1.1, 1.5) else stats::runif(1, 0.2, 1),
       pool = round(stats::runif(1, 1, 2) * field$n_taxa),
       scale = 0.2 * 25^stats::runif(1), asymmetry = 4^stats::runif(1),      # km
       flight = 0.01 * 50^stats::runif(1), fly_scale = 20^stats::runif(1),        # km
       rho_env = stats::runif(1, 0.5, 1))
}

one <- function(model, seed, implicit = FALSE) {
  set.seed(seed)
  par <- draw(model)
  n_sp <<- as.integer(par$pool)
  s <- make_streams(par, implicit)
  env <- s$land$env
  com <- list(n = s$n, optimum = (seq_len(n_sp) - stats::runif(n_sp)) / n_sp * 100, env = env,
              founder = sample(n_sp, s$n, replace = TRUE))
  sim <- run_mono(com, s$land, par$h2, par$dispersal, seed + 1e9, sigma = par$sigma,
                  inter = par$inter, plasticity = par$plasticity)
  site <- site_index(sim, par$dispersal, sigma = par$sigma, inter = par$inter,
                     plasticity = par$plasticity)
  y <- sim$abundance[s$sites, ]
  set.seed(seed + 5e8)
  for (k in which(rowSums(y) > 0)) y[k, ] <- stats::rmultinom(1, field$count[k], y[k, ])
  small <- any(rowSums(y) == 0) || sum(colSums(y) > 0) < 3
  y <- y[, colSums(y) > 0, drop = FALSE]
  v <- c(pair_names, unlist(stat_groups[1:2]))
  st <- if (small) stats::setNames(rep(NA_real_, 14), v) else
    c(pair_stats(y, field$x), empirical_stats(y, NULL, field$x))
  m <- site$monopolized[s$sites]
  data.frame(model = model, implicit = implicit, par, species = ncol(y),
             alpha = mean(rowSums(y > 0)), small = small, m = mean(m),
             d_m = mean(m[1:9]) - mean(m[10:18]), t(st))
}

run_job <- function(i) {
  file <- file.path(jobs_dir, sprintf("job_%05d.rds", i))
  if (file.exists(file)) return("skipped")
  tryCatch({
    t0 <- proc.time()[["elapsed"]]
    out <- lapply(seq_along(models), function(k) one(models[k], (seed0 + i) * 10 + k))
    out <- c(out, list(one("sorting", (seed0 + i) * 10 + 9, TRUE),
                       one("evolution", (seed0 + i) * 10, TRUE)))
    save_job(cbind(job = i, seconds = proc.time()[["elapsed"]] - t0, do.call(rbind, out)), file)
    "done"
  }, error = function(e) paste("ERROR job", i, conditionMessage(e)))
}

stamp("start tributaries", if (pilot) "(pilot)", reps, "jobs,", cores, "cores;", field$n_taxa,
      "taxa; first axis", round(summary(field$pca)$importance[2, 1], 2))
status <- unlist(parallel::mclapply(seq_len(reps), run_job, mc.cores = cores,
                                    mc.preschedule = FALSE))
failed <- !status %in% c("done", "skipped")
stamp("end tributaries", sum(status == "done"), "done,", sum(status == "skipped"), "skipped,",
      sum(failed), "failed")
if (any(failed)) {
  print(utils::head(unique(status[failed]), 5))
  quit(status = 1)
}
