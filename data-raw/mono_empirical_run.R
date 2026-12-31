# Package A, question 7: simulations with the sampling design of the two field data sets.
# Criteria: dev/criterios-comparacao-empirica.md. No field data are read here.
#
#   DATA=brans Rscript data-raw/mono_empirical_run.R           brans or tundra
#   PILOT=1 DATA=brans Rscript data-raw/mono_empirical_run.R   seeds of its own
#
# One job simulates the six models with parameters of its own, twice for the two models with
# evolution, and is written to data-raw/mono_jobs/empirical_<data>/ (ignored by git). Finished
# jobs are skipped, so a run can resume.
source("data-raw/mono_engine.R")
source("data-raw/mono_empirical_stats.R")

# Settings ----
data_set <- Sys.getenv("DATA", "brans")
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "16"))
reps <- as.integer(Sys.getenv("REPS", if (pilot) "50" else "1500"))
design <- list(
  brans = list(sites = 83L, species = 27L, count = c(100, 1000), measured = c(5, 30),
               trait_share = 1, min_measured = 0L),
  tundra = list(sites = 325L, species = 57L, count = NULL, measured = c(3, 3),
                trait_share = 0.57, min_measured = 10L))[[data_set]]
stopifnot(!is.null(design))
models <- c("sorting", "priority", "broad", "plastic", "evolution", "evolution", "both", "both")
seed0 <- c(brans = 6e6, tundra = 7e6)[[data_set]] + if (pilot) 5e5 else 0
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("empirical_", data_set, if (pilot) "_pilot" else ""))
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)

# Priors ----
draw <- function(model) {
  evolves <- model %in% c("evolution", "both")
  list(h2 = if (evolves) stats::runif(1, 0.1, 0.6) else 0,
       plasticity = switch(model, plastic = stats::runif(1, 0.1, 0.6),
                           both = stats::runif(1, -0.4, 0.6), 0),
       dispersal = 10^stats::runif(1, -3, -1),
       sigma = if (model == "broad") stats::runif(1, 40, 80) else stats::runif(1, 7, 15),
       width = stats::runif(1, 40, 100),
       inter = if (model == "priority") stats::runif(1, 1.1, 1.5) else stats::runif(1, 0.5, 1),
       pool = round(stats::runif(1, 1, 2) * design$species),
       # the measured trait and gradient stand for the adaptive trait and the real environment
       rho_trait = stats::runif(1, 0.3, 1), rho_env = stats::runif(1, 0.5, 1),
       # part of the unrelated variation of the trait that is among populations of a species
       noise_within = stats::runif(1, 0, 0.5))
}

# What an ecologist would have measured in a simulated community ----
sample_community <- function(sim, env, par) {
  y <- sim$abundance
  if (!is.null(design$count)) {
    n <- round(stats::runif(1, design$count[1], design$count[2]))
    for (i in which(rowSums(y) > 0)) y[i, ] <- stats::rmultinom(1, n, y[i, ])
  }
  z <- sim$evolution$genetic + par$plasticity * (env - mean(env))
  z[y == 0 | sim$abundance < 1] <- NA
  scale_z <- stats::sd(z, na.rm = TRUE)
  other <- sqrt(1 - par$noise_within) * rep(stats::rnorm(ncol(z)), each = nrow(z)) +
    sqrt(par$noise_within) * stats::rnorm(length(z))
  measured <- round(stats::runif(1, design$measured[1], design$measured[2]))
  error <- stats::rnorm(length(z), 0, sqrt(var_p / measured) / scale_z)
  z <- par$rho_trait * (z - mean(z, na.rm = TRUE)) / scale_z +
    sqrt(1 - par$rho_trait^2) * other + error
  z[stats::runif(length(z)) > design$trait_share] <- NA
  x <- par$rho_env * (env - mean(env)) / stats::sd(env) +
    sqrt(1 - par$rho_env^2) * stats::rnorm(length(env))
  sp <- colSums(y) > 0 & colSums(!is.na(z)) >= design$min_measured
  y <- y[, sp, drop = FALSE]
  keep <- rowSums(y) > 0
  list(y = y[keep, , drop = FALSE], z = z[keep, sp, drop = FALSE], x = x[keep])
}

one <- function(model, seed) {
  set.seed(seed)
  par <- draw(model)
  n_sp <<- as.integer(par$pool)
  com <- list(n = design$sites, optimum = (seq_len(n_sp) - stats::runif(n_sp)) / n_sp * 100,
              env = 50 + (stats::runif(design$sites) - 0.5) * par$width,
              founder = sample(n_sp, design$sites, replace = TRUE))
  land <- landscape_implicit(com$n)
  land$env <- com$env
  sim <- run_mono(com, land, par$h2, par$dispersal, seed + 1e9, sigma = par$sigma,
                  inter = par$inter, plasticity = par$plasticity)
  site <- site_index(sim, par$dispersal, sigma = par$sigma, inter = par$inter,
                     plasticity = par$plasticity)
  set.seed(seed + 5e8)
  field <- sample_community(sim, com$env, par)
  small <- ncol(field$y) < 3 || nrow(field$y) < 20
  st <- if (small) NA else empirical_stats(field$y, field$z, field$x)
  if (small) st <- stats::setNames(rep(NA_real_, 13), unlist(stat_groups))
  data.frame(model = model, par, m = mean(site$monopolized), sites = nrow(field$y),
             species = ncol(field$y), alpha = mean(rowSums(field$y > 0)), small = small, t(st))
}

run_job <- function(i) {
  file <- file.path(jobs_dir, sprintf("job_%05d.rds", i))
  if (file.exists(file)) return("skipped")
  tryCatch({
    t0 <- proc.time()[["elapsed"]]
    out <- lapply(seq_along(models), function(k) one(models[k], (seed0 + i) * 10 + k))
    out <- do.call(rbind, out)
    save_job(cbind(job = i, seconds = proc.time()[["elapsed"]] - t0, out), file)
    "done"
  }, error = function(e) paste("ERROR job", i, conditionMessage(e)))
}

stamp("start", data_set, if (pilot) "(pilot)", reps, "jobs,", cores, "cores")
status <- unlist(parallel::mclapply(seq_len(reps), run_job, mc.cores = cores,
                                    mc.preschedule = FALSE))
failed <- !status %in% c("done", "skipped")
stamp("end", data_set, sum(status == "done"), "done,", sum(status == "skipped"), "skipped,",
      sum(failed), "failed")
if (any(failed)) {
  print(utils::head(unique(status[failed]), 5))
  quit(status = 1)
}
