# Why monopolization (M) is higher in headwaters on ideal networks (roadmap 2zzzu) and lower on
# two real ones (2zzzw). A factorial between the two designs, always with evolution.
# Criteria: dev/criterios-sinal-cabeceira.md. All communities are simulated.
#
#   FIELD=<folder with the data> Rscript data-raw/headwater_sign.R     PILOT=1 for its own seeds
#
# One job is one community in all the cells, with the same seed. Writes one file per job.
source("data-raw/mono_engine.R")
source("data-raw/stream_design.R")
source("data-raw/tributary_design.R")

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "16"))
reps <- as.integer(Sys.getenv("REPS", if (pilot) "16" else "112"))
field_dir <- Sys.getenv("FIELD", "data-raw/mono_empirical")
h2 <- 0.3
sigma <- 10
seed0 <- 11e6 + if (pilot) 5e5 else 0
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("headwater_sign", if (pilot) "_pilot" else ""))
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)
# the parts of the priors of 2zzzw that are fixed here, near their centres
par_real <- list(width = 70, rho_env = 0.75, asymmetry = 2, flight = 0.07, fly_scale = 4.5)

# Cells. The first level of each factor is that of 2zzzu; the others go towards 2zzzw. `inter` is
# the competition between species relative to that within them ----
pools <- as.integer(strsplit(Sys.getenv("POOLS", "10,100"), ",")[[1]])
cells <- expand.grid(network = c("ideal", "green", "milesi"), env = c("uniform", "placed"),
                     pool = pools, inter = c(1, 0.95, 0.8, 0.6), dispersal = c(0.01, 0.1),
                     stringsAsFactors = FALSE)
cells$cell <- seq_len(nrow(cells))
saveRDS(cells, file.path(jobs_dir, "cells.rds"))

# The functions that build the two real landscapes, taken from their own scripts, which would
# start a run if sourced ----
take <- function(file, names, into) {
  for (e in as.list(parse(file))) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% names) {
      eval(e, into)
    }
  }
  into
}
green <- take("data-raw/stream_run.R", c("spacing", "share_tributary", "make_network",
                                         "make_streams"), new.env())
green$field <- read_streams(field_dir)
milesi <- take("data-raw/tributary_run.R", c("n_sites", "make_streams"), new.env())
milesi$field <- read_tributaries(field_dir)
milesi$net <- read_network(field_dir)

# Landscapes with their positions: `up` is TRUE for the headwater group, FALSE for the group it is
# compared with, and NA for the other sites. On the ideal network the definitions of the two real
# designs are also applied ----
make_place <- function(network, seed) {
  set.seed(seed)
  if (network == "ideal") {
    com <- make_community(seed)
    land <- make_landscape(com)
    set.seed(seed + 1)
    v <- stats::rnorm(com$n)
    near <- exp(-land$dist / 3)
    smooth <- as.numeric(near %*% stats::rnorm(com$n))
    placed <- sort(50 + v * par_real$width / sqrt(12))[rank(smooth, ties.method = "first")]
    head <- com$net$headwater
    # springs whose receiving site is small or large, as the tributaries of Milesi and Melo
    receiver <- com$net$magnitude[com$net$downstream]
    pair <- ifelse(head & !is.na(receiver), receiver <= stats::median(receiver[head], na.rm = TRUE),
                   NA)
    return(list(kernel = land$dispersal, placed = placed, up = head,
                up_green = rank(com$net$distance) / com$n > 2 / 3, up_milesi = pair))
  }
  design <- if (network == "green") green else milesi
  par <- c(par_real, scale = if (network == "green") 1000 else 1)     # metres; km
  s <- design$make_streams(par, FALSE)
  up <- rep(NA, s$n)
  if (network == "green") {
    i <- match(seq_along(green$field$site), s$field)
    up[i] <- upstream(green$field$head, green$field$network) > 0.55
  } else {
    up[1:18] <- rep(c(TRUE, FALSE), each = 9)
  }
  list(kernel = s$land$dispersal, placed = as.numeric(s$land$env), up = up,
       up_green = NA, up_milesi = NA)
}

one <- function(place, cell, seed) {
  n_sp <<- cell$pool
  n <- nrow(place$kernel)
  set.seed(seed)
  env <- if (cell$env == "uniform") stats::runif(n, 0, 100) else place$placed
  com <- list(n = n, env = env, founder = sample(n_sp, n, replace = TRUE),
              optimum = (seq_len(n_sp) - stats::runif(n_sp)) / n_sp * 100)
  land <- landscape_matrix(place$kernel, env)
  land$env <- env
  sim <- run_mono(com, land, h2, cell$dispersal, seed + 1e9, sigma = sigma, inter = cell$inter)
  x <- site_index(sim, cell$dispersal, sigma = sigma, inter = cell$inter)
  data.frame(cell = cell$cell, up = place$up, up_green = place$up_green,
             up_milesi = place$up_milesi, m = x$monopolized, open = x$open, size = x$size,
             share_b = x$share_b, env = env, immigrants = expected_immigrants(sim, land,
                                                                             cell$dispersal),
             founded = x$best %in% com$founder)
}

run_job <- function(i) {
  file <- file.path(jobs_dir, sprintf("job_%05d.rds", i))
  if (file.exists(file)) return("skipped")
  tryCatch({
    t0 <- proc.time()[["elapsed"]]
    out <- lapply(unique(cells$network), function(k) {
      place <- make_place(k, seed0 + i)
      do.call(rbind, lapply(which(cells$network == k), function(j) {
        one(place, cells[j, ], (seed0 + i) * 10)
      }))
    })
    save_job(cbind(job = i, seconds = proc.time()[["elapsed"]] - t0, do.call(rbind, out)), file)
    "done"
  }, error = function(e) paste("ERROR job", i, conditionMessage(e)))
}

stamp("start headwater sign", if (pilot) "(pilot)", reps, "jobs,", nrow(cells), "cells,", cores,
      "cores")
status <- unlist(parallel::mclapply(seq_len(reps), run_job, mc.cores = cores,
                                    mc.preschedule = FALSE))
failed <- !status %in% c("done", "skipped")
stamp("end", sum(status == "done"), "done,", sum(status == "skipped"), "skipped,", sum(failed),
      "failed")
if (any(failed)) {
  print(utils::head(unique(status[failed]), 5))
  quit(status = 1)
}
