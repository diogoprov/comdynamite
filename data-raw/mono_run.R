# Package A, monopolization: the runs of the four studies and of the sensitivity analysis.
# Design and criteria: dev/plano-pacote-monopolizacao.md. Functions: mono_engine.R.
#
#   STUDY=q16 Rscript data-raw/mono_run.R          one of q16, q13, q30, q07, sens
#   PILOT=1 STUDY=q16 Rscript data-raw/mono_run.R  a few communities with seeds of their own
#
# One job is one community through all the cells of its study (paired contrasts), written to
# data-raw/mono_jobs/<study>/ (ignored by git). Finished jobs are skipped, so a run can resume;
# OVERWRITE=1 repeats them.
source("data-raw/mono_engine.R")

# Settings ----
study <- Sys.getenv("STUDY", "q16")
pilot <- Sys.getenv("PILOT", "0") == "1"
overwrite <- Sys.getenv("OVERWRITE", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "16"))
reps_full <- c(q16 = 200, q13 = 100, q30 = 100, q07 = 2000, sens = 50)
reps_pilot <- c(q16 = 8, q13 = 4, q30 = 4, q07 = 32, sens = 2)
stopifnot(study %in% names(reps_full))
reps <- as.integer(Sys.getenv("REPS", (if (pilot) reps_pilot else reps_full)[[study]]))
# seeds: apart for each study, and never those of the pilots (901 to 924 in the design)
seed0 <- c(q16 = 1e6, q13 = 2e6, q30 = 3e6, q07 = 4e6, sens = 5e6)[[study]] +
  if (pilot) 5e5 else 0
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0(study, if (pilot) "_pilot" else ""))
dir.create(jobs_dir, recursive = TRUE, showWarnings = FALSE)

h2_levels <- c(0, 0.1, 0.5)

# Cells ----
cells <- switch(study,
  q16 = expand.grid(landscape = c("river", "long", "drift", "overland", "implicit"),
                    dispersal = c(0.001, 0.01, 0.1), h2 = h2_levels, stringsAsFactors = FALSE),
  # `bank`: germination of a bank with survival 0.9, or the control without a bank whose
  # evolution is slower by the mean time to germinate or die, 1 / (1 - (1 - g) s) steps
  q13 = expand.grid(scenario = c("constant", "slow", "fast", "fluctuating"),
                    bank = c("none", "bank0.5", "bank0.2", "control0.5", "control0.2"),
                    dispersal = c(0.001, 0.01), h2 = h2_levels, stringsAsFactors = FALSE),
  q30 = expand.grid(disturb = c("independent_0", "independent_1e-04", "independent_3e-04",
                                "independent_0.001", "independent_0.003", "independent_0.01",
                                "independent_0.03", "clustered_0.001", "clustered_0.003",
                                "clustered_0.01"),
                    dispersal = c(0.001, 0.01, 0.1), h2 = h2_levels, stringsAsFactors = FALSE),
  q07 = data.frame(model = c("evolution", "sorting", "priority", "broad", "plastic")),
  # one change at a time around the central cell of question 16 (river, dispersal 0.01)
  sens = expand.grid(change = c("base", "sigma7", "sigma15", "sites100", "branching0.1",
                                "branching0.6", "steps3000", "rare5"),
                     h2 = h2_levels, stringsAsFactors = FALSE))
cells$cell <- seq_len(nrow(cells))

# One site table with the position in the network ----
add_position <- function(x, com, sim, land, dispersal) {
  x$headwater <- com$net$headwater
  x$magnitude <- com$net$magnitude
  x$immigrants <- expected_immigrants(sim, land, dispersal)
  x
}

# Cells of each study, for one community ----
cell_q16 <- function(com, cell, seed) {
  land <- make_landscape(com, cell$landscape)
  sim <- run_mono(com, land, cell$h2, cell$dispersal, seed)
  add_position(site_index(sim, cell$dispersal), com, sim, land, cell$dispersal)
}

cell_q13 <- function(com, cell, seed) {
  land <- make_landscape(com)
  env_time <- make_env_time(com$env, cell$scenario, steps_default, com$seed + 7e7)
  g <- if (cell$bank == "none") 1 else as.numeric(sub("bank|control", "", cell$bank))
  s <- 0.9
  is_bank <- startsWith(cell$bank, "bank")
  per <- if (startsWith(cell$bank, "control")) 1 / (1 - (1 - g) * s) else 1
  g_run <- if (is_bank) g else 1
  s_run <- if (is_bank) s else 1
  sim <- run_mono(com, land, cell$h2, cell$dispersal, seed, env_time = env_time,
                  germination = g_run, survival = s_run, steps_per_generation = per)
  x <- site_index(sim, cell$dispersal, env_time, germination = g_run, survival = s_run)
  add_position(x, com, sim, land, cell$dispersal)
}

cell_q30 <- function(com, cell, seed) {
  land <- make_landscape(com)
  part <- strsplit(cell$disturb, "_")[[1]]
  events <- make_disturbance(com, as.numeric(part[2]), part[1], steps_default, com$seed + 7e7)
  sim <- run_mono(com, land, cell$h2, cell$dispersal, seed, disturbance = events)
  x <- add_position(site_index(sim, cell$dispersal), com, sim, land, cell$dispersal)
  # steps since the last extinction; NA if the site was never disturbed
  last <- if (is.null(events)) rep(NA_integer_, com$n) else
    apply(events, 1, function(v) if (any(v == 1)) max(which(v == 1)) else NA_integer_)
  x$since <- steps_default - last
  x
}

cell_sens <- function(seed_com, cell, seed) {
  ch <- cell$change
  com <- make_community(seed_com, n = if (ch == "sites100") 100L else 50L,
                        branching = switch(ch, branching0.1 = 0.1, branching0.6 = 0.6, 0.3))
  sigma <- switch(ch, sigma7 = 7, sigma15 = 15, 10)
  land <- make_landscape(com)
  sim <- run_mono(com, land, cell$h2, 0.01, seed, sigma = sigma,
                  n_steps = if (ch == "steps3000") 3000L else steps_default)
  add_position(site_index(sim, 0.01, sigma = sigma, rare = if (ch == "rare5") 0.05 else share_rare),
               com, sim, land, 0.01)
}

# Question 7: parameters drawn from priors, and the statistics an ecologist could compute ----
# Five models: evolution; the same without it (sorting); ecological priority, competition
# between species stronger than within; broad niches, close to neutral; and adaptive plasticity
# without evolution, whose populations also differ among sites as local adaptation would do.
draw_q07 <- function(model) {
  list(h2 = if (model == "evolution") stats::runif(1, 0.1, 0.6) else 0,
       dispersal = 10^stats::runif(1, -3, -1),
       sigma = if (model == "broad") stats::runif(1, 40, 80) else stats::runif(1, 7, 15),
       inter = if (model == "priority") stats::runif(1, 1.1, 1.5) else 1,
       plasticity = if (model == "plastic") stats::runif(1, 0.1, 0.6) else 0,
       width = stats::runif(1, 40, 100), lambda = stats::runif(1),
       landscape = sample(c("river", "long"), 1))
}

adj_r2 <- function(y, x) {
  x <- cbind(1, x)
  q <- qr(x)
  n <- nrow(y)
  y <- scale(y, scale = FALSE)
  r2 <- sum(qr.fitted(q, y)^2) / sum(y^2)
  1 - (1 - r2) * (n - 1) / (n - q$rank)
}

stats_q07 <- function(sim, com, land, tree, plasticity) {
  y <- sim$abundance
  keep <- rowSums(y) > 0
  y <- y[keep, colSums(y) > 0, drop = FALSE]
  if (nrow(y) < 20 || ncol(y) < 3) return(NULL)
  env <- as.numeric(land$env)[keep]
  xy <- as.matrix(land$coords)[keep, ]
  sp <- colnames(y)
  opt <- stats::setNames(sim$traits$optimum, rownames(sim$traits))[sp]
  base <- unlist(summary_stats(y, tree = ape::keep.tip(tree, sp), trait = opt, env = env,
                               coords = xy))
  p <- y / rowSums(y)
  hel <- sqrt(p)
  poly_env <- cbind(env, env^2)
  poly_xy <- cbind(xy, xy^2, xy[, 1] * xy[, 2])
  r_env <- adj_r2(hel, poly_env)
  r_xy <- adj_r2(hel, poly_xy)
  r_all <- adj_r2(hel, cbind(poly_env, poly_xy))
  # niche of each species as seen in the field: abundance-weighted mean and SD of the environment
  w <- t(t(y) / colSums(y))
  centre <- colSums(w * env)
  breadth <- sqrt(pmax(colSums(w * outer(env, centre, "-")^2), 0))
  top <- max.col(p, ties.method = "first")
  cwm <- as.numeric(p %*% opt)
  # trait of each population, the mean of 10 individuals measured where they live
  z <- (sim$evolution$genetic + plasticity * (as.numeric(land$env) - mean(land$env)))[keep, sp]
  ok <- y >= 10
  z <- ifelse(ok, z + stats::rnorm(length(z), 0, sqrt(var_p / 10)), NA)
  long <- data.frame(z = as.numeric(z), env = rep(env, length(sp)), sp = rep(sp, each = nrow(y)))
  long <- long[!is.na(long$z), ]
  z_in <- long$z - stats::ave(long$z, long$sp)
  e_in <- long$env - stats::ave(long$env, long$sp)
  itv <- c(itv_share = sum(z_in^2) / sum((long$z - mean(long$z))^2),
           itv_slope = if (sum(e_in^2) > 0) sum(z_in * e_in) / sum(e_in^2) else NA,
           itv_cor = if (sum(e_in^2) > 0) stats::cor(z_in, e_in) else NA,
           itv_match = mean(abs(long$z - long$env)))
  # the trait of the best represented population of each site against its species mean: does the
  # gap between species and environment close within species?
  z_top <- z[cbind(seq_len(nrow(z)), top)]
  gap_sp <- opt[top] - env
  gap_pop <- z_top - env
  itv <- c(itv, itv_gain = mean(abs(gap_sp) - abs(gap_pop), na.rm = TRUE))
  c(base, env_r2 = r_env, space_r2 = r_xy, env_pure = r_all - r_xy, space_pure = r_all - r_env,
    breadth_mean = mean(breadth), breadth_sd = stats::sd(breadth),
    dominance = mean(apply(p, 1, max)), top_field = mean(abs(centre[top] - env)),
    cwm_cor = suppressWarnings(stats::cor(cwm, env)), cwm_gap = mean(abs(cwm - env)),
    top_gap = mean(abs(gap_sp)), itv)
}

job_q07 <- function(seed_com) {
  out <- lapply(seq_len(nrow(cells)), function(k) {
    model <- cells$model[k]
    set.seed(seed_com * 10 + k)
    par <- draw_q07(model)
    com <- make_community(seed_com * 10 + k, env_range = 50 + c(-0.5, 0.5) * par$width)
    set.seed(seed_com * 10 + k + 5e8)
    tree <- treeshapesim::sim_tree_shape(n_sp)
    traits <- species_traits(tree, lambda = par$lambda, uniform_optima = TRUE)
    com$optimum <- traits$optimum
    land <- make_landscape(com, par$landscape)
    sim <- run_mono(com, land, par$h2, par$dispersal, seed_com * 10 + k + 1e9,
                    sigma = par$sigma, inter = par$inter, plasticity = par$plasticity)
    tree$tip.label <- rownames(sim$traits)
    site <- site_index(sim, par$dispersal, sigma = par$sigma, inter = par$inter,
                     plasticity = par$plasticity)
    st <- stats_q07(sim, com, land, tree, par$plasticity)
    if (is.null(st)) return(NULL)
    data.frame(community = seed_com, model = model, par[names(par) != "landscape"],
               long = par$landscape == "long", m = mean(site$monopolized),
               open = mean(site$open), sorted = mean(site$sorted), t(st))
  })
  do.call(rbind, out)
}

# Jobs ----
run_job <- function(i) {
  file <- file.path(jobs_dir, sprintf("job_%05d.rds", i))
  if (file.exists(file) && !overwrite) return("skipped")
  seed_com <- seed0 + i
  tryCatch({
    if (study == "q07") {
      out <- job_q07(seed_com)
    } else {
      # sites of questions 13 start in 0 to 80, so that the change stays in the range of optima
      com <- if (study == "sens") NULL else
        make_community(seed_com, env_range = if (study == "q13") c(0, 80) else c(0, 100))
      out <- lapply(seq_len(nrow(cells)), function(k) {
        seed <- seed_com * 200 + k
        x <- switch(study, q16 = cell_q16(com, cells[k, ], seed),
                    q13 = cell_q13(com, cells[k, ], seed), q30 = cell_q30(com, cells[k, ], seed),
                    sens = cell_sens(seed_com, cells[k, ], seed))
        cbind(community = i, cell = k, x)
      })
      out <- do.call(rbind, out)
    }
    save_job(out, file)
    "done"
  }, error = function(e) paste("ERROR job", i, conditionMessage(e)))
}

stamp("start", study, if (pilot) "(pilot)", reps, "communities,", nrow(cells), "cells,", cores,
      "cores")
save_job(cells, file.path(jobs_dir, "cells.rds"))
status <- unlist(parallel::mclapply(seq_len(reps), run_job, mc.cores = cores,
                                    mc.preschedule = FALSE))
failed <- !status %in% c("done", "skipped")
stamp("end", study, sum(status == "done"), "done,", sum(status == "skipped"), "skipped,",
      sum(failed), "failed")
if (any(failed)) {
  print(utils::head(unique(status[failed]), 5))
  quit(status = 1)
}
