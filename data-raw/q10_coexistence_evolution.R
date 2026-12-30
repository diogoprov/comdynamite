# Question 10 of dev/perguntas-em-aberto.md: does rapid evolution stabilise or destabilise
# coexistence in a metacommunity of several species?
#
# Inputs: none (every metacommunity is simulated here). Outputs: one file per community in
# JOBS (not versioned) and data-raw/q10_coexistence_evolution.rds. Run from the package root:
#   PILOT=1 Rscript data-raw/q10_coexistence_evolution.R   # cost and failures, other seeds
#   CORES=16 Rscript data-raw/q10_coexistence_evolution.R
# Finished communities are skipped on a rerun; empty JOBS to start again.
#
# DESIGN (fixed before the pilot; only the ability of the engine to follow a rare invader was
# tried before, in one community).
# * Deterministic runs of simulate_metacommunity() (no demographic noise, drift or founder
#   sampling): 25 sites, 6 species, Beverton-Holt competition. The community (landscape,
#   optima, r_max) is the replicate, and every comparison is paired within it.
# * Invasion growth rate (IGR) of each species into the community that the other five form
#   in 1500 steps, evolving or not. The invader starts at 1e-60 individuals per site and
#   has 200 steps to reach its own distribution among sites and its own adaptation to the
#   residents; IGR = mean log growth of its whole population over the next 300. Every 50
#   steps its total goes back to the initial one, with the same distribution and genetic
#   means, so that it stays rare; the first step of each block is not measured. Invader and
#   residents are thus both adapted to the resident state, the eco-evolutionary IGR of
#   Yamamichi, Gibbs & Levine (2022, doi:10.1111/ele.14078). Secondary: the "naive" IGR of
#   steps 2 to 6, before the invader adapts.
# * Evolution: heritability h2 of the optimum of 0, 0.1 or 0.5, with the same phenotypic
#   variance (20; niche breadth 10), so that the load of the variance on growth is the same
#   and only the response to selection differs. In each resident community, invaders with
#   and without evolution enter together, as they are too rare to affect each other: this
#   separates the evolution of residents (R) from that of the invader (I).
# * Cells (48): dispersal 0.001, 0.01, 0.1; landscape implicit (all sites equally connected)
#   or grid (5 x 5 torus, autocorrelated environment); environment constant or fluctuating
#   (AR(1) in each site, SD 10, autocorrelation 0.9); r_max equal or uneven (log-normal, SD
#   0.1); competition between species equal to that within (1) or half of it (0.5).
# * Mechanisms: coexistence_mechanisms(scale = "spatial"), invader minus the mean of the
#   residents (equal weights, Ellner et al. 2019, doi:10.1111/ele.13159). `temporal` is the
#   rest of the IGR: the mean log minus the arithmetic mean growth (0 if constant).
#
# MEASURES, per community and level of evolution, over the six species as invaders:
#   S = mean IGR   stabilisation: the average advantage of being rare
#   I = SD of IGR  inequality among species
#   M = min IGR    every species can invade if M > 0
#
# CRITERIA. For each cell and h2 (0.1, 0.5), change from h2 = 0 to both evolving, mean over
# communities with a bootstrap 95% CI. A change counts only if its CI excludes 0 and it is
# at least 10% of the mean of the measure (absolute value) without evolution.
#   C1 ANSWER: "destabilises" if S falls in at least 80% of the 96 combinations,
#      "stabilises" if it rises in at least 80%, otherwise "it depends", with the factors.
#   C2 "equalises" if I falls in at least 80% of them.
#   C3 net effect: change in the share of communities with M > 0, and in M, by the same rule.
#   C4 mechanism: the component of the change in S with the largest absolute value, and
#      whether it is the same in at least 80% of the combinations where S changes.
#   C5 whose evolution: S with only R or only I evolving, and the interaction. No threshold.
# VALIDITY (a cell that fails is reported and leaves C1 to C4):
#   V1 components add up to the realised growth (1e-8).
#   V2 residents at equilibrium: |mean log growth| of the residents below 0.01 per step.
#   V3 invaders stay rare and representable (total between 1e-140 and 1e-3).
#   V4 at least 90% of the species with IGR > 0.005 persist (total abundance above 1) after
#      3000 steps of the community of six. With several species mutual invasibility and
#      coexistence are not equivalent (Spaak & Schreiber 2023, doi:10.1111/ele.14302), so
#      this is checked, not assumed.
#   V2 and V3 hold in at least 95% of the invasions of the cell.
#   C6 (secondary, no threshold) persistence without invasibility: species with IGR < -0.005
#      that persist in the community of six and do not decline (log growth above -0.001 per
#      step over its last 1000 steps), that is, an advantage of having arrived together.
# AMENDMENTS after a first pilot of 48 communities, of which only the validity checks were
# read, not the effects of evolution. (a) The invader started at 1e-150 without the return to
# rarity: fast invaders stopped being rare, and slow ones fell below 1e-160, where a product
# in the engine underflows and emigrants vanish (V1 and V3 failed). (b) 1000 steps before the
# invasion and a window of 100 were short for V2, whose limit was 1e-3: in a fluctuating
# environment the mean growth over a window is not exactly 0. (c) V4 asked for agreement in
# both directions; persistence with a negative IGR is a result (C6), not an error.
# LIMITS known in advance: competition does not depend on the traits, so evolution cannot
# create niche differences by character displacement in competition, only through the
# environment; the genetic variance is constant; there is no drift.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "16"))
reps <- as.integer(Sys.getenv("REPS", if (pilot) "2" else "50"))
jobs_dir <- Sys.getenv("JOBS", if (pilot) "data-raw/q10_jobs_pilot" else "data-raw/q10_jobs")
seed0 <- if (pilot) 99e6 else 10e6  # the pilot never shares a seed with the study
side <- 5
n_sites <- side^2
n_sp <- 6
sigma <- 10
var_p <- 20
h2_levels <- c(0, 0.1, 0.5)
alpha_intra <- 0.01
n_resident <- 1500
n_block <- 50
blocks_settle <- 4
blocks_window <- 6
n_full <- 3000
rare <- 1e-60
cells <- expand.grid(dispersal = c(0.001, 0.01, 0.1), landscape = c("implicit", "grid"),
                     environment = c("constant", "fluctuating"), r_max = c("equal", "uneven"),
                     inter = c(1, 0.5), stringsAsFactors = FALSE)
parts <- c("baseline", "environment", "competition", "interaction", "storage",
           "density_covariance")

# Community ----
make_community <- function(cell) {
  land <- if (cell$landscape == "grid") landscape_grid(side) else landscape_implicit(n_sites)
  # one optimum in each sixth of the gradient, at random within it
  optimum <- (seq_len(n_sp) - stats::runif(n_sp)) / n_sp * 100
  r_max <- 5 * if (cell$r_max == "uneven") exp(stats::rnorm(n_sp, 0, 0.1)) else rep(1, n_sp)
  traits <- data.frame(optimum = optimum, sigma = sigma, r_max = r_max,
                       row.names = paste0("s", seq_len(n_sp)))
  env <- as.numeric(as.matrix(land$env))
  # deviations of each site over the longest run; constant sites have none
  noise <- matrix(0, n_sites, n_full)
  if (cell$environment == "fluctuating") {
    noise[, 1] <- stats::rnorm(n_sites, 0, 10)
    for (t in 2:n_full) {
      noise[, t] <- 0.9 * noise[, t - 1] + stats::rnorm(n_sites, 0, 10 * sqrt(1 - 0.9^2))
    }
  }
  list(land = land, traits = traits, env_time = env + noise)
}

# deterministic run; `g` is the genetic variance of each row of `traits`
run <- function(com, cell, traits, g, initial, steps, record, means = NULL) {
  sp <- rownames(traits)
  k <- length(sp)
  own <- outer(sub("_.*", "", sp), sub("_.*", "", sp), "==")  # copies of one species
  alpha <- ifelse(own, 1, cell$inter) * alpha_intra
  dimnames(alpha) <- list(sp, sp)
  colnames(initial) <- sp
  simulate_metacommunity(
    com$land, traits, alpha, dispersal = cell$dispersal, n_steps = length(steps),
    env_time = com$env_time[, steps], seed_steps = numeric(0), initial = initial,
    record_steps = record, immigration = "multinomial",
    evolution = evolution_control(stats::setNames(g, sp), ne_ratio = Inf, founder = FALSE,
                                  env_var = stats::setNames(var_p - g, sp),
                                  initial_mean = means),
    trophic = trophic_control(matrix(0, k, k, dimnames = list(sp, sp)),
                              deterministic = TRUE, threshold = 1e-300))
}

# Invasions ----
# species i enters the community of the others, which evolve with heritability h_res
invade <- function(com, cell, i, h_res) {
  residents <- com$traits[-i, ]
  g_res <- rep(h_res * var_p, n_sp - 1)
  base <- run(com, cell, residents, g_res, matrix(1, n_sites, n_sp - 1),
              seq_len(n_resident), n_resident)
  now <- base$history[, , 1]
  now[, colSums(now) < 1] <- 0  # species that the community of five lost
  # without evolution in the residents, invaders of every heritability; otherwise 0 and h_res
  h_inv <- if (h_res == 0) h2_levels else c(0, h_res)
  invaders <- com$traits[rep(i, length(h_inv)), ]
  rownames(invaders) <- paste0(rownames(com$traits)[i], "_", h_inv)
  traits <- rbind(residents, invaders)
  g <- c(g_res, h_inv * var_p)
  inv <- n_sp - 1 + seq_along(h_inv)
  now <- cbind(now, matrix(rare, n_sites, length(h_inv)))
  means <- cbind(base$evolution$genetic, matrix(NA_real_, n_sites, length(h_inv)))
  dimnames(means) <- list(NULL, rownames(traits))
  comp <- realised <- log_growth <- 0
  low <- Inf
  high <- error <- 0
  for (b in seq_len(blocks_settle + blocks_window)) {
    means[!is.finite(means) | now == 0] <- NA
    means[, g == 0] <- NA
    steps <- n_resident + (b - 1) * n_block + seq_len(n_block)
    sim <- run(com, cell, traits, g, now, steps, seq_len(n_block), means)
    total <- apply(sim$history, c(2, 3), sum)
    low <- pmin(low, apply(total[inv, ], 1, min))
    high <- pmax(high, apply(total[inv, ], 1, max))
    if (b == 1) naive <- log(total[inv, 6] / total[inv, 1]) / 5
    if (b > blocks_settle) {
      cm <- coexistence_mechanisms(sim, com$env_time[, steps], steps = 2:n_block,
                                   scale = "spatial")
      ratio <- total[, -1] / total[, -n_block]
      grown <- rowMeans(ratio) - 1
      comp <- comp + as.matrix(as.data.frame(unclass(cm))[, parts]) / blocks_window
      realised <- realised + grown / blocks_window
      log_growth <- log_growth + rowMeans(log(ratio)) / blocks_window
      error <- max(error, abs(cm$growth - grown), na.rm = TRUE)
    }
    now <- sim$history[, , n_block]
    now[, inv] <- sweep(now[, inv, drop = FALSE], 2, colSums(now[, inv, drop = FALSE]),
                        "/") * rare * n_sites
    means <- sim$evolution$genetic
  }
  # residents: the species that the community of five kept
  kept <- which(total[, n_block] > 1 & !seq_len(nrow(traits)) %in% inv)
  delta <- sweep(comp[inv, , drop = FALSE], 2, colMeans(comp[kept, , drop = FALSE]))
  temporal <- log_growth - realised
  data.frame(species = i, h_res = h_res, h_inv = h_inv, igr = log_growth[inv], naive = naive,
             delta, temporal = temporal[inv] - mean(temporal[kept]),
             resident_growth = mean(log_growth[kept]),
             resident_max = max(abs(log_growth[kept])), n_resident = length(kept),
             low = low, high = high, sum_error = error, row.names = NULL)
}

one_community <- function(id, cell_id, rep) {
  set.seed(seed0 + id)
  started <- proc.time()[["elapsed"]]
  cell <- cells[cell_id, ]
  com <- make_community(cell)
  grid <- expand.grid(i = seq_len(n_sp), h = h2_levels)
  invasions <- do.call(rbind, Map(function(i, h) invade(com, cell, i, h), grid$i, grid$h))
  # the community of six, to compare the sign of the IGR with persistence
  full <- do.call(rbind, lapply(h2_levels, function(h) {
    sim <- run(com, cell, com$traits, rep(h * var_p, n_sp), matrix(1, n_sites, n_sp),
               seq_len(n_full), c(n_full - 1000, n_full))
    total <- colSums(sim$history)
    data.frame(species = seq_len(n_sp), h = h, total = total[, 2],
               late_growth = log(total[, 2] / total[, 1]) / 1000)
  }))
  tag <- data.frame(cell = cell_id, rep = rep)
  list(invasions = cbind(tag, invasions), full = cbind(tag, full),
       seconds = proc.time()[["elapsed"]] - started)
}

# Run ----
dir.create(jobs_dir, showWarnings = FALSE, recursive = TRUE)
jobs <- expand.grid(cell_id = seq_len(nrow(cells)), rep = seq_len(reps))
jobs$id <- seq_len(nrow(jobs))
files <- file.path(jobs_dir, sprintf("job_%05d.rds", jobs$id))
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
todo <- which(!file.exists(files))
cat(stamp(), "communities to run:", length(todo), "of", nrow(jobs), "\n")
done <- parallel::mclapply(todo, function(j) {
  out <- tryCatch(one_community(jobs$id[j], jobs$cell_id[j], jobs$rep[j]),
                  error = function(e) list(error = conditionMessage(e)))
  if (is.null(out$error)) {
    tmp <- paste0(files[j], ".tmp")
    saveRDS(out, tmp)
    file.rename(tmp, files[j])
  }
  if (j %% 100 == 0) cat(stamp(), "job", j, "of", nrow(jobs), "\n")
  out$error
}, mc.cores = cores, mc.preschedule = FALSE)
errors <- unlist(done)
cat(stamp(), "finished; errors:", length(errors), "\n")
if (length(errors)) print(table(errors))
