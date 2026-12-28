# Validation of trophic_control(), item (i) of block I of dev/ROADMAP.md: the engine with
# consumers against the differential equations of Haegeman & Loreau (2014), solved in
# data-raw/replication_haegeman2014.R. The engine runs in its deterministic mode with steps of
# length dt = 0.05 over 2000 units of time, from the same start as the equations (resource at
# its carrying capacity, consumers at 0.1). The basal resource grows by Beverton-Holt with
# r = 1 + b B dt and alpha = b dt, logistic growth with rate b B and carrying capacity B; the
# consumers eat it at the rates c of each patch (an array of attack rates by site), with
# efficiency e = 1 and mortality m = 1. On two sites of an implicit landscape, emigration with
# probability p changes the difference between sites by a factor 1 - 2 p per step, so
# p = (1 - exp(-d dt)) / 2 gives the same mixing as dispersal at rate d in the equations.
# Criterion set before running: in each of the four panels of their Fig. 2, the set of
# consumers that persist (biomass summed over the two patches above 10^-4) is the same as in
# the equations in at least 95% of the cells of a grid of 31 x 26 values of consumer dispersal
# (10^-3 to 10^3) and resource dispersal (10^-2 to 10^3). The median relative difference in
# the biomass of persisting consumers is reported, not part of the criterion. That results are
# unchanged without consumers is checked in tests/testthat/test-trophic.R.
#
# Run again on 2026-12-27 with the code of 1.0.0 after the fix for a consumer without prey
# (PR #354): runs, agreement and criterion equal to the saved results (only date and time
# differ), so the .rds was not replaced.
#
# Run from the root of the package, after data-raw/replication_haegeman2014.R:
# Rscript data-raw/trophic_validation.R. DT, HORIZON, CORES and OUTPUT change the run.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
dt <- as.numeric(Sys.getenv("DT", "0.05"))
horizon <- as.numeric(Sys.getenv("HORIZON", "2000"))
cores <- as.integer(Sys.getenv("CORES", "8"))
output <- Sys.getenv("OUTPUT", "data-raw/trophic_validation.rds")
present <- 1e-4

engine_equilibrium <- function(panel, alpha, beta) {
  cc <- panel$c
  B <- panel$B
  sp <- c("R", rownames(cc))
  q <- length(sp)
  att <- array(0, c(q, q, 2), list(sp, sp, NULL))
  att[-1, 1, ] <- cc
  r <- cbind(1 + B * dt, matrix(1, 2, q - 1))
  start <- cbind(B, matrix(0.1, 2, q - 1))
  colnames(start) <- sp
  troph <- trophic_control(att, mortality = 1, step_length = dt, deterministic = TRUE)
  out <- mc_dynamics(r, diag(c(dt, rep(0, q - 1))),
                     dispersal = (1 - exp(-c(beta, rep(alpha, q - 1)) * dt)) / 2,
                     n_steps = round(horizon / dt), seed_steps = numeric(0), initial = start,
                     species = sp, trophic = troph)
  colSums(out$abundance)[-1]
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  ode <- readRDS("data-raw/replication_haegeman2014.rds")
  alpha <- sort(unique(ode$grid$alpha))[seq(1, 61, 2)]
  beta <- sort(unique(ode$grid$beta))[seq(1, 51, 2)]
  cells <- expand.grid(panel = names(ode$panels), alpha = alpha, beta = beta,
                       stringsAsFactors = FALSE)
  runs <- parallel::mclapply(seq_len(nrow(cells)), function(i) {
    g <- cells[i, ]
    eng <- engine_equilibrium(ode$panels[[g$panel]], g$alpha, g$beta)
    ref <- ode$grid[ode$grid$panel == g$panel & ode$grid$alpha == g$alpha &
                      ode$grid$beta == g$beta, ]
    ref <- stats::setNames(ref$biomass, ref$species)[names(eng)]
    data.frame(panel = g$panel, alpha = g$alpha, beta = g$beta, species = names(eng),
               engine = unname(eng), ode = unname(ref))
  }, mc.cores = cores)
  failed <- vapply(runs, inherits, logical(1), "try-error")
  if (any(failed)) stop(runs[[which(failed)[1]]])
  runs <- do.call(rbind, runs)
  runs$same <- (runs$engine > present) == (runs$ode > present)
  by_cell <- stats::aggregate(same ~ panel + alpha + beta, data = runs, FUN = all)
  agreement <- tapply(by_cell$same, by_cell$panel, mean)
  both <- runs$engine > present & runs$ode > present
  relative <- tapply(abs(runs$engine - runs$ode)[both] / runs$ode[both], runs$panel[both],
                     stats::median)
  criteria <- c(composition = all(agreement >= 0.95))
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  saveRDS(list(runs = runs, by_cell = by_cell, agreement = agreement, relative = relative,
               criteria = criteria, settings = list(dt = dt, horizon = horizon,
                                                    present = present),
               minutes = minutes, date = Sys.Date()), output, compress = "xz")
  print(rbind(agreement = agreement, median_relative_difference = relative), digits = 3)
  print(criteria)
  cat(round(minutes, 1), "min\n")
}
