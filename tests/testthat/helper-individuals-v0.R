# The cases of the regression test of simulate_individuals() against the commit afd362c9 (the
# engine before plasticity, an environment that varies in time and several traits). Each case
# is a function that sets its seed and returns the simulation; the outputs of afd362c9 are in
# tests/testthat/fixtures/individuals_v0.rds, written by data-raw/individuals_v0_fixtures.R.
individuals_v0_cases <- function() {
  ls <- landscape_grid(side = 4, disp_scale = 0.5)
  ls$env <- rep(c(40, 60), length.out = 16)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  initial <- cbind(sp1 = (ls$env == 40) * 30, sp2 = (ls$env == 60) * 30)
  loci <- list(n = 10, effect = 5, mutation = 1e-3)
  steps <- c(5, 15, 30)
  surv <- function(...) individual_control(microsites = 50, capacity = 35, ...)
  fec <- function(...) individual_control(selection = "fecundity", microsites = 35, ...)
  run <- function(seed, ...) {
    function() {
      set.seed(seed)
      simulate_individuals(ls, traits, initial, n_steps = 30, record_steps = steps, ...)
    }
  }
  pool_from <- matrix(1, 16, 2, dimnames = list(NULL, sp))
  pool_from[ls$env == 60, "sp1"] <- 10
  list(
    survival_infinitesimal = run(
      101, dispersal = 0.05,
      evolution = evolution_control(genetic_var = 4, env_var = 4),
      control = surv(microsite_sd = 2, snapshots = TRUE)),
    survival_loci = run(
      102, dispersal = 0.05,
      evolution = evolution_control(env_var = 4, loci = loci),
      control = surv(microsite_sd = 2)),
    survival_by_species = run(
      103, dispersal = c(0.02, 0.1), disturbance = 0.02, pool_from = pool_from,
      evolution = evolution_control(genetic_var = c(2, 6), env_var = 1),
      control = surv(inheritance = "clonal", omega = 15)),
    survival_none = run(104, dispersal = 0.05, control = surv()),
    fecundity_infinitesimal = run(
      105, dispersal = 0.05,
      evolution = evolution_control(genetic_var = 4, env_var = 4, mutation_var = 0.1),
      control = fec(snapshots = TRUE)),
    fecundity_loci = run(
      106, dispersal = c(0.02, 0.1), disturbance = 0.02,
      evolution = evolution_control(
        env_var = 4, loci = c(loci, list(frequency = 0.5))),
      control = fec(inheritance = "clonal")),
    fecundity_loci_sexual = run(
      107, dispersal = 0.05, pool_from = pool_from,
      evolution = evolution_control(env_var = 4, loci = loci), control = fec()),
    fecundity_none = run(108, dispersal = 0.05, control = fec())
  )
}

# the output of a case without `control`, which gained settings after afd362c9, and without
# the column `natal_site` of the snapshots, which came after the fixtures (#230)
individuals_v0_strip <- function(sim) {
  sim <- unclass(sim)
  if (!is.null(sim$individuals)) {
    sim$individuals <- lapply(sim$individuals, function(ind) {
      ind[setdiff(names(ind), "natal_site")]
    })
  }
  sim[setdiff(names(sim), "control")]
}
