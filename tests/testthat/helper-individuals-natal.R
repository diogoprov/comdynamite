# The cases of the regression test N0 of natal plasticity (#229): runs of
# simulate_individuals() with plasticity "developmental" and "labile" in an environment that
# changes in time, in both life cycles and both recruitment modes, with one and two traits.
# Each case is a function that sets its seed and returns the simulation; the outputs of the
# engine before `plasticity = "natal"` existed (commit 0bccb18f) are in
# tests/testthat/fixtures/individuals_pre_natal.rds, written by
# data-raw/individuals_pre_natal_fixtures.R.
individuals_pre_natal_cases <- function() {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 50), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  axis2 <- data.frame(optimum = c(0, 1), sigma = 3, r_max = 1, row.names = sp)
  initial <- cbind(sp1 = (ls$env != 60) * 20, sp2 = (ls$env != 40) * 10)
  steps <- 12
  drift <- outer(rep(1, 9), seq(0, 6, length.out = steps))
  modes <- list(
    survival = function(...) {
      individual_control(microsites = 40, capacity = 30, microsite_sd = 2, snapshots = TRUE,
                         ...)
    },
    lottery = function(...) {
      individual_control(selection = "fecundity", microsites = 30, snapshots = TRUE, ...)
    },
    viability = function(...) {
      individual_control(selection = "fecundity", microsites = 30, snapshots = TRUE,
                         recruitment = "viability", ...)
    })
  run <- function(seed, mode, plasticity, two = FALSE) {
    function() {
      set.seed(seed)
      if (!two) {
        return(simulate_individuals(
          ls, traits, initial, dispersal = 0.2, n_steps = steps, record_steps = c(6, 12),
          env_time = ls$env + drift,
          evolution = evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.4),
          control = modes[[mode]](plasticity = plasticity)))
      }
      simulate_individuals(
        ls, list(axis1 = traits, axis2 = axis2), initial, dispersal = 0.2, n_steps = steps,
        record_steps = c(6, 12), env = data.frame(axis1 = ls$env, axis2 = rep(0:2, 3)),
        env_time = list(axis1 = ls$env + drift, axis2 = rep(0:2, 3) + drift / 6),
        evolution = evolution_control(genetic_var = matrix(c(4, 0.5, 0.5, 1), 2),
                                      env_var = diag(c(2, 0.5)), plasticity = c(0.4, 0.2)),
        control = modes[[mode]](plasticity = plasticity))
    }
  }
  grid <- expand.grid(mode = names(modes), plasticity = c("developmental", "labile"),
                      two = c(FALSE, TRUE), stringsAsFactors = FALSE)
  cases <- lapply(seq_len(nrow(grid)), function(i) {
    run(9200 + i, grid$mode[i], grid$plasticity[i], grid$two[i])
  })
  stats::setNames(cases, paste(grid$mode, grid$plasticity, ifelse(grid$two, "two", "one"),
                               sep = "_"))
}
