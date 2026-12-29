# The scenario of the H4 block of question 27 (dev/plano-pergunta-27.md): the scenario of phase 2
# (data-raw/rescue_scenario.R) with a share of the sites lost for good at step T_LOSS, before the
# onset of the change at T0. Shared by data-raw/rescue_habitat.R and
# data-raw/rescue_habitat_analysis.R.
#
# Which sites are lost: a random order of the sites, drawn once per replicate, of which the first
# round(loss * N_SITES) go; so the sites lost at a lower share are among those lost at a higher
# one. The order is drawn from a generator seeded from the state of the session's generator, and
# that state is then put back, so the rest of the run draws the same numbers as without loss: a
# cell with loss 0 is the cell of phase 2 with the same factors.
#
# Lost sites are empty from T_LOSS on, and the emigrants that go there die on the way. At T0 they
# are thus already empty, and the outcomes of rescue_partition(), relative to the cells occupied
# at T0, are about the habitat that remains.
source("data-raw/rescue_scenario.R")
T_LOSS <- 61 # 40 steps before the onset of the change, after the assembly (steps 1 to 10)

# the order in which the sites are lost, without moving the session's generator
loss_order <- function() {
  state <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", state, envir = globalenv()))
  # a seed that depends on the state, so replicates differ, from a separate draw
  local_seed <- sum(as.numeric(state[3:12]) %% 1e5)
  set.seed(local_seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  sample.int(N_SITES)
}

# habitat through time: TRUE where a site is habitat; NULL without loss
habitat_matrix <- function(lost) {
  if (length(lost) == 0) return(NULL)
  h <- matrix(TRUE, N_SITES, N_STEPS)
  h[lost, T_LOSS:N_STEPS] <- FALSE
  h
}

# the landscape and the lost sites of one replicate, as the scenario makes them (to describe the
# connectivity that remains, from the seed of the replicate)
habitat_landscape <- function(topology, loss) {
  ls <- make_landscape(topology)
  lost <- loss_order()[seq_len(round(loss * N_SITES))]
  list(landscape = ls, lost = lost)
}

# one cell of the block as the function of a counterfactual that rescue_partition() runs
habitat_scenario <- function(topology, dispersal, genetic_var, loss, n_species = 15,
                             inter = 0.5, change = "gradual") {
  force(list(topology, dispersal, genetic_var, loss, n_species, inter, change))
  function(cf) {
    hl <- habitat_landscape(topology, loss)
    ls <- hl$landscape
    tr <- make_traits(n_species)
    simulate_metacommunity(ls, tr, competition_matrix(type = "trait", traits = tr,
                                                      inter_max = inter),
                           dispersal = dispersal, n_steps = N_STEPS, seed_steps = 1:10,
                           env_time = env_change(ls$env, RATE, change),
                           evolution = evolution_control(genetic_var), counterfactual = cf,
                           habitat_time = habitat_matrix(hl$lost))
  }
}

# connectivity of the habitat that remains: the mean share of the emigrants of a remaining site
# that land in remaining habitat
remaining_connectivity <- function(ls, lost) {
  keep <- setdiff(seq_len(N_SITES), lost)
  mean(rowSums(ls$dispersal[keep, keep, drop = FALSE]))
}
