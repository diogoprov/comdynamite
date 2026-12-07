# The cases of the regression test P0 of sample_individuals(source = "snapshot") (#232): calls
# with the sources "traits" and "evolution", which must give what they gave before the option.
# Each case is a function that sets its seed and returns the sample; the simulations are two
# of the cases of helper-individuals-natal.R (one and two traits). The outputs of the code
# before the option (commit 6b62360b) are in tests/testthat/fixtures/sample_pre_snapshot.rds,
# written by data-raw/sample_pre_snapshot_fixtures.R.
sample_pre_snapshot_cases <- function() {
  runs <- individuals_pre_natal_cases()
  one <- runs$lottery_developmental_one()
  two <- runs$survival_developmental_two()
  case <- function(seed, sim, ...) {
    function() {
      set.seed(seed)
      sample_individuals(sim, ...)
    }
  }
  list(
    traits_one_step = case(11001, one, n = 5, local_adaptation = 0.5, population_sd = 1),
    traits_steps = case(11002, one, fraction = 0.3, step = c(6, 12), population_sd = 1,
                        min_n = 2, cover = 0.8),
    traits_visits_session = case(11003, one, n = 4, step = c(6, 12), visits = 3,
                                 session_sd = 0.5, session = "visit", displacement = 0.5),
    evolution_one_step = case(11004, one, n = 6, source = "evolution"),
    evolution_visits_session = case(11005, one, n = 3, step = c(6, 12), visits = 2,
                                    session_sd = 1, intraspecific_sd = 0.5,
                                    source = "evolution"),
    evolution_two_traits = case(11006, two, n = 3, step = c(6, 12), visits = 2,
                                session_sd = 0.3, intraspecific_sd = c(0.1, 0.2),
                                source = "evolution"))
}
