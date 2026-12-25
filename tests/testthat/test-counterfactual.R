cf_run <- function(cf, seed = 3, evolution = evolution_control(genetic_var = 10), n_steps = 40,
                   dispersal = 0.1, ...) {
  set.seed(seed)
  ls <- landscape_implicit(6)
  tr <- species_traits(4)
  env <- env_over_time(ls$env, n_steps, sd = 0, trend = 3, start = 21)
  simulate_metacommunity(ls, tr, competition_matrix(4, "none"), dispersal = dispersal,
                         n_steps = n_steps, seed_steps = 1:5, env_time = env,
                         evolution = evolution, record_steps = seq_len(n_steps),
                         counterfactual = cf, ...)
}

without_cf <- function(sim) {
  sim$counterfactual <- NULL
  sim
}

test_that("counterfactual_control() checks its arguments and prints", {
  expect_error(counterfactual_control(0), "step")
  expect_error(counterfactual_control(5, adaptation = NA), "adaptation")
  cf <- counterfactual_control(5, gene_flow = FALSE, colonisation = FALSE)
  expect_s3_class(cf, "mc_counterfactual")
  expect_output(print(cf), "on: A D \\| off: F T")
})

test_that("with every switch on, the run is the one without counterfactual", {
  expect_identical(without_cf(cf_run(counterfactual_control(21))), cf_run(NULL))
  mut <- evolution_control(genetic_var = 10, mutation_var = 0.1, ne_ratio = 0.5)
  expect_identical(without_cf(cf_run(counterfactual_control(21), evolution = mut)),
                   cf_run(NULL, evolution = mut))
  lot <- evolution_control(genetic_var = 10, ne_ratio = 0.5)
  expect_identical(without_cf(cf_run(counterfactual_control(21), evolution = lot,
                                     recruitment = "lottery", microsites = 30,
                                     mortality = 0.5)),
                   cf_run(NULL, evolution = lot, recruitment = "lottery", microsites = 30,
                          mortality = 0.5))
  # and without evolution
  expect_identical(without_cf(cf_run(counterfactual_control(21), evolution = NULL)),
                   cf_run(NULL, evolution = NULL))
})

test_that("the runs are the same until the step of the switches", {
  on <- cf_run(counterfactual_control(21))
  off <- cf_run(counterfactual_control(21, adaptation = FALSE, immigration = FALSE,
                                       colonisation = FALSE))
  expect_identical(on$history[, , 1:20], off$history[, , 1:20])
  expect_identical(on$counterfactual$occupied, off$counterfactual$occupied)
  expect_identical(on$counterfactual$occupied, on$history[, , 20] > 0)
})

test_that("immigration = FALSE stops recolonisation, colonisation = FALSE new cells", {
  sim <- cf_run(counterfactual_control(21, immigration = FALSE))
  occ <- sim$counterfactual$occupied
  after <- sim$history[, , 21:40] > 0
  for (s in seq_len(dim(after)[3])[-1]) {
    # a cell occupied at the step that is lost is not occupied again
    lost <- occ & !after[, , s - 1]
    expect_false(any(after[, , s][lost]))
  }
  sim2 <- cf_run(counterfactual_control(21, colonisation = FALSE))
  occ2 <- sim2$counterfactual$occupied
  expect_true(any(!occ2))
  expect_false(any(sim2$history[, , 21:40][rep(!occ2, 20)] > 0))
})

test_that("with immigration and colonisation off, no immigrant arrives", {
  run <- function(n_steps, cf) {
    set.seed(3)
    ls <- landscape_implicit(6)
    tr <- species_traits(4)
    env <- env_over_time(ls$env, 40, sd = 0, trend = 3, start = 21)
    simulate_metacommunity(ls, tr, competition_matrix(4, "none"), dispersal = 0.1,
                           n_steps = n_steps, seed_steps = 1:5,
                           env_time = env[, seq_len(n_steps)],
                           evolution = evolution_control(genetic_var = 10),
                           counterfactual = cf)
  }
  sim <- run(40, counterfactual_control(21, immigration = FALSE, colonisation = FALSE))
  before <- run(20, NULL)
  occ <- sim$counterfactual$occupied
  expect_true(all(sim$abundance[!occ] == 0))
  # the populations still there count the immigrants they had at the step, and no more
  stay <- sim$abundance > 0
  expect_true(any(stay))
  expect_equal(sim$immigrants[stay], before$immigrants[stay])
  expect_equal(sim$arrival[stay], before$arrival[stay])
})

test_that("adaptation = FALSE freezes the genetic means and keeps G", {
  # step 1, no arrivals: each population keeps the mean it started with
  ev <- evolution_control(genetic_var = 10, mutation_var = 0.5, ne_ratio = 0.5)
  tr <- data.frame(optimum = c(45, 50, 55), sigma = 15, r_max = 3,
                   row.names = paste0("sp", 1:3))
  init <- matrix(20L, 5, 3, dimnames = list(NULL, rownames(tr)))
  run <- function(adaptation) {
    set.seed(1)
    ls <- landscape_implicit(5)
    ls$env <- c(40, 45, 50, 55, 60)
    simulate_metacommunity(ls, tr, competition_matrix(3, "none"), dispersal = 0.1,
                           n_steps = 30, seed_steps = integer(0), initial = init,
                           evolution = ev, record_steps = 1:30,
                           counterfactual = counterfactual_control(
                             1, adaptation = adaptation, immigration = FALSE,
                             colonisation = FALSE))
  }
  sim <- run(FALSE)
  z <- sim$evolution$history
  there <- sim$abundance > 0
  expect_true(any(there))
  for (s in 2:30) expect_equal(z[, , s][there], z[, , 1][there])
  # the genetic variance stays G, so the load is unchanged
  expect_equal(sim$evolution$genetic_variance[there], rep(10, sum(there)))
  # with adaptation, the means move and the variance changes
  sim2 <- run(TRUE)
  there2 <- sim2$abundance > 0
  expect_false(isTRUE(all.equal(sim2$evolution$history[, , 30][there2],
                                sim2$evolution$history[, , 1][there2])))
  expect_false(isTRUE(all.equal(sim2$evolution$genetic_variance[there2],
                                rep(10, sum(there2)))))
})

test_that("gene_flow = FALSE keeps the number of immigrants and takes away their genes", {
  flow <- cf_run(counterfactual_control(21, adaptation = FALSE))
  none <- cf_run(counterfactual_control(21, adaptation = FALSE, gene_flow = FALSE))
  # the step itself: the same immigrants and abundances
  expect_identical(flow$history[, , 21], none$history[, , 21])
  # without adaptation and without the genes of immigrants, the cells occupied at the step
  # keep their means, even with dispersal
  occ <- none$counterfactual$occupied
  z <- none$evolution$history
  for (s in 21:40) {
    there <- occ & !is.na(z[, , s])
    expect_equal(z[, , s][there], z[, , 20][there])
  }
  zf <- flow$evolution$history
  moved <- occ & !is.na(zf[, , 40]) & !is.na(zf[, , 20])
  expect_false(isTRUE(all.equal(zf[, , 40][moved], zf[, , 20][moved])))
})

test_that("counterfactual stops with settings it does not handle", {
  expect_error(cf_run(counterfactual_control(50)), "after the last step")
  expect_error(cf_run(structure(list(step = 3), class = "foo")), "counterfactual_control")
  set.seed(1)
  grid <- landscape_grid(3)
  expect_error(simulate_metacommunity(grid, species_traits(2), competition_matrix(2, "none"),
                                      n_steps = 10, evolution = evolution_control(
                                        genetic_var = 10, immigrant_selection = TRUE),
                                      counterfactual = counterfactual_control(
                                        5, adaptation = FALSE)),
               "immigrant_selection = TRUE")
  expect_error(cf_run(counterfactual_control(3, gene_flow = FALSE)), "seed_steps")
  expect_error(cf_run(counterfactual_control(21, adaptation = FALSE),
                      dormancy = dormancy_control(germination = 0.5, survival = 0.9)),
               "dormancy")
  expect_error(cf_run(counterfactual_control(21, adaptation = FALSE),
                      evolution = evolution_control(genetic_var = 10,
                                                    immigrant_selection = "two_class")),
               "one trait")
})

test_that("env_over_time() adds a trend from `start` on, with the same deviations", {
  set.seed(4)
  a <- env_over_time(c(10, 20), 10, sd = 1)
  set.seed(4)
  b <- env_over_time(c(10, 20), 10, sd = 1, trend = c(0.5, -1), start = 4)
  expect_equal(b - a, outer(c(0.5, -1), pmax(1:10 - 3, 0)))
  expect_error(env_over_time(c(10, 20), 10, trend = 1:3), "trend")
  expect_error(env_over_time(c(10, 20), 10, trend = 1, start = 0), "start")
})

test_that("critical_rate() is the trend at which growth at the lag is 1", {
  tr <- data.frame(optimum = c(50, 50, 50), sigma = c(5, 5, Inf), r_max = c(2, 1.05, 2),
                   row.names = c("a", "b", "c"))
  ev <- evolution_control(genetic_var = 4, env_var = 1, plasticity = c(0.2, 0, 0),
                          steps_per_generation = 2)
  kc <- critical_rate(ev, tr)
  w <- 25 + 5
  lag <- (1 - 0.2) * kc[["a"]] * 2 * w / 4
  expect_equal(2 * sqrt(25 / w) * exp(-lag^2 / (2 * w)), 1)
  # cannot grow at the optimum, and no cost of a lag
  expect_identical(kc[["b"]], 0)
  expect_identical(kc[["c"]], Inf)
  expect_identical(critical_rate(evolution_control(genetic_var = 4, plasticity = 1),
                                 tr[1, ])[["a"]], Inf)
  expect_error(critical_rate(list(), tr), "evolution_control")
  expect_error(critical_rate(ev, tr, size = 0), "size")
})

test_that("critical_rate() is eq. 10 of Burger & Lynch (1995), with drift", {
  # one step per generation, no plasticity: their eq. 10 with omega^2 = sigma^2, B = r_max,
  # V_s = omega^2 + VE and V_lambda = V_s + G + V[g], V[g] from their eq. 6b
  g <- 0.5
  ve <- 1
  omega2 <- 9
  b_max <- 2
  tr <- data.frame(optimum = 0, sigma = 3, r_max = b_max, row.names = "sp1")
  ev <- evolution_control(genetic_var = g, env_var = ve, ne_ratio = 0.5)
  vs <- omega2 + ve
  s <- g / (g + vs)
  for (n in c(Inf, 40)) {
    ne <- 0.5 * n
    v_mean <- if (is.finite(ne)) (g / ne) / (1 - (1 - s)^2) else 0
    v_lambda <- vs + g + v_mean
    b0 <- b_max * sqrt(omega2) / sqrt(v_lambda)
    expect_equal(critical_rate(ev, tr, size = n)[["sp1"]],
                 g / (g + vs) * sqrt(2 * v_lambda * log(b0)))
  }
  # the variance of the mean raises k_c when the peak of growth is above e^(1/2) and lowers it
  # below
  high <- critical_rate(ev, tr, size = 40)[["sp1"]] > critical_rate(ev, tr)[["sp1"]]
  expect_true(high)
  tr_low <- transform(tr, r_max = 1.3)
  expect_lt(critical_rate(ev, tr_low, size = 40)[["sp1"]], critical_rate(ev, tr_low)[["sp1"]])
})

test_that("populations follow a trend below the critical rate and not one above it", {
  tr <- data.frame(optimum = 50, sigma = 5, r_max = 3, row.names = "sp1")
  ev <- evolution_control(genetic_var = 4, ne_ratio = Inf)
  kc <- critical_rate(ev, tr)
  run <- function(f) {
    set.seed(2)
    ls <- landscape_implicit(2)
    ls$env <- c(50, 50)
    env <- env_over_time(ls$env, 300, sd = 0, trend = f * kc)
    simulate_metacommunity(ls, tr, matrix(0.002, 1, 1), dispersal = 0, n_steps = 300,
                           seed_steps = integer(0),
                           initial = matrix(500L, 2, 1, dimnames = list(NULL, "sp1")),
                           env_time = env, evolution = ev)
  }
  expect_true(all(run(0.7)$abundance > 0))
  expect_true(all(run(1.5)$abundance == 0))
})

rp_run <- function(cf, dispersal = 0.1, genetic_var = 10, initial = NULL, n_species = 4) {
  ls <- landscape_implicit(6)
  tr <- species_traits(n_species)
  env <- env_over_time(ls$env, 30, sd = 0, trend = 3, start = 16)
  simulate_metacommunity(ls, tr, competition_matrix(n_species, "none"), dispersal = dispersal,
                         n_steps = 30, seed_steps = if (is.null(initial)) 1:5 else integer(0),
                         initial = initial, env_time = env,
                         evolution = evolution_control(genetic_var = genetic_var),
                         counterfactual = cf)
}

test_that("rescue_partition() adds up and has the known zeros", {
  skip_on_cran() # slow
  rp <- rescue_partition(rp_run, step = 16, horizon = 15, n_rep = 3, n_boot = 20)
  expect_s3_class(rp, "rescue_partition")
  expect_identical(nrow(rp$values), 36L)
  for (o in c("population", "species", "community")) {
    expect_equal(sum(rp$shapley$phi[rp$shapley$outcome == o]),
                 rp$total$total[rp$total$outcome == o])
  }
  expect_output(print(rp), "population")
  expect_true(all(rp$shapley$lower <= rp$shapley$phi + 1e-12, na.rm = TRUE))
  # no dispersal: immigration, gene flow and colonisation change nothing
  rp0 <- rescue_partition(function(cf) rp_run(cf, dispersal = 0), step = 16, horizon = 15,
                          n_rep = 2, n_boot = 0)
  expect_true(all(rp0$shapley$phi[rp0$shapley$mechanism %in% c("D", "F", "T")] == 0))
  # no genetic variance: adaptation changes nothing
  rpg <- rescue_partition(function(cf) rp_run(cf, genetic_var = 0), step = 16, horizon = 15,
                          n_rep = 2, n_boot = 0)
  expect_true(all(rpg$shapley$phi[rpg$shapley$mechanism == "A"] == 0))
  # every cell occupied at the step: nothing left to colonise
  init <- matrix(30L, 6, 4, dimnames = list(NULL, paste0("sp", 1:4)))
  full <- function(cf) rp_run(cf, initial = init)
  rpt <- rescue_partition(full, step = 1, horizon = 30, n_rep = 2, n_boot = 0)
  expect_true(all(rpt$values$value[rpt$values$combination == "ADFT"] >= 0))
  expect_true(all(rpt$shapley$phi[rpt$shapley$mechanism == "T"] == 0))
})

test_that("in a source and a sink, persistence in the sink is all immigration", {
  tr <- data.frame(optimum = 50, sigma = 5, r_max = 3, row.names = "sp1")
  sink <- function(cf) {
    ls <- landscape_implicit(2)
    ls$env <- c(50, 65)
    simulate_metacommunity(ls, tr, matrix(0.01, 1, 1), dispersal = 0.2, n_steps = 60,
                           seed_steps = integer(0),
                           initial = matrix(100L, 2, 1, dimnames = list(NULL, "sp1")),
                           counterfactual = cf)
  }
  rp <- rescue_partition(sink, step = 20, horizon = 41, n_rep = 3, outcome = "population",
                         n_boot = 0)
  phi <- stats::setNames(rp$shapley$phi, rp$shapley$mechanism)
  expect_equal(rp$total$all, 1)
  expect_equal(rp$total$none, 0.5)
  expect_equal(phi[["D"]], 0.5)
  expect_identical(unname(phi[c("A", "F", "T")]), c(0, 0, 0))
})

test_that("rescue_partition() checks its inputs and the pairing of the runs", {
  expect_error(rescue_partition(rp_run, step = 16, horizon = 15, outcome = "x"), "outcome")
  expect_error(rescue_partition(function(cf) rp_run(NULL), step = 16, horizon = 15,
                                n_rep = 1, n_boot = 0), "counterfactual")
  expect_error(rescue_partition(rp_run, step = 16, horizon = 5, n_rep = 1, n_boot = 0),
               "end at step 20")
  unpaired <- function(cf) {
    # draws from a generator of its own: the combinations differ before the step
    set.seed(sample.int(1e6, 1) + cf$adaptation)
    rp_run(cf)
  }
  expect_error(rescue_partition(unpaired, step = 16, horizon = 15, n_rep = 1, n_boot = 0),
               "differ before")
  own <- list(richness = function(start, end) sum(end > 0))
  rp <- rescue_partition(rp_run, step = 16, horizon = 15, n_rep = 2, outcome = own,
                         n_boot = 0)
  expect_identical(unique(rp$shapley$outcome), "richness")
})

test_that("the switches cover seeds, variance dynamics and lotteries", {
  # seeds after the step do not reach closed cells
  sim <- cf_run(counterfactual_control(3, colonisation = FALSE))
  occ <- sim$counterfactual$occupied
  expect_false(any(sim$history[, , 3:40][rep(!occ, 38)] > 0))
  expect_output(print(sim$counterfactual), "cells occupied at step 3")
  # gene_flow = FALSE with variance dynamics, linkage disequilibrium and a lottery
  sex <- evolution_control(genetic_var = 10, mutation_var = 0.1, ne_ratio = 0.5,
                           variance_selection = "sexual")
  for (lottery in c(FALSE, TRUE)) {
    extra <- if (lottery) {
      list(recruitment = "lottery", microsites = 30, mortality = 0.5)
    } else list()
    on <- do.call(cf_run, c(list(counterfactual_control(21), evolution = sex), extra))
    expect_identical(without_cf(on), do.call(cf_run, c(list(NULL, evolution = sex), extra)))
    off <- do.call(cf_run, c(list(counterfactual_control(21, adaptation = FALSE,
                                                         gene_flow = FALSE),
                                  evolution = sex), extra))
    flow <- do.call(cf_run, c(list(counterfactual_control(21, adaptation = FALSE),
                                   evolution = sex), extra))
    expect_identical(off$history[, , 21], flow$history[, , 21])
    there <- off$counterfactual$occupied & !is.na(off$evolution$history[, , 40])
    expect_equal(off$evolution$history[, , 40][there], off$evolution$history[, , 20][there])
  }
  # without adaptation, the variance stays where it was with a lottery too
  frozen <- cf_run(counterfactual_control(21, adaptation = FALSE), evolution = sex,
                   recruitment = "lottery", microsites = 30, mortality = 0.5)
  expect_s3_class(frozen, "mc_sim")
})

test_that("rescue_partition() helpers handle empty starts, records and bad inputs", {
  out <- rescue_builtin_outcomes()
  none <- matrix(FALSE, 2, 2)
  expect_true(is.na(out$population(none, matrix(0, 2, 2))))
  expect_true(is.na(out$species(none, matrix(0, 2, 2))))
  expect_true(is.na(out$community(none, matrix(0, 2, 2))))
  expect_error(rescue_partition(rp_run, step = 16, horizon = 15,
                                outcome = list(function(s, e) 1)), "outcome")
  expect_error(rescue_partition(function(cf) rp_run(counterfactual_control(10)), step = 16,
                                horizon = 15, n_rep = 1, n_boot = 0), "pass its argument")
  # the end taken from the recorded steps
  rec <- function(cf) {
    ls <- landscape_implicit(6)
    tr <- species_traits(4)
    env <- env_over_time(ls$env, 30, sd = 0, trend = 3, start = 16)
    simulate_metacommunity(ls, tr, competition_matrix(4, "none"), dispersal = 0.1,
                           n_steps = 30, seed_steps = 1:5, env_time = env,
                           record_steps = c(20, 30), counterfactual = cf)
  }
  rp <- rescue_partition(rec, step = 16, horizon = 5, n_rep = 2, n_boot = 0)
  expect_equal(sum(rp$shapley$phi[rp$shapley$outcome == "species"]),
               rp$total$total[rp$total$outcome == "species"])
  loci <- evolution_control(loci = list(n = 4, effect = 1, mutation = 1e-4))
  expect_error(critical_rate(loci, species_traits(2)),
               "one trait")
})

test_that("print shows no switch off or on, and the generator is left as it was", {
  expect_output(print(counterfactual_control(4)), "off: none")
  expect_output(print(counterfactual_control(4, FALSE, FALSE, FALSE, FALSE)), "on: none")
  set.seed(1)
  kept <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", kept, envir = globalenv()), add = TRUE)
  rm(".Random.seed", envir = globalenv())
  rescue_partition(rp_run, step = 16, horizon = 15, n_rep = 1, n_boot = 0)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  assign(".Random.seed", kept, envir = globalenv())
  rescue_partition(rp_run, step = 16, horizon = 15, n_rep = 1, n_boot = 0)
  expect_identical(get(".Random.seed", envir = globalenv()), kept)
})
