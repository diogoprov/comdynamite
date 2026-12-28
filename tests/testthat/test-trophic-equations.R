# The equations of the help page of trophic_control(), written apart from the engine with
# loops over sites, consumers and prey, and compared with one step of mc_dynamics().

# a web with two basal species, two consumers and an omnivorous top predator; every matrix
# is full, so that the values that the help says are not used (growth rates, competition,
# mortality and interference of the wrong kind of species) would show if they were
tq_species <- c("B1", "B2", "C1", "C2", "P")

tq_web <- function() {
  sp <- tq_species
  k <- length(sp)
  a <- matrix(0, k, k, dimnames = list(sp, sp))
  a["C1", c("B1", "B2")] <- c(0.8, 0.3)
  a["C2", "B2"] <- 0.6
  a["P", c("C1", "C2", "B1")] <- c(0.5, 0.9, 0.1)
  grid <- function(from, to) {
    matrix(seq(from, to, length.out = k^2), k, k, dimnames = list(sp, sp))
  }
  list(attack = a, handling = grid(0.05, 0.6), efficiency = grid(0.9, 0.2),
       mortality = c(B1 = 9, B2 = 7, C1 = 0.3, C2 = 0.2, P = 0.4),
       interference = c(B1 = 3, B2 = 2, C1 = 0.5, C2 = 0, P = 1.5),
       r = matrix(c(2.5, 1.8, 3, 0.5, 4, 2.2, 2.9, 1.1, 0.7, 6), 2, k, byrow = TRUE),
       alpha = grid(0.01, 0.2),
       n = matrix(c(12, 7, 3, 2, 0.8, 5, 9, 1.5, 4, 0.3), 2, k, byrow = TRUE,
                  dimnames = list(NULL, sp)))
}

# one step by the equations of the help: `attack` is a matrix or an array by site,
# `mortality` a vector by species or a matrix of sites x species
tq_step <- function(n, w, attack = w$attack, handling = w$handling, efficiency = w$efficiency,
                    mortality = w$mortality, interference = w$interference, dt = 1,
                    basal = "beverton_holt") {
  k <- ncol(n)
  out <- n
  for (s in seq_len(nrow(n))) {
    a <- if (length(dim(attack)) == 3) attack[, , s] else attack
    m <- if (is.matrix(mortality)) mortality[s, ] else mortality
    consumer <- apply(attack > 0, 1, any)
    f <- matrix(0, k, k)
    for (i in seq_len(k)) {
      denom <- 1 + interference[i] * n[s, i]
      for (l in seq_len(k)) denom <- denom + a[i, l] * handling[i, l] * n[s, l]
      for (j in seq_len(k)) f[i, j] <- a[i, j] * n[s, j] / denom
    }
    for (j in seq_len(k)) {
      p <- 0
      for (i in seq_len(k)) p <- p + f[i, j] * n[s, i] / n[s, j]
      if (consumer[j]) {
        gain <- 0
        for (l in seq_len(k)) gain <- gain + efficiency[j, l] * f[j, l]
        out[s, j] <- n[s, j] * exp((gain - m[j] - p) * dt)
      } else {
        crowding <- 0
        for (l in which(!consumer)) crowding <- crowding + w$alpha[j, l] * n[s, l]
        grown <- if (basal == "ricker") w$r[s, j] * n[s, j] * exp(-crowding) else
          w$r[s, j] * n[s, j] / (1 + crowding)
        out[s, j] <- grown * exp(-p * dt)
      }
    }
  }
  out
}

tq_run <- function(w, ..., n = w$n, r = w$r, n_steps = 1, record_steps = NULL,
                   control = list()) {
  defaults <- list(attack = w$attack, handling = w$handling, efficiency = w$efficiency,
                   mortality = w$mortality, interference = w$interference,
                   deterministic = TRUE, threshold = 0)
  troph <- do.call(trophic_control, utils::modifyList(defaults, control))
  mc_dynamics(r, w$alpha, dispersal = 0, n_steps = n_steps, seed_steps = numeric(0),
              species = tq_species, trophic = troph, initial = n,
              record_steps = record_steps, ...)
}

test_that("one step is that of the equations of the help, with every term", {
  w <- tq_web()
  for (dt in c(1, 0.2)) {
    for (basal in c("beverton_holt", "ricker")) {
      out <- tq_run(w, control = list(step_length = dt, basal = basal))$abundance
      expect_equal(unname(out), unname(tq_step(w$n, w, dt = dt, basal = basal)),
                   tolerance = 1e-13)
    }
  }
  # the response is linear with handling 0 and without interference
  out <- tq_run(w, control = list(handling = 0, interference = 0))$abundance
  expect_equal(unname(out), unname(tq_step(w$n, w, handling = 0 * w$handling,
                                           interference = rep(0, 5))), tolerance = 1e-13)
  f <- 0.8 * 12
  expect_equal(unname(out[1, "C1"]),
               3 * exp(w$efficiency["C1", "B1"] * f + w$efficiency["C1", "B2"] * 0.3 * 7 -
                         0.3 - 0.5 * 0.8), tolerance = 1e-13)
  # what the help says is not used: growth and competition of consumers, and the mortality
  # and the interference of basal species
  other <- w
  consumers <- 3:5
  other$r[, consumers] <- 1
  other$alpha[consumers, ] <- 0
  other$alpha[, consumers] <- 0
  other$mortality[1:2] <- 0
  other$interference[1:2] <- 0
  expect_identical(tq_run(other)$abundance, tq_run(w)$abundance)
})

test_that("mortality by species, by site and in time enter the same equation", {
  w <- tq_web()
  by_site <- rbind(w$mortality, w$mortality * c(1, 1, 2, 0.5, 3))
  out <- tq_run(w, control = list(mortality = by_site, step_length = 0.5))$abundance
  expect_equal(unname(out), unname(tq_step(w$n, w, mortality = by_site, dt = 0.5)),
               tolerance = 1e-13)
  # one value for every consumer
  out <- tq_run(w, control = list(mortality = 0.25))$abundance
  expect_equal(unname(out), unname(tq_step(w$n, w, mortality = rep(0.25, 5))),
               tolerance = 1e-13)
  # a function of the step: the second step uses the matrix of step 2
  in_time <- function(step) by_site * step
  out <- tq_run(w, control = list(mortality = in_time), n_steps = 2, record_steps = 1:2)
  first <- tq_step(w$n, w, mortality = by_site)
  expect_equal(unname(out$history[, , 1]), unname(first), tolerance = 1e-13)
  expect_equal(unname(out$history[, , 2]), unname(tq_step(first, w, mortality = 2 * by_site)),
               tolerance = 1e-13)
})

test_that("attack rates by site enter the same equation", {
  w <- tq_web()
  by_site <- array(c(w$attack, 0.5 * w$attack), c(5, 5, 2),
                   list(tq_species, tq_species, NULL))
  by_site["C2", "B2", 2] <- 0
  out <- tq_run(w, control = list(attack = by_site, step_length = 0.5))$abundance
  expect_equal(unname(out), unname(tq_step(w$n, w, attack = by_site, dt = 0.5)),
               tolerance = 1e-13)
})

test_that("without `deterministic`, abundances are Poisson draws with the mean of the help", {
  w <- tq_web()
  w$n[] <- c(40, 25, 30, 35, 12, 6, 9, 14, 5, 3)
  set.seed(11)
  out <- tq_run(w, control = list(deterministic = FALSE, step_length = 0.1))$abundance
  set.seed(11)
  draws <- matrix(stats::rpois(10, tq_step(w$n, w, dt = 0.1)), 2, 5)
  expect_identical(unname(out), draws)
})

test_that("populations below `threshold` are lost at the end of the step", {
  w <- tq_web()
  after <- tq_step(w$n, w)
  cut <- mean(sort(after)[3:4])
  out <- tq_run(w, control = list(threshold = cut))$abundance
  expect_equal(unname(out), unname(ifelse(after < cut, 0, after)), tolerance = 1e-13)
  expect_identical(sum(out == 0), 3L)
})

test_that("the equilibrium of a consumer and its resource is the analytical one", {
  # the consumer neither grows nor declines when e f = m, whatever the length of the step:
  # R* = m / (a (e - m h)); the resource stays when its growth equals what is eaten:
  # N* = log(growth at R*) (1 + a h R*) / (a dt)
  sp <- c("R", "C")
  a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(sp, sp))
  r <- 3
  alpha <- 0.4
  for (basal in c("beverton_holt", "ricker")) {
    for (dt in c(1, 0.1)) {
      r_eq <- 0.3 / (2 * (0.5 - 0.3 * 0.25))
      grown <- if (basal == "ricker") r * exp(-alpha * r_eq) else r / (1 + alpha * r_eq)
      c_eq <- log(grown) * (1 + 2 * 0.25 * r_eq) / (2 * dt)
      troph <- trophic_control(a, handling = 0.25, efficiency = 0.5, mortality = 0.3,
                               step_length = dt, deterministic = TRUE, basal = basal)
      out <- mc_dynamics(matrix(c(r, 1), 1), diag(c(alpha, 0)), dispersal = 0, n_steps = 1,
                         seed_steps = numeric(0), species = sp, trophic = troph,
                         initial = matrix(c(r_eq, c_eq), 1, dimnames = list(NULL, sp)))
      expect_equal(unname(out$abundance[1, ]), c(r_eq, c_eq), tolerance = 1e-14)
    }
  }
  # the linear response with Ricker growth and steps of 1 of McPeek et al. (2024):
  # R* = m / (e a) and N* = (log(r) - alpha R*) / a
  troph <- trophic_control(0.05 * a, efficiency = 0.5, mortality = 0.3, deterministic = TRUE,
                           basal = "ricker")
  eq <- c(0.3 / (0.5 * 0.1), (0.8 - 0.03 * 6) / 0.1)
  out <- mc_dynamics(matrix(c(exp(0.8), 1), 1), diag(c(0.03, 0)), dispersal = 0, n_steps = 1,
                     seed_steps = numeric(0), species = sp, trophic = troph,
                     initial = matrix(eq, 1, dimnames = list(NULL, sp)))
  expect_equal(unname(out$abundance[1, ]), eq, tolerance = 1e-14)
  # a stable equilibrium is approached from elsewhere (Beverton-Holt growth, short steps)
  troph <- trophic_control(0.25 * a, efficiency = 0.5, mortality = 0.3, step_length = 0.1,
                           deterministic = TRUE)
  out <- mc_dynamics(matrix(c(1.2, 1), 1), diag(c(0.05, 0)), dispersal = 0, n_steps = 20000,
                     seed_steps = numeric(0), species = sp, trophic = troph,
                     initial = matrix(c(3, 1), 1, dimnames = list(NULL, sp)))
  expect_equal(unname(out$abundance[1, ]),
               c(0.3 / (0.5 * 0.5), log(1.2 / (1 + 0.05 * 1.2)) / (0.5 * 0.1)), tolerance = 1e-8)
})

test_that("a consumer without prey left pays its mortality", {
  # once every prey is extinct no link is left among the species alive; the consumer then
  # declines by exp(-m dt) and does not grow by the growth rate of a basal species
  sp <- c("R", "C")
  a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(sp, sp))
  start <- matrix(c(0, 0, 10, 10), 2, dimnames = list(NULL, sp))
  run <- function(..., control = list(), n_steps = 3, dispersal = 0) {
    base <- list(attack = a, mortality = 0.5, step_length = 0.4, deterministic = TRUE)
    troph <- do.call(trophic_control, utils::modifyList(base, control))
    mc_dynamics(matrix(c(1, 2), 2, 2, byrow = TRUE), diag(c(0.1, 0.1)),
                dispersal = dispersal, n_steps = n_steps, seed_steps = numeric(0),
                species = sp, trophic = troph, initial = start,
                record_steps = seq_len(n_steps), ...)
  }
  left <- 10 * exp(-0.5 * 0.4 * 1:3)
  expect_equal(unname(run()$history[1, "C", ]), left, tolerance = 1e-14)
  # attack rates by site, mortality by site and in time
  by_site <- array(a, c(2, 2, 2), list(sp, sp, NULL))
  expect_equal(unname(run(control = list(attack = by_site))$history[1, "C", ]), left,
               tolerance = 1e-14)
  mort <- matrix(c(0, 0, 0.5, 1), 2, dimnames = list(NULL, sp))
  out <- run(control = list(mortality = mort))$history[, "C", 3]
  expect_equal(unname(out), 10 * exp(-c(0.5, 1) * 0.4 * 3), tolerance = 1e-14)
  out <- run(control = list(mortality = function(step) mort * step))$history[2, "C", ]
  expect_equal(unname(out), 10 * exp(-0.4 * cumsum(1:3)), tolerance = 1e-14)
  # with a lottery, and with `evolution` and rates that depend on a trait
  out <- run(recruitment = "lottery", microsites = 100, mortality = 0.3)
  expect_equal(unname(out$history[1, "C", ]), left, tolerance = 1e-14)
  evo <- evolution_control(genetic_var = 0.01, ne_ratio = Inf, founder = FALSE, env = c(0, 0),
                           traits = data.frame(optimum = c(0, 0.5), sigma = Inf,
                                               r_max = c(1, 2), row.names = sp))
  out <- run(evolution = evo,
             control = list(trait_attack = list(C = list(consumption = function(x) x))))
  expect_equal(unname(out$history[1, "C", ]), left, tolerance = 1e-14)
  expect_equal(unname(out$evolution$genetic[, "C"]), c(0.5, 0.5))
  # the mean of the draws without `deterministic`
  set.seed(5)
  start[, "C"] <- 2000
  out <- run(control = list(deterministic = FALSE), n_steps = 1)$abundance[, "C"]
  expect_lt(max(abs(out - 2000 * exp(-0.2))), 4 * sqrt(2000 * exp(-0.2)))
  # habitat selection: among sites without food, the one with the lower mortality is better
  start[, "C"] <- 10
  out <- run(control = list(mortality = mort), dispersal = c(0, 0.2), n_steps = 1,
             dispersal_rule = "habitat_selection")$abundance[, "C"]
  expect_equal(unname(out), c(10 * exp(-0.2) + 0.2 * 10 * exp(-0.4), 0.8 * 10 * exp(-0.4)),
               tolerance = 1e-14)
})
