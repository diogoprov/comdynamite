# dispersal_rule = "habitat_selection" with `evolution`, `pool_from` and a lottery (criteria
# T8, T9 and T10 of data-raw/validation_trophic_e3.R, in short runs). One basal species `a`
# with Ricker growth, n' = r n exp(-alpha n), unless stated.
th_alpha <- 0.01
th_sigma <- 10
th_rmax <- 3
th_traits <- data.frame(optimum = 50, sigma = th_sigma, r_max = th_rmax, row.names = "a")
th_ricker <- trophic_control(matrix(0, 1, 1, dimnames = list("a", "a")), basal = "ricker",
                             deterministic = TRUE, threshold = 0)

th_evo <- function(genetic_var, env, ...) {
  evolution_control(genetic_var = genetic_var, ne_ratio = Inf, founder = FALSE, env = env,
                    traits = th_traits, ...)
}

th_args <- function(env, evolution, initial, dispersal, n_steps, rule = "habitat_selection",
                    survival = 0.9, r = matrix(1, length(env), 1), ...) {
  list(r, matrix(th_alpha), dispersal, n_steps = n_steps, seed_steps = numeric(0),
       species = "a", evolution = evolution, trophic = th_ricker,
       initial = matrix(initial, length(env), 1, dimnames = list(NULL, "a")),
       dispersal_rule = rule, disperser_survival = survival, ...)
}

th_run <- function(..., n_steps) {
  do.call(mc_dynamics, c(th_args(..., n_steps = n_steps), list(record_steps = seq_len(n_steps))))
}

# the phases of mc_step(), one step of the state `st`: the rates compared, the abundances
# before dispersal, the losses and the immigrants
th_phases <- function(st, t) {
  assign("step", t, envir = st)
  mc_step_seeds(st)
  mc_step_prune(st)
  mc_step_dormancy(st)
  mc_step_growth(st)
  mc_step_reproduce(st)
  mc_step_select(st)
  mc_step_emigrate(st)
  out <- list(fit = st$fit, before = st$n, imm = 0 * st$n, lost = 0 * st$n)
  if (any(st$tot > 0)) {
    mc_step_immigrate(st)
    mc_step_gene_flow(st)
    st$n <- st$n - st$em + st$imm
    out$imm <- st$imm + 0 * st$n
    out$lost <- st$em
  }
  if (st$lottery) mc_step_recruit(st)
  mc_step_losses(st)
  mc_step_store(st)
  mc_step_colonisation(st)
  mc_step_record(st)
  out$recruited <- st$imm + 0 * st$n
  out$n <- st$n
  out$z <- st$z
  out
}

# one step by hand: abundances `n`, genetic means `z`, genetic variance `g`
# (V = g + sigma^2), the rate of an individual of i in j and the two formulas of the model
th_step <- function(n, z, env, g, dispersal, survival = 0.9, open = rep(TRUE, length(n))) {
  m <- length(n)
  v <- g + th_sigma^2
  grow <- function(z, e) th_rmax * sqrt(th_sigma^2 / v) * exp(-(e - z)^2 / (2 * v))
  z <- ifelse(n > 0, z, 0)
  born <- grow(z, env) * n * exp(-th_alpha * n)
  z1 <- z + g / v * (env - z)
  rate <- outer(z1, env, grow) * rep(exp(-th_alpha * born), each = m)
  better <- rate > diag(rate)
  d <- (1 - diag(m)) / (m - 1) * rep(open, each = m)
  heading <- dispersal * born
  settled <- survival * d * better * heading
  lost <- heading * rowSums(d * (1 - survival * !better))
  imm <- colSums(settled)
  res <- born - lost
  list(n = res + imm, z = (res * z1 + colSums(settled * z1)) / (res + imm), imm = imm,
       lost = lost, rate = rate, born = born, z1 = z1, settled = settled)
}

th_state <- function(env, means, initial, dispersal, ...) {
  st <- do.call(mc_state, th_args(env, th_evo(4, env), initial, dispersal, 2, ...))
  st$z[, 1] <- means
  st
}

test_that("with evolution an emigrant compares its own prospects (T8 b, c)", {
  env <- c(60, 42)
  # (b) one step by hand: immigrants, abundances and the means after gene flow
  eng <- th_phases(th_state(env, c(55, 45), c(80, 5), 0.5), 1)
  hand <- th_step(c(80, 5), c(55, 45), env, 4, 0.5)
  expect_gt(hand$imm[2], 0)
  expect_equal(eng$fit[, , 1], hand$rate, tolerance = 1e-12)
  expect_equal(eng$imm[, 1], hand$imm, tolerance = 1e-12)
  expect_equal(eng$lost[, 1], hand$lost, tolerance = 1e-12)
  expect_equal(eng$n[, 1], hand$n, tolerance = 1e-12)
  expect_equal(eng$z[, 1], hand$z, tolerance = 1e-12)
  # gene flow changed the mean of the site that received the immigrants
  expect_gt(abs(hand$z[2] - hand$z1[2]), 1)
  # the same step through mc_dynamics()
  whole <- do.call(mc_dynamics, th_args(env, th_evo(4, env), c(80, 5), 0.5, 2))
  expect_true(all(is.finite(whole$abundance)))
  # (c) the residents of site 2 do better than those of site 1, but an individual of site 1
  # would do worse there than at home: nobody settles in site 2
  eng <- th_phases(th_state(env, c(60, 42), c(60, 20), 0.5), 1)
  hand <- th_step(c(60, 20), c(60, 42), env, 4, 0.5)
  expect_gt(hand$rate[2, 2], hand$rate[1, 1])
  expect_lt(hand$rate[1, 2], hand$rate[1, 1])
  expect_identical(eng$imm[2, 1], 0)
})

test_that("genetic_var = 0 at the optimum reduces to the rule without evolution (T8 a)", {
  env <- c(38, 46, 55, 63)
  with <- th_run(env, th_evo(0, env), 10, 0.2, n_steps = 30)
  none <- th_run(env, NULL, 10, 0.2, n_steps = 30, r = unname(growth_rates(env, th_traits)))
  expect_equal(with$history, none$history, tolerance = 1e-10)
  still <- th_run(env, th_evo(0, env), 10, 0, n_steps = 30)
  expect_false(isTRUE(all.equal(with$history, still$history)))
})

# the options of evolution_control() of T8 (e), and two traits with filtered immigrants, in
# three sites in a ring of equal flows
th_ring <- (1 - diag(3)) / 2
th_options <- list(
  one_trait = function(env) th_evo(4, env),
  two_traits = function(env) {
    evolution_control(genetic_var = matrix(c(4, 1.5, 1.5, 3), 2), ne_ratio = Inf,
                      founder = FALSE, env = cbind(t1 = env, t2 = env),
                      traits = list(t1 = th_traits, t2 = transform(th_traits, r_max = 1)))
  },
  loci = function(env) {
    evolution_control(loci = list(n = 20, effect = 2.5, mutation = 1e-3), ne_ratio = Inf,
                      founder = FALSE, env = env, traits = th_traits)
  },
  variance_selection = function(env) {
    evolution_control(genetic_var = 4, mutation_var = 0.01, variance_selection = TRUE,
                      ne_ratio = 1e30, founder = FALSE, env = env, traits = th_traits)
  },
  immigrant_selection = function(env) th_evo(4, env, immigrant_selection = TRUE),
  immigrant_selection_variance = function(env) {
    evolution_control(genetic_var = 4, mutation_var = 0.01, immigrant_selection = TRUE,
                      ne_ratio = 1e30, founder = FALSE, env = env, traits = th_traits)
  },
  two_traits_selected = function(env) {
    evolution_control(genetic_var = matrix(c(4, 1.5, 1.5, 3), 2), ne_ratio = Inf,
                      founder = FALSE, env = cbind(t1 = env, t2 = env),
                      immigrant_selection = TRUE,
                      traits = list(t1 = th_traits, t2 = transform(th_traits, r_max = 1)))
  },
  two_class = function(env) th_evo(4, env, immigrant_selection = "two_class"))

test_that("habitat selection is off without dispersal and among equal sites (T8 e)", {
  same <- function(a, b) {
    identical(a[c("abundance", "history")], b[c("abundance", "history")]) &&
      identical(a$evolution, b$evolution)
  }
  for (name in names(th_options)) {
    control <- th_options[[name]]
    go <- function(env, dispersal, rule, survival = 1) {
      set.seed(1)
      th_run(env, control(env), 20, dispersal, n_steps = 10, rule = rule,
             survival = survival, disp_matrix = th_ring)
    }
    apart <- c(42, 50, 58)
    alike <- rep(45, 3)
    expect_true(same(go(apart, 0, "habitat_selection"), go(apart, 0, "passive")), label = name)
    set.seed(1)
    st <- do.call(mc_state, th_args(alike, control(alike), 20, 0.3, 10, survival = 1,
                                    disp_matrix = th_ring, record_steps = 1:10))
    for (t in 1:10) expect_identical(max(th_phases(st, t)$imm), 0, label = name)
    expect_true(same(mc_finish(st), go(alike, 0, "habitat_selection")), label = name)
    # with different sites the emigrants settle, and the run is not that of passive dispersal
    moved <- go(apart, 0.3, "habitat_selection", 0.9)
    expect_true(all(is.finite(moved$abundance)), label = name)
    expect_true(all(is.finite(moved$evolution$genetic)), label = name)
    expect_false(isTRUE(all.equal(moved$abundance, go(apart, 0.3, "passive", 0.9)$abundance)),
                 label = name)
    expect_false(isTRUE(all.equal(moved$abundance, go(apart, 0, "passive")$abundance)),
                 label = name)
  }
})

test_that("immigrant_selection = TRUE filters the emigrants that settle", {
  env <- c(42, 50, 58)
  state <- function(selection) {
    st <- do.call(mc_state, th_args(env, th_evo(4, env, immigrant_selection = selection),
                                    c(80, 5, 20), 0.5, 2, disp_matrix = th_ring))
    st$z[, 1] <- c(45, 50, 55)
    th_phases(st, 1)
  }
  plain <- state(FALSE)
  filtered <- state(TRUE)
  hand <- th_step(c(80, 5, 20), c(45, 50, 55), env, 4, 0.5)
  expect_equal(plain$imm[, 1], hand$imm, tolerance = 1e-12)
  # the settlers of j from i survive with the Gaussian fitness of their phenotype in j
  w <- exp(-outer(hand$z1, env, "-")^2 / (2 * (4 + th_sigma^2)))
  expect_gt(sum(hand$settled), 0)
  expect_equal(filtered$imm[, 1], colSums(hand$settled * w), tolerance = 1e-12)
  expect_equal(filtered$lost, plain$lost)
  expect_true(all(filtered$imm <= plain$imm))
})

test_that("a consumer compares sites with its own consumption (T8 d)", {
  sp <- c("R", "N")
  attack <- matrix(c(0, 5, 0, 0), 2, dimnames = list(sp, sp))
  start <- cbind(R = c(5, 2), N = c(0.5, 0.5))
  means <- c(0.3, 0.7)
  r_res <- exp(0.05)
  alpha_res <- (exp(0.05) - 1) / 5
  st <- mc_state(matrix(1, 2, 2), diag(c(alpha_res, 0)), c(0, 0.5), n_steps = 2,
                 seed_steps = numeric(0), species = sp,
                 evolution = evolution_control(
                   genetic_var = c(0, 0.05), ne_ratio = Inf, founder = FALSE, env = c(0, 0),
                   traits = data.frame(optimum = c(0, 0.5), sigma = 1, r_max = c(r_res, 1),
                                       row.names = sp)),
                 trophic = trophic_control(
                   attack, efficiency = 0.1, mortality = c(R = 0, N = 0.3), step_length = 0.01,
                   basal = "ricker", deterministic = TRUE, threshold = 0,
                   trait_attack = list(N = list(consumption = function(x) x))),
                 initial = start, dispersal_rule = "habitat_selection",
                 disperser_survival = 0.9)
  st$z[, 2] <- means
  eng <- th_phases(st, 1)
  res1 <- r_res * start[, "R"] * exp(-alpha_res * start[, "R"]) *
    exp(-5 * means * start[, "N"] * 0.01)
  con1 <- start[, "N"] * exp((0.1 * 5 * means * start[, "R"] - 0.3) * 0.01)
  x1 <- means + 0.05 * 0.1 * 5 * start[, "R"] * 0.01
  rate <- exp((0.1 * 5 * outer(x1, unname(res1)) - 0.3) * 0.01)
  expect_equal(eng$fit[, , 2], rate, tolerance = 1e-12)
  # the consumers of the site with less resource settle in the other
  expect_equal(eng$imm[, 2], c(0.9 * 0.5 * con1[[2]], 0), tolerance = 1e-12)
  # the rate of an individual of site 2 in site 1 is not that of the residents of site 1
  expect_gt(rate[2, 1], rate[1, 1])
})

test_that("`pool_from` of 1 everywhere changes nothing (T9 a)", {
  sp <- c("R", "N", "P")
  attack <- matrix(0, 3, 3, dimnames = list(sp, sp))
  attack["N", "R"] <- 5
  attack["P", "N"] <- 4
  web <- trophic_control(attack, efficiency = 0.1, mortality = c(R = 0, N = 0.3, P = 0.2),
                         step_length = 0.01, deterministic = TRUE, threshold = 0)
  start <- rbind(c(5, 0.5, 0.2), c(2.5, 0.5, 0.4), c(10, 0.1, 0.1))
  run <- function(dispersal = 0.2, ...) {
    mc_dynamics(cbind(exp(0.05) * c(1, 0.9, 1.1), 1, 1), diag(c(0.01, 0, 0)), dispersal,
                n_steps = 20, seed_steps = numeric(0), species = sp, trophic = web,
                initial = matrix(start, 3, 3, dimnames = list(NULL, sp)),
                dispersal_rule = "habitat_selection", disperser_survival = 0.9, ...)
  }
  none <- run()
  expect_identical(run(pool_from = matrix(1, 3, 3, dimnames = list(NULL, sp))), none)
  expect_false(isTRUE(all.equal(none$abundance, run(dispersal = 0)$abundance)))
})

test_that("a closed site is not a destination and its emigrants stay home (T9 b to e)", {
  r <- c(3, 2, 2.5)
  from <- matrix(c(1, 1, 5), 3, 1, dimnames = list(NULL, "a"))
  walk <- function(survival) {
    st <- do.call(mc_state, th_args(r, NULL, c(40, 10, 0), 0.4, 6, survival = survival,
                                    r = matrix(r, 3, 1), pool_from = from))
    for (t in 1:6) {
      n <- st$n[, 1]
      open <- c(TRUE, TRUE, t >= 5)
      born <- r * n * exp(-th_alpha * n)
      rate <- r * exp(-th_alpha * born)
      better <- outer(rate, rate, "<")
      d <- (1 - diag(3)) / 2
      imm <- survival * open * colSums(d * better * 0.4 * born)
      lost <- 0.4 * born * rowSums(d * rep(open, each = 3) * (1 - survival * !better))
      one <- th_phases(st, t)
      expect_equal(one$imm[, 1], imm, tolerance = 1e-12)
      expect_equal(one$lost[, 1], lost, tolerance = 1e-12)
      expect_equal(one$n[, 1], born - lost + imm, tolerance = 1e-12)
      if (t < 5) {
        expect_identical(one$n[3, 1], 0)
        expect_identical(one$imm[3, 1], 0)
        # the emigrants that would head to site 3 were held back
        expect_lt(sum(one$lost), 0.4 * sum(born))
      }
      # an empty site that opens has the highest rate
      if (t == 5) expect_gt(one$imm[3, 1], 0)
      # no one is lost when dispersers all survive
      if (survival == 1) expect_equal(sum(one$n), sum(one$before), tolerance = 1e-12)
    }
  }
  walk(0.9)
  walk(1)
  # with evolution, the founders of site 3 take the mean of their sources, weighted by the
  # flows that settled
  env <- c(42, 60, 50)
  st <- do.call(mc_state, th_args(env, th_evo(4, env), c(40, 10, 0), 0.4, 6,
                                  pool_from = from))
  for (t in 1:6) {
    hand <- th_step(st$n[, 1], st$z[, 1], env, 4, 0.4, 0.9, c(TRUE, TRUE, t >= 5))
    one <- th_phases(st, t)
    here <- one$n[, 1] > 0
    expect_equal(one$imm[, 1], hand$imm, tolerance = 1e-12)
    expect_equal(one$n[here, 1], hand$n[here], tolerance = 1e-12)
    expect_equal(one$z[here, 1], hand$z[here], tolerance = 1e-12)
    if (t < 5) expect_identical(one$n[3, 1], 0)
    if (t == 5) {
      expect_gt(min(hand$settled[1:2, 3]), 0)
      expect_equal(one$z[3, 1], sum(hand$settled[, 3] * hand$z1) / sum(hand$settled[, 3]),
                   tolerance = 1e-12)
    }
  }
})

# the web of T6 and T10: two basal prey and one predator, with a lottery, in two sites
th_species <- c("B1", "B2", "C")
th_attack <- c(0.002, 0.001)
th_web <- function(...) {
  a <- matrix(0, 3, 3, dimnames = list(th_species, th_species))
  a["C", c("B1", "B2")] <- th_attack
  trophic_control(a, efficiency = 0.5, mortality = 0.1, deterministic = TRUE, threshold = 0,
                  ...)
}
th_lottery <- function(start, n_steps, r = rbind(c(2, 1.5, 1), c(2, 1.5, 1)), dispersal = 0.2,
                       survival = 0.9, microsites = 100, trophic = th_web(), ...) {
  list(r, matrix(0, 3, 3), dispersal, n_steps = n_steps, seed_steps = numeric(0),
       species = th_species, trophic = trophic,
       initial = matrix(start, 2, 3, byrow = is.null(dim(start)),
                        dimnames = list(NULL, th_species)),
       recruitment = "lottery", microsites = microsites, mortality = 0.5,
       dispersal_rule = "habitat_selection", disperser_survival = survival, ...)
}

test_that("habitat selection with a lottery matches a hand calculation (T10 a)", {
  st <- mc_state(matrix(c(3, 1.5), 2, 1), matrix(0), 0.5, n_steps = 2,
                 seed_steps = numeric(0), species = "a",
                 trophic = trophic_control(matrix(0, 1, 1, dimnames = list("a", "a")),
                                           deterministic = TRUE, threshold = 0),
                 initial = matrix(100, 2, 1, dimnames = list(NULL, "a")),
                 recruitment = "lottery", microsites = 100, mortality = 1,
                 dispersal_rule = "habitat_selection", disperser_survival = 0.9)
  one <- th_phases(st, 1)
  # 300 and 150 offspring for 100 microsites, and r' q' = 1 in both sites at N* = 100
  expect_equal(one$fit[, 1], c(1 / 3, 2 / 3), tolerance = 1e-12)
  # the 150 emigrants of site 1 settle in site 2 and the 75 of site 2 return
  expect_equal(one$imm[, 1], c(0, 135), tolerance = 1e-12)
  expect_equal(one$n[, 1], c(100, 100), tolerance = 1e-12)
  expect_equal(one$recruited[, 1], c(0, 135 * 100 / 277.5), tolerance = 1e-12)
})

test_that("habitat selection with a lottery is off among equal sites (T10 c)", {
  start <- c(50, 50, 10)
  st <- do.call(mc_state, c(th_lottery(start, 15, survival = 1), list(record_steps = 1:15)))
  for (t in 1:15) {
    one <- th_phases(st, t)
    expect_identical(max(one$imm, one$recruited), 0)
  }
  still <- do.call(mc_dynamics, c(th_lottery(start, 15, survival = 1, dispersal = 0),
                                  list(record_steps = 1:15)))
  expect_identical(mc_finish(st)[c("abundance", "history")],
                   still[c("abundance", "history")])
})

test_that("with a lottery, consumers compare food and predation alone (T10 d)", {
  start <- rbind(c(50, 50, 10), c(30, 60, 5))
  rates <- function(microsites) {
    th_phases(do.call(mc_state, th_lottery(start, 2, microsites = microsites)), 1)$fit
  }
  fit <- rates(1000)
  # both sites have vacancies, so N* is the survivors plus all the offspring
  eaten <- exp(-start[, 3] * rep(th_attack, each = 2))
  star <- start[, 1:2] * 0.5 * eaten + start[, 1:2] * rep(c(2, 1.5), each = 2) * eaten
  expect_equal(fit[, 3], exp(0.5 * c(star %*% th_attack) - 0.1), tolerance = 1e-12)
  expect_identical(rates(2000)[, 3], fit[, 3])
  # the basal rate at N*, with q = 1: (1 - mortality) + r' q' less the predation of the
  # predators of the next step
  cons <- start[, 3] * exp(0.5 * c(start[, 1:2] %*% th_attack) - 0.1)
  kept <- star * exp(-cons * rep(th_attack, each = 2))
  q_next <- pmin(1, (1000 - 0.5 * rowSums(kept)) / c(kept %*% c(2, 1.5)))
  expect_equal(fit[, 1], (0.5 + 2 * q_next) * exp(-th_attack[1] * cons), tolerance = 1e-12)
})

test_that("habitat selection with a lottery runs with the options of evolution", {
  niche <- data.frame(optimum = c(0.5, 0.5, 0.5), sigma = c(0.5, Inf, Inf),
                      r_max = c(3, 1.5, 1), row.names = th_species)
  env <- c(0.05, 0.5)
  vulnerable <- list(B1 = list(vulnerability = function(x) x^2))
  go <- function(evolution, trophic = th_web(trait_attack = vulnerable), ...) {
    set.seed(2)
    do.call(mc_dynamics, th_lottery(c(50, 50, 10), 15, trophic = trophic,
                                    evolution = evolution, ...))
  }
  one <- evolution_control(genetic_var = c(0.01, 0, 0), ne_ratio = Inf, founder = FALSE,
                           env = env, traits = niche)
  moved <- go(one)
  still <- go(one, dispersal = 0)
  expect_true(all(is.finite(moved$abundance)))
  expect_false(isTRUE(all.equal(moved$abundance, still$abundance)))
  # gene flow follows the emigrants that settle
  expect_false(isTRUE(all.equal(moved$evolution$genetic, still$evolution$genetic)))
  options <- list(
    two_traits = evolution_control(
      genetic_var = list(B1 = diag(c(0.01, 0.01)), B2 = diag(0, 2), C = diag(0, 2)),
      ne_ratio = Inf, founder = FALSE, env = cbind(t1 = env, t2 = env),
      traits = list(t1 = niche, t2 = transform(niche, r_max = 1))),
    variance = evolution_control(genetic_var = c(0.01, 0, 0), mutation_var = 1e-5,
                                 ne_ratio = 1e30, founder = FALSE, env = env, traits = niche),
    loci = evolution_control(loci = list(n = 20, effect = 1 / 40, mutation = 0, origin = 0),
                             ne_ratio = Inf,
                             founder = FALSE, env = env, traits = niche))
  for (name in names(options)) {
    out <- go(options[[name]])
    expect_true(all(is.finite(out$abundance)), label = name)
    expect_true(all(out$abundance[, 1] > 0), label = name)
    expect_true(all(is.finite(alive_columns(out$evolution$genetic, 1))), label = name)
    expect_false(isTRUE(all.equal(out$abundance, go(options[[name]], dispersal = 0)$abundance)),
                 label = name)
  }
})

test_that("habitat selection with a bank and evolution compares g w + (1 - g) s", {
  env <- c(42, 58)
  run <- function(dormancy, ...) {
    do.call(mc_dynamics, th_args(env, th_evo(4, env), c(50, 10), 0.4, 5, dormancy = dormancy,
                                 ...))
  }
  none <- run(NULL)
  # germination of 1 is the same as no bank
  expect_equal(run(dormancy_control(1, 0.5))$abundance, none$abundance)
  banked <- run(dormancy_control(0.3, 0.9))
  expect_true(all(is.finite(banked$abundance)))
  expect_true(any(banked$bank > 0))
  expect_false(isTRUE(all.equal(banked$abundance, none$abundance)))
  # one step by hand: the rate of an individual of i in j at the active abundances
  st <- do.call(mc_state, th_args(env, th_evo(4, env), c(50, 10), 0.4, 2,
                                  dormancy = dormancy_control(0.3, 0.9)))
  st$bank[, 1] <- c(20, 5)
  st$bank_z[, 1] <- st$z[, 1] <- c(45, 55)
  fit <- th_phases(st, 1)$fit[, , 1]
  v <- 4 + th_sigma^2
  grow <- function(z, e) th_rmax * sqrt(th_sigma^2 / v) * exp(-(e - z)^2 / (2 * v))
  active <- 0.3 * c(70, 15)
  bank <- 0.9 * 0.7 * c(70, 15)
  born <- grow(c(45, 55), env) * active * exp(-th_alpha * active)
  z1 <- c(45, 55) + 4 / v * (env - c(45, 55))
  hand <- 0.3 * outer(z1, env, grow) * rep(exp(-th_alpha * 0.3 * (born + bank)), each = 2) +
    0.7 * 0.9
  expect_equal(fit, hand, tolerance = 1e-12)
  # with the environmental cue of germination
  land <- landscape_implicit(n_sites = 3, env_range = c(20, 80))
  cued <- simulate_metacommunity(
    land, th_traits, matrix(0.05), dispersal = 0.2, n_steps = 5, seed_steps = numeric(0),
    initial = matrix(10, 3, 1, dimnames = list(NULL, "a")),
    evolution = evolution_control(genetic_var = 4, ne_ratio = Inf, founder = FALSE),
    dormancy = dormancy_control(0.5, 0.9, env_cue = TRUE, germination_min = 0.1),
    trophic = trophic_control(matrix(0, 1, 1, dimnames = list("a", "a")),
                              deterministic = TRUE),
    dispersal_rule = "habitat_selection")
  expect_true(all(is.finite(cued$abundance)))
})

test_that("the refusals of habitat selection and of the lottery that stay", {
  start <- c(50, 50, 10)
  run <- function(...) do.call(mc_dynamics, th_lottery(start, 2, ...))
  a <- matrix(0, 3, 3, dimnames = list(th_species, th_species))
  a["C", c("B1", "B2")] <- th_attack
  # habitat selection works on expected flows: no random draws, with or without a lottery
  expect_error(run(trophic = trophic_control(a, efficiency = 0.5, mortality = 0.1)),
               "deterministic = TRUE")
  expect_error(run(trophic = th_web(basal = "ricker")), "both are forms of the competition")
  expect_error(run(dormancy = dormancy_control(0.5)), "already stores through")
})
