# trophic_control() with the options of evolution_control() that it refused before: several
# traits, `loci`, `immigrant_selection` (TRUE and "two_class") and `variance_selection`
# (criteria T1 to T5 of data-raw/validation_trophic_e3.R, in short runs). The web is the one
# of test-trophic-evolution.R: a resource R, a prey N and a predator P.
tm_species <- c("R", "N", "P")
tm_dt <- 0.01
tm_r <- exp(5 * tm_dt)
tm_alpha <- (exp(5 * tm_dt) - 1) / 5
tm_start <- c(R = 5, N = 0.5, P = 0.2)
tm_both <- list(N = list(consumption = function(x) x, vulnerability = function(x) x^2))

tm_web <- function(trait_attack = tm_both, deterministic = TRUE, scale = 1, ...) {
  a <- matrix(0, 3, 3, dimnames = list(tm_species, tm_species))
  a["N", "R"] <- 5 / scale
  a["P", "N"] <- 4 / scale
  trophic_control(a, efficiency = 0.1, mortality = c(R = 0, N = 0.3, P = 0.2),
                  step_length = tm_dt, deterministic = deterministic, threshold = 0,
                  trait_attack = trait_attack, ...)
}

tm_niche <- function(optimum = c(0, 0.5, 0), sigma = 1, r_max = c(tm_r, 1, 1)) {
  data.frame(optimum = optimum, sigma = sigma, r_max = r_max, row.names = tm_species)
}

tm_evo <- function(genetic_var = c(0, 0.05, 0), ..., ne_ratio = Inf, env = c(0, 0),
                   traits = tm_niche()) {
  evolution_control(genetic_var = genetic_var, ne_ratio = ne_ratio, founder = FALSE, env = env,
                    traits = traits, ...)
}

tm_args <- function(evolution, trophic, n_steps, start, scale, dispersal, m = 2, ...) {
  list(matrix(1, m, 3), diag(c(tm_alpha / scale, 0, 0)), dispersal, n_steps = n_steps,
       seed_steps = numeric(0), species = tm_species, evolution = evolution, trophic = trophic,
       initial = matrix(start * scale, m, 3, byrow = TRUE, dimnames = list(NULL, tm_species)),
       ...)
}

tm_run <- function(evolution, trophic = tm_web(), n_steps = 40, start = tm_start, scale = 1,
                   dispersal = 0, ...) {
  do.call(mc_dynamics, c(tm_args(evolution, trophic, n_steps, start, scale, dispersal, ...),
                         list(record_steps = seq_len(n_steps))))
}

tm_state <- function(evolution, trophic = tm_web(), n_steps = 40, start = tm_start, scale = 1,
                     dispersal = 0, ...) {
  do.call(mc_state, tm_args(evolution, trophic, n_steps, start, scale, dispersal, ...))
}

# one step of the web, written apart: the multipliers of the attack of N on R (`c_n`, and
# `v_r` through the vulnerability of R) and of P on N (`v_n`)
tm_step <- function(n, c_n = 1, v_n = 1, v_r = 1, r = tm_r) {
  c(R = r * n[["R"]] / (1 + tm_alpha * n[["R"]]) * exp(-5 * c_n * v_r * n[["N"]] * tm_dt),
    N = n[["N"]] * exp((0.5 * c_n * v_r * n[["R"]] - 0.3) * tm_dt) *
      exp(-4 * v_n * n[["P"]] * tm_dt),
    P = n[["P"]] * exp((0.4 * v_n * n[["N"]] - 0.2) * tm_dt))
}

# the niche of several traits: the growth rate of the resource on the first axis alone
tm_axes <- function(axes) {
  stats::setNames(c(list(tm_niche()), rep(list(tm_niche(r_max = 1)), length(axes) - 1)), axes)
}

tm_evo_mv <- function(g_n, axes = c("forage", "defence"), ...) {
  q <- length(axes)
  tm_evo(genetic_var = list(R = diag(0, q), N = g_n, P = diag(0, q)),
         env = matrix(0, 2, q, dimnames = list(NULL, axes)), traits = tm_axes(axes), ...)
}

test_that("with each option, trophic settings that are off change nothing (T1)", {
  set.seed(11)
  land <- landscape_grid(side = 3)
  traits <- species_traits(4)
  traits_b <- species_traits(4)
  sp <- rownames(traits)
  run <- function(evolution, trophic, several = FALSE) {
    set.seed(12)
    simulate_metacommunity(land, if (several) list(a = traits, b = traits_b) else traits,
                           alpha = matrix(0.05, 4, 4), n_steps = 30, extirpation = 0.02,
                           record_steps = c(10, 20, 30),
                           env = if (several) cbind(a = land$env, b = rev(land$env)),
                           evolution = evolution, trophic = trophic)
  }
  options <- list(
    two_traits = evolution_control(genetic_var = matrix(c(4, 1.5, 1.5, 3), 2)),
    loci = evolution_control(loci = list(n = 20, effect = 2.5, mutation = 1e-3)),
    immigrant_selection = evolution_control(genetic_var = 4, immigrant_selection = TRUE),
    two_class = evolution_control(genetic_var = 4, immigrant_selection = "two_class"),
    clonal = evolution_control(genetic_var = 4, mutation_var = 0.01, variance_selection = TRUE),
    sexual = evolution_control(genetic_var = 4, mutation_var = 0.01,
                               variance_selection = "sexual"))
  zero <- matrix(0, 4, 4, dimnames = list(sp, sp))
  links <- zero
  links[sp[1], sp[2:3]] <- 0.05
  wide <- c(-1e3, 1e3)
  flat <- function(x) rep(1, length(x))
  by_trait <- stats::setNames(list(list(consumption = function(x) abs(x) / 100, range = wide)),
                              sp[1])
  constant <- stats::setNames(list(list(consumption = flat, range = wide),
                                   list(vulnerability = flat, range = wide)), sp[1:2])
  for (name in names(options)) {
    several <- name == "two_traits"
    none <- run(options[[name]], NULL, several)
    off <- run(options[[name]], trophic_control(zero, trait_attack = by_trait), several)
    expect_identical(off$abundance, none$abundance, info = name)
    expect_identical(off$history, none$history, info = name)
    expect_identical(off$evolution, none$evolution, info = name)
    fed <- run(options[[name]], trophic_control(links, efficiency = 0.5, mortality = 0.5),
               several)
    fed_flat <- run(options[[name]], trophic_control(links, efficiency = 0.5, mortality = 0.5,
                                                     trait_attack = constant), several)
    expect_identical(fed_flat$abundance, fed$abundance, info = name)
    expect_identical(fed_flat$history, fed$history, info = name)
    expect_equal(fed_flat$evolution$genetic, fed$evolution$genetic, tolerance = 1e-12,
                 info = name)
    expect_false(identical(fed$abundance, none$abundance), info = name)
  }
})

test_that("two traits, the second not read, give the run with one trait (T1 c)", {
  one <- tm_run(tm_evo())
  two <- tm_run(tm_evo_mv(diag(c(0.05, 0.03)), axes = c("a", "b")))
  expect_equal(two$history, one$history, tolerance = 1e-12)
  expect_equal(two$evolution$history[, , "a", ], one$evolution$history, tolerance = 1e-12)
  expect_identical(unname(two$evolution$genetic[, "N", "b"]), c(0.5, 0.5))
  expect_gt(one$evolution$genetic[1, "N"], 0.5)
})

test_that("several traits follow the recursion G beta dt (T2)", {
  # N reads `forage` for its consumption (c = x1) and `defence` for its vulnerability
  # (v = x2^2); a third trait is not read
  recursion <- function(g, k) {
    q <- nrow(g)
    n <- tm_start
    x <- rep(0.5, q)
    out <- list(n = matrix(NA_real_, k, 3), x = matrix(NA_real_, k, q))
    for (t in seq_len(k)) {
      beta <- c(0.5 * n[["R"]], -2 * x[2] * 4 * n[["P"]], rep(0, q - 2))
      n <- tm_step(n, c_n = x[1], v_n = x[2]^2)
      x <- x + c(g %*% beta) * tm_dt
      out$n[t, ] <- n
      out$x[t, ] <- x
    }
    out
  }
  engine <- function(g, axes, trait) {
    part <- list(N = list(consumption = function(x) x, vulnerability = function(x) x^2,
                          trait = trait))
    out <- tm_run(tm_evo_mv(g, axes), tm_web(part))
    list(n = unname(t(out$history[1, , ])), x = unname(t(out$evolution$history[1, "N", , ])))
  }
  g2 <- matrix(c(0.05, 0.02, 0.02, 0.04), 2)
  # by number and by name
  for (trait in list(c(consumption = 1, vulnerability = 2),
                     c(vulnerability = "defence", consumption = "forage"))) {
    eng <- engine(g2, c("forage", "defence"), trait)
    rec <- recursion(g2, 40)
    expect_equal(eng$n, rec$n, tolerance = 1e-12)
    expect_equal(eng$x, rec$x, tolerance = 1e-12)
  }
  # a third trait changes by its covariances alone, and not at all without them
  g3 <- function(cov13) {
    matrix(c(0.05, 0.02, cov13, 0.02, 0.04, 0.4 * cov13, cov13, 0.4 * cov13, 0.03), 3)
  }
  axes <- c("forage", "defence", "shape")
  pair <- list(consumption = "forage", vulnerability = 2)
  eng <- engine(g3(0.01), axes, pair)
  expect_equal(eng$x, recursion(g3(0.01), 40)$x, tolerance = 1e-12)
  steps <- diff(rbind(0.5, eng$x))
  expect_equal(steps[, 3] / steps[, 1], rep(0.01 / 0.05, 40), tolerance = 1e-9)
  expect_identical(engine(g3(0), axes, pair)$x[, 3], rep(0.5, 40))
})

test_that("only the traits that are read stay inside their ranges", {
  part <- list(N = list(consumption = function(x) x, vulnerability = function(x) x^2,
                        trait = c(consumption = "forage", vulnerability = "defence"),
                        range = list(consumption = c(0, 0.6), vulnerability = c(0.45, 2))))
  # a strong response: consumption up to its limit, vulnerability down to its own
  out <- tm_run(tm_evo_mv(matrix(c(40, 0, 20, 0, 40, 0, 20, 0, 40), 3),
                          axes = c("forage", "defence", "shape")), tm_web(part), n_steps = 5,
                start = c(R = 5, N = 0.5, P = 5))
  z <- out$evolution$genetic[1, "N", ]
  expect_identical(unname(z[c("forage", "defence")]), c(0.6, 0.45))
  # the trait that is not read follows its covariance beyond the limits of the others
  expect_gt(z[["shape"]], 1)
  expect_identical(unname(out$evolution$genetic[1, "R", ]), c(0, 0, 0))
})

test_that("attack rates by site work with several traits", {
  a <- tm_web()$attack
  by_site <- array(a, c(3, 3, 2), list(tm_species, tm_species, NULL))
  web <- function(attack) {
    trophic_control(attack, efficiency = 0.1, mortality = c(0, 0.3, 0.2), step_length = tm_dt,
                    deterministic = TRUE, threshold = 0, handling = 0.1,
                    interference = c(0, 0.5, 1), trait_attack = list(N = c(tm_both$N,
                                                                           list(trait = 2))))
  }
  evo <- tm_evo_mv(matrix(c(0.05, 0.02, 0.02, 0.04), 2))
  one <- tm_run(evo, web(a), n_steps = 20)
  expect_equal(tm_run(evo, web(by_site), n_steps = 20)$evolution$genetic,
               one$evolution$genetic)
  # both multipliers read the second trait: the first changes by its covariance alone
  steps <- apply(one$evolution$history[1, "N", , ], 1, function(z) diff(c(0.5, z)))
  expect_equal(unname(steps[, "forage"] / steps[, "defence"]), rep(0.02 / 0.04, 20),
               tolerance = 1e-9)
})

test_that("loci follow p (1 - p) a beta dt (T3)", {
  n_loci <- 20
  a <- 1 / 40
  loci <- list(n = n_loci, effect = a, mutation = 0, origin = 0, frequency = 0.5)
  evo <- function(env = c(0.5, 0.5), settings = loci) {
    evolution_control(loci = settings, ne_ratio = Inf, founder = FALSE, env = env,
                      traits = tm_niche())
  }
  engine <- function(trait_attack, env = c(0.5, 0.5), k = 40) {
    st <- tm_state(evo(env), tm_web(trait_attack), n_steps = k)
    out <- list(n = matrix(NA_real_, k, 3), x = matrix(NA_real_, k, 3),
                g = matrix(NA_real_, k, 3), p = array(NA_real_, c(k, 3, n_loci)))
    for (t in seq_len(k)) {
      mc_step(st, t)
      out$n[t, ] <- st$n[1, ]
      out$x[t, ] <- st$z[1, ]
      out$g[t, ] <- st$vg[1, ]
      out$p[t, , ] <- st$lp[1, , ]
    }
    out
  }
  # (a) the recursion, written apart; the resource is at its optimum (0.5) and carries the
  # cost of its genetic variance
  eng <- engine(tm_both)
  n <- tm_start
  p <- rep(0.5, n_loci)
  g_res <- 2 * a^2 * n_loci / 4
  for (t in 1:40) {
    x <- 2 * a * sum(p)
    beta <- 0.5 * n[["R"]] - 2 * x * 4 * n[["P"]]
    n <- tm_step(n, c_n = x, v_n = x^2, r = tm_r * sqrt(1 / (1 + g_res)))
    p <- p + p * (1 - p) * a * beta * tm_dt
    expect_equal(eng$n[t, ], unname(n), tolerance = 1e-12)
    expect_equal(eng$p[t, 2, ], p, tolerance = 1e-12)
    expect_equal(eng$x[t, 2], 2 * a * sum(p), tolerance = 1e-12)
  }
  expect_gt(eng$x[40, 2], 0.5)
  expect_identical(eng$p[40, 1, ], rep(0.5, n_loci))
  # (b) the first step is that of the infinitesimal model with the same variance
  plain <- tm_run(tm_evo(genetic_var = c(0, g_res, 0)), n_steps = 1)
  expect_equal(eng$x[1, 2], plain$evolution$genetic[[1, "N"]], tolerance = 1e-12)
  # (c) a consumer without trait_attack keeps its frequencies far from the environment,
  # which selects the resource
  far <- engine(tm_both, env = c(2, 2))
  expect_identical(far$p[40, 3, ], rep(0.5, n_loci))
  expect_gt(far$x[40, 1], 0.6)
  # (d) the vulnerability alone: the mean falls and the variance does not increase
  only_v <- engine(list(N = list(vulnerability = function(x) x)))
  expect_true(all(diff(c(0.5, only_v$x[, 2])) < 0))
  expect_true(all(diff(c(g_res, only_v$g[, 2])) <= 0))
  # (e) the range must hold every mean that the loci can give
  expect_error(tm_run(evo(settings = utils::modifyList(loci, list(effect = 1 / 20))),
                      n_steps = 1), "must contain every genetic mean that the loci can give")
  expect_error(tm_run(evo(settings = utils::modifyList(loci, list(origin = -0.5))),
                      n_steps = 1), "must contain every genetic mean that the loci can give")
  wide <- list(N = c(tm_both$N, list(range = c(0, 2))))
  expect_no_error(tm_run(evo(settings = utils::modifyList(loci, list(effect = 1 / 20))),
                         tm_web(wide), n_steps = 1))
})

test_that("loci run with trophic, drift and random draws", {
  set.seed(5)
  out <- tm_run(evolution_control(loci = list(n = 10, effect = 0.05, mutation = 1e-3,
                                              frequency = 0.5),
                                  ne_ratio = 1, env = c(0.5, 0.5), traits = tm_niche()),
                tm_web(deterministic = FALSE, scale = 100), n_steps = 20, scale = 100)
  expect_true(all(is.finite(out$evolution$allele_frequency[out$abundance > 0])))
  expect_true(any(out$evolution$allele_frequency[, "N", ] != 0.5))
})

test_that("immigrant_selection = TRUE filters basal species and not consumers (T4 a)", {
  line <- landscape_points(cbind(0:2, 0), env = c(0, 0.5, 1), disp_scale = 1)
  g <- c(0.02, 0.05, 0.03)
  to_immigration <- function(st, step) {
    assign("step", step, envir = st)
    for (phase in list(mc_step_seeds, mc_step_prune, mc_step_dormancy, mc_step_growth,
                       mc_step_reproduce, mc_step_select, mc_step_emigrate,
                       mc_step_immigrate)) {
      phase(st)
    }
    st
  }
  st <- tm_state(tm_evo(genetic_var = g, env = line$env, immigrant_selection = TRUE),
                 n_steps = 4, dispersal = 0.1, disp_matrix = line$dispersal, m = 3)
  for (t in 1:3) mc_step(st, t)
  to_immigration(st, 4)
  flow <- kernel_flow(st$disp_matrix, st$em_to)
  plain <- immigrants_selected(st$em_to, st$za, st$pa, st$e_now,
                               matrix(g + 1, 3, 3, byrow = TRUE), st$disp_matrix,
                               matrix(g, 3, 3, byrow = TRUE))
  expect_equal(st$sel$lambda[, 2:3], unname(flow[, 2:3]), tolerance = 1e-12)
  expect_equal(st$sel$lambda[, 1], unname(plain$lambda[, 1]), tolerance = 1e-12)
  expect_lt(sum(st$sel$lambda[, 1]), 0.95 * sum(flow[, 1]))
  expect_lt(sum(plain$lambda[, 2:3]), 0.95 * sum(flow[, 2:3]))
  # with `deterministic`, the immigrants are the expected numbers
  expect_identical(st$imm, st$sel$lambda)
  # several traits: the same numbers with a second trait that is not selected
  st2 <- tm_state(tm_evo(genetic_var = lapply(g, function(v) diag(c(v, 0.01))),
                         env = cbind(a = line$env, b = 0),
                         traits = list(a = tm_niche(), b = tm_niche(sigma = Inf, r_max = 1)),
                         immigrant_selection = TRUE),
                  n_steps = 4, dispersal = 0.1, disp_matrix = line$dispersal, m = 3)
  for (t in 1:3) mc_step(st2, t)
  to_immigration(st2, 4)
  expect_equal(st2$imm, st$imm, tolerance = 1e-12)
  expect_identical(st2$imm, st2$sel$lambda)
  # with random draws, the immigrants are drawn around the same expectations
  set.seed(3)
  drawn <- tm_run(tm_evo(genetic_var = g, env = line$env, immigrant_selection = TRUE,
                         ne_ratio = 1),
                  tm_web(deterministic = FALSE, scale = 100), n_steps = 20, scale = 100,
                  dispersal = 0.1, disp_matrix = line$dispersal, m = 3)
  expect_true(all(is.finite(drawn$evolution$genetic[drawn$abundance > 0])))
  expect_gt(sum(drawn$immigrants, na.rm = TRUE), 0)
})

# one step of a state in which N holds a share 0.3 of immigrants with mean `means[2]` and
# residents with mean `means[1]`, without dispersal: the mean of N after the step
tm_class_step <- function(evolution, trophic = tm_web(), means = c(0.4, 0.7),
                          start = tm_start, column = 2) {
  st <- tm_state(evolution, trophic, n_steps = 1, start = start)
  merged <- 0.7 * means[1] + 0.3 * means[2]
  if (isTRUE(st$ev$mv)) {
    st$z[, column, 1] <- merged
    st$imm_z[, column, 1] <- means[2]
  } else {
    st$z[, column] <- merged
    if (isTRUE(st$ev$two_class)) st$imm_z[, column] <- means[2]
  }
  if (isTRUE(st$ev$two_class)) st$imm_share[, column] <- 0.3
  mc_step(st, 1)
  if (isTRUE(st$ev$mv)) st$z[1, column, 1] else st$z[1, column]
}

test_that("the classes of \"two_class\" have their own trophic fitness and response (T4)", {
  # (b) the formula of the model, computed apart: N is a consumer, so that its Gaussian
  # fitness is 1 and it has no response to the environment
  means <- c(0.4, 0.7)
  formula <- function(start = tm_start, cons = TRUE) {
    w <- (if (cons) means else 1) * 0.5 * start[["R"]] - means^2 * 4 * start[["P"]]
    beta <- (if (cons) 0.5 * start[["R"]] else 0) - 2 * means * 4 * start[["P"]]
    shifted <- means + 0.05 * beta * tm_dt
    weight <- c(0.7, 0.3) * exp(w * tm_dt)
    c(model = sum(weight * shifted) / sum(weight), numbers = sum(c(0.7, 0.3) * shifted),
      resident = shifted[1])
  }
  two <- tm_evo(immigrant_selection = "two_class")
  z <- tm_class_step(two)
  expect_equal(z, formula()[["model"]], tolerance = 1e-12)
  expect_false(isTRUE(all.equal(z, tm_class_step(tm_evo()), tolerance = 1e-6)))
  # (c) classes with equal means give the response of the default
  expect_equal(tm_class_step(two, means = c(0.49, 0.49)),
               tm_class_step(tm_evo(), means = c(0.49, 0.49)), tolerance = 1e-12)
  # (d) with the predator, the offspring are closer to the less vulnerable class than by
  # numbers alone; without it, the classes weigh by their numbers
  only_v <- tm_web(list(N = list(vulnerability = function(x) x^2)))
  z <- tm_class_step(two, only_v)
  hand <- formula(cons = FALSE)
  expect_equal(z, hand[["model"]], tolerance = 1e-12)
  expect_lt(abs(z - hand[["resident"]]), abs(hand[["numbers"]] - hand[["resident"]]))
  alone <- c(R = 5, N = 0.5, P = 0)
  expect_equal(tm_class_step(two, only_v, start = alone),
               formula(alone, cons = FALSE)[["numbers"]], tolerance = 1e-12)
  # several traits, the second not read: the numbers of one trait
  two_mv <- tm_evo_mv(diag(c(0.05, 0.03)), immigrant_selection = "two_class")
  expect_equal(tm_class_step(two_mv), formula()[["model"]], tolerance = 1e-12)
  expect_equal(tm_class_step(two_mv, only_v), hand[["model"]], tolerance = 1e-12)
})

test_that("the classes of a basal species combine the environment and the predator", {
  # R has the trait (vulnerability x^2) and is selected by the environment (0.3) too
  basal <- tm_web(list(R = list(vulnerability = function(x) x^2)))
  g <- 0.05
  means <- c(0.4, 0.7)
  d <- 0.3 - means
  width <- g + 1
  beta <- -2 * means * 5 * tm_start[["N"]]
  weight <- c(0.7, 0.3) * exp(-d^2 / (2 * width)) * exp(-means^2 * 5 * tm_start[["N"]] * tm_dt)
  hand <- sum(weight * (means + g / width * d + g * beta * tm_dt)) / sum(weight)
  niche <- tm_niche(optimum = c(0.5, 0, 0))
  z <- tm_class_step(tm_evo(genetic_var = c(g, 0, 0), env = c(0.3, 0.3), traits = niche,
                            immigrant_selection = "two_class"), basal, column = 1)
  expect_equal(z, hand, tolerance = 1e-12)
  # several traits, the second neither selected nor read
  z_mv <- tm_class_step(
    tm_evo(genetic_var = list(R = diag(c(g, 0.01)), N = diag(0, 2), P = diag(0, 2)),
           env = cbind(a = c(0.3, 0.3), b = 0), immigrant_selection = "two_class",
           traits = list(a = niche, b = tm_niche(sigma = Inf, r_max = 1))), basal, column = 1)
  expect_equal(z_mv, hand, tolerance = 1e-12)
})

test_that("\"two_class\" without dispersal is the default, and runs with dispersal (T4 c)", {
  run <- function(selection, dispersal = 0, evo = tm_evo, ...) {
    set.seed(8)
    tm_run(evo(..., immigrant_selection = selection, ne_ratio = 1),
           tm_web(deterministic = FALSE, scale = 100), n_steps = 30, scale = 100,
           dispersal = dispersal)
  }
  two <- run("two_class")
  none <- run(FALSE)
  expect_identical(two$abundance, none$abundance)
  expect_identical(two$evolution$genetic, none$evolution$genetic)
  moved <- run("two_class", dispersal = 0.1)
  expect_true(all(is.finite(moved$evolution$genetic[moved$abundance > 0])))
  expect_false(identical(moved$evolution$genetic, two$evolution$genetic))
  moved_mv <- run("two_class", dispersal = 0.1, evo = tm_evo_mv,
                  g_n = matrix(c(0.05, 0.02, 0.02, 0.04), 2))
  expect_true(all(is.finite(moved_mv$evolution$genetic[rep(moved_mv$abundance > 0, 2)])))
})

test_that("trophic selection does not change the variance of a consumer (T5 a)", {
  run <- function(selection) {
    set.seed(21)
    st <- tm_state(tm_evo(mutation_var = c(0, 1e-4, 0), variance_selection = selection,
                          ne_ratio = 1),
                   tm_web(deterministic = FALSE, scale = 100), n_steps = 40, scale = 100)
    ld <- numeric(0)
    for (t in 1:40) {
      mc_step(st, t)
      ld <- c(ld, st$vd[, 2])
    }
    list(out = mc_finish(st)$evolution, ld = ld)
  }
  none <- run(FALSE)
  clonal <- run(TRUE)
  sexual <- run("sexual")
  for (other in list(clonal, sexual)) {
    expect_identical(other$out$genetic[, "N"], none$out$genetic[, "N"])
    expect_identical(other$out$genetic_variance[, "N"], none$out$genetic_variance[, "N"])
  }
  expect_length(sexual$ld, 80)
  expect_true(all(sexual$ld == 0))
  expect_false(isTRUE(all.equal(unname(none$out$genetic_variance[1, "N"]), 0.05)))
  expect_false(isTRUE(all.equal(unname(none$out$genetic[1, "N"]), 0.5)))
})

test_that("the variance of a basal prey follows the environment alone (T5 b, c)", {
  # R has the trait (vulnerability x^2) and the environment 0.3 selects it; no drift that
  # matters (ne_ratio = 1e30), so that the run draws no deviate above rounding
  basal <- tm_web(list(R = list(vulnerability = function(x) x^2)))
  for (selection in list(TRUE, "sexual")) {
    st <- tm_state(tm_evo(genetic_var = c(0.05, 0, 0), mutation_var = c(1e-4, 0, 0),
                          variance_selection = selection, ne_ratio = 1e30, env = c(0.3, 0.3),
                          traits = tm_niche(optimum = c(0.5, 0, 0))), basal, n_steps = 40)
    n <- tm_start
    x <- 0.5
    g <- 0.05
    ld <- 0
    for (t in 1:40) {
      mc_step(st, t)
      width <- g + 1
      beta <- -2 * x * 5 * n[["N"]]
      n <- tm_step(n, v_r = x^2,
                   r = tm_r * sqrt(1 / width) * exp(-(0.3 - x)^2 / (2 * width)))
      x <- x + g / width * (0.3 - x) + g * beta * tm_dt
      if (identical(selection, "sexual")) {
        genic <- g - ld + 1e-4
        ld <- max(min(ld / 2 - g^2 / (2 * width), 0), -genic)
        g <- genic + ld
      } else {
        g <- g + 1e-4 - g^2 / width
      }
      expect_equal(unname(st$n[1, ]), unname(n), tolerance = 1e-11)
      expect_equal(st$z[1, 1], x, tolerance = 1e-11)
      expect_equal(st$vg[1, 1], g, tolerance = 1e-11)
      if (identical(selection, "sexual")) expect_equal(st$vd[1, 1], ld, tolerance = 1e-11)
    }
  }
  expect_lt(ld, 0)
})

test_that("each option runs with trophic and a bank of dormant individuals (T7)", {
  bank <- dormancy_control(germination = 0.7, survival = 0.9)
  line <- landscape_points(cbind(0:1, 0), env = c(0.4, 0.6), disp_scale = 1)
  options <- list(
    two_traits = tm_evo_mv(matrix(c(0.05, 0.02, 0.02, 0.04), 2), ne_ratio = 1),
    loci = evolution_control(loci = list(n = 10, effect = 0.05, mutation = 1e-3,
                                         frequency = 0.5),
                             ne_ratio = 1, env = line$env, traits = tm_niche()),
    immigrant_selection = tm_evo(env = line$env, ne_ratio = 1, immigrant_selection = TRUE),
    two_class = tm_evo(env = line$env, ne_ratio = 1, immigrant_selection = "two_class"),
    clonal = tm_evo(env = line$env, ne_ratio = 1, mutation_var = 1e-4,
                    variance_selection = TRUE),
    sexual = tm_evo(env = line$env, ne_ratio = 1, mutation_var = 1e-4,
                    variance_selection = "sexual"))
  for (name in names(options)) {
    set.seed(31)
    out <- tm_run(options[[name]], tm_web(deterministic = FALSE, scale = 100), n_steps = 20,
                  scale = 100, dispersal = 0.1, disp_matrix = line$dispersal, dormancy = bank)
    here <- if (name == "two_traits") rep(out$abundance > 0, 2) else out$abundance > 0
    expect_true(all(is.finite(out$evolution$genetic[here])), info = name)
    expect_true(all(is.finite(out$abundance)) && all(is.finite(out$bank)), info = name)
    expect_gt(sum(out$bank), 0)
  }
})

test_that("`trait` and `range` by multiplier are checked", {
  a <- tm_web()$attack
  f <- function(x) x
  control <- function(...) trophic_control(a, trait_attack = list(N = list(...)))
  bad_trait <- "must be the name or the number of one trait of `evolution`"
  expect_error(control(consumption = f, trait = c(1, 2)), bad_trait)
  expect_error(control(consumption = f, trait = c(vulnerability = 1)), bad_trait)
  expect_error(control(consumption = f, vulnerability = f, trait = c(consumption = 1)),
               bad_trait)
  expect_error(control(consumption = f, trait = 1.5), bad_trait)
  expect_error(control(consumption = f, trait = 0), bad_trait)
  expect_error(control(consumption = f, trait = NA), bad_trait)
  expect_error(control(consumption = f, trait = TRUE), bad_trait)
  expect_error(control(consumption = f, trait = f), bad_trait)
  expect_error(control(consumption = f, vulnerability = f, range = list(consumption = c(0, 1))),
               "a list `range` of `N` in `trait_attack` must be named by its functions")
  expect_error(control(consumption = f, range = list(consumption = c(1, 0))),
               "two finite numbers")
  expect_error(control(consumption = f, vulnerability = function(x) x - 1,
                       range = list(consumption = c(0, 1), vulnerability = c(0, 2))),
               "`vulnerability` of `N`")
  ok <- control(consumption = f, vulnerability = f, trait = "defence",
                range = list(vulnerability = c(0, 2), consumption = c(0, 1)))
  expect_identical(ok$trait_attack$N$trait, list(consumption = "defence",
                                                 vulnerability = "defence"))
  expect_identical(ok$trait_attack$N$range, list(consumption = c(0, 1),
                                                 vulnerability = c(0, 2)))
  # against the traits of `evolution`
  evo <- tm_evo_mv(diag(c(0.05, 0.03)))
  web <- function(...) tm_web(list(N = list(...)))
  not_one <- "must be one of the traits of `evolution`: forage, defence, or a number from 1 to 2"
  expect_error(tm_run(evo, web(consumption = f, trait = "shape"), n_steps = 1), not_one)
  expect_error(tm_run(evo, web(consumption = f, trait = 3), n_steps = 1), not_one)
  expect_error(tm_run(tm_evo(), web(consumption = f, trait = "forage"), n_steps = 1),
               "must be one of the traits of `evolution`: a number from 1 to 1")
  expect_error(tm_run(tm_evo(), web(consumption = f, vulnerability = f,
                                    range = list(consumption = c(0, 1),
                                                 vulnerability = c(0, 2))), n_steps = 1),
               "read the same trait: give them one `range`")
  expect_error(tm_run(evo, web(consumption = f, vulnerability = f, trait = "defence",
                               range = list(consumption = c(0, 1), vulnerability = c(0, 2))),
                      n_steps = 1), "read the same trait: give them one `range`")
  # one range for two traits, and one trait with `trait = 1`
  expect_no_error(tm_run(evo, web(consumption = f, vulnerability = f,
                                  trait = c(consumption = 1, vulnerability = 2)), n_steps = 1))
  expect_identical(tm_run(tm_evo(), web(consumption = f, trait = 1), n_steps = 3)$evolution,
                   tm_run(tm_evo(), web(consumption = f), n_steps = 3)$evolution)
})
