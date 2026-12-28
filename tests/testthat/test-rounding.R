# rounding in the engine: probabilities just above 1 and shares that round to 1

test_that("pool_from works when everyone disperses, and changes nothing with every site open", {
  set.seed(6)
  land <- landscape_points(matrix(stats::runif(16), 8), stats::runif(8, 0, 100), disp_scale = 0.3)
  # some rows of the dispersal matrix sum to 1 + 2e-16 (on most platforms)
  traits <- data.frame(optimum = c(30, 50, 70), sigma = 40, r_max = 5,
                       row.names = c("a", "b", "c"))
  alpha <- matrix(0.02, 3, 3) + diag(0.03, 3)
  run <- function(seed, from) {
    set.seed(seed)
    simulate_metacommunity(land, traits, alpha, dispersal = 1, n_steps = 30, pool_from = from,
                           immigration = "poisson")$abundance
  }
  open <- matrix(1, 8, 3, dimnames = list(NULL, c("a", "b", "c")))
  late <- open
  late[8, ] <- 15
  for (seed in 1:5) {
    expect_identical(run(seed, open), run(seed, NULL))
    expect_no_warning(n <- run(seed, late))
    expect_false(anyNA(n))
  }
})

test_that("a population of immigrants only, with residents that round to 0, has one class", {
  # site 2 is far outside the niche of the prey: its residents leave about 1e-50 offspring, so
  # with expected values the share of immigrants there is exactly 1
  land <- landscape_points(cbind(c(0, 1), 0), c(10, 90), disp_scale = 1)
  traits <- data.frame(optimum = c(10, 50), sigma = c(5, 100), r_max = c(5, 1.1),
                       row.names = c("prey", "consumer"))
  species <- c("prey", "consumer")
  web <- trophic_control(attack = matrix(c(0, 0.001, 0, 0), 2, dimnames = list(species, species)),
                         efficiency = 0.1, mortality = 0.1, deterministic = TRUE)
  run <- function(traits, genetic_var, env = NULL) {
    simulate_metacommunity(land, traits, diag(0.05, 2), dispersal = 0.1, n_steps = 20,
                           initial = matrix(20, 2, 2, dimnames = list(NULL, species)),
                           seed_steps = numeric(0), immigration = "poisson", trophic = web,
                           env = env,
                           evolution = evolution_control(genetic_var, ne_ratio = Inf,
                                                         founder = FALSE,
                                                         immigrant_selection = "two_class"))
  }
  one <- run(traits, 1)
  expect_true(all(is.finite(one$abundance)))
  expect_true(all(one$abundance[, "prey"] > 0))
  second <- transform(traits, sigma = 1000)
  two <- run(list(x = traits, y = second), diag(2), data.frame(x = c(10, 90), y = c(10, 90)))
  expect_true(all(is.finite(two$abundance)))
  expect_true(all(two$abundance[, "prey"] > 0))
})
