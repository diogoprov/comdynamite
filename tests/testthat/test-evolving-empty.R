# species of the start with no individual in any site

land <- landscape_grid(3, disp_scale = 0.5)
traits <- data.frame(optimum = c(40, 50, 60), sigma = 20, r_max = 5, row.names = c("a", "b", "c"))
attr(traits, "tree") <- ape::read.tree(text = "((a:10,b:10):10,c:20);")
areas <- rep(c("A", "B", "C"), 3)
run <- function(initial, n_steps, mode = speciation_control("geographic", threshold = Inf)) {
  set.seed(1)
  simulate_evolving_metacommunity(land, traits, mode, n_steps = n_steps, initial = initial)
}

test_that("a species with no individual at the start is extinct at generation 0", {
  sim <- run(cbind(a = rep(10, 9), b = 0, c = rep(10, 9)), 20)
  expect_identical(sim$species$fate, c("extant", "extinct", "extant"))
  expect_identical(sim$species$end, c(20, 0, 20))
  expect_identical(colnames(sim$abundance), c("a", "c"))
  expect_setequal(sim$tree$tip.label, c("a", "c"))
  expect_setequal(sim$tree_full$tip.label, c("a", "b", "c"))
  expect_false(anyNA(sim$traits$optimum))
  expect_true(all(sim$richness == nrow(sim$traits)))
  # the full history leaves out the species that was never present
  expect_setequal(range_history(sim, areas, tree = "full")$tip.label, c("a", "c"))
  expect_s3_class(range_history(sim, areas), "simmap")
})

test_that("a run in which every species starts empty ends with none", {
  none <- cbind(a = rep(0, 9), b = 0, c = 0)
  for (mode in list(speciation_control("geographic", threshold = Inf),
                    speciation_control("point", rate = 0.01))) {
    sim <- run(none, 5, mode)
    expect_identical(sim$species$fate, rep("extinct", 3))
    expect_identical(sim$richness, rep(0L, 5))
    expect_null(sim$tree)
    expect_null(range_history(sim, areas))
    expect_error(range_history(sim, areas, tree = "full"), "no species occupied a site")
  }
})

test_that("env_time as an array works with a single step", {
  niche <- list(x = traits, y = traits)
  attr(niche$x, "tree") <- attr(niche$y, "tree") <- NULL
  env <- data.frame(x = land$env, y = rev(land$env))
  steps <- array(50, c(9, 1, 2))
  go <- function(env_time) {
    set.seed(2)
    simulate_metacommunity(land, niche, diag(0.03, 3) + 0.01, n_steps = 1, env = env,
                           seed_steps = 1, env_time = env_time)$abundance
  }
  expect_identical(go(steps), go(list(matrix(50, 9, 1), matrix(50, 9, 1))))
})
