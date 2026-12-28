evolving_table <- function(...) structure(list(species = data.frame(...)), class = "mc_evolving")

fission_run <- function(completion, dist = "fixed", seed = 1) {
  set.seed(seed)
  ancestor <- data.frame(optimum = 50, sigma = 1e4, r_max = 5, row.names = "sp1")
  ls <- landscape_grid(5, disp_scale = 0.5)
  speciation <- speciation_control("fission", rate = 0.03, completion = completion,
                                   completion_dist = dist)
  simulate_evolving_metacommunity(ls, ancestor, speciation, dispersal = 0.02,
                                  extirpation = 0.05, n_steps = 150, max_species = 1e4)
}

test_that("events and exposure go to the state of the lineage, by hand", {
  # a: good for its 20 generations; it buds b at 4 and d at 12
  # b: born at 4, good from 9: incipient in 5 to 8 (4), good in 9 to 15 (7); it buds c at 8,
  #    still incipient, and goes extinct at 15, good
  # c: born at 8, would complete at 13; extinct at 10, incipient for 2
  # d: born at 12, completes at 16.5, so good from 17: incipient in 13 to 16 (4), good for 4
  x <- evolving_table(species = c("a", "b", "c", "d"), parent = c(NA, "a", "b", "a"),
                      birth = c(0, 4, 8, 12), end = c(20, 15, 10, 20),
                      fate = c("extant", "extinct", "extinct", "extant"),
                      completion = c(0, 9, 13, 16.5))
  r <- incipient_rates(x)
  expect_identical(r$state, c("good", "incipient"))
  expect_equal(r$exposure, c(20 + 7 + 4, 4 + 2 + 4))
  expect_equal(r$initiations, c(2, 1))
  expect_equal(r$extinctions, c(1, 1))
  expect_equal(r$initiation_rate, c(2 / 31, 1 / 10))
  expect_equal(r$extinction_rate, c(1 / 31, 1 / 10))
})

test_that("a lineage that ends when it completes is good in that generation only", {
  x <- evolving_table(species = c("a", "b"), parent = c(NA, "a"), birth = c(0, 5),
                      end = c(10, 8), fate = c("extant", "extinct"), completion = c(0, 8))
  r <- incipient_rates(x)
  expect_equal(r$exposure, c(11, 2))
  expect_equal(r$extinctions, c(1, 0))
})

test_that("a species absent from the start is not an extinction", {
  x <- evolving_table(species = c("a", "b"), parent = NA_character_, birth = 0,
                      end = c(10, 0), fate = c("extant", "extinct"), completion = 0)
  expect_equal(incipient_rates(x)$extinctions, c(0, 0))
  expect_equal(incipient_rates(x)$exposure, c(10, 0))
})

test_that("the counts agree with the series of the run, generation by generation", {
  for (dist in c("fixed", "exponential")) {
    sim <- fission_run(20, dist)
    r <- incipient_rates(sim)
    sp <- sim$species
    expect_gt(min(r$initiations, r$extinctions), 0)
    # the same count from the lineages that entered each generation
    s <- sim$series[!is.na(sim$series$present_before), ]
    good <- sp$completion[match(s$lineage, sp$species)] <= s$generation
    expect_equal(r$exposure, c(sum(good), sum(!good)))
    expect_equal(sum(r$initiations), sum(!is.na(sp$parent)))
    expect_equal(sum(r$extinctions), sum(sp$fate == "extinct"))
  }
})

test_that("without protracted speciation every lineage is good", {
  r <- incipient_rates(fission_run(0))
  expect_gt(r$initiations[1], 0)
  expect_equal(unlist(r[2, c("exposure", "initiations", "extinctions")], use.names = FALSE),
               c(0, 0, 0))
  expect_true(all(is.na(r[2, c("initiation_rate", "extinction_rate")])))
  expect_error(incipient_rates(list()), "simulate_evolving_metacommunity")
})

test_that("different rates of the two states are recovered from a protracted birth-death process", {
  # rates per generation of good and incipient lineages; deaths come before births in each
  # generation, as in the engine, so a birth needs a survivor
  b <- c(0.03, 0.01)
  mu <- c(0.005, 0.03)
  one_run <- function(n_gen = 150, completion = 20) {
    sp <- data.frame(species = "1", parent = NA_character_, birth = 0, end = n_gen,
                     fate = "extant", completion = 0)
    for (g in seq_len(n_gen)) {
      alive <- which(sp$fate == "extant")
      state <- ifelse(sp$completion[alive] <= g, 1, 2)
      dies <- stats::runif(length(alive)) < mu[state]
      sp$end[alive[dies]] <- g
      sp$fate[alive[dies]] <- "extinct"
      buds <- alive[!dies][stats::runif(sum(!dies)) < b[state[!dies]]]
      if (length(buds)) {
        sp <- rbind(sp, data.frame(species = as.character(nrow(sp) + seq_along(buds)),
                                   parent = sp$species[buds], birth = g, end = n_gen,
                                   fate = "extant", completion = g + completion))
      }
    }
    as.matrix(incipient_rates(do.call(evolving_table, sp))[, 2:4])
  }
  set.seed(42)
  total <- Reduce(`+`, lapply(1:100, function(i) one_run()))
  z <- function(events, p) (events - total[, 1] * p) / sqrt(total[, 1] * p * (1 - p))
  expect_lt(max(abs(z(total[, "initiations"], b * (1 - mu)))), 4)
  expect_lt(max(abs(z(total[, "extinctions"], mu))), 4)
})
