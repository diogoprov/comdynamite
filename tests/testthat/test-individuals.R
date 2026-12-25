small_sim <- function(seed = 1, record_steps = NULL) {
  set.seed(seed)
  simulate_metacommunity(landscape_implicit(12), species_traits(8),
                         competition_matrix(8, "none"), n_steps = 60, seed_steps = 1:5,
                         record_steps = record_steps)
}

test_that("sample_individuals() draws n individuals per population, or all of a small one", {
  sim <- small_sim()
  ind <- sample_individuals(sim, n = 5)
  counts <- table(paste(ind$site, ind$species))
  expected <- pmin(sim$abundance[sim$abundance > 0], 5)
  expect_equal(sort(as.vector(counts)), sort(as.vector(expected)))
  expect_named(ind, c("site", "species", "individual", "abundance", "env", "optimum",
                      "population_mean", "trait"))
  expect_true(all(ind$abundance >= ind$individual))
  expect_false(is.unsorted(match(ind$site, rownames(sim$abundance))))
})

test_that("sample_individuals() thins individuals binomially with fraction", {
  sim <- small_sim()
  ind <- sample_individuals(sim, fraction = 0.5)
  counts <- table(paste(ind$site, ind$species))
  expect_lt(abs(nrow(ind) / sum(sim$abundance) - 0.5), 0.1)
  expect_true(all(counts <= ind$abundance[match(names(counts),
                                                paste(ind$site, ind$species))]))
})

test_that("population means follow the optimum, the environment and local adaptation", {
  sim <- small_sim()
  none <- sample_individuals(sim, intraspecific_sd = 0)
  expect_identical(none$trait, none$optimum)
  full <- sample_individuals(sim, local_adaptation = 1, intraspecific_sd = 0)
  expect_identical(full$trait, full$env)
  half <- sample_individuals(sim, local_adaptation = 0.5)
  expect_equal(half$population_mean, (half$optimum + half$env) / 2)
  sp <- rownames(sim$traits)
  per_sp <- sample_individuals(sim, local_adaptation = stats::setNames(rep(c(0, 1), 4), sp),
                               intraspecific_sd = 0)
  adapted <- per_sp$species %in% sp[c(2, 4, 6, 8)]
  expect_identical(per_sp$trait[adapted], per_sp$env[adapted])
  expect_identical(per_sp$trait[!adapted], per_sp$optimum[!adapted])
})

test_that("sample_individuals() uses recorded steps and a given environment", {
  sim <- small_sim(record_steps = c(30, 60))
  at30 <- sample_individuals(sim, step = 30, n = 1e6, intraspecific_sd = 0)
  expect_identical(sum(at30$abundance[at30$individual == 1]), sum(sim$history[, , "step30"]))
  expect_error(sample_individuals(sim, step = 31), "not recorded")
  expect_error(sample_individuals(small_sim(), step = 30), "record_steps")
  env <- seq(0, 1, length.out = 12)
  ind <- sample_individuals(sim, env = env, local_adaptation = 1, intraspecific_sd = 0)
  expect_equal(ind$trait, env[match(ind$site, rownames(sim$abundance))])
  expect_error(sample_individuals(sim, env = 1:3), "one number per site")
})

test_that("sample_individuals() checks its arguments", {
  sim <- small_sim()
  expect_error(sample_individuals(sim, local_adaptation = 2), "between 0 and 1")
  expect_error(sample_individuals(sim, intraspecific_sd = -1), "negative")
  expect_error(sample_individuals(sim, population_sd = 1:3), "one per species")
  expect_error(sample_individuals(sim, local_adaptation = c(sp1 = 0.5)), "no value for")
  expect_error(sample_individuals(list()), "simulate_metacommunity")
  expect_error(sample_individuals(sim, local_adaptation = "a"), "must be numbers")
  expect_error(sample_individuals(sim, intraspecific_sd = NA_real_), "must be numbers")
})

test_that("unnamed per-species values follow the order of the species", {
  sim <- small_sim()
  sp <- rownames(sim$traits)
  ind <- sample_individuals(sim, local_adaptation = rep(c(0, 1), 4), intraspecific_sd = 0)
  adapted <- ind$species %in% sp[c(2, 4, 6, 8)]
  expect_identical(ind$trait[adapted], ind$env[adapted])
  expect_identical(ind$trait[!adapted], ind$optimum[!adapted])
})

# a hand-made data set with known variances
toy <- data.frame(site = rep(c("a", "b"), each = 6),
                  species = rep(rep(c("x", "y"), each = 3), 2),
                  trait = c(1, 2, 3, 7, 8, 9, 2, 3, 4, 2, 3, 4))

test_that("tstats() gives the variance ratios of Violle et al. (2012)", {
  res <- tstats(toy, n_perm = 0)
  expect_named(res, c("site", "trait", "n_populations", "T_IP.IC", "T_IC.IR", "T_PC.PR"))
  expect_identical(res$site, c("a", "b"))
  expect_identical(res$n_populations, c(2L, 2L))
  z <- toy$trait
  expect_equal(res$T_IP.IC, c(1 / var(z[1:6]), 1 / var(z[7:12])))
  expect_equal(res$T_IC.IR, c(var(z[1:6]), var(z[7:12])) / var(z))
  means <- c(2, 8, 3, 3)
  expect_equal(res$T_PC.PR, c(var(means[1:2]), var(means[3:4])) / var(means))
})

test_that("tstats() gives NA where a ratio is undefined and handles several traits", {
  one_species <- rbind(toy, data.frame(site = "c", species = "x", trait = c(5, 6)))
  one_species$other <- one_species$trait * 2
  res <- tstats(one_species, traits = c("trait", "other"), n_perm = 0)
  expect_identical(nrow(res), 6L)
  expect_true(is.na(res$T_PC.PR[res$site == "c"][1]))
  expect_identical(res$T_IP.IC[res$trait == "trait"], res$T_IP.IC[res$trait == "other"])
  expect_error(tstats(toy, traits = "height"), "no column height")
  expect_error(tstats(transform(toy, trait = as.character(trait))), "numeric")
})

test_that("tstats() matches cati::Tstats(), also with site names that are prefixes", {
  skip_on_cran() # slow
  skip_if_not_installed("cati")
  sim <- small_sim()
  set.seed(2)
  ind <- sample_individuals(sim, local_adaptation = 0.5, population_sd = 2,
                            intraspecific_sd = 3)
  base <- tstats(ind, n_perm = 0)
  res <- tstats(ind, method = "cati", n_perm = NULL)
  expect_s3_class(res, "Tstats")
  expect_true(any(base$site == "site1"))
  expect_true(any(base$site == "site10"))
  for (stat in c("T_IP.IC", "T_IC.IR", "T_PC.PR")) {
    expect_equal(unname(res$Tstats[[stat]][base$site, 1]), base[[stat]])
  }
  with_null <- tstats(ind, method = "cati", n_perm = 9)
  expect_identical(dim(with_null$Tstats$T_IP.IC_nm)[3], length(unique(ind$site)))
})

test_that("tstats() explains how to get cati", {
  local_mocked_bindings(cati_available = function() FALSE)
  expect_error(tstats(toy, method = "cati"), "install.packages")
})

test_that("local adaptation raises T_IP.IC and lowers T_PC.PR", {
  sim <- small_sim()
  set.seed(3)
  ratios <- function(h) {
    res <- tstats(sample_individuals(sim, local_adaptation = h, intraspecific_sd = 2),
                  n_perm = 0)
    colMeans(res[c("T_IP.IC", "T_IC.IR", "T_PC.PR")], na.rm = TRUE)
  }
  none <- ratios(0)
  strong <- ratios(0.9)
  expect_gt(strong[["T_IP.IC"]], none[["T_IP.IC"]])
  expect_lt(strong[["T_PC.PR"]], none[["T_PC.PR"]])
  expect_lt(strong[["T_IC.IR"]], none[["T_IC.IR"]])
})

test_that("tstats() leaves out missing values trait by trait", {
  with_na <- toy
  with_na$other <- with_na$trait
  with_na$other[1] <- NA
  res <- tstats(with_na, traits = c("trait", "other"), n_perm = 0)
  expect_identical(res$T_IP.IC[res$trait == "other"],
                   tstats(toy[-1, ], n_perm = 0)$T_IP.IC)
})

test_that("tstats() adds effect sizes and p-values from the null models", {
  set.seed(1)
  res <- tstats(toy, n_perm = 49)
  expect_named(res, c("site", "trait", "n_populations", "T_IP.IC", "T_IC.IR", "T_PC.PR",
                      "ses_T_IP.IC", "p_T_IP.IC", "ses_T_IC.IR", "p_T_IC.IR",
                      "ses_T_PC.PR", "p_T_PC.PR"))
  null <- attr(res, "null")
  expect_identical(dim(null), c(49L, 2L, 3L))
  # permuting within a site keeps its variance, and the two species of site a never mix less
  # than observed, so its T_IP.IC is the lowest possible
  expect_true(all(null[, 1, "T_IP.IC"] >= res$T_IP.IC[1] - 1e-12))
  expect_equal(res$p_T_IP.IC[1], (1 + sum(null[, 1, "T_IP.IC"] <= res$T_IP.IC[1])) / 50)
  expect_equal(res$ses_T_IP.IC[1],
               (res$T_IP.IC[1] - mean(null[, 1, "T_IP.IC"])) / sd(null[, 1, "T_IP.IC"]))
  greater <- tstats(toy, n_perm = 49, alternative = "greater")
  expect_true(all(greater$p_T_IP.IC > 0 & greater$p_T_IP.IC <= 1))
  two <- tstats(toy, n_perm = 49, alternative = "two.sided")
  expect_true(all(two$p_T_IP.IC <= 1))
  expect_named(tstats(toy, n_perm = NULL), names(tstats(toy, n_perm = 0)))
  expect_error(tstats(toy, n_perm = -1))
})

test_that("null models of tstats() keep what they should", {
  set.seed(2)
  d <- data.frame(site = rep(c("a", "b", "c"), each = 20),
                  species = rep(rep(c("x", "y"), each = 10), 3))
  d$trait <- rnorm(60, mean = rep(c(0, 10, 20), each = 20) + (d$species == "y") * 3)
  g <- tstats_groups(d$site, d$species, unique(d$site))
  null <- tstats_null(d$trait, g, 30)
  # individuals drawn from the whole region: sites lose their own range, T_IC.IR near 1
  expect_gt(mean(null[, , "T_IC.IR"]), 0.7)
  # population means drawn from the whole region: T_PC.PR near 1 on average
  expect_gt(mean(null[, , "T_PC.PR"], na.rm = TRUE), 0.5)
  # random data: no structure, effect sizes small on average
  d$trait <- rnorm(60)
  res <- tstats(d, n_perm = 99)
  expect_lt(abs(mean(res$ses_T_IP.IC)), 1.5)
  expect_lt(abs(mean(res$ses_T_IC.IR)), 1.5)
})

test_that("regional null models of tstats() permute the whole region at once", {
  set.seed(4)
  d <- data.frame(site = rep(c("a", "b", "c", "d"), c(12, 20, 9, 15)),
                  species = sample(c("x", "y", "z"), 56, replace = TRUE), trait = rnorm(56))
  g <- tstats_groups(d$site, d$species, unique(d$site))
  n_site <- lengths(g$by_site)
  n_pop <- tabulate(g$pop_site, g$n_sites)
  # the sites of a randomisation partition the region, so the sums of squares within sites
  # cannot exceed the total: sum((n_s - 1) T_IC.IR_s) <= n - 1, and the same for the
  # population means permuted among populations
  null <- tstats_null(d$trait, g, 50, null_pc = "populations")
  expect_true(all(null[, , "T_IC.IR"] %*% (n_site - 1) <= 56 - 1 + 1e-8))
  expect_true(all(null[, , "T_PC.PR"] %*% (n_pop - 1) <= g$n_pops - 1 + 1e-8))
  # population means permuted among populations: the null values of a site with as many
  # populations as the region has are all 1 when it is the only site
  one_site <- tstats_groups(rep("a", 56), d$species, "a")
  alone <- tstats_null(d$trait, one_site, 5, null_pc = "populations")
  expect_equal(alone[, 1, "T_PC.PR"], rep(1, 5))
  res <- tstats(d, n_perm = 19, null_pc = "populations")
  expect_identical(res[c("T_IP.IC", "T_IC.IR", "T_PC.PR")],
                   tstats(d, n_perm = 0)[c("T_IP.IC", "T_IC.IR", "T_PC.PR")])
  expect_false(anyNA(res$p_T_PC.PR))
  expect_error(tstats(d, null_pc = "species"))
})

test_that("character displacement pushes co-occurring populations apart", {
  pushed <- displace(c(0, 1), c(10, 10), strength = 2, width = 2)
  expect_lt(pushed[1], 0)
  expect_gt(pushed[2], 1)
  expect_equal(pushed[1] + pushed[2], 1)
  # abundant competitors push harder
  uneven <- displace(c(0, 1), c(1, 99), strength = 2, width = 2)
  expect_lt(uneven[1], pushed[1])
  # the equilibrium satisfies its equation
  mu <- displace(c(0, 1, 5), c(5, 3, 2), strength = 3, width = 2)
  gap <- outer(mu, mu, "-")
  rhs <- c(0, 1, 5) + 3 * as.vector((gap * exp(-gap^2 / 8)) %*% (c(5, 3, 2) / 10))
  expect_equal(mu, rhs, tolerance = 1e-6)
  expect_identical(displace(c(2, 2), c(1, 1), 5, 1), c(2, 2))
  expect_warning(displace(c(0, 1), c(1, 1), 2, 2, max_iter = 1), "did not converge")
})

test_that("sample_individuals() applies character displacement within sites", {
  sim <- small_sim()
  set.seed(4)
  base <- sample_individuals(sim, intraspecific_sd = 0)
  set.seed(4)
  apart <- sample_individuals(sim, intraspecific_sd = 0, displacement = 3)
  spread <- function(ind) {
    pops <- unique(ind[c("site", "population_mean")])
    mean(tapply(pops$population_mean, pops$site, var), na.rm = TRUE)
  }
  expect_gt(spread(apart), spread(base))
  set.seed(4)
  narrow <- sample_individuals(sim, intraspecific_sd = 0, displacement = 3,
                               displacement_width = 0.01)
  expect_equal(narrow$trait, base$trait, tolerance = 1e-6)
  expect_error(sample_individuals(sim, displacement = -1))
  expect_error(sample_individuals(sim, displacement = 1, displacement_width = 0))
  set.seed(5)
  t_none <- tstats(sample_individuals(sim, intraspecific_sd = 2), n_perm = 0)
  set.seed(5)
  t_apart <- tstats(sample_individuals(sim, intraspecific_sd = 2, displacement = 5), n_perm = 0)
  expect_lt(mean(t_apart$T_IP.IC, na.rm = TRUE), mean(t_none$T_IP.IC, na.rm = TRUE))
})

test_that("tstats() stacks the null values of several traits", {
  two <- transform(toy, other = trait^2)
  set.seed(6)
  res <- tstats(two, traits = c("trait", "other"), n_perm = 19)
  expect_identical(nrow(res), 4L)
  expect_identical(dim(attr(res, "null")), c(19L, 4L, 3L))
  expect_false(anyNA(res$p_T_IP.IC))
})

test_that("character displacement leaves sites with a single species alone", {
  sim <- small_sim()
  sim$abundance[1, ] <- 0
  sim$abundance[1, 1] <- 20
  set.seed(7)
  base <- sample_individuals(sim, intraspecific_sd = 0)
  set.seed(7)
  apart <- sample_individuals(sim, intraspecific_sd = 0, displacement = 3)
  first <- rownames(sim$abundance)[1]
  expect_identical(apart$trait[apart$site == first], base$trait[base$site == first])
})

test_that("the species null of T_IP.IC moves populations only within species", {
  sim <- small_sim()
  set.seed(2)
  ind <- sample_individuals(sim, n = 6, intraspecific_sd = 1)
  res <- tstats(ind, n_perm = 20, null_ip = "species", alternative = "two.sided")
  base <- tstats(ind, n_perm = 0)
  expect_identical(res[names(base)], base)
  # when every species occurs at one site, nothing can move and the null equals the observation
  single <- ind
  single$species <- paste(single$site, single$species)
  kept <- tstats(single, n_perm = 5, null_ip = "species")
  expect_identical(attr(kept, "null")[, , "T_IP.IC"],
                   matrix(kept$T_IP.IC, 5, nrow(kept), byrow = TRUE))
  expect_true(all(is.finite(res$ses_T_IP.IC) | is.na(res$ses_T_IP.IC)))
  expect_true(all(res$p_T_IP.IC <= 1, na.rm = TRUE))
  expect_error(tstats(ind, null_ip = "region"))
})

test_that("the species null of T_IP.IC tells convergence from divergence", {
  set.seed(3)
  sim <- simulate_metacommunity(landscape_implicit(15), species_traits(10),
                                competition_matrix(10, "none"), n_steps = 100,
                                seed_steps = 1:5)
  ses <- function(...) {
    ind <- sample_individuals(sim, n = 10, intraspecific_sd = 1, ...)
    mean(tstats(ind, n_perm = 39, null_ip = "species")$ses_T_IP.IC, na.rm = TRUE)
  }
  expect_gt(ses(local_adaptation = 0.9), 2)
  expect_lt(ses(displacement = 10), 0)
})

test_that("group_sum() gives zero to groups without members", {
  expect_identical(group_sum(c(1, 2, 3), c(1, 3, 3), 4), c(1, 0, 5, 0))
  expect_equal(group_mean(c(1, 2, 3), c(1, 3, 3), 3), c(1, NaN, 2.5))
})

test_that("population_shifts() recovers local adaptation and displacement", {
  set.seed(4)
  sim <- simulate_metacommunity(landscape_implicit(15), species_traits(10),
                                competition_matrix(10, "none"), n_steps = 100,
                                seed_steps = 1:5)
  w <- mean(sim$traits$sigma)
  # without displacement the width is not identified, so it is fixed here
  local <- population_shifts(sample_individuals(sim, n = 200, local_adaptation = 0.6,
                                                intraspecific_sd = 0.5), width = w)
  expect_equal(local$local_adaptation, 0.6, tolerance = 0.05)
  expect_lt(abs(local$displacement), 0.5)
  both <- population_shifts(sample_individuals(sim, n = 200, local_adaptation = 0.4,
                                               displacement = 3, intraspecific_sd = 0.5),
                            width = w)
  expect_equal(both$local_adaptation, 0.4, tolerance = 0.1)
  expect_equal(both$displacement, 3, tolerance = 0.2)
  expect_gt(both$r_squared, 0.8)
  expect_identical(attr(both, "profile")$width, w)
  expect_named(both, c("local_adaptation", "displacement", "width", "r_squared",
                       "n_populations", "n_species"))
  free <- population_shifts(sample_individuals(sim, n = 200, local_adaptation = 0.4,
                                               displacement = 3, intraspecific_sd = 0.5))
  expect_identical(nrow(attr(free, "profile")), 22L)
  expect_identical(free$width, attr(free, "profile")$width[which.min(attr(free, "profile")$rss)])
})

test_that("population_shifts() checks its input", {
  sim <- small_sim()
  ind <- sample_individuals(sim, n = 4)
  expect_error(population_shifts(ind[setdiff(names(ind), "env")]), "no column env")
  ind$env <- as.character(ind$env)
  expect_error(population_shifts(ind), "numeric")
  one <- sample_individuals(sim, n = 1)
  expect_error(population_shifts(one), "two populations")
  # with no competitors anywhere, displacement cannot be estimated
  solo <- sample_individuals(sim, n = 5)
  solo$site <- paste(solo$site, solo$species)
  solo$env <- solo$env + rnorm(nrow(solo))[match(solo$site, unique(solo$site))]
  solo$species <- "a"
  expect_true(is.na(population_shifts(solo)$displacement))
})

test_that("tstats() returns NA for a trait without values", {
  sim <- small_sim()
  ind <- sample_individuals(sim, n = 4)
  ind$empty <- NA_real_
  res <- tstats(ind, traits = c("trait", "empty"), n_perm = 0)
  expect_true(all(is.na(res$T_IP.IC[res$trait == "empty"])))
  expect_false(all(is.na(res$T_IP.IC[res$trait == "trait"])))
})

test_that("sample_individuals() draws individuals from the evolutionary state", {
  set.seed(4)
  ls <- landscape_implicit(12)
  tr <- data.frame(optimum = 50, sigma = 30, r_max = 5, row.names = "sp1")
  ev <- evolution_control(genetic_var = 4, env_var = 1, plasticity = 0.5,
                          env = ls$env, traits = tr)
  sim <- simulate_metacommunity(ls, tr, matrix(0.01, dimnames = list("sp1", "sp1")),
                                n_steps = 80, dispersal = 0.01, evolution = ev)
  ind <- sample_individuals(sim, n = 2000, source = "evolution")
  pop <- sim$evolution$genetic + sim$evolution$plastic
  site <- as.integer(factor(ind$site, rownames(sim$abundance)))
  expect_identical(ind$population_mean, unname(pop[cbind(site, 1)]))
  # individuals vary around their population mean with variance G + VE
  expect_gt(nrow(ind), 2000)
  expect_equal(stats::var(ind$trait - ind$population_mean), 5, tolerance = 0.1)
  more <- sample_individuals(sim, n = 2000, source = "evolution", intraspecific_sd = 2)
  expect_equal(stats::var(more$trait - more$population_mean), 9, tolerance = 0.1)
  expect_error(sample_individuals(sim, source = "evolution", local_adaptation = 0.5),
               "must stay 0")
  expect_error(sample_individuals(sim, source = "evolution", step = 10), "not recorded")
  plain <- simulate_metacommunity(ls, tr, matrix(0.01, dimnames = list("sp1", "sp1")),
                                  n_steps = 20)
  expect_error(sample_individuals(plain, source = "evolution"), "needs a simulation")
})

test_that("sample_individuals() takes evolving metacommunities and feeds tstats()", {
  set.seed(5)
  ls <- landscape_grid(5, disp_scale = 0.5)
  anc <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  sim <- simulate_evolving_metacommunity(ls, anc, speciation_control("fission", rate = 0.02),
                                         evolution = evolution_control(genetic_var = 10,
                                                                       env_var = 2),
                                         dispersal = 0.01, extirpation = 0.02, n_steps = 150)
  ev <- sim$evolution
  expect_identical(dim(ev$genetic), dim(sim$abundance))
  expect_identical(is.na(ev$genetic), sim$abundance == 0)
  expect_identical(unname(ev$genetic_var), rep(10, ncol(sim$abundance)))
  ind <- sample_individuals(sim, n = 5, source = "evolution")
  expect_setequal(unique(ind$species), colnames(sim$abundance))
  expect_identical(nrow(ind), sum(pmin(sim$abundance, 5L)))
  ts <- tstats(ind, n_perm = 0)
  expect_true(is.list(ts) || is.data.frame(ts))
})

test_that("the evolutionary state is NULL without evolution and keeps names and lineages", {
  set.seed(6)
  ls <- landscape_grid(5, disp_scale = 0.5)
  anc <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  plain <- simulate_evolving_metacommunity(ls, anc, speciation_control("fission", rate = 0.02),
                                           dispersal = 0.01, n_steps = 60)
  expect_null(plain$evolution)
  expect_error(sample_individuals(plain, source = "evolution"), "needs a simulation")
  # incipient lineages of one good species add their spread to the variance within sites
  set.seed(7)
  sim <- simulate_evolving_metacommunity(
    ls, anc, speciation_control("fission", rate = 0.05, jump_var = 25, completion = 1000),
    evolution = evolution_control(genetic_var = 1), dispersal = 0.05, n_steps = 100)
  w <- sim$evolution$within_var
  several <- table(sim$lineage_species) > 1
  expect_true(any(several))
  expect_true(any(w[, names(several)[several]] > 0, na.rm = TRUE))
  if (!all(several)) expect_true(all(w[, names(several)[!several]] == 0, na.rm = TRUE))
  # columns are matched by name, not position
  mc <- as_metacommunity(sim)
  set.seed(8)
  a <- sample_individuals(mc, n = 3, source = "evolution")
  mc2 <- mc
  mc2$abundance <- mc2$abundance[, rev(colnames(mc2$abundance)), drop = FALSE]
  set.seed(8)
  b <- sample_individuals(mc2, n = 3, source = "evolution")
  key <- function(d) d[order(d$site, d$species, d$individual), c("site", "species",
                                                                   "population_mean")]
  expect_equal(key(a), key(b), ignore_attr = TRUE)
  expect_error(sample_individuals(mc, source = "evolution", env = ls$env), "env")
  expect_identical(unique(a$env[a$site == "site1"]), sim$evolution$environment[1])
})

test_that("evolved_populations() checks the names of the evolutionary state", {
  ab <- matrix(1, 2, 2, dimnames = list(c("s1", "s2"), c("a", "b")))
  ev <- list(genetic = ab, plastic = ab * 0, genetic_var = 1, env_var = c(a = 1, b = 2))
  x <- list(abundance = ab, evolution = ev)
  st <- evolved_populations(x, c("s1", "s2"), c("b", "a"))
  expect_identical(unname(st$var[1, ]), c(3, 2))
  # sites matched by position when the state has other site names
  x2 <- x
  rownames(x2$evolution$genetic) <- rownames(x2$evolution$plastic) <- c("p", "q")
  expect_identical(dim(evolved_populations(x2, c("s1", "s2"), "a")$mean), c(2L, 1L))
  expect_error(evolved_populations(x2, c("s1", "s2", "s3"), "a"), "does not match")
  expect_error(evolved_populations(x, "s1", "z"), "lacks")
  x3 <- x
  x3$evolution$genetic <- unname(ab)
  expect_error(evolved_populations(x3, "s1", "a"), "no site or species names")
  set.seed(4)
  ls <- landscape_implicit(6)
  tr <- data.frame(optimum = 50, sigma = 30, r_max = 5, row.names = "sp1")
  sim <- simulate_metacommunity(ls, tr, matrix(0.01, dimnames = list("sp1", "sp1")),
                                n_steps = 20, evolution = evolution_control(1, env = ls$env,
                                                                            traits = tr))
  expect_error(sample_individuals(sim, source = "evolution", intraspecific_sd = -1),
               "negative")
})

test_that("sample_individuals() samples several dates with a session error", {
  set.seed(4)
  ls <- landscape_implicit(12)
  tr <- data.frame(optimum = 50, sigma = 30, r_max = 5, row.names = "sp1")
  envt <- env_over_time(ls$env, 80)
  ev <- evolution_control(genetic_var = 4, env_var = 1, plasticity = 0.5)
  sim <- simulate_metacommunity(ls, tr, matrix(0.01, dimnames = list("sp1", "sp1")),
                                n_steps = 80, dispersal = 0.01, evolution = ev,
                                env_time = envt, record_steps = c(40, 60, 80))
  expect_equal(sim$evolution$environment_history[, "step60"], envt[, 60],
               ignore_attr = TRUE)
  d <- sample_individuals(sim, n = 50, step = c(40, 60, 80), source = "evolution")
  expect_identical(names(d)[1], "step")
  expect_setequal(unique(d$step), c(40, 60, 80))
  # each date is drawn from the genetic means and plastic part of its step
  at40 <- d[d$step == 40, ]
  z <- sim$evolution$history[, 1, "step40"]
  expected <- z + 0.5 * (envt[, 40] - sim$evolution$reference)
  expect_identical(at40$population_mean, unname(expected[at40$site]))

  site40 <- match(at40$site, rownames(sim$abundance))
  expect_identical(at40$env, envt[site40, 40])
  # the last step equals the default
  set.seed(9)
  a <- sample_individuals(sim, n = 3, step = 80, source = "evolution")
  set.seed(9)
  b <- sample_individuals(sim, n = 3, source = "evolution")
  expect_identical(a$population_mean, b$population_mean)
  # a session error shifts every individual of a date by the same amount
  set.seed(2)
  plain <- sample_individuals(sim, n = 50, step = c(40, 80), source = "evolution")
  set.seed(2)
  shifted <- sample_individuals(sim, n = 50, step = c(40, 80), source = "evolution",
                                session_sd = 10)
  shift <- tapply(shifted$trait - shifted$population_mean, shifted$step, mean) -
    tapply(plain$trait - plain$population_mean, plain$step, mean)
  expect_gt(max(abs(shift)), 1)
  expect_identical(shifted$population_mean, plain$population_mean)
  # traits as the source, with the environment of each date
  e2 <- sample_individuals(sim, n = 5, step = c(40, 80), env = envt[, c(40, 80)])
  expect_identical(e2$env[e2$step == 80],
                   envt[match(e2$site[e2$step == 80], rownames(sim$abundance)), 80])
  expect_error(sample_individuals(sim, step = c(40, 80), env = envt[, 1:3]), "one column")
  expect_error(sample_individuals(sim, step = 10, source = "evolution"), "not recorded")
  expect_error(sample_individuals(sim, source = "evolution", env = ls$env), "env")
  # a session error alone, on one date, keeps the columns
  one <- sample_individuals(sim, n = 2, session_sd = 1)
  expect_false("step" %in% names(one))
})

test_that("evolving metacommunities keep the evolutionary state at recorded steps", {
  set.seed(5)
  ls <- landscape_grid(5, disp_scale = 0.5)
  anc <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  es <- simulate_evolving_metacommunity(
    ls, anc, speciation_control("fission", rate = 0.03, completion = 40),
    evolution = evolution_control(genetic_var = 10, env_var = 2), dispersal = 0.01,
    extirpation = 0.02, n_steps = 150, record_steps = c(100, 150))
  h <- es$evolution$history
  expect_identical(dim(h), c(25L, ncol(es$abundance), 2L))
  # the last record is the final state
  expect_identical(h[, , "step150"], es$evolution$genetic)
  expect_identical(es$evolution$within_history[, , "step150"], es$evolution$within_var)
  # absent populations have no genetic mean
  expect_identical(is.na(h[, , "step100"]), es$history[, , "step100"] == 0)
  d <- sample_individuals(es, n = 3, step = c(100, 150), source = "evolution")
  expect_setequal(unique(d$step), c(100, 150))
})

test_that("dates share the deviations of populations and draw sessions apart", {
  set.seed(6)
  ls <- landscape_implicit(10)
  tr <- data.frame(optimum = 50, sigma = 30, r_max = 5, row.names = "sp1")
  sim <- simulate_metacommunity(ls, tr, matrix(0.01, dimnames = list("sp1", "sp1")),
                                n_steps = 60, record_steps = c(50, 60))
  set.seed(1)
  a <- sample_individuals(sim, n = 3, step = c(50, 60), population_sd = 5)
  key <- function(d) tapply(d$population_mean, d$site, unique)
  expect_identical(key(a[a$step == 50, ]), key(a[a$step == 60, ]))
  set.seed(1)
  b <- sample_individuals(sim, n = 3, step = c(50, 60), population_sd = 5, session_sd = 3)
  expect_identical(b$population_mean, a$population_mean)
  shift <- tapply(b$trait - a$trait, b$step, stats::sd)
  expect_true(all(shift < 1e-10))
  # an environment as a one-column matrix, and the last step without a record
  e1 <- sample_individuals(sim, n = 2, step = 60, env = matrix(ls$env))
  expect_identical(nrow(e1), sum(pmin(sim$history[, , "step60"], 2L)))
  evo <- simulate_metacommunity(ls, tr, matrix(0.01, dimnames = list("sp1", "sp1")),
                                n_steps = 30, evolution = evolution_control(1))
  set.seed(2)
  last <- sample_individuals(evo, n = 2, step = 30, source = "evolution")
  set.seed(2)
  expect_identical(last, sample_individuals(evo, n = 2, source = "evolution"))
  expect_identical(step_label(1e5), "step100000")
})

test_that("evolved_at() refuses steps without a record of the evolutionary state", {
  ev <- list(history = NULL, environment_history = NULL)
  expect_error(evolved_at(ev, 5), "not recorded at step 5")
  ev <- list(history = array(0, c(2, 1, 1), list(NULL, "sp1", "step10")),
             environment_history = NULL)
  expect_error(evolved_at(ev, 10), "record_steps")
})

test_that("visits share populations and sessions can be visits to a site", {
  set.seed(6)
  ls <- landscape_implicit(30)
  tr <- data.frame(optimum = c(40, 60), sigma = 30, r_max = 5, row.names = c("sp1", "sp2"))
  sim <- simulate_metacommunity(ls, tr, matrix(0.01, 2, 2, dimnames = list(rownames(tr),
                                                                           rownames(tr))),
                                n_steps = 60, record_steps = c(50, 60))
  set.seed(1)
  v <- sample_individuals(sim, n = 4, visits = 3, population_sd = 5, intraspecific_sd = 0,
                          session = "visit", session_sd = 2)
  expect_true("visit" %in% names(v))
  expect_false("step" %in% names(v))
  expect_setequal(unique(v$visit), 1:3)
  # the visits of a site share the population means
  means <- tapply(v$population_mean, paste(v$site, v$species), function(m) length(unique(m)))
  expect_true(all(means == 1))
  # without variation within populations, every species of a visit is shifted alike, and the
  # shifts recover session_sd
  dev <- v$trait - v$population_mean
  session <- paste(v$site, v$visit)
  expect_true(all(tapply(dev, session, function(d) diff(range(d))) < 1e-10))
  set.seed(2)
  many <- sample_individuals(sim, n = 1, visits = 20, intraspecific_sd = 0,
                             session = "visit", session_sd = 2)
  shifts <- tapply(many$trait - many$population_mean, paste(many$site, many$visit), mean)
  expect_equal(stats::sd(shifts), 2, tolerance = 0.1)
  # visits on several dates, and a single visit with sessions by site
  both <- sample_individuals(sim, n = 2, step = c(50, 60), visits = 2, session = "visit",
                             session_sd = 1)
  expect_true(all(c("step", "visit") %in% names(both)))
  set.seed(3)
  by_site <- sample_individuals(sim, n = 3, intraspecific_sd = 0, session = "visit",
                                session_sd = 1)
  site_dev <- tapply(by_site$trait - by_site$population_mean, by_site$site,
                     function(d) diff(range(d)))
  expect_true(all(site_dev < 1e-10))
  expect_gt(stats::sd(tapply(by_site$trait - by_site$population_mean, by_site$site, mean)), 0)
  expect_error(sample_individuals(sim, step = c(60, 60)), "use `visits`")
  expect_error(sample_individuals(sim, visits = 0))
})

test_that("session shifts leave empty samples and zero errors alone", {
  empty <- data.frame(site = character(0), trait = numeric(0))
  expect_identical(session_shift(empty, 1, 1), empty)
  one <- data.frame(site = c("a", "a", "b"), trait = c(1, 2, 3))
  expect_identical(session_shift(one, 0, one$site), one)
  set.seed(1)
  moved <- session_shift(one, 1, one$site)
  expect_equal(diff(moved$trait[1:2]), 1)
})
