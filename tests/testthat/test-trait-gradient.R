# rOpenSci statistical standards tested in this file (see the srr tags in R/)
#' @srrstats {G5.4} Tested in this file, as described in R/srr-stats-general.R.
#' @srrstats {RE3.0} Tested in this file, as described in R/srr-stats-regression.R.
NULL

toy <- data.frame(site = c("A", "A", "B", "B", "B", "C"),
                  species = c("s1", "s2", "s1", "s3", "s2", "s3"),
                  trait = c(1, 3, 2, 6, 4, 8), abundance = c(1, 1, 2, 1, 1, 1))

tg_sim <- function(seed = 1, n_tips = 20, n_sites = 15, lambda = 1) {
  set.seed(seed)
  skip_if_not_installed("treeshapesim")
  tree <- treeshapesim::sim_tree_shape(n_tips)
  sim <- simulate_metacommunity(landscape_implicit(n_sites), species_traits(tree, lambda = lambda),
                                competition_matrix(tree, "none"), n_steps = 100,
                                seed_steps = 1:5)
  list(tree = tree, ind = sample_individuals(sim, n = 3, local_adaptation = 0.5,
                                             intraspecific_sd = 1))
}

test_that("beta and alpha match the values computed by hand", {
  loo <- trait_gradient(toy)
  s <- loo$species
  expect_equal(s$beta, c(4, 2.5, 3))
  expect_equal(s$mean, c(1.5, 3.5, 7))
  expect_identical(s$alpha, s$mean - s$beta)
  expect_identical(s$n_alone, c(0L, 0L, 1L))
  expect_identical(s$breadth, c(2, 3, 0))
  expect_identical(loo$sites$mean, c(2, 4, 8))
  original <- trait_gradient(toy, leave_one_out = FALSE)$species
  expect_identical(original$beta, c(3, 3, 6))
  weighted <- trait_gradient(toy, abundance = "abundance", leave_one_out = FALSE)
  expect_equal(weighted$sites$mean, c(2, 3.5, 8))
  expect_equal(weighted$species$beta[1], 3)
  expect_equal(weighted$species$mean[1], 5 / 3)
  mixed <- trait_gradient(toy, abundance = "abundance", species_weights = "occurrence",
                          leave_one_out = FALSE)
  expect_equal(mixed$species$beta[1], (2 + 3.5) / 2)
})

test_that("individuals are averaged and unmeasured populations get the species mean", {
  ind <- rbind(toy, data.frame(site = "A", species = "s1", trait = 3, abundance = 1))
  s <- trait_gradient(ind)$species
  expect_equal(s$mean[1], (2 + 2) / 2)
  gap <- toy
  gap$trait[3] <- NA
  tg <- trait_gradient(gap)
  expect_identical(tg$populations$trait[3], 1)
  expect_false(tg$populations$measured[3])
  # slopes use measured values only and need min_slope sites
  expect_true(all(is.na(tg$species$slope)))
  line <- data.frame(site = rep(letters[1:4], each = 2), species = rep(c("x", "y"), 4),
                     trait = c(1, 0, 2, 1, 3, 2, 4, 3))
  fit <- trait_gradient(line, min_slope = 3)$species
  expect_identical(fit$slope, c(1, 1))
  expect_identical(fit$slope_se, c(0, 0))
  expect_true(is.na(trait_gradient(line, min_slope = 5)$species$slope[1]))
})

test_that("the input is checked", {
  expect_error(trait_gradient(as.matrix(toy)), "data frame")
  expect_error(trait_gradient(toy, trait = "z"), "no column z")
  expect_error(trait_gradient(transform(toy, trait = as.character(trait))), "numeric")
  expect_error(trait_gradient(toy, site_weights = "abundance"), "need the column")
  bad <- rbind(toy, data.frame(site = "A", species = "s1", trait = 3, abundance = 9))
  expect_error(trait_gradient(bad, abundance = "abundance"), "one value per population")
  expect_error(trait_gradient(transform(toy, abundance = -1), abundance = "abundance"),
               "0 or more")
  expect_error(trait_gradient(transform(toy, trait = NA_real_)), "no values")
  none <- toy
  none$trait[none$species == "s2"] <- NA
  expect_error(trait_gradient(none), "without any trait value: s2")
  expect_error(trait_gradient(toy[toy$site == "B", ]), "two sites")
  expect_error(trait_gradient(toy, leave_one_out = NA))
  expect_error(trait_gradient(toy, min_slope = 1), "`min_slope`")
  zero <- transform(toy, abundance = c(0, 1, 2, 1, 1, 1))
  expect_identical(trait_gradient(zero, abundance = "abundance")$species$n_sites, c(1L, 2L, 2L))
})

test_that("the original analysis is the leave_one_out = FALSE case", {
  d <- tg_sim()
  loo <- trait_gradient(d$ind, abundance = "abundance")
  orig <- trait_gradient(d$ind, abundance = "abundance", leave_one_out = FALSE)
  expect_identical(loo$species$mean, orig$species$mean)
  # with the focal species in the site means, the abundance-weighted mean of beta over the
  # populations equals that of the species means
  p <- orig$populations
  w <- p$weight
  b <- orig$species$beta[match(p$species, orig$species$species)]
  m <- orig$species$mean[match(p$species, orig$species$species)]
  expect_equal(sum(w * b), sum(w * m))
  expect_output(print(loo), "without the focal species")
  expect_output(print(orig), "with the focal species")
  expect_identical(as.data.frame(loo), loo$species)
})

test_that("trait_gradient_weights() compares the four choices", {
  d <- tg_sim()
  w <- trait_gradient_weights(d$ind, abundance = "abundance")
  expect_named(w, c("beta", "alpha", "correlation"))
  expect_identical(ncol(w$beta), 5L)
  expect_identical(w$correlation$beta[1], 1)
  expect_equal(w$beta[["abundance/abundance"]],
               trait_gradient(d$ind, abundance = "abundance")$species$beta)
  expect_error(trait_gradient_weights(d$ind), "needs the column")
})

test_that("the curveball keeps the richness of sites and the frequency of species", {
  set.seed(2)
  d <- tg_sim()
  x <- tg_records(trait_gradient(d$ind, abundance = "abundance"))
  moved <- curveball_sites(x$site, x$species, 500)
  expect_identical(as.vector(table(moved)[sort(unique(x$site))]),
                   as.vector(table(x$site)[sort(unique(x$site))]))
  expect_false(anyDuplicated(paste(moved, x$species)) > 0)
  expect_false(identical(moved, x$site))
  expect_identical(curveball_sites(x$site, x$species, 0), x$site)
  expect_identical(curveball_sites(rep("a", 3), c("p", "q", "r"), 5), rep("a", 3))
  # sites with the same species cannot trade
  expect_identical(curveball_sites(c("a", "b"), c("p", "p"), 5), c("a", "b"))
})

test_that("trait_gradient_test() returns the statistics and species tests", {
  d <- tg_sim()
  tg <- trait_gradient(d$ind, abundance = "abundance")
  set.seed(3)
  k <- nrow(tg$species)
  res <- trait_gradient_test(tg, n_null = 19)
  expect_s3_class(res, "mc_trait_gradient_test")
  expect_identical(res$settings$null, "species")
  expect_null(res$settings$thin)
  expect_identical(res$statistics$statistic, c("cor_beta_alpha", "var_beta", "var_alpha"))
  expect_named(res$species, c("species", "beta", "ses_beta", "p_beta", "alpha", "ses_alpha",
                              "p_alpha"))
  expect_identical(dim(res$null), c(19L, 3L + 2L * k))
  expect_true(all(res$statistics$p > 0 & res$statistics$p <= 1))
  expect_output(print(res), "species")
  cb <- trait_gradient_test(tg, n_null = 9, null = "curveball", burn_in = 50, thin = 5)
  expect_named(cb$species, c("species", "beta", "ses_beta", "p_beta"))
  expect_identical(dim(cb$null), c(9L, 3L + k))
  expect_identical(trait_gradient_test(tg, n_null = 2, null = "curveball")$settings$thin,
                   5 * nrow(tg$sites))
  perm <- trait_gradient_test(tg, n_null = 9, null = "permute")
  expect_identical(perm$settings$null, "permute")
  expect_error(trait_gradient_test(tg, n_null = 2, null = "curveball", thin = 0), "`thin`")
  expect_error(trait_gradient_test(list()), "come from trait_gradient")
  expect_error(trait_gradient_test(tg, n_null = 0), "`n_null`")
})

test_that("the GLS with known error matches nlme and reduces to BM", {
  skip_if_not_installed("nlme")
  d <- tg_sim(n_tips = 25, n_sites = 20)
  tg <- trait_gradient(d$ind, abundance = "abundance")
  set.seed(4)
  ph <- trait_gradient_phylo(tg, d$tree, n_boot = 29)
  dat <- ph$data
  parts <- tg_tree_parts(ph$tree, dat$species)
  bm <- gls_known_error(dat$beta, rep(0, nrow(dat)), parts, "BM")
  ref <- nlme::gls(beta ~ 1, data = dat, method = "REML",
                   correlation = ape::corBrownian(1, ph$tree, form = ~species))
  expect_equal(bm$loglik, as.numeric(stats::logLik(ref)), tolerance = 1e-6)
  expect_equal(bm$mu, unname(stats::coef(ref)), tolerance = 1e-6)
  white <- gls_known_error(dat$beta, rep(0, nrow(dat)), parts, "white")
  expect_equal(white$mu, mean(dat$beta), tolerance = 1e-6)
  expect_equal(white$sigma2, stats::var(dat$beta), tolerance = 1e-4)
  # error makes the phylogenetic variance smaller
  noisy <- gls_known_error(dat$beta, rep(stats::var(dat$beta) / 2, nrow(dat)), parts, "white")
  expect_lt(noisy$sigma2, white$sigma2)
  ou <- gls_known_error(dat$beta, rep(0, nrow(dat)), parts, "OU")
  expect_gte(ou$loglik, bm$loglik - 0.01)
})

test_that("trait_gradient_phylo() fits the models and checks its input", {
  d <- tg_sim(n_tips = 25, n_sites = 20)
  tg <- trait_gradient(d$ind, abundance = "abundance")
  set.seed(5)
  ph <- trait_gradient_phylo(tg, d$tree, responses = c("beta", "alpha"), n_boot = 19)
  expect_s3_class(ph, "mc_trait_gradient_phylo")
  expect_identical(nrow(ph$models), 6L)
  expect_identical(as.vector(tapply(ph$models$delta_aic, ph$models$response, min)), c(0, 0))
  expect_true(all(ph$data$se_beta >= 0))
  expect_true(all(ph$data$n_sites >= 3))
  expect_setequal(ph$tree$tip.label, ph$data$species)
  expect_output(print(ph), "species")
  expect_error(trait_gradient_phylo(list(), d$tree), "come from trait_gradient")
  expect_error(trait_gradient_phylo(tg, "x"), "`tree`")
  expect_error(trait_gradient_phylo(tg, d$tree, min_sites = 1000), "fewer than 4 species")
  se <- tg_boot_se(trait_gradient(toy), 9)
  expect_true(is.na(se["s3", "beta"]))
})

test_that("plots of the trait-gradient analysis", {
  skip_if_not_installed("ggplot2", "3.5.0")
  d <- tg_sim()
  tg <- trait_gradient(d$ind, abundance = "abundance")
  expect_ggplot(plot(tg))
  expect_ggplot(plot(trait_gradient(d$ind, leave_one_out = FALSE)))
  expect_ggplot(plot(tg, type = "beta_alpha", species_labels = TRUE))
  expect_ggplot(plot(trait_gradient_test(tg, n_null = 9, burn_in = 10, thin = 2)))
  expect_error(plot(tg, colour = c("red", "blue")))
})

test_that("the null models start from the observed values with every choice of weights", {
  ab <- transform(toy, abundance = c(5, 1, 2, 1, 1, 1))
  for (sw in c("abundance", "occurrence")) for (pw in c("abundance", "occurrence")) {
    for (loo in c(TRUE, FALSE)) {
      tg <- trait_gradient(ab, abundance = "abundance", site_weights = sw, species_weights = pw,
                           leave_one_out = loo)
      again <- tg_compute(tg_records(tg), tg$settings, slopes = FALSE)
      expect_identical(tg_null_stats(again), tg_null_stats(tg))
    }
  }
})

test_that("n_alone counts sites with one species with or without leave-one-out", {
  lonely <- rbind(toy, data.frame(site = c("D", "E"), species = "s4", trait = c(7, 8),
                                  abundance = 1))
  loo <- trait_gradient(lonely)$species
  orig <- trait_gradient(lonely, leave_one_out = FALSE)$species
  expect_identical(loo$n_alone, orig$n_alone)
  expect_identical(orig$n_alone[4], 2L)
  expect_true(is.na(loo$beta[4]))
  expect_identical(orig$beta[4], orig$mean[4])
})

test_that("the species null exchanges species means and keeps the communities", {
  d <- tg_sim()
  tg <- trait_gradient(d$ind, abundance = "abundance")
  set.seed(6)
  res <- trait_gradient_test(tg, n_null = 49)
  # a test of the variance of beta under the species null is not trivially significant
  expect_true(all(is.finite(res$statistics$ses)))
  expect_identical(nrow(res$species), nrow(tg$species))
})

test_that("trait_gradient_phylo() marks OU fits at a bound and stops on constant values", {
  d <- tg_sim(n_tips = 25, n_sites = 20)
  tg <- trait_gradient(d$ind, abundance = "abundance")
  set.seed(7)
  ph <- trait_gradient_phylo(tg, d$tree, responses = "beta", n_boot = 19)
  ou <- ph$models[ph$models$model == "OU", ]
  expect_type(ou$at_bound, "logical")
  expect_identical(is.na(ou$half_life), ou$at_bound)
  flat <- tg
  flat$species$beta <- 1
  expect_error(trait_gradient_phylo(flat, d$tree, responses = "beta", n_boot = 5),
               "does not vary")
})

test_that("phylogenetic permutations follow Lapointe & Garland (2001)", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1.5,d:1.5):0.5,e:2);")
  sp <- c("a", "b", "c", "d", "e")
  P <- phylo_transition(ape::vcv(tree)[sp, sp], 1.5)
  expect_equal(unname(rowSums(P)), rep(1, 5))
  expect_true(all(P > 0))
  expect_true(all(apply(P, 1, which.max) == 1:5))
  # an isolated species keeps its value more often than one with a close relative
  expect_gt(P["e", "e"], P["a", "a"])
  # k = 1: the most distant pairs get probability 0
  expect_identical(min(phylo_transition(ape::vcv(tree)[sp, sp], 1)), 0)
  set.seed(4)
  v <- phylogenetic_permutation(1:5, P)
  expect_setequal(v, 1:5)
  # with k = 1 every species can still be placed
  P1 <- phylo_transition(ape::vcv(tree)[sp, sp], 1)
  for (i in 1:50) expect_setequal(phylogenetic_permutation(1:5, P1), 1:5)
  star <- ape::read.tree(text = "(a:0,b:0);")
  expect_error(phylo_transition(ape::vcv(star), 1.1), "distance 0")
})

test_that("trait_gradient_test() runs the phylogenetic and Brownian nulls", {
  d <- tg_sim()
  tg <- trait_gradient(d$ind, abundance = "abundance")
  set.seed(8)
  ph <- trait_gradient_test(tg, n_null = 19, null = "phylo", tree = d$tree)
  expect_equal(ph$settings$phylo_k, 1.1)
  expect_true("ses_alpha" %in% names(ph$species))
  bm <- trait_gradient_test(tg, n_null = 19, null = "bm", tree = d$tree)
  expect_null(bm$settings$burn_in)
  expect_true(all(is.finite(bm$statistics$ses)))
  expect_null(trait_gradient_test(tg, n_null = 2)$settings$phylo_k)
  expect_error(trait_gradient_test(tg, n_null = 2, null = "phylo"), "needs `tree`")
  expect_error(trait_gradient_test(tg, n_null = 2, null = "phylo", tree = d$tree, phylo_k = 0.5),
               "`phylo_k`")
  expect_error(trait_gradient_test(tg, n_null = 2, null = "bm",
                                   tree = ape::drop.tip(d$tree, tg$species$species[1])),
               "not in `tree`")
  flat <- tg
  flat$species$mean <- 5
  expect_error(trait_gradient_test(flat, n_null = 2, null = "bm", tree = d$tree), "do not vary")
  twin <- d$tree
  twin <- ape::keep.tip(twin, tg$species$species)
  twin$edge.length[twin$edge[, 2] <= ape::Ntip(twin)] <- 0 # sister tips coincide
  expect_error(suppressWarnings(trait_gradient_test(tg, n_null = 2, null = "bm", tree = twin)),
               "singular|distance 0")
})

test_that("trait_gradient_phylo() reports OU fits that did not converge", {
  d <- tg_sim(n_tips = 25, n_sites = 20)
  tg <- trait_gradient(d$ind, abundance = "abundance")
  set.seed(5)
  local_mocked_bindings(ou_optim = function(par, fn, lower, upper) {
    list(par = par, value = fn(par), convergence = 1L)
  })
  ph <- expect_warning_value(trait_gradient_phylo(tg, d$tree, responses = "beta", n_boot = 9),
                             "did not converge for beta ~ OU")
  expect_identical(ph$models$converged, c(TRUE, TRUE, FALSE))
})

test_that("coef() and nobs() read the trait-gradient results", {
  d <- tg_sim(n_tips = 25, n_sites = 20)
  tg <- trait_gradient(d$ind, abundance = "abundance")
  b <- coef(tg)
  expect_identical(colnames(b), c("beta", "alpha", "intercept", "slope"))
  expect_identical(rownames(b), tg$species$species)
  expect_identical(unname(b[, "beta"]), tg$species$beta)
  expect_identical(nobs(tg), nrow(tg$populations))
  set.seed(5)
  ph <- trait_gradient_phylo(tg, d$tree, n_boot = 9)
  p <- coef(ph)
  expect_identical(colnames(p), c("mu", "sigma2", "a"))
  expect_identical(rownames(p), paste(ph$models$response, ph$models$model, sep = ":"))
  expect_identical(nobs(ph), nrow(ph$data))
})

test_that("plot() of trait_gradient_phylo() draws the Akaike weights", {
  skip_if_not_installed("ggplot2", "3.5.0")
  d <- tg_sim(n_tips = 15, n_sites = 12)
  tg <- trait_gradient(d$ind, abundance = "abundance")
  set.seed(6)
  ph <- trait_gradient_phylo(tg, d$tree, responses = c("beta", "alpha"), n_boot = 9)
  p <- plot(ph)
  expect_s3_class(p, "ggplot")
  heights <- ggplot2::ggplot_build(p)$data[[1]]$y
  expect_length(heights, nrow(ph$models))
  expect_equal(sum(heights), 2)
})
