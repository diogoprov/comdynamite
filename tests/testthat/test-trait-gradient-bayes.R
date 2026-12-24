# rOpenSci statistical standards tested in this file (see the srr tags in R/)
#' @srrstats {BS1.5, BS2.1a, BS2.5, BS2.13, BS2.14, BS2.15, BS3.1, BS6.0, BS6.1, BS7.4,
#'   BS7.4a} Tested in this file, as described in R/srr-stats-bayesian.R.
NULL

tgb_sim <- function(weights = "occurrence") {
  set.seed(1)
  skip_if_not_installed("treeshapesim")
  tree <- treeshapesim::sim_tree_shape(12)
  sim <- simulate_metacommunity(landscape_implicit(10), species_traits(tree, lambda = 1),
                                competition_matrix(tree, "none"), n_steps = 100,
                                seed_steps = 1:5)
  ind <- sample_individuals(sim, n = 3, intraspecific_sd = 1)
  list(tree = tree, tg = trait_gradient(ind, abundance = "abundance",
                                        species_weights = weights))
}

# posterior draws with the variables the Stan model gives back
fake_draws <- function(n_species, n = 200) {
  set.seed(9)
  d <- data.frame(lambda_beta = runif(n, 0.7, 0.9), lambda_alpha = 0.5, lambda_mean = 0.3,
                  cor_phylo_beta_mean = 0.6, cor_phylo_beta_alpha = -0.2,
                  var_phylo_beta = 4, var_species_beta = 1, var_phylo_alpha = 2,
                  var_species_alpha = 2, var_phylo_mean = 3, var_species_mean = 1)
  for (i in seq_len(n_species)) {
    d[[paste0("beta[", i, "]")]] <- i
    d[[paste0("mean_trait[", i, "]")]] <- i + 1
    d[[paste0("alpha[", i, "]")]] <- 1
  }
  d
}

test_that("the data of the model are standardised and indexed by species", {
  d <- tgb_sim()
  m <- tg_bayes_data(d$tg, d$tree)
  sd <- m$stan_data
  expect_true(all(sd$w_t == 1)) # occurrence weights
  expect_equal(mean(sd$y_t), 0, tolerance = 1e-12)
  expect_equal(stats::sd(sd$y_t), 1, tolerance = 1e-12)
  expect_identical(sd$N_t, sum(m$data$measured))
  expect_identical(sd$N_p, sum(!is.na(m$data$site_mean)))
  expect_identical(m$species[sd$sp_t], m$data$species[m$data$measured])
  expect_equal(sd$L_A %*% t(sd$L_A), m$A, ignore_attr = TRUE)
  expect_identical(unname(diag(m$A)), rep(1, nrow(m$A)))
  expect_equal(as.vector(sd$scale * sd$y_t + sd$center), m$data$trait[m$data$measured])
  expect_identical(m$kish, 1)
  pruned <- ape::drop.tip(d$tree, m$species[1])
  expect_message(tg_bayes_data(d$tg, pruned), "left out")
  expect_error(tg_bayes_data(d$tg, ape::keep.tip(d$tree, m$species[1:3])), "fewer than 4")
  expect_warning(tg_bayes_data(d$tg, d$tree, ou_alpha = 1e4), "cannot be told apart")
  expect_lt(tg_bayes_data(tgb_sim("abundance")$tg, d$tree)$kish, 1)
  flat <- d$tg
  flat$populations$trait <- 3
  expect_error(tg_bayes_data(flat, d$tree), "does not vary")
})

test_that("a singular correlation matrix is refused", {
  d <- tgb_sim()
  twin <- ape::keep.tip(d$tree, unique(d$tg$populations$species))
  twin$edge.length[twin$edge[, 2] <= ape::Ntip(twin)] <- 0
  expect_error(tg_bayes_data(d$tg, twin), "singular")
})

test_that("the OU matrix tends to Brownian motion and shrinks distant correlations", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1.5,d:1.5):0.5);")
  sp <- c("a", "b", "c", "d")
  bm <- phylo_correlation(tree, sp)
  expect_equal(bm, stats::cov2cor(ape::vcv(tree)[sp, sp]))
  expect_equal(phylo_correlation(tree, sp, 1e-6), bm, tolerance = 1e-5)
  strong <- phylo_correlation(tree, sp, 3)
  expect_lt(strong["a", "b"], bm["a", "b"])
  expect_identical(unname(diag(strong)), rep(1, 4))
  expect_error(phylo_correlation(tree, sp, -1), "`ou_alpha`")
  expect_error(phylo_correlation(tree, sp, c(1, 2)), "`ou_alpha`")
})

test_that("the summary reads lambda, variances and species values from the draws", {
  sp <- c("x", "y", "z", "w")
  s <- tg_bayes_summary(fake_draws(4), sp)
  expect_identical(s$signal$quantity, c("lambda_beta", "lambda_alpha", "lambda_mean",
                                        "cor_phylo_beta_mean", "cor_phylo_beta_alpha"))
  expect_equal(s$signal$estimate[2:5], c(0.5, 0.3, 0.6, -0.2))
  expect_gt(s$signal$lower[1], 0.7)
  expect_identical(s$variances$component, c("phylo_beta", "species_beta", "phylo_alpha",
                                            "species_alpha", "phylo_mean", "species_mean"))
  expect_identical(s$variances$estimate[1], 4)
  expect_equal(s$species$beta, 1:4)
  expect_equal(s$species$mean, 2:5)
  expect_identical(s$species$alpha, rep(1, 4))
  expect_error(tg_bayes_summary(fake_draws(4)[, -2], sp), "no parameter")
  alone <- tg_bayes_summary(fake_draws(4), sp, no_beta = "y")
  expect_true(all(is.na(alone$species[2, 2:7])))
  expect_false(anyNA(alone$species[2, 8:10]))
  expect_false(anyNA(alone$species$beta[-2]))
})

test_that("diagnostics flag poor convergence and divergences", {
  expect_true(tg_diagnostics_table(1.005, 900, 800, 0)$ok)
  expect_false(tg_diagnostics_table(1.02, 900, 800, 0)$ok)
  expect_false(tg_diagnostics_table(1.005, 300, 800, 0)$ok)
  expect_false(tg_diagnostics_table(1.005, 900, 800, 3)$ok)
  expect_false(tg_diagnostics_table(1.005, 900, 800, 0, treedepth = 12)$ok)
  expect_equal(tg_diagnostics_table(1.005, 900, 800, 0, treedepth = 12)$max_treedepth, 12L)
  skip_if_not_installed("posterior")
  set.seed(3)
  arr <- array(rnorm(1000 * 4 * 2), c(1000, 4, 2),
               dimnames = list(NULL, NULL, c("lambda[1]", "lp__")))
  draws <- posterior::as_draws_array(arr)
  expect_true(tg_diagnostics_from(draws, 0)$ok)
  expect_identical(tg_diagnostics_from(draws, 2)$divergent, 2L)
  expect_false(tg_diagnostics_from(draws, 0, treedepth = 5)$ok)
  arr[, 1:2, 1] <- arr[, 1:2, 1] + 3 # two chains elsewhere
  expect_gt(tg_diagnostics_from(posterior::as_draws_array(arr), 0)$max_rhat, 1.1)
})

test_that("trait_gradient_bayes() samples and builds the result", {
  skip_on_cran()
  skip_if_not_installed("posterior")
  d <- tgb_sim()
  n_sp <- length(tg_bayes_data(d$tg, d$tree)$species)
  seen <- new.env()
  fake_run <- function(draws, treedepth = NULL) {
    function(data, ...) {
      seen$args <- c(list(data = data), list(...))
      list(fit = "fit", draws = posterior::as_draws_array(draws), divergent = 0,
           treedepth = treedepth)
    }
  }
  local_mocked_bindings(run_stan = fake_run(fake_draws(n_sp)),
                        missing_stan_packages = function() character())
  # constant fake draws have no R-hat, so the fit does not pass
  res <- expect_warning_value(trait_gradient_bayes(d$tg, d$tree, chains = 2, seed = 4),
                              "not converged")
  expect_s3_class(res, "mc_trait_gradient_bayes")
  expect_identical(seen$args$chains, 2)
  expect_equal(seen$args$adapt_delta, 0.95)
  expect_identical(seen$args$seed, 4)
  expect_identical(res$seed, 4) # the mocked fit has no metadata
  expect_identical(seen$args$data$lambda_prior, c(1, 1))
  expect_identical(nrow(res$species), n_sp)
  expect_identical(res$fit, "fit")
  expect_output(print(res), "Brownian motion")
  expect_output(print(res), "CHECK")
  expect_output(print(res), "at maximum tree depth 0")
  good <- res
  good$diagnostics$ok <- TRUE
  expect_output(print(good), "(ok)", fixed = TRUE)
  local_mocked_bindings(run_stan = fake_run(fake_draws(n_sp), treedepth = 7))
  deep <- suppressWarnings(trait_gradient_bayes(d$tg, d$tree))
  expect_identical(deep$diagnostics$max_treedepth, 7L)
  local_mocked_bindings(run_stan = fake_run(fake_draws(n_sp)))
  ou <- suppressWarnings(trait_gradient_bayes(d$tg, d$tree, ou_alpha = 0.5,
                                              lambda_prior = c(2, 2)))
  expect_identical(seen$args$data$lambda_prior, c(2, 2))
  expect_output(print(ou), "Ornstein-Uhlenbeck")
  expect_error(trait_gradient_bayes(d$tg, d$tree, lambda_prior = c(1, -1)), "`lambda_prior`")
  expect_error(trait_gradient_bayes(list(), d$tree), "come from trait_gradient")
  expect_error(trait_gradient_bayes(d$tg, "x"), "`tree`")
  # abundance weights warn; a posterior without the expected variables keeps the fit
  local_mocked_bindings(run_stan = fake_run(fake_draws(n_sp)[, -1]))
  caught <- new.env()
  caught$w <- character()
  bad <- withCallingHandlers(trait_gradient_bayes(tgb_sim("abundance")$tg, d$tree),
                             warning = function(e) {
                               caught$w <- c(caught$w, conditionMessage(e))
                               invokeRestart("muffleWarning")
                             })
  expect_true(any(grepl("effective sample", caught$w, fixed = TRUE)))
  expect_true(any(grepl("could not summarise", caught$w, fixed = TRUE)))
  expect_null(bad$signal)
  expect_output(print(bad), "could not be summarised")
})

test_that("missing_stan_packages() names the absent sampling packages", {
  absent <- missing_stan_packages()
  expect_type(absent, "character")
  expect_true(all(absent %in% c("cmdstanr", "posterior")))
  expect_identical("posterior" %in% absent, !requireNamespace("posterior", quietly = TRUE))
})

test_that("pp_check refuses an unknown response", {
  expect_error(pp_check.mc_trait_gradient_bayes(list(), resp = "x"))
})

test_that("every variable read back is declared in the Stan model", {
  code <- readLines(system.file("stan", "trait_gradient.stan", package = "comdynamite"))
  lines <- grep("^\\s*(real|vector|matrix|cholesky_factor_corr)", code, value = TRUE)
  lines <- gsub("<[^>]*>", "", lines) # drop bounds
  declared <- sub("^\\s*\\S+\\s+([A-Za-z_][A-Za-z0-9_]*)\\s*(=|;).*", "\\1", lines)
  expect_true(all(setdiff(tg_bayes_variables(), "lp__") %in% declared))
})

test_that("pp_check overlays replicated data for either response", {
  skip_if_not_installed("bayesplot")
  skip_if_not_installed("posterior")
  d <- tgb_sim()
  p <- d$tg$populations
  n_p <- sum(!is.na(p$site_mean))
  n_t <- sum(p$measured)
  fit <- list(draws = function(variables) {
    n <- if (variables == "y_rep_p") n_p else n_t
    arr <- array(rnorm(20 * 2 * n), c(20, 2, n),
                 dimnames = list(NULL, NULL, paste0(variables, "[", seq_len(n), "]")))
    posterior::as_draws_array(arr)
  })
  obj <- structure(list(fit = fit, data = p), class = "mc_trait_gradient_bayes")
  expect_s3_class(pp_check.mc_trait_gradient_bayes(obj, ndraws = 10), "ggplot")
  expect_s3_class(pp_check.mc_trait_gradient_bayes(obj, resp = "trait"), "ggplot")
})

test_that("plot() draws the intervals of the signal and of the species", {
  skip_if_not_installed("ggplot2", "3.5.0")
  sp <- c("x", "y", "z", "w")
  s <- tg_bayes_summary(fake_draws(4), sp, no_beta = "y")
  obj <- structure(s, class = "mc_trait_gradient_bayes")
  p <- plot(obj)
  expect_s3_class(p, "ggplot")
  expect_identical(nrow(ggplot2::ggplot_build(p)$data[[2]]), nrow(s$signal))
  by_species <- plot(obj, species = TRUE)
  expect_s3_class(by_species, "ggplot")
  # beta and alpha of the species without a site mean are left out
  expect_identical(nrow(ggplot2::ggplot_build(by_species)$data[[1]]), 3L * 4L - 2L)
  expect_error(plot(obj, species = NA), "species")
  expect_error(plot(structure(list(signal = NULL), class = "mc_trait_gradient_bayes")),
               "not summarised")
})

test_that("plot(type = \"trace\") draws the chains, with warmup on request", {
  skip_if_not_installed("ggplot2", "3.5.0")
  skip_if_not_installed("bayesplot")
  skip_if_not_installed("posterior")
  fit <- list(
    draws = function(variables, inc_warmup = FALSE) {
      n <- if (inc_warmup) 30 else 20
      arr <- array(rnorm(n * 2 * length(variables)), c(n, 2, length(variables)),
                   dimnames = list(NULL, NULL, variables))
      posterior::as_draws_array(arr)
    },
    metadata = function() list(iter_warmup = 10)
  )
  obj <- structure(list(fit = fit), class = "mc_trait_gradient_bayes")
  p <- plot(obj, type = "trace")
  expect_s3_class(p, "ggplot")
  ggplot2::ggplot_build(p)
  expect_setequal(unique(as.character(p$data$parameter)),
                  c("lambda_beta", "lambda_alpha", "lambda_mean"))
  warm <- plot(obj, type = "trace", variables = "rho_u", inc_warmup = TRUE)
  expect_s3_class(warm, "ggplot")
  ggplot2::ggplot_build(warm)
  expect_identical(max(warm$data$iteration), 30L)
  expect_error(plot(obj, type = "trace", variables = character()), "variables")
})
