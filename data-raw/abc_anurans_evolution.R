# Can incidence data from the anurans of urban ponds tell whether niches evolve?
#
# Extends the ABC of data-raw/abc_anurans.R (the worked example of vignette("abc")) with niches
# that evolve within the metacommunity. The landscape, the regional pools, the urban filter, the
# incidence statistics by city and by spatial block, and the observed values are those of
# abc_anurans.R, sourced below. Four models cross phylogenetic competition (present or absent)
# with the niche (fixed or evolving):
# * competition_fixed and none_fixed are the two models of the vignette, regenerated with the
#   same seeds (2040 and 2041);
# * competition_evolving and none_evolving add evolution of the optimum of each population by
#   Lande's equation with a constant additive genetic variance G,
#   evolution_control(genetic_var = G, env_var = 4), with log10 G ~ U(-1, 2.5). With niche
#   breadths of 5 to 100 on the hydrology score (0 to 100), the share of the mismatch corrected
#   per generation, G / (sigma^2 + G + 4), runs from nearly zero to above one half. V_E is
#   fixed, since incidence data cannot inform it. The other priors are those of the vignette.
#
# Steps: (i) recovery of the parameters of competition_evolving, log10 G included, from 200
# pseudo-observations; (ii) choice between competition_fixed and competition_evolving; (iii)
# choice among the four models, and for the observed data; (iv) posterior of
# competition_evolving for the observed data and a posterior predictive check of ses_mpd and
# ses_mntd, left out of the fit, as in the vignette.
#
# Hypotheses, fixed before running:
# * H-E1 (evolution distinguishable): the out-of-bag error of the choice between
#   competition_fixed and competition_evolving (step ii) is at most 0.20.
# * H-E2 (G recoverable): in step (i), log10 G has R2 >= 0.5 between estimates and truth and a
#   coverage of the 90% interval between 0.85 and 0.95, the criterion of the recovery of G in
#   the manuscript.
# * H-E3 (a model is chosen): one of the four models has posterior probability >= 0.75 for the
#   observed data (step iii); otherwise the outcome is reported as undecided.
# * H-E4 (evolution removes the misfit): under competition_evolving, the posterior predictive
#   check of ses_mpd gives p >= 0.05 in both cities (step iv). The vignette, with fixed niches,
#   gave p = 0.000 in Campo Grande and 0.028 in Sao Jose dos Campos.
# The estimate of inter_max under competition_evolving is reported against that of the vignette
# (0.57, 90% interval 0.35 to 0.95), without a criterion.
#
# Run from the root of the package. N_REF, N_TEST, CORES and NTREE change the size; OUTPUT the file.

source("data-raw/abc_anurans.R")
output <- Sys.getenv("OUTPUT", "data-raw/abc_anurans_evolution.rds")
prior_evolving <- c(prior, list(log_G = c(-1, 2.5)))

simulate_evolving <- function(scenario, shared) {
  landscape <- landscape_points(shared$coords, shared$env, 10^scenario$log_kernel, lonlat = TRUE)
  alpha <- if (is.null(scenario$inter_max)) competition_matrix(shared$tree, "none") else
    competition_matrix(shared$tree, "phylo", inter_max = scenario$inter_max)
  simulate_metacommunity(landscape,
                         species_traits(shared$tree, scenario$lambda,
                                        sigma_mean = scenario$sigma_mean,
                                        sigma_sd = scenario$sigma_mean / 2),
                         alpha, dispersal = 10^scenario$log_dispersal, n_steps = 500,
                         pool = urban_pool(shared$pool, shared$urban, scenario$q_tol),
                         evolution = evolution_control(genetic_var = 10^scenario$log_G,
                                                       env_var = 4))
}

if (sys.nframe() == 0) {
  future::plan(future::multicore, workers = cores)
  started <- Sys.time()
  competition_fixed <- abc_table(prior, simulate, n = n_ref, setup = function() fixed,
                                 summarise = summarise, seed = 2040)
  none_fixed <- abc_table(prior[names(prior) != "inter_max"], simulate, n = n_ref,
                          setup = function() fixed, summarise = summarise, seed = 2041)
  competition_evolving <- abc_table(prior_evolving, simulate_evolving, n = n_ref + n_test,
                                    setup = function() fixed, summarise = summarise, seed = 2050)
  none_evolving <- abc_table(prior_evolving[names(prior_evolving) != "inter_max"],
                             simulate_evolving, n = n_ref, setup = function() fixed,
                             summarise = summarise, seed = 2051)
  future::plan(future::sequential)
  minutes_sim <- as.numeric(difftime(Sys.time(), started, units = "mins"))

  keep <- function(t, rows) {
    out <- t[rows, ]
    attributes(out)[c("prior", "parameters", "statistics", "class")] <-
      attributes(t)[c("prior", "parameters", "statistics", "class")]
    out
  }
  reference <- keep(competition_evolving, seq_len(n_ref))
  started <- Sys.time()
  # (i) recovery of competition_evolving
  recovery <- abc_recovery(competition_evolving, statistics = city_stats, n_test = n_test,
                           ntree = ntree, ncores = cores, seed = 2052)
  # (ii) fixed against evolving niches, with competition
  choice_niche <- abc_choose(list(fixed = competition_fixed, evolving = reference),
                             statistics = city_stats, ntree = ntree, ncores = cores)
  chosen_niche <- predict(choice_niche, observed, ntree = ntree, ncores = cores)
  # (iii) four models
  choice_all <- abc_choose(list(competition_fixed = competition_fixed, none_fixed = none_fixed,
                                competition_evolving = reference, none_evolving = none_evolving),
                           statistics = city_stats, ntree = ntree, ncores = cores)
  chosen_all <- predict(choice_all, observed, ntree = ntree, ncores = cores)
  # (iv) posterior of competition_evolving and check of the phylogenetic statistics
  fit <- abc_fit(reference, statistics = city_stats, ntree = ntree, ncores = cores)
  posterior <- predict(fit, observed)
  diagnose <- abc_diagnose(fit, observed)
  fit_rest <- abc_fit(reference, statistics = setdiff(city_stats, phylogenetic), ntree = ntree,
                      ncores = cores)
  ppc_phylo <- abc_ppc(fit_rest, observed, reference, statistics = phylogenetic, n = 500,
                       seed = 2053)
  minutes_fit <- as.numeric(difftime(Sys.time(), started, units = "mins"))

  rec_g <- recovery[recovery$parameter == "log_G", ]
  mpd <- ppc_phylo[grepl("ses_mpd", ppc_phylo$statistic), ]
  probs <- chosen_all$probability
  hypotheses <- data.frame(
    hypothesis = c("H-E1", "H-E2", "H-E3", "H-E4"),
    value = c(choice_niche$error, rec_g$r2, max(probs), min(mpd$p)),
    supported = c(choice_niche$error <= 0.20,
                  rec_g$r2 >= 0.5 && rec_g$coverage >= 0.85 && rec_g$coverage <= 0.95,
                  max(probs) >= 0.75, all(mpd$p >= 0.05)))

  saveRDS(list(observed = observed, prior = prior_evolving, recovery = recovery,
               estimates = attr(recovery, "estimates"),
               choice_niche = choice_niche[c("error", "confusion", "statistics", "models")],
               chosen_niche = chosen_niche,
               choice_all = choice_all[c("error", "confusion", "statistics", "models")],
               chosen_all = chosen_all, posterior = posterior, diagnose = diagnose,
               ppc_phylo = ppc_phylo, hypotheses = hypotheses,
               minutes = c(simulation = minutes_sim, forests = minutes_fit),
               settings = list(n_ref = n_ref, n_test = n_test, ntree = ntree),
               date = Sys.Date()), output)
  print(recovery, digits = 3)
  cat("fixed vs evolving: out-of-bag error", round(choice_niche$error, 3), "\n")
  print(choice_niche$confusion)
  print(chosen_niche, digits = 3)
  cat("four models: out-of-bag error", round(choice_all$error, 3), "\n")
  print(choice_all$confusion)
  print(chosen_all, digits = 3)
  print(posterior, digits = 3)
  print(diagnose, digits = 3)
  print(ppc_phylo, digits = 3)
  print(hypotheses)
  cat("simulation", round(minutes_sim, 1), "min; forests", round(minutes_fit, 1), "min\n")
}
