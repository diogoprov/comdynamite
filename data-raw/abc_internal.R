# Question 2 of dev/perguntas-em-aberto.md: do statistics of the internal structure of the
# metacommunity (Leibold et al. 2022), among sites and among species, recover the assembly
# parameters better than the global means? The design is that of data-raw/abc_recovery.R: tree
# of 30 species, grid of 25 sites, the same priors and model, series of five surveys, perfect
# detection. Each simulation is summarised once with summary_stats(internal = TRUE), and two
# views of the same table are fitted on the same rows and tested on the same 200
# pseudo-observations left out (abc_recovery() with the same seed):
#   global: the statistics of the series view of abc_recovery.R;
#   global + internal: the same, plus the 12 statistics with the prefix int_.
# Criterion set before running: the internal structure helps a parameter if its R2 rises by
# 0.05 or more and its coverage of the 90% interval stays at 85% or more. `recoverable` is the
# criterion of abc_recovery.R (R2 >= 0.5 and coverage >= 85%).
# RUN LOG 2026-12-29 11:46 America/Campo_Grande: 20 000 + 200 simulations; simulation 12.5 min,
# forests 2.4 min. The criterion is met by no parameter: the largest gain in R2 is 0.009
# (sigma_mean). See dev/ROADMAP.md, item 2zzzm.
# Run from the root of the package, with abcrf installed. N_REF, N_TEST, CORES and NTREE change
# the size; OUTPUT the file.
suppressMessages(devtools::load_all(".", quiet = TRUE))
n_ref <- as.integer(Sys.getenv("N_REF", "20000"))
n_test <- as.integer(Sys.getenv("N_TEST", "200"))
cores <- as.integer(Sys.getenv("CORES", "6"))
ntree <- as.integer(Sys.getenv("NTREE", "500"))
output <- Sys.getenv("OUTPUT", "data-raw/abc_internal.rds")

set.seed(20261107)
fixed <- list(tree = treeshapesim::sim_tree_shape(30), landscape = landscape_grid(side = 5))
prior <- list(log_dispersal = log10(c(0.001, 0.5)), inter_max = c(0, 1), sigma_mean = c(2, 30),
              lambda = c(0, 1))
one_run <- function(scenario, shared) {
  simulate_metacommunity(shared$landscape,
                         species_traits(shared$tree, scenario$lambda,
                                        sigma_mean = scenario$sigma_mean, sigma_sd = 2),
                         competition_matrix(shared$tree, "phylo", inter_max = scenario$inter_max),
                         dispersal = 10^scenario$log_dispersal, n_steps = 1000,
                         record_steps = seq(800, 1000, by = 50))
}
future::plan(future::multicore, workers = cores)
started <- Sys.time()
table <- abc_table(prior, one_run, n = n_ref + n_test, setup = function() fixed,
                   summarise = function(sim, shared) {
                     summary_stats(sim, shared$tree, n_null = 49, internal = TRUE)
                   },
                   seed = 2041)
future::plan(future::sequential)
minutes_sim <- as.numeric(difftime(Sys.time(), started, units = "mins"))

statistics <- attr(table, "statistics")
internal <- statistics[startsWith(statistics, "int_")]
views <- list(global = setdiff(statistics, internal), `global + internal` = statistics)
started <- Sys.time()
results <- do.call(rbind, lapply(names(views), function(view) {
  rec <- abc_recovery(table, statistics = views[[view]], n_test = n_test, ntree = ntree,
                      cores = cores, seed = 2042)
  cbind(view = view, rec, recoverable = rec$r2 >= 0.5 & rec$coverage >= 0.85,
        conservative = rec$coverage > 0.95)
}))
minutes_fit <- as.numeric(difftime(Sys.time(), started, units = "mins"))
global <- results[results$view == "global", ]
both <- results[results$view == "global + internal", ]
both <- both[match(global$parameter, both$parameter), ]
gain <- data.frame(parameter = global$parameter, r2_global = global$r2, r2_internal = both$r2,
                   r2_gain = both$r2 - global$r2, coverage_internal = both$coverage,
                   helps = both$r2 - global$r2 >= 0.05 & both$coverage >= 0.85)
fit <- abc_fit(table, statistics = views$`global + internal`, ntree = ntree, cores = cores)
importance <- abc_importance(fit)

saveRDS(list(results = results, gain = gain, importance = importance, table = table,
             minutes = c(simulation = minutes_sim, forests = minutes_fit),
             settings = list(n_ref = n_ref, n_test = n_test, ntree = ntree)), output)
print(results, digits = 3)
print(gain, digits = 3, row.names = FALSE)
print(do.call(rbind, lapply(split(importance, importance$parameter), head, 5)), digits = 3)
cat("simulation", round(minutes_sim, 1), "min; forests", round(minutes_fit, 1), "min\n")
