# The population engine of comdynamite at the realised dispersal of Leibold et al. (2019).
#
# In their model births depend on density (b N (1 - N / K), b = 2, K = 400), so their
# Nm = 10 gives about 0.5 immigrants per patch and generation near equilibrium, not 10
# (see the section "Realised dispersal in their model" of the article "Replicating Leibold
# et al. (2019)"). The individual-based prototype with their demography
# (data-raw/ibm_demography.R) reproduced their local dominance with 0.58 immigrant recruits
# per patch and generation, and kept both species in 9 of 10 runs to generation 10,000. The
# runs of data-raw/replication_leibold2019.R used Nm of 1, 10 and 100 immigrants. Here the
# same translation (run_leibold(), with constant G, Beverton-Holt growth and one step per
# generation) is run at Nm = 0.5, the realised dispersal of their main setting, and at 0.25,
# with Nm = 1 repeated for comparison, under both draws of immigrants (Poisson, the default,
# and multinomial, which the help recommends for low dispersal).
#
# Design: G in 0, 20, 50, 100, 200, 400; Nm in 0.25, 0.5, 1; immigration Poisson or
# multinomial; 50 replicates of 10,000 generations; the seed of a replicate (and so its
# landscape) is the same across settings.
#
# Hypotheses, fixed before running (evaluated at Nm = 0.5 with Poisson immigration; the
# multinomial draw and Nm = 0.25 are reported as sensitivity):
# * H-P1 (local dominance): with G >= 100, among runs with both species at generation 5000,
#   shared patches (no species with 90% or more of the individuals) are under 10% of the
#   occupied patches and switched patches at least 25%, pooled over runs, for every G >= 100.
#   These are the criteria H-D1 and H-D2 of data-raw/ibm_demography.R.
# * H-P2 (regional drift): with G >= 100, both species persist to generation 10,000 in at
#   least 80% of the runs for every G >= 100 (the individual-based prototype kept both in 9
#   of 10). If H-P2 fails, the faster regional drift of the population engine does not come
#   from our translation of dispersal.
# * H-P3 (regional neutrality still emerges): with G >= 100, the adjusted R2 of patch type
#   for composition, averaged over generations 4000 to 5000 in runs with both species, is
#   under 0.2, while that of the community mean optimum is above 0.8.

source("data-raw/replication_leibold2019.R")

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  n_steps <- if (length(args)) as.integer(args[1]) else 10000
  n_rep <- if (length(args) > 1) as.integer(args[2]) else 50
  design <- expand.grid(G = c(0, 20, 50, 100, 200, 400), nm = c(0.25, 0.5, 1),
                        immigration = c("poisson", "multinomial"), rep = seq_len(n_rep),
                        stringsAsFactors = FALSE)
  t0 <- Sys.time()
  results <- parallel::mclapply(seq_len(nrow(design)), function(i) {
    d <- design[i, ]
    run <- run_leibold(d$G, "two", seed = 1000 + d$rep, n_steps = n_steps, nm = d$nm,
                       immigration = d$immigration)
    s <- summarise_leibold(run)
    list(G = d$G, nm = d$nm, immigration = d$immigration, rep = d$rep,
         summary = s[, c("step", "prop_sp1", "both", "occupied", "env_comp", "env_trait",
                         "fitdiff_e40", "fitdiff_e60")],
         classes = if (n_steps >= 5000) classify_leibold(run) else NULL,
         classes_10000 = if (n_steps >= 10000) classify_leibold(run, 10000) else NULL,
         mean_n = mean(rowSums(run$final)))
  }, mc.cores = max(1, parallel::detectCores() - 2), mc.preschedule = FALSE)
  bad <- vapply(results, inherits, logical(1), "try-error")
  if (any(bad)) stop("runs failed: ", results[[which(bad)[1]]])
  out <- list(design = design, results = results,
              minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
              date = Sys.Date())
  out_file <- if (n_steps == 10000 && n_rep == 50) {
    "data-raw/leibold_realised_dispersal.rds"
  } else {
    file.path(tempdir(), "leibold_realised_dispersal_pilot.rds")
  }
  saveRDS(out, out_file)
  message("saved ", out_file, " in ", round(out$minutes, 1), " min")
}
