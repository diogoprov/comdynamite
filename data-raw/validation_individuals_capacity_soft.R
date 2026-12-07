# Validation of `capacity` by site and step (selection on survival) and of soft viability
# selection at recruitment (selection on fecundity) in simulate_individuals(). All data are
# simulated.
#
# Before this change `capacity` was one number for all sites (C1 to C3 of 0.16.0 gave
# `microsites`, `omega_scale` and `env_var_scale` by site and step, but not `capacity`), and
# `recruitment = "viability"` was hard selection: each offspring survives with probability
# f(z, E), and the microsites are filled by a uniform lottery among the survivors, so that
# microsites stay empty when fewer offspring survive than there are vacancies.
#
# The changes:
#   (a) `capacity` of individual_control() takes one value, one per site or a matrix of sites
#       x steps, read as `microsites` is.
#   (b) `recruitment = "soft_viability"`: every adult leaves a Poisson number of offspring
#       with mean `r_max`, each offspring develops in the site it reached, and the vacant
#       microsites are filled by a draw without replacement weighted by f(z, E) among all the
#       offspring there, so that the number of recruits is the smaller of the number of
#       offspring and the number of vacancies, whatever their phenotypes, and selection only
#       changes who recruits.
#
# Criteria, fixed and committed before implementing and running (2026-12-07):
#   CP0. Unchanged paths: a scalar `capacity`, and `recruitment` "lottery" and "viability",
#        give results identical to the package before the change (main at the merge of PR
#        #246 or later). Checked in the tests of the package; not repeated here.
#   CP1. A vector or matrix of `capacity` with the same value everywhere gives a run identical
#        to the scalar one (test of the package).
#   CP2. Capacity by site: selection on survival, no selection (sigma = Inf), isolated sites
#        (dispersal 0), microsites 1000, birth 2, mortality 0.1, 300 steps (mean over steps
#        101 to 300), 60 sites with capacity 100, 200 and 400 (20 of each): the mean abundance
#        of the sites of each capacity is within 5% of that of 20 isolated sites run with that
#        capacity as one number.
#   CP3. Capacity in time: as CP2 with 20 sites whose capacity is 200 for steps 1 to 150 and
#        400 from step 151: the mean abundance over steps 201 to 300 is within 5% of that of
#        the run with capacity 400 as one number.
#   SV1. Soft viability fills the microsites: in every site and step, the recruits are the
#        smaller of the offspring in the site and its vacancies (test of the package, from the
#        demography and the snapshots).
#   SV2. Selection differential: selection on fecundity with "soft_viability", 500 isolated
#        demes of 20 microsites, r_max = 50 (about 50 offspring per vacancy), founders around
#        the optimum 0 of the species, environment E = 1, G = 0.5, VE = 0.5 (P = 1), sigma = 1,
#        one step, snapshots: the mean phenotype of the recruits is within 5% of
#        P E / (sigma^2 + P) = 0.5 (Gaussian weighting of the offspring distribution).
#   SV3. Variance after selection, same run: the pooled within-deme phenotypic variance of
#        the recruits is within 5% of P sigma^2 / (sigma^2 + P) = 0.5.
#   SV4. Soft against hard: same design with r_max = 1.5 (fewer offspring than vacancies in
#        most demes): with "soft_viability" every deme holds min(offspring, 20) recruits, so
#        the mean number of recruits is at least that of "viability" (hard), where fewer
#        survive; reported as the two means, with the criterion soft > hard.
# Everything is reported, failures included.
#
# Run from the root of the package: Rscript data-raw/validation_individuals_capacity_soft.R
# The results are saved in data-raw/validation_individuals_capacity_soft.rds.

# Settings ----
out_file <- "data-raw/validation_individuals_capacity_soft.rds"
n_steps_cp <- 300
cp_keep <- 101:300

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
one_sp <- function(sigma, r_max = 1) data.frame(optimum = 0, sigma = sigma, r_max = r_max, row.names = "sp1")

# selection on survival without selection, isolated sites, capacity as given
cp_run <- function(capacity, sites, seed) {
  set.seed(seed)
  sim <- simulate_individuals(
    landscape_implicit(sites), one_sp(Inf), matrix(50L, sites, 1, dimnames = list(NULL, "sp1")),
    dispersal = 0, n_steps = n_steps_cp, record_steps = seq_len(n_steps_cp),
    env = rep(0, sites),
    evolution = evolution_control(genetic_var = 0.5, env_var = 0.5),
    control = individual_control(selection = "survival", microsites = 1000,
                                 capacity = capacity, birth = 2, mortality = 0.1))
  # abundances at the recorded steps: sites x steps
  sim$history[, 1, ]
}

# selection on fecundity with recruitment `rec`, one step, recruits from the snapshot
sv_run <- function(recruitment, r_max, seed, demes = 500, n = 20) {
  set.seed(seed)
  sim <- simulate_individuals(
    landscape_implicit(demes), one_sp(1, r_max), matrix(n, demes, 1, dimnames = list(NULL, "sp1")),
    dispersal = 0, n_steps = 1, record_steps = 1, env = rep(1, demes),
    evolution = evolution_control(genetic_var = 0.5, env_var = 0.5),
    control = individual_control(selection = "fecundity", microsites = n, snapshots = TRUE,
                                 recruitment = recruitment))
  snap <- sim$individuals[[1]]
  list(mean = mean(snap$phenotype),
       within = sum(tapply(snap$phenotype, snap$site, function(z) sum((z - mean(z))^2))) /
         (nrow(snap) - length(unique(snap$site))),
       recruits = nrow(snap) / demes)
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()

  stamp("CP2")
  ks <- c(100, 200, 400)
  mixed <- cp_run(rep(ks, each = 20), 60, 101)
  cp2 <- do.call(rbind, lapply(seq_along(ks), function(i) {
    by_site <- mean(mixed[(i - 1) * 20 + 1:20, cp_keep])
    alone <- mean(cp_run(ks[i], 20, 200 + i)[, cp_keep])
    data.frame(capacity = ks[i], by_site = by_site, scalar = alone,
               rel = by_site / alone - 1, pass = abs(by_site / alone - 1) <= 0.05)
  }))
  print(cp2, digits = 4)

  stamp("CP3")
  cap_t <- matrix(rep(c(200, 400), each = 150), 20, n_steps_cp, byrow = TRUE)
  in_time <- mean(cp_run(cap_t, 20, 301)[, 201:300])
  at_400 <- mean(cp_run(400, 20, 302)[, 201:300])
  cp3 <- data.frame(in_time = in_time, scalar_400 = at_400, rel = in_time / at_400 - 1,
                    pass = abs(in_time / at_400 - 1) <= 0.05)
  print(cp3, digits = 4)

  stamp("SV2, SV3")
  soft <- sv_run("soft_viability", 50, 401)
  sv2 <- data.frame(mean = soft$mean, expected = 0.5, rel = soft$mean / 0.5 - 1,
                    pass = abs(soft$mean / 0.5 - 1) <= 0.05)
  sv3 <- data.frame(within = soft$within, expected = 0.5, rel = soft$within / 0.5 - 1,
                    pass = abs(soft$within / 0.5 - 1) <= 0.05)
  print(sv2, digits = 4)
  print(sv3, digits = 4)

  stamp("SV4")
  soft_low <- sv_run("soft_viability", 1.5, 501)
  hard_low <- sv_run("viability", 1.5, 501)
  sv4 <- data.frame(soft = soft_low$recruits, hard = hard_low$recruits,
                    pass = soft_low$recruits > hard_low$recruits)
  print(sv4, digits = 4)

  pass <- c(CP2 = all(cp2$pass), CP3 = cp3$pass, SV2 = sv2$pass, SV3 = sv3$pass, SV4 = sv4$pass)
  saveRDS(list(cp2 = cp2, cp3 = cp3, sv2 = sv2, sv3 = sv3, sv4 = sv4, pass = pass,
               elapsed_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
          out_file)
  stamp(paste(names(pass), pass, collapse = ", "))
}
