# The individual-based model of Urban & De Meester (2009, Proc R Soc B 276: 4129-4138,
# doi:10.1098/rspb.2009.1382) written with simulate_individuals(). This file only defines
# run_urban_ibm(); it runs nothing when sourced.
#
# Translation of their Methods (environment and phenotypes from 0 to 1) to the scale of 0 to
# 100 used in the package:
#   three patches of 1000 microsites, environments 0.4, 0.4 and 0.6 with SD 1/40 among the
#     microsites: landscape_matrix(matrix(1, 3, 3), env = c(40, 40, 60)), microsites = 1000,
#     microsite_sd = 2.5. The kernel of this landscape sends one half of the emigrants to
#     each of the other two patches, so that P(j -> j) = 1 - m and P(j -> k) = m / 2;
#   survival (1 - b) exp(-((z - e) / omega)^2), b = 0.1, omega = 0.5: selection = "survival",
#     mortality = 0.1. The package writes the fitness as exp(-(z - e)^2 / (2 omega^2)), so
#     their omega of 0.5 is omega = 50 / sqrt(2) here (2 omega^2 = 50^2);
#   offspring at the fixed rate r = 0.5 per adult and step, I_j = r sum_k N_k P_kj, filling
#     the empty microsites by sampling with replacement weighted by P: birth = 0.5 and
#     capacity = Inf (no logistic term). I_j is rounded to a whole number;
#   haploid, asexual species with 20 additive loci of two alleles, phenotype the mean of the
#     alleles, mutation 1e-4 per allele and offspring: inheritance = "clonal" and
#     loci = list(n = 10, effect = 5, mutation = 1e-4). Ten diploid loci copied clonally are
#     20 haploid loci, and each allele 1 adds 100 / 20 = 5;
#   phenotype = genotype + N(0, (1/40)^2): env_var = 2.5^2;
#   dispersal m (0.05 at baseline, 0.005 to 0.5 in their grid), one value or one per species;
#   species 1 fills patch 1 and species 2 fills patch 2 with 1000 individuals each; the vacant
#     patch 3 (environment 60) opens to species 2 at step 201, after 200 steps in the sources,
#     and to species 1 at step 201 - delay (delay > 0: species 1 arrives first), from -200 to
#     200, through pool_from. Patches 1 and 2 are open to both species from the start.
#
# Genetic scenarios (`genetic`), all with mean phenotype 40 at the start:
#   "none":          no loci and no genetic variance; every individual keeps the breeding
#                    value 40 and only the noise of the phenotype varies;
#   "mutation_both": loci, founders identical (8 of the 20 alleles are 1, the start that the
#                    package gives for the optimum 40), variation from mutation alone;
#   "standing_both": loci, each allele of each founder is 1 with probability 0.4
#                    (loci$frequency), plus mutation, in both species;
#   "mutation_sp1", "standing_sp1": as above for species 1; species 2 does not evolve: its
#                    founders are identical (8 of the 20 alleles are 1) and its mutation
#                    probability is 0 (loci$mutation, one value per species).

run_urban_ibm <- function(genetic = c("none", "mutation_sp1", "mutation_both", "standing_sp1",
                                      "standing_both"),
                          delay = 0, dispersal = 0.05, seed = NULL, n_steps = 5000,
                          record_steps = NULL) {
  genetic <- match.arg(genetic)
  stopifnot(is.numeric(delay), length(delay) == 1, delay == round(delay), abs(delay) <= 200)
  landscape <- comdynamite::landscape_matrix(matrix(1, 3, 3), env = c(40, 40, 60))
  species <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 40), sigma = 50 / sqrt(2), r_max = 1,
                       row.names = species)
  initial <- cbind(sp1 = c(1000L, 0L, 0L), sp2 = c(0L, 1000L, 0L))
  pool_from <- cbind(sp1 = c(1, 1, 201 - delay), sp2 = c(1, 1, 201))
  sp1_only <- genetic %in% c("mutation_sp1", "standing_sp1")
  loci <- list(n = 10, effect = 5, mutation = if (sp1_only) c(1e-4, 0) else 1e-4)
  fixed <- rep(c(1, 0), c(4, 6))
  loci$frequency <- switch(genetic, standing_both = 0.4,
                           standing_sp1 = rbind(rep(0.4, 10), fixed))
  evolution <- if (genetic == "none") {
    comdynamite::evolution_control(genetic_var = 0, env_var = 2.5^2)
  } else {
    comdynamite::evolution_control(env_var = 2.5^2, loci = loci)
  }
  control <- comdynamite::individual_control(
    selection = "survival", inheritance = "clonal", microsites = 1000, capacity = Inf,
    birth = 0.5, mortality = 0.1, microsite_sd = 2.5, omega = 50 / sqrt(2))
  if (!is.null(seed)) set.seed(seed)
  comdynamite::simulate_individuals(landscape, traits, initial, dispersal = dispersal,
                                    n_steps = n_steps, record_steps = record_steps,
                                    evolution = evolution, control = control,
                                    pool_from = pool_from)
}
