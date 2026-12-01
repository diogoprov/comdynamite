# Selection on survival with overlapping generations in the prototype individual-based engine
# (data-raw/ibm_prototype.R), block L of dev/ROADMAP.md: in the model of Leibold et al. (2019,
# PNAS 116: 2612-2617, doi:10.1073/pnas.1808615116) selection acts only on survival, at each
# time step, and the number of offspring of a patch depends only on its density (their SI
# Appendix, Table S2, as described in vignettes/articles/replication-leibold.Rmd, section
# "Stronger selection"). The population engine could only approximate this with narrower
# niches (data-raw/sigma_leibold2019.R), and the individual engine with selection on fecundity
# and the loci of their model gave no local dominance (data-raw/ibm_loci.R). Does selection on
# survival, carried by individuals, give it?
#
# Design, fixed before running (2026-11-30). Landscape as in data-raw/ibm_loci.R: 10 x 10
# grid, patch types 40 and 60 at random (seed 1000 + replicate, then sample(rep(c(40, 60),
# 50))), each species filling the patches of its type with 400 individuals at the start, 400
# microsites per patch, kernel exp(-distance / 0.5). Genetics as in data-raw/ibm_loci.R: 10
# diploid loci of additive effect 5, founders homozygous (allele 1 at 4 loci for the species of
# type 40 and at 6 for that of type 60), free recombination, mutation flipping each copy passed
# to an offspring with probability mu, phenotype = breeding value + N(0, 4). Demography, per
# time step:
#   1. each adult survives with probability (1 - d) exp(-(z - E)^2 / (2 omega^2)), d = 0.1,
#      omega = 20 (their width 0.2), z its phenotype and E the environment of its patch;
#   2. each adult alive at the start of the step produces a Poisson number of offspring with
#      mean 1, whatever its phenotype (our choice: their fecundity was not checked, and with
#      mean 1 offspring outnumber the vacancies of a patch by far); the father of each
#      offspring is drawn at random among the adults of the species of the mother in her
#      patch, since selection has already acted through survival;
#   3. each offspring disperses with probability Nm / 400 to a patch drawn from the kernel;
#   4. the microsites left vacant by the adults that died are filled by lottery among the
#      offspring present in each patch (local and immigrant); offspring that do not recruit
#      die;
#   5. whole-patch extinction with probability 1 - 0.99^(1/10) per step (0.01 per generation).
# One generation is 1 / d = 10 time steps. Settings: mu = 1e-4 (theirs) with Nm in {1, 10,
# 100}, and mu = 1e-3 with Nm = 10; 5000 generations (50,000 steps); 10 replicates per
# setting; patch classes at generation 5000 as in data-raw/replication_leibold2019.R
# (dominated by the pre-adapted species, switched, or shared, with dominance at 90% of the
# individuals of the patch).
#
# Hypotheses, judged with Nm = 10 and mu = 1e-4 on the runs that keep both species at
# generation 5000, with classes pooled over runs:
#   H-S1 local dominance: shared patches make up less than 10% of the occupied patches;
#   H-S2 evolution-mediated priority effects: switched patches make up at least 25% of the
#        occupied patches (the reading of data-raw/ibm_loci.R, H-M2);
#   H-S3 the share of switched patches is at least 5 percentage points higher than with
#        selection on fecundity and the same loci (data-raw/ibm_loci.R, individual engine,
#        mu = 1e-4, Nm = 10: 0%).
# The local dominance of their model requires H-S1 and H-S2 together. The other settings are
# descriptive. A hypothesis with fewer than three runs keeping both species is reported as not
# evaluable. Not a criterion, but checked: with survival independent of the phenotype (no
# selection, omega infinite), no dispersal and no extinction, every patch stays at 400
# individuals and the mean lifespan is close to 1 / d = 10 steps.
