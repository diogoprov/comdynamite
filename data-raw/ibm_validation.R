# Validation of the prototype individual-based engine of data-raw/ibm_prototype.R, item (iii)
# of block L of dev/ROADMAP.md: does it agree with the population engine where both are the
# same model, does it respond to selection as the quantitative-genetic engine predicts, and does
# it give the local dominance of Leibold et al. (2019, PNAS 116: 2612-2617,
# doi:10.1073/pnas.1808615116) that the population engine did not
# (vignettes/articles/replication-leibold.Rmd)?
#
# Design and criteria, fixed before running (2026-11-30). The case is that of
# data-raw/ibm_prototype.R and data-raw/replication_leibold2019.R: a 10 x 10 grid with patch
# types 40 and 60 at random, half each (drawn anew in each replicate), two species with optima
# 40 and 60, each filling the patches of its type at the start, Gaussian niche sigma = 20,
# r_max = 5, 400 microsites per patch, dispersal kernel exp(-distance / 0.5), whole-patch
# extinction 0.01 per generation, non-overlapping generations. The population engine is
# simulate_metacommunity() with recruitment = "lottery", microsites = 400 and mortality = 1,
# so that both engines draw Poisson offspring and fill microsites by lottery. Patch classes as
# in data-raw/replication_leibold2019.R: an occupied patch is dominated when one species holds
# at least 90% of its individuals (by the pre-adapted species, or "switched" to the other) and
# shared otherwise.
#
# V1 equivalence without evolution. Nm = 10 (dispersal 0.025), 1000 generations, 20
#    replicates per engine. Individual engine with genetic_var = 0 and env_var = 0, so that
#    every individual has the phenotype of the optimum of its species; population engine
#    without evolution. Statistics at generation 1000: proportion of species 1 among
#    individuals, share of shared patches among occupied patches, and mean abundance per
#    occupied patch. Criterion: for each of the three statistics, the difference between the
#    means of the two engines is below two standard errors of that difference, and a
#    two-sample Kolmogorov-Smirnov test gives p > 0.01.
# V2 response to selection with many microsites. One patch of environment 60 with 4000
#    microsites, no dispersal and no extinction; one species with optimum 40 filling it at the
#    start; individual engine in the sexual mode with genetic_var = 20 and env_var = 4; 50
#    generations recorded at every step; 10 replicates. The population engine runs the same
#    case with evolution_control(genetic_var = G_bar, env_var = 4), where G_bar is the mean
#    over generations and replicates of the realised variance of breeding values of the
#    individual engine. Criterion: at every recorded step, the mean breeding value of the
#    individual engine and the mean genetic optimum of the population engine (each averaged
#    over replicates) differ by less than 10% of the total change of the individual engine
#    between generation 0 and generation 50.
# V3 local dominance. Individual engine in the sexual mode with env_var = 4, genetic_var in
#    {20, 200} and Nm in {1, 10, 100} (dispersal Nm / 400), 5000 generations, 10 replicates
#    per setting, patch classes at generation 5000 in the runs that still have both species.
#    The population engine runs Nm = 10 with the same two values of a constant G
#    (evolution_control(genetic_var = G, env_var = 4)), 10 replicates. Hypotheses, judged for
#    each value of G separately:
#    H-L1 with Nm = 10, shared patches make up less than 10% of the occupied patches, pooled
#         over the runs with both species (our reading of "rare" local co-occurrence in their
#         model at Nm = 10);
#    H-L2 with Nm = 10, the share of shared patches of the individual engine is below that of
#         the population engine.
#    A hypothesis with fewer than three runs keeping both species in either engine is
#    reported as not evaluable.
# Not tested here: the model of Urban & De Meester (2009), which needs overlapping
# generations and explicit loci, and the loci with mutation from zero variance of Leibold et
# al. (2019); the sexual mode is infinitesimal, with a constant segregation variance G / 2.
