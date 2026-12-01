# Explicit loci with mutation from zero variance in the prototype individual-based engine
# (data-raw/ibm_prototype.R), block L of dev/ROADMAP.md: with the genetic architecture of
# Leibold et al. (2019, PNAS 116: 2612-2617, doi:10.1073/pnas.1808615116) carried by
# individuals, does the engine give their local dominance, which neither the population engine
# with loci (data-raw/loci_leibold2019.R) nor the individual engine with the infinitesimal
# model (data-raw/ibm_validation.R, V3) gave?
#
# Design, fixed before running (2026-11-30). Architecture as in data-raw/loci_leibold2019.R:
# 10 diploid loci with two alleles (0 and 1) of additive effect 5 each (the trait multiplied
# by 100), so the breeding value is 5 times the number of 1 alleles among the 20 copies; no
# standing variation at the start: the species of patch type 40 is homozygous for allele 1 at
# 4 loci and for allele 0 at the other 6, and the species of type 60 for allele 1 at 6 loci;
# free recombination (each parent passes one of its two copies of each locus, drawn
# independently); mutation flips each copy passed to an offspring with probability mu;
# phenotype = breeding value + N(0, 4). Sexual reproduction as in the sexual mode of the
# prototype (mother by Poisson fecundity, father drawn in her patch and species with weight
# equal to the growth rate of his phenotype). Landscape and demography as in
# data-raw/ibm_validation.R (V3): 10 x 10 grid, patch types 40 and 60 at random, sigma = 20,
# r_max = 5, 400 microsites per patch with lottery and non-overlapping generations, Nm = 10
# (dispersal 0.025), kernel exp(-distance / 0.5), patch extinction 0.01 per generation.
# mu in {1e-4 (theirs), 1e-3, 1e-2}, 5000 generations, 10 replicates per value, patch classes
# at generation 5000 as in data-raw/replication_leibold2019.R (dominated by the pre-adapted
# species, switched, or shared). The population engine runs the same cases with
# evolution_control(env_var = 4, loci = list(n = 10, effect = 5, mutation = mu)), lottery,
# 400 microsites, mortality 1, same seeds and patch layouts, 10 replicates per value.
#
# Hypotheses, judged for each mu separately on the runs that keep both species at generation
# 5000, with classes pooled over runs:
#   H-M1 local dominance: shared patches make up less than 10% of the occupied patches in the
#        individual engine;
#   H-M2 evolution-mediated priority effects: switched patches make up at least 25% of the
#        occupied patches in the individual engine (our reading of the regional neutrality of
#        their model, in which patch type stops predicting which species holds a patch; 25% is
#        half of the share expected if holders were independent of patch type);
#   H-M3 the share of switched patches of the individual engine is higher than that of the
#        population engine.
# The local dominance of their model requires H-M1 and H-M2 together. A hypothesis with fewer
# than three runs keeping both species in the engine it concerns is reported as not
# evaluable. Not a criterion, but checked: with mu = 0 and no dispersal, every individual
# keeps the breeding value of its species (40 or 60) for 50 generations.
