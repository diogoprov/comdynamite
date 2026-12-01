# The demography and realised dispersal of Leibold et al. (2019, PNAS 116: 2612-2617,
# doi:10.1073/pnas.1808615116) in the prototype individual-based engine, block L of
# dev/ROADMAP.md.
#
# Why. Their SI Appendix and the Java code of their model (Zenodo, doi:10.5281/zenodo.2280982,
# GPL-3; read only, nothing copied) show that births are logistic per individual: each adult
# of patch j contributes (1 - N_j / K) (0 when N_j >= K), the offspring assigned to patch p
# number b sum_j N_j (1 - N_j / K) P(j -> p), rounded to an integer (a number below 1 becomes 1
# with that probability), with b = 2, P(p -> p) = 1 - m and the kernel rho exp(-rho distance)
# rescaled so that the arrivals into p from all other patches sum to m; they settle in the
# empty microsites of p (600 per patch, K = 400) up to the number available; mothers are drawn
# with replacement with probability proportional to their contribution and dispersal to p, and
# fathers among the adults of the species of the mother in her patch, all with equal weight
# there. Their "Nm = 10" is b K m / d with m = 1.25e-3, which assumes a contribution of 1 per
# adult; near the equilibrium of about 380 individuals per patch each adult contributes about
# 0.05, so a patch receives about 0.5 immigrants per generation (our calculation), whereas our
# translations (data-raw/replication_leibold2019.R and the prototypes of block L) used 10
# recruited immigrants per generation.
#
# Design, fixed before running (2026-11-30). simulate_individuals_survival() of
# data-raw/ibm_survival.R with their demography instead of the lottery of Poisson(1)
# offspring: survival (1 - d) f with d = 0.1 and f = exp(-(z - e)^2 / (2 omega^2)), omega = 20,
# where e is the environment of the microsite, drawn once at the start as the patch type plus
# N(0, 2^2) (their sigma_e = 0.02, times 100); births as above with b = 2, K = 400, 600
# microsites and m in the kernel exp(-2 distance) (rho = 2); the 10 diploid loci of effect 5
# with mu = 1e-4 per copy, founders homozygous as in data-raw/ibm_loci.R; phenotype = breeding
# value + N(0, 2^2) drawn at birth; whole-patch extinction with probability 1 - 0.99^(1/10) per
# step (0.01 per generation); 10 x 10 grid with patch types 40 and 60 at random (seed 1000 +
# replicate, then sample(rep(c(40, 60), 50))), each patch filled at the start with 400
# individuals of its pre-adapted species in microsites drawn at random; 100,000 time steps
# (10,000 generations); 10 replicates. Main setting m = 1.25e-3 (their Nm = 10); dispersal
# sweep, descriptive, with m = 1.25e-4 and 1.25e-2 (their Nm = 1 and 100). Patch classes at
# generation 5000 (step 50,000) and at generation 10,000, as in
# data-raw/replication_leibold2019.R (dominated by the pre-adapted species, switched, or
# shared, with dominance at 90% of the individuals of the patch).
#
# Hypotheses, judged with m = 1.25e-3 at generation 5000 on the runs that keep both species,
# with classes pooled over runs:
#   H-D1 local dominance: shared patches make up less than 10% of the occupied patches;
#   H-D2 evolution-mediated priority effects: switched patches make up at least 25% of the
#        occupied patches (the reading of data-raw/ibm_loci.R, H-M2).
# The local dominance of their model requires H-D1 and H-D2 together. A hypothesis with fewer
# than three runs keeping both species is reported as not evaluable. Checked, not criteria:
# the mean number of individuals per occupied patch over the last 1000 generations (expected
# near 380) and the mean number of immigrant recruits per patch and generation with m =
# 1.25e-3 (expected near 0.5).
