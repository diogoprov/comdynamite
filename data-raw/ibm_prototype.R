# Prototype of an individual-based engine, item (i) of block L of dev/ROADMAP.md: can a pure,
# vectorised R engine with individuals run the case of Leibold et al. (2019, PNAS 116:
# 2612-2617, doi:10.1073/pnas.1808615116) fast enough for the studies of block L, and with an
# output that fits the class `mc_sim`, or is it worth building on an existing MIT package?
#
# Candidates. `individual` (mrc-ide) was archived on CRAN on 2022-08-08, so it cannot go in
# Suggests and is left out. `IBMPopSim` 1.1.0 (CRAN, MIT) compiles each model in C++ on the
# machine of the user and imports dplyr, readr and ggplot2; it is run on the same case only to
# measure its cost.
#
# Design, fixed before running (2026-11-30). The case of data-raw/replication_leibold2019.R:
# a 10 x 10 grid with patch types 40 and 60 at random, half each; two species with optima 40
# and 60, each filling the patches of its type with 400 individuals at the start (40,000
# individuals); Gaussian niche of width sigma = 20 with r_max = 5, as in growth_rates();
# 400 microsites per patch, filled by lottery among the offspring present, so that K = 400
# pooled over species; dispersal of each offspring with probability 10 / 400 to another
# patch drawn from the kernel exp(-distance / 0.5); whole-patch extinction 0.01 per
# generation; non-overlapping generations. Each individual carries a breeding value; its
# phenotype adds a non-genetic deviation with variance 4. Two modes of inheritance:
# clonal (the offspring keeps the breeding value of its parent) and sexual (the mean of two
# parents of the same species and patch plus a segregation deviation with variance G / 2,
# G = 4). Fecundity is Poisson with mean equal to the growth rate of the phenotype of the
# individual. 1000 generations, one replicate per mode for the timing, on one core of the
# machine of the author (Apple silicon).
#
# Criteria fixed before running:
#   L-a the pure R engine takes at most 1 s per generation with 40,000 individuals in both
#       modes, so that 10,000 generations and 10 replicates take less than 30 h on 12 cores;
#   L-b its output has class `mc_sim`, with `history` (patches x species x recorded steps),
#       the mean and variance of breeding values per population in `evolution`, and
#       snapshots of individuals at `record_steps`, and summary_stats(), persistence() and
#       maladaptation() run on it without changes to those functions;
#   L-c an external package is adopted only if it is at least 5 times faster than the pure
#       R engine on the same case and needs neither a compiler on the machine of the user
#       nor new heavy dependencies (dplyr, readr); otherwise the engine stays in pure R.
# Not a criterion, but checked: without dispersal, extinction or evolution, every patch
# stays at 400 individuals and the species of each patch does not change.
