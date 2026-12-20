# Validation of trophic_control() with the options it refused as "not yet" (criterion E3 of
# the article "Experimental functions and how they become stable"). All data are simulated.
#
# Background. trophic_control() works with evolution_control() for one trait with a fixed
# genetic variance, or with `mutation_var` without `variance_selection`
# (tests/testthat/test-trophic-evolution.R). It stops with "does not yet work" for
# `recruitment = "lottery"`, several traits, `loci`, `immigrant_selection` (TRUE and
# "two_class") and `variance_selection`; and `dispersal_rule = "habitat_selection"`, which
# exists only with `trophic`, stops in the same way with `evolution`, `pool_from` and a
# lottery. This script fixes the model of each of these combinations and the criteria they
# must meet. With them, criterion E3 of trophic_control() is met except for refusals that
# are design decisions (listed below).
#
# Model (fixed with these criteria, 2026-12-20).
#   Consumers are not selected by the environment. Whatever the option of
#   evolution_control(), the environment does not change the mean, the genetic variance, the
#   allele frequencies, the fitness of immigrants or the weights of the classes of a
#   consumer; mutation, drift and gene flow act on it as on any species.
#   Several traits. Each entry of `trait_attack` may name the axis that each multiplier
#   reads (`trait`, default the first axis; a pair c(consumption = , vulnerability = ) for
#   two axes). The trophic selection gradient beta is a vector by population, with each term
#   on its axis, and the response is G %*% beta * dt (Lande 1979), added to the response to
#   the environment of basal species. Only the axes that are read are kept inside `range`.
#   Loci. Trophic selection changes each allele frequency by p (1 - p) a beta dt, with `a`
#   the effect of an allele, so that the mean changes by G beta dt with
#   G = 2 a^2 sum(p (1 - p)). `range` must contain [origin, origin + 2 a n], otherwise an
#   error.
#   Variance (decision of the user, 2026-12-20). Trophic selection is directional only: the
#   genetic variance and the linkage disequilibrium respond to the environmental part (basal
#   species), to mutation and to drift, and never to the trophic gradient. The curvature
#   term G^2 w'' dt is not in the model.
#   Immigrants. With `immigrant_selection = TRUE`, the filter on arrival is the Gaussian
#   fitness of the niche: trophic fitness does not filter immigrants, and consumers pass
#   unfiltered. With "two_class", each class c (residents, immigrants) with trait x_c has,
#   against the background set by the means of the populations,
#     w_c    = c(x_c) intake / (1 + c(x_c) busy + interf) - v(x_c) pressure
#     beta_c = c'(x_c) intake (1 + interf) / (1 + c(x_c) busy + interf)^2 - v'(x_c) pressure
#   its weight is (number of the class) * W_env(x_c) * exp(w_c dt), and the mean of the
#   offspring is the weighted mean of z_c + (g / width) d_c / per + g beta_c dt. The attack
#   rates of the population stay those of its merged mean (an approximation, declared).
#   Lottery (decision of the user, 2026-12-20). Microsites limit basal species only.
#   Consumers stay outside the microsites and are limited by food, as without a lottery.
#   With p the per capita rate of predation at the abundances n of the start of the step:
#   basal adults survive with probability (1 - mortality) exp(-p dt); basal offspring are
#   Poisson with mean r n exp(-p dt); the microsites left by the basal survivors are drawn
#   among the basal offspring only. Consumers are Poisson with mean
#   n exp((gain - m - p) dt), none survives as an adult of the lottery and all recruit
#   without a draw. With evolution, survivors and offspring both receive the trophic shift
#   g beta dt, and offspring also the environmental one. With `deterministic = TRUE` the
#   lottery takes expected values (mean field): survivors n (1 - mortality) exp(-p dt),
#   recruits offspring * min(1, vacancies / sum(offspring)), immigrants among the recruits
#   imm * rec / n. `basal = "ricker"` with a lottery is an error (the adopted default): both
#   are forms of the competition among basal species.
#   Habitat selection with `pool_from`. A site closed to a species is not a destination: the
#   emigrants that would go there do not leave, and do not pay `disperser_survival`. Those
#   that head to an open site settle if its rate is strictly greater than at home and
#   otherwise return and pay the survival. With E the emigrants of site i, d the dispersal
#   matrix, open[j] and better[i, j]:
#     immigrants of j = survival * open[j] * sum_i d[i, j] better[i, j] E[i]
#     losses of i     = E[i] * sum_j d[i, j] open[j] (1 - survival * !better[i, j])
#   Habitat selection with `evolution`. An emigrant compares its own prospects, not those of
#   the residents: the rate of species s from site i in site j is the expected per capita
#   change at the next step, in j, of an individual with the genetic state of the population
#   of i (its mean or mean vector, its genetic variance or allele frequencies), with the
#   phenotype it would express in j (z_i + b (E_j - ref)), at the abundances of j after
#   reproduction and before dispersal and against the trophic background of j set by the
#   mean phenotypes of its residents. For i = j this is the rate of the population itself.
#   Its emigrants settle in j only if rate[i -> j] > rate[i -> i]. Those that settle carry
#   the genetic state of their source, and gene flow mixes them with the residents by their
#   numbers, as with passive dispersal, through the flows that settled. All individuals of a
#   population decide alike (variance among individuals does not enter the rates), so
#   habitat selection does not sort genotypes within a population. The other options of
#   evolution_control() follow from this rule: `immigrant_selection = TRUE` filters the
#   settlers, and "two_class" takes them as the immigrant class.
#   Habitat selection with a lottery (mean field, since habitat selection needs
#   `deterministic = TRUE`). The dispersers of a basal species are its offspring, before
#   recruitment. With S the basal survivors, O the basal offspring and C the consumers of a
#   site after reproduction and before dispersal, q = min(1, V / sum(O)) and
#   V = max(microsites - sum(S), 0), the abundances the site would have without dispersal
#   are N* = S + q O for basal species and C for consumers. The rate compared is the
#   expected number of individuals at the end of the next step per disperser that settles:
#     basal:    q * ((1 - mortality) + r' q') * exp(-p' dt)
#     consumer: exp((gain' - m' - p') dt)
#   where r', gain', m' and p' are those of the next step at (N*, C), and
#   q' = min(1, V' / O') with V' = max(microsites - sum((1 - mortality) N* exp(-p' dt)), 0)
#   and O' = sum(r' N* exp(-p' dt)), sums over basal species. With evolution, r' and the
#   attack rates are those of the disperser, as in the rule above; q and q' are those of
#   the site.
#
# Design.
#   Web (T2 to T5), after tests/testthat/test-trophic-evolution.R (R, N, P of Guariento et
#   al. 2026): attack N on R 5, P on N 4, efficiency 0.1, mortality c(R = 0, N = 0.3,
#   P = 0.2), dt = 0.01, G = 0.05, trait at the start 0.5, r_max of R exp(5 dt), alpha of R
#   on R (exp(5 dt) - 1) / 5, abundances at the start c(5, 0.5, 0.2), consumption(x) = x,
#   vulnerability(x) = x^2. "One site" is two sites without dispersal.
#   Recursions are written apart in this script, with analytical derivatives; G dt <= 1e-3
#   keeps the error of the central differences of the engine below `tol_exact` in 200 steps.
#   Tolerances: tol_exact = 1e-10 (absolute for traits and frequencies, relative for
#   abundances); tol_step = 1e-12 (one step, same scales).
#   Seeds: 50101 (T1), 50201 (T2), 50301 (T3), 50401 (T4), 50501 (T5), 50601 (T6),
#   50801 (T8), 50901 (T9), 51001 (T10).
#
# Criteria, fixed and committed before implementing and running (2026-12-20):
#   T1. Off is identical. For each option O of {lottery without evolution; lottery with one
#       trait; two traits; `loci`; `immigrant_selection = TRUE`; "two_class";
#       `variance_selection = TRUE`; "sexual"}, runs with random draws on a 5 x 5 grid, 6
#       species, 150 steps, extirpation = 0.02:
#       (a) an `attack` matrix of zeros with `trait_attack` present against no `trophic`:
#           identical() abundance, history and evolution;
#       (b) a web with consumers (species 1 eats 2 and 3, attack 0.05, efficiency 0.5,
#           mortality 0.5) and constant multipliers (function(x) rep(1, length(x))) against
#           the same web without `trait_attack`: identical() abundance and history, and
#           evolution within tol_step;
#       (c) two traits with a diagonal G, the second axis with sigma = Inf and not read,
#           deterministic, ne_ratio = Inf, founder = FALSE, 200 steps: abundances and the
#           first trait equal those of the run with one trait within tol_exact.
#   T2. Several traits, engine = recursion. The prey N with two traits,
#       trait = c(consumption = 1, vulnerability = 2), G = matrix(c(0.05, 0.02, 0.02, 0.04),
#       2), deterministic, 200 steps: abundances and mean vectors follow the recursion
#       within tol_exact. Ecological: with a third trait that is not read and has covariance
#       c with trait 1, the change of trait 3 over the change of trait 1 is c / G11 at every
#       step within tol_exact, and with c = 0 trait 3 is identical() to its start.
#   T3. Loci. (a) 20 loci, effect 1 / 40, origin 0, frequency 0.5, no mutation,
#       deterministic, ne_ratio = Inf, 200 steps: frequencies, means and abundances follow
#       the recursion p (1 - p) a beta dt within tol_exact; (b) at the first step the change
#       of the mean equals that of the run without loci with genetic_var = 2 a^2 n / 4
#       within tol_step; (c) a consumer with loci and without `trait_attack`, far from the
#       "optimum" of its environment: frequencies identical() to the start after 200 steps;
#       (d) ecological: vulnerability(x) = x alone, predator present: the mean falls at
#       every step and the genetic variance of the loci does not increase once the
#       frequencies leave 0.5; (e) a `range` that does not contain [origin, origin + 2 a n]
#       is an error.
#   T4. Immigrants. (a) TRUE, one step of the state (mc_state() and the phases of
#       mc_step()), 3 sites in a line: the expected immigrants of the consumers equal
#       kernel_flow() of their emigrants and those of the basal species equal
#       immigrants_selected() without `trophic`, within tol_step; in deterministic mode the
#       immigrants are these expectations; (b) "two_class", one step, a population with a
#       share of immigrants 0.3, z of residents 0.4 and of immigrants 0.7: the mean of the
#       offspring is the formula of the model, computed apart, within tol_exact;
#       (c) "two_class" with dispersal = 0 is identical() to immigrant_selection = FALSE,
#       same seed, and classes with equal means give the response of the default within
#       tol_step; (d) ecological: with the predator and vulnerability(x) = x^2, the mean of
#       the offspring is closer to the less vulnerable class than the mean of the two
#       shifted classes weighted by their numbers alone; without the predator the two are
#       equal within tol_step.
#   T5. Variance, directional only. (a) the consumer N with mutation_var = 1e-4,
#       ne_ratio = 1, 100 steps with random draws: genetic_variance and genetic of N are
#       identical() among variance_selection = FALSE, TRUE and "sexual", same seed, and the
#       linkage disequilibrium of N is 0; (b) a basal species with `vulnerability` and
#       variance_selection = TRUE, in the two designs of P2 of
#       data-raw/validation_dormancy_evolution_2.R (ne_ratio = 1e30; ne_ratio = 1 with the
#       drift deviates repeated from the same seed): the mean (the Lande step plus
#       g beta dt) and the variance (variance_update() without a trophic term) follow the
#       recursion within tol_exact over 200 steps; (c) the same with "sexual", for the
#       variance and the disequilibrium.
#   T6. Lottery, consumers outside the microsites. (a) mean field: one site, 100 microsites,
#       two basal prey (r = 2 and 1.5), one predator (attack 0.002 and 0.001, efficiency
#       0.5, mortality 0.1, dt = 1), mortality of the lottery 0.5, deterministic, 200 steps:
#       abundances follow the recursion within tol_exact; (b) the same with a vulnerability
#       trait in prey 1 (G = 0.01, ne_ratio = Inf): the means of survivors, offspring and
#       population follow the recursion within tol_exact; (c) with random draws, 20
#       replicates of 50 steps: the sum of the basal species never exceeds the microsites,
#       and the consumers are not in that sum; (d) ecological: two prey with r = 2, 1000
#       microsites, mortality = 1, 500 of each prey and 10 predators at the start, a
#       predator that eats prey 1 only (attack 0.002, efficiency 0.5, mortality 0.1, dt = 1),
#       deterministic, 200 steps: the share of prey 1 at the end is lower than at the start;
#       with attack 0 it equals that of the start within tol_step; and the total of the prey
#       is the number of microsites at every step at which the basal offspring are at least
#       as many as the microsites;
#       (e) basal = "ricker" with a lottery gives the documented error.
#   T7. Options together (smoke, unit tests): each of the options of T1 runs with `dormancy`
#       where dormancy allows it (not with the lottery), and the lottery runs with each of
#       one trait, two traits, `loci`, "two_class" and `variance_selection`, 20 steps,
#       finite results.
#   T8. Habitat selection with evolution. One basal species unless stated, Ricker growth,
#       deterministic, threshold 0, no seeds.
#       (a) reduction: with genetic_var = 0, no plasticity and every population at the
#           optimum of the species, 4 sites with different environments, 200 steps:
#           abundances equal those of the run without `evolution` and with `r` from
#           growth_rates() within tol_exact;
#       (b) one step, two sites (environments 60 and 42, means 55 and 45, genetic_var 4,
#           dispersal 0.5, disperser_survival 0.9): immigrants, abundances and the means
#           after gene flow equal a hand calculation with the rule of the model within
#           tol_step;
#       (c) own prospects, not those of the residents: one step of a state in which the
#           rate of the residents of site 2 is greater than that of the residents of site 1,
#           and the rate in site 2 of an individual with the mean of site 1 is lower than
#           its rate at home: the immigrants of site 2 are exactly 0;
#       (d) the consumer N with consumption(x) = x and means 0.3 and 0.7 in two sites that
#           differ in the abundance of R: its rate from i in j, computed by hand with
#           c(x_i) and the resources of j, gives the immigrants of one step within tol_step;
#       (e) off: for each of one trait, two traits, `loci`, `mutation_var` with
#           variance_selection = TRUE, immigrant_selection = TRUE and "two_class", 50
#           steps: with dispersal = 0 the run is identical() to passive dispersal with
#           dispersal = 0; and with equal sites and equal starts, dispersal = 0.3, the
#           immigrants are 0 at every step and abundances and evolution are identical() to
#           those of dispersal = 0;
#       (f) ecological: two sites, environments 42 and 60, start at 50, sigma 10,
#           genetic_var 4, dispersal 0.2, 500 steps: the mean of |z - E| over the two sites
#           at the end is smaller with habitat selection than with passive dispersal.
#   T9. Habitat selection with `pool_from`. (a) `pool_from` of 1 everywhere is identical()
#       to no `pool_from`, 50 steps, three species in a chain; (b) three sites, dispersal to
#       every other site equally, site 3 closed to the species until step 11,
#       disperser_survival 0.9: until step 10 the abundance and the immigrants of site 3
#       are exactly 0, and one step from a given state equals the two formulas of the model
#       within tol_step; (c) with disperser_survival = 1, the total of the species over the
#       sites is the same before and after dispersal at every step, within tol_step
#       (relative); (d) ecological: at step 11 the immigrants of site 3 are greater than 0
#       (an empty site has the highest rate); (e) with `evolution` (one trait) and
#       `pool_from` together, (b) holds for the abundances and the mean of the founders of
#       site 3 is the mean of their sources weighted by the flows that settled, within
#       tol_step.
#   T10. Habitat selection with a lottery. Deterministic, threshold 0, no seeds.
#       (a) one step, hand calculation: one basal species, two sites, 100 microsites each,
#           mortality = 1, r = c(3, 1.5), 100 individuals in each site, dispersal 0.5,
#           disperser_survival 0.9: the rates are c(1 / 3, 2 / 3); the abundances after the
#           step are c(100, 100) and the immigrants among the recruits of site 2 are
#           135 * 100 / 277.5, and those of site 1 are 0, within tol_step;
#       (b) recursion: the web of T6 (a) in two sites that differ in the r of prey 1 (2 and
#           3), dispersal 0.2 for every species, 200 steps: abundances follow a recursion
#           written apart (mean-field lottery, the rates of the model, habitat_flow)
#           within tol_exact;
#       (c) off: equal sites and equal starts: the immigrants are 0 at every step and the
#           run is identical() to dispersal = 0;
#       (d) consumers outside the microsites: in one step of a state with the predator, the
#           rate of the consumer is exp((gain' - m' - p') dt) at (N*, C), computed apart,
#           within tol_step, and does not change when the microsites are doubled with N*
#           held (a state in which both sites have vacancies);
#       (e) ecological: two equal sites, the predator at the start in site 1 only and
#           without dispersal of its own: at step 1 the immigrants of the prey in site 1
#           are 0 and those in site 2 are greater than 0;
#       (f) with one evolving trait (vulnerability in prey 1), the run of (b) follows the
#           recursion with the rates of the disperser for abundances and means within
#           tol_exact.
#   T11. Package. The "does not yet work" stops of trophic_check_evolution(),
#       mc_setup_trophic() and mc_check_habitat() are removed (tests that each combination
#       runs); help pages of trophic_control(), evolution_control(), mc_dynamics(),
#       simulate_metacommunity(), dormancy_control() and dispersal_lineages(); NEWS; the
#       experimental article (E3); every new line covered by tests; T1 (short), T3 (a, c,
#       e), T4, T5 (a), T6 (a, e), T7, T8 (b, c, e), T9 (a, b) and T10 (a, c) as unit tests.
#
# Refusals that stay, by design: habitat selection without `deterministic = TRUE` (it works
# on expected flows), hence also with a lottery with random draws; `basal = "ricker"` with
# a lottery; `dormancy` with a lottery (see dormancy_control()). Limits of
# evolution_control() itself, with or without `trophic`: `mutation_var` and `loci` with
# several traits.
# Not covered: a trophic curvature term in the genetic variance; a trophic filter of
# immigrants; consumers in microsites; sorting of genotypes within a population by habitat
# selection; the stage structure of the lottery beyond the projection N* of the model.
# Declared before the run: the rate of habitat selection under a lottery is a choice of
# this package, without a published model behind it; with `evolution`, the lineages of
# dispersal_lineages() are separate populations and no longer share the rate of their
# species once their traits differ.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# References: Lande, R. (1979). Quantitative genetic analysis of multivariate evolution,
# applied to brain:body size allometry. Evolution, 33, 402-416.
# doi:10.1111/j.1558-5646.1979.tb04694.x
# McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The evolution of passive
# dispersal versus habitat selection have differing emergent consequences in
# metacommunities. Philosophical Transactions of the Royal Society B, 379, 20230126.
# doi:10.1098/rstb.2023.0126
# Wright, S. (1937). The distribution of gene frequencies in populations. Proceedings of
# the National Academy of Sciences, 23, 307-320. doi:10.1073/pnas.23.6.307
#
# Run from the root of the package: Rscript data-raw/validation_trophic_e3.R
# The results are saved in data-raw/validation_trophic_e3.rds.

# ⚙️ Settings ----
# =================================================================================================
dt_web <- 0.01           # T2 to T5: time step of the web
g_web <- 0.05            # T2 to T5: genetic variance G
x0 <- 0.5                # T2 to T5: trait at the start
n_exact <- 200           # steps of the runs compared with recursions
microsites <- 100        # T6, T10: microsites per site
tol_exact <- 1e-10       # recursions over `n_exact` steps
tol_step <- 1e-12        # one step
seed_t1 <- 50101         # T1: runs with random draws
seed_t2 <- 50201         # T2
seed_t3 <- 50301         # T3
seed_t4 <- 50401         # T4: states of one step
seed_t5 <- 50501         # T5: drift deviates, engine and recursion
seed_t6 <- 50601         # T6 (c): replicates with random draws
seed_t8 <- 50801         # T8
seed_t9 <- 50901         # T9
seed_t10 <- 51001        # T10

devtools::load_all(quiet = TRUE)
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
cat("\u23f1\ufe0f", stamp(), "start\n")

# 1. T1: off is identical ----
# =================================================================================================
# TODO: after phases 2 to 5 of the plan.

# 2. T2: several traits, engine = recursion ----
# =================================================================================================
# TODO: after phase 4.

# 3. T3: loci ----
# =================================================================================================
# TODO: after phase 3.

# 4. T4: immigrants ----
# =================================================================================================
# TODO: after phase 2.

# 5. T5: variance, directional only ----
# =================================================================================================
# TODO: after phase 2.

# 6. T6: lottery, consumers outside the microsites ----
# =================================================================================================
# TODO: after phase 5.

# 7. T8: habitat selection with evolution ----
# =================================================================================================
# TODO: after phase 7.

# 8. T9: habitat selection with pool_from ----
# =================================================================================================
# TODO: after phase 6.

# 9. T10: habitat selection with a lottery ----
# =================================================================================================
# TODO: after phase 8.

# 10. Results ----
# =================================================================================================
# TODO: table of criteria (pass or fail, largest deviation), saveRDS() to
# data-raw/validation_trophic_e3.rds. T7 and T11 are checked by the unit tests.
