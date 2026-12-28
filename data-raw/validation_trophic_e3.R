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
#
# Departures (2026-12-20 America/Campo_Grande): the criteria above are as they were fixed. Two
# departures from their designs, and the choices they left open, are in the dated note at the
# end of this file, below the results (T2 ecological, T5). Those of the lottery (T1 with a
# lottery, T6; 2026-12-20, second note at the end of this file): T1 (b) without evolution and
# the run with attack 0 of T6 (d). Those of habitat selection (T8 to T10; 2026-12-20, third
# note at the end of this file): the growth rates by site of T10 (f), and T10 (e), which fails.
# T1 (b') is a criterion added on 2026-12-28 (last note at the end of this file).

# ⚙️ Settings ----
# =================================================================================================
dt_web <- 0.01           # T2 to T5: time step of the web
g_web <- 0.05            # T2 to T5: genetic variance G
x0 <- 0.5                # T2 to T5: trait at the start
n_exact <- 200           # steps of the runs compared with recursions
microsites <- 100        # T6, T10: microsites per site
microsites_t1 <- 100     # T1 with a lottery: microsites per site
mortality_t1 <- 0.5      # T1 with a lottery: mortality of the adults
tol_exact <- 1e-10       # recursions over `n_exact` steps
tol_step <- 1e-12        # one step
seed_t1 <- 50101         # T1: runs with random draws
seed_t2 <- 50201         # T2
seed_t3 <- 50301         # T3
seed_t4 <- 50401         # T4: states of one step
seed_t5 <- 50501         # T5: drift deviates, engine and recursion
seed_t6 <- 50601         # T6 (c): replicates with random draws
seed_t8 <- 50801         # T8 (e): the drift deviates of `mutation_var`
seed_t9 <- 50901         # T9: not used, its runs have no random draws
seed_t10 <- 51001        # T10: not used, its runs have no random draws

devtools::load_all(quiet = TRUE)
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
cat("\u23f1\ufe0f", stamp(), "start\n")

# The web of T2 to T5 ----
# =================================================================================================
sp <- c("R", "N", "P")
attack <- matrix(0, 3, 3, dimnames = list(sp, sp))
attack["N", "R"] <- 5
attack["P", "N"] <- 4
eff <- 0.1                                   # conversion efficiency
mort <- c(R = 0, N = 0.3, P = 0.2)           # mortality of the consumers
r_res <- exp(5 * dt_web)                     # r_max of the resource
alpha_res <- (exp(5 * dt_web) - 1) / 5       # alpha of R on R
n_start <- c(R = 5, N = 0.5, P = 0.2)
alpha_web <- diag(c(alpha_res, 0, 0))
# "one site" is two sites without dispersal
initial_web <- matrix(n_start, 2, 3, byrow = TRUE, dimnames = list(NULL, sp))
both_parts <- list(N = list(consumption = function(x) x, vulnerability = function(x) x^2))
# `scale` individuals per unit of abundance: the same web with abundances times `scale` and
# attack rates and competition divided by it (T5, whose random draws need whole numbers)
web <- function(trait_attack = both_parts, deterministic = TRUE, scale = 1) {
  trophic_control(attack / scale, efficiency = eff, mortality = mort, step_length = dt_web,
                  deterministic = deterministic, threshold = 0, trait_attack = trait_attack)
}
niche <- function(optimum = c(0, x0, 0), sigma = 1, r_max = c(r_res, 1, 1)) {
  data.frame(optimum = optimum, sigma = sigma, r_max = r_max, row.names = sp)
}
# no drift and no sampling of founders unless stated
evo <- function(genetic_var = c(0, g_web, 0), ..., ne_ratio = Inf, env = c(0, 0),
                traits = niche()) {
  evolution_control(genetic_var = genetic_var, ne_ratio = ne_ratio, founder = FALSE, env = env,
                    traits = traits, ...)
}
run_web <- function(evolution, trophic = web(), n_steps = n_exact, initial = initial_web,
                    alpha = alpha_web, dispersal = 0, ...) {
  mc_dynamics(matrix(1, nrow(initial), 3), alpha, dispersal, n_steps = n_steps,
              seed_steps = numeric(0), species = sp, evolution = evolution, trophic = trophic,
              initial = initial, record_steps = seq_len(n_steps), ...)
}
state_web <- function(evolution, trophic = web(), n_steps = n_exact, initial = initial_web,
                      alpha = alpha_web, dispersal = 0, ...) {
  mc_state(matrix(1, nrow(initial), 3), alpha, dispersal, n_steps = n_steps,
           seed_steps = numeric(0), species = sp, evolution = evolution, trophic = trophic,
           initial = initial, ...)
}
# largest deviation: absolute (traits, frequencies) and relative (abundances)
gap_abs <- function(a, b) max(abs(a - b), na.rm = TRUE)
gap_rel <- function(a, b) max(abs(a / b - 1), na.rm = TRUE)
# one step of the web, written apart from the engine: abundances `n` (R, N, P) and the
# multipliers of the attack rates of N on R (`c_n`), of P on N (`v_n`) and of N on R through
# the vulnerability of R (`v_r`); `r` is the growth rate of the resource
step_web <- function(n, c_n = 1, v_n = 1, v_r = 1, r = r_res, a_nr = 5, a_pn = 4,
                     alpha = alpha_res) {
  c(R = r * n[["R"]] / (1 + alpha * n[["R"]]) * exp(-a_nr * c_n * v_r * n[["N"]] * dt_web),
    N = n[["N"]] * exp((eff * a_nr * c_n * v_r * n[["R"]] - mort[["N"]]) * dt_web) *
      exp(-a_pn * v_n * n[["P"]] * dt_web),
    P = n[["P"]] * exp((eff * a_pn * v_n * n[["N"]] - mort[["P"]]) * dt_web))
}

# 1. T1: off is identical ----
# =================================================================================================
# Runs with random draws as P1 of data-raw/validation_dormancy_evolution_2.R. The two options
# with a lottery (of the eight of T1) are run after the other six, below.
set.seed(seed_t1)
land_t1 <- landscape_grid(side = 5)
traits_t1 <- species_traits(6)
traits_t1b <- species_traits(6)
sp_t1 <- rownames(traits_t1)
alpha_t1 <- matrix(0.05, 6, 6)
env_t1 <- cbind(a = land_t1$env, b = rev(land_t1$env))
g_mv_t1 <- matrix(c(4, 1.5, 1.5, 3), 2)
run_t1 <- function(evolution, trophic, several = FALSE, lottery = FALSE) {
  set.seed(seed_t1 + 1)
  simulate_metacommunity(land_t1, if (several) list(a = traits_t1, b = traits_t1b) else
    traits_t1, alpha = alpha_t1, n_steps = 150, extirpation = 0.02,
    record_steps = seq(10, 150, 10), env = if (several) env_t1, evolution = evolution,
    trophic = trophic, recruitment = if (lottery) "lottery" else "beverton_holt",
    microsites = if (lottery) microsites_t1, mortality = if (lottery) mortality_t1 else 1)
}
# the optima of species_traits() lie between 0 and 100: 20 loci of effect 2.5 span them
options_t1 <- list(
  two_traits = evolution_control(genetic_var = g_mv_t1),
  loci = evolution_control(loci = list(n = 20, effect = 2.5, mutation = 1e-3)),
  immigrant_selection = evolution_control(genetic_var = 4, immigrant_selection = TRUE),
  two_class = evolution_control(genetic_var = 4, immigrant_selection = "two_class"),
  variance_selection = evolution_control(genetic_var = 4, mutation_var = 0.01,
                                         variance_selection = TRUE),
  variance_sexual = evolution_control(genetic_var = 4, mutation_var = 0.01,
                                      variance_selection = "sexual"))
zero_t1 <- matrix(0, 6, 6, dimnames = list(sp_t1, sp_t1))
web_t1 <- zero_t1
web_t1[sp_t1[1], sp_t1[2:3]] <- 0.05
# multipliers that depend on the trait (a) and constant ones (b); the range holds every
# trait of the run, so that no genetic mean is brought to a limit
by_trait <- stats::setNames(list(list(consumption = function(x) abs(x) / 100, range = c(-1e3, 1e3)),
                                 list(vulnerability = function(x) (x / 100)^2,
                                      range = c(-1e3, 1e3))), sp_t1[1:2])
flat <- function(x) rep(1, length(x))
constant <- stats::setNames(list(list(consumption = flat, range = c(-1e3, 1e3)),
                                 list(vulnerability = flat, range = c(-1e3, 1e3)),
                                 list(vulnerability = flat, range = c(-1e3, 1e3))), sp_t1[1:3])
# the largest absolute difference between the numbers of two `evolution` outputs
evolution_gap <- function(a, b) {
  both <- intersect(names(a), names(b))
  num <- both[vapply(both, function(x) is.numeric(a[[x]]) && is.numeric(b[[x]]), logical(1))]
  same_na <- all(vapply(num, function(x) identical(is.na(a[[x]]), is.na(b[[x]])), logical(1)))
  if (!same_na) return(Inf)
  max(vapply(num, function(x) {
    if (all(is.na(a[[x]]))) 0 else max(abs(a[[x]] - b[[x]]), na.rm = TRUE)
  }, numeric(1)))
}
t1 <- lapply(names(options_t1), function(name) {
  several <- name == "two_traits"
  evolution <- options_t1[[name]]
  none <- run_t1(evolution, NULL, several)
  zero <- run_t1(evolution, trophic_control(zero_t1, trait_attack = by_trait), several)
  fed <- run_t1(evolution, trophic_control(web_t1, efficiency = 0.5, mortality = 0.5), several)
  fed_flat <- run_t1(evolution, trophic_control(web_t1, efficiency = 0.5, mortality = 0.5,
                                                trait_attack = constant), several)
  c(a_abundance = identical(zero$abundance, none$abundance),
    a_history = identical(zero$history, none$history),
    a_evolution = identical(zero$evolution, none$evolution),
    b_abundance = identical(fed_flat$abundance, fed$abundance),
    b_history = identical(fed_flat$history, fed$history),
    b_evolution_gap = evolution_gap(fed_flat$evolution, fed$evolution),
    b_evolution_identical = identical(fed_flat$evolution, fed$evolution),
    # what the runs cover: populations left, consumers among them
    populations = sum(fed$abundance > 0), consumers = sum(fed$abundance[, sp_t1[1]] > 0),
    web_differs = !identical(fed$abundance, none$abundance))
})
names(t1) <- names(options_t1)
t1_table <- do.call(rbind, t1)
# (c) two traits, the second with sigma = Inf and not read, against one trait
niche_b <- niche(optimum = c(0, x0, 0), sigma = Inf, r_max = 1)
one_trait <- run_web(evo())
two_traits <- run_web(evo(genetic_var = list(R = diag(0, 2), N = diag(c(g_web, 0.03)),
                                             P = diag(0, 2)),
                          env = cbind(a = c(0, 0), b = c(0, 0)),
                          traits = list(a = niche(), b = niche_b)))
t1c <- c(abundance = gap_rel(two_traits$history, one_trait$history),
         trait = gap_abs(two_traits$evolution$history[, , "a", ], one_trait$evolution$history),
         # the second trait, with no covariance with the first, does not move
         second_fixed = identical(unname(two_traits$evolution$genetic[, "N", "b"]), c(x0, x0)),
         moved = abs(one_trait$evolution$genetic[1, "N"] - x0))
res_t1 <- list(table = t1_table, c = t1c,
               pass_a = all(t1_table[, c("a_abundance", "a_history", "a_evolution")] == 1),
               pass_b = all(t1_table[, c("b_abundance", "b_history")] == 1) &&
                 all(t1_table[, "b_evolution_gap"] <= tol_step),
               pass_c = all(t1c[c("abundance", "trait")] <= tol_exact))
cat("\u23f1\ufe0f", stamp(), "T1 done\n")

# T1 with a lottery: the two options left, `microsites_t1` microsites per site and mortality
# `mortality_t1` of the adults (values that the criterion did not give). Without `evolution`
# there is no `trait_attack` (it is an error), so (a) compares the `attack` matrix of zeros
# alone and (b) cannot be formed; (c) is about two traits.
options_lottery <- list(lottery = NULL, lottery_one_trait = evolution_control(genetic_var = 4))
t1_lottery <- lapply(names(options_lottery), function(name) {
  evolution <- options_lottery[[name]]
  evolving <- !is.null(evolution)
  none <- run_t1(evolution, NULL, lottery = TRUE)
  zero <- run_t1(evolution, trophic_control(zero_t1, trait_attack = if (evolving) by_trait),
                 lottery = TRUE)
  fed <- run_t1(evolution, trophic_control(web_t1, efficiency = 0.5, mortality = 0.5),
                lottery = TRUE)
  fed_flat <- if (evolving) {
    run_t1(evolution, trophic_control(web_t1, efficiency = 0.5, mortality = 0.5,
                                      trait_attack = constant), lottery = TRUE)
  }
  basal_sum <- apply(fed$history[, sp_t1[-1], , drop = FALSE], c(1, 3), sum)
  c(a_abundance = identical(zero$abundance, none$abundance),
    a_history = identical(zero$history, none$history),
    a_evolution = identical(zero$evolution, none$evolution),
    b_abundance = if (evolving) identical(fed_flat$abundance, fed$abundance) else NA,
    b_history = if (evolving) identical(fed_flat$history, fed$history) else NA,
    b_evolution_gap = if (evolving) evolution_gap(fed_flat$evolution, fed$evolution) else NA,
    b_evolution_identical = if (evolving) identical(fed_flat$evolution, fed$evolution) else NA,
    # what the runs cover: populations left, consumers among them, the fullest site (basal
    # species) at the recorded steps
    populations = sum(fed$abundance > 0), consumers = sum(fed$abundance[, sp_t1[1]] > 0),
    web_differs = !identical(fed$abundance, none$abundance), basal_max = max(basal_sum))
})
names(t1_lottery) <- names(options_lottery)
t1_lottery_table <- do.call(rbind, t1_lottery)
res_t1$lottery <- t1_lottery_table
res_t1$pass_lottery_a <- all(t1_lottery_table[, c("a_abundance", "a_history",
                                                   "a_evolution")] == 1)
# (b) with the option that has `evolution`; without it, it cannot be formed (NA)
res_t1$pass_lottery_b <- all(t1_lottery_table["lottery_one_trait",
                                              c("b_abundance", "b_history")] == 1) &&
  t1_lottery_table[["lottery_one_trait", "b_evolution_gap"]] <= tol_step
cat("\u23f1\ufe0f", stamp(), "T1 with a lottery done\n")

# T1 (b) post hoc, two traits (added 2026-12-20 America/Campo_Grande, after the first run and
# before this block was run; accepted by the author). In the run above the consumer of T1 (b)
# with two traits is extinct at step 150, so its evolution is compared only while it lived.
# Rule fixed before running: the same comparison as T1 (b) with the option "two_traits", with
# the mortality of the consumer tried in the order 0.2, 0.1 and 0.05 instead of 0.5; the first
# value with at least one population of the consumer at step 150 is used, and the criterion is
# that of T1 (b) (identical() abundance and history, evolution within tol_step). If none
# persists, this is reported as such. This is post hoc and does not replace T1 (b).
t1_posthoc <- NULL
for (m in c(0.2, 0.1, 0.05)) {
  fed <- run_t1(options_t1$two_traits, trophic_control(web_t1, efficiency = 0.5, mortality = m),
                TRUE)
  if (sum(fed$abundance[, sp_t1[1]] > 0) == 0) next
  fed_flat <- run_t1(options_t1$two_traits,
                     trophic_control(web_t1, efficiency = 0.5, mortality = m,
                                     trait_attack = constant), TRUE)
  t1_posthoc <- c(mortality = m, abundance = identical(fed_flat$abundance, fed$abundance),
                  history = identical(fed_flat$history, fed$history),
                  evolution_gap = evolution_gap(fed_flat$evolution, fed$evolution),
                  consumers = sum(fed$abundance[, sp_t1[1]] > 0))
  break
}
res_t1$posthoc_b <- t1_posthoc
res_t1$pass_posthoc_b <- !is.null(t1_posthoc) && t1_posthoc[["abundance"]] == 1 &&
  t1_posthoc[["history"]] == 1 && t1_posthoc[["evolution_gap"]] <= tol_step
print(t1_posthoc)
cat("\u23f1\ufe0f", stamp(), "T1 (b) post hoc done\n")

# T1 (b'), two traits, a consumer that persists (criterion fixed and committed 2026-12-28,
# item 2zzzh of dev/ROADMAP.md, and approved by the author before this block was run). The
# design of T1 with the option "two_traits"; the consumer eats the five other species, attack
# 0.01, efficiency 0.5, mortality 0.2. These values came from a search that looked at the
# persistence of the consumer only.
#   (i) Coverage: at step 150 the consumer is in at least 10 of the 25 sites together with at
#       least one prey, and it is present at every recorded step; without this the criterion
#       is not evaluated.
#   (ii) With `trait_attack` constant at 1, abundance and history are identical() to those of
#       the run without `trait_attack`, and evolution is within tol_step.
web_persist <- zero_t1
web_persist[sp_t1[1], sp_t1[2:6]] <- 0.01
flat_all <- stats::setNames(c(list(list(consumption = flat, range = c(-1e3, 1e3))),
                              rep(list(list(vulnerability = flat, range = c(-1e3, 1e3))), 5)),
                            sp_t1)
run_persist <- function(trait_attack = NULL) {
  run_t1(options_t1$two_traits, trophic_control(web_persist, efficiency = 0.5, mortality = 0.2,
                                                trait_attack = trait_attack), TRUE)
}
fed <- run_persist()
consumer_there <- fed$abundance[, sp_t1[1]] > 0
t1_persist <- c(sites = sum(consumer_there),
                sites_with_prey = sum(consumer_there & rowSums(fed$abundance[, sp_t1[2:6]]) > 0),
                # recorded steps, the start included if it is recorded
                fewest_sites = min(colSums(fed$history[, sp_t1[1], ] > 0)))
covered <- t1_persist[["sites_with_prey"]] >= 10 && t1_persist[["fewest_sites"]] > 0
if (covered) {
  fed_flat <- run_persist(flat_all)
  # not part of the criterion: multipliers that do depend on the trait change the run, so the
  # comparison can fail
  fed_trait <- run_persist(by_trait)
  t1_persist <- c(t1_persist, abundance = identical(fed_flat$abundance, fed$abundance),
                  history = identical(fed_flat$history, fed$history),
                  evolution_gap = evolution_gap(fed_flat$evolution, fed$evolution),
                  trait_differs = !identical(fed_trait$history, fed$history))
}
res_t1$persist_b <- t1_persist
# NA: not evaluated, for lack of coverage
res_t1$pass_persist_b <- if (covered) {
  t1_persist[["abundance"]] == 1 && t1_persist[["history"]] == 1 &&
    t1_persist[["evolution_gap"]] <= tol_step
} else {
  NA
}
print(t1_persist)
cat("\u23f1\ufe0f", stamp(), "T1 (b') done\n")

# 2. T2: several traits, engine = recursion ----
# =================================================================================================
# The recursion, written apart: N reads trait 1 for its consumption (c = x1) and trait 2 for
# its vulnerability (v = x2^2); beta = (e a_NR R, -2 x2 a_PN P, 0, ...);
# zbar' = zbar + G beta dt
recursion_mv <- function(g_matrix, k) {
  q <- nrow(g_matrix)
  n <- n_start
  x <- rep(x0, q)
  out <- list(n = matrix(NA_real_, k, 3, dimnames = list(NULL, sp)), x = matrix(NA_real_, k, q))
  for (t in seq_len(k)) {
    beta <- c(eff * 5 * n[["R"]], -2 * x[2] * 4 * n[["P"]], rep(0, q - 2))
    n <- step_web(n, c_n = x[1], v_n = x[2]^2)
    x <- x + c(g_matrix %*% beta) * dt_web
    out$n[t, ] <- n
    out$x[t, ] <- x
  }
  out
}
engine_mv <- function(g_matrix) {
  q <- nrow(g_matrix)
  axes <- paste0("t", seq_len(q))
  out <- run_web(
    evo(genetic_var = list(R = diag(0, q), N = g_matrix, P = diag(0, q)),
        env = matrix(0, 2, q, dimnames = list(NULL, axes)),
        # the growth rate of the resource is the product over the axes: r_max on the first
        traits = stats::setNames(c(list(niche()), rep(list(niche(r_max = 1)), q - 1)), axes)),
    web(list(N = list(consumption = function(x) x, vulnerability = function(x) x^2,
                      trait = c(consumption = 1, vulnerability = 2)))))
  # the two sites are the same system
  list(n = t(out$history[1, , ]), x = t(out$evolution$history[1, "N", , ]),
       sites = identical(out$history[1, , ], out$history[2, , ]))
}
g_t2 <- matrix(c(0.05, 0.02, 0.02, 0.04), 2)
eng_t2 <- engine_mv(g_t2)
rec_t2 <- recursion_mv(g_t2, n_exact)
# a third trait that no multiplier reads, with covariance `cov13` with trait 1; see the
# departures at the end of this file for its covariance with trait 2
g_third <- function(cov13) {
  cov23 <- cov13 * g_t2[1, 2] / g_t2[1, 1]
  matrix(c(g_t2[1, ], cov13, g_t2[2, ], cov23, cov13, cov23, 0.03), 3, byrow = TRUE)
}
cov13 <- 0.01
eng_t2c <- engine_mv(g_third(cov13))
eng_t2z <- engine_mv(g_third(0))
change <- function(x) diff(rbind(x0, x))
ratio <- change(eng_t2c$x)[, 3] / change(eng_t2c$x)[, 1]
res_t2 <- list(diff = c(abundance = gap_rel(eng_t2$n, rec_t2$n),
                        traits = gap_abs(eng_t2$x, rec_t2$x),
                        # the run with three traits also follows its recursion
                        traits_three = gap_abs(eng_t2c$x, recursion_mv(g_third(cov13),
                                                                       n_exact)$x),
                        ratio = max(abs(ratio - cov13 / g_t2[1, 1]))),
               third_fixed = identical(unname(eng_t2z$x[, 3]), rep(x0, n_exact)),
               moved = c(trait1 = eng_t2$x[n_exact, 1] - x0, trait2 = eng_t2$x[n_exact, 2] - x0,
                         trait3 = eng_t2c$x[n_exact, 3] - x0,
                         smallest_step_trait1 = min(abs(change(eng_t2c$x)[, 1]))),
               sites = eng_t2$sites)
res_t2$pass <- all(res_t2$diff[c("abundance", "traits")] <= tol_exact)
res_t2$pass_ecological <- res_t2$diff[["ratio"]] <= tol_exact && res_t2$third_fixed
cat("\u23f1\ufe0f", stamp(), "T2 done\n")

# 3. T3: loci ----
# =================================================================================================
n_loci <- 20
a_loci <- 1 / 40
loci_t3 <- list(n = n_loci, effect = a_loci, mutation = 0, origin = 0, frequency = 0.5)
# every species carries the loci, at frequency 0.5 (mean 0.5), so the environment is 0.5: the
# resource, the only species that the environment selects, starts at its optimum
evo_loci <- function(env = c(0.5, 0.5)) {
  evolution_control(loci = loci_t3, ne_ratio = Inf, founder = FALSE, env = env, traits = niche())
}
# the engine, step by step: abundances, means and frequencies of site 1
engine_loci <- function(trait_attack, env = c(0.5, 0.5), k = n_exact, initial = initial_web) {
  st <- state_web(evo_loci(env), web(trait_attack), n_steps = k, initial = initial)
  kept <- which(initial[1, ] > 0)
  out <- list(n = matrix(NA_real_, k, 3, dimnames = list(NULL, sp)),
              x = matrix(NA_real_, k, 3, dimnames = list(NULL, sp)),
              g = matrix(NA_real_, k, 3, dimnames = list(NULL, sp)),
              p = array(NA_real_, c(k, 3, n_loci), list(NULL, sp, NULL)))
  for (t in seq_len(k)) {
    mc_step(st, t)
    out$n[t, kept] <- st$n[1, ]
    out$x[t, ] <- st$z[1, ]
    out$g[t, ] <- st$vg[1, ]
    out$p[t, , ] <- st$lp[1, , ]
  }
  out$sites <- identical(st$lp[1, , ], st$lp[2, , ])
  out
}
# The recursion, written apart. N (c = x, v = x^2): p' = p + p (1 - p) a beta dt with
# beta = e a_NR R - 2 x a_PN P and x = 2 a sum(p). R, selected by the environment E with
# V = sigma^2 + G, G = 2 a^2 sum(p (1 - p)) and d = E - x (Wright 1937):
# p' = p + p (1 - p) (a d / V - a^2 (1 - 2 p) / (2 V) (1 - d^2 / V)), and it grows at
# r_max sqrt(sigma^2 / V) exp(-d^2 / (2 V)). P has no trait_attack: its frequencies stay
recursion_loci <- function(k, env = 0.5) {
  n <- n_start
  p_n <- p_r <- rep(0.5, n_loci)
  out <- list(n = matrix(NA_real_, k, 3, dimnames = list(NULL, sp)), x = numeric(k),
              p = matrix(NA_real_, k, n_loci), p_r = matrix(NA_real_, k, n_loci))
  for (t in seq_len(k)) {
    x <- 2 * a_loci * sum(p_n)
    x_r <- 2 * a_loci * sum(p_r)
    width <- 1 + 2 * a_loci^2 * sum(p_r * (1 - p_r))
    d <- env - x_r
    beta <- eff * 5 * n[["R"]] - 2 * x * 4 * n[["P"]]
    n <- step_web(n, c_n = x, v_n = x^2, r = r_res * sqrt(1 / width) * exp(-d^2 / (2 * width)))
    p_n <- p_n + p_n * (1 - p_n) * a_loci * beta * dt_web
    p_r <- p_r + p_r * (1 - p_r) * (a_loci * d / width -
                                      a_loci^2 * (1 - 2 * p_r) / (2 * width) * (1 - d^2 / width))
    out$n[t, ] <- n
    out$x[t] <- 2 * a_loci * sum(p_n)
    out$p[t, ] <- p_n
    out$p_r[t, ] <- p_r
  }
  out
}
eng_t3 <- engine_loci(both_parts)
rec_t3 <- recursion_loci(n_exact)
# (b) the first step against the run without loci, with G = 2 a^2 n / 4
first_loci <- eng_t3$x[1, "N"] - x0
first_plain <- run_web(evo(genetic_var = c(0, 2 * a_loci^2 * n_loci / 4, 0)),
                       n_steps = 1)$evolution$genetic[1, "N"] - x0
# (c) the consumer P, with loci and without trait_attack, far from the environment (2)
eng_t3c <- engine_loci(both_parts, env = c(2, 2))
# (d) vulnerability(x) = x alone, with the predator
eng_t3d <- engine_loci(list(N = list(vulnerability = function(x) x)))
# (e) a range that does not hold every mean that the loci can give
t3e <- tryCatch({
  run_web(evolution_control(loci = utils::modifyList(loci_t3, list(effect = 1 / 20)),
                            ne_ratio = Inf, founder = FALSE, env = c(0.5, 0.5),
                            traits = niche()), n_steps = 1)
  "no error"
}, error = conditionMessage)
res_t3 <- list(
  a = c(abundance = gap_rel(eng_t3$n, rec_t3$n), mean = gap_abs(eng_t3$x[, "N"], rec_t3$x),
        frequency = gap_abs(eng_t3$p[, "N", ], rec_t3$p),
        frequency_resource = gap_abs(eng_t3$p[, "R", ], rec_t3$p_r)),
  moved = c(mean = eng_t3$x[n_exact, "N"] - x0, frequency = eng_t3$p[n_exact, "N", 1] - 0.5),
  sites = eng_t3$sites,
  b = c(loci = unname(first_loci), plain = unname(first_plain),
        diff = unname(abs(first_loci - first_plain))),
  c = c(identical = all(eng_t3c$p[, "P", ] == 0.5) &&
          identical(eng_t3c$p[n_exact, "P", ], rep(0.5, n_loci)),
        # the resource, in the same run, is selected by the environment
        resource_moved = eng_t3c$x[n_exact, "R"] - x0),
  d = c(mean_falls = all(diff(c(x0, eng_t3d$x[, "N"])) < 0),
        variance_not_increasing = all(diff(c(2 * a_loci^2 * n_loci / 4,
                                             eng_t3d$g[, "N"])) <= 0),
        mean_end = eng_t3d$x[n_exact, "N"], variance_end = eng_t3d$g[n_exact, "N"]),
  e = t3e)
res_t3$pass <- c(a = all(res_t3$a[c("abundance", "mean", "frequency")] <= tol_exact),
                 b = res_t3$b[["diff"]] <= tol_step, c = res_t3$c[["identical"]] == 1,
                 d = all(res_t3$d[c("mean_falls", "variance_not_increasing")] == 1),
                 e = grepl("must contain", t3e))
cat("\u23f1\ufe0f", stamp(), "T3 done\n")

# 4. T4: immigrants ----
# =================================================================================================
# (a) immigrant_selection = TRUE: three sites in a line with different environments, every
# species with genetic variance, five steps so that the populations differ, then the phases
# of a step up to immigration
line <- landscape_points(cbind(0:2, 0), env = c(0, 0.5, 1), disp_scale = 1)
initial_3 <- matrix(n_start, 3, 3, byrow = TRUE, dimnames = list(NULL, sp))
g_t4 <- c(0.02, g_web, 0.03)
state_t4a <- function() {
  st <- state_web(evo(genetic_var = g_t4, env = line$env, immigrant_selection = TRUE),
                  n_steps = 6, initial = initial_3, dispersal = 0.1,
                  disp_matrix = line$dispersal)
  for (t in 1:5) mc_step(st, t)
  assign("step", 6, envir = st)
  mc_step_seeds(st)
  mc_step_prune(st)
  mc_step_dormancy(st)
  mc_step_growth(st)
  mc_step_reproduce(st)
  mc_step_select(st)
  mc_step_emigrate(st)
  mc_step_immigrate(st)
  st
}
st_4a <- state_t4a()
# the same filter without `trophic`: the width of selection of every species is finite
plain_4a <- immigrants_selected(
  st_4a$em_to, st_4a$za, st_4a$pa, st_4a$e_now,
  matrix(g_t4 + 1, 3, 3, byrow = TRUE), st_4a$disp_matrix, matrix(g_t4, 3, 3, byrow = TRUE))
flow_4a <- kernel_flow(st_4a$disp_matrix, st_4a$em_to)
res_t4a <- c(consumers = gap_rel(st_4a$sel$lambda[, 2:3], flow_4a[, 2:3]),
             basal = gap_rel(st_4a$sel$lambda[, 1], plain_4a$lambda[, 1]),
             deterministic = identical(st_4a$imm, st_4a$sel$lambda),
             # the filter bites on the basal species and would bite on the consumers
             basal_filtered = 1 - sum(st_4a$sel$lambda[, 1]) / sum(flow_4a[, 1]),
             consumers_if_filtered = 1 - sum(plain_4a$lambda[, 2:3]) / sum(flow_4a[, 2:3]))
# (b) "two_class": one step of a state in which N holds 30% of immigrants with mean 0.7 and
# residents with mean 0.4, without dispersal; the formula of the model, computed apart
share <- 0.3
z_res <- 0.4
z_imm <- 0.7
class_step <- function(trait_attack = both_parts, selection = "two_class", start = n_start,
                       means = c(z_res, z_imm)) {
  st <- state_web(evo(immigrant_selection = selection), web(trait_attack), n_steps = 1,
                  initial = matrix(start, 2, 3, byrow = TRUE, dimnames = list(NULL, sp)))
  col <- match("N", sp[start > 0])
  st$z[, 2] <- (1 - share) * means[1] + share * means[2]
  if (selection == "two_class") {
    st$imm_share[, 2] <- share
    st$imm_z[, 2] <- means[2]
  }
  mc_step(st, 1)
  c(z = st$z[1, 2], n = st$n[1, col])
}
# the classes of N against the background set by the merged mean: `cons` says whether its
# consumption depends on the trait (c = x) or not (c = 1); v = x^2
class_formula <- function(means, start = n_start, cons = TRUE) {
  w <- (if (cons) means else 1) * eff * 5 * start[["R"]] - means^2 * 4 * start[["P"]]
  beta <- (if (cons) eff * 5 * start[["R"]] else 0) - 2 * means * 4 * start[["P"]]
  shifted <- means + g_web * beta * dt_web
  weight <- c(1 - share, share) * exp(w * dt_web)
  c(model = sum(weight * shifted) / sum(weight),
    numbers = sum(c(1 - share, share) * shifted), shifted_res = shifted[1])
}
eng_4b <- class_step()
hand_4b <- class_formula(c(z_res, z_imm))
# (c) off: without dispersal, and with classes of equal means
run_4c <- function(selection) {
  set.seed(seed_t4)
  run_web(evo(immigrant_selection = selection, ne_ratio = 1), web(deterministic = FALSE,
                                                                  scale = 100),
          n_steps = 100, initial = initial_web * 100, alpha = alpha_web / 100)
}
off_two <- run_4c("two_class")
off_none <- run_4c(FALSE)
equal_two <- class_step(means = c(0.49, 0.49))
equal_none <- class_step(selection = FALSE, means = c(0.49, 0.49))
# (d) ecological: vulnerability alone, with and without the predator
only_v <- list(N = list(vulnerability = function(x) x^2))
no_predator <- c(R = 5, N = 0.5, P = 0)
eng_4d <- class_step(only_v)
hand_4d <- class_formula(c(z_res, z_imm), cons = FALSE)
eng_4d0 <- class_step(only_v, start = no_predator)
hand_4d0 <- class_formula(c(z_res, z_imm), start = no_predator, cons = FALSE)
res_t4 <- list(
  a = res_t4a,
  b = c(engine = eng_4b[["z"]], model = hand_4b[["model"]],
        diff = abs(eng_4b[["z"]] - hand_4b[["model"]]),
        # what the classes change: the response of the merged mean, with the default
        merged = class_step(selection = FALSE)[["z"]]),
  c = c(no_dispersal = identical(off_two[c("abundance", "history")],
                                 off_none[c("abundance", "history")]) &&
          identical(off_two$evolution[c("genetic", "history", "phenotype")],
                    off_none$evolution[c("genetic", "history", "phenotype")]),
        populations = sum(off_two$abundance > 0),
        equal_means = abs(equal_two[["z"]] - equal_none[["z"]])),
  d = c(engine = eng_4d[["z"]], numbers = hand_4d[["numbers"]],
        less_vulnerable = hand_4d[["shifted_res"]],
        closer = abs(eng_4d[["z"]] - hand_4d[["shifted_res"]]) <
          abs(hand_4d[["numbers"]] - hand_4d[["shifted_res"]]),
        engine_vs_model = abs(eng_4d[["z"]] - hand_4d[["model"]]),
        no_predator = abs(eng_4d0[["z"]] - hand_4d0[["numbers"]])))
res_t4$pass <- c(a = all(res_t4a[c("consumers", "basal")] <= tol_step) &&
                   res_t4a[["deterministic"]] == 1,
                 b = res_t4$b[["diff"]] <= tol_exact,
                 c = res_t4$c[["no_dispersal"]] == 1 && res_t4$c[["equal_means"]] <= tol_step,
                 d = res_t4$d[["closer"]] == 1 && res_t4$d[["no_predator"]] <= tol_step)
cat("\u23f1\ufe0f", stamp(), "T4 done\n")

# 5. T5: variance, directional only ----
# =================================================================================================
# The web in individuals (`scale_t5` per unit of abundance): see the departures at the end of
# this file.
scale_t5 <- 100
v_mut <- 1e-4
start_t5 <- initial_web * scale_t5
# (a) the consumer N, with random draws
run_5a <- function(selection) {
  set.seed(seed_t5)
  st <- state_web(evo(mutation_var = c(0, v_mut, 0), variance_selection = selection,
                      ne_ratio = 1),
                  web(deterministic = FALSE, scale = scale_t5), n_steps = 100,
                  initial = start_t5, alpha = alpha_web / scale_t5)
  ld <- numeric(0)
  for (t in 1:100) {
    mc_step(st, t)
    if (!is.null(st$vd)) ld <- c(ld, st$vd[, 2])
  }
  out <- mc_finish(st)
  list(genetic = out$evolution$genetic[, "N"],
       variance = out$evolution$genetic_variance[, "N"], abundance = out$abundance, ld = ld)
}
t5a <- lapply(list(none = FALSE, clonal = TRUE, sexual = "sexual"), run_5a)
res_t5a <- c(genetic = identical(t5a$none$genetic, t5a$clonal$genetic) &&
               identical(t5a$none$genetic, t5a$sexual$genetic),
             variance = identical(t5a$none$variance, t5a$clonal$variance) &&
               identical(t5a$none$variance, t5a$sexual$variance),
             ld_zero = all(t5a$sexual$ld == 0, na.rm = TRUE),
             ld_values = sum(!is.na(t5a$sexual$ld)),
             # what the run covers: the variance and the mean of N moved
             variance_end = unname(t5a$none$variance[1]),
             mean_moved = unname(t5a$none$genetic[1] - x0),
             abundance_n = unname(t5a$none$abundance[1, "N"]))
# (b), (c) the basal species R with vulnerability(x) = x^2, selected by the environment `env_t5`
# too; N and P without trait_attack and without genetic variance. The recursion, written apart:
#   V = G + sigma^2; r = r_max sqrt(sigma^2 / V) exp(-(E - x)^2 / (2 V))
#   R' = r R / (1 + alpha R) exp(-a_NR x^2 N dt); N and P as in the web, with v_R = x^2
#   x' = x + G / V (E - x) - G 2 x a_NR N dt + deviate sqrt(G / (nu R')), kept in [0, 1]
#   keep = 1 - 1 / (2 nu R')
#   clonal: G' = G keep + Vm - G^2 / V
#   sexual: genic = (G - d) keep + Vm; d' = d keep / 2 - G^2 / (2 V), between -genic and 0;
#           G' = genic + d'
env_t5 <- 0.3
basal_v <- list(R = list(vulnerability = function(x) x^2))
recursion_5 <- function(k, nu, selection, deviates) {
  n <- n_start * scale_t5
  x <- x0
  g <- g_web
  ld <- 0
  out <- matrix(NA_real_, k, 6, dimnames = list(NULL, c("R", "N", "P", "x", "g", "ld")))
  for (t in seq_len(k)) {
    width <- g + 1
    beta <- -2 * x * (5 / scale_t5) * n[["N"]]
    n <- step_web(n, v_r = x^2, r = r_res * sqrt(1 / width) * exp(-(env_t5 - x)^2 / (2 * width)),
                  a_nr = 5 / scale_t5, a_pn = 4 / scale_t5, alpha = alpha_res / scale_t5)
    x <- x + g / width * (env_t5 - x) + g * beta * dt_web +
      deviates[t] * sqrt(g / (nu * n[["R"]]))
    x <- min(max(x, 0), 1)
    keep <- max(1 - 1 / (2 * nu * n[["R"]]), 0)
    if (selection == "sexual") {
      genic <- max((g - ld) * keep + v_mut, 0)
      ld <- max(min(ld * keep / 2 - g^2 / (2 * width), 0), -genic)
      g <- genic + ld
    } else {
      g <- max(g * keep + v_mut - g^2 / width, 0)
    }
    out[t, ] <- c(n, x, g, ld)
  }
  out
}
engine_5 <- function(k, nu, selection) {
  st <- state_web(evo(genetic_var = c(g_web, 0, 0), mutation_var = c(v_mut, 0, 0),
                      variance_selection = selection, ne_ratio = nu, env = rep(env_t5, 2),
                      traits = niche(optimum = c(x0, 0, 0))),
                  web(basal_v, scale = scale_t5), n_steps = k, initial = start_t5,
                  alpha = alpha_web / scale_t5)
  out <- matrix(NA_real_, k, 6, dimnames = list(NULL, c("R", "N", "P", "x", "g", "ld")))
  # the drift deviates of the engine: one per population of R and step, the only draws
  set.seed(seed_t5)
  for (t in seq_len(k)) {
    mc_step(st, t)
    out[t, ] <- c(st$n[1, ], st$z[1, 1], st$vg[1, 1], if (is.null(st$vd)) 0 else st$vd[1, 1])
  }
  out
}
designs_t5 <- expand.grid(ne_ratio = c(1e30, 1), selection = c("clonal", "sexual"),
                          stringsAsFactors = FALSE)
t5bc <- lapply(seq_len(nrow(designs_t5)), function(i) {
  nu <- designs_t5$ne_ratio[i]
  selection <- designs_t5$selection[i]
  eng <- engine_5(n_exact, nu, if (selection == "clonal") TRUE else selection)
  set.seed(seed_t5)
  # the engine draws for the two sites at each step: the recursion follows site 1
  deviates <- matrix(stats::rnorm(2 * n_exact), n_exact, 2, byrow = TRUE)[, 1]
  rec <- recursion_5(n_exact, nu, selection, deviates)
  c(abundance = gap_rel(eng[, 1:3], rec[, 1:3]), mean = gap_abs(eng[, "x"], rec[, "x"]),
    variance = gap_abs(eng[, "g"], rec[, "g"]), ld = gap_abs(eng[, "ld"], rec[, "ld"]),
    # what the run covers
    variance_end = eng[n_exact, "g"], ld_end = eng[n_exact, "ld"],
    mean_end = eng[n_exact, "x"], mean_min = min(eng[, "x"]), mean_max = max(eng[, "x"]),
    largest_deviate = max(abs(deviates) * sqrt(rec[, "g"] / (nu * rec[, "R"]))))
})
t5_table <- cbind(designs_t5, do.call(rbind, t5bc))
res_t5 <- list(a = res_t5a, table = t5_table,
               pass = c(a = all(res_t5a[c("genetic", "variance", "ld_zero")] == 1),
                        b = all(t5_table[t5_table$selection == "clonal",
                                         c("abundance", "mean", "variance")] <= tol_exact),
                        c = all(t5_table[t5_table$selection == "sexual",
                                         c("abundance", "mean", "variance", "ld")] <=
                                  tol_exact)))
cat("\u23f1\ufe0f", stamp(), "T5 done\n")

# 6. T6: lottery, consumers outside the microsites ----
# =================================================================================================
# The web: two basal prey and one predator in one site, without dispersal. At the start, 50
# of each prey and 10 predators (values that the criterion did not give, in the proportions
# of (d)).
sp_6 <- c("B1", "B2", "C")
r_6 <- c(2, 1.5)                 # growth rates (fecundities) of the prey
a_6 <- c(0.002, 0.001)           # attack rates of the predator on each prey
eff_6 <- 0.5
mort_6 <- 0.1                    # mortality of the predator
death_6 <- 0.5                   # mortality of the adults in the lottery
start_6 <- c(B1 = 50, B2 = 50, C = 10)
web_6 <- function(attack = a_6, deterministic = TRUE, trait_attack = NULL, ...) {
  a <- matrix(0, 3, 3, dimnames = list(sp_6, sp_6))
  a["C", c("B1", "B2")] <- attack
  trophic_control(a, efficiency = eff_6, mortality = mort_6, step_length = 1,
                  deterministic = deterministic, threshold = 0, trait_attack = trait_attack, ...)
}
args_6 <- function(trophic, n_steps, start = start_6, r = c(r_6, 1), sites = microsites,
                   death = death_6, evolution = NULL) {
  list(matrix(r, 1, 3), matrix(0, 3, 3), 0, n_steps = n_steps, seed_steps = numeric(0),
       species = sp_6, trophic = trophic, evolution = evolution,
       initial = matrix(start, 1, 3, dimnames = list(NULL, sp_6)), recruitment = "lottery",
       microsites = sites, mortality = death)
}
run_6 <- function(trophic = web_6(), n_steps = n_exact, ...) {
  do.call(mc_dynamics, c(args_6(trophic, n_steps, ...), list(record_steps = seq_len(n_steps))))
}
# one step of the mean-field lottery, written apart: abundances `n` (B1, B2, C), growth rates
# `r` and vulnerability multipliers `v` of the two prey. Returns the abundances after the step
# and the survivors `s`, the offspring `o` and the recruits of the two prey
step_6 <- function(n, r = r_6, v = c(1, 1), attack = a_6, sites = microsites, death = death_6) {
  p <- attack * v * n[[3]]
  gain <- eff_6 * sum(attack * v * n[1:2])
  s <- n[1:2] * (1 - death) * exp(-p)
  o <- r * n[1:2] * exp(-p)
  vacant <- max(sites - sum(s), 0)
  recruits <- o * min(1, vacant / sum(o))
  list(n = c(s + recruits, n[[3]] * exp(gain - mort_6)), s = s, o = o, recruits = recruits)
}
# (a) mean field, without evolution
eng_6a <- t(run_6()$history[1, , ])
rec_6a <- matrix(NA_real_, n_exact, 3, dimnames = list(NULL, sp_6))
full_6a <- logical(n_exact)
n <- start_6
for (t in seq_len(n_exact)) {
  one <- step_6(n)
  full_6a[t] <- sum(one$o) > max(microsites - sum(one$s), 0)
  n <- rec_6a[t, ] <- one$n
}
res_t6a <- c(abundance = gap_rel(eng_6a, rec_6a),
             # what the run covers: steps at which the offspring outnumber the vacancies, the
             # abundances at the end
             steps_full = sum(full_6a), end = eng_6a[n_exact, ])
# (b) the same with a vulnerability trait in prey 1: v(x) = x^2, G = 0.01, trait 0.5 at the
# start (the optimum of its niche), sigma 1, in an environment of 0.3, so that the environment
# selects the offspring too; prey 2 has no genetic variance and sits at its optimum. The
# recursion, written apart (V = G + sigma^2, d = E - x, beta = -2 x a_1 C):
#   r_1 = r_max sqrt(sigma^2 / V) exp(-d^2 / (2 V))
#   survivors x + G beta dt; offspring x + G d / V + G beta dt
#   x' = (S_1 survivors + recruits_1 offspring) / (S_1 + recruits_1), kept in [0, 1]
g_6 <- 0.01
env_6 <- 0.3
evo_6 <- evolution_control(genetic_var = c(g_6, 0, 0), ne_ratio = Inf, founder = FALSE,
                           env = env_6,
                           traits = data.frame(optimum = c(x0, env_6, 0), sigma = 1,
                                               r_max = c(r_6, 1), row.names = sp_6))
vulnerable_6 <- list(B1 = list(vulnerability = function(x) x^2))
st_6b <- do.call(mc_state, args_6(web_6(trait_attack = vulnerable_6), n_exact,
                                  evolution = evo_6))
eng_6b <- matrix(NA_real_, n_exact, 6,
                 dimnames = list(NULL, c(sp_6, "survivors", "offspring", "population")))
for (t in seq_len(n_exact)) {
  # the phases of mc_step(), to read the means of survivors and offspring on the way
  assign("step", t, envir = st_6b)
  mc_step_seeds(st_6b)
  mc_step_prune(st_6b)
  mc_step_dormancy(st_6b)
  mc_step_growth(st_6b)
  mc_step_reproduce(st_6b)
  z_survivors <- st_6b$z_surv[1, 1]
  mc_step_select(st_6b)
  z_offspring <- st_6b$za[1, 1]
  mc_step_emigrate(st_6b)
  mc_step_recruit(st_6b)
  mc_step_losses(st_6b)
  mc_step_store(st_6b)
  mc_step_colonisation(st_6b)
  mc_step_record(st_6b)
  eng_6b[t, ] <- c(st_6b$n[1, ], z_survivors, z_offspring, st_6b$z[1, 1])
}
rec_6b <- eng_6b
n <- start_6
x <- x0
for (t in seq_len(n_exact)) {
  width <- g_6 + 1
  d <- env_6 - x
  beta <- -2 * x * a_6[1] * n[[3]]
  one <- step_6(n, r = c(r_6[1] * sqrt(1 / width) * exp(-d^2 / (2 * width)), r_6[2]),
                v = c(x^2, 1))
  z_survivors <- x + g_6 * beta
  z_offspring <- x + g_6 / width * d + g_6 * beta
  x <- (one$s[1] * z_survivors + one$recruits[1] * z_offspring) / (one$s[1] + one$recruits[1])
  x <- min(max(x, 0), 1)
  n <- one$n
  rec_6b[t, ] <- c(n, z_survivors, z_offspring, x)
}
# the same run through mc_dynamics(): the phases above are those of mc_step()
whole_6b <- run_6(web_6(trait_attack = vulnerable_6), evolution = evo_6)
res_t6b <- c(abundance = gap_rel(eng_6b[, sp_6], rec_6b[, sp_6]),
             survivors = gap_abs(eng_6b[, "survivors"], rec_6b[, "survivors"]),
             offspring = gap_abs(eng_6b[, "offspring"], rec_6b[, "offspring"]),
             population = gap_abs(eng_6b[, "population"], rec_6b[, "population"]),
             phases_are_the_step = identical(unname(t(whole_6b$history[1, , ])),
                                             unname(eng_6b[, sp_6])) &&
               identical(unname(whole_6b$evolution$history[1, "B1", ]),
                         unname(eng_6b[, "population"])),
             # what the run covers: the trait at the end and how far survivors and offspring
             # were apart
             trait_end = eng_6b[n_exact, "population"],
             largest_split = max(abs(eng_6b[, "survivors"] - eng_6b[, "offspring"])))
# (c) random draws: 20 replicates of 50 steps of the web of (a)
set.seed(seed_t6)
t6c <- vapply(1:20, function(i) {
  h <- run_6(web_6(deterministic = FALSE), n_steps = 50)$history[1, , ]
  c(basal_max = max(colSums(h[c("B1", "B2"), ])), all_max = max(colSums(h)),
    # steps at which the basal species fit and all the species together would not
    over = sum(colSums(h) > microsites & colSums(h[c("B1", "B2"), ]) <= microsites),
    predators_end = h[["C", 50]])
}, numeric(4))
res_t6c <- c(basal_max = max(t6c["basal_max", ]), all_max = max(t6c["all_max", ]),
             steps_over = sum(t6c["over", ]), replicates_over = sum(t6c["over", ] > 0),
             predators_end_min = min(t6c["predators_end", ]))
# (d) ecological: two prey with r = 2, 1000 microsites, mortality = 1, a predator that eats
# prey 1 only. With attack 0 no species has prey, so the predator would be a basal species of
# trophic_control() and its 10 individuals would not fit in the microsites: that run starts
# without it (see the departures at the end of this file)
sites_6d <- 1000
run_6d <- function(attack, predators) {
  t(run_6(web_6(attack = c(attack, 0)), start = c(500, 500, predators), r = c(2, 2, 1),
          sites = sites_6d, death = 1)$history[1, , ])
}
eng_6d <- run_6d(0.002, 10)
eng_6d0 <- run_6d(0, 0)
share_6d <- function(h) h[, "B1"] / (h[, "B1"] + h[, "B2"])
# the basal offspring of each step, computed apart from the abundances at its start
before_6d <- rbind(c(500, 500, 10), eng_6d[-n_exact, ])
offspring_6d <- 2 * before_6d[, 1] * exp(-0.002 * before_6d[, 3]) + 2 * before_6d[, 2]
enough_6d <- offspring_6d >= sites_6d
total_6d <- eng_6d[, "B1"] + eng_6d[, "B2"]
res_t6d <- c(share_start = 0.5, share_end = share_6d(eng_6d)[[n_exact]],
             share_min = min(share_6d(eng_6d)),
             share_off = max(abs(share_6d(eng_6d0) - 0.5)),
             steps_enough = sum(enough_6d),
             total_gap = if (any(enough_6d)) gap_rel(total_6d[enough_6d], sites_6d) else NA,
             # what the run covers: the total where the offspring do not fill the microsites
             total_min = min(total_6d), predators_max = max(eng_6d[, "C"]),
             predators_end = eng_6d[n_exact, "C"])
# (e) basal = "ricker" with a lottery
t6e <- tryCatch({
  run_6(web_6(basal = "ricker"), n_steps = 1)
  "no error"
}, error = conditionMessage)
res_t6 <- list(a = res_t6a, b = res_t6b, c = res_t6c, d = res_t6d, e = t6e)
res_t6$pass <- c(a = res_t6a[["abundance"]] <= tol_exact,
                 b = all(res_t6b[c("abundance", "survivors", "offspring", "population")] <=
                           tol_exact),
                 c = res_t6c[["basal_max"]] <= microsites && res_t6c[["steps_over"]] > 0,
                 d = res_t6d[["share_end"]] < res_t6d[["share_start"]] &&
                   res_t6d[["share_off"]] <= tol_step && res_t6d[["steps_enough"]] > 0 &&
                   res_t6d[["total_gap"]] <= tol_step,
                 e = grepl("ricker", t6e) && grepl("lottery", t6e))
cat("\u23f1\ufe0f", stamp(), "T6 done\n")

# 7. T8: habitat selection with evolution ----
# =================================================================================================
# One basal species `a` with Ricker growth, n' = r n exp(-alpha n), in an implicit landscape
# (the emigrants of a site head to every other site equally). Values that the criteria did not
# give: optimum 50, sigma 10, r_max 3, alpha 0.01, disperser_survival 0.9 unless stated, no
# plasticity, no drift and no sampling of founders (ne_ratio = Inf, founder = FALSE).
alpha_8 <- 0.01
sigma_8 <- 10
rmax_8 <- 3
optimum_8 <- 50
ricker_8 <- trophic_control(matrix(0, 1, 1, dimnames = list("a", "a")), basal = "ricker",
                            deterministic = TRUE, threshold = 0)
traits_8 <- data.frame(optimum = optimum_8, sigma = sigma_8, r_max = rmax_8, row.names = "a")
evo_8 <- function(genetic_var, env, ...) {
  evolution_control(genetic_var = genetic_var, ne_ratio = Inf, founder = FALSE, env = env,
                    traits = traits_8, ...)
}
args_8 <- function(env, evolution, initial, dispersal, n_steps, rule = "habitat_selection",
                   survival = 0.9, r = matrix(1, length(env), 1), ...) {
  list(r, matrix(alpha_8), dispersal, n_steps = n_steps, seed_steps = numeric(0),
       species = "a", evolution = evolution, trophic = ricker_8,
       initial = matrix(initial, length(env), 1, dimnames = list(NULL, "a")),
       dispersal_rule = rule, disperser_survival = survival, ...)
}
run_8 <- function(..., n_steps) {
  do.call(mc_dynamics, c(args_8(..., n_steps = n_steps), list(record_steps = seq_len(n_steps))))
}
# the phases of mc_step() without a lottery, one step of the state `st`: returns what the
# criteria read on the way (the rates compared, the emigrants that head out, the abundances
# before dispersal, the losses and the immigrants)
phases <- function(st, t) {
  assign("step", t, envir = st)
  mc_step_seeds(st)
  mc_step_prune(st)
  mc_step_dormancy(st)
  mc_step_growth(st)
  mc_step_reproduce(st)
  mc_step_select(st)
  mc_step_emigrate(st)
  out <- list(fit = st$fit, before = st$n, heading = st$em, imm = 0 * st$n, lost = 0 * st$n)
  if (any(st$tot > 0)) {
    mc_step_immigrate(st)
    mc_step_gene_flow(st)
    st$n <- st$n - st$em + st$imm
    out$imm <- st$imm + 0 * st$n
    out$lost <- st$em
  }
  if (st$lottery) mc_step_recruit(st)
  mc_step_losses(st)
  mc_step_store(st)
  mc_step_colonisation(st)
  mc_step_record(st)
  # with a lottery, the immigrants among the recruits
  out$recruited <- st$imm + 0 * st$n
  out$n <- st$n
  out$z <- st$z
  out
}
# one step of the species in sites with environments `env`, written apart from the engine:
# abundances `n`, genetic means `z` and genetic variance `g` (V = g + sigma^2):
#   offspring r(z_i, E_i) n_i exp(-alpha n_i),
#   r(z, E) = r_max sqrt(sigma^2 / V) exp(-(E - z)^2 / (2 V))
#   z_i' = z_i + (g / V) (E_i - z_i)
#   rate[i, j] = r(z_i', E_j) exp(-alpha offspring_j); better[i, j] = rate[i, j] > rate[i, i]
# and the two formulas of the model for the immigrants and the losses, with `open` sites
step_8 <- function(n, z, env, g, dispersal, survival = 0.9, open = rep(TRUE, length(n))) {
  m <- length(n)
  v <- g + sigma_8^2
  grow <- function(z, e) rmax_8 * sqrt(sigma_8^2 / v) * exp(-(e - z)^2 / (2 * v))
  z <- ifelse(n > 0, z, 0)
  born <- grow(z, env) * n * exp(-alpha_8 * n)
  z1 <- z + g / v * (env - z)
  rate <- outer(z1, env, grow) * rep(exp(-alpha_8 * born), each = m)
  better <- rate > diag(rate)
  d <- (1 - diag(m)) / (m - 1) * rep(open, each = m)
  heading <- dispersal * born
  settled <- survival * d * better * heading
  lost <- heading * rowSums(d * (1 - survival * !better))
  imm <- colSums(settled)
  res <- born - lost
  list(n = res + imm, z = (res * z1 + colSums(settled * z1)) / (res + imm), imm = imm,
       lost = lost, rate = rate, born = born, z1 = z1, settled = settled)
}
# (a) reduction: genetic_var = 0 and every population at the optimum, against the run without
# `evolution` and with `r` from growth_rates(); environments 38, 46, 55 and 63, 10 individuals
# in each site at the start, dispersal 0.2
env_8a <- c(38, 46, 55, 63)
with_8a <- run_8(env_8a, evo_8(0, env_8a), 10, 0.2, n_steps = n_exact)
none_8a <- run_8(env_8a, NULL, 10, 0.2, n_steps = n_exact,
                 r = unname(growth_rates(env_8a, traits_8)))
still_8a <- run_8(env_8a, evo_8(0, env_8a), 10, 0, n_steps = n_exact)
res_t8a <- c(abundance = gap_rel(with_8a$history, none_8a$history),
             # what the run covers: how far dispersal carries the abundances from those of
             # the run without it, and for how many steps
             moved = gap_rel(with_8a$history, still_8a$history),
             steps_moved = sum(apply(abs(with_8a$history / still_8a$history - 1), 3, max) >
                                 tol_exact))
# (b) one step, two sites: environments 60 and 42, means 55 and 45, genetic_var 4, dispersal
# 0.5, disperser_survival 0.9; 80 and 5 individuals at the start (not given by the criterion)
env_8b <- c(60, 42)
state_8 <- function(env, means, initial, dispersal, genetic_var = 4, ...) {
  st <- do.call(mc_state, args_8(env, evo_8(genetic_var, env), initial, dispersal, 2, ...))
  st$z[, 1] <- means
  st
}
eng_8b <- phases(state_8(env_8b, c(55, 45), c(80, 5), 0.5), 1)
hand_8b <- step_8(c(80, 5), c(55, 45), env_8b, 4, 0.5)
res_t8b <- c(immigrants = gap_abs(eng_8b$imm[, 1], hand_8b$imm),
             abundance = gap_rel(eng_8b$n[, 1], hand_8b$n),
             means = gap_abs(eng_8b$z[, 1], hand_8b$z),
             rates = gap_rel(eng_8b$fit[, , 1], hand_8b$rate),
             # what the step covers: the immigrants of each site and the change of the mean
             # of the site that receives them by gene flow
             immigrants_1 = hand_8b$imm[1], immigrants_2 = hand_8b$imm[2],
             gene_flow = max(abs(hand_8b$z - hand_8b$z1)))
# (c) own prospects: two sites with environments 60 and 42 and populations at their optima
# (means 60 and 42), 60 and 20 individuals: the residents of site 2 do better than those of
# site 1, and an individual of site 1 would do worse in site 2 than at home
eng_8c <- phases(state_8(env_8b, c(60, 42), c(60, 20), 0.5), 1)
hand_8c <- step_8(c(60, 20), c(60, 42), env_8b, 4, 0.5)
res_t8c <- c(residents_2_above_1 = hand_8c$rate[2, 2] > hand_8c$rate[1, 1],
             own_in_2_below_home = hand_8c$rate[1, 2] < hand_8c$rate[1, 1],
             immigrants_2 = eng_8c$imm[2, 1],
             rates = gap_rel(eng_8c$fit[, , 1], hand_8c$rate),
             # the rates: residents of 1 and 2, and an individual of 1 in 2; with the rule
             # of the residents, site 2 would receive these immigrants
             rate_11 = hand_8c$rate[1, 1], rate_22 = hand_8c$rate[2, 2],
             rate_12 = hand_8c$rate[1, 2],
             immigrants_2_residents_rule = 0.9 * 0.5 * hand_8c$born[1])
# (d) the consumer N with consumption(x) = x: the resource R (Ricker growth, r and alpha of
# the web) and N in two sites with 5 and 2 of R and 0.5 of N, means of N 0.3 and 0.7; only N
# disperses (0.5, disperser_survival 0.9). By hand, with c(x) = x and no handling:
#   R' = r R exp(-alpha R) exp(-a x N dt); N' = N exp((e a x R - m) dt); x' = x + G e a R dt
#   rate[i, j] = exp((e a x_i' R_j' - m) dt)
sp_8d <- c("R", "N")
attack_8d <- matrix(c(0, 5, 0, 0), 2, dimnames = list(sp_8d, sp_8d))
start_8d <- cbind(R = c(5, 2), N = c(0.5, 0.5))
means_8d <- c(0.3, 0.7)
st_8d <- mc_state(matrix(1, 2, 2), diag(c(alpha_res, 0)), c(0, 0.5), n_steps = 2,
                  seed_steps = numeric(0), species = sp_8d,
                  evolution = evolution_control(
                    genetic_var = c(0, g_web), ne_ratio = Inf, founder = FALSE, env = c(0, 0),
                    traits = data.frame(optimum = c(0, x0), sigma = 1, r_max = c(r_res, 1),
                                        row.names = sp_8d)),
                  trophic = trophic_control(
                    attack_8d, efficiency = eff, mortality = c(R = 0, N = 0.3),
                    step_length = dt_web, basal = "ricker", deterministic = TRUE, threshold = 0,
                    trait_attack = list(N = list(consumption = function(x) x))),
                  initial = start_8d, dispersal_rule = "habitat_selection",
                  disperser_survival = 0.9)
st_8d$z[, 2] <- means_8d
eng_8d <- phases(st_8d, 1)
hand_8d <- local({
  res <- start_8d[, "R"]
  con <- start_8d[, "N"]
  res1 <- r_res * res * exp(-alpha_res * res) * exp(-5 * means_8d * con * dt_web)
  con1 <- con * exp((eff * 5 * means_8d * res - 0.3) * dt_web)
  x1 <- means_8d + g_web * eff * 5 * res * dt_web
  rate <- exp((eff * 5 * outer(x1, res1) - 0.3) * dt_web)
  better <- rate > diag(rate)
  swap <- 1 - diag(2)
  list(rate = rate, imm = 0.9 * colSums(swap * better * 0.5 * con1), con1 = con1)
})
res_t8d <- c(immigrants = gap_abs(eng_8d$imm[, 2], hand_8d$imm),
             rates = gap_rel(eng_8d$fit[, , 2], hand_8d$rate),
             immigrants_1 = hand_8d$imm[1], immigrants_2 = hand_8d$imm[2],
             # the rate of an individual of site 2 in site 1 against that of the residents
             # of site 1: they differ, since c(x) does
             own_against_residents = hand_8d$rate[2, 1] / hand_8d$rate[1, 1] - 1)
# (e) off, for each option of evolution_control(): three sites in a ring of equal flows (an
# explicit landscape, which `immigrant_selection` needs), 20 individuals in each at the
# start, 50 steps, disperser_survival 1 (with a lower one the emigrants that return would
# pay it, and the run could not equal that without dispersal). First part: environments 42,
# 50 and 58 and dispersal 0, against passive dispersal with dispersal 0. Second part: the
# environment 45 in the three sites, dispersal 0.3, against dispersal 0
ring_8e <- (1 - diag(3)) / 2
two_axes <- function(env) cbind(t1 = env, t2 = env)
options_8e <- list(
  one_trait = function(env) evo_8(4, env),
  two_traits = function(env) {
    evolution_control(genetic_var = matrix(c(4, 1.5, 1.5, 3), 2), ne_ratio = Inf,
                      founder = FALSE, env = two_axes(env),
                      traits = list(t1 = traits_8, t2 = transform(traits_8, r_max = 1)))
  },
  loci = function(env) {
    evolution_control(loci = list(n = 20, effect = 2.5, mutation = 1e-3), ne_ratio = Inf,
                      founder = FALSE, env = env, traits = traits_8)
  },
  # `mutation_var` needs drift: ne_ratio = 1e30, as in T5 (b), keeps its deviates below the
  # rounding of the means
  variance_selection = function(env) {
    evolution_control(genetic_var = 4, mutation_var = 0.01, variance_selection = TRUE,
                      ne_ratio = 1e30, founder = FALSE, env = env, traits = traits_8)
  },
  immigrant_selection = function(env) evo_8(4, env, immigrant_selection = TRUE),
  two_class = function(env) evo_8(4, env, immigrant_selection = "two_class"))
same_run <- function(a, b) {
  identical(a[c("abundance", "history")], b[c("abundance", "history")]) &&
    identical(a$evolution, b$evolution)
}
t8e <- vapply(names(options_8e), function(name) {
  control <- options_8e[[name]]
  go <- function(env, dispersal, rule) {
    set.seed(seed_t8)
    run_8(env, control(env), 20, dispersal, n_steps = 50, rule = rule, survival = 1,
          disp_matrix = ring_8e)
  }
  apart <- c(42, 50, 58)
  alike <- rep(45, 3)
  set.seed(seed_t8)
  st <- do.call(mc_state, args_8(alike, control(alike), 20, 0.3, 50, survival = 1,
                                 disp_matrix = ring_8e, record_steps = 1:50))
  largest <- 0
  heading <- Inf
  for (t in 1:50) {
    one <- phases(st, t)
    largest <- max(largest, one$imm)
    heading <- min(heading, one$heading)
  }
  moved <- mc_finish(st)
  still <- go(alike, 0, "habitat_selection")
  c(no_dispersal = same_run(go(apart, 0, "habitat_selection"), go(apart, 0, "passive")),
    immigrants_max = largest, equal_sites = same_run(moved, still),
    # what the runs cover: the emigrants that head out at every step (all return), the
    # change of the trait in the run with equal sites and whether passive dispersal with
    # different sites differs from no dispersal
    heading_min = heading,
    trait_change = max(abs(still$evolution$genetic - optimum_8), na.rm = TRUE),
    passive_differs = !same_run(go(apart, 0.3, "passive"), go(apart, 0, "passive")))
}, numeric(6))
res_t8e <- t(t8e)
# (f) ecological: environments 42 and 60, start at 50 (the optimum of the pool), sigma 10,
# genetic_var 4, dispersal 0.2, 500 steps; disperser_survival 1 and 10 individuals in each
# site at the start (not given by the criterion)
env_8f <- c(42, 60)
run_8f <- function(rule) {
  run_8(env_8f, evo_8(4, env_8f), 10, 0.2, n_steps = 500, rule = rule, survival = 1)
}
habitat_8f <- run_8f("habitat_selection")
passive_8f <- run_8f("passive")
mismatch <- function(run) mean(abs(run$evolution$genetic[, 1] - env_8f))
# the steps at which an emigrant settles with habitat selection
st_8f <- do.call(mc_state, args_8(env_8f, evo_8(4, env_8f), 10, 0.2, 500, survival = 1))
settled_8f <- vapply(1:500, function(t) sum(phases(st_8f, t)$imm), numeric(1))
res_t8f <- c(habitat = mismatch(habitat_8f), passive = mismatch(passive_8f),
             # what the runs cover: the abundances at the end, and at how many steps, at
             # which first and last, an emigrant settles with habitat selection
             n_habitat = habitat_8f$abundance[, 1], n_passive = passive_8f$abundance[, 1],
             steps_settled = sum(settled_8f > 0), first = min(which(settled_8f > 0), Inf),
             last = max(which(settled_8f > 0), -Inf), settled = sum(settled_8f))
res_t8 <- list(a = res_t8a, b = res_t8b, c = res_t8c, d = res_t8d, e = res_t8e, f = res_t8f)
res_t8$pass <- c(a = res_t8a[["abundance"]] <= tol_exact,
                 b = all(res_t8b[c("immigrants", "abundance", "means")] <= tol_step),
                 c = res_t8c[["residents_2_above_1"]] == 1 &&
                   res_t8c[["own_in_2_below_home"]] == 1 && res_t8c[["immigrants_2"]] == 0,
                 d = res_t8d[["immigrants"]] <= tol_step,
                 e = all(res_t8e[, c("no_dispersal", "equal_sites")] == 1) &&
                   all(res_t8e[, "immigrants_max"] == 0),
                 f = res_t8f[["habitat"]] < res_t8f[["passive"]])
cat("\u23f1\ufe0f", stamp(), "T8 done\n")

# 8. T9: habitat selection with pool_from ----
# =================================================================================================
# (a) `pool_from` of 1 everywhere: the chain R, N, P of the web (without traits) in three
# sites that differ in the r of the resource (its r of the web times 1, 0.9 and 1.1) and at
# the start, dispersal 0.2 for the three species, disperser_survival 0.9
start_9a <- rbind(n_start, n_start * c(0.5, 1, 2), n_start * c(2, 0.2, 0.5),
                  deparse.level = 0)
run_9a <- function(...) {
  mc_dynamics(cbind(r_res * c(1, 0.9, 1.1), 1, 1), alpha_web, 0.2, n_steps = 50,
              seed_steps = numeric(0), species = sp, trophic = web(NULL), initial = start_9a,
              record_steps = 1:50, dispersal_rule = "habitat_selection",
              disperser_survival = 0.9, ...)
}
open_9a <- run_9a(pool_from = matrix(1, 3, 3, dimnames = list(NULL, sp)))
none_9a <- run_9a()
still_9a <- mc_dynamics(cbind(r_res * c(1, 0.9, 1.1), 1, 1), alpha_web, 0, n_steps = 50,
                        seed_steps = numeric(0), species = sp, trophic = web(NULL),
                        initial = start_9a, record_steps = 1:50)
res_t9a <- c(identical = identical(open_9a, none_9a),
             # what the run covers: how far dispersal carries the abundances
             moved = gap_rel(none_9a$history, still_9a$history))
# (b) to (d) the species `a` of T8 without `evolution`, in three sites with r 3, 2 and 2.5,
# 40, 10 and 0 individuals at the start, dispersal 0.4, site 3 closed until step 11, 15
# steps. At every step, the abundances at its start give, by hand:
#   offspring_i = r_i n_i exp(-alpha n_i); rate_j = r_j exp(-alpha offspring_j)
# and the two formulas of the model for the immigrants and the losses
r_9 <- c(3, 2, 2.5)
from_9 <- matrix(c(1, 1, 11), 3, 1, dimnames = list(NULL, "a"))
state_9 <- function(survival, evolution = NULL, env = r_9) {
  do.call(mc_state, args_8(env, evolution, c(40, 10, 0), 0.4, 15, survival = survival,
                           r = matrix(r_9, 3, 1), pool_from = from_9))
}
hand_9 <- function(n, open, survival) {
  born <- r_9 * n * exp(-alpha_8 * n)
  rate <- r_9 * exp(-alpha_8 * born)
  better <- outer(rate, rate, "<")
  d <- (1 - diag(3)) / 2
  heading <- 0.4 * born
  imm <- survival * open * colSums(d * better * heading)
  lost <- heading * rowSums(d * rep(open, each = 3) * (1 - survival * !better))
  list(imm = imm, lost = lost, n = born - lost + imm, born = born)
}
walk_9 <- function(survival) {
  st <- state_9(survival)
  out <- matrix(NA_real_, 15, 7, dimnames = list(NULL, c(
    "n_3", "imm_3", "gap_imm", "gap_lost", "gap_n", "total", "heading_3")))
  for (t in 1:15) {
    hand <- hand_9(st$n[, 1], c(TRUE, TRUE, t >= 11), survival)
    one <- phases(st, t)
    out[t, ] <- c(one$n[3, 1], one$imm[3, 1], gap_abs(one$imm[, 1], hand$imm),
                  gap_abs(one$lost[, 1], hand$lost), gap_rel(one$n[, 1], hand$n),
                  abs(sum(one$n) / sum(one$before) - 1),
                  # the emigrants that would head to site 3, held back while it is closed
                  0.4 * sum(hand$born[1:2]) / 2)
  }
  out
}
walk_9b <- walk_9(0.9)
# (c) the same with disperser_survival = 1
walk_9c <- walk_9(1)
res_t9b <- c(closed_n = max(walk_9b[1:10, "n_3"]), closed_immigrants = max(walk_9b[1:10, "imm_3"]),
             immigrants = max(walk_9b[, "gap_imm"]), losses = max(walk_9b[, "gap_lost"]),
             abundance = max(walk_9b[, "gap_n"]),
             # what the run covers: the emigrants held back at a step while site 3 is
             # closed (the smallest value) and the immigrants of sites 1 and 2 in that time
             held_back_min = min(walk_9b[1:10, "heading_3"]))
res_t9c <- c(total = max(walk_9c[, "total"]), total_closed = max(walk_9c[1:10, "total"]),
             total_open = max(walk_9c[11:15, "total"]))
# (d) the step at which site 3 opens
res_t9d <- c(immigrants_3 = walk_9b[[11, "imm_3"]], n_3 = walk_9b[[11, "n_3"]])
# (e) with `evolution` (one trait, genetic_var 4): the same sites with environments 42, 60
# and 50 in place of the r by site, which the niche now gives; one step of step_8() from the
# abundances and the means of the engine at the start of every step
env_9e <- c(42, 60, 50)
st_9e <- state_9(0.9, evo_8(4, env_9e), env_9e)
walk_9e <- matrix(NA_real_, 15, 6, dimnames = list(NULL, c("n_3", "imm_3", "gap_imm", "gap_n",
                                                           "gap_z", "gap_founders")))
for (t in 1:15) {
  hand <- step_8(st_9e$n[, 1], st_9e$z[, 1], env_9e, 4, 0.4, 0.9, c(TRUE, TRUE, t >= 11))
  one <- phases(st_9e, t)
  present <- one$n[, 1] > 0
  walk_9e[t, ] <- c(one$n[3, 1], one$imm[3, 1], gap_abs(one$imm[, 1], hand$imm),
                    gap_rel(one$n[present, 1], hand$n[present]),
                    gap_abs(one$z[present, 1], hand$z[present]),
                    # the founders of site 3, at the step at which it opens: the mean of
                    # their sources weighted by the flows that settled
                    if (t == 11) abs(one$z[3, 1] - sum(hand$settled[, 3] * hand$z1) /
                                       sum(hand$settled[, 3])) else NA)
  if (t == 11) sources_9e <- c(hand$z1[1:2], founders = one$z[3, 1], hand$settled[1:2, 3])
}
res_t9e <- c(closed_n = max(walk_9e[1:10, "n_3"]),
             closed_immigrants = max(walk_9e[1:10, "imm_3"]),
             immigrants = max(walk_9e[, "gap_imm"]), abundance = max(walk_9e[, "gap_n"]),
             means = max(walk_9e[, "gap_z"]), founders = walk_9e[[11, "gap_founders"]],
             # the means of the two sources, that of the founders and the flows from each
             stats::setNames(sources_9e, c("mean_source_1", "mean_source_2", "mean_founders",
                                           "flow_source_1", "flow_source_2")))
res_t9 <- list(a = res_t9a, b = res_t9b, c = res_t9c, d = res_t9d, e = res_t9e,
               steps = list(b = walk_9b, c = walk_9c, e = walk_9e))
res_t9$pass <- c(a = res_t9a[["identical"]] == 1,
                 b = res_t9b[["closed_n"]] == 0 && res_t9b[["closed_immigrants"]] == 0 &&
                   all(res_t9b[c("immigrants", "losses", "abundance")] <= tol_step),
                 c = res_t9c[["total"]] <= tol_step,
                 d = res_t9d[["immigrants_3"]] > 0,
                 e = res_t9e[["closed_n"]] == 0 && res_t9e[["closed_immigrants"]] == 0 &&
                   all(res_t9e[c("immigrants", "abundance", "founders")] <= tol_step))
cat("\u23f1\ufe0f", stamp(), "T9 done\n")

# 9. T10: habitat selection with a lottery ----
# =================================================================================================
# (a) one step by hand: one basal species in two sites of 100 microsites, mortality = 1,
# r = c(3, 1.5), 100 individuals in each site, dispersal 0.5, disperser_survival 0.9. The
# offspring are 300 and 150 and q = c(1 / 3, 2 / 3); with N* = 100 in both sites, r' q' = 1
# in both, so the rates are q. The 150 emigrants of site 1 settle in site 2 (135 survive)
# and the 75 of site 2 return (67.5 survive): 150 and 277.5 offspring for 100 microsites
st_10a <- mc_state(matrix(c(3, 1.5), 2, 1), matrix(0), 0.5, n_steps = 2,
                   seed_steps = numeric(0), species = "a",
                   trophic = trophic_control(matrix(0, 1, 1, dimnames = list("a", "a")),
                                             deterministic = TRUE, threshold = 0),
                   initial = matrix(100, 2, 1, dimnames = list(NULL, "a")),
                   recruitment = "lottery", microsites = 100, mortality = 1,
                   dispersal_rule = "habitat_selection", disperser_survival = 0.9)
eng_10a <- phases(st_10a, 1)
res_t10a <- c(rates = gap_abs(eng_10a$fit[, 1], c(1 / 3, 2 / 3)),
              abundance = gap_abs(eng_10a$n[, 1], c(100, 100)),
              immigrants_2 = abs(eng_10a$recruited[2, 1] - 135 * 100 / 277.5),
              immigrants_1 = eng_10a$recruited[1, 1])
# (b) to (f) the web of T6 (a) in two sites. One step of the mean-field lottery with habitat
# selection, written apart: abundances `n` (sites x B1, B2, C), growth rates `r_at(x, j)` of
# the two prey in site j for an individual of prey 1 with trait x, and the trait `x` of prey
# 1 in each site (vulnerability x^2 when `evolving`, and then G = `g_6` and V = `width`:
# survivors x + G beta, offspring x + G d / V + G beta, as in T6 (b)). The rates of the model:
#   basal:    q ((1 - mortality) + r' q') exp(-p' dt), consumer: exp((gain' - m' - p') dt)
# at N* = S + q O, with the vulnerability of the residents of the next step (the mean of
# survivors and recruits, weighted by their numbers) in gain', q' and the p' of the
# residents, and the r' and the vulnerability of the disperser (the mean of the offspring of
# its site) in its own rate
step_10 <- function(n, r_at, x = c(1, 1), evolving = FALSE, dispersal = c(0.2, 0.2, 0.2),
                    survival = 0.9, sites = microsites, death = death_6, env = c(0, 0),
                    width = g_6 + 1) {
  v_of <- function(x) if (evolving) x^2 else 1 + 0 * x
  sites <- rep_len(sites, 2)
  s <- o <- matrix(0, 2, 2)
  cons <- q <- numeric(2)
  x_surv <- x_off <- x
  for (j in 1:2) {
    one <- step_6(n[j, ], r = r_at(x[j], j), v = c(v_of(x[j]), 1), sites = sites[j],
                  death = death)
    s[j, ] <- one$s
    o[j, ] <- one$o
    cons[j] <- one$n[[3]]
    q[j] <- min(1, max(sites[j] - sum(one$s), 0) / sum(one$o))
    if (evolving) {
      beta <- -2 * x[j] * a_6[1] * n[j, 3]
      x_surv[j] <- x[j] + g_6 * beta
      x_off[j] <- x[j] + g_6 / width * (env[j] - x[j]) + g_6 * beta
    }
  }
  # the abundances that each site would have without dispersal, and its residents
  star <- s + q * o
  x_star <- (s[, 1] * x_surv + q * o[, 1] * x_off) / star[, 1]
  rate_basal <- array(NA_real_, c(2, 2, 2))          # source, destination, prey
  rate_cons <- q_next <- numeric(2)
  for (j in 1:2) {
    v_res <- c(v_of(x_star[j]), 1)
    keep <- exp(-a_6 * v_res * cons[j])
    vacant <- max(sites[j] - sum((1 - death) * star[j, ] * keep), 0)
    q_next[j] <- min(1, vacant / sum(r_at(x_star[j], j) * star[j, ] * keep))
    rate_cons[j] <- exp(eff_6 * sum(a_6 * v_res * star[j, ]) - mort_6)
    for (i in 1:2) {
      # an individual with the trait of the offspring of site i, in site j
      rate_basal[i, j, ] <- q[j] * ((1 - death) + r_at(x_off[i], j) * q_next[j]) *
        exp(-a_6 * c(v_of(x_off[i]), 1) * cons[j])
    }
  }
  # two sites: the emigrants of each head to the other
  flow <- function(pool, better, p) {
    heading <- p * pool
    settle <- survival * heading * better
    list(pool = pool - heading * (1 - survival * !better) + rev(settle), imm = rev(settle))
  }
  moved <- lapply(1:2, function(sp) {
    flow(o[, sp], c(rate_basal[1, 2, sp] > rate_basal[1, 1, sp],
                    rate_basal[2, 1, sp] > rate_basal[2, 2, sp]), dispersal[sp])
  })
  moved_c <- flow(cons, c(rate_cons[2] > rate_cons[1], rate_cons[1] > rate_cons[2]),
                  dispersal[3])
  pool <- cbind(moved[[1]]$pool, moved[[2]]$pool)
  # gene flow among the offspring of prey 1, then the lottery
  x_pool <- ((pool[, 1] - moved[[1]]$imm) * x_off + moved[[1]]$imm * rev(x_off)) / pool[, 1]
  share <- pmin(1, pmax(sites - rowSums(s), 0) / rowSums(pool))
  recruits <- share * pool
  x_new <- (s[, 1] * x_surv + recruits[, 1] * x_pool) / (s[, 1] + recruits[, 1])
  list(n = cbind(s + recruits, moved_c$pool), x = pmin(pmax(x_new, 0), 1),
       imm = cbind(moved[[1]]$imm, moved[[2]]$imm, moved_c$imm),
       recruited = cbind(share * moved[[1]]$imm, share * moved[[2]]$imm, moved_c$imm),
       rate_basal = rate_basal, rate_cons = rate_cons, star = star, q = q)
}
args_10 <- function(start, n_steps, r = rbind(c(r_6, 1), c(r_6, 1)), dispersal = 0.2,
                    survival = 0.9, sites = microsites, trophic = web_6(), evolution = NULL) {
  list(r, matrix(0, 3, 3), dispersal, n_steps = n_steps, seed_steps = numeric(0),
       species = sp_6, trophic = trophic, evolution = evolution,
       initial = matrix(start, 2, 3, byrow = is.null(dim(start)), dimnames = list(NULL, sp_6)),
       recruitment = "lottery", microsites = sites, mortality = death_6,
       dispersal_rule = "habitat_selection", disperser_survival = survival)
}
run_10 <- function(..., n_steps = n_exact) {
  do.call(mc_dynamics, c(args_10(..., n_steps = n_steps), list(record_steps = seq_len(n_steps))))
}
# (b) recursion: the sites differ in the r of prey 1 (2 and 3); 50 of each prey and 10
# predators in both sites at the start, disperser_survival 0.9
r_10b <- rbind(c(2, r_6[2], 1), c(3, r_6[2], 1))
eng_10b <- run_10(start_6, r = r_10b)$history
rec_10b <- eng_10b
moves_10b <- matrix(NA_real_, n_exact, 3)
n <- matrix(start_6, 2, 3, byrow = TRUE)
for (t in seq_len(n_exact)) {
  one <- step_10(n, function(x, j) r_10b[j, 1:2])
  n <- rec_10b[, , t] <- one$n
  moves_10b[t, ] <- colSums(one$imm)
}
still_10b <- run_10(start_6, r = r_10b, dispersal = 0)$history
res_t10b <- c(abundance = gap_rel(eng_10b, rec_10b),
              # what the run covers: the steps at which each species has immigrants, the
              # distance from the run without dispersal and the abundances at the end
              steps_moved = colSums(moves_10b > 0),
              moved = gap_rel(eng_10b[, c(1, 3), ], still_10b[, c(1, 3), ]),
              end = c(eng_10b[, , n_exact]))
# (c) off: equal sites and equal starts, disperser_survival 1 (as in T8 (e))
st_10c <- do.call(mc_state, c(args_10(start_6, 50, survival = 1), list(record_steps = 1:50)))
largest_10c <- 0
heading_10c <- Inf
for (t in 1:50) {
  one <- phases(st_10c, t)
  largest_10c <- max(largest_10c, one$imm, one$recruited)
  heading_10c <- min(heading_10c, one$heading[, 1])
}
moved_10c <- mc_finish(st_10c)
still_10c <- run_10(start_6, n_steps = 50, survival = 1, dispersal = 0)
res_t10c <- c(immigrants_max = largest_10c,
              identical = identical(moved_10c[c("abundance", "history")],
                                    still_10c[c("abundance", "history")]),
              heading_min = heading_10c)
# (d) the rate of the consumer: one step of a state with 50, 50 and 10 in site 1 and 30, 60
# and 5 in site 2, with 1000 microsites (both sites have vacancies) and with 2000
start_10d <- rbind(c(50, 50, 10), c(30, 60, 5))
state_10d <- function(sites) phases(do.call(mc_state, args_10(start_10d, 2, sites = sites)), 1)
eng_10d <- state_10d(1000)
double_10d <- state_10d(2000)
hand_10d <- step_10(start_10d, function(x, j) r_6, sites = c(1000, 1000))
res_t10d <- c(rate = gap_rel(eng_10d$fit[, 3], hand_10d$rate_cons),
              doubled = identical(double_10d$fit[, 3], eng_10d$fit[, 3]),
              vacancies = all(hand_10d$q == 1),
              rate_1 = hand_10d$rate_cons[1], rate_2 = hand_10d$rate_cons[2])
# (e) ecological: two equal sites of the web, 50 of each prey, the 10 predators in site 1
# only and without dispersal of their own
start_10e <- rbind(c(50, 50, 10), c(50, 50, 0))
eng_10e <- phases(do.call(mc_state, args_10(start_10e, 2, dispersal = c(0.2, 0.2, 0))), 1)
hand_10e <- step_10(start_10e, function(x, j) r_6, dispersal = c(0.2, 0.2, 0))
res_t10e <- c(immigrants_1 = eng_10e$recruited[1, 1:2], immigrants_2 = eng_10e$recruited[2, 1:2],
              # why: the share q of the offspring that recruit and the rates of the two prey
              # in each site (those of the residents; no evolution)
              q = hand_10e$q, rate_site1 = hand_10e$rate_basal[1, 1, ],
              rate_site2 = hand_10e$rate_basal[2, 2, ])
# (f) the run of (b) with one evolving trait, the vulnerability of prey 1 (v(x) = x^2,
# G = 0.01, trait 0.5 at the start). With `evolution` the growth rates come from the niche,
# so the sites cannot differ in a given r: they differ in the environment (0.05 and 0.5),
# with r_max 3, optimum 0.5 and sigma 0.5 for prey 1, which gives it r = 1.99 and 2.94 at the
# start (see the departures at the end of this file). Prey 2 and the predator have no
# genetic variance and a niche of infinite breadth, so the r of prey 2 stays 1.5
env_10f <- c(0.05, 0.5)
sigma_10f <- 0.5
width_10f <- g_6 + sigma_10f^2
r_10f <- function(x, j) {
  c(3 * sqrt(sigma_10f^2 / width_10f) * exp(-(env_10f[j] - x)^2 / (2 * width_10f)), r_6[2])
}
evo_10f <- evolution_control(genetic_var = c(g_6, 0, 0), ne_ratio = Inf, founder = FALSE,
                             env = env_10f,
                             traits = data.frame(optimum = c(x0, 0, 0),
                                                 sigma = c(sigma_10f, Inf, Inf),
                                                 r_max = c(3, r_6[2], 1), row.names = sp_6))
vulnerable_10f <- list(B1 = list(vulnerability = function(x) x^2))
whole_10f <- run_10(start_6, trophic = web_6(trait_attack = vulnerable_10f),
                    evolution = evo_10f)
eng_10f <- whole_10f$history
trait_10f <- whole_10f$evolution$history[, "B1", ]
rec_10f <- eng_10f
rec_trait_10f <- trait_10f
moves_10f <- matrix(NA_real_, n_exact, 3)
n <- matrix(start_6, 2, 3, byrow = TRUE)
x <- c(x0, x0)
for (t in seq_len(n_exact)) {
  one <- step_10(n, r_10f, x, evolving = TRUE, env = env_10f, width = width_10f)
  n <- rec_10f[, , t] <- one$n
  x <- rec_trait_10f[, t] <- one$x
  moves_10f[t, ] <- colSums(one$imm)
}
res_t10f <- c(abundance = gap_rel(eng_10f, rec_10f), means = gap_abs(trait_10f, rec_trait_10f),
              # what the run covers: the growth rates of prey 1 at the start, the steps at
              # which each species has immigrants, and the traits and abundances at the end
              r_start = c(r_10f(x0, 1)[1], r_10f(x0, 2)[1]),
              steps_moved = colSums(moves_10f > 0), trait_end = trait_10f[, n_exact],
              end = c(eng_10f[, , n_exact]))
res_t10 <- list(a = res_t10a, b = res_t10b, c = res_t10c, d = res_t10d, e = res_t10e,
                f = res_t10f)
res_t10$pass <- c(a = all(res_t10a <= tol_step),
                  b = res_t10b[["abundance"]] <= tol_exact,
                  c = res_t10c[["immigrants_max"]] == 0 && res_t10c[["identical"]] == 1,
                  d = res_t10d[["rate"]] <= tol_step && res_t10d[["doubled"]] == 1 &&
                    res_t10d[["vacancies"]] == 1,
                  e = all(res_t10e[c("immigrants_1.B1", "immigrants_1.B2")] == 0) &&
                    all(res_t10e[c("immigrants_2.B1", "immigrants_2.B2")] > 0),
                  f = res_t10f[["abundance"]] <= tol_exact && res_t10f[["means"]] <= tol_exact)
cat("\u23f1\ufe0f", stamp(), "T10 done\n")

# 10. Results ----
# =================================================================================================
# T1 to T6 and T8 to T10; T7 and T11 are checked by the unit tests.
results <- list(T1 = res_t1, T2 = res_t2, T3 = res_t3, T4 = res_t4, T5 = res_t5, T6 = res_t6,
                T8 = res_t8, T9 = res_t9, T10 = res_t10,
                settings = list(dt = dt_web, genetic_var = g_web, x0 = x0, n_steps = n_exact,
                                tol_exact = tol_exact, tol_step = tol_step,
                                microsites = microsites, microsites_t1 = microsites_t1,
                                mortality_t1 = mortality_t1,
                                seeds = c(T1 = seed_t1, T4 = seed_t4, T5 = seed_t5,
                                          T6 = seed_t6, T8 = seed_t8)),
                date = stamp(), version = as.character(utils::packageVersion("comdynamite")))
verdict <- c("T1 (a)" = res_t1$pass_a, "T1 (b)" = res_t1$pass_b, "T1 (c)" = res_t1$pass_c,
             "T1 (b) post hoc" = res_t1$pass_posthoc_b,
             "T1 (b')" = res_t1$pass_persist_b,
             "T1 (a) lottery" = res_t1$pass_lottery_a, "T1 (b) lottery" = res_t1$pass_lottery_b,
             "T2" = res_t2$pass, "T2 ecological" = res_t2$pass_ecological,
             stats::setNames(res_t3$pass, paste0("T3 (", names(res_t3$pass), ")")),
             stats::setNames(res_t4$pass, paste0("T4 (", names(res_t4$pass), ")")),
             stats::setNames(res_t5$pass, paste0("T5 (", names(res_t5$pass), ")")),
             stats::setNames(res_t6$pass, paste0("T6 (", names(res_t6$pass), ")")),
             stats::setNames(res_t8$pass, paste0("T8 (", names(res_t8$pass), ")")),
             stats::setNames(res_t9$pass, paste0("T9 (", names(res_t9$pass), ")")),
             stats::setNames(res_t10$pass, paste0("T10 (", names(res_t10$pass), ")")))
results$verdict <- verdict
print(res_t1$table)
print(res_t1$c)
print(res_t1$lottery)
print(res_t2[c("diff", "third_fixed", "moved")])
print(res_t3[c("a", "moved", "b", "c", "d", "e")])
print(res_t4[c("a", "b", "c", "d")])
print(res_t5[c("a", "table")])
print(res_t6[c("a", "b", "c", "d", "e")])
print(res_t8[c("a", "b", "c", "d", "e", "f")])
print(res_t9[c("a", "b", "c", "d", "e")])
print(res_t10[c("a", "b", "c", "d", "e", "f")])
cat("\n")
print(data.frame(criterion = names(verdict), pass = unname(verdict)))
saveRDS(results, "data-raw/validation_trophic_e3.rds")
cat("\u23f1\ufe0f", stamp(), "saved data-raw/validation_trophic_e3.rds\n")

# Departures ----
# =================================================================================================
# Departures from the design fixed beforehand, found while implementing phases 1 to 4 (T1 to
# T5) and recorded here as the header asks (2026-12-20 America/Campo_Grande, before the
# results were used anywhere; no criterion and no tolerance was changed). They are for the
# author to accept or to revise:
#   T2, ecological. "The change of trait 3 over the change of trait 1 is c / G11" does not
#       follow from a covariance c between traits 1 and 3 alone in the design of T2, in which
#       the vulnerability reads trait 2 and G12 = 0.02: the change of trait 1 is
#       (G11 beta1 + G12 beta2) dt and that of trait 3 is (c beta1 + G23 beta2) dt, so the
#       ratio is c / G11 only if G23 = c G12 / G11 (trait 3 covaries with trait 2 through
#       trait 1 alone), or if G12 = 0. The run uses G23 = c G12 / G11, with c = 0.01 and
#       G33 = 0.03, values that the criterion did not give; with c = 0 this is G23 = 0.
#       The run with three traits also follows its recursion (`traits_three`).
#   T5. The web of the design has abundances c(5, 0.5, 0.2), and (a) asks for random draws,
#       which need whole numbers. T5 runs the same web in individuals, 100 per unit of
#       abundance: abundances at the start c(500, 50, 20), attack rates and the competition
#       coefficient divided by 100, everything else as in the design. (b) and (c) use it too,
#       so that in the design with ne_ratio = 1 the drift of the mean (standard deviation
#       sqrt(G / N) per step, 0.1 with N = 5) does not carry the trait to the limits of
#       `range`, where the one-sided differences of the engine no longer match analytical
#       derivatives within tol_exact. In (b) and (c) the basal species R has the trait
#       (vulnerability(x) = x^2, G = 0.05, mutation_var = 1e-4, optimum 0.5 at the start,
#       environment 0.3, so that the environment selects it too) and N and P have none, and
#       in (a) mutation_var is c(0, 1e-4, 0): values that the criterion did not give.
# Choices that the criteria left open (no departure):
#   T1. The two options with a lottery came with phase 5 (second note, below). `range` is
#       c(-1000, 1000) in (a) and (b), so that no genetic mean is brought to a limit and (b)
#       compares the same evolution; (c) runs the web of T2 to T5.
#   T3. `loci` are those of every species, so in (a), (b) and (d) the environment is 0.5,
#       the mean at frequency 0.5: the resource starts at its optimum and its frequencies do
#       not move (`frequency_resource`), and the recursion carries its formula of Wright
#       (1937) all the same. In (c) the environment is 2.
#   T4. (a) genetic variances c(0.02, 0.05, 0.03), environments c(0, 0.5, 1), dispersal 0.1,
#       after five steps. (c) the run with random draws is the web in individuals of T5,
#       100 steps, ne_ratio = 1. (d) uses the vulnerability alone, as its text says: with
#       consumption(x) = x the classes also differ in their gain, with or without the predator.
# Plumbing fixed after the first run (2026-12-20), no number of a criterion changed: the
# wrapper of the engine in T2 gave the resource its r_max on every axis of the niche (the
# growth rate is the product over the axes), so the engine and the recursion were different
# webs and T2 failed (abundances 1.9 relative, traits 0.08); with r_max on the first axis
# alone it passes. No other criterion changed between the two runs.
#
# RUN LOG 2026-12-20 15:14 America/Campo_Grande (T1 to T5, 17 of 17 parts pass; a snapshot,
# the saved results are the record): T1 (a) identical in 6 of 6 options, (b) abundance and
# history identical in 6 of 6 and evolution identical in 5 and within 1.4e-13 with
# "two_class", (c) 0 and 0; T2 abundances 1.5e-14, traits 3.2e-14, ratio 1.2e-13, third
# trait identical; T3 (a) 5.2e-15 (abundances), 6.3e-15 (mean), 6.2e-15 (frequencies), (b) 0;
# T4 (a) 0 and 0, (b) 3.1e-15, (c) identical and 0, (d) closer, 0 without the predator;
# T5 (a) identical, (b) at most 1.0e-13 (abundances), 5.2e-14 (mean), 6.9e-17 (variance),
# (c) at most 2.3e-14, 2.5e-14, 4.9e-17 and 4.3e-18 (disequilibrium).
#
# RUN LOG 2026-12-20 17:03 America/Campo_Grande (second run, with T1 (b) post hoc): the first
# mortality tried, 0.2, leaves the consumer in 25 sites at step 150; abundance and history are
# identical() and the evolution gap is 0, so T1 (b) post hoc passes. Every other result of
# T1 to T5 is identical() to that of the first run.
#
# Lottery: T1 with a lottery and T6 (phase 5) ----
# =================================================================================================
# Recorded 2026-12-20 America/Campo_Grande with the first run of these parts, before the
# results were used anywhere; no criterion and no tolerance was changed. They are for the
# author to accept or to revise.
# Departures from the design fixed beforehand:
#   T1 (b), lottery without evolution. `trait_attack` needs `evolution` (an error without it),
#       so "constant multipliers against the same web without `trait_attack`" cannot be formed
#       for this option: it is NA in the table, and T1 (b) with a lottery rests on the option
#       with one trait alone. For the same reason, (a) of this option compares the `attack`
#       matrix of zeros without `trait_attack`.
#   T6 (d), "with attack 0". With no positive attack rate the predator is not a consumer for
#       trophic_control(): it would be a basal species and its 10 individuals, with the 1000
#       prey, would not fit in the 1000 microsites (an error). That run starts without the
#       predator (500, 500, 0); the run with attack 0.002 is as designed.
# Choices that the criteria left open (no departure):
#   T1. 100 microsites per site and mortality 0.5 of the adults, on the grid, the species and
#       the web of the other options. (c) is about two traits and has no lottery.
#   T6. (a) to (c) start with 50 of each prey and 10 predators. (b) v(x) = x^2 in prey 1 with
#       the trait 0.5 at the start, sigma 1 and an environment of 0.3, so that the offspring
#       respond to the environment too and survivors and offspring differ; prey 2 has no
#       genetic variance and sits at its optimum, so its r stays 1.5. The means of survivors
#       and offspring are read between the phases of mc_step(), and the same run through
#       mc_dynamics() is identical() (`phases_are_the_step`). (c) passes if the basal species
#       never exceed the microsites and there are steps at which they fit while all the
#       species together would not. (d) "is the number of microsites" is read within tol_step
#       (relative), and the basal offspring of each step are computed apart from the
#       abundances at its start.
# What the runs cover, to weigh the results:
#   T1 with a lottery and one trait: the consumer is left in 1 site of 25 at step 150 (17
#       without evolution), so its evolution is compared in few populations at the end.
#   T6 (a): the offspring outnumber the vacancies at all 200 steps; prey 2 falls to 7e-10
#       and the predator settles near 7.6 (its gain equals its mortality with 100 of prey 1).
#   T6 (c): with the prey at 100 the predator is a critical branching process (gain = its
#       mortality); it is lost in some replicates and reaches 192 in another.
#   T6 (d): the basal offspring are at least the microsites at all 200 steps, so the total of
#       the prey is 1000 throughout and the case in which it falls is not seen in this run.
#
# RUN LOG 2026-12-20 19:09 America/Campo_Grande (third run, with T1 with a lottery and T6; 25
# of 25 parts pass; a snapshot, the saved results are the record; run again at 19:14 after
# these notes were written, with identical() results, which are the saved ones): T1 with a lottery (a)
# identical in 2 of 2 options, (b) abundance, history and evolution identical with one trait
# (gap 0), not formed without evolution; T6 (a) 1.3e-15; (b) 6.3e-14 (abundances), 5.1e-15
# (survivors), 5.1e-15 (offspring), 5.0e-15 (population), trait 0.373 at the end; (c) basal
# species at most 100 of 100 in 20 replicates, 505 steps with all species above 100; (d) share
# of prey 1 from 0.5 to 1.5e-4, 0 from 0.5 with attack 0, total within 2.2e-16 of 1000 at 200
# of 200 steps; (e) the documented error. Every result of T1 to T5 is identical() to that of
# the second run.
#
# Habitat selection: T8 to T10 (phases 6 to 8) ----
# =================================================================================================
# Recorded 2026-12-20 America/Campo_Grande with the first run of these parts, before the
# results were used anywhere; no criterion and no tolerance was changed. They are for the
# author to accept or to revise.
# A failure: T10 (e). With the web of T6 (a) in two equal sites and the 10 predators in site 1
#       only, the immigrants of the two prey at step 1 are 4.56 and 3.42 in site 1 and 0 in
#       site 2: the opposite of the expectation. The predators leave fewer survivors and
#       fewer offspring in site 1, so a larger share of its offspring recruits (q = 0.2946
#       against 0.2857) and of those of the next step too, and this outweighs being eaten
#       there (rates of prey 1: 0.3130 in site 1, 0.3045 in site 2; of prey 2: 0.2735 and
#       0.2641). The engine and the hand calculation of the model agree on these rates (they
#       are those of T10 (b), which passes), so the expectation, not the implementation of
#       the model, is what fails. The design was the web that the rest of T10 uses, chosen
#       before the run; no other attack rate or number of predators was tried.
# Departures from the design fixed beforehand:
#   T10 (f), "the run of (b)". With `evolution` the growth rates come from the niche (r_max,
#       optimum, sigma) and the environment, so the sites cannot differ in a given r of prey
#       1 (2 and 3). They differ in the environment instead (0.05 and 0.5), with r_max 3,
#       optimum 0.5 and sigma 0.5 for prey 1: r = 1.99 and 2.94 at the start, and it changes
#       as the trait evolves. Prey 2 and the predator have a niche of infinite breadth.
#   T9 (e) has the same cause and no departure: the r by site of (b) (3, 2 and 2.5) were not
#       given by the criterion, and with `evolution` the three sites differ in the
#       environment (42, 60 and 50).
# Choices that the criteria left open (no departure):
#   The model. (i) The environment and the mortality of "the next step" are those of step
#       t + 1 (of the last step, at the last one), as the growth rates already were. (ii)
#       With a lottery and `evolution`, "the residents" of the next step, which set the
#       trophic background and q', have the mean (and, with `mutation_var` or `loci`, the
#       genetic variance) of survivors and recruits weighted by their numbers in N*; the
#       disperser has the mean of the offspring of its site. (iii) With
#       `immigrant_selection = TRUE` the settlers are filtered by their fitness in the site
#       and also pay `disperser_survival`; those that the filter removes are lost. (iv) With
#       `dormancy` and `evolution`, the genetic state compared is that of the active
#       individuals (no criterion covers this combination; a unit test compares one step
#       with a hand calculation). (v) The refusal of `evolution` with the lineages of
#       dispersal_lineages() (a design decision of the package, made after the plan of this
#       validation) stays: the statement declared before the run is in the help pages as
#       the reason for it.
#   T8. One species with optimum 50, sigma 10, r_max 3, alpha 0.01, an implicit landscape,
#       disperser_survival 0.9 except in (e) and (f), ne_ratio = Inf and founder = FALSE.
#       (a) environments 38, 46, 55 and 63, 10 individuals per site, dispersal 0.2. (b) 80
#       and 5 individuals. (c) means 60 and 42 (each population at its optimum), 60 and 20
#       individuals. (d) R and N alone, Ricker growth of R with the r and alpha of the web,
#       5 and 2 of R, 0.5 of N, only N disperses. (b) to (d) also compare the rates of the
#       engine with those by hand. (e) three sites in a ring of equal flows (an explicit
#       landscape, for `immigrant_selection`), disperser_survival 1, since with a lower one
#       the emigrants that return pay it and no run could equal that without dispersal;
#       `mutation_var` needs a finite ne_ratio, so that option runs with 1e30, as T5 (b);
#       environments 42, 50 and 58 in the first part and 45 in the second, so that the
#       trait evolves. (f) disperser_survival 1 and 10 individuals per site.
#   T9. (a) the chain R, N, P of the web without traits in three sites. (b) to (d) r of 3, 2
#       and 2.5, 40, 10 and 0 individuals, dispersal 0.4, 15 steps; "one step from a given
#       state" is checked at each of the 15 steps, from the state of the engine at its start.
#   T10. (b), (c) 50 of each prey and 10 predators per site; disperser_survival 0.9 in (b)
#       and (f) and 1 in (c), for the reason of T8 (e). (d) 50, 50, 10 and 30, 60, 5 with 1000
#       and 2000 microsites. (e) dispersal 0.2 of the two prey.
# What the runs cover, to weigh the results:
#   T8 (d): c(x) multiplies the gain in every site, so the decision of the consumer does not
#       depend on its trait here (it goes where R is more abundant); the rates do, and they
#       are compared too.
#   T8 (e): the options other than one trait have no criterion with emigrants that settle.
#       Unit tests run each of them with flows (finite results that differ from passive
#       dispersal) and compare `immigrant_selection = TRUE` with a hand calculation of one
#       step; there is no recursion over many steps for `loci`, two traits,
#       `variance_selection` and "two_class" with habitat selection.
#   T8 (f): with habitat selection emigrants settle at step 1 only (3.29 individuals, into
#       site 1): the two sites start as mirror images, with equal rates, and the strict
#       comparison is then decided by rounding (the caveat on equal starts in the help of
#       dispersal_lineages()). After that nobody settles, since an individual that adapts
#       to one site does worse in the other: the smaller mismatch is the absence of gene
#       flow, not a directional flow.
#   T10 (b): prey 2 is almost gone at the end (2e-18 and 1e-23) and the predator too in site
#       1 (6e-15); the predator has immigrants at 152 of 200 steps and the prey at all.
#   T10 (d): both sites have vacancies, as the criterion asks, so q = 1 there; q < 1 is in
#       (a), (b) and (f).
#   T10 (f): with v(x) = x^2 near 0.25 the predator does not persist (2e-25 and 1e-7 at the
#       end), so late in the run the trophic part of the rates is negligible; the trait of
#       prey 1 ends at 0.439 in site 1 (environment 0.05) and 0.500 in site 2.
#
# RUN LOG 2026-12-20 20:55 America/Campo_Grande (fourth run, with T8 to T10; 41 of 42 parts
# pass, T10 (e) fails; a snapshot, the saved results are the record; run again at 20:56 after
# these notes were written, with identical() results, which are the saved ones): T8 (a) 0
# (abundances, 200 steps), with dispersal acting at all of them; (b) 0 (immigrants), 0
# (abundances), 7.1e-15 (means), 42.2 immigrants into site 2; (c) immigrants of site 2 exactly
# 0, rates 1.117 (residents of 1), 1.817 (residents of 2) and 0.383 (an individual of 1 in 2);
# (d) 0 (immigrants, 0.226 into site 1) and 0 (rates); (e) identical() in 6 of 6 options and
# immigrants 0 at every step in all of them; (f) mean |z - E| of 2.8e-8 with habitat
# selection against 8.76 with passive dispersal. T9 (a) identical; (b) site 3 exactly 0
# until step 10, formulas within 0 (immigrants), 3.6e-15 (losses) and 2.2e-16 (abundances);
# (c) total within 2.2e-16; (d) 31.2 immigrants in site 3 at step 11; (e) 0 until step 10,
# 0 (immigrants), 2.2e-16 (abundances), founders within 0 of the weighted mean (50.09, from
# sources at 47.20 and 53.32). T10 (a) all four within 0; (b) 1.9e-15; (c) immigrants 0 and
# identical(); (d) 0 and identical when the microsites are doubled; (e) fails: immigrants
# 4.56 and 3.42 in site 1 and 0 in site 2; (f) 3.5e-14 (abundances) and 4.2e-15 (means).
# Every result of T1 to T6 is identical() to that of the third run.
#
# Rerun after a correction of the engine ----
# =================================================================================================
# Recorded 2026-12-27 America/Campo_Grande. No criterion and no tolerance was changed; the
# notes above are left as they were written.
# The defect. Until this date trophic_lambda() returned the basal expectation untouched when
# no link was left among the species alive, so a consumer whose prey were all extinct (and,
# after the last seeds, dropped from the state) stopped paying its mortality and grew by the
# growth rate of its niche, as a basal species that nothing crowds. It now declines by
# exp(-m dt), as the help of trophic_control() says (tests/testthat/test-trophic-equations.R).
# The 12 warnings. The runs above gave 12 warnings that the notes did not mention, "NAs
# introduced by coercion to integer range", all of them in T1 (b) post hoc with mortality
# 0.2 (6 in each of its two runs). They came from this defect: the two prey of the consumer
# are extinct from step 101, the consumer then grew to 4e19 individuals at step 150, and the
# founders of its new populations no longer fitted in an integer of the colonisation
# history (`propagule`). With the correction the script gives no warning.
# What changes in the results, and nothing else does (every other element of the saved
# results is identical() to that of the fourth run, apart from the date and the version):
#   T1 (b) post hoc. With mortality 0.2 the consumer is now extinct at step 150, so by the
#       rule fixed before that run the next value, 0.1, is used: the consumer is left in 3
#       sites (42 individuals), abundance and history are identical() and the evolution gap
#       is 0, so the part still passes. The 25 sites of the run recorded above were those
#       of the defect, not of a consumer that persists on its prey. Nor does the new run
#       show one: with mortality 0.1 both prey are extinct well before step 150 and the
#       consumer that is left is starving. What the post hoc part set out to cover, the
#       evolution of a consumer that persists with two traits, is therefore covered by
#       neither run; a design that does it would be a new criterion, for the author to fix.
#   T1 (b), two traits, in the table of coverage: 35 populations at step 150 instead of 24
#       (the consumer is extinct in both). The consumer met the defect in this run too
#       (steps 109 to 111, without prey), and its draws changed those of the other
#       species. The comparisons of
#       T1 (b) are identical() as before.
#
# RUN LOG 2026-12-27 13:46 America/Campo_Grande (fifth run, after the correction; 41 of 42
# parts pass, T10 (e) fails as before; a snapshot, the saved results are the record): no
# warning; T1 (b) post hoc with mortality 0.1, 3 sites, identical() and gap 0.
#
# T1 (b'), a consumer that persists with two traits ----
# =================================================================================================
# Recorded 2026-12-28 America/Campo_Grande. The note above left this case uncovered. The
# criterion was committed in dev/ROADMAP.md (item 2zzzh) before the run and approved by the
# author; its design was chosen from the persistence of the consumer alone. It adds to T1 (b)
# and replaces no part of it.
# What it covers: one configuration and one seed. The multipliers are constant, so it shows
# that the path of `trait_attack` changes nothing when it should not. `trait_differs` (not in
# the criterion) shows that multipliers that depend on the trait do change the same run.
#
# RUN LOG 2026-12-28 16:31 America/Campo_Grande (sixth run; 42 of 43 parts pass, T10 (e) fails
# as before; a snapshot, the saved results are the record): T1 (b') with the consumer in 24
# sites at step 150, 21 of them with prey, and in 3 sites at the recorded step with fewest;
# abundance and history identical() and evolution gap 0. Every other result is identical() to
# that of the fifth run.
