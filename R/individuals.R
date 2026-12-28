#' Individuals from a simulated metacommunity
#'
#' Draws individuals from the populations of a simulated metacommunity and gives each one a
#' trait value, so that intraspecific variation and local adaptation can be studied with the
#' T-statistics of Violle et al. (2012) ([tstats()]).
#'
#' The trait is the environmental optimum of [species_traits()], the one that sets growth in
#' [simulate_metacommunity()]. The value of individual \eqn{k} of species \eqn{j} at site
#' \eqn{i} is
#'
#' \deqn{z_{ijk} = \theta_j + h_j (E_i - \theta_j) + d_{ij} + e_{ijk},}{z_ijk = theta_j +
#'   h_j (E_i - theta_j) + d_ij + e_ijk,}
#'
#' where \eqn{\theta_j}{theta_j} is the optimum of the species, \eqn{E_i}{E_i} the environment
#' of the site, \eqn{h_j}{h_j} (`local_adaptation`) the fraction of the gap between them that the
#' population closes, \eqn{d_{ij} \sim N(0, s_p^2)}{d_ij ~ N(0, s_p^2)} (with \eqn{s_p}{s_p} =
#' `population_sd`) a deviation of the population that does not track the environment (drift,
#' founder effects), and \eqn{e_{ijk} \sim N(0, s_e^2)}{e_ijk ~ N(0, s_e^2)} (with
#' \eqn{s_e}{s_e} = `intraspecific_sd`) the variation among individuals of a population. With
#' `local_adaptation = 0` and `population_sd = 0` all
#' populations of a species share its mean; with `local_adaptation = 1` every population sits on
#' the environment of its site and species no longer differ within a site.
#'
#' With `displacement > 0`, the populations of each site also diverge from one another, as in
#' ecological character displacement. Their means are the equilibrium of
#'
#' \deqn{\mu_{ij} = m_{ij} + c \sum_k p_{ik} (\mu_{ij} - \mu_{ik})
#'   \exp\left(-\frac{(\mu_{ij} - \mu_{ik})^2}{2 w^2}\right),}{mu_ij = m_ij + c sum_k p_ik
#'   (mu_ij - mu_ik) exp(-(mu_ij - mu_ik)^2 / (2 w^2)),}
#'
#' where \eqn{m_{ij} = \theta_j + h_j (E_i - \theta_j) + d_{ij}}{m_ij = theta_j + h_j (E_i -
#' theta_j) + d_ij} is the mean above, \eqn{c} is `displacement`, \eqn{p_{ik}}{p_ik} the share
#' of species \eqn{k} among the individuals of the site and \eqn{w} (`displacement_width`) the
#' width of a Gaussian competition kernel. Each population is pushed away from the populations
#' close to it in trait, more so from abundant ones, and held near \eqn{m_{ij}}{m_ij}, so
#' \eqn{c} sets the strength of competition relative to the selection that keeps the
#' population near \eqn{m_{ij}}{m_ij}. The push from one competitor is largest at a distance
#' \eqn{w} and at most \eqn{c w e^{-1/2}}{c w exp(-1/2)}, about \eqn{0.6 c w}. The
#' equilibrium is found by damped fixed-point iteration from \eqn{m_{ij}}{m_ij}, with steps of
#' \eqn{1 / (1 + c)}. Populations with the same \eqn{m_{ij}}{m_ij}, as with
#' `local_adaptation = 1` and no `population_sd`, are not pushed apart, since the push is
#' symmetric. With \eqn{c > 1}, however, the equilibrium with equal means is unstable:
#' populations whose \eqn{m_{ij}}{m_ij} differ even slightly end up about
#' \eqn{w \sqrt{2 \log c}}{w sqrt(2 log c)} apart, and several equilibria can exist, of which
#' the iteration finds the one reached from \eqn{m_{ij}}{m_ij}. The size of the displacement
#' therefore grows with \eqn{c} only slowly once \eqn{c} exceeds 1.
#'
#' The traits of individuals are drawn after the simulation and do not feed back on the
#' dynamics: abundances are those of the species means. The function describes the pattern
#' that local adaptation would leave in samples of individuals, not its demographic
#' consequences.
#'
#' @section Founder effects and monopolization:
#' `population_sd` and `local_adaptation` treat every population of a species alike, whatever
#' its history. Two further mechanisms make the mean of a population depend on when and how it
#' was founded, from the colonisation history recorded by [simulate_metacommunity()] (see
#' [colonisation_history()]). Both need the last step (`step = NULL`). For a population founded
#' at step \eqn{a_{ij}}{a_ij} by \eqn{n_{ij}}{n_ij} individuals, with migrant load
#' \eqn{L_{ij}}{L_ij} since then and \eqn{T} steps in the simulation:
#'
#' * **Founder effects** (`founder_sd`, \eqn{s_f}{s_f}): the population starts from the mean of
#'   its founders, a deviation \eqn{f_{ij} \sim N(0, s_f^2 / n_{ij})}{f_ij ~ N(0, s_f^2 / n_ij)}
#'   from the species mean, so few founders deviate more. `founder_sd` is thus the deviation
#'   of a population founded by a single individual. The deviation persists, and gene flow
#'   erodes it toward the species mean: it is multiplied by \eqn{g_{ij} = \exp(-\gamma
#'   L_{ij})}{g_ij = exp(-gamma L_ij)}, where \eqn{\gamma}{gamma} is `gene_flow`.
#' * **Monopolization** (`monopolization`, a rate \eqn{\rho}{rho} per step): after arrival the
#'   population adapts to its site, closing a share \eqn{u_{ij}}{u_ij} of the gap between the
#'   optimum of the species and the environment. Without gene flow, \eqn{u_{ij} = 1 -
#'   \exp(-\rho t_{ij})}{u_ij = 1 - exp(-rho t_ij)}, where \eqn{t_{ij} = T - a_{ij}}{t_ij = T -
#'   a_ij} is the age of the population. Newcomers pull it back toward the species mean, so
#'   \eqn{du/dt = \rho (1 - u) - \gamma \bar m u}{du/dt = rho (1 - u) - gamma mbar u}, with
#'   \eqn{\bar m = L_{ij} / t_{ij}}{mbar = L_ij / t_ij} the mean migrant load per step since
#'   arrival, whose solution is \eqn{u_{ij} = \rho / (\rho + \gamma \bar m) [1 - \exp(-\rho
#'   t_{ij} - \gamma L_{ij})]}{u_ij = rho / (rho + gamma mbar) (1 - exp(-rho t_ij - gamma
#'   L_ij))}: adaptation tends to a balance between selection and migration instead of
#'   reaching the environment. Early colonists have had longer to adapt and end up closer to
#'   the environment of their site than late arrivals, which is the evolution-mediated
#'   priority effect of the monopolization hypothesis (Urban & De Meester 2009; De Meester et
#'   al. 2016). The gap between early and late colonists is largest when \eqn{1 / \rho}{1 /
#'   rho} is close to the spread of arrival times; much faster adaptation brings every
#'   population to the balance and erases it. It combines with
#'   `local_adaptation` (\eqn{h_j}{h_j}) so that the share of the gap closed is
#'   \eqn{h_j + (1 - h_j) u_{ij}}{h_j + (1 - h_j) u_ij}.
#'
#' The mean of the population is then \eqn{\theta_j + [h_j + (1 - h_j) u_{ij}] (E_i -
#' \theta_j) + d_{ij} + g_{ij} f_{ij}}{theta_j + (h_j + (1 - h_j) u_ij) (E_i - theta_j) + d_ij
#' + g_ij f_ij}, before character displacement. Use `population_sd` for deviations unrelated to
#' history (drift at equilibrium, unmeasured microhabitat), `local_adaptation` for adaptation
#' that every population reaches whatever its age, `founder_sd` for random deviations set at
#' colonisation and kept by isolation, and `monopolization` for adaptation that depends on
#' arrival order. The two arrival-dependent mechanisms leave different signatures: founder
#' deviations are random in direction and largest in populations founded by few individuals
#' and receiving few immigrants, while monopolization moves populations toward the environment
#' of their site, more so the earlier they arrived. With `gene_flow = 0` neither is eroded.
#' Erosion of founder deviations multiplies them by the product of the shares of residents over
#' the steps, approximated by \eqn{\exp(-L)}{exp(-L)}; monopolization assumes newcomers arrived
#' at a constant rate since arrival, \eqn{\bar m}{mbar}, rather than following the steps in
#' which they actually came.
#'
#' Limits of the two mechanisms:
#'
#' * They need the last step (`step = NULL`): the colonisation history is recorded at the end
#'   of the simulation only, so a recorded `step` other than the last gives an error.
#' * They need arrivals spread over time. Without extirpation and with little dispersal, every
#'   population is founded at the start or during `seed_steps`, all have about the same age,
#'   and monopolization cannot separate early from late colonists. Use `extirpation > 0` and
#'   some `dispersal`, so that populations are lost and founded again throughout the
#'   simulation, and check the spread of arrival times with [colonisation_history()].
#' * The gap between early and late colonists does not grow without bound with
#'   `monopolization`: it is largest when \eqn{1 / \rho}{1 / rho} is close to the spread of
#'   arrival times, and much faster adaptation brings every population to the balance with
#'   migration and erases it. In a simulation of 200 steps, the difference in the share of the
#'   gap closed between colonists that arrived before and after the median rose from 0.14 at
#'   \eqn{\rho = 0.002}{rho = 0.002} to 0.40 at 0.02 and fell to 0.11 at 0.2. Choose the range
#'   of `monopolization` (for instance, a prior in approximate Bayesian computation) from the
#'   arrival times of the simulation.
#' * Like the other trait deviations, they do not feed back on the dynamics: early colonists
#'   are better matched to their site but do not grow faster or compete better, so the
#'   demographic part of the monopolization hypothesis is not simulated.
#'
#' @param x An `mc_sim` object from [simulate_metacommunity()] or [simulate_individuals()]
#'   (or an `mc_evolving` one from [simulate_evolving_metacommunity()]).
#' @param n Number of individuals measured in each population, or all of them when the
#'   population is smaller. One whole number, 1 or more, or `Inf` for all individuals.
#'   Ignored when `fraction` is given. With `source = "snapshot"` it can also have one number
#'   per site, as in field data with a different sample size in each site: a vector named
#'   with the sites, in any order, or without names in the order of the sites; the number of
#'   a site holds for each population (species) of that site.
#' @param fraction Optional probability that each individual is measured, so that the number
#'   measured in a population is Binomial(abundance, `fraction`), proportional to abundance on
#'   average. One number greater than 0 and up to 1, or `NULL`.
#' @param cover Optional share of the abundance of each site covered by the species measured
#'   (one number greater than 0 and up to 1, or `NULL`): species are taken from the most
#'   abundant down until they reach `cover`, and the rest are not measured, as in field
#'   protocols that measure the species making up 80% of the
#'   abundance (Pakeman & Quested 2007). `NULL` (the default) measures every species.
#' @param min_n Populations with fewer individuals measured than `min_n` are left out, as when
#'   populations with a single individual are removed before computing T-statistics. One whole
#'   number, 1 or more.
#' @param local_adaptation Fraction (0 to 1) of the gap between the optimum of the species and
#'   the environment of the site that each population closes; one value or one per species
#'   (named by species, or in their order). The same holds for the two standard deviations.
#' @param population_sd Standard deviation of the deviations of populations from the species
#'   mean that do not track the environment; one value or one per species.
#' @param intraspecific_sd Standard deviation of trait values among the individuals of a
#'   population; one value or one per species.
#' @param displacement Strength of character displacement among the populations of a site
#'   (`c` in Details), relative to the selection that keeps each population near its mean
#'   without competitors; 0 (the default) for none. One finite number, 0 or more.
#' @param displacement_width Width `w` of the Gaussian competition kernel of character
#'   displacement, in units of the trait: one number greater than 0 (`Inf` allowed). The
#'   default, `NULL`, is the mean niche breadth (`sigma`) of the species.
#' @param step Recorded step to sample (one or more numbers), as in `record_steps`; `NULL` (the
#'   default) uses the abundances at the last step (with `source = "snapshot"`, the last
#'   recorded step). Several steps simulate collections on several
#'   dates: each date is sampled on its own (new individuals, drawn from the populations then), and
#'   the result gets a column `step`. The deviations of each population from `population_sd` (and
#'   `founder_sd`) are kept across dates, so populations change between dates only through the
#'   simulation. For evolving metacommunities, the records keep only the lineages extant at the end,
#'   so an earlier date misses species that died out later.
#' @param env Optional environment of each site at the sampled step, or, with several steps, a
#'   matrix with one column per step (a vector is used for every date). The default is the
#'   environment of the landscape for every date; give it for simulations with `env_time`. With `source = "evolution"` the environment comes from the
#'   simulation.
#' @param founder_sd Standard deviation of the founder deviation of a population founded by a
#'   single individual (\eqn{s_f}{s_f} in the section Founder effects and monopolization); the
#'   deviation of a population founded by \eqn{n} individuals has standard deviation
#'   `founder_sd / sqrt(n)`. One value or one per species; 0 (the default) for none.
#' @param monopolization Rate per time step (\eqn{\rho}{rho}) at which a population closes the
#'   gap between the optimum of its species and the environment of its site after it arrives,
#'   so that early colonists end up better adapted than late ones. One value or one per
#'   species; 0 (the default) for none.
#' @param gene_flow Rate (\eqn{\gamma}{gamma}) at which immigration erodes founder deviations
#'   and adaptation since arrival, per unit of migrant load: 1 (the default) when every
#'   newcomer mixes fully with the residents, 0 for no erosion. One value or one per species.
#'   Has no effect without `founder_sd` or `monopolization`.
#' @param session_sd Standard deviation of an error shared by all individuals measured in the
#'   same session, such as a difference between measurers or calibrations; it is added to
#'   `trait`, not to `population_mean`. 0 (the default) for none. What a session is depends on
#'   `session`. With a single step and `session = "step"`, there is one session, so the error
#'   is a constant added to every individual, which vanishes from any statistic centred on
#'   means (deviations from population means, variance components) and has no effect on them.
#'   One finite number, 0 or more.
#' @param visits Number of visits to each site at each sampled step. Each visit samples its own
#'   individuals (`n` or `fraction` per population and visit) from the same populations, whose
#'   means do not change between visits of the same step, and the result gets a column
#'   `visit`. 1 (the default) for one. One whole number, 1 or more.
#' @param session What shares the error of `session_sd`: `"step"` (the default), all the
#'   individuals of a date, at every site; `"visit"`, the individuals of one visit to one
#'   site at one step (every species measured then), as when each visit to a pond is a field
#'   session; or a vector of session labels, one per site (named with the sites in any
#'   order, or unnamed in their order), as when each group of ponds is measured by one
#'   observer or on one day: the sites with the same label then share one shift per date
#'   (`step`) and trait, in every visit of that date, and get another at each date.
#' @param measurement_var Variance of the measurement error: an independent normal error
#'   added to each measurement (each row), after the error of `session_sd`. One value or one
#'   per trait, finite and not negative; 0 (the default) for none. `intraspecific_sd` is not
#'   a measurement error here: its variation belongs to the individual, is shared by its
#'   `replicates` and is part of the true trait.
#' @param measurement_icc Repeatability of the measurements, as an alternative to
#'   `measurement_var` (giving both is an error): one value or one per trait, greater than 0
#'   and up to 1. The error variance of trait \eqn{k} is then
#'   \eqn{P_k (1 - r_k) / r_k}{P_k (1 - r_k) / r_k}, with \eqn{r_k} the repeatability and
#'   \eqn{P_k} the variance of the true trait within populations (a species in a site at a
#'   date), pooled over the populations of the call (all dates and visits) and estimated
#'   from the individuals sampled, before any error; the variances used are in the attribute
#'   `"measurement_var"` of the result. It needs a population with two or more individuals.
#'   `NULL` (the default) for none.
#' @param replicates Number of measurements of each individual. With more than 1, each
#'   individual gets that many consecutive rows, numbered in a column `replicate`, which
#'   share the true trait and the error of `session_sd` and have independent measurement
#'   errors (without `measurement_var` or `measurement_icc` they are equal). One whole
#'   number, 1 (the default) or more.
#' @param true_trait Should the result also have the true value of each trait, before the
#'   error of `session_sd` and the measurement error? `TRUE` adds a column `true_<trait>` for
#'   each trait (`true_trait` with one trait); `oracle = TRUE` adds them too. `FALSE` by
#'   default.
#' @param source Where the individuals come from: `"traits"` (the default) builds them from
#'   the optimum of each species with the arguments above; `"evolution"` takes them from a
#'   simulation run with `evolution` ([evolution_control()]), as the genetic mean plus the
#'   plastic part of each population at the sampled step, and draws individuals around them with
#'   the genetic plus environmental variance of each species (`genetic_var + env_var`, plus,
#'   for a species of several lineages, the variance among them in the site; with
#'   `mutation_var` or `loci` in [evolution_control()], the genetic variance of each
#'   population at the last step takes the place of `genetic_var`, and with `loci` only the
#'   last step can be sampled), so that
#'   the T-statistics of [tstats()] reflect the variation that evolved. For a simulation of
#'   individuals with `canalization`, the mean also has the canalization offset of the
#'   population and the variance is the one expressed, times the mean of \eqn{(1 -
#'   \kappa)^2}{(1 - kappa)^2} of its individuals (see the section Canalization of
#'   [simulate_individuals()]). `intraspecific_sd`,
#'   when given, then adds variation such as measurement error, and `local_adaptation`,
#'   `population_sd`, `displacement`, `founder_sd`, `monopolization` and `env` must keep their
#'   defaults (`env` is the environment at the sampled step). At a `step` before the last, the
#'   simulation needs `record_steps` with that step, which keep the genetic means (and, for
#'   evolving metacommunities, of the lineages extant at the end). Evolving metacommunities from [simulate_evolving_metacommunity()] are accepted
#'   too. With several evolving traits (one per niche axis), individuals are drawn from a
#'   multivariate normal with covariance \eqn{G + E}{G + E} of their species, and
#'   `intraspecific_sd` takes one value or one per trait; the output then has, for each trait,
#'   the columns `env_<trait>` and `mean_<trait>` and the trait itself (named after its axis)
#'   instead of `env`, `optimum`, `population_mean` and `trait`, with the trait names in the
#'   attribute `"traits"`. `session_sd` shifts each trait on its own.
#'
#'   `"snapshot"` takes the individuals themselves from the snapshots of
#'   [simulate_individuals()] run with `record_steps` and
#'   `individual_control(snapshots = TRUE)`, instead of drawing new ones around the means of
#'   the populations, so that the sample carries the realised covariance among traits, the
#'   linkage disequilibrium and the drift of the simulation. At each `step` (one or more
#'   recorded steps, each sampled on its own) `n` individuals of each population are drawn
#'   without replacement, or each individual is kept with probability `fraction`. A
#'   population with fewer individuals than `n` gives all of them: these populations are
#'   listed in the attribute `"shortfall"` of the result (a data frame with `step`, `site`,
#'   `species`, `asked` and `got`, with no rows when there is none) and one warning is given;
#'   `n = Inf` asks for all and gives neither. Each of the `visits` draws its own sample
#'   from the same snapshot, so that an individual can be measured in two visits. The trait
#'   is the phenotype of the individual, plus a normal error of standard deviation
#'   `intraspecific_sd` when this is given (one value or one per trait) and the error of
#'   `session_sd`; for a measurement error with replicates or a repeatability, use
#'   `measurement_var` or `measurement_icc` instead (the error of `intraspecific_sd` is
#'   drawn once per individual and counts as part of its true trait). `local_adaptation`, `population_sd`, `displacement`,
#'   `displacement_width`, `env`, `cover`, `founder_sd`, `monopolization` and `gene_flow`
#'   must keep their defaults.
#' @param oracle With `source = "snapshot"`, should the result also have what a field study
#'   does not see? `TRUE` adds every other column of the snapshot with the prefix `oracle_`:
#'   the breeding value, the plastic part (with plasticity), the environment of the microsite
#'   the realised fitness and the natal site of the individual (see the value of
#'   [simulate_individuals()]),
#'   one column per trait where the snapshot has one (as `oracle_breeding_value_<trait>`).
#'   It also adds the true traits (see `true_trait`). `FALSE` by default; `TRUE` with
#'   another `source` is an error.
#' @return Data frame with one row per individual and the columns `step` (with several steps),
#'   `visit` (with several visits), `site`, `species`,
#'   `individual` (its number within the population), `abundance` (of the population), `env`
#'   (of the site), `optimum` (of the species), `population_mean` (the expected value of the
#'   population, \eqn{m_{ij}}{m_ij} above, after character displacement) and
#'   `trait`, and with `founder_sd` or `monopolization` also `arrival` (the step at which the
#'   population was founded), before `trait`. Populations with no individual measured are
#'   absent.
#'
#'   With `source = "snapshot"`, the columns are `step` and `visit` (as above), `site`,
#'   `species`, `individual` (the `id` of the individual in the snapshot), `abundance` (the
#'   number of individuals of its population in the snapshot) and `trait` (its phenotype),
#'   or, with several traits, one column per trait named after its axis, with the trait names
#'   in the attribute `"traits"`; then the `oracle_` columns with `oracle = TRUE`. The
#'   attribute `"shortfall"` lists the populations with fewer individuals than asked.
#'
#'   For every source, `replicates` above 1 adds a column `replicate` after `individual`
#'   (and one row per measurement), and `true_trait = TRUE` (or `oracle = TRUE`) adds the
#'   columns `true_<trait>` at the end. The trait columns then hold the measurements: the
#'   true trait, plus the error of the session, plus the measurement error, drawn in this
#'   order. With `measurement_icc`, the attribute `"measurement_var"` has the error variance
#'   of each trait.
#' @references Violle, C., Enquist, B. J., McGill, B. J., Jiang, L., Albert, C. H., Hulshof,
#'   C., Jung, V., & Messier, J. (2012). The return of the variance: intraspecific variability
#'   in community ecology. *Trends in Ecology & Evolution*, 27, 244--252.
#'   \doi{10.1016/j.tree.2011.11.014}
#'
#'   Pakeman, R. J., & Quested, H. M. (2007). Sampling plant functional traits: what proportion
#'   of the species need to be measured? *Applied Vegetation Science*, 10, 91--96.
#'   \doi{10.1111/j.1654-109x.2007.tb00507.x}
#'
#'   Urban, M. C., & De Meester, L. (2009). Community monopolization: local adaptation enhances
#'   priority effects in an evolving metacommunity. *Proceedings of the Royal Society B:
#'   Biological Sciences*, 276, 4129--4138. \doi{10.1098/rspb.2009.1382}
#'
#'   De Meester, L., Vanoverbeke, J., Kilsdonk, L. J., & Urban, M. C. (2016). Evolving
#'   perspectives on monopolization and priority effects. *Trends in Ecology & Evolution*, 31,
#'   136--146. \doi{10.1016/j.tree.2015.12.009}
#' @seealso [colonisation_history()] for the arrival history; [tstats()] for the T-statistics; [subsample_individuals()] and
#'   [trait_rarefaction()] for the same sampling schemes on real data.
#' @family trait variation among individuals
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' set.seed(1)
#' tree <- treeshapesim::sim_tree_shape(15)
#' sim <- simulate_metacommunity(landscape_implicit(10), species_traits(tree),
#'                               competition_matrix(tree, "none"), n_steps = 100,
#'                               seed_steps = 1:5)
#' ind <- sample_individuals(sim, n = 10, local_adaptation = 0.5, intraspecific_sd = 2)
#' head(ind)
#' # arrival-dependent deviations need colonisation after the start: extirpation and dispersal
#' sim2 <- simulate_metacommunity(landscape_implicit(20), species_traits(tree),
#'                                competition_matrix(tree, "phylo"), n_steps = 200,
#'                                dispersal = 0.005, extirpation = 0.01)
#' # founder effects: deviations set at colonisation, larger with few founders, eroded by
#' # immigration
#' founders <- sample_individuals(sim2, founder_sd = 2, intraspecific_sd = 0.5)
#' # monopolization: early colonists close more of the gap to the environment of their site
#' mono <- sample_individuals(sim2, monopolization = 0.02, intraspecific_sd = 0)
#' closed <- (mono$population_mean - mono$optimum) / (mono$env - mono$optimum)
#' early <- mono$arrival <= stats::median(mono$arrival)
#' c(early = mean(closed[early]), late = mean(closed[!early]))
#' # the individuals of a run of simulate_individuals(), with a sample size for each site
#' ls <- landscape_grid(side = 2, disp_scale = 0.5)
#' ls$env <- c(40, 45, 55, 60)
#' ponds <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
#' run <- simulate_individuals(
#'   ls, ponds, cbind(sp1 = rep(60, 4)), dispersal = 0.05, n_steps = 20,
#'   record_steps = c(10, 20),
#'   evolution = evolution_control(genetic_var = 4, env_var = 2),
#'   control = individual_control(selection = "fecundity", microsites = 60,
#'                                snapshots = TRUE))
#' field <- sample_individuals(run, n = c(30, 35, 40, 50), source = "snapshot")
#' table(field$site)
#' # two dates, with the breeding values that the field does not see
#' dates <- sample_individuals(run, n = 20, step = c(10, 20), source = "snapshot",
#'                             oracle = TRUE)
#' head(dates)
#' @export
sample_individuals <- function(x, n = 10, fraction = NULL, local_adaptation = 0,
                               population_sd = 0, intraspecific_sd = 1, displacement = 0,
                               displacement_width = NULL, step = NULL, env = NULL,
                               cover = NULL, min_n = 1, founder_sd = 0, monopolization = 0,
                               gene_flow = 1, source = c("traits", "evolution", "snapshot"),
                               session_sd = 0, visits = 1, session = c("step", "visit"),
                               oracle = FALSE, measurement_var = 0, measurement_icc = NULL,
                               replicates = 1, true_trait = FALSE) {
  if (inherits(x, "mc_evolving")) x <- as_metacommunity(x)
  if (!inherits(x, "mc_sim")) {
    stop("sample_individuals(): `x` must be a simulation from simulate_metacommunity()",
         call. = FALSE)
  }
  source <- match.arg(source)
  check_number(session_sd, "session_sd", lower = 0)
  session <- if (missing(session)) list(type = "step") else {
    sampling_sessions(session, rownames(x$abundance))
  }
  check_flag(oracle, "oracle")
  if (oracle && source != "snapshot") {
    stop("`oracle = TRUE` needs `source = \"snapshot\"`", call. = FALSE)
  }
  check_flag(true_trait, "true_trait")
  measurement <- check_measurement(measurement_var, measurement_icc, replicates,
                                   true_trait || oracle)
  check_sampling_design(visits, n, fraction, cover, min_n, displacement, displacement_width,
                        step, per_site = source == "snapshot")
  if (source == "snapshot") {
    check_individuals_from_snapshot(local_adaptation, population_sd, displacement,
                                    displacement_width, env, cover, founder_sd,
                                    monopolization, gene_flow)
    return(individuals_snapshot_sample(
      x, n = n, fraction = fraction, step = step, min_n = min_n,
      extra_sd = if (missing(intraspecific_sd)) 0 else intraspecific_sd, visits = visits,
      session = session, session_sd = session_sd, oracle = oracle,
      measurement = measurement))
  }
  env <- check_step_env(env, step)
  args <- mget(setdiff(names(formals(sample_individuals)),
                       c("x", "session_sd", "visits", "session", "oracle", "measurement_var",
                         "measurement_icc", "replicates", "true_trait")))
  if (missing(intraspecific_sd)) args$intraspecific_sd <- NULL
  if (length(step) <= 1 && visits == 1) {
    out <- do.call(individuals_at, c(list(x = quote(x)), args))
    return(measure_individuals(out, 1, 1, session, session_sd, measurement))
  }
  sample_occasions(x, args, step, env, visits, session, session_sd, measurement)
}

#' what shares the error of `session_sd`: "step" or "visit", or a vector of session labels,
#' one per site (named with the sites in any order, or in their order); returns a list with
#' `type` ("step", "visit" or "group") and, for "group", `groups`, the label of each site
#' (a character vector named with the sites)
#' @noRd
sampling_sessions <- function(session, sites) {
  # the default written out is "step", as before
  if (identical(session, c("step", "visit"))) return(list(type = "step"))
  if (is.character(session) && length(session) == 1 && is.null(names(session))) {
    return(list(type = match.arg(session, c("step", "visit"))))
  }
  if (is.factor(session)) session <- stats::setNames(as.character(session), names(session))
  if (!(is.character(session) || is.numeric(session)) || anyNA(session)) {
    stop("`session` must be \"step\", \"visit\" or a vector of session labels (without ",
         "NA), one per site", call. = FALSE)
  }
  if (is.null(names(session))) {
    if (length(session) != length(sites)) {
      stop("`session` as a vector needs one label per site (", length(sites), "), not ",
           length(session), call. = FALSE)
    }
    names(session) <- sites
  }
  unknown <- setdiff(names(session), sites)
  if (length(unknown) > 0) {
    stop("`session` has names that are not sites of `x`: ", toString(unknown),
         call. = FALSE)
  }
  if (length(session) != length(sites) || !all(sites %in% names(session))) {
    stop("`session` with names needs one label for each site (", length(sites), "), once",
         call. = FALSE)
  }
  groups <- session[sites]
  list(type = "group", groups = stats::setNames(as.character(groups), sites))
}

#' checks `measurement_var`, `measurement_icc` and `replicates` of sample_individuals() (the
#' number of values per trait is checked by measure_individuals(), which knows the traits);
#' returns them in a list, with `true_trait`
#' @noRd
check_measurement <- function(measurement_var, measurement_icc, replicates, true_trait) {
  var_ok <- is.numeric(measurement_var) && length(measurement_var) >= 1 &&
    !anyNA(measurement_var) && all(measurement_var >= 0 & is.finite(measurement_var))
  if (!var_ok) {
    stop("`measurement_var` must be variances, finite and not negative: one value or one ",
         "per trait", call. = FALSE)
  }
  if (!is.null(measurement_icc)) {
    if (any(measurement_var != 0)) {
      stop("give `measurement_var` or `measurement_icc`, not both", call. = FALSE)
    }
    icc_ok <- is.numeric(measurement_icc) && length(measurement_icc) >= 1 &&
      !anyNA(measurement_icc) && all(measurement_icc > 0 & measurement_icc <= 1)
    if (!icc_ok) {
      stop("`measurement_icc` must be repeatabilities greater than 0 and up to 1: one ",
           "value or one per trait", call. = FALSE)
    }
  }
  check_count(replicates, "replicates")
  list(var = measurement_var, icc = measurement_icc, replicates = replicates,
       true_trait = true_trait)
}

#' the measurement of the individuals of `out` (all the dates and visits of a call): the
#' shift shared by the individuals of each session (session_shift()), then the replicates
#' of each individual and an independent error of each measurement, with the variance of
#' `measurement_var` or that implied by `measurement_icc`, and the columns of the true
#' traits. `date` is the index of the step of each row; `session` comes from
#' sampling_sessions() and `m` from check_measurement(). With the defaults of `m` nothing is
#' drawn or changed beyond the shift
#' @noRd
measure_individuals <- function(out, date, visits, session, session_sd, m) {
  traits <- attr(out, "traits") %||% "trait"
  q <- length(traits)
  per_trait <- function(v, name) {
    if (!length(v) %in% c(1, q)) {
      stop("`", name, "` needs one value or one per trait (", q, "), not ", length(v),
           call. = FALSE)
    }
    rep_len(v, q)
  }
  error_var <- per_trait(m$var, "measurement_var")
  icc <- if (!is.null(m$icc)) per_trait(m$icc, "measurement_icc")
  date <- rep_len(date, nrow(out))
  visit <- if (visits > 1) out$visit else 1
  key <- switch(session$type, step = date, visit = paste(date, out$site, visit),
                group = paste(date, session$groups[out$site]))
  truth <- if (m$true_trait || !is.null(icc)) unclass(out[traits])
  out <- session_shift(out, session_sd, key)
  if (!is.null(icc)) {
    # the variance of the true trait within populations (a species in a site at a date),
    # pooled over the populations of the call
    pop <- paste(date, out$site, out$species)
    pop <- match(pop, unique(pop))
    df <- length(pop) - max(pop, 0)
    if (df < 1) {
      stop("`measurement_icc` needs a population with 2 or more individuals measured, for ",
           "the variance within populations", call. = FALSE)
    }
    within <- vapply(truth, function(z) {
      sum((z - group_mean(z, pop, max(pop))[pop])^2) / df
    }, numeric(1))
    error_var <- within * (1 - icc) / icc
  }
  kept <- attributes(out)[setdiff(names(attributes(out)), c("names", "row.names", "class"))]
  rows <- seq_len(nrow(out))
  if (m$replicates > 1) {
    rows <- rep(rows, each = m$replicates)
    at <- match("individual", names(out))
    out <- cbind(out[rows, seq_len(at), drop = FALSE],
                 replicate = rep(seq_len(m$replicates), length.out = length(rows)),
                 out[rows, -seq_len(at), drop = FALSE])
    rownames(out) <- NULL
  }
  for (a in seq_len(q)) {
    # drawn only when asked, after the shifts of the sessions
    if (error_var[a] > 0) {
      out[[traits[a]]] <- out[[traits[a]]] + stats::rnorm(nrow(out), 0, sqrt(error_var[a]))
    }
  }
  if (m$true_trait) {
    for (a in seq_len(q)) out[[paste0("true_", traits[a])]] <- truth[[a]][rows]
  }
  for (name in names(kept)) attr(out, name) <- kept[[name]]
  if (!is.null(icc)) attr(out, "measurement_var") <- stats::setNames(error_var, traits)
  out
}

#' checks the arguments of sample_individuals() that say how many individuals are measured,
#' the character displacement and the steps sampled
#' @noRd
check_sampling_design <- function(visits, n, fraction, cover, min_n, displacement,
                                  displacement_width, step, per_site = FALSE) {
  check_count(visits, "visits")
  # with `source = "snapshot"`, `n` can have one number per site, checked against the sites
  # by snapshot_sample_size()
  if (!per_site) check_sample_size(n)
  check_number(fraction, "fraction", 0, 1, open = c(TRUE, FALSE), null_ok = TRUE)
  check_number(cover, "cover", 0, 1, open = c(TRUE, FALSE), null_ok = TRUE)
  check_count(min_n, "min_n")
  check_number(displacement, "displacement", lower = 0)
  check_number(displacement_width, "displacement_width", lower = 0, open = TRUE,
               finite = FALSE, null_ok = TRUE)
  if (!is.null(step) && (!is.numeric(step) || length(step) == 0 || anyNA(step))) {
    stop("`step` must be recorded steps (numbers) or NULL", call. = FALSE)
  }
  if (anyDuplicated(step)) {
    stop("`step` has repeated steps: for several visits to each site at the same step, use ",
         "`visits`", call. = FALSE)
  }
  invisible(NULL)
}

#' the environment given to sample_individuals(): a matrix of one column becomes a vector when
#' one step is sampled, and a matrix must have one column per step
#' @noRd
check_step_env <- function(env, step) {
  if (is.matrix(env) && ncol(env) == 1 && length(step) <= 1) env <- env[, 1]
  if (is.matrix(env) && ncol(env) != max(1, length(step))) {
    stop("`env` as a matrix needs one column per step (", max(1, length(step)), ")",
         call. = FALSE)
  }
  env
}

#' individuals of several dates or visits: each is sampled on its own, with the deviations of
#' each population (of `population_sd` and `founder_sd`) kept across them, and a shift shared
#' by the individuals of each session; `args` are the arguments of individuals_at()
#' @noRd
sample_occasions <- function(x, args, step, env, visits, session, session_sd, measurement) {
  dims <- dim(x$abundance)
  args$draws <- list(population = matrix(stats::rnorm(prod(dims)), dims[1]),
                     founder = matrix(stats::rnorm(prod(dims)), dims[1]))
  steps <- if (is.null(step)) list(NULL) else as.list(step)
  occasions <- expand.grid(visit = seq_len(visits), date = seq_along(steps))
  samples <- lapply(seq_len(nrow(occasions)), function(o) {
    i <- occasions$date[o]
    args$step <- steps[[i]]
    if (is.matrix(env)) args$env <- env[, i]
    d <- do.call(individuals_at, c(list(x = quote(x)), args))
    out <- d
    if (visits > 1) out <- cbind(visit = rep(occasions$visit[o], nrow(d)), out)
    if (length(steps) > 1) out <- cbind(step = rep(step[i], nrow(d)), out)
    attr(out, "traits") <- attr(d, "traits")
    attr(out, "date") <- rep(i, nrow(d))
    out
  })
  date <- unlist(lapply(samples, attr, "date"))
  traits <- attr(samples[[1]], "traits")
  out <- do.call(rbind, samples)
  attr(out, "traits") <- traits
  rownames(out) <- NULL
  measure_individuals(out, date, visits, session, session_sd, measurement)
}

#' adds to the traits a deviation of standard deviation `sd` shared by the individuals with the
#' same `key` (a date, or a visit to a site), one per trait
#' @noRd
session_shift <- function(out, sd, key) {
  if (sd == 0 || nrow(out) == 0) return(out)
  key <- rep_len(key, nrow(out))
  sessions <- unique(key)
  for (a in attr(out, "traits") %||% "trait") {
    shift <- stats::rnorm(length(sessions), 0, sd)
    out[[a]] <- out[[a]] + shift[match(key, sessions)]
  }
  out
}

#' the individuals of one date; `draws` gives standard normal deviations of each population
#' (sites x species of `x$abundance`) to share among dates
#' @noRd
individuals_at <- function(x, n = 10, fraction = NULL, local_adaptation = 0,
                           population_sd = 0, intraspecific_sd = 1, displacement = 0,
                           displacement_width = NULL, step = NULL, env = NULL,
                           cover = NULL, min_n = 1, founder_sd = 0, monopolization = 0,
                           gene_flow = 1, source = "traits", draws = NULL) {
  if (source == "evolution") step <- evolved_sampling_step(x, step)
  if (source == "evolution" && length(dim(x$evolution$genetic)) == 3) {
    return(individuals_mv(x, n = n, fraction = fraction, step = step, env = env,
                          cover = cover, min_n = min_n,
                          intraspecific_sd = if (missing(intraspecific_sd)) 0 else
                            intraspecific_sd,
                          fixed = c(local_adaptation, population_sd, displacement,
                                    founder_sd, monopolization,
                                    !is.null(displacement_width), any(gene_flow != 1))))
  }
  if (source == "evolution") {
    env <- evolved_sampling_env(x, step, env, local_adaptation, population_sd, displacement,
                                founder_sd, monopolization)
    extra_sd <- if (missing(intraspecific_sd)) 0 else intraspecific_sd
  }
  abundance <- sampled_abundance(x, step)
  sites <- rownames(abundance)
  species <- colnames(abundance)
  niche <- sim_niche(x)
  env <- site_environment(env, niche, sites)
  par <- population_parameters(species, local_adaptation, population_sd, intraspecific_sd,
                               founder_sd, monopolization, gene_flow)
  historical <- any(par$founder_sd > 0) || any(par$monopolization > 0)
  history <- if (historical) {
    arrival_terms(x, step, sites, species, par$monopolization, par$gene_flow)
  }
  # `n`, `fraction`, `cover` and `min_n` were checked by sample_individuals()
  measured <- measured_individuals(abundance, n, fraction, cover, min_n)
  theta <- niche$traits[species, "optimum"]
  ind_var <- NULL
  if (source == "evolution") {
    state <- evolved_populations(x, sites, species, step)
    pop_mean <- state$mean
    # negative values were refused with `intraspecific_sd` above
    extra_sd <- per_species(extra_sd, species, "intraspecific_sd")
    ind_var <- sweep(state$var, 2, extra_sd^2, "+")
    measured[is.na(pop_mean)] <- 0
  } else {
    pop_mean <- trait_population_means(env, theta, par, history, draws, abundance,
                                       displacement, displacement_width, niche)
  }
  individuals_table(measured, sites, species, abundance, env, theta, pop_mean,
                    history$arrival, par$intraspecific_sd, ind_var)
}

#' the table of individuals of one date: one row per individual measured (`measured`, sites x
#' species), with its trait drawn around the mean of its population with the standard deviation
#' of its species (`ind_sd`) or the variance of its population (`ind_var`, when given)
#' @noRd
individuals_table <- function(measured, sites, species, abundance, env, theta, pop_mean,
                              arrival, ind_sd, ind_var = NULL) {
  at <- measured_rows(measured, length(sites))
  rows <- at$rows
  out <- data.frame(site = sites[at$site_of][rows], species = species[at$species_of][rows],
                    individual = sequence(at$counts),
                    abundance = as.vector(abundance)[at$occupied][rows],
                    env = env[at$site_of][rows], optimum = theta[at$species_of][rows],
                    population_mean = pop_mean[at$occupied][rows], stringsAsFactors = FALSE)
  if (!is.null(arrival)) out$arrival <- arrival[at$occupied][rows]
  spread <- if (is.null(ind_var)) ind_sd[at$species_of][rows] else
    sqrt(ind_var[at$occupied][rows])
  out$trait <- out$population_mean + stats::rnorm(nrow(out)) * spread
  out
}

#' the environment of each site: `env`, or that of the landscape when NULL, after checking
#' that the simulation has one environmental axis and that there is one number per site
#' @noRd
site_environment <- function(env, niche, sites) {
  n_sites <- length(sites)
  if (niche$n_axes > 1) {
    stop("sample_individuals() needs a simulation with one environmental axis, not ",
         niche$n_axes, call. = FALSE)
  }
  if (is.null(env)) env <- niche$env
  if (!is.numeric(env) || length(env) != n_sites || anyNA(env)) {
    stop("`env` needs one number per site (", n_sites, ")", call. = FALSE)
  }
  env[site_order(names(env), sites, "`env`", "`x`")]
}

#' the step to sample of a simulation with evolution: NULL (the state at the end) for the last
#' step when it was not recorded
#' @noRd
evolved_sampling_step <- function(x, step) {
  recorded <- dimnames(x$evolution$history)
  if (!is.null(step) && step == x$n_steps &&
      !step_label(step) %in% recorded[[length(recorded)]]) {
    step <- NULL
  }
  step
}

#' the environment of a simulation with evolution at the sampled step, after checking that the
#' arguments that build population means from the optima of species keep their defaults
#' @noRd
evolved_sampling_env <- function(x, step, env, local_adaptation, population_sd, displacement,
                                 founder_sd, monopolization) {
  if (is.null(x$evolution$genetic)) {
    stop("`source = \"evolution\"` needs a simulation run with `evolution`", call. = FALSE)
  }
  check_no_env(env)
  env <- evolved_environment(x, step)
  check_means_from_simulation(local_adaptation, population_sd, displacement, founder_sd,
                              monopolization)
  env
}

#' stops when an argument that builds population means from the optima of species was given
#' with `source = "evolution"`
#' @noRd
check_means_from_simulation <- function(local_adaptation, population_sd, displacement,
                                        founder_sd, monopolization) {
  given <- any(local_adaptation != 0) || any(population_sd != 0) || any(displacement != 0) ||
    any(founder_sd != 0) || any(monopolization != 0)
  if (given) {
    stop("with `source = \"evolution\"`, population means come from the simulation: ",
         "`local_adaptation`, `population_sd`, `displacement`, `founder_sd` and ",
         "`monopolization` must stay 0", call. = FALSE)
  }
  invisible(NULL)
}

#' the parameters of sample_individuals() that take one value or one per species, checked and
#' with one value per species; a list named after the arguments
#' @noRd
population_parameters <- function(species, local_adaptation, population_sd, intraspecific_sd,
                                  founder_sd, monopolization, gene_flow) {
  h <- per_species(local_adaptation, species, "local_adaptation")
  if (any(h < 0 | h > 1)) stop("`local_adaptation` must be between 0 and 1", call. = FALSE)
  pop_sd <- per_species(population_sd, species, "population_sd")
  ind_sd <- per_species(intraspecific_sd, species, "intraspecific_sd")
  if (any(pop_sd < 0) || any(ind_sd < 0)) {
    stop("`population_sd` and `intraspecific_sd` must not be negative", call. = FALSE)
  }
  found_sd <- per_species(founder_sd, species, "founder_sd")
  mono <- per_species(monopolization, species, "monopolization")
  flow <- per_species(gene_flow, species, "gene_flow")
  if (any(found_sd < 0) || any(mono < 0) || any(flow < 0)) {
    stop("`founder_sd`, `monopolization` and `gene_flow` must not be negative", call. = FALSE)
  }
  list(local_adaptation = h, population_sd = pop_sd, intraspecific_sd = ind_sd,
       founder_sd = found_sd, monopolization = mono, gene_flow = flow)
}

#' population means (sites x species) built from the optimum of each species (`theta`): the
#' part of the gap to the environment closed by local adaptation and monopolization, the
#' deviations of populations and of their founders, and character displacement
#' @noRd
trait_population_means <- function(env, theta, par, history, draws, abundance, displacement,
                                   displacement_width, niche) {
  n_sites <- length(rownames(abundance))
  k <- length(colnames(abundance))
  h <- par$local_adaptation
  closed <- if (!is.null(history)) {
    matrix(h, n_sites, k, byrow = TRUE) + sweep(history$adapted, 2, 1 - h, "*")
  } else {
    matrix(h, n_sites, k, byrow = TRUE)
  }
  z_pop <- draws$population %||% matrix(stats::rnorm(n_sites * k), n_sites, k)
  pop_mean <- matrix(theta, n_sites, k, byrow = TRUE) + closed * outer(env, theta, "-") +
    sweep(z_pop, 2, par$population_sd, "*")
  if (any(par$founder_sd > 0)) {
    z_found <- draws$founder %||% matrix(stats::rnorm(n_sites * k), n_sites, k)
    founder <- sweep(z_found, 2, par$founder_sd, "*")
    founder <- founder * history$erosion / sqrt(history$propagule)
    founder[is.na(founder)] <- 0
    pop_mean <- pop_mean + founder
  }
  if (displacement > 0) {
    width <- displacement_width %||% mean(niche$traits$sigma)
    if (is.na(width) || width <= 0) {
      stop("the mean niche breadth is not a positive number: give `displacement_width`",
           call. = FALSE)
    }
    pop_mean <- displace_sites(pop_mean, abundance, displacement, width)
  }
  pop_mean
}

#' character displacement of the population means of each site with two species or more
#' (see displace()); returns the matrix of means
#' @noRd
displace_sites <- function(pop_mean, abundance, displacement, width) {
  for (i in seq_len(nrow(pop_mean))) {
    present <- which(abundance[i, ] > 0)
    if (length(present) < 2) next
    pop_mean[i, present] <- displace(pop_mean[i, present], abundance[i, present],
                                     displacement, width)
  }
  pop_mean
}

#' T-statistics of intraspecific trait variation
#'
#' Computes the three variance ratios of Violle et al. (2012) for each site (community) and
#' trait, from trait values of individuals such as those of [sample_individuals()]:
#'
#' * `T_IP.IC`, the mean variance among individuals within the populations of the site over the
#'   variance among all individuals of the site. Low values mean that the populations of
#'   co-occurring species overlap little (niche differentiation within the community).
#' * `T_IC.IR`, the variance among individuals of the site over that among all individuals of
#'   the region. Low values mean that the site holds a narrow part of the regional trait range
#'   (environmental filtering of individuals).
#' * `T_PC.PR`, the variance among population means within the site over that among all
#'   population means of the region. Low values mean filtering of populations.
#'
#' A population is a species at a site. Variances use `n - 1`, means of the variances within
#' populations are not weighted, and populations of a single individual have no variance and
#' are left out of `T_IP.IC`, as in [cati::Tstats()]. Individuals with a missing value of a
#' trait are left out for that trait.
#'
#' @section Null models:
#' With `n_perm > 0`, `method = "base"` compares each statistic with a null distribution, from
#' the three null models of Taudiere & Violle (2016), implemented in base R from their
#' description:
#'
#' * `T_IP.IC`: trait values are permuted among the individuals of each site, which keeps the
#'   variance of the site and breaks the structure of populations within it;
#' * `T_IC.IR`: trait values are permuted among all individuals of the region, so that each
#'   site receives as many values as it has individuals, drawn without replacement from the
#'   region (their null model `regional.ind`);
#' * `T_PC.PR`: each individual takes the mean of its population, these values are permuted
#'   among all individuals of the region, and population means are computed again from the
#'   values each population received (their null model `regional.pop`, `null_pc =
#'   "individuals"`); by default (`null_pc = "populations"`), population means are permuted
#'   among the populations of the region instead (see the section Null model of T_PC.PR and the
#'   size of populations).
#'
#' Each randomisation is one permutation of the whole region, so the sites of a randomisation
#' share the regional pool without repeating its individuals, as the sites of the data do. The
#' null distribution of each site is that of a draw without replacement from the region, and
#' the null distribution of the mean over sites, tested by [tstats_summary()], keeps the
#' dependence among sites. Up to version 0.10.0 (and in [cati::Tstats()]) each site drew from
#' the region on its own, and individuals were repeated across the sites of a randomisation:
#' the test of each site of `T_IC.IR` had the same null distribution, but the test of the mean
#' at 5% rejected in 0 of 600 data sets for `T_IC.IR` and in 7.8% for `T_PC.PR` when
#' individuals were placed at random (8 sites, 199 randomisations); with one permutation of
#' the region both rates are compatible with 5%.
#'
#' The denominator of `T_IC.IR` (the variance among all individuals) is not changed by the
#' permutation. In the null model of `T_PC.PR` the population means are themselves computed
#' from the values drawn, so their regional variance is computed again from them, as in
#' Taudiere & Violle (2016).
#'
#' The standardised effect size is \eqn{(T_{obs} - \bar T_{null}) / s_{null}}{(T_obs -
#' mean(T_null)) / sd(T_null)}, and the p-value is \eqn{(1 + r) / (1 + n)}{(1 + r) / (1 + n)},
#' with \eqn{n} = `n_perm`, where \eqn{r} is the number of null values at or below the observed
#' one (`alternative = "less"`), at or above it (`"greater"`), or twice the smaller of the two
#' (`"two.sided"`, at most 1). Low values of the three statistics are the usual hypotheses
#' (niche differentiation within communities for `T_IP.IC`, environmental filtering for the
#' others), so `"less"` tests them. Each trait is randomised on its own.
#'
#' The null model of `T_IP.IC` asks only whether populations differ: permuting individuals
#' within a site removes its populations, so null values are near 1, and co-occurring species
#' with different means give a large negative effect size even when each population sits where
#' its species would be at any site. With `null_ip = "species"`, the mean of each
#' population is instead exchanged at random with that of another population of the same
#' species, and its individuals keep their number and their deviations from the mean. Each site
#' keeps its species, their abundances and the variances within populations; only which mean of
#' a species sits at which site is broken. Moving whole populations instead would also break
#' the match between the abundance of a species at a site and its trait, which environmental
#' filtering of abundances creates, and would test that instead. The standardised effect size is near zero when the position of a population does not depend on
#' the site, positive when co-occurring populations are closer than expected from their species
#' (convergence, as under local adaptation to a shared environment), and negative when they are
#' further apart (divergence, as under character displacement); `alternative = "two.sided"`
#' tests both. Species found at a single site keep their mean. Means of populations with
#' different numbers of individuals carry different sampling error and are not fully
#' exchangeable, which makes the test conservative (effect sizes shrink toward zero and a test
#' at 5% rejects less often than 5% when nothing acts) but not anti-conservative. Local adaptation and character
#' displacement move this statistic in opposite directions and can cancel; see
#' [population_shifts()] to estimate both.
#'
#' `method = "cati"` calls [cati::Tstats()] (Taudiere & Violle 2016) instead and returns its
#' object. Both methods give the same observed values. Two problems of cati 0.99.6 affect it:
#' [cati::Tstats()] finds the populations of a site by matching its name as a regular
#' expression, so a site called `site1` would also take the populations of `site10`
#' (\url{https://github.com/adrientaudiere/cati/issues/11}); the sites are therefore passed
#' under labels of equal width (`site01`, `site02`, ...) and given back their names in the
#' result. And its null model for `T_IP.IC` puts together the permutations of different sites
#' in the wrong order, so that the null values of a site come from the individuals of other
#' sites; its standardised effect sizes for `T_IP.IC` are then wrong
#' (\url{https://github.com/adrientaudiere/cati/issues/12}). `method = "base"` is recommended.
#'
#' @section Null model of T_PC.PR and the size of populations:
#' With `null_pc = "individuals"` a null population mean is the mean of as many values as the
#' population has individuals, so the null model is that of individuals placed at random among
#' species and sites, and the spread of the null means depends on the size of the populations:
#' populations of one or two individuals vary widely and large ones stay near the regional
#' mean. Two consequences follow when species differ in their means. A site with large, even
#' populations gets null values well below those of sites with small populations, and the
#' other way round, whatever the trait values: with species placed at random among sites, a
#' test at 5% for high values at a site of six populations of 10 individuals rejected in about
#' 80% of 200 data sets when other sites had populations of 1 to 45 individuals, and the test
#' for low values at these sites in 8%. And the test asks whether individuals are exchangeable,
#' not whether the species of a site are a random draw of the species of the region.
#'
#' With `null_pc = "populations"` the observed population means are instead permuted among the
#' populations of the region, one value per population (the null model `regional.pop.prab` of
#' Taudiere & Violle 2016, which they do not use for T-statistics). Each site keeps its number
#' of populations, the regional variance of the means is that of the data, and the size of
#' populations plays no part; in the example above both tests rejected in 1 to 5%. It is the
#' default, because the sizes of populations usually differ among sites in field data;
#' `null_pc = "individuals"` gives the null model of Taudiere & Violle (2016), the default up
#' to version 0.10.0. Populations of the same species at different sites have similar means,
#' which this permutation treats as independent, so the test tends to be conservative when
#' species differ and are placed at random.
#'
#' Whatever the null model, `T_PC.PR` is a ratio of variances among population means that are
#' not weighted by abundance, and the test of one site has little power when the site has few
#' populations: the variance among three means is so variable that, for normally distributed
#' means, 5% of the null values of `null_pc = "populations"` fall below about 0.05 (0.18 with
#' five populations). The test of the mean over sites of [tstats_summary()] has more power.
#'
#' @section Local adaptation and character displacement:
#' With `local_adaptation` in [sample_individuals()], population means move toward the
#' environment of their site, so co-occurring species become more alike and the region spreads
#' along the environment. The variance among populations within a site falls, so `T_PC.PR` and
#' `T_IC.IR` fall, and `T_IP.IC` rises, because the populations that remain overlap more. With
#' `displacement`, co-occurring populations diverge from one another instead, which raises the
#' variance among populations within sites and lowers `T_IP.IC`.
#'
#' @param individuals Data frame with one row per individual, such as from
#'   [sample_individuals()].
#' @param traits Names of the columns with trait values (a character vector).
#' @param site,species Names of the columns with the site and the species of each individual.
#'   One character string each.
#' @param method `"base"` (the default), computed in base R, or `"cati"` for [cati::Tstats()];
#'   it needs the package cati.
#' @param n_perm Number of randomisations of the null models (one whole number, 0 or more); 0
#'   or `NULL` for the observed values only, much faster in simulation studies with many
#'   replicates.
#' @param alternative Direction of the test of `method = "base"`: `"less"` (the default),
#'   `"greater"` or `"two.sided"`.
#' @param null_ip Null model of `T_IP.IC` for `method = "base"`: `"site"` (the default), trait
#'   values permuted within each site as in Taudiere & Violle (2016), or `"species"`, the
#'   means of populations exchanged among the populations of each species (see the section
#'   Null models).
#' @param null_pc Null model of `T_PC.PR` for `method = "base"`: `"populations"` (the
#'   default), the population means permuted among the populations of the region, or
#'   `"individuals"`, the population-level values of individuals permuted among all individuals
#'   of the region as in Taudiere & Violle (2016) and in versions up to 0.10.0 (see the section
#'   Null model of T_PC.PR and the size of populations).
#' @param ... Further arguments to [cati::Tstats()], such as `reg.pool` or
#'   `independantTraits`.
#' @return With `method = "base"`, a data frame with one row per site and trait and the columns
#'   `site`, `trait`, `n_populations`, `T_IP.IC`, `T_IC.IR` and `T_PC.PR`; statistics that
#'   cannot be computed, such as `T_PC.PR` for a site with one species, are `NA`. With
#'   `n_perm > 0`, also `ses_` and `p_` columns for each statistic, and the attribute `null`,
#'   an array (randomisation x row x statistic) with the null values. With `method = "cati"`,
#'   the `Tstats` object of [cati::Tstats()], with the site names of `individuals`.
#' @references Taudiere, A., & Violle, C. (2016). cati: an R package using functional traits
#'   to detect and quantify multi-level community assembly processes. *Ecography*, 39,
#'   699--708. \doi{10.1111/ecog.01433}
#'
#'   Violle, C., Enquist, B. J., McGill, B. J., Jiang, L., Albert, C. H., Hulshof, C., Jung,
#'   V., & Messier, J. (2012). The return of the variance: intraspecific variability in
#'   community ecology. *Trends in Ecology & Evolution*, 27, 244--252.
#'   \doi{10.1016/j.tree.2011.11.014}
#' @seealso [tstats_summary()] to summarise the tests, [sample_individuals()],
#'   [population_shifts()].
#' @family trait variation among individuals
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' set.seed(1)
#' tree <- treeshapesim::sim_tree_shape(20)
#' sim <- simulate_metacommunity(landscape_implicit(15), species_traits(tree),
#'                               competition_matrix(tree, "none"), n_steps = 100,
#'                               seed_steps = 1:5)
#' ratios <- c("T_IP.IC", "T_IC.IR", "T_PC.PR")
#' none <- tstats(sample_individuals(sim, intraspecific_sd = 2), n_perm = 0)
#' local <- tstats(sample_individuals(sim, local_adaptation = 0.8, intraspecific_sd = 2),
#'                 n_perm = 0)
#' apart <- tstats(sample_individuals(sim, displacement = 2, intraspecific_sd = 2), n_perm = 0)
#' rbind(none = colMeans(none[ratios], na.rm = TRUE),
#'       local = colMeans(local[ratios], na.rm = TRUE),
#'       apart = colMeans(apart[ratios], na.rm = TRUE))
#' # standardised effect sizes and p-values from the null models
#' res <- tstats(sample_individuals(sim, intraspecific_sd = 2), n_perm = 99)
#' head(res[c("site", "T_IP.IC", "ses_T_IP.IC", "p_T_IP.IC")])
#' @param na_action What to do with missing values: individuals with a missing value in a trait
#'   are left out of that trait's statistics, with a message giving their number (`"omit"`, the
#'   default), or the function stops (`"fail"`).
#' @export
tstats <- function(individuals, traits = "trait", site = "site", species = "species",
                   method = c("base", "cati"), n_perm = 99,
                   alternative = c("less", "greater", "two.sided"),
                   null_ip = c("site", "species"),
                   null_pc = c("populations", "individuals"), na_action = c("omit", "fail"),
                   ...) {
  cite_method("tstats")
  na_action <- match.arg(na_action)
  method <- match.arg(method)
  if (method == "base" && ...length() > 0) {
    stop("tstats(): unknown arguments; `...` is only used with `method = \"cati\"`", call. = FALSE)
  }
  alternative <- match.arg(alternative)
  null_ip <- match.arg(null_ip)
  null_pc <- match.arg(null_pc)
  check_column_names(traits, "traits")
  check_string(site, "site")
  check_string(species, "species")
  check_data_columns(individuals, c(traits, site, species))
  check_row_ids(individuals, c(site, species))
  check_count(n_perm, "n_perm", min = 0, null_ok = TRUE)
  values <- as.matrix(individuals[traits])
  check_numeric_traits(values)
  handle_missing(values, na_action, "`traits`")
  site_id <- as.character(individuals[[site]])
  species_id <- as.character(individuals[[species]])
  if (method == "cati") return(tstats_cati(values, site_id, species_id, n_perm, ...))
  n_perm <- if (is.null(n_perm)) 0 else n_perm
  ratios <- c("T_IP.IC", "T_IC.IR", "T_PC.PR")
  site_levels <- unique(site_id)
  per_trait <- lapply(traits, function(trait) {
    keep <- !is.na(values[, trait])
    z <- values[keep, trait]
    groups <- tstats_groups(site_id[keep], species_id[keep], site_levels)
    observed <- t_ratios(z, groups)
    null <- if (n_perm > 0) tstats_null(z, groups, n_perm, null_ip, null_pc) else NULL
    list(table = data.frame(site = site_levels, trait = trait,
                            n_populations = tabulate(groups$pop_site, length(site_levels)),
                            observed, stringsAsFactors = FALSE),
         null = null)
  })
  out <- do.call(rbind, lapply(per_trait, `[[`, "table"))
  rownames(out) <- NULL
  out[ratios] <- lapply(out[ratios], finite_or_na)
  class(out) <- c("tstats", class(out))
  if (n_perm == 0) return(out)
  null <- do.call(abind_rows, lapply(per_trait, `[[`, "null"))
  for (stat in ratios) {
    compared <- null_compare(out[[stat]], null[, , stat], alternative)
    out[[paste0("ses_", stat)]] <- compared$ses
    out[[paste0("p_", stat)]] <- compared$p
  }
  attr(out, "null") <- null
  out
}

#' integer codes of sites, populations and the site of each population
#' @noRd
tstats_groups <- function(site_id, species_id, site_levels) {
  population <- paste(match(site_id, site_levels), species_id, sep = "\r")
  pop_levels <- unique(population)
  site <- match(site_id, site_levels)
  pop <- match(population, pop_levels)
  first <- match(seq_along(pop_levels), pop)
  list(site = site, pop = pop, pop_site = site[first], pop_species = species_id[first],
       n_sites = length(site_levels), n_pops = length(pop_levels),
       by_site = split(seq_along(site), factor(site, seq_along(site_levels))))
}

#' the three ratios per site, from trait values and the groups of tstats_groups(); var_r fixes
#' the denominator of T_IC.IR (variance among all individuals), which its null model does not
#' randomise
#' @noRd
t_ratios <- function(z, g, var_r = NULL) {
  z <- z - mean(z)
  pop_mean <- group_mean(z, g$pop, g$n_pops)
  pop_var <- group_var(z, g$pop, g$n_pops)
  var_ic <- group_var(z, g$site, g$n_sites)
  has_var <- !is.na(pop_var)
  pop_var[!has_var] <- 0
  mean_ip <- group_sum(pop_var, g$pop_site, g$n_sites) /
    group_sum(as.numeric(has_var), g$pop_site, g$n_sites)
  var_pc <- group_var(pop_mean, g$pop_site, g$n_sites)
  if (is.null(var_r)) var_r <- stats::var(z)
  data.frame(T_IP.IC = mean_ip / var_ic, T_IC.IR = var_ic / var_r,
             T_PC.PR = var_pc / stats::var(pop_mean))
}

#' null values (randomisation x site x statistic) of the three null models; those of T_IC.IR and
#' T_PC.PR permute the whole region at once, so that the sites of a randomisation partition the
#' regional pool as those of the data do (tstats_summary() tests the mean over sites)
#' @noRd
tstats_null <- function(z, g, n_perm, null_ip = "site", null_pc = "populations") {
  n <- length(z)
  pop_mean <- group_mean(z, g$pop, g$n_pops)
  carried <- pop_mean[g$pop]
  deviation <- z - carried
  var_r <- stats::var(z)
  var_pr <- stats::var(pop_mean)
  same_species <- Filter(function(ix) length(ix) > 1, split(seq_len(g$n_pops), g$pop_species))
  out <- array(NA_real_, c(n_perm, g$n_sites, 3),
               list(NULL, NULL, c("T_IP.IC", "T_IC.IR", "T_PC.PR")))
  for (i in seq_len(n_perm)) {
    if (null_ip == "site") {
      within <- z
      for (ix in g$by_site) within[ix] <- z[ix[sample.int(length(ix))]]
      out[i, , "T_IP.IC"] <- t_ratios(within, g)$T_IP.IC
    } else {
      swapped <- pop_mean
      for (ix in same_species) swapped[ix] <- pop_mean[ix[sample.int(length(ix))]]
      out[i, , "T_IP.IC"] <- t_ratios(swapped[g$pop] + deviation, g)$T_IP.IC
    }
    out[i, , "T_IC.IR"] <- t_ratios(z[sample.int(n)], g, var_r = var_r)$T_IC.IR
    out[i, , "T_PC.PR"] <- if (null_pc == "individuals") {
      t_ratios(carried[sample.int(n)], g)$T_PC.PR
    } else {
      group_var(pop_mean[sample.int(g$n_pops)], g$pop_site, g$n_sites) / var_pr
    }
  }
  out
}

#' sums of x by integer group 1..n_groups; groups without members sum to 0
#' @noRd
group_sum <- function(x, g, n_groups) {
  sums <- rowsum(x, g, reorder = TRUE)
  out <- numeric(n_groups)
  out[as.integer(rownames(sums))] <- sums
  out
}

group_mean <- function(x, g, n_groups) group_sum(x, g, n_groups) / tabulate(g, n_groups)

group_var <- function(x, g, n_groups) {
  n <- tabulate(g, n_groups)
  mean_g <- group_sum(x, g, n_groups) / n
  out <- group_sum((x - mean_g[g])^2, g, n_groups) / (n - 1)
  out[n < 2] <- NA_real_
  out
}

#' standardised effect sizes and permutation p-values of observed values (vector of length m)
#' against null values (matrix n_perm x m); NA where the observed value or every null value is
#' missing
#' @noRd
null_compare <- function(obs, sims, alternative = c("less", "greater", "two.sided")) {
  alternative <- match.arg(alternative)
  sims <- matrix(sims, ncol = length(obs))
  sims[!is.finite(sims)] <- NA
  n_perm <- nrow(sims)
  valid <- colSums(!is.na(sims))
  null_mean <- colMeans(sims, na.rm = TRUE)
  null_sd <- apply(sims, 2, function(v) if (sum(!is.na(v)) > 1) stats::sd(v, na.rm = TRUE) else NA)
  below <- colSums(sims <= rep(obs, each = n_perm), na.rm = TRUE)
  above <- colSums(sims >= rep(obs, each = n_perm), na.rm = TRUE)
  p <- switch(alternative, less = (1 + below) / (1 + valid),
              greater = (1 + above) / (1 + valid),
              two.sided = pmin(1, 2 * pmin(1 + below, 1 + above) / (1 + valid)))
  # null values that differ only by rounding (an index the randomisation cannot change) have
  # no spread
  null_sd[null_sd <= 1e-10 * pmax(1, abs(null_mean))] <- NA
  list(ses = finite_or_na((obs - null_mean) / null_sd),
       p = ifelse(is.na(obs) | valid == 0, NA_real_, p))
}

finite_or_na <- function(v) ifelse(is.finite(v), v, NA_real_)

#' binds arrays (randomisation x row x statistic) along their rows
#' @noRd
abind_rows <- function(...) {
  parts <- list(...)
  if (length(parts) == 1) return(parts[[1]])
  dims <- dim(parts[[1]])
  rows <- sum(vapply(parts, function(p) dim(p)[2], numeric(1)))
  out <- array(NA_real_, c(dims[1], rows, dims[3]), list(NULL, NULL, dimnames(parts[[1]])[[3]]))
  start <- 0
  for (p in parts) {
    out[, start + seq_len(dim(p)[2]), ] <- p
    start <- start + dim(p)[2]
  }
  out
}

tstats_cati <- function(values, site_id, species_id, n_perm, ...) {
  if (!cati_available()) {
    stop("`method = \"cati\"` needs the package cati: install.packages(\"cati\"). ",
         "`method = \"base\"` gives the observed values without null models.", call. = FALSE)
  }
  original <- unique(site_id)
  safe <- sprintf("site%0*d", nchar(length(original)), seq_along(original))
  site_map <- stats::setNames(original, safe)
  plots <- factor(safe[match(site_id, original)], levels = safe)
  res <- cati::Tstats(values, ind.plot = plots, sp = factor(species_id), nperm = n_perm,
                      printprogress = FALSE, ...)
  restore_site_names(res, site_map)
}

cati_available <- function() requireNamespace("cati", quietly = TRUE)

#' gives back the names of sites in every dimnames and factor of a cati result
#' @noRd
restore_site_names <- function(x, site_map) {
  if (is.factor(x)) {
    if (all(levels(x) %in% names(site_map))) levels(x) <- unname(site_map[levels(x)])
    return(x)
  }
  if (is.list(x) && !is.data.frame(x)) {
    for (i in seq_along(x)) {
      if (!is.null(x[[i]])) x[[i]] <- restore_site_names(x[[i]], site_map)
    }
    return(x)
  }
  restore_site_dimnames(x, site_map)
}

#' gives back the names of sites in the dimnames of a matrix, array or data frame
#' @noRd
restore_site_dimnames <- function(x, site_map) {
  labels <- dimnames(x)
  if (!is.null(labels)) {
    dimnames(x) <- lapply(labels, function(d) {
      if (!is.null(d) && all(d %in% names(site_map))) unname(site_map[d]) else d
    })
  }
  x
}

#' equilibrium of mu_j = target_j + c sum_k p_k (mu_j - mu_k) exp(-(mu_j - mu_k)^2 / (2 w^2)),
#' found by damped fixed-point iteration from the targets; the step keeps the iteration stable,
#' since the slope of the push is between -0.45 c and c
#' @noRd
displace <- function(target, abundance, strength, width, tol = 1e-8, max_iter = 1e5) {
  p <- abundance / sum(abundance)
  step <- 1 / (1 + strength)
  mu <- target
  for (iter in seq_len(max_iter)) {
    gap <- outer(mu, mu, "-")
    push <- strength * as.vector((gap * exp(-gap^2 / (2 * width^2))) %*% p)
    change <- step * (target + push - mu)
    mu <- mu + change
    if (max(abs(change)) < tol * width * step) return(mu)
  }
  warning("character displacement did not converge at a site; ",
          "a smaller `displacement` may help", call. = FALSE)
  mu
}

#' the arrival step, founders, erosion by gene flow, exp(-gene_flow * migrant load), and share
#' of the gap to the environment closed since arrival, the solution of du/dt = rate (1 - u) -
#' gene_flow mbar u with mbar = load / age, of every population (sites x species, in the order
#' of `sites` and `species`)
#' @noRd
arrival_terms <- function(x, step, sites, species, rate, flow) {
  check_history(x)
  if (!is.null(step) && !identical(as.numeric(step), as.numeric(x$n_steps))) {
    stop("`founder_sd` and `monopolization` need the last step (`step = NULL`): the ",
         "colonisation history is recorded at the end of the simulation only", call. = FALSE)
  }
  arrival <- x$arrival[sites, species, drop = FALSE]
  erosion <- exp(-sweep(x$migrant_load[sites, species, drop = FALSE], 2, flow, "*"))
  age <- x$n_steps - arrival
  selection <- sweep(age, 2, rate, "*")
  pull <- sweep(x$migrant_load[sites, species, drop = FALSE], 2, flow, "*")
  # rate / (rate + gene_flow mbar) = selection / (selection + pull), both times the age
  adapted <- selection / (selection + pull) * (1 - exp(-selection - pull))
  adapted[is.na(adapted)] <- 0
  list(arrival = arrival, propagule = x$propagule[sites, species, drop = FALSE],
       erosion = erosion, adapted = adapted)
}

#' population means (genetic mean plus plastic part, NA where absent) and the variance among
#' individuals (genetic plus environmental, plus that among lineages) of each species at the last
#' step of a simulation with evolution, or at a recorded `step`. With the canalization of
#' simulate_individuals(), the mean has the canalization offset of the population and the
#' variance is the one expressed, times its mean (1 - kappa)^2
#' @noRd
evolved_populations <- function(x, sites, species, step = NULL) {
  ev <- x$evolution
  if (!is.null(step)) ev <- evolved_at(ev, step)
  pick <- function(y) {
    y <- as.matrix(y)
    if (is.null(rownames(y)) || is.null(colnames(y))) {
      stop("the evolutionary state of `x` has no site or species names", call. = FALSE)
    }
    if (!all(species %in% colnames(y))) {
      stop("the evolutionary state of `x` lacks ",
           species_list(setdiff(species, colnames(y))), call. = FALSE)
    }
    rows <- if (all(sites %in% rownames(y))) sites else {
      if (nrow(y) != length(sites)) {
        stop("the evolutionary state of `x` does not match its sites", call. = FALSE)
      }
      seq_along(sites)
    }
    y[rows, species, drop = FALSE]
  }
  mean <- pick(ev$genetic) + pick(ev$plastic)
  within <- if (is.null(ev$within_var)) 0 else pick(ev$within_var)
  each <- function(v) {
    v <- v %||% 0
    if (any(species %in% names(v))) return(unname(v[species]))
    rep_len(v, ncol(ev$genetic))[match(species, colnames(ev$genetic))]
  }
  # `[[`: `$genetic_var` would also match `genetic_variance`, the variance of each population
  g <- each(ev[["genetic_var"]] %||% ev$settings$genetic_var)
  ve <- each(ev$env_var %||% ev$settings$env_var)
  var <- sweep(within + matrix(0, length(sites), length(species)), 2, g + ve, "+")
  if (!is.null(ev[["genetic_variance"]])) {
    var <- evolved_population_variance(ev, pick, var, g, is.null(step) || step == x$n_steps)
  }
  if (canalized_recorded(ev)) {
    # canalization moves the mean as the plastic part does and shrinks the deviations of the
    # individuals from it; 1 where the population is absent, whose variance is not read
    keep2 <- pick(ev$canalized_keep2)
    keep2[is.na(keep2)] <- 1
    mean <- mean + pick(ev$canalized)
    var <- var * keep2
  }
  list(mean = mean, var = var)
}

#' the variance among individuals `var` (sites x species) of a simulation in which each
#' population has its own genetic variance (`mutation_var` or `loci`): at the last step, that
#' variance takes the place of the one of the species, `g` (0 where the population is absent).
#' It is not kept at the recorded steps, where `var` stays as it is; with `loci`, whose
#' species have no variance of their own, those steps are refused
#' @noRd
evolved_population_variance <- function(ev, pick, var, g, last) {
  if (!last && !is.null(ev$settings$loci)) {
    stop("with `loci`, the genetic variance of the populations is kept at the last step only: ",
         "use `step = NULL`", call. = FALSE)
  }
  if (!last) return(var)
  now <- pick(ev[["genetic_variance"]])
  now[is.na(now)] <- 0
  sweep(var, 2, g, "-") + now
}

#' the evolutionary state at a recorded step: genetic means from the history, the plastic part
#' from the environment then, and the variance among lineages when it was recorded
#' @noRd
evolved_at <- function(ev, step) {
  label <- step_label(step)
  if (is.null(ev$history) || !label %in% dimnames(ev$history)[[3]] ||
      is.null(ev$environment_history)) {
    stop_not_recorded(step)
  }
  z <- ev$history[, , label]
  z <- matrix(z, dim(ev$history)[1], dimnames = dimnames(ev$history)[1:2])
  b <- ev$plasticity %||% ev$settings$plasticity %||% 0
  b <- if (any(colnames(z) %in% names(b))) b[colnames(z)] else rep_len(b, ncol(z))
  plastic <- if (plastic_recorded(ev)) plastic_at(ev, label) else {
    outer(ev$environment_history[, label] - ev$reference, b)
  }
  plastic[is.na(z)] <- NA_real_
  dimnames(plastic) <- dimnames(z)
  within <- if (!is.null(ev$within_history)) {
    w <- ev$within_history[, , label]
    matrix(w, dim(ev$within_history)[1], dimnames = dimnames(z))
  }
  ev$genetic <- z
  ev$plastic <- plastic
  ev$within_var <- within
  if (canalized_recorded(ev)) {
    # the canalization offset and the mean (1 - kappa)^2 of the populations at that step
    ev$canalized <- canalized_at(ev, "canalized", label)
    ev$canalized_keep2 <- canalized_at(ev, "canalized_keep2", label)
  }
  ev
}

#' the environment of each site at the sampled step (the last one by default) of a simulation
#' with evolution; at the last step, NULL for objects that did not keep it (the environment of
#' the landscape is then used)
#' @noRd
evolved_environment <- function(x, step) {
  ev <- x$evolution
  if (is.null(step)) return(ev$environment)
  label <- step_label(step)
  if (is.null(ev$environment_history) || !label %in% colnames(ev$environment_history)) {
    stop_not_recorded(step)
  }
  unname(ev$environment_history[, label])
}

#' population means (genetic plus plastic, NA where absent), environment (sites x traits) and
#' abundances of a simulation with several evolving traits, at the last step or a recorded one.
#' With the canalization of simulate_individuals(), the means have the canalization offset
#' and `keep2` is the mean (1 - kappa)^2 of each population on each axis (NULL without it)
#' @noRd
mv_populations <- function(x, step = NULL) {
  ev <- x$evolution
  axes <- dimnames(ev$genetic)[[3]]
  q <- length(axes)
  abundance <- sampled_abundance(x, step)
  sites <- rownames(abundance)
  species <- colnames(abundance)
  # variance among the lineages of a species in a site, trait by trait (evolving
  # metacommunities)
  within <- NULL
  if (is.null(step)) {
    z <- ev$genetic
    e <- ev$environment
    within <- ev$within_var
  } else {
    label <- step_label(step)
    if (is.null(ev$history) || !label %in% dimnames(ev$history)[[4]]) {
      stop_not_recorded(step, advice = FALSE) # nocov
    }
    z <- ev$history[, , , label, drop = FALSE]
    z <- array(z, dim(z)[1:3], dimnames(ev$genetic))
    e <- matrix(ev$environment_history[, , label], length(sites))
    if (!is.null(ev$within_history)) {
      within <- array(ev$within_history[, , , label], dim(z), dimnames(ev$genetic))
    }
  }
  if (!is.null(within)) {
    within <- within[sites, species, , drop = FALSE]
    within[is.na(within)] <- 0
  }
  z <- z[sites, species, , drop = FALSE]
  b <- ev$plasticity[species, , drop = FALSE]
  pop <- z
  for (a in seq_len(q)) {
    pop[, , a] <- z[, , a] + outer(e[, a] - ev$reference[a], b[, a])
  }
  if (plastic_recorded(ev)) {
    # the mean plastic part of the individuals of each population (simulate_individuals())
    plastic <- if (is.null(step)) ev$plastic else plastic_at(ev, label)
    pop <- z + plastic[sites, species, , drop = FALSE]
  }
  keep2 <- NULL
  if (canalized_recorded(ev)) {
    at_step <- function(name) {
      v <- if (is.null(step)) ev[[name]] else canalized_at(ev, name, label)
      v[sites, species, , drop = FALSE]
    }
    pop <- pop + at_step("canalized")
    keep2 <- at_step("canalized_keep2")
  }
  e <- matrix(e, length(sites), q, dimnames = list(sites, axes))
  list(mean = pop, env = e, abundance = abundance, axes = axes, within = within,
       keep2 = keep2)
}

#' individuals of a simulation with several evolving traits (one per environmental axis): the
#' phenotype of each individual is drawn from N(population mean, G + E), with the population
#' mean the genetic mean plus the plastic response at the sampled step; one column per trait.
#' With the canalization of simulate_individuals(), the mean has the canalization offset and
#' the deviation of each trait is scaled by the root of the mean (1 - kappa)^2 of the
#' population on its axis
#' @noRd
individuals_mv <- function(x, n, fraction, step, env, cover, min_n, intraspecific_sd, fixed) {
  check_no_env(env)
  if (any(fixed != 0)) {
    stop("with `source = \"evolution\"`, population means come from the simulation: ",
         "`local_adaptation`, `population_sd`, `displacement`, `founder_sd` and ",
         "`monopolization` must stay 0 (and `displacement_width` and `gene_flow` unset)",
         call. = FALSE)
  }
  state <- mv_populations(x, step)
  axes <- state$axes
  q <- length(axes)
  abundance <- state$abundance
  sites <- rownames(abundance)
  species <- colnames(abundance)
  extra <- intraspecific_sd
  if (length(extra) == 1) extra <- rep(extra, q)
  if (!is.numeric(extra) || length(extra) != q || any(extra < 0)) {
    stop("`intraspecific_sd` needs one value or one per trait (", q, "), not negative",
         call. = FALSE)
  }
  measured <- measured_individuals(abundance, n, fraction, cover, min_n)
  measured[is.na(state$mean[, , 1])] <- 0
  at <- measured_rows(measured, length(sites))
  rows <- at$rows
  out <- individuals_frame(at, sites, species, abundance)
  means <- matrix(state$mean, ncol = q)[at$occupied, , drop = FALSE]
  keep <- if (!is.null(state$keep2)) {
    sqrt(matrix(state$keep2, ncol = q)[at$occupied, , drop = FALSE][rows, , drop = FALSE])
  }
  values <- mv_individual_values(means[rows, , drop = FALSE], at$species_of[rows], species,
                                 x$evolution, extra, keep)
  # plus the variance among the lineages of the species in the site, trait by trait
  if (!is.null(state$within)) {
    w <- matrix(state$within, ncol = q)[at$occupied, , drop = FALSE][rows, , drop = FALSE]
    values <- values + matrix(stats::rnorm(length(w)), nrow(w)) * sqrt(w)
  }
  for (a in seq_len(q)) {
    out[[paste0("env_", axes[a])]] <- state$env[at$site_of, a][rows]
    out[[paste0("mean_", axes[a])]] <- means[rows, a]
  }
  for (a in seq_len(q)) out[[axes[a]]] <- values[, a]
  attr(out, "traits") <- axes
  out
}

#' adds to the population mean of each individual (rows of `values`, one column per trait) its
#' own deviation, N(0, G + E + extra) of its species (`species_of`, an index of `species`);
#' returns the matrix of trait values. With `keep` (individuals x traits, the root of the mean
#' (1 - kappa)^2 of the population of each individual), the deviation from N(0, G + E) is
#' scaled by it trait by trait, so that the covariance between traits i and j is that of
#' G + E times keep_i keep_j, and the error of `extra` is added whole
#' @noRd
mv_individual_values <- function(values, species_of, species, ev, extra, keep = NULL) {
  q <- ncol(values)
  for (j in unique(species_of)) {
    pick <- which(species_of == j)
    k <- match(species[j], names(ev$genetic_var))
    if (!is.null(keep)) {
      # canalization shrinks the genetic and environmental deviations, not the added error
      dev <- matrix(stats::rnorm(length(pick) * q), length(pick)) %*%
        t(evolution_root(ev$genetic_var[[k]] + ev$env_var[[k]]))
      values[pick, ] <- values[pick, , drop = FALSE] + dev * keep[pick, , drop = FALSE]
      if (any(extra > 0)) {
        values[pick, ] <- values[pick, , drop = FALSE] +
          matrix(stats::rnorm(length(pick) * q), length(pick)) %*% diag(extra, q)
      }
      next
    }
    v <- ev$genetic_var[[k]] + ev$env_var[[k]] + diag(extra^2, q)
    values[pick, ] <- values[pick, , drop = FALSE] +
      matrix(stats::rnorm(length(pick) * q), length(pick)) %*% t(evolution_root(v))
  }
  values
}

#' number of individuals measured in each population (sites x species, as `abundance`): `n` per
#' population or a binomial `fraction` of it, none for species outside the `cover` of their site
#' or with fewer than `min_n`
#' @noRd
measured_individuals <- function(abundance, n, fraction, cover, min_n) {
  if (is.null(fraction)) {
    measured <- pmin(abundance, n)
  } else {
    measured <- matrix(stats::rbinom(length(abundance), abundance, fraction),
                       nrow(abundance), dimnames = dimnames(abundance))
  }
  if (!is.null(cover)) {
    site <- rep(seq_along(rownames(abundance)), length(colnames(abundance)))
    dominant <- dominant_species(as.vector(abundance), site, cover)
    measured[!dominant] <- 0
  }
  measured[measured < min_n] <- 0
  measured
}

#' where the measured individuals are: for the populations with individuals (`measured > 0`),
#' ordered by site and then species, their position in the matrix (`occupied`), site and
#' species (`site_of`, `species_of`) and number of individuals (`counts`), and for each
#' individual the population it belongs to (`rows`); a list
#' @noRd
measured_rows <- function(measured, n_sites) {
  occupied <- which(measured > 0)
  site_of <- (occupied - 1) %% n_sites + 1
  species_of <- (occupied - 1) %/% n_sites + 1
  by_site <- order(site_of, species_of)
  occupied <- occupied[by_site]
  counts <- as.vector(measured)[occupied]
  list(occupied = occupied, site_of = site_of[by_site], species_of = species_of[by_site],
       counts = counts, rows = rep(seq_along(occupied), counts))
}

#' stops when an argument of sample_individuals() that builds trait values from the optima of
#' species, or the environment or the species measured, was given with `source = "snapshot"`
#' @noRd
check_individuals_from_snapshot <- function(local_adaptation, population_sd, displacement,
                                            displacement_width, env, cover, founder_sd,
                                            monopolization, gene_flow) {
  given <- any(local_adaptation != 0) || any(population_sd != 0) || any(displacement != 0) ||
    any(founder_sd != 0) || any(monopolization != 0) || any(gene_flow != 1) ||
    !is.null(displacement_width) || !is.null(env) || !is.null(cover)
  if (given) {
    stop("with `source = \"snapshot\"`, the individuals are those of the simulation: ",
         "`local_adaptation`, `population_sd`, `displacement`, `displacement_width`, `env`, ",
         "`cover`, `founder_sd`, `monopolization` and `gene_flow` must keep their defaults",
         call. = FALSE)
  }
  invisible(NULL)
}

#' the number of individuals asked from each population of each site with
#' `source = "snapshot"`: `n` is one number, or one per site (named with the sites in any
#' order, or in their order); returns one number per site, in the order of `sites`
#' @noRd
snapshot_sample_size <- function(n, sites) {
  whole <- is.numeric(n) && length(n) >= 1 && !anyNA(n) &&
    all(n >= 1 & (n == Inf | n == round(n)))
  if (!whole) {
    stop("`n` must be whole numbers, 1 or more (or Inf for all the individuals): one, or ",
         "one per site", call. = FALSE)
  }
  if (length(n) == 1 && is.null(names(n))) return(rep(n, length(sites)))
  if (is.null(names(n))) {
    if (length(n) != length(sites)) {
      stop("`n` needs one number or one per site (", length(sites), "), not ", length(n),
           call. = FALSE)
    }
    return(n)
  }
  unknown <- setdiff(names(n), sites)
  if (length(unknown) > 0) {
    stop("`n` has names that are not sites of `x`: ", toString(unknown), call. = FALSE)
  }
  if (length(n) != length(sites) || !all(sites %in% names(n))) {
    stop("`n` with names needs one number for each site (", length(sites), "), once",
         call. = FALSE)
  }
  unname(n[sites])
}

#' the steps to sample with `source = "snapshot"` (the last recorded one when `step` is
#' NULL), after checking that `x` is from simulate_individuals() and kept the individuals of
#' each of them
#' @noRd
snapshot_sample_steps <- function(x, step) {
  if (!inherits(x$control, "individual_control")) {
    stop("`source = \"snapshot\"` needs a simulation from simulate_individuals()",
         call. = FALSE)
  }
  if (length(x$individuals) == 0) {
    stop("`x` has no snapshots: run simulate_individuals() with `record_steps` and ",
         "`individual_control(snapshots = TRUE)`", call. = FALSE)
  }
  if (is.null(step)) step <- x$record_steps[length(x$record_steps)]
  absent <- !vapply(step, step_label, "") %in% names(x$individuals)
  if (any(absent)) {
    stop("`x` has no snapshot at step ", toString(step[absent]), ": the recorded steps are ",
         toString(x$record_steps), call. = FALSE)
  }
  step
}

#' individuals drawn from the snapshots of simulate_individuals() (`source = "snapshot"`):
#' at each step and visit, `n` individuals of each population (one number per site) without
#' replacement, or each with probability `fraction`; the phenotypes are those of the
#' snapshot, plus an error of standard deviation `extra_sd` (one value or one per trait) and
#' the shift of the session. The populations that had fewer individuals than asked are in the
#' attribute "shortfall"
#' @noRd
individuals_snapshot_sample <- function(x, n, fraction, step, min_n, extra_sd, visits,
                                        session, session_sd, oracle, measurement) {
  step <- snapshot_sample_steps(x, step)
  sites <- rownames(x$abundance)
  species <- colnames(x$abundance)
  asked <- snapshot_sample_size(n, sites)
  first <- x$individuals[[step_label(step[1])]]
  # one trait: `phenotype`, returned as `trait`; several: `phenotype_<axis>`, as the axes
  several <- !"phenotype" %in% names(first)
  axes <- if (several) sub("^phenotype_", "", grep("^phenotype_", names(first), value = TRUE))
  traits <- if (several) axes else "trait"
  if (!is.numeric(extra_sd) || !length(extra_sd) %in% c(1, length(traits)) ||
      anyNA(extra_sd) || any(extra_sd < 0 | is.infinite(extra_sd))) {
    stop("`intraspecific_sd` needs one value or one per trait (", length(traits),
         "), finite and not negative", call. = FALSE)
  }
  extra_sd <- rep_len(extra_sd, length(traits))
  samples <- list()
  dates <- list()
  short <- list()
  for (i in seq_along(step)) {
    snap <- x$individuals[[step_label(step[i])]]
    values <- snap[if (several) paste0("phenotype_", axes) else "phenotype"]
    hidden <- setdiff(names(snap), c("id", "site", "species", names(values)))
    # populations in the order of the other sources: by site, then species
    pop <- (match(snap$site, sites) - 1L) * length(species) + match(snap$species, species)
    present <- sort(unique(pop))
    members <- split(seq_len(nrow(snap)), factor(pop, present))
    size <- lengths(members, use.names = FALSE)
    site_of <- (present - 1L) %/% length(species) + 1L
    want <- asked[site_of]
    for (v in seq_len(visits)) {
      take <- if (is.null(fraction)) pmin(size, want) else {
        stats::rbinom(length(size), size, fraction)
      }
      take[take < min_n] <- 0
      rows <- unlist(lapply(which(take > 0), function(p) {
        sort(members[[p]][sample.int(size[p], take[p])])
      }), use.names = FALSE)
      if (is.null(rows)) rows <- integer(0)
      d <- data.frame(site = snap$site[rows], species = snap$species[rows],
                      individual = snap$id[rows],
                      abundance = rep(size, take), stringsAsFactors = FALSE)
      for (a in seq_along(traits)) {
        z <- values[[a]][rows]
        # an error of measurement, drawn only when asked
        if (extra_sd[a] > 0) z <- z + stats::rnorm(length(rows), 0, extra_sd[a])
        d[[traits[a]]] <- z
      }
      # what the field does not see: every other column of the snapshot
      if (oracle) for (h in hidden) d[[paste0("oracle_", h)]] <- snap[[h]][rows]
      if (visits > 1) d <- cbind(visit = rep(v, nrow(d)), d)
      if (length(step) > 1) d <- cbind(step = rep(step[i], nrow(d)), d)
      samples[[length(samples) + 1L]] <- d
      dates[[length(samples)]] <- rep(i, nrow(d))
    }
    # without `fraction` the numbers are the same in every visit
    lacking <- if (is.null(fraction)) which(is.finite(want) & want > size) else integer(0)
    short[[i]] <- data.frame(
      step = rep(step[i], length(lacking)), site = sites[site_of[lacking]],
      species = species[present[lacking] - (site_of[lacking] - 1L) * length(species)],
      asked = want[lacking], got = take[lacking], stringsAsFactors = FALSE)
  }
  date <- unlist(dates)
  out <- do.call(rbind, samples)
  rownames(out) <- NULL
  if (several) attr(out, "traits") <- axes
  out <- measure_individuals(out, date, visits, session, session_sd, measurement)
  short <- do.call(rbind, short)
  attr(out, "shortfall") <- short
  if (nrow(short) > 0) {
    warning("sample_individuals(): ", nrow(short), " population(s) had fewer individuals ",
            "than `n` and gave all of them; see the attribute \"shortfall\"", call. = FALSE)
  }
  out
}

#' the first columns of the table of individuals (site, species, number of the individual in
#' its population and abundance of the population), from the list of measured_rows()
#' @noRd
individuals_frame <- function(at, sites, species, abundance) {
  rows <- at$rows
  data.frame(site = sites[at$site_of][rows], species = species[at$species_of][rows],
             individual = sequence(at$counts),
             abundance = as.vector(abundance)[at$occupied][rows], stringsAsFactors = FALSE)
}

step_label <- function(step) paste0("step", format(step, scientific = FALSE, trim = TRUE))

sampled_abundance <- function(x, step) {
  if (is.null(step)) return(x$abundance)
  stopifnot("internal: one step at a time" = length(step) == 1)
  if (is.null(x$history)) stop("`x` has no recorded steps: use `record_steps`", call. = FALSE)
  label <- step_label(step)
  if (!label %in% dimnames(x$history)[[3]]) {
    stop("step ", step, " was not recorded", call. = FALSE)
  }
  matrix(x$history[, , label], dim(x$history)[1], dimnames = dimnames(x$history)[1:2])
}

per_species <- function(value, species, name) {
  if (!is.numeric(value) || anyNA(value)) stop("`", name, "` must be numbers", call. = FALSE)
  if (any(is.infinite(value))) stop("`", name, "` must be finite", call. = FALSE)
  if (length(value) == 1 && is.null(names(value))) return(rep(value, length(species)))
  if (!is.null(names(value))) {
    if (!all(species %in% names(value))) {
      stop("`", name, "` has no value for ", species_list(setdiff(species, names(value))),
           call. = FALSE)
    }
    return(unname(value[species]))
  }
  if (length(value) != length(species)) {
    stop("`", name, "` needs one value or one per species (", length(species), ")",
         call. = FALSE)
  }
  value
}

#' stops unless `x` is a data frame with the columns `columns`; `name` is the argument
#' @noRd
check_data_columns <- function(x, columns, name = "individuals") {
  if (!is.data.frame(x)) stop("`", name, "` must be a data frame", call. = FALSE)
  missing_columns <- setdiff(columns, names(x))
  if (length(missing_columns) > 0) {
    stop("`", name, "` has no column ", toString(missing_columns), call. = FALSE)
  }
  invisible(x)
}

#' stops unless `x` holds one or more names of columns
#' @noRd
check_column_names <- function(x, name) {
  if (!is.character(x) || length(x) == 0 || anyNA(x)) {
    stop("`", name, "` must be one or more column names", call. = FALSE)
  }
  invisible(x)
}

#' stops unless `n` is one whole number, 1 or more, or Inf (all the individuals)
#' @noRd
check_sample_size <- function(n, name = "n", null_ok = FALSE) {
  if (null_ok && is.null(n)) return(invisible(n))
  if (is.numeric(n) && length(n) == 1 && isTRUE(n == Inf)) return(invisible(n))
  check_count(n, name)
}

#' stops because the evolutionary state of a simulation was not kept at `step`
#' @noRd
stop_not_recorded <- function(step, advice = TRUE) {
  stop("the evolutionary state was not recorded at step ", step,
       if (advice) ": use `record_steps` (with this version of the package)", call. = FALSE)
}

#' with `source = "evolution"` the environment comes from the simulation
#' @noRd
check_no_env <- function(env) {
  if (!is.null(env)) {
    stop("with `source = \"evolution\"`, the environment comes from the simulation: ",
         "leave `env` as NULL", call. = FALSE)
  }
}

#' stops unless the trait values (a vector or a matrix) are numeric; `trait` names a single one
#' @noRd
check_numeric_traits <- function(values, trait = NULL) {
  if (is.numeric(values)) return(invisible(values))
  if (is.null(trait)) stop("the columns in `traits` must be numeric", call. = FALSE)
  stop("trait `", trait, "` must be numeric", call. = FALSE)
}

#' stops unless the abundance `a` of each individual is the same within its population `pop`
#' @noRd
check_population_abundance <- function(a, pop) {
  if (anyNA(a) || any(tapply(a, pop, function(v) length(unique(v))) > 1)) {
    stop("`abundance` must have one value, not missing, for each population", call. = FALSE)
  }
  invisible(a)
}
