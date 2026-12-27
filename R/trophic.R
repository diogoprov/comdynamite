#' Settings for consumers in a metacommunity
#'
#' @description
#' Turns some species of [simulate_metacommunity()] or [mc_dynamics()] into consumers of
#' others. Species with prey in `attack` are consumers; the others are basal and grow, as
#' without `trophic`, by Beverton-Holt competition among themselves. At each step, consumer
#' \eqn{i} eats prey \eqn{j} at the type II rate
#' \deqn{f_{ij} = \frac{a_{ij} N_j}{1 + \sum_l a_{il} h_{il} N_l},}{f_ij = a_ij N_j / (1 + sum_l a_il h_il N_l),}
#' with attack rates \eqn{a} and handling times \eqn{h} (a linear response with `handling = 0`),
#' from the abundances at the start of the step. With `interference`, consumers of the same
#' species interfere with each other, and the denominator gains the term \eqn{c_i N_i}{c_i N_i}
#' (Beddington 1975; DeAngelis et al. 1975), so that the intake of each consumer falls as its
#' population grows. The expected abundance after the step is
#' \deqn{N_i \exp\{(\sum_j e_{ij} f_{ij} - m_i - p_i)\,\Delta t\}}{N_i exp((sum_j e_ij f_ij - m_i - p_i) dt)}
#' for a consumer, with conversion efficiencies \eqn{e}, mortality \eqn{m} and the per capita
#' rate \eqn{p_i = \sum_c f_{ci} N_c / N_i}{p_i = sum_c f_ci N_c / N_i} at which its own consumers
#' eat it, and
#' \deqn{\frac{r N_j}{1 + \sum_l \alpha_{jl} N_l} \exp(-p_j \Delta t)}{r N_j / (1 + sum_l alpha_jl N_l) exp(-p_j dt)}
#' for a basal species, where the sum runs over basal species only. With `basal = "ricker"`,
#' the growth of basal species is of the Ricker type instead,
#' \deqn{r N_j \exp(-\sum_l \alpha_{jl} N_l) \exp(-p_j \Delta t),}{r N_j exp(-sum_l alpha_jl N_l) exp(-p_j dt),}
#' so that, with `step_length = 1` and `handling = 0`, every species changes by the
#' exponential of a linear function of the abundances, as in the discrete-time food webs of
#' McPeek et al. (2024): \eqn{r = e^c}{r = exp(c)} for an intrinsic rate \eqn{c} and
#' \eqn{\alpha_{jj} = d}{alpha_jj = d} for the strength \eqn{d} of density dependence. The
#' growth rates and the competition coefficients are per step, as with Beverton-Holt growth.
#' Abundances are then drawn
#' from a Poisson distribution with that mean, as for basal species without consumers. Growth
#' rates and competition coefficients of consumers are not used. Each trophic level, or each
#' species, disperses with its own probability through `dispersal` and is lost from a site
#' with its own probability through `extirpation`, which both take one value per species, and
#' can follow its own routes of dispersal through `kernels` and `kernel_group` (for example,
#' predators that move farther than their prey). [trophic_levels()] assigns species to levels
#' and [trophic_stats()] gives the statistics of [summary_stats()] for each level.
#'
#' [food_web_dynamics()] is a separate model, after McPeek (2017): one patch, a resource, a
#' consumer and a predator in continuous time, with coevolving traits. It is not a special
#' case of this engine, whose basal species grow by Beverton-Holt competition in discrete
#' steps; use it to study coevolution within a site, and this engine for food webs in space.
#'
#' The rates are per unit of time and \eqn{\Delta t}{dt} is `step_length`: the update is exact
#' for each process alone, and with a short step the model approaches the continuous one of
#' Haegeman & Loreau (2014) for a basal growth rate \eqn{r = 1 + b B \Delta t}{r = 1 + b B dt}
#' and \eqn{\alpha = b \Delta t}{alpha = b dt}, i.e. logistic growth with intrinsic rate
#' \eqn{bB} and carrying capacity \eqn{B}. With `deterministic = TRUE`, abundances are
#' expected values instead of draws: emigrants are the expected fraction of each population,
#' immigrants the expected flow, seeds their mean, and populations below `threshold` are lost.
#' The losses of populations by `extirpation` and `disturbance` of the engines are still
#' random draws. This mode is meant for comparison with differential equations, not for
#' inference.
#'
#' Without `trophic`, or with an `attack` matrix of zeros and the defaults of `deterministic`
#' and `basal`, results are those of the engine without consumers, for the same seed.
#'
#' @section Assumptions and limits:
#' * Every population is well mixed within a site, and links, handling times, efficiencies and
#'   interference are constant in time. Attack rates can differ among sites and, through
#'   `trait_attack`, with an evolving trait; mortality can differ among sites and steps;
#'   handling times and efficiencies are the same in every site.
#' * Consumers do not choose their prey: there is no switching, and nothing but interference
#'   and the shortage of prey limits the density of a consumer.
#' * The environment does not act on the growth of consumers directly. They respond to it
#'   through their prey, or through attack rates and mortality given by site.
#' * Consumers of different species compete for prey but do not interfere with each other, and
#'   no species eats itself.
#' * A consumer without food only pays its mortality and what its own consumers eat: where its
#'   prey are absent, and once they are all extinct, its expected abundance is
#'   \eqn{N_i \exp\{-(m_i + p_i) \Delta t\}}{N_i exp(-(m_i + p_i) dt)}. With the default
#'   `mortality` of 0 it does not decline, so consumers need a positive `mortality` to starve.
#' * `step_length` scales the trophic rates only (attack rates and mortality; handling times
#'   are in the same unit of time). The growth rates and the competition coefficients of basal
#'   species are per step: with another `step_length`, they must be given for a step of that
#'   length, as in the Conventions below.
#' * `threshold` acts only with `deterministic = TRUE`. With random draws a population is lost
#'   when its draw is 0, and `threshold` is not used.
#' * With long steps the intake is not limited by the prey available: a consumer gains
#'   \eqn{e f \Delta t}{e f dt}, whereas its prey lose the fraction
#'   \eqn{1 - \exp(-p \Delta t)}{1 - exp(-p dt)}, which is smaller than
#'   \eqn{p \Delta t}{p dt}. The two agree when \eqn{p \Delta t}{p dt} is small, so with rates
#'   per unit of time `step_length` should be short enough that halving it does not change the
#'   results of interest.
#'
#' @section Conventions:
#' The sources leave these choices open, or differ in them. The engine follows one of each;
#' where an argument or a change of the inputs gives the alternative, the item says how.
#'
#' * **Functional response.** The type II response is the disc equation of Holling (1959)
#'   with several prey, in which the handling of every prey adds to one denominator per
#'   consumer; `handling = 0` gives the linear response of Haegeman & Loreau (2014),
#'   Guariento et al. (2026) and McPeek et al. (2024). There is no type III response.
#' * **Discrete steps.** Every rate is taken at the abundances of the start of the step, for
#'   all species at once, and dispersal comes after reproduction and consumption. The models of
#'   Haegeman & Loreau (2014) and Guariento et al. (2026) are in continuous time, and the
#'   engine approaches them with an error proportional to `step_length`. The growth rate
#'   \eqn{r = \exp(b B \Delta t)}{r = exp(b B dt)} with \eqn{\alpha = (r - 1) / B}{alpha =
#'   (r - 1) / B} gives the exact step of the logistic, and is more accurate than the short
#'   form \eqn{r = 1 + b B \Delta t}{r = 1 + b B dt} of the description.
#' * **Exponential step.** With the rates held at their values of the start of the step, each
#'   population is multiplied by the exponential of its per capita rate times
#'   \eqn{\Delta t}{dt}, the exact solution for constant rates, and not increased by the rate
#'   times \eqn{\Delta t}{dt} (an Euler step). The two agree to the first order of
#'   \eqn{\Delta t}{dt}; the exponential keeps abundances positive with steps of any length
#'   and, with `step_length = 1`, is the model in discrete time of McPeek et al. (2024). The
#'   engine does not offer the Euler step.
#' * **Competition among basal species only.** The competition coefficients (`alpha` of the
#'   engines) act among basal species: consumers do not crowd basal species or each other
#'   through them, and the coefficients and growth rates given for consumers are ignored.
#'   The density of a consumer is limited by its food, its mortality, its own consumers and,
#'   with `interference`, its own density. Direct competition among consumers other than
#'   interference within a species is not available.
#' * **Which species are consumers.** A species with a positive attack rate on any prey is a
#'   consumer, and with attack rates by site, in any site: it is then a consumer in every
#'   site, and declines where it has no prey.
#' * **Random draws.** One Poisson draw per population takes reproduction, consumption and
#'   mortality together, with the expected abundance above as its mean, as the engine does
#'   for basal species without consumers. Deaths are not drawn apart from births.
#' * **Order of events.** Seeds from the regional pool, if any, arrive first and count in the
#'   abundances of the start of the step; then germination, with `dormancy`; reproduction
#'   and consumption; selection, with `evolution`; dispersal; recruitment, with a lottery;
#'   the losses by `extirpation` and `disturbance`; and, with `deterministic = TRUE`, the
#'   loss of the populations below `threshold`. The abundances recorded are those of the end
#'   of the step. The code of McPeek et al. (2024) disperses and then regulates; here
#'   reproduction comes first, so that only the point of the census differs.
#' * **Dispersal.** `dispersal` is the probability of leaving in a step, not a rate. Between two
#'   sites, a rate \eqn{d} towards the mean of the sites, as in Haegeman & Loreau (2014), is the
#'   probability \eqn{(1 - \exp(-d \Delta t)) / 2}{(1 - exp(-d dt)) / 2}.
#' * **Interference** adds to the denominator of the response, beside the handling of prey
#'   (Beddington 1975; DeAngelis et al. 1975), and acts within a species only. It
#'   counts all the consumers of the species in the site, \eqn{N_i}, including
#'   the one that eats. To count only the others, \eqn{N_i - 1}{N_i - 1}, with a coefficient
#'   \eqn{c < 1}, give `interference` \eqn{c / (1 - c)} and divide the attack rates of that
#'   consumer by \eqn{1 - c}: the response is the same.
#' * **Efficiency** multiplies the intake, and not the attack rate, so that prey are lost at the
#'   full rate. In a model with a single coefficient for the gain of the consumer, `efficiency`
#'   is that coefficient divided by the attack rate.
#'
#' The engine was checked against the equations of Haegeman & Loreau (2014) and Guariento et
#' al. (2026) and the code of McPeek et al. (2024), all with linear responses, and against the
#' equations with a type II response and interference, including the loss of stability by
#' enrichment (Rosenzweig 1971); see `data-raw/trophic_validation.R`,
#' `data-raw/validation_guariento2026.R`, `data-raw/replication_mcpeek2024.R` and
#' `data-raw/validation_trophic_type2.R` in the source of the package.
#'
#' @section Recruitment by lottery:
#' With `recruitment = "lottery"` of [simulate_metacommunity()] or
#' [mc_dynamics()], the microsites are the limiting resource of basal species only: consumers
#' stay outside the microsites and are limited by their food, as without a lottery. The
#' lottery takes the place of the competition among basal species (`alpha`) and of nothing
#' else. This is a choice of this package, by analogy with its Beverton-Holt engine, in which
#' competition also acts among basal species only; it does not follow a published model.
#' With \eqn{p_j} the per capita rate at which basal species \eqn{j} is eaten, at the
#' abundances of the start of the step:
#'
#' * a basal adult survives the step with probability
#'   \eqn{(1 - \mathrm{mortality}) \exp(-p_j \Delta t)}{(1 - mortality) exp(-p_j dt)}, with
#'   `mortality` that of the lottery, so that consumption frees microsites;
#' * basal offspring are Poisson with mean
#'   \eqn{r N_j \exp(-p_j \Delta t)}{r N_j exp(-p_j dt)};
#' * the microsites left by the basal survivors of a site are filled by a draw among the
#'   basal offspring there, and `initial` must fit in the microsites counting basal species
#'   only;
#' * consumers are Poisson with the mean given above for a consumer; none survives as an
#'   adult of the lottery (their mortality is that of `trophic_control()`) and all of them
#'   recruit, without a draw.
#'
#' While the basal offspring fill the vacant microsites, consumption changes the composition
#' of the basal species and not their total, which falls only when the offspring that escape
#' the consumers no longer fill the microsites. With `evolution`, being eaten selects the
#' adults too: the survivors and the offspring both receive the trophic response
#' (\eqn{G \beta \Delta t}{G beta dt}, see the next section), the offspring also the response
#' to the environment, and drift and the dynamics of the genetic variance of a consumer are
#' those of a population that is renewed at each step. With `deterministic = TRUE` the
#' lottery takes expected values (a mean field): the survivors are
#' \eqn{N_j (1 - \mathrm{mortality}) \exp(-p_j \Delta t)}{N_j (1 - mortality) exp(-p_j dt)},
#' each basal species recruits its offspring times
#' \eqn{\min(1, V / \sum_l O_l)}{min(1, V / sum(O))}, with \eqn{V} the vacant microsites and
#' \eqn{O} the basal offspring of the site, and the immigrants among the recruits are in the
#' proportion of the immigrants among the offspring. `basal = "ricker"` is an error with a
#' lottery, since both are forms of the competition among basal species, and so is
#' `dormancy` (see [dormancy_control()]).
#'
#' @section Habitat selection:
#' `dispersal_rule = "habitat_selection"` of [simulate_metacommunity()] or
#' [mc_dynamics()] (McPeek et al. 2024) works on expected flows, so it needs
#' `deterministic = TRUE`, by design; this is also why it does not run with a lottery with
#' random draws. The emigrants that head from site \eqn{i} to site \eqn{j} settle there only
#' if their rate in \eqn{j} is strictly greater than at home, and otherwise return; all of
#' them pay `disperser_survival`. The rate is the expected per capita change at the next
#' step, at the abundances after reproduction and before dispersal.
#'
#' * **`pool_from`.** A site closed to a species is not a destination: the emigrants that
#'   would head there do not leave, and do not pay `disperser_survival`. An empty site that
#'   opens has a rate without competitors and is colonised at that step if the rate is
#'   greater than at home.
#' * **`evolution`.** An emigrant compares its own prospects, not those of the residents:
#'   the rate of species \eqn{s} from \eqn{i} in \eqn{j} is that of an individual with the
#'   genetic state of the population of \eqn{i} (its mean or vector of means, its genetic
#'   variance or allele frequencies), with the phenotype it would express in \eqn{j}, at the
#'   abundances of \eqn{j} and against the trophic background that the mean phenotypes of
#'   the residents of \eqn{j} set (the sums \eqn{I}, \eqn{H} and \eqn{Q} of the next
#'   section). For \eqn{i = j} this is the rate of the population itself. The emigrants
#'   that settle carry the genetic state of their source, and gene flow mixes them with the
#'   residents by their numbers, as with passive dispersal, through the flows that settled:
#'   gene flow is directional, towards the sites where the genotypes of the source do
#'   better than at home. All individuals of a population decide alike, since the variance
#'   within populations does not enter the rates, so habitat selection does not sort
#'   genotypes within a population. `immigrant_selection = TRUE` then filters the settlers
#'   by their fitness in the site, and `"two_class"` takes them as the immigrant class.
#'   With a bank (`dormancy`), the genetic state compared is that of the active individuals.
#' * **`recruitment = "lottery"`** (mean field). The dispersers of a basal species are its
#'   offspring, before recruitment. With \eqn{S} the basal survivors, \eqn{O} the basal
#'   offspring and \eqn{C} the consumers of a site after reproduction and before
#'   dispersal, \eqn{q = \min(1, V / \sum O)}{q = min(1, V / sum(O))} the share of the
#'   offspring that would recruit in the \eqn{V} vacant microsites and
#'   \eqn{N^* = S + q O}{N* = S + q O} the basal abundances that the site would have
#'   without dispersal, the rate is the expected number of individuals at the end of the
#'   next step per disperser that settles,
#'   \deqn{q\, \bigl((1 - \mathrm{mortality}) + r' q'\bigr) \exp(-p' \Delta t)}{q ((1 -
#'   mortality) + r' q') exp(-p' dt)}
#'   for a basal species and
#'   \eqn{\exp((\mathrm{gain}' - m' - p') \Delta t)}{exp((gain' - m' - p') dt)} for a
#'   consumer, where \eqn{r'}, the gain, the mortality \eqn{m'} and the rate of being
#'   eaten \eqn{p'} are those of the next step at \eqn{(N^*, C)}{(N*, C)}, and \eqn{q'} is
#'   the share of the offspring that would recruit then. With `evolution`, \eqn{r'} and the
#'   attack rates are those of the disperser, \eqn{q} and \eqn{q'} those of the site, and
#'   the residents of the next step have the mean of survivors and recruits weighted by
#'   their numbers. This rate is a choice of this package, without a published model behind
#'   it. Since \eqn{q} is larger where consumers leave fewer offspring, the offspring of a
#'   prey can prefer the site with its predator, as they do in the validation below.
#'
#' With `evolution`, the lineages of [dispersal_lineages()] would be separate populations
#' that no longer share the rate of their species once their traits differ; the engines stop
#' when both are given.
#'
#' @section Rates that depend on an evolving trait:
#' With `evolution` (from [evolution_control()]), `trait_attack`
#' makes the attack rates depend on the trait of each population, so that the trait evolves
#' through consumption. For a species \eqn{i} with trait \eqn{x_i} in a site, the attack rates
#' of that site become
#' \deqn{a_{ij}\, c_i(x_i)\, v_j(x_j),}{a_ij c_i(x_i) v_j(x_j),}
#' where \eqn{c_i} (`consumption`) multiplies the rates at which the species eats and
#' \eqn{v_j} (`vulnerability`) those at which it is eaten; both are 1 for species without
#' them. The trait is the phenotype of `evolution` (the genetic mean plus the plastic part, if
#' any), kept inside `range`, and the optimum of the species in `traits` is the trait of the
#' regional pool and of the populations at the start. The rates are those of the mean trait
#' of each population: the variance among individuals within a population does not enter
#' them.
#'
#' Selection follows the gradient of the per capita growth rate \eqn{w_i} of an individual
#' with respect to its own trait, at the mean of its population (Lande 1976; Iwasa et al.
#' 1991), with the functional responses of its consumers held at that mean:
#' \deqn{\Delta \bar x_i = G\, \frac{\partial w_i}{\partial x}\, \Delta t, \qquad
#' \frac{\partial w_i}{\partial x} = c_i'(x) \frac{(1 + q_i N_i) \sum_j e_{ij} a_{ij} v_j
#' N_j}{(1 + c_i \sum_l a_{il} h_{il} v_l N_l + q_i N_i)^2} - v_i'(x) \sum_c \frac{a_{ci}
#' c_c N_c}{1 + c_c \sum_l a_{cl} h_{cl} v_l N_l + q_c N_c},}{Delta xbar_i = G dw_i/dx dt,
#' dw_i/dx = c_i'(x) (1 + q_i N_i) sum_j e_ij a_ij v_j N_j / (1 + c_i sum_l a_il h_il v_l N_l
#' + q_i N_i)^2 - v_i'(x) sum_c a_ci c_c N_c / (1 + c_c sum_l a_cl h_cl v_l N_l + q_c N_c),}
#' where \eqn{q} is `interference` (0 without it), which does not depend on the trait of
#' the focal individual,
#' with \eqn{G} the `genetic_var` of `evolution`, the abundances at the start of the step and
#' the derivatives \eqn{c'} and \eqn{v'} taken numerically (central differences inside
#' `range`). The change is per unit of time, so `steps_per_generation` does not scale it. The
#' genetic mean is then kept inside `range`. Drift (`ne_ratio`), the sampling of founders
#' (`founder`), gene flow, seeds and the mutation-drift dynamics of the variance
#' (`mutation_var`) act as in [evolution_control()].
#'
#' With `trophic`, consumers are not selected toward the environment, since their growth does
#' not depend on it: without `trait_attack` their trait changes by drift and gene flow alone
#' (and by mutation, with `loci`). This holds for every option of [evolution_control()]: the
#' environment does not change the mean, the genetic variance, the allele frequencies, the
#' fitness of immigrants or the weights of the classes of a consumer. Basal species are
#' selected toward the environment as without `trophic`, and also through their
#' `vulnerability`, if they have one. For a run without random draws, use
#' `deterministic = TRUE` with `ne_ratio = Inf` and `founder = FALSE`.
#'
#' The other options of [evolution_control()] work with `trophic` as follows.
#'
#' * **Several traits.** Each element of `trait_attack` may name the trait that each
#'   multiplier reads (`trait`), so that consumption and vulnerability can depend on two
#'   traits and trade off through their genetic covariance. The gradient
#'   \eqn{\beta}{beta} is then a vector with each of the two terms above on its trait (0 on
#'   the traits that no multiplier reads), and the response is that of Lande (1979),
#'   \deqn{\Delta \bar z = G \beta \, \Delta t,}{Delta zbar = G beta dt,}
#'   added to the response to the environment of basal species. Traits that are not read
#'   change through their genetic covariances with those that are. Only the traits that are
#'   read are kept inside their `range`.
#' * **`loci`.** Since the rates are those of the mean trait, the mean fitness is
#'   \eqn{\ln \bar W = w(\bar x) \Delta t}{log(W) = w(xbar) dt}, and the formula of Wright
#'   (1937) gives, for a locus with effect \eqn{a} and frequency \eqn{p_l},
#'   \deqn{\Delta p_l = p_l (1 - p_l)\, a\, \frac{\partial w}{\partial x}\, \Delta t,}{Delta
#'   p_l = p_l (1 - p_l) a dw/dx dt,}
#'   added to the change by the environment in basal species. Summed over loci, the mean
#'   changes by \eqn{G\, \partial w / \partial x\, \Delta t}{G dw/dx dt} with
#'   \eqn{G = 2 a^2 \sum_l p_l (1 - p_l)}{G = 2 a^2 sum(p_l (1 - p_l))}. The genetic mean
#'   cannot be kept inside `range` without distorting the frequencies, so `range` must
#'   contain every mean that the loci can give, from `origin` to `origin + 2 * effect * n`.
#' * **`variance_selection`.** Trophic selection is directional only: the genetic variance
#'   and, with `"sexual"`, the linkage disequilibrium respond to the environment (in basal
#'   species), to mutation and to drift, and never to the trophic gradient. The curvature
#'   of \eqn{w} is left out because the demography ignores the variance among individuals
#'   too, so that selection and growth come from the same function.
#' * **`immigrant_selection = TRUE`.** The filter on arrival is the Gaussian fitness of the
#'   niche: trophic fitness does not filter immigrants, and consumers pass unfiltered.
#'   Consumption acts on the immigrants in the next step, as part of their population. With
#'   `deterministic = TRUE`, the immigrants are the expected numbers after the filter.
#' * **`immigrant_selection = "two_class"`.** Each class (residents, immigrants) with trait
#'   \eqn{x} has its own trophic growth rate and gradient, against the background set by the
#'   mean phenotypes of the populations, i.e. the sums of the equation above,
#'   \eqn{I = \sum_j e_{ij} a_{ij} v_j N_j}{I = sum_j e_ij a_ij v_j N_j},
#'   \eqn{H = \sum_l a_{il} h_{il} v_l N_l}{H = sum_l a_il h_il v_l N_l} and \eqn{Q}, the sum
#'   over its consumers:
#'   \deqn{w(x) = \frac{c(x)\, I}{1 + c(x)\, H + q N} - v(x)\, Q, \qquad
#'   \beta(x) = \frac{c'(x)\, I\, (1 + q N)}{(1 + c(x)\, H + q N)^2} - v'(x)\, Q.}{w(x) =
#'   c(x) I / (1 + c(x) H + q N) - v(x) Q, beta(x) = c'(x) I (1 + q N) / (1 + c(x) H + q N)^2 -
#'   v'(x) Q.}
#'   The weight of a class is its number times its Gaussian fitness in the site (1 for
#'   consumers) times \eqn{\exp(w(x) \Delta t)}{exp(w(x) dt)}, and the mean of the offspring
#'   is the weighted mean of the classes, each shifted by its response to the environment
#'   and by \eqn{G \beta(x) \Delta t}{G beta(x) dt}. The attack rates of the population stay
#'   those of its merged mean, an approximation: the classes differ within a population,
#'   and the variance within populations does not enter the rates.
#'
#' These combinations, the lottery with consumers and habitat selection with `evolution`,
#' `pool_from` and a lottery follow recursions and hand calculations written apart from the
#' engine (`data-raw/validation_trophic_e3.R`).
#'
#' The example of Guariento et al. (2026) is a prey that allocates \eqn{x} between
#' competition and defence: it eats the resource at the rate \eqn{g x} and is eaten by the
#' predator at the rate \eqn{f x^\alpha}{f x^alpha}, i.e. `attack` holds \eqn{g} and \eqn{f}
#' and `trait_attack = list(prey = list(consumption = function(x) x, vulnerability =
#' function(x) x^alpha))`.
#'
#' @param attack Matrix of attack rates with species on rows (consumers) and columns (prey),
#'   0 or more, named by species: all the species of the simulation, in any order. A species
#'   with a positive value in its row is a consumer, one without is basal. A species cannot eat
#'   itself. For rates that differ among sites, as in Haegeman & Loreau (2014), an array of
#'   species x species x sites, with the sites named, each once, or in their order; a species
#'   with prey in any site is a consumer in all of them. Values must be finite.
#' @param handling Handling times, finite and 0 or more, in the unit of time of the rates: one
#'   value or a matrix like `attack`, with the species on named rows and columns, in any
#'   order, or without names, in the order of `attack`. The same in every site.
#' @param efficiency Conversion efficiencies, finite and 0 or more: one value or a matrix, as
#'   `handling`. The number of consumers made per prey eaten, which is not limited to 1 (prey
#'   and consumers may be counted in different units).
#' @param mortality Mortality rate of consumers per unit of time, finite and 0 or more: one
#'   value or one per species, named
#'   or in the order of `attack`; the values of basal species are not used. For rates that
#'   differ among sites, a matrix of sites x species, with the species on named columns or in
#'   the order of `attack`, and the sites on named rows, each once, or in their order. For
#'   rates that
#'   also change in time, a function of the time step that returns such a matrix, as `r` of
#'   [mc_dynamics()]; with `dispersal_rule = "habitat_selection"`, the emigrants compare the
#'   sites with the mortality of the next step, as they do with the growth rates.
#' @param interference Interference among consumers of the same species (the coefficient
#'   \eqn{c} of a Beddington-DeAngelis functional response), finite and 0 or more, per
#'   individual of the species: one value or one per
#'   species, as `mortality`; the values of basal species are not used. With 0, the default,
#'   the response is the type II one above. With lineages from [dispersal_lineages()], the
#'   consumers that interfere are those of the whole species, not of the lineage.
#' @param step_length Length of a step in the units of the rates, a finite number above 0.
#' @param deterministic `TRUE` or `FALSE` (the default): whether abundances are expected
#'   values instead of random draws; see the description for what stays random.
#' @param threshold With `deterministic = TRUE`, the abundance below which a population is lost
#'   at the end of a step, a finite number, 0 or more (with 0, none is lost); not used with
#'   random draws. With lineages from [dispersal_lineages()], the abundance compared is that of
#'   the species in the site, summed over its lineages.
#' @param trait_attack Optional: a list named by species, each element a list
#'   with `consumption`, `vulnerability` or both, functions of the trait that return
#'   multipliers, 0 or more, of the attack rates of the species on its prey and of its
#'   consumers on it, and optionally `range`, the two limits of the trait (0 and 1 by
#'   default). The functions take a vector of traits and return one value for each, finite
#'   and 0 or more, at every trait inside `range`. A `consumption` of a species without prey
#'   and a `vulnerability` of a species that nothing eats have no effect. With
#'   several traits in `evolution`, an optional `trait` gives the trait that the functions
#'   read: the name or the number of one axis of the niche (the first by default), or one
#'   for each function, as in `trait = c(consumption = "forage", vulnerability =
#'   "defence")`; `range` may then be a list with the limits of each, named in the same way.
#'   Needs `evolution`; see the section on rates that depend on an evolving trait.
#' @param basal How basal species grow: `"beverton_holt"` (the default), as without `trophic`,
#'   or `"ricker"`, the growth rate times the exponential of minus the competition they
#'   experience (see the description). `"ricker"` does not work with
#'   `recruitment = "lottery"`.
#' @return A list of class `trophic_control` with the settings.
#' @references Beddington, J. R. (1975). Mutual interference between parasites or predators and
#'   its effect on searching efficiency. *Journal of Animal Ecology*, 44, 331--340.
#'   \doi{10.2307/3866}
#'
#'   DeAngelis, D. L., Goldstein, R. A., & O'Neill, R. V. (1975). A model for trophic
#'   interaction. *Ecology*, 56, 881--892. \doi{10.2307/1936298}
#'
#'   Guariento, R. D., Meirelles-Pereira, F., da Rocha Gripp, A., Santangelo, J. M., Carneiro,
#'   L. S., & Caliman, A. (2026). Defense-competition trade-offs shape prey eco-evolutionary
#'   dynamics across environmental gradients. *Ecology*, 107(9), e70518. \doi{10.1002/ecy.70518}
#'
#'   Haegeman, B., & Loreau, M. (2014). General relationships between consumer
#'   dispersal, resource dispersal and metacommunity diversity. *Ecology Letters*, 17,
#'   175--184. \doi{10.1111/ele.12214}
#'
#'   Holling, C. S. (1959). Some characteristics of simple types of predation and parasitism.
#'   *The Canadian Entomologist*, 91, 385--398. \doi{10.4039/Ent91385-7}
#'
#'   Iwasa, Y., Pomiankowski, A., & Nee, S. (1991). The evolution of costly mate preferences
#'   II. The "handicap" principle. *Evolution*, 45, 1431--1442.
#'   \doi{10.1111/j.1558-5646.1991.tb02646.x}
#'
#'   Lande, R. (1976). Natural selection and random genetic drift in phenotypic evolution.
#'   *Evolution*, 30, 314--334. \doi{10.1111/j.1558-5646.1976.tb00911.x}
#'
#'   Lande, R. (1979). Quantitative genetic analysis of multivariate evolution, applied to
#'   brain:body size allometry. *Evolution*, 33, 402--416.
#'   \doi{10.1111/j.1558-5646.1979.tb04694.x}
#'
#'   McPeek, M. A. (2017). *Evolutionary Community Ecology*. Princeton University Press.
#'   \doi{10.23943/princeton/9780691088778.001.0001}
#'
#'   McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The evolution of passive
#'   dispersal versus habitat selection have differing emergent consequences in
#'   metacommunities. *Philosophical Transactions of the Royal Society B*, 379, 20230126.
#'   \doi{10.1098/rstb.2023.0126}
#'
#'   Rosenzweig, M. L. (1971). Paradox of enrichment: destabilization of exploitation ecosystems
#'   in ecological time. *Science*, 171, 385--387. \doi{10.1126/science.171.3969.385}
#'
#'   Wright, S. (1937). The distribution of gene frequencies in populations. *Proceedings of
#'   the National Academy of Sciences*, 23, 307--320. \doi{10.1073/pnas.23.6.307}
#' @family simulate metacommunities
#' @examples
#' # one resource and one consumer in two sites, as in Haegeman & Loreau (2014)
#' a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(c("R", "C"), c("R", "C")))
#' dt <- 0.05
#' troph <- trophic_control(a, mortality = 1, step_length = dt, deterministic = TRUE)
#' start <- matrix(c(1, 1, 0.1, 0.1), 2, dimnames = list(NULL, c("R", "C")))
#' out <- mc_dynamics(matrix(c(1 + dt, 1), 2, 2, byrow = TRUE), diag(c(dt, 0)),
#'                    dispersal = c(0.01, 0.01), n_steps = 2000, seed_steps = numeric(0),
#'                    initial = start, species = c("R", "C"), trophic = troph)
#' out$abundance
#'
#' # a prey that evolves its allocation between competition and defence (Guariento et al.
#' # 2026): it eats the resource at the rate 5 x and is eaten at the rate 4 x^2
#' sp <- c("R", "N", "P")
#' a <- matrix(0, 3, 3, dimnames = list(sp, sp))
#' a["N", "R"] <- 5
#' a["P", "N"] <- 4
#' dt <- 0.01
#' troph <- trophic_control(a, efficiency = 0.1, mortality = c(R = 0, N = 0.3, P = 0.2),
#'                          step_length = dt, deterministic = TRUE,
#'                          trait_attack = list(N = list(consumption = function(x) x,
#'                                                       vulnerability = function(x) x^2)))
#' # the optimum of the prey is its allocation at the start; the resource grows logistically
#' tr <- data.frame(optimum = c(0, 0.5, 0), sigma = 1, r_max = c(exp(5 * dt), 1, 1),
#'                  row.names = sp)
#' evo <- evolution_control(genetic_var = c(0, 0.05, 0), ne_ratio = Inf, founder = FALSE,
#'                          env = 0, traits = tr)
#' out <- mc_dynamics(matrix(1, 1, 3), diag(c((exp(5 * dt) - 1) / 5, 0, 0)), dispersal = 0,
#'                    n_steps = 2000, seed_steps = numeric(0), species = sp, evolution = evo,
#'                    trophic = troph,
#'                    initial = matrix(c(5, 0.5, 0.2), 1, dimnames = list(NULL, sp)))
#' out$evolution$genetic
#' @export
trophic_control <- function(attack, handling = 0, efficiency = 1, mortality = 0,
                            step_length = 1, deterministic = FALSE, threshold = 1e-6,
                            trait_attack = NULL, interference = 0,
                            basal = c("beverton_holt", "ricker")) {
  cite_method("trophic_control")
  basal <- match.arg(basal)
  d <- dim(attack)
  ok <- is.numeric(attack) && length(d) %in% 2:3 && d[1] == d[2] && all(d > 0)
  ok <- ok && !is.null(dimnames(attack)[[1]]) &&
    identical(dimnames(attack)[[1]], dimnames(attack)[[2]])
  if (!ok || anyNA(attack) || any(!is.finite(attack)) || any(attack < 0)) {
    stop("`attack` must be a square numeric matrix of rates, 0 or more, with the same species ",
         "names on rows and columns, or an array of such matrices with one per site",
         call. = FALSE)
  }
  self <- if (length(d) == 2) diag(attack) else apply(attack, 3, diag)
  if (any(self > 0)) stop("a species cannot eat itself: the diagonal of `attack` ",
                                  "must be 0", call. = FALSE)
  species <- dimnames(attack)[[1]]
  if (anyDuplicated(species) || anyNA(species) || !all(nzchar(species))) {
    stop("each species must appear once in `attack`, under a name that is not empty",
         call. = FALSE)
  }
  if (length(d) == 3) check_site_names(dimnames(attack)[[3]], "an array in `attack`")
  as_pair <- function(x, name) {
    if (is.matrix(x)) {
      if (!identical(dim(x), d[1:2])) {
        stop("`", name, "` must be one value or a matrix like `attack`", call. = FALSE)
      }
      if (!is.null(dimnames(x))) {
        if (!setequal(rownames(x), species) || !setequal(colnames(x), species)) {
          stop("the rows and columns of `", name, "` must be named by the species of ",
               "`attack`, or have no names", call. = FALSE)
        }
        x <- x[species, species]
      }
    } else if (length(x) == 1) {
      x <- matrix(x, d[1], d[1])
    } else {
      stop("`", name, "` must be one value or a matrix like `attack`", call. = FALSE)
    }
    if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) || any(x < 0)) {
      stop("`", name, "` must hold finite numbers, 0 or more", call. = FALSE)
    }
    dimnames(x) <- list(species, species)
    x
  }
  handling <- as_pair(handling, "handling")
  efficiency <- as_pair(efficiency, "efficiency")
  per_species <- function(x, name) {
    bad <- !is.numeric(x) || anyNA(x) || any(!is.finite(x))
    if (bad || any(x < 0) || !length(x) %in% c(1, length(species))) {
      stop("`", name, "` must be one rate, 0 or more, or one per species", call. = FALSE)
    }
    if (!is.null(names(x)) && length(x) > 1) {
      if (!setequal(names(x), species)) {
        stop("the names of `", name, "` must be the species of `attack`", call. = FALSE)
      }
      x[species]
    } else stats::setNames(rep_len(as.numeric(x), length(species)), species)
  }
  mortality <- if (is.function(mortality)) {
    check_step_mortality(mortality, 1, species)
    mortality
  } else if (is.matrix(mortality)) {
    check_site_mortality(mortality, species)
  } else per_species(mortality, "mortality")
  interference <- per_species(interference, "interference")
  check_number(step_length, "step_length", lower = 0, open = c(TRUE, FALSE))
  check_flag(deterministic, "deterministic")
  check_number(threshold, "threshold", lower = 0)
  out <- list(attack = attack, handling = handling, efficiency = efficiency,
              mortality = mortality, consumer = apply(attack > 0, 1, any),
              step_length = step_length, deterministic = deterministic,
              threshold = threshold)
  # kept out of the settings without traits, so that they are as they were
  if (!is.null(trait_attack)) out$trait_attack <- check_trait_attack(trait_attack, species)
  if (any(interference > 0)) out$interference <- interference
  if (basal == "ricker") out$basal <- basal
  structure(out, class = "trophic_control")
}

#' stops when the names of the sites of `what` (an array in `attack` or a matrix `mortality`
#' of trophic_control()) are repeated or missing: the engine matches them to its sites, and
#' would use the first of two sites with one name for both. No names is fine
#' @noRd
check_site_names <- function(sites, what) {
  if (!is.null(sites) && (anyDuplicated(sites) || anyNA(sites))) {
    stop("the sites of ", what, " must have different names, or none", call. = FALSE)
  }
  invisible(sites)
}

#' checks a matrix `mortality` (sites x species) of trophic_control() and returns it with the
#' species of `attack` on its columns, in their order
#' @noRd
check_site_mortality <- function(mortality, species) {
  bad <- !is.numeric(mortality) || anyNA(mortality) || any(!is.finite(mortality))
  if (bad || any(mortality < 0) || ncol(mortality) != length(species) || nrow(mortality) < 1) {
    stop("a matrix `mortality` must hold rates, 0 or more, with one row per site and one ",
         "column per species", call. = FALSE)
  }
  if (!is.null(colnames(mortality))) {
    if (!setequal(colnames(mortality), species)) {
      stop("the column names of `mortality` must be the species of `attack`", call. = FALSE)
    }
    mortality <- mortality[, species, drop = FALSE]
  }
  colnames(mortality) <- species
  check_site_names(rownames(mortality), "a matrix `mortality`")
  mortality
}

#' the matrix (sites x species) that a function `mortality` of trophic_control() returns at
#' `step`, checked and with the species of `attack` on its columns
#' @noRd
check_step_mortality <- function(mortality, step, species) {
  now <- mortality(step)
  if (!is.matrix(now)) {
    stop("a function `mortality` must return a matrix of sites x species", call. = FALSE)
  }
  check_site_mortality(now, species)
}

#' a function of the step that gives the mortality of a function `mortality` of
#' trophic_control() as the engine uses it: sites x species, in the order `o` of its species
#' @noRd
trophic_mortality_step <- function(mortality, species, o, sites) {
  force(mortality)
  force(species)
  force(o)
  force(sites)
  function(step) {
    trophic_site_mortality(check_step_mortality(mortality, step, species), o, sites)
  }
}

#' the trophic settings of the engine with the mortality of `step`, when it changes in time
#' @noRd
trophic_at <- function(troph, step) {
  if (!is.null(troph$mortality_step)) troph$mortality <- troph$mortality_step(step)
  troph
}

#' the mortality of trophic_control() in the order of the species of the engine (`o`): a
#' vector, or, when it differs among sites, a matrix with the `sites` of the engine on rows
#' @noRd
trophic_site_mortality <- function(mortality, o, sites) {
  if (!is.matrix(mortality)) return(unname(mortality[o]))
  if (nrow(mortality) != length(sites)) {
    stop("a matrix `mortality` needs one row per site (", length(sites), ")", call. = FALSE)
  }
  s_o <- if (is.null(rownames(mortality))) seq_along(sites) else
    match(sites, rownames(mortality))
  if (anyNA(s_o)) stop("the sites of `mortality` must be those of the simulation",
                       call. = FALSE)
  unname(mortality[s_o, o, drop = FALSE])
}

#' the mortality of the consumers `cons` among the `alive` species, in a form that can be
#' subtracted from a matrix of `m` sites x consumers
#' @noRd
trophic_mortality <- function(troph, alive, cons, m) {
  if (is.matrix(troph$mortality)) return(troph$mortality[, alive, drop = FALSE][, cons])
  rep(troph$mortality[alive][cons], each = m)
}

#' checks `trait_attack` of trophic_control() against the species and returns it with a
#' `range` for every species; `trait`, the trait that each multiplier reads, is checked here
#' and resolved against the traits of `evolution` by trophic_trait_resolve()
#' @noRd
check_trait_attack <- function(trait_attack, species) {
  nm <- names(trait_attack)
  if (!is.list(trait_attack) || !length(trait_attack) || is.null(nm) || anyDuplicated(nm) ||
        !all(nm %in% species)) {
    stop("`trait_attack` must be a list named by species of `attack`, each one once",
         call. = FALSE)
  }
  for (sp in nm) {
    x <- trait_attack[[sp]]
    parts <- intersect(names(x), c("consumption", "vulnerability"))
    if (!is.list(x) || !length(parts) || !all(names(x) %in% c(parts, "range", "trait")) ||
          anyDuplicated(names(x)) || !all(vapply(x[parts], is.function, logical(1)))) {
      stop("each element of `trait_attack` must be a list with the functions `consumption`, ",
           "`vulnerability` or both, and optionally `range` and `trait`", call. = FALSE)
    }
    rg <- if (is.null(x$range)) c(0, 1) else x$range
    by_part <- is.list(rg)
    if (by_part && !setequal(names(rg), parts)) {
      stop("a list `range` of `", sp, "` in `trait_attack` must be named by its functions (",
           paste(parts, collapse = ", "), ")", call. = FALSE)
    }
    for (part in parts) {
      r <- if (by_part) rg[[part]] else rg
      if (!is.numeric(r) || length(r) != 2 || !all(is.finite(r)) || r[1] >= r[2]) {
        stop("`range` in `trait_attack` must hold two finite numbers, the lower one first",
             call. = FALSE)
      }
      probe <- seq(r[1], r[2], length.out = 5)
      val <- x[[part]](probe)
      if (!is.numeric(val) || length(val) != 5 || !all(is.finite(val)) || any(val < 0)) {
        stop("`", part, "` of `", sp, "` in `trait_attack` must return one finite number, 0 ",
             "or more, for each trait in `range`", call. = FALSE)
      }
    }
    trait_attack[[sp]]$range <- if (by_part) lapply(rg[parts], as.numeric) else as.numeric(rg)
    if (!is.null(x$trait)) trait_attack[[sp]]$trait <- check_trait_axis(x$trait, parts, sp)
  }
  trait_attack
}

#' checks `trait` of an element of `trait_attack`: the trait of `evolution` that the
#' multipliers of the species `sp` read, one name or number for all of them or one for each
#' of its `parts`; returns a list named by the parts
#' @noRd
check_trait_axis <- function(trait, parts, sp) {
  one <- function(a) {
    length(a) == 1 && !is.na(a) &&
      (is.character(a) || (is.numeric(a) && a >= 1 && a == round(a)))
  }
  if (!is.atomic(trait) && !is.list(trait)) trait <- list()
  if (is.null(names(trait)) && length(trait) == 1) {
    trait <- stats::setNames(rep(list(trait[[1]]), length(parts)), parts)
  }
  trait <- as.list(trait)
  if (!setequal(names(trait), parts) || !all(vapply(trait, one, logical(1)))) {
    stop("`trait` of `", sp, "` in `trait_attack` must be the name or the number of one ",
         "trait of `evolution`, or one for each of its functions, named by them (",
         paste(parts, collapse = ", "), ")", call. = FALSE)
  }
  trait[parts]
}

#' @export
print.trophic_control <- function(x, ...) {
  cat("Trophic settings:", sum(x$consumer), "consumers,",
      sum(!x$consumer), "basal species,", sum(x$attack > 0), "links\n")
  if (!is.null(x$basal)) cat("Basal growth: Ricker\n")
  cat("Step length:", x$step_length,
      if (x$deterministic) paste("| deterministic, threshold", x$threshold) else "", "\n")
  if (!is.null(x$trait_attack)) {
    cat("Rates depend on the evolving trait of:", paste(names(x$trait_attack), collapse = ", "),
        "\n")
  }
  invisible(x)
}

#' the trophic settings inside mc_dynamics(), in the order of its `species`: `troph` (NULL
#' without consumers, so that results are those of the engine without them), and the basal
#' crowding without consumers; evaluated in the frame `st`
#' @noRd
mc_setup_trophic <- function(st) {
  eval(quote({
    troph <- NULL
    if (!is.null(trophic)) {
      if (!inherits(trophic, "trophic_control")) {
        stop("`trophic` must come from `trophic_control()`", call. = FALSE)
      }
      if (!setequal(rownames(trophic$attack), species)) {
        stop("`trophic` must name the species of the simulation (", k_all, ") in `attack`",
             call. = FALSE)
      }
      if (lottery && !is.null(trophic$basal)) {
        stop("`basal = \"ricker\"` of `trophic` does not work with `recruitment = ",
             "\"lottery\"`: both are forms of the competition among basal species",
             call. = FALSE)
      }
      trophic_check_evolution(evolution, trophic)
      o <- match(species, rownames(trophic$attack))
      att <- trophic$attack
      if (length(dim(att)) == 3) {
        if (dim(att)[3] != m) {
          stop("an array in `attack` needs one matrix per site (", m, ")", call. = FALSE)
        }
        s_o <- if (is.null(dimnames(att)[[3]])) seq_len(m) else match(sites, dimnames(att)[[3]])
        if (anyNA(s_o)) stop("the sites of `attack` must be those of the simulation",
                             call. = FALSE)
        att <- att[o, o, s_o, drop = FALSE]
      } else {
        att <- att[o, o, drop = FALSE]
      }
      if (any(trophic$consumer) || trophic$deterministic || !is.null(trophic$basal)) {
        # a mortality that changes in time: the matrix of each step, in the order of the engine
        mortality_step <- if (is.function(trophic$mortality)) {
          trophic_mortality_step(trophic$mortality, rownames(trophic$attack), o, sites)
        }
        troph <- list(attack = att,
                      handling = trophic$handling[o, o, drop = FALSE],
                      efficiency = trophic$efficiency[o, o, drop = FALSE],
                      mortality = if (is.null(mortality_step)) {
                        trophic_site_mortality(trophic$mortality, o, sites)
                      } else mortality_step(1),
                      mortality_step = mortality_step,
                      consumer = unname(trophic$consumer[o]), dt = trophic$step_length,
                      deterministic = trophic$deterministic, threshold = trophic$threshold)
        if (!is.null(trophic$trait_attack)) {
          troph$trait <- trophic_trait_state(trophic$trait_attack, species)
        }
        if (!is.null(trophic$interference)) {
          troph$interference <- unname(trophic$interference[o])
        }
        troph$ricker <- !is.null(trophic$basal)
        troph$group <- lin_group
      }
    }
  }), st)
  invisible(st)
}

#' expected abundances after reproduction and consumption, from the abundances at the start
#' `n`, the basal expectation `lam` (Beverton-Holt) and the trophic settings of the alive
#' species; see trophic_control(). With `per_capita`, `lam` holds the per capita expectation
#' of basal species and the result is per capita too, also where a population is absent
#' @noRd
trophic_lambda <- function(n, lam, troph, alive, per_capita = FALSE) {
  h <- troph$handling[alive, alive, drop = FALSE]
  e <- troph$efficiency[alive, alive, drop = FALSE]
  crowd <- trophic_interference(n, troph, alive)
  cons <- troph$consumer[alive]
  dt <- troph$dt
  if (length(dim(troph$attack)) == 3) {
    a <- troph$attack[alive, alive, , drop = FALSE]
    if (!any(a > 0)) return(trophic_unfed(n, lam, troph, alive, per_capita))
    gain <- eaten <- matrix(0, nrow(n), ncol(n))
    for (s in seq_len(nrow(n))) {
      as <- a[, , s]
      if (!any(as > 0)) next
      denom <- 1 + c((as * h) %*% n[s, ]) + crowd[s, ]
      gain[s, ] <- c((as * e) %*% n[s, ]) / denom
      eaten[s, ] <- c(crossprod(as, n[s, ] / denom))
    }
  } else {
    a <- troph$attack[alive, alive, drop = FALSE]
    if (!any(a > 0)) return(trophic_unfed(n, lam, troph, alive, per_capita))
    # denominators of the functional responses: sites x consumers
    denom <- 1 + n %*% t(a * h) + crowd
    # per capita intake rate of each consumer, sum_j e_ij a_ij N_j / denom_i
    gain <- (n %*% t(a * e)) / denom
    # per capita rate at which each prey is eaten, sum_i a_ij N_i / denom_i
    eaten <- (n / denom) %*% a
  }
  rate <- matrix(0, nrow(n), ncol(n))
  rate[, cons] <- gain[, cons] - trophic_mortality(troph, alive, cons, nrow(n))
  out <- lam
  out[, cons] <- if (per_capita) exp(rate[, cons] * dt) else n[, cons] * exp(rate[, cons] * dt)
  out * exp(-eaten * dt)
}

#' trophic_lambda() when no link is left among the alive species (every prey of the
#' consumers that remain is extinct): nothing is eaten, so basal species keep `lam` and the
#' consumers, without food, only pay their mortality, n exp(-m dt). Without consumers among
#' the alive species, `lam` as it came
#' @noRd
trophic_unfed <- function(n, lam, troph, alive, per_capita = FALSE) {
  cons <- troph$consumer[alive]
  if (!any(cons)) return(lam)
  left <- exp(-trophic_mortality(troph, alive, cons, nrow(n)) * troph$dt)
  lam[, cons] <- if (per_capita) left else n[, cons] * left
  lam
}

#' reproduction with a lottery and consumers, from the abundances at the start `n` and the
#' growth rates `r` (sites x alive species); see trophic_control(). Consumers stay outside the
#' microsites. `keep` is the probability that an adult of a basal species is not eaten in the
#' step, exp(-p dt), and 0 for consumers, none of which survives as an adult of the lottery;
#' `lambda` holds the expected offspring of basal species, r n exp(-p dt), and the expected
#' abundance of consumers, as without a lottery. With `evolution`, `x` holds the phenotypes
#' and the result is that of trophic_lambda_trait(), with these two elements
#' @noRd
trophic_lottery <- function(n, r, troph, alive, x = NULL) {
  # the individuals that are not eaten: n exp(-p dt) for basal species
  fed <- if (is.null(x)) list(lambda = trophic_lambda(n, n, troph, alive)) else
    trophic_lambda_trait(n, n, troph, alive, x)
  cons <- troph$consumer[alive]
  fed$keep <- ifelse(n > 0, fed$lambda / n, 1)
  fed$keep[, cons] <- 0
  fed$lambda[, !cons] <- (r * fed$lambda)[, !cons]
  fed
}

#' recruits of a lottery with `trophic`: the `vacant` microsites of each site are filled
#' among the offspring `pool` (sites x alive species) of basal species only, by a draw or,
#' with `deterministic`, by its expected values; consumers are not in the microsites and all
#' of them recruit. Without `trophic`, the draw among all species
#' @noRd
trophic_lottery_recruits <- function(pool, vacant, troph, alive) {
  if (is.null(troph)) return(lottery_draw(pool, as.integer(vacant)))
  basal <- !troph$consumer[alive]
  sub <- pool[, basal, drop = FALSE]
  pool[, basal] <- if (troph$deterministic) lottery_expected(sub, vacant) else
    lottery_draw(sub, as.integer(vacant))
  pool
}

#' the interference term of the functional responses, c_i N_i (sites x alive species), 0
#' without `interference`; with lineages of dispersal_lineages() (`group` of `troph`), N_i is
#' the abundance of the species of the lineage
#' @noRd
trophic_interference <- function(n, troph, alive) {
  if (is.null(troph$interference)) return(0 * n)
  lineage_total(n, troph$group[alive]) * rep(troph$interference[alive], each = nrow(n))
}

#' stops when the settings of `evolution` cannot go with those of `trophic`: `trait_attack`
#' needs `evolution`
#' @noRd
trophic_check_evolution <- function(evolution, trophic) {
  if (is.null(evolution)) {
    if (!is.null(trophic$trait_attack)) {
      stop("`trait_attack` of `trophic` needs `evolution`", call. = FALSE)
    }
    return(invisible(trophic))
  }
  check_evolution(evolution)
  invisible(trophic)
}

#' the trait-dependent rates of `trait_attack` in the order of the `species` of the engine:
#' which species have them (`has`), their functions, and, for each of the two multipliers
#' (columns `consumption` and `vulnerability`), the trait that it reads (`axis`: its number,
#' or NA while a name waits for trophic_trait_resolve(), with the names in `axis_name`) and
#' the limits of that trait (`lo`, `hi`). A species with one of the two functions has the
#' trait and the limits of that one in both columns
#' @noRd
trophic_trait_state <- function(trait_attack, species) {
  k_all <- length(species)
  parts <- c("consumption", "vulnerability")
  by_part <- function(x) matrix(x, k_all, 2, dimnames = list(NULL, parts))
  out <- list(has = species %in% names(trait_attack), lo = by_part(-Inf), hi = by_part(Inf),
              axis = by_part(1L), axis_name = by_part(NA_character_),
              consumption = vector("list", k_all), vulnerability = vector("list", k_all))
  for (sp in names(trait_attack)) {
    i <- match(sp, species)
    x <- trait_attack[[sp]]
    own <- intersect(names(x), parts)
    for (part in parts) {
      # a multiplier that the species does not have takes the settings of the one it has
      from <- if (part %in% own) part else own[1]
      rg <- if (is.list(x$range)) x$range[[from]] else x$range
      out$lo[i, part] <- rg[1]
      out$hi[i, part] <- rg[2]
      a <- x$trait[[from]]
      if (is.character(a)) {
        out$axis[i, part] <- NA_integer_
        out$axis_name[i, part] <- a
      } else if (!is.null(a)) {
        out$axis[i, part] <- as.integer(a)
      }
      if (part %in% own) out[[part]][[i]] <- x[[part]]
    }
  }
  out
}

#' the state of `trait_attack` (from trophic_trait_state()) with the traits that the
#' multipliers read resolved against the evolutionary state `ev` of the engine: names become
#' the numbers of the axes of the niche. Stops when a trait is not one of `evolution`, when
#' the two multipliers of a species read the same trait with different limits, and, with
#' `loci`, when the limits do not hold every genetic mean that the loci can give
#' @noRd
trophic_trait_resolve <- function(trait, ev, species) {
  q <- if (isTRUE(ev$mv)) ev$q else 1L
  axes <- if (isTRUE(ev$mv)) ev$axes else character(0)
  for (i in which(trait$has)) {
    named <- !is.na(trait$axis_name[i, ])
    trait$axis[i, named] <- match(trait$axis_name[i, named], axes)
    if (anyNA(trait$axis[i, ]) || any(trait$axis[i, ] > q)) {
      stop("`trait` of `", species[i], "` in `trait_attack` must be one of the traits of ",
           "`evolution`: ", if (q > 1) paste0(paste(axes, collapse = ", "), ", or ") else "",
           "a number from 1 to ", q, call. = FALSE)
    }
    if (trait$axis[i, 1] == trait$axis[i, 2] &&
          (trait$lo[i, 1] != trait$lo[i, 2] || trait$hi[i, 1] != trait$hi[i, 2])) {
      stop("`consumption` and `vulnerability` of `", species[i], "` in `trait_attack` read ",
           "the same trait: give them one `range`", call. = FALSE)
    }
    if (isTRUE(ev$loci_on)) {
      # the genetic mean cannot be kept inside `range` without distorting the frequencies
      top <- ev$loci$origin + 2 * ev$loci$effect * ev$loci$n
      if (trait$lo[i, 1] > ev$loci$origin + 1e-8 || trait$hi[i, 1] < top - 1e-8) {
        stop("with `loci`, `range` of `", species[i], "` in `trait_attack` must contain ",
             "every genetic mean that the loci can give, from `origin` (", ev$loci$origin,
             ") to `origin + 2 * effect * n` (", top, ")", call. = FALSE)
      }
    }
  }
  trait
}

#' the traits `x` (sites x alive species, or sites x alive species x traits) kept inside the
#' limits of `trait`; with several traits, only those that a multiplier reads; NA stays NA
#' @noRd
trophic_clamp <- function(x, trait, alive) {
  if (length(dim(x)) == 3) {
    for (i in which(trait$has[alive])) {
      sp <- alive[i]
      for (part in 1:2) {
        a <- trait$axis[sp, part]
        x[, i, a] <- pmin(pmax(x[, i, a], trait$lo[sp, part]), trait$hi[sp, part])
      }
    }
    return(x)
  }
  x[] <- pmin(pmax(x, rep(trait$lo[alive, 1], each = nrow(x))),
              rep(trait$hi[alive, 1], each = nrow(x)))
  x
}

#' the multipliers of the attack rates of each population from its traits `x` (sites x alive
#' species, or sites x alive species x traits, each multiplier then reading its own trait):
#' `consumption` and `vulnerability`, and their derivatives `d_consumption` and
#' `d_vulnerability` by central differences inside the limits of the trait
#' @noRd
trophic_trait_multipliers <- function(x, trait, alive) {
  several <- length(dim(x)) == 3
  one <- matrix(1, dim(x)[1], length(alive))
  out <- list(consumption = one, vulnerability = one, d_consumption = 0 * one,
              d_vulnerability = 0 * one)
  parts <- c("consumption", "vulnerability")
  slopes <- c("d_consumption", "d_vulnerability")
  for (i in which(trait$has[alive])) {
    sp <- alive[i]
    read <- NULL
    for (j in 1:2) {
      f <- trait[[parts[j]]][[sp]]
      if (!is.null(f)) {
        # the trait that this multiplier reads and its limits (column j of the settings);
        # computed once when the two multipliers read the same trait
        now <- c(trait$axis[sp, j], trait$lo[sp, j], trait$hi[sp, j])
        if (!identical(now, read)) {
          read <- now
          lo <- now[2]
          hi <- now[3]
          xi <- if (several) x[, i, now[1]] else x[, i]
          xi <- pmin(pmax(xi, lo), hi)
          h <- 1e-6 * (hi - lo)
          up <- pmin(xi + h, hi)
          down <- pmax(xi - h, lo)
        }
        out[[parts[j]]][, i] <- f(xi)
        out[[slopes[j]]][, i] <- (f(up) - f(down)) / (up - down)
      }
    }
  }
  out
}

#' trophic_lambda() with `evolution`: the expected abundances (`lambda`) and the selection
#' gradient of each population (`gradient`, the derivative of its per capita growth rate with
#' respect to the trait of an individual, 0 without `trait_attack`), from the phenotypes `x`
#' (sites x alive species, or sites x alive species x traits); see trophic_control(). With
#' links and `trait_attack`, also the two terms of the gradient, each on the trait that its
#' multiplier reads (`parts`: `consumption` and `vulnerability`, which sum to `gradient`), and
#' the trophic background that an individual meets (`field`), for trophic_class_rate()
#' @noRd
trophic_lambda_trait <- function(n, lam, troph, alive, x) {
  zero <- matrix(0, nrow(n), ncol(n))
  if (is.null(troph$trait)) {
    return(list(lambda = trophic_lambda(n, lam, troph, alive), gradient = zero))
  }
  h <- troph$handling[alive, alive, drop = FALSE]
  e <- troph$efficiency[alive, alive, drop = FALSE]
  cons <- troph$consumer[alive]
  dt <- troph$dt
  by_site <- length(dim(troph$attack)) == 3
  a <- if (by_site) troph$attack[alive, alive, , drop = FALSE] else
    troph$attack[alive, alive, drop = FALSE]
  if (!any(a > 0)) {
    return(list(lambda = trophic_unfed(n, lam, troph, alive), gradient = zero))
  }
  mult <- trophic_trait_multipliers(x, troph$trait, alive)
  # prey weighted by their vulnerability
  vn <- mult$vulnerability * n
  # per unit of the consumption multiplier: handling and intake of each consumer
  busy <- intake <- zero
  if (by_site) {
    for (s in seq_len(nrow(n))) {
      busy[s, ] <- c((a[, , s] * h) %*% vn[s, ])
      intake[s, ] <- c((a[, , s] * e) %*% vn[s, ])
    }
  } else {
    busy <- vn %*% t(a * h)
    intake <- vn %*% t(a * e)
  }
  # interference of conspecifics: it does not depend on the trait of the focal individual
  interf <- trophic_interference(n, troph, alive)
  denom <- 1 + mult$consumption * busy + interf
  hunters <- mult$consumption * n / denom
  # per unit of the vulnerability multiplier: per capita rate at which each prey is eaten
  pressure <- zero
  if (by_site) {
    for (s in seq_len(nrow(n))) pressure[s, ] <- c(crossprod(a[, , s], hunters[s, ]))
  } else {
    pressure <- hunters %*% a
  }
  gain <- mult$consumption * intake / denom
  eaten <- mult$vulnerability * pressure
  rate <- zero
  rate[, cons] <- gain[, cons] - trophic_mortality(troph, alive, cons, nrow(n))
  out <- lam
  out[, cons] <- n[, cons] * exp(rate[, cons] * dt)
  parts <- list(consumption = mult$d_consumption * intake * (1 + interf) / denom^2,
                vulnerability = -(mult$d_vulnerability * pressure))
  list(lambda = out * exp(-eaten * dt), gradient = parts$consumption + parts$vulnerability,
       parts = parts,
       field = list(intake = intake, busy = busy, interf = interf, pressure = pressure))
}

#' the trophic growth rate of an individual with traits `x` (sites x alive species, or sites
#' x alive species x traits) against the background `field` of trophic_lambda_trait(), which
#' the mean phenotypes of the populations set: `w`, its per capita rate of gain less that of
#' being eaten (the mortality, which does not depend on the trait, is left out), and the two
#' terms of its gradient with respect to the traits that the multipliers read (`consumption`
#' and `vulnerability`); at the mean phenotypes these are the `parts` of
#' trophic_lambda_trait()
#' @noRd
trophic_class_rate <- function(x, field, trait, alive) {
  mult <- trophic_trait_multipliers(x, trait, alive)
  denom <- 1 + mult$consumption * field$busy + field$interf
  list(w = mult$consumption * field$intake / denom - mult$vulnerability * field$pressure,
       consumption = mult$d_consumption * field$intake * (1 + field$interf) / denom^2,
       vulnerability = -(mult$d_vulnerability * field$pressure))
}

#' the two terms of a trophic selection gradient (`parts`: `consumption` and `vulnerability`,
#' sites x alive species) as a gradient on the `q` traits of `evolution` (sites x alive
#' species x traits), each term on the trait that its multiplier reads
#' @noRd
trophic_gradient_axes <- function(parts, trait, alive, q) {
  out <- array(0, c(dim(parts$consumption), q))
  for (i in which(trait$has[alive])) {
    for (part in c("consumption", "vulnerability")) {
      a <- trait$axis[alive[i], part]
      out[, i, a] <- out[, i, a] + parts[[part]][, i]
    }
  }
  out
}

#' the change of the genetic means by trophic selection in a step, with several traits
#' (Lande 1979): G times the gradient `beta` (sites x alive species x traits) times the
#' length of the step `dt`
#' @noRd
trophic_shift_mv <- function(ev, beta, alive, dt) {
  for (i in seq_along(alive)) {
    beta[, i, ] <- (matrix(beta[, i, ], dim(beta)[1]) %*% ev$G[[alive[i]]]) * dt
  }
  beta
}

#' trophic selection with several traits in a step, for mv_select(): the change of the
#' genetic means of every population (`extra`, sites x alive species x traits) and, with
#' `classes` (immigrant_selection = "two_class", from mv_classes()), the change (`shift`) and
#' the log of the trophic fitness (`logw`, sites x alive species) of residents (`res`) and
#' immigrants (`imm`), each with its own traits against the background `fed$field`
#' @noRd
trophic_select_mv <- function(ev, fed, troph, alive, e, classes = NULL) {
  shift <- function(parts) {
    trophic_shift_mv(ev, trophic_gradient_axes(parts, troph$trait, alive, ev$q), alive,
                     troph$dt)
  }
  of_class <- function(z) {
    rate <- trophic_class_rate(mv_phenotype(ev, z, e, alive), fed$field, troph$trait, alive)
    list(logw = rate$w * troph$dt, shift = shift(rate))
  }
  list(extra = shift(fed$parts),
       classes = if (!is.null(classes)) list(res = of_class(classes$res),
                                             imm = of_class(classes$imm)))
}

#' the change of the genetic means by selection in a step with `trophic` and one trait: every
#' population follows the gradient of its trophic growth rate (`gradient`) with genetic
#' variance `g`, on top of the response to the environment (`shift`, sites x alive species),
#' which is 0 for consumers (selection_width())
#' @noRd
trophic_selection <- function(shift, g, gradient, troph) {
  shift + g * gradient * troph$dt
}
