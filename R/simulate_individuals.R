#' Individual-based metacommunity with evolution
#'
#' Simulates a metacommunity in which every individual is followed: it lives in a microsite of
#' a site, belongs to a species and carries a breeding value for the niche optimum and the
#' phenotype that selection sees. Competition is for the microsites of a site, shared by all
#' species. It is the individual-based counterpart of [simulate_metacommunity()], which
#' follows the abundance and the mean of each population: here drift, founder effects, the
#' loss of genetic variance and the removal of maladapted immigrants one by one arise from the
#' fate of the individuals rather than from equations for the mean. The output has the class
#' `mc_sim`, so that the functions for simulations of [simulate_metacommunity()] apply.
#'
#' The breeding value \eqn{a}{a} of an individual is inherited (see the section Inheritance)
#' and its phenotype is \eqn{z = a + b (e - E_0) + \epsilon}{z = a + b (e - E0) + eps}, with
#' \eqn{\epsilon \sim N(0, V_E)}{eps ~ N(0, VE)} drawn once, when the individual takes its
#' microsite (`env_var` of `evolution`), and a plastic part that is zero by default (see the
#' section Plasticity). The fitness of a phenotype in the environment
#' \eqn{E}{E} is the Gaussian response of [growth_rates()],
#' \deqn{f(z, E) = \exp\left(-\frac{(z - E)^2}{2 \sigma^2}\right),}{f(z, E) = exp(-(z - E)^2 /
#' (2 sigma^2)),}
#' with the niche breadth \eqn{\sigma}{sigma} of the species in `traits`, or the width
#' \eqn{\omega}{omega} given as `omega` in [individual_control()], which then replaces `sigma`
#' in the `traits` of the output so that [maladaptation()] and [trait_change()] read the same
#' width. Two life cycles are available, chosen by `selection` in [individual_control()].
#'
#' @section Selection on survival (the default):
#' The demography of the model of Leibold et al. (2019), with overlapping generations. At each
#' time step, in this order:
#'
#' 1. **Disturbance.** Each site loses all its individuals with probability `disturbance`.
#' 2. **Survival.** Each individual survives with probability \eqn{(1 - d) f(z, e)}{(1 - d)
#'    f(z, e)}, where \eqn{d}{d} is `mortality` and \eqn{e}{e} the environment of its own
#'    microsite: that of the site plus a deviation drawn once, at the start, from
#'    \eqn{N(0, s^2)}{N(0, s^2)} with \eqn{s}{s} the `microsite_sd`. In an environment that
#'    is constant in time, the phenotype and the microsite of an individual do not change, so
#'    neither does its survival probability; with `env_time`, the environment of a microsite
#'    is that of its site at the step plus its deviation, and the survival probability of
#'    every individual is computed again at each step.
#' 3. **Births.** With \eqn{N_j}{N_j} survivors of all species in site \eqn{j}{j}, each of them
#'    contributes \eqn{1 - N_j / K}{1 - N_j / K} (0 when \eqn{N_j \ge K}{N_j >= K}), where
#'    \eqn{K}{K} is `capacity`. The offspring assigned to site \eqn{p}{p} number
#'    \deqn{x_p = b \sum_j N_j \left(1 - \frac{N_j}{K}\right) P(j \to p),}{x_p = b sum_j N_j
#'    (1 - N_j / K) P(j -> p),}
#'    with \eqn{b}{b} the `birth` rate, \eqn{P(p \to p) = 1 - m}{P(p -> p) = 1 - m} and
#'    \eqn{P(j \to p) = m k_{jp}}{P(j -> p) = m k_jp} for the other sites, where \eqn{m}{m} is
#'    `dispersal` and \eqn{k_{jp}}{k_jp} the kernel of the landscape (`landscape$dispersal`:
#'    the probability that an emigrant from \eqn{j}{j} reaches \eqn{p}{p}; uniform on spatially
#'    implicit landscapes). \eqn{x_p}{x_p} is rounded to the nearest whole number, and a value
#'    below 1 becomes 1 with that probability. With `capacity = Inf` the contribution of each
#'    survivor is 1: a constant birth rate, as in Urban and De Meester (2009), and the
#'    microsites alone limit a site.
#' 4. **Settlement.** The offspring of a site take empty microsites drawn at random, up to the
#'    number of empty microsites (`microsites` minus the survivors), and the others are lost.
#'    The mother of each offspring is drawn in two steps: the site \eqn{j}{j} with probability
#'    proportional to \eqn{N_j (1 - N_j / K) P(j \to p)}{N_j (1 - N_j / K) P(j -> p)}, then one
#'    of its survivors, of any species, with equal probabilities. The offspring has the species
#'    of its mother. With sexual inheritance, the father is drawn with equal probabilities
#'    among the survivors of the species of the mother in her site, the mother included.
#'    Recruits do not reproduce in the step in which they are born.
#'
#' With one `dispersal` per species, or with `pool_from`, \eqn{P(j \to p)}{P(j -> p)} is that
#' of each species: the sum of step 3 runs over the survivors of each species in each site,
#' with \eqn{m}{m} of that species, and the mother is drawn first by the site and species
#' (with probability proportional to its term in the sum), then with equal probabilities among
#' those survivors. A site that `pool_from` has not yet opened to a species is not a
#' destination for it: \eqn{P(j \to p) = 0}{P(j -> p) = 0} there, and that share is added to
#' \eqn{P(j \to j)}{P(j -> j)}, so that the offspring that would go there stay in the site of
#' their mother. With one `dispersal` and no `pool_from` the two ways of drawing the mother
#' have the same distribution; the first is kept so that a seed gives the same run as before.
#'
#' Fecundity does not depend on the phenotype: selection acts through survival alone, at every
#' step of the life of an individual. A generation lasts about \eqn{1 / d}{1 / d} steps.
#' Because births fall as a site fills, a site near its equilibrium exports few offspring: the
#' immigrants that recruit per generation are far fewer than \eqn{b K m / d}{b K m / d}, the
#' value for sites far below `capacity`. On a torus ([landscape_grid()] with `torus = TRUE`),
#' where the kernel is symmetric, every site draws the share \eqn{m}{m} of its parental weights
#' from the other sites, as in the model of Leibold et al. (2019); elsewhere the kernel is
#' normalised by source, as in the rest of the package, and sites at the edge receive less.
#'
#' @section Selection on fecundity:
#' With `selection = "fecundity"`, generations do not overlap and recruitment is a lottery, as
#' in `recruitment = "lottery"` of [simulate_metacommunity()] with `mortality = 1`. At each
#' time step, which is one generation (with `recruitment = "lottery"` of
#' [individual_control()], the default):
#'
#' 1. **Reproduction.** Each individual leaves a Poisson number of offspring with mean
#'    \eqn{r_{max} f(z, E)}{r_max f(z, E)}, with \eqn{r_{max}}{r_max} of its species in `traits`
#'    and \eqn{E}{E} the environment of its site at that step.
#' 2. **Dispersal.** Each offspring leaves its site with probability `dispersal` (that of its
#'    species when one per species is given) and reaches another one drawn from the kernel of
#'    the landscape; one drawn to a site that `pool_from` has not yet opened to its species
#'    stays in the site of its mother.
#' 3. **Lottery.** In each site, the `microsites` are filled by a draw without replacement
#'    among the offspring present, local and immigrant; if they are fewer than the microsites,
#'    all recruit. All adults die.
#' 4. **Disturbance.** Each site loses all its recruits with probability `disturbance`.
#'
#' The mother of an offspring is the individual that produced it. With sexual inheritance, the
#' father is drawn among the adults of the species of the mother in her site, before
#' dispersal, with probability proportional to the fitness of their phenotypes, so that
#' selection acts equally through both parents; the mother can be drawn. `capacity`, `birth`,
#' `mortality` and `microsite_sd` of [individual_control()] are not used. Without genetic or
#' environmental variance, this is the lottery of the population engine, with which it agrees
#' in distribution (a test of the package).
#'
#' **Viability selection at recruitment.** In the life cycle above selection acts on the
#' fecundity of the adults, so that the recruits of a generation, which are the individuals of
#' a snapshot and of [sample_individuals()], have not been selected themselves: the variance
#' of their phenotypes is the one before selection. With `recruitment = "viability"` in
#' [individual_control()], selection acts on the survival of the offspring instead, with the
#' same fitness function:
#'
#' 1. **Reproduction.** Each individual leaves a Poisson number of offspring with mean
#'    \eqn{r_{max}}{r_max}, whatever its phenotype.
#' 2. **Dispersal.** As above.
#' 3. **Viability.** Each offspring develops in the site \eqn{j}{j} it reached: it gets its
#'    breeding value (and its genotype, with `loci`), its environmental deviation and, with
#'    plasticity, the plastic part of that site at that step, and survives with probability
#'    \eqn{f(z, E_j)}{f(z, E_j)}, independently of the others.
#' 4. **Lottery.** In each site, the `microsites` are filled by a draw without replacement,
#'    with equal probabilities, among the survivors; if they are fewer than the microsites,
#'    all recruit. All adults die. The recruits keep the phenotype with which they survived.
#' 5. **Disturbance.** As above.
#'
#' With sexual inheritance, the father is drawn with equal probabilities among the adults of
#' the species of the mother in her site, the mother included, since fecundity does not
#' depend on the phenotype. The founders are not selected; the individuals recorded from step
#' 1 on are survivors. Over a generation, selection is the same Gaussian function as in the
#' lottery, moved from the parents to their offspring, so that the equilibrium of the genetic
#' variance under stabilizing selection is that of the lottery (Bulmer 1971), while the
#' phenotypic variance of the individuals recorded is the one after selection: with a
#' variance \eqn{P}{P} among the offspring and a width \eqn{\omega}{omega}, about
#' \eqn{P \omega^2 / (P + \omega^2)}{P omega^2 / (P + omega^2)}. With `env_time`, an
#' offspring is selected in the environment of the step in which it recruits, where in the
#' lottery it is selected, as an adult, in that of the next step.
#'
#' Survival followed by a lottery with equal probabilities is used, rather than a lottery
#' weighted by \eqn{f}{f}, because a weighted draw without replacement of the recruits among
#' the offspring gives the distribution weighted by \eqn{f}{f} only when the recruits are a
#' small share of the offspring, and weaker selection otherwise: the strength of selection
#' would depend on `r_max` and on the number of microsites. Since survival is independent of
#' the lottery, the recruits are here distributed as the offspring weighted by \eqn{f}{f}
#' whatever that share. Selection is hard, as selection on fecundity is: an adult expects
#' \eqn{r_{max}}{r_max} times the mean fitness of its offspring in survivors, and a site in
#' which few offspring survive is not filled. In the snapshots, `offspring` is then the
#' Poisson number of offspring of an individual and `recruits` those that survive and win a
#' microsite. Since survival does not depend on the order of the offspring, the offspring of
#' a site are made in a uniformly random order, in batches, until its microsites are full:
#' this is the same lottery among all the survivors, and spares making offspring that could
#' not recruit. A site that is not filled makes all its offspring, so that a run takes longer
#' than with the lottery when few offspring survive.
#'
#' **Soft viability selection.** With `recruitment = "soft_viability"`, reproduction,
#' dispersal and the development of the offspring are those of `"viability"`, but no
#' offspring dies before the lottery: the `microsites` of a site are filled by a draw
#' without replacement among all the offspring that reached it, each draw taking one of
#' those left with probability proportional to its fitness \eqn{f(z, E_j)}{f(z, E_j)}. A
#' site therefore recruits the smaller of its number of offspring and its microsites,
#' whatever their phenotypes, and selection only changes who recruits: selection is soft,
#' and a maladapted site stays full. This is the weighted lottery set aside above: the
#' recruits are distributed as the offspring weighted by \eqn{f}{f} when there are many
#' offspring for each microsite, and selection weakens as that number falls, down to none
#' when all the offspring recruit, so that its strength depends on `r_max` and on the
#' microsites. All the offspring are made, in one draw of ranks: an offspring with fitness
#' \eqn{f}{f} has the key \eqn{X / f}{X / f}, with \eqn{X}{X} a standard exponential
#' deviate, and the offspring with the smallest keys of a site recruit, which is that
#' weighted draw without replacement (Efraimidis & Spirakis 2006). An offspring whose
#' fitness is 0 (a phenotype so far from the optimum that \eqn{f}{f} underflows) recruits
#' only when the offspring of positive fitness do not fill the site, those of fitness 0
#' being then taken with equal probabilities, so that the count of recruits holds. The
#' fathers, the snapshots and the factors by site and step are those of `"viability"`; in
#' the snapshots, `recruits` are the offspring of an individual that were drawn for a
#' microsite.
#'
#' @section Stage kernels and survival after recruitment:
#' With `selection = "fecundity"`, three settings add stages to the life cycle above, so that
#' it can be that of organisms whose adults and offspring move in different ways, such as
#' the stream insects of Durães et al. (2016), in which adults fly along the channel,
#' lay a fixed number of eggs and die, the larvae drift, compete for the microsites of the
#' patch they reach, and the recruits then pass an environmental filter and a mortality that
#' does not depend on the species.
#'
#' **Stage kernels.** `stage_kernels` is a list with the matrices `adult`, `offspring` or
#' both, of sites x sites, in which row \eqn{i}{i} holds the probabilities that an individual
#' of site \eqn{i}{i} goes to each site. Unlike the kernel of the landscape, whose diagonal
#' is zero, the diagonal is the probability of staying, so that an asymmetric kernel that
#' includes the site of origin can be given as it is.
#'
#' * `adult`: at the start of each step, before reproduction, every adult draws its site
#'   from the row of the site it is in. It reproduces there: its fecundity (with
#'   `recruitment = "lottery"`) follows its phenotype in the environment of the site it
#'   reached, all its offspring start from that site, which is their `natal_site`, and with
#'   sexual inheritance mating follows the move, the father being drawn among the adults of
#'   the species that are in that site after the move. An adult keeps the environmental
#'   deviation, the plastic part and the canalization with which it developed; with
#'   `plasticity = "labile"` the last two follow the site it reached. Adults are not limited by
#'   the `microsites`, which limit the recruits only, so that a site can hold more adults
#'   than microsites between the move and reproduction. The site of an individual in a
#'   snapshot is the one in which it recruited, before this move.
#' * `offspring`: every offspring draws its site from the row of the site of its mother,
#'   in place of step 2 above: `dispersal` and the kernel of the landscape are then not
#'   used for the offspring. The `immigrants` of `demography` are still the recruits whose
#'   mother reproduced in another site.
#'
#' As with `dispersal`, an individual drawn to a site that `pool_from` has not yet opened
#' to its species stays where it is. With `adult`, `demography` has the column
#' `adults_moved`, the adults that changed site.
#'
#' **Fixed fecundity.** With `fecundity_draw = "fixed"` in [individual_control()], an adult
#' with an expected number of offspring \eqn{w}{w} leaves the whole part of \eqn{w}{w},
#' plus one with probability equal to its fractional part, in place of a Poisson number.
#' With `recruitment = "viability"` or `"soft_viability"`, \eqn{w}{w} is `r_max`, so that a
#' whole `r_max` gives every adult exactly that number of offspring. With
#' `recruitment = "lottery"`, \eqn{w = r_{max} f(z, E)}{w = r_max f(z, E)} is seldom whole,
#' and the rule keeps its mean with the least variance that whole numbers allow.
#'
#' **Survival after recruitment.** With `recruit_survival = TRUE` or `recruit_mortality`
#' above 0 in [individual_control()], once the microsites of a site are filled each recruit
#' survives, independently of the others, with probability
#' \eqn{f(z, E_j) (1 - K)}{f(z, E_j) (1 - K)}, with \eqn{f(z, E_j)}{f(z, E_j)} the fitness
#' of its phenotype in its site at that step (1 without `recruit_survival`) and
#' \eqn{K}{K} the `recruit_mortality`. The two are one draw, so that neither comes first.
#' The microsites of those that die stay empty until the next step (hard selection after
#' recruitment) and the survivors are the adults of the next step. This comes after the
#' lottery and before disturbance, with any `recruitment`: after `"soft_viability"` it is
#' the competition for space weighted by fitness followed by the environmental filter of
#' Durães et al. (2016); after `"lottery"` selection acts on the fecundity of the
#' parents and on the survival of their offspring; after `"viability"` an offspring is
#' selected twice with the same function. With genetic variance this survival is viability
#' selection on the recruits, so that the individuals recorded have been selected in their
#' own generation, as with `recruitment = "viability"`. In `demography`, `recruits` and
#' `immigrants` then count the survivors, and the column `recruit_deaths` those that won a
#' microsite and died; in the snapshots, `recruits` are the offspring of an individual
#' that won a microsite and survived.
#'
#' The cycle of Durães et al. (2016) is `stage_kernels` with both kernels,
#' `inheritance = "clonal"`, `fecundity_draw = "fixed"` with `r_max` = 10,
#' `recruitment = "soft_viability"`, `recruit_survival = TRUE` and their \eqn{K}{K} as
#' `recruit_mortality`, without genetic or environmental variance, and
#' `microsite_draw = "with_replacement"`. Their microsites are filled by a multinomial draw
#' with the probabilities \eqn{f n / \sum f n}{f n / sum(f n)} of the species, which is
#' an independent draw for each microsite among the offspring that arrived, weighted by
#' \eqn{f}{f}; a site with no more offspring than microsites keeps them all. The default
#' draw without replacement gives each offspring at most one microsite, which spreads the
#' recruits more evenly among species when there are few offspring for each microsite (with
#' about two per microsite, local richness rose by up to a third of a species in the
#' comparison with their code). With genetic variance, an offspring drawn more than once
#' leaves identical recruits.
#'
#' With `selection = "survival"` these settings stop: its life cycle has no separate
#' stages.
#'
#' @section Inheritance:
#' The genetic settings come from [evolution_control()]. Without `loci`, the model is
#' infinitesimal: founders have the optimum of their species plus a deviation from
#' \eqn{N(0, G)}{N(0, G)}, with \eqn{G}{G} the `genetic_var`. With `inheritance = "sexual"` in
#' [individual_control()], an offspring has the mean of the breeding values of its parents
#' plus a segregation deviation from \eqn{N(0, G / 2)}{N(0, G / 2)}, of constant variance
#' (Bulmer 1971); with `"clonal"`, it has the breeding value of its mother. With
#' `mutation_var`, a deviation from \eqn{N(0, V_m)}{N(0, Vm)} is added to every offspring. With
#' \eqn{G = 0}{G = 0} and no mutation, every individual keeps the optimum of its species and
#' there is no evolution.
#'
#' With `loci`, each individual carries `n` diploid loci with two alleles and its breeding
#' value is `origin` plus `effect` times its number of copies of allele 1. Founders have
#' genotypes drawn from the allele frequencies that give the optimum of their species (the
#' first loci fixed for allele 1, as in [evolution_control()]), so that they have no variance
#' when the optimum is a whole number of alleles. Each parent passes one of its two copies of
#' each locus, independently among loci (free recombination), and each copy passed changes
#' into the other allele with probability `mutation`. With `frequency` in `loci`, each of the
#' `2 * n` genes of a founder is allele 1 with that probability instead, independently among
#' genes and founders (standing variation), and the optima in `traits` are not used for the
#' genotypes of the founders.
#'
#' With `loci` and clonal inheritance, an offspring copies the whole genotype of its mother,
#' and each of its `2 * n` genes changes into the other allele with probability `mutation`.
#' `mutation` may be one value or one per species: a species with `mutation` 0 and founders
#' without variation does not evolve next to one that does.
#' Without segregation, `n` diploid loci copied in this way are exactly `2 * n` haploid loci:
#' the 20 haploid loci of the asexual species of Urban and De Meester (2009), whose phenotype
#' is the mean of the alleles and whose environment runs from 0 to 1, are
#' `loci = list(n = 10, effect = 5, mutation = 1e-4)` on a scale of 0 to 100 (each allele 1
#' adds 100 / 20 = 5). In the output, the `allele_frequency` of locus \eqn{l}{l} is then the mean
#' of the frequencies of the haploid loci \eqn{l}{l} and \eqn{l + n}{l + n}.
#'
#' The other settings of [evolution_control()] describe the dynamics of population means and
#' have no place here: `ne_ratio`, `steps_per_generation`, `founder`, `immigrant_selection`
#' and `variance_selection` must keep their defaults; the function stops otherwise. Drift,
#' founder effects, the loss of variance to selection and the selection of immigrants follow
#' from the individuals.
#'
#' @section Environment in time:
#' By default the environment of each site is that of the `landscape`, constant in time. As
#' in [simulate_metacommunity()], `env_time` gives it at every step, as a matrix of sites x
#' steps, and `env` gives the environment of the sites in place of that of the landscape, with
#' one column per axis of the niche. With `env_time`, the environment of step 1 is its first
#' column. In the output, `environment`, `environment_history` and `since_change` of
#' `evolution` follow the environment of each step.
#'
#' @section Selection, environmental variance and microsites by site and step:
#' By default the width of the fitness function, the environmental variance and the number
#' of microsites are the same in every site and step. Three settings let them depend on the
#' habitat, each as a matrix with one row per site and at least `n_steps` columns, as
#' `env_time` and `disturbance`.
#'
#' `omega_scale` multiplies the width of the fitness function: at site \eqn{j}{j} and step
#' \eqn{t}{t} the width is \eqn{\sigma s_{jt}}{sigma s_jt}, with \eqn{\sigma}{sigma} of the
#' species (or `omega` of [individual_control()]). With several traits, one matrix applies
#' to every axis, and a list with one matrix per axis, named with the axes (or an array of
#' sites x steps x axes), gives each axis its factors; with [niche_correlation()], the
#' factors multiply the breadths \eqn{D}{D} of \eqn{\Omega = D R D}{Omega = D R D}. An axis
#' with `sigma = Inf` stays without selection whatever its factor. The factor is that of the
#' site and step in which the fitness is evaluated: the survival of a step with selection on
#' survival, the fecundity of the adults of a step with the lottery, and the survival of the
#' offspring in the site they reached with `recruitment = "viability"` (their weight in
#' the draw for the microsites with `"soft_viability"`). A constant factor
#' \eqn{s}{s} gives the run of `sigma` times \eqn{s}{s} in `traits`, to the last bit. The
#' `traits` of the output keep `sigma` as given, so that [maladaptation()] and
#' [trait_change()] do not read the factors.
#'
#' `env_var_scale` multiplies the standard deviation of the environmental deviation
#' \eqn{\epsilon}{eps}: an individual that settles in site \eqn{j}{j} at step \eqn{t}{t} has
#' \eqn{\epsilon \sim N(0, s_{jt}^2 V_E)}{eps ~ N(0, s_jt^2 VE)} (with several traits, the
#' whole matrix \eqn{E}{E} is multiplied by \eqn{s_{jt}^2}{s_jt^2}). The deviation is drawn
#' once, with the factor of the site and step of settlement, and kept for life: the
#' microsite an offspring takes with selection on survival, the site in which it recruits
#' with selection on fecundity (with `recruitment = "viability"` or `"soft_viability"`, the
#' site in which it develops, before it is selected). The founders have the factors of step 1. The random
#' draws are those of the run without the factors: with the same seed and no selection, the
#' breeding values are the same.
#'
#' `microsites` of [individual_control()] takes one number, one per site, or a matrix of
#' sites x steps. With selection on fecundity, the lottery of step \eqn{t}{t} fills the
#' microsites of each site at that step. With selection on survival, the microsites of a
#' step are those open to settlement in it; when those of a site fall below the number of
#' its residents, the residents in excess are removed at the start of the step, before
#' disturbance and survival, drawn at random whatever their phenotype, and counted in the
#' `deaths` of `demography`. The microsites that close are then empty ones, drawn at random,
#' and those that open when the number rises again are drawn among the closed ones, each
#' with the environment it had (`microsite_sd`). `capacity`, at which births stop, is given
#' in the same three ways, as numbers greater than 0: the contribution of the survivors of
#' site \eqn{j}{j} to the births of a step is \eqn{1 - N_j / K}{1 - N_j / K} with the
#' capacity of that site at that step. A capacity by site or step is kept in `capacity` of
#' the output. `initial` is checked against the microsites of step 1.
#'
#' @section Plasticity:
#' With `plasticity` in [evolution_control()], the phenotype has a plastic part
#' \eqn{b (e - E_0)}{b (e - E0)}: a linear reaction norm with slope \eqn{b}{b} (one value or
#' one per species) around the reference environment \eqn{E_0}{E0}, the mean environment of
#' the sites at the first step, as in the population engine. The environment \eqn{e}{e} is
#' that of the microsite of the individual with selection on survival (the microsite
#' deviations included) and that of its site with selection on fecundity. `plasticity` in
#' [individual_control()] sets when it acts:
#'
#' * `"developmental"` (the default): \eqn{e}{e} is the environment at the step in which the
#'   individual settles (the first step for the founders), and its plastic part is fixed for
#'   life. After a change of the environment, the individuals that were already there keep
#'   the phenotype of the environment in which they developed. With selection on fecundity,
#'   a recruit develops in the environment of the step of its lottery and reproduces in that
#'   of the next step; with `recruitment = "viability"`, it survives or not with the
#'   phenotype of that development, which with `"soft_viability"` gives its weight in the
#'   draw for the microsites.
#' * `"labile"`: the plastic part is computed again at each step from the environment of that
#'   step, as in the population engine, where the plastic response is immediate and
#'   reversible.
#' * `"natal"`: the plastic part is set when the individual is born, before dispersal, from
#'   the environment of its mother at that step, and is fixed for life, as in organisms
#'   whose larvae develop in the natal site and disperse as juveniles: \eqn{e}{e} is the
#'   environment of the site of the mother at the step of reproduction with selection on
#'   fecundity, and that of the microsite of the mother at the step of the birth with
#'   selection on survival. An immigrant then carries the plastic phenotype of its origin.
#'   With `recruitment = "viability"` or `"soft_viability"`, an offspring is selected in
#'   the site it reached with the plastic part of its natal site. The founders have the plastic part of their own
#'   site (microsite) at the first step, as with `"developmental"`. No random draw is added
#'   or moved: for a seed, the run differs from that of `"developmental"` only through the
#'   plastic parts of the immigrants (with selection on survival, also through the
#'   differences among the microsites of a site), and the two are the same run without
#'   dispersal and with `microsite_sd = 0`.
#'
#' The plastic part is not inherited. In an environment constant in time `"developmental"`
#' and `"labile"` give the same run. With `"developmental"` and `"labile"`, migration does
#' not dilute the plastic divergence among sites, since an immigrant takes the plastic part
#' of the site in which it settles. With `"natal"` it is diluted by the share of immigrants
#' among the recruits of the last generation, without accumulating, since each generation
#' develops anew in its natal site: with a share \eqn{m}{m} of immigrants from a site of
#' environment \eqn{e_2}{e2}, the mean plastic part in a site of environment \eqn{e_1}{e1}
#' is \eqn{(1 - m) b (e_1 - E_0) + m b (e_2 - E_0)}{(1 - m) b (e1 - E0) + m b (e2 - E0)}.
#' Statistics that read the plastic divergence among sites, such as the interaction between
#' connectivity and environment, therefore differ between the settings.
#'
#' In the output, `genetic`, `plastic` and `phenotype` of `evolution` are
#' the means of the breeding values, of the plastic parts and of the phenotypes of the
#' individuals of each population, and `plastic_history` keeps the mean plastic part at the
#' recorded steps, which [maladaptation()] and [trait_change()] read.
#'
#' @section Canalization:
#' Plasticity moves the mean phenotype of a site but leaves the variation that is expressed
#' as it is. With `canalization`, development is buffered: the phenotype of an individual
#' that develops in site \eqn{j}{j} at step \eqn{t}{t} is pulled towards the target
#' \eqn{\theta_{jt}}{theta_jt}, the environment of the site on that axis (the optimum of the
#' fitness function there),
#' \deqn{z = \theta_{jt} + (1 - \kappa_{jt}) (a + b (e - E_0) + \epsilon -
#' \theta_{jt}),}{z = theta_jt + (1 - kappa_jt) (a + b (e - E0) + eps - theta_jt),}
#' with \eqn{\kappa_{jt}}{kappa_jt} from 0 (none, the model without it) to less than 1,
#' given by site and step as `omega_scale` is. This \eqn{z}{z} is the phenotype that
#' selection sees in every life cycle (survival, fecundity and the weights of the fathers,
#' viability of the offspring) and the one recorded in the snapshots and in `phenotype` of
#' `evolution`. The deviations from the target, genetic and environmental, shrink by
#' \eqn{1 - \kappa}{1 - kappa}: the phenotypic variance expressed within a site is
#' \eqn{(1 - \kappa)^2 (V_A + V_E)}{(1 - kappa)^2 (VA + VE)}, and a displacement of the mean
#' from the target shrinks by the same factor. The breeding value is not changed, so that
#' the response to selection falls because less genetic variance is expressed: for
#' individuals canalized towards their mean breeding value and then selected by a Gaussian
#' fitness of width \eqn{\omega}{omega} whose optimum is at a distance \eqn{D}{D} from it,
#' the mean breeding value changes by \eqn{(1 - \kappa) G D / (\omega^2 + (1 - \kappa)^2
#' P)}{(1 - kappa) G D / (omega^2 + (1 - kappa)^2 P)} in a generation, with \eqn{P = G +
#' V_E}{P = G + VE}.
#'
#' The site and step \eqn{j, t}{j, t} are those of development, which follow `plasticity`
#' of [individual_control()], and the target and \eqn{\kappa}{kappa} are then kept for
#' life except with `"labile"`: with `"developmental"`, and without plasticity, the site in
#' which the individual settles at the step in which it settles (the first step for the
#' founders; with `recruitment = "viability"` or `"soft_viability"`, the site the offspring
#' reached, where it is selected with that phenotype); with `"natal"`, the site of its mother at the step of its
#' birth; with `"labile"`, its site at each step, so that the phenotype follows the
#' environment and \eqn{\kappa}{kappa} of the step. With selection on survival the target
#' is the environment of the site, without the deviation of the microsite
#' (`microsite_sd`), which the plastic part does follow. After a change of the environment,
#' an individual canalized during development keeps the target of the environment in which
#' it developed, which is then not the optimum.
#'
#' With several traits, one matrix applies to every axis, and a list with one matrix per
#' axis, named with the axes (or an array of sites x steps x axes), gives each axis its
#' \eqn{\kappa}{kappa}; each trait is pulled towards the environment of its axis. No random
#' draw is added or moved: with the same seed and no selection, the breeding values are
#' those of the run without `canalization`, and a matrix of zeros gives that run to the
#' last bit. In the snapshots, `plastic` remains the plastic part \eqn{b (e - E_0)}{b (e -
#' E0)} before canalization, as do `plastic` and `plastic_history` of `evolution`.
#'
#' The functions that read the means of the populations see the canalization as a
#' non-heritable part of the phenotype, next to the plastic part. Without the environmental
#' deviation, the canalized phenotype of an individual is its breeding value, plus its
#' plastic part, plus the canalization offset \eqn{\kappa (\theta - a - b (e -
#' E_0))}{kappa (theta - a - b (e - E0))}, with \eqn{\kappa}{kappa} and
#' \eqn{\theta}{theta} those of the site and step in which it developed. `canalized` of
#' `evolution` is the mean of this offset over the individuals of each population, so that
#' the mean genetic value plus the mean plastic part plus `canalized` is the mean of
#' \eqn{(1 - \kappa) (a + b (e - E_0)) + \kappa \theta}{(1 - kappa) (a + b (e - E0)) +
#' kappa theta}, and `canalized_keep2` is the mean of \eqn{(1 - \kappa)^2}{(1 - kappa)^2},
#' the share of the variance around the mean that is expressed. [maladaptation()] takes the
#' phenotype as the sum of the three parts and its phenotypic variance times
#' `canalized_keep2`; [trait_change()] counts the offset in its plastic (non-heritable)
#' part; and [sample_individuals()] from the means of the populations draws the individuals
#' around the canalized mean with the expressed variance. With several traits the offset
#' and the share are those of each axis, and the covariance between two traits is
#' multiplied by the square root of the product of their shares. The share is exact for
#' the variance among individuals with the same \eqn{\kappa}{kappa} and target; in a
#' population whose individuals developed in different sites or steps, the variance of the
#' offsets among them is not counted. The individual phenotypes, with their environmental
#' deviations, are in the snapshots (`source = "snapshot"` of [sample_individuals()]) and
#' their mean in `phenotype` of `evolution`.
#'
#' @section Several traits:
#' With a niche of several axes (a list of `traits`, one per axis, and an `env` with one
#' column per axis, as in [simulate_metacommunity()]), every individual has one trait per
#' axis: its optimum on that axis. `genetic_var` and `env_var` of [evolution_control()] are
#' then covariance matrices \eqn{G}{G} and \eqn{E}{E} (or one per species), which need not
#' be proportional, and `plasticity` takes one value, one per trait or a matrix of species x
#' traits. The fitness of a vector of phenotypes \eqn{z}{z} in the environment \eqn{e}{e} is
#' the multivariate Gaussian
#' \deqn{f(z, e) = \exp\left(-\frac{1}{2} d^\top \Omega^{-1} d\right), \quad d = z - e,}{f(z,
#' e) = exp(-d' Omega^-1 d / 2), d = z - e,}
#' over the axes with a finite niche breadth, with \eqn{\Omega}{Omega} the diagonal matrix
#' of the squared niche breadths or, with [niche_correlation()],
#' \eqn{\Omega = D R D}{Omega = D R D} as in [evolution_control()]. An axis with
#' `sigma = Inf` exerts no selection: its trait changes by drift and through its genetic
#' covariance with the selected traits. With selection on fecundity, \eqn{r_{max}}{r_max} is
#' the product over the axes. Founders have the optima of their species plus a deviation
#' from \eqn{N(0, G)}{N(0, G)}; with sexual inheritance an offspring has the midparent values
#' plus a segregation deviation from \eqn{N(0, G / 2)}{N(0, G / 2)}, and with clonal
#' inheritance the values of its mother. The environmental deviation of the phenotype is
#' from \eqn{N(0, E)}{N(0, E)}. `mutation_var` is not available with several traits, and
#' neither is `omega` of [individual_control()]: the widths are the `sigma` of each axis.
#' `microsite_sd` applies to every axis, with independent deviations. `env_time` is a list
#' with one matrix (sites x steps) per axis, or an array of sites x steps x axes.
#'
#' With `loci`, `effect` is a matrix of loci x traits, the effect of one copy of allele 1 of
#' each locus on each trait, of any sign (pleiotropy). The founders are drawn from
#' `frequency`, which is needed, and the origin of each species is set so that the expected
#' breeding values of its founders are its optima on every axis (`origin` of `loci` is not
#' used). The breeding values are the origin plus the effects of the copies of allele 1, so
#' that under Hardy-Weinberg proportions and linkage equilibrium \eqn{G = 2 \sum_l p_l (1 -
#' p_l) e_l e_l^\top}{G = 2 sum_l p_l (1 - p_l) e_l e_l'}, with \eqn{e_l}{e_l} the row of
#' `effect` of locus \eqn{l}{l}; recombination and mutation are as with one trait.
#'
#' The `evolution` of the output is then as that of [simulate_metacommunity()] with several
#' traits: `genetic`, `plastic` and `phenotype` are arrays of sites x species x traits,
#' `history` of sites x species x traits x recorded steps, `environment` a matrix of sites x
#' axes, and `genetic_var`, `env_var` and `plasticity` are those of each species (with
#' `loci`, `genetic_var` is the matrix that the frequencies of the founders give).
#' `genetic_variance` has the variance of the breeding values of each population on each
#' trait and `genetic_covariance` their covariance matrix (sites x species x traits x
#' traits) at the last step. In the snapshots, the breeding value, the phenotype, the
#' plastic part and the environment have one column per axis, named with the axis.
#'
#' @param landscape An `mc_landscape` object, from [landscape_implicit()], [landscape_grid()],
#'   [landscape_points()] or [landscape_matrix()]. Its `env` is the environment of each site,
#'   constant through time unless `env_time` is given, and its `dispersal` the kernel among
#'   sites.
#' @param traits Data frame of species traits from [species_traits()], with the columns
#'   `optimum`, `sigma` and `r_max` and one row per species. `r_max` is used with
#'   `selection = "fecundity"` only. For a niche of several axes, a list with one such data
#'   frame per axis, also from [niche_correlation()] (see the section Several traits).
#' @param initial Matrix (sites x species) with the whole number of individuals of each species
#'   in each site at the start, with species names in its columns; no site may hold more
#'   individuals than its `microsites` at the first step. There are no seeds from outside:
#'   species absent from
#'   `initial` never appear.
#' @param dispersal Probability that an offspring is born or settles in a site other than
#'   that of its mother (\eqn{m}{m} above): one number between 0 and 1, or one per species in
#'   the order of `traits` or named with the species. Not used for the offspring with an `offspring` kernel in
#'   `stage_kernels`.
#' @param n_steps Number of time steps, one whole number, 1 or more.
#' @param record_steps Optional steps at which the populations are recorded, a numeric vector
#'   without `NA`; steps outside 1 to `n_steps` are dropped.
#' @param disturbance Probability that a site loses all its individuals at each time step: one
#'   value between 0 and 1 (0, the default, for none), or a matrix of sites x steps, as in
#'   [simulate_metacommunity()].
#' @param evolution Genetic settings from [evolution_control()]: `genetic_var`, `env_var`,
#'   `plasticity`, `mutation_var` and `loci` are used (see the sections Inheritance,
#'   Plasticity and Several traits). `NULL` (the default) is
#'   `evolution_control(genetic_var = 0)`: no genetic or environmental variance. It stops
#'   with lineages from [dispersal_lineages()], which must share the trait of their species.
#' @param control Settings of the individuals and of their life cycle, from
#'   [individual_control()].
#' @param pool_from Optional matrix (sites x species) with the first step at which each species
#'   can recruit in each site (1 for the start), as in [simulate_metacommunity()]; `NULL` (the
#'   default) for no restriction. Until that step the site is not a destination for the
#'   offspring of the species, which stay in the site of their mother, and `initial` must have
#'   no individuals of the species there.
#' @param env Optional environment of the sites, as in [simulate_metacommunity()]: a data
#'   frame or matrix with one row per site and one column per axis of the niche. `NULL` (the
#'   default) for the `env` of the landscape; needed with a list of `traits`, unless the
#'   landscape carries the axes.
#' @param env_time Optional environment through time, as in [simulate_metacommunity()]: a
#'   numeric matrix with one row per site and at least `n_steps` columns or, with several
#'   axes, a list with one such matrix per column of `env` (or an array of sites x steps x
#'   axes). `NULL` (the default) for an environment constant in time. See the section
#'   Environment in time.
#' @param omega_scale Optional factors on the width of the fitness function by site and
#'   step: a numeric matrix with one row per site and at least `n_steps` columns, of finite
#'   numbers greater than 0, which multiply `sigma` (or `omega`) at that site and step. With
#'   several axes, one matrix for every axis, or a list with one matrix per axis, named with
#'   the axes (or an array of sites x steps x axes). `NULL` (the default) for none. See the
#'   section Selection, environmental variance and microsites by site and step.
#' @param env_var_scale Optional factors on the standard deviation of the environmental
#'   deviation by site and step: a numeric matrix with one row per site and at least
#'   `n_steps` columns, of finite numbers greater than 0. An individual that settles in a
#'   site at a step has the environmental variance `env_var` times the square of the factor.
#'   `NULL` (the default) for none. See the same section.
#' @param canalization Optional canalization of the phenotype by site and step
#'   (\eqn{\kappa}{kappa}): a numeric matrix with one row per site and at least `n_steps`
#'   columns, of numbers from 0 and less than 1, the share of the deviation of the phenotype
#'   from the environment of the site that development removes. With several axes, one
#'   matrix for every axis, or a list with one matrix per axis, named with the axes (or an
#'   array of sites x steps x axes). `NULL` (the default) for none. See the section
#'   Canalization.
#' @param stage_kernels With `selection = "fecundity"`, optional kernels of the stages of the
#'   life cycle: `NULL` (the default) for none, or a list with `adult`, `offspring` or both,
#'   each a numeric matrix of sites x sites, finite and without negative values, whose rows
#'   sum to 1 (within 1e-8); the diagonal is the probability of staying. With `adult`, every
#'   adult draws its site from the row of the site it is in before it reproduces; with
#'   `offspring`, every offspring draws its site from the row of the site of its mother, in
#'   place of `dispersal` and of the kernel of the landscape. See the section Stage kernels
#'   and survival after recruitment.
#' @return An `mc_sim` object, as from [simulate_metacommunity()]: a list with `abundance`
#'   (sites x species at the last step), `history` (sites x species x recorded steps, or `NULL`
#'   without `record_steps`), `record_steps`, `n_steps`, the `landscape`, `traits`, `dispersal`,
#'   `disturbance` and `control` used, the `microsites` as given, `omega_scale`,
#'   `env_var_scale`, `canalization` and `stage_kernels` when they were given, `tree` when the
#'   traits carry one, and
#'   * `evolution`: a list with the mean breeding value of each population at the last step
#'     (`genetic`) and at `record_steps` (`history`), the variance of the breeding values among
#'     its individuals (\eqn{n - 1}{n - 1} in the denominator; `genetic_variance` and
#'     `variance_history`; `NA` for fewer than two individuals), the mean phenotype
#'     (`phenotype`; with `canalization`, the canalized one), the mean plastic part
#'     (`plastic`, zero without plasticity; with it,
#'     also `plastic_history` at `record_steps`), with `canalization` the mean
#'     canalization offset (`canalized`, and `canalized_history` at `record_steps`, with the
#'     dimensions of `plastic` and `plastic_history`) and the mean of \eqn{(1 -
#'     \kappa)^2}{(1 - kappa)^2} of the individuals of each population (`canalized_keep2`
#'     and `canalized_keep2_history`; see the section Canalization; these four elements are
#'     absent from a run without `canalization`), the environment (`environment`,
#'     `environment_history` and `since_change`, which follow `env_time`, and `reference`,
#'     which with plasticity is \eqn{E_0}{E0}) and the `settings`;
#'     with `loci`, also `allele_frequency`, an array of sites x species x loci with the
#'     frequency of allele 1 in each population at the last step. `NA` where a population is
#'     absent;
#'   * `demography`: a matrix with one row per recorded step and the sums, over the steps since
#'     the previous record, of the number of `steps`, the `individuals` and the `occupied`
#'     sites at the end of each step, the `adults` that could reproduce, the `recruits`, the
#'     `immigrants` (recruits whose mother was in another site) and the `extinctions` (sites
#'     disturbed, occupied or not); with selection on survival, also `occupied_adults` (sites with survivors)
#'     and `deaths` (without those of disturbance); with selection on fecundity, also `offspring`, with an `adult` kernel
#'     in `stage_kernels` `adults_moved`, and with survival after recruitment
#'     `recruit_deaths`. `NULL` without `record_steps`;
#'   * `individuals`: with `snapshots = TRUE`, a list with one data frame per recorded step,
#'     one row per individual, with its `id` (an integer that no other individual of the run
#'     takes), `site`, `species`, `breeding_value`, `phenotype` (with `canalization`, the
#'     canalized phenotype, which selection sees) and `microsite_env` (the
#'     environment of its microsite; with selection on fecundity, that of its site), with
#'     plasticity also `plastic` (its plastic part), and its
#'     realised fitness over the next time step: with selection on survival, `survived`
#'     (`TRUE` if it is alive after the survival of that step) and `offspring` (the offspring
#'     of which it is the mother that settle in that step); with selection on fecundity,
#'     `offspring` (its Poisson number of offspring) and `recruits` (those of them that win a
#'     microsite, before disturbance; with `recruitment = "viability"`, those that survive
#'     and win one; with `"soft_viability"`, those drawn for one; with survival after
#'     recruitment, those that also survive it). The fitness is `NA` at the last step. The last column,
#'     `natal_site`, is the site in which the individual was born: that of its mother (with
#'     selection on survival, of her microsite; with selection on fecundity, hers at
#'     reproduction, before the dispersal of the offspring), and its own for a founder, so
#'     that the recruits with `natal_site` different from `site` are the `immigrants` of
#'     `demography`. Without `snapshots`, `NULL`. The relative fitness of these columns is the one of the selection gradients
#'     of Lande and Arnold (1983).
#'
#'   [summary_stats()], [persistence()], [maladaptation()], [trait_change()] and
#'   [sample_individuals()] take the object as they take one of [simulate_metacommunity()];
#'   they read the means and variances of the populations, not the snapshots, except
#'   [sample_individuals()] with `source = "snapshot"`, which draws the individuals of the
#'   snapshots.
#' @references Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., & Vanoverbeke, J.
#'   (2019). Regional neutrality evolves through local adaptive niche evolution.
#'   *Proceedings of the National Academy of Sciences*, 116, 2612--2617.
#'   \doi{10.1073/pnas.1808615116}
#'
#'   Urban, M. C., & De Meester, L. (2009). Community monopolization: local adaptation enhances
#'   priority effects in an evolving metacommunity. *Proceedings of the Royal Society B*, 276,
#'   4129--4138. \doi{10.1098/rspb.2009.1382}
#'
#'   Bulmer, M. G. (1971). The effect of selection on genetic variability. *The American
#'   Naturalist*, 105, 201--211. \doi{10.1086/282718}
#'
#'   Efraimidis, P. S., & Spirakis, P. G. (2006). Weighted random sampling with a reservoir.
#'   *Information Processing Letters*, 97, 181--185. \doi{10.1016/j.ipl.2005.11.003}
#'
#'   Lande, R., & Arnold, S. J. (1983). The measurement of selection on correlated characters.
#'   *Evolution*, 37, 1210--1226. \doi{10.1111/j.1558-5646.1983.tb00236.x}
#'
#'   Durães, L., Roque, F. O., Siqueira, T., Santos, A. M., Borges, M. A., & Rezende, R. S.
#'   (2016). Simulating the role of connectivity in shaping stream insect metacommunities
#'   under colonization cycle dynamics. *Ecological Modelling*, 334, 19--26.
#'   \doi{10.1016/j.ecolmodel.2016.04.020}
#' @family simulate metacommunities
#' @seealso [individual_control()] for the life cycle and [evolution_control()] for the
#'   genetic settings.
#' @examples
#' set.seed(1)
#' # two kinds of sites on a 4 x 4 torus, each filled by the species adapted to it
#' ls <- landscape_grid(side = 4, disp_scale = 0.5)
#' ls$env <- rep(c(40, 60), 8)
#' traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5,
#'                      row.names = c("sp1", "sp2"))
#' initial <- cbind(sp1 = (ls$env == 40) * 40, sp2 = (ls$env == 60) * 40)
#' # ten loci of effect 5, as in Leibold et al. (2019), with selection on survival
#' sim <- simulate_individuals(
#'   ls, traits, initial, dispersal = 0.01, n_steps = 200, record_steps = c(100, 200),
#'   evolution = evolution_control(env_var = 4,
#'                                 loci = list(n = 10, effect = 5, mutation = 1e-3)),
#'   control = individual_control(microsites = 60, capacity = 40, microsite_sd = 2))
#' sim
#' sim$demography
#' head(maladaptation(sim))
#' # selection on fecundity with a lottery, infinitesimal model
#' sim2 <- simulate_individuals(
#'   ls, traits, initial, dispersal = 0.05, n_steps = 50, record_steps = 50,
#'   evolution = evolution_control(genetic_var = 4, env_var = 4),
#'   control = individual_control(selection = "fecundity", microsites = 40))
#' round(sim2$evolution$genetic_variance, 1)
#' # two traits with a genetic correlation, plasticity on the first and an environment that
#' # changes on the first axis at step 11; the second axis exerts no selection
#' niche <- list(axis1 = traits,
#'               axis2 = data.frame(optimum = c(0, 0), sigma = Inf, r_max = 1,
#'                                  row.names = c("sp1", "sp2")))
#' env <- data.frame(axis1 = ls$env, axis2 = 0)
#' env_time <- list(axis1 = cbind(matrix(ls$env, 16, 10), matrix(ls$env + 10, 16, 20)),
#'                  axis2 = matrix(0, 16, 30))
#' sim3 <- simulate_individuals(
#'   ls, niche, initial, dispersal = 0.05, n_steps = 30, record_steps = c(10, 30),
#'   env = env, env_time = env_time,
#'   evolution = evolution_control(genetic_var = matrix(c(4, 2, 2, 4), 2), env_var = 1,
#'                                 plasticity = c(0.3, 0)),
#'   control = individual_control(selection = "fecundity", microsites = 40,
#'                                plasticity = "labile"))
#' round(sim3$evolution$genetic["site1", "sp1", ], 1)
#' # stages with their own kernels on a line of four sites: adults go up one site with
#' # probability 0.5, offspring go down one site with probability 0.3; every adult leaves
#' # exactly 5 offspring, and a recruit survives with probability 0.8 f(z, E)
#' line <- landscape_matrix(1 - diag(4), env = c(40, 45, 55, 60))
#' up <- diag(4) * 0.5
#' up[cbind(2:4, 1:3)] <- 0.5
#' up[1, 1] <- 1
#' down <- diag(4) * 0.7
#' down[cbind(1:3, 2:4)] <- 0.3
#' down[4, 4] <- 1
#' start <- cbind(sp1 = c(20, 20, 0, 0), sp2 = c(0, 0, 20, 20))
#' sim4 <- simulate_individuals(
#'   line, traits, start, n_steps = 30, record_steps = 30,
#'   stage_kernels = list(adult = up, offspring = down),
#'   control = individual_control(selection = "fecundity", inheritance = "clonal",
#'                                microsites = 40, recruitment = "soft_viability",
#'                                fecundity_draw = "fixed", recruit_survival = TRUE,
#'                                recruit_mortality = 0.2))
#' sim4$abundance
#' sim4$demography
#' @export
simulate_individuals <- function(landscape, traits, initial, dispersal = 0.01, n_steps = 1000,
                                 record_steps = NULL, disturbance = 0, evolution = NULL,
                                 control = individual_control(), pool_from = NULL,
                                 env = NULL, env_time = NULL, omega_scale = NULL,
                                 env_var_scale = NULL, canalization = NULL,
                                 stage_kernels = NULL) {
  cite_method("simulate_individuals")
  check_lineages_evolution(evolution, "simulate_individuals", traits, dispersal)
  if (!is.null(evolution$initial_mean)) {
    stop("`initial_mean` of `evolution_control()` is not available in ",
         "`simulate_individuals()`", call. = FALSE)
  }
  st <- individuals_inputs(landscape, traits, initial, dispersal, n_steps, record_steps,
                           disturbance, evolution, control, pool_from, env, env_time,
                           omega_scale, env_var_scale, canalization, stage_kernels)
  run <- if (control$selection == "survival") individuals_survival(st) else
    individuals_fecundity(st)
  individuals_output(st, run)
}

#' Life cycle of an individual-based simulation
#'
#' Settings of the individuals of [simulate_individuals()]: how selection acts, how breeding
#' values are inherited, and the demography of a site. The defaults of `selection`,
#' `microsites`, `capacity`, `birth` and `mortality` are those of the model of Leibold et al.
#' (2019); the genetic settings are those of [evolution_control()].
#'
#' @param selection `"survival"` (the default) for the demography of Leibold et al. (2019),
#'   with overlapping generations, survival that depends on the phenotype and births that fall
#'   as a site fills, or `"fecundity"` for generations that do not overlap, fecundity that
#'   depends on the phenotype and a lottery for the microsites. See the sections of
#'   [simulate_individuals()].
#' @param inheritance `"sexual"` (the default): an offspring has two parents of the same
#'   species and site; or `"clonal"`: it has the breeding value of its mother or, with
#'   explicit `loci`, her whole genotype (see the section Inheritance of
#'   [simulate_individuals()]).
#' @param microsites Number of microsites of each site, the most individuals it can hold:
#'   whole numbers of 1 or more, as one value for all sites, a vector with one per site, or a
#'   matrix with one row per site and at least as many columns as steps, for microsites that
#'   change in time. With `selection = "survival"`, residents in excess of the microsites of
#'   a step are removed at random at its start. See the section Selection, environmental
#'   variance and microsites by site and step of [simulate_individuals()].
#' @param capacity With `selection = "survival"`, the number of individuals \eqn{K}{K} at
#'   which the births of a site stop: numbers greater than 0, as one value for all sites, a
#'   vector with one per site, or a matrix with one row per site and at least as many
#'   columns as steps, for a capacity that changes in time (read as `microsites` is). With
#'   fewer `microsites` than `capacity`, births never stop and the microsites limit the
#'   site; with `Inf`, the birth rate per individual is constant. The same value everywhere
#'   gives the run of that one number.
#' @param birth With `selection = "survival"`, the birth rate \eqn{b}{b} per individual and
#'   step in an empty site: one finite number greater than 0.
#' @param mortality With `selection = "survival"`, the probability \eqn{d}{d} that an
#'   individual dies in a step whatever its phenotype: one number from 0 and less than 1. A
#'   generation lasts about `1 / mortality` steps.
#' @param microsite_sd With `selection = "survival"`, the standard deviation of the
#'   environment among the microsites of a site, in the units of the environment: one finite
#'   number, 0 (the default, for none) or more. With a niche of several axes, it applies to
#'   every axis, with independent deviations.
#' @param omega Optional width \eqn{\omega}{omega} of the Gaussian fitness function, in the
#'   units of the environment: `NULL` (the default) to use `sigma` of `traits`, or finite
#'   numbers greater than 0, one value or one per species in the order of `traits` or named
#'   with the species. In
#'   Leibold et al. (2019) \eqn{\omega}{omega} = 0.2 on an environment from 0 to 1, that is 20
#'   on the scale of 0 to 100 used in the examples. For a niche of one axis only: with
#'   several, the function stops, and the widths are the `sigma` of each axis.
#' @param snapshots Should the individuals present at each recorded step be kept (their
#'   identifier, site, species, breeding value, phenotype and environment, and their survival
#'   and offspring over the next step)? `TRUE` or `FALSE` (the default); they can take much
#'   memory.
#' @param plasticity When the plastic part of the phenotype is set, with `plasticity` in
#'   [evolution_control()]: `"developmental"` (the default), from the environment at the step
#'   in which the individual settles, fixed for life; `"labile"`, from the environment of
#'   each step; or `"natal"`, from the environment of its mother at the step in which it is
#'   born, before dispersal, fixed for life, so that immigrants carry the plastic phenotype
#'   of their origin. See the section Plasticity of [simulate_individuals()].
#' @param recruitment With `selection = "fecundity"`, the stage at which selection acts:
#'   `"lottery"` (the default), on the fecundity of the adults, the microsites being filled
#'   by a lottery among their offspring; or `"viability"`, on the survival of the offspring:
#'   every adult leaves a Poisson number of offspring with mean `r_max`, each offspring
#'   survives with probability \eqn{f(z, E)}{f(z, E)} in the site it reached, and the
#'   lottery is among the survivors, so that the individuals of a snapshot have been selected
#'   in their own generation; or `"soft_viability"`, on who recruits: every adult leaves a
#'   Poisson number of offspring with mean `r_max`, and the microsites of a site are filled
#'   by a draw without replacement among all the offspring that reached it, weighted by
#'   \eqn{f(z, E)}{f(z, E)}, so that a site recruits the smaller of its offspring and its
#'   microsites whatever their phenotypes (soft selection), where `"viability"` leaves
#'   microsites empty when few offspring survive (hard selection). With
#'   `selection = "survival"`, `"viability"` and `"soft_viability"` stop. See the section
#'   Selection on fecundity of [simulate_individuals()].
#' @param recruit_survival With `selection = "fecundity"`, should each recruit, once the
#'   microsites are filled, survive with probability \eqn{f(z, E)}{f(z, E)} of its phenotype
#'   in its site? `TRUE` or `FALSE` (the default). The microsites of those that die stay
#'   empty (hard selection after recruitment) and the survivors are the adults of the next
#'   step. With any `recruitment`; with `selection = "survival"`, `TRUE` stops. See the
#'   section Stage kernels and survival after recruitment of [simulate_individuals()].
#' @param recruit_mortality With `selection = "fecundity"`, the probability that a recruit
#'   dies after the microsites are filled whatever its phenotype: one number from 0 (the
#'   default, for none) and less than 1. With `recruit_survival`, a recruit survives with
#'   the product of the two probabilities. It is apart from `mortality`, which is that of
#'   `selection = "survival"`; with that selection, a value above 0 stops.
#' @param fecundity_draw With `selection = "fecundity"`, how the number of offspring of an
#'   adult is drawn from its expected number \eqn{w}{w} (`r_max` times its fitness with
#'   `recruitment = "lottery"`, `r_max` otherwise): `"poisson"` (the default), a Poisson
#'   number with mean \eqn{w}{w}; or `"fixed"`, the whole part of \eqn{w}{w} plus one with
#'   probability equal to its fractional part, which is exactly \eqn{w}{w} when it is whole.
#'   With `selection = "survival"`, `"fixed"` stops.
#' @param microsite_draw With `recruitment = "soft_viability"`, how the microsites of a site
#'   with more offspring than microsites are filled: `"without_replacement"` (the default),
#'   a draw weighted by \eqn{f(z, E)}{f(z, E)} among the offspring, each taking at most one
#'   microsite; or `"with_replacement"`, an independent weighted draw for each microsite, so
#'   that an offspring can take several and leaves as many identical recruits, as in the
#'   lottery of Durães et al. (2016). With another `recruitment`, `"with_replacement"`
#'   stops. See the section Stage kernels and survival after recruitment of
#'   [simulate_individuals()].
#' @return A list of class `individual_control` with the settings, to pass as `control`.
#' @references Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., & Vanoverbeke, J.
#'   (2019). Regional neutrality evolves through local adaptive niche evolution.
#'   *Proceedings of the National Academy of Sciences*, 116, 2612--2617.
#'   \doi{10.1073/pnas.1808615116}
#' @family simulate metacommunities
#' @examples
#' individual_control()
#' individual_control(selection = "fecundity", inheritance = "clonal", microsites = 100)
#' individual_control(selection = "fecundity", recruitment = "viability")
#' individual_control(selection = "fecundity", recruitment = "soft_viability")
#' # every adult leaves exactly `r_max` offspring; a recruit survives with 0.2 f(z, E)
#' individual_control(selection = "fecundity", recruitment = "soft_viability",
#'                    fecundity_draw = "fixed", recruit_survival = TRUE,
#'                    recruit_mortality = 0.8)
#' # a capacity for each of three sites
#' individual_control(capacity = c(100, 200, 400))
#' @export
individual_control <- function(selection = c("survival", "fecundity"),
                               inheritance = c("sexual", "clonal"), microsites = 600,
                               capacity = 400, birth = 2, mortality = 0.1, microsite_sd = 0,
                               omega = NULL, snapshots = FALSE,
                               plasticity = c("developmental", "labile", "natal"),
                               recruitment = c("lottery", "viability", "soft_viability"),
                               recruit_survival = FALSE, recruit_mortality = 0,
                               fecundity_draw = c("poisson", "fixed"),
                               microsite_draw = c("without_replacement", "with_replacement")) {
  selection <- match.arg(selection)
  inheritance <- match.arg(inheritance)
  plasticity <- match.arg(plasticity)
  recruitment <- match.arg(recruitment)
  fecundity_draw <- match.arg(fecundity_draw)
  microsite_draw <- match.arg(microsite_draw)
  if (microsite_draw != "without_replacement" && recruitment != "soft_viability") {
    stop("`microsite_draw = \"with_replacement\"` needs `recruitment = \"soft_viability\"`: ",
         "it is the draw of that lottery", call. = FALSE)
  }
  check_flag(recruit_survival, "recruit_survival")
  check_number(recruit_mortality, "recruit_mortality", lower = 0, upper = 1,
               open = c(FALSE, TRUE))
  if (selection != "fecundity") {
    # the stages after recruitment and the draw of the offspring are those of the life
    # cycle with selection on fecundity
    asked <- c(if (recruit_survival) "`recruit_survival = TRUE`",
               if (recruit_mortality > 0) "`recruit_mortality` above 0",
               if (fecundity_draw != "poisson") "`fecundity_draw = \"fixed\"`")
    if (length(asked)) {
      stop(asked[1], " needs `selection = \"fecundity\"`: with selection on survival ",
           "there are no recruits apart from the survivors, and births are drawn for the ",
           "empty microsites", call. = FALSE)
    }
  }
  if (recruitment != "lottery" && selection != "fecundity") {
    stop("`recruitment = \"", recruitment, "\"` needs `selection = \"fecundity\"`: with ",
         "selection on survival, viability selection already acts at every step",
         call. = FALSE)
  }
  if (!is.numeric(microsites) || !length(microsites) || anyNA(microsites) ||
      !all(is.finite(microsites)) || any(microsites < 1) ||
      any(microsites != round(microsites)) || any(microsites > .Machine$integer.max)) {
    stop("`microsites` must be whole numbers of 1 or more: one value, one per site or a ",
         "matrix of sites x steps", call. = FALSE)
  }
  if (!is.matrix(microsites) && length(dim(microsites)) > 1) {
    stop("`microsites` must be one value, a vector with one per site or a matrix of sites x ",
         "steps", call. = FALSE)
  }
  # whole numbers as integers, a matrix of sites x steps keeping its shape
  # and the names of the sites
  storage.mode(microsites) <- "integer"
  if (is.numeric(capacity) && length(capacity) > 1) {
    # one per site or a matrix of sites x steps, as `microsites`; `Inf` is allowed
    if (anyNA(capacity) || any(capacity <= 0)) {
      stop("`capacity` must be numbers greater than 0: one value, one per site or a matrix ",
           "of sites x steps", call. = FALSE)
    }
    if (!is.matrix(capacity) && length(dim(capacity)) > 1) {
      stop("`capacity` must be one value, a vector with one per site or a matrix of sites x ",
           "steps", call. = FALSE)
    }
    # as numbers, with the shape and the names of the sites
    storage.mode(capacity) <- "double"
  } else {
    check_number(capacity, "capacity", lower = 0, open = c(TRUE, FALSE), finite = FALSE)
  }
  check_number(birth, "birth", lower = 0, open = c(TRUE, FALSE))
  check_number(mortality, "mortality", lower = 0, upper = 1, open = c(FALSE, TRUE))
  check_number(microsite_sd, "microsite_sd", lower = 0)
  if (!is.null(omega) && (!is.numeric(omega) || length(omega) < 1 || anyNA(omega) ||
                          !all(is.finite(omega)) || any(omega <= 0))) {
    stop("`omega` must be `NULL` or finite numbers greater than 0, one value or one per species",
         call. = FALSE)
  }
  check_flag(snapshots, "snapshots")
  structure(list(selection = selection, inheritance = inheritance,
                 microsites = microsites, capacity = capacity, birth = birth,
                 mortality = mortality, microsite_sd = microsite_sd, omega = omega,
                 snapshots = snapshots, plasticity = plasticity, recruitment = recruitment,
                 recruit_survival = recruit_survival, recruit_mortality = recruit_mortality,
                 fecundity_draw = fecundity_draw, microsite_draw = microsite_draw),
            class = "individual_control")
}

#' @export
print.individual_control <- function(x, ...) {
  # one number of microsites, or their range over the sites (and steps)
  microsites <- unique(range(x$microsites))
  cat("<individual_control> selection on", x$selection, "|", x$inheritance, "inheritance |",
      paste(microsites, collapse = " to "), "microsites per site\n")
  if (x$selection == "survival") {
    # one capacity, or its range over the sites (and steps)
    cat("capacity =", paste(format(unique(range(x$capacity))), collapse = " to "),
        "| birth =", format(x$birth), "| mortality =",
        format(x$mortality), "| SD among microsites =", format(x$microsite_sd), "\n")
  }
  if (!is.null(x$omega)) cat("omega =", format(x$omega), "\n")
  # a control saved before `recruitment` existed has none: the lottery
  if (identical(x$recruitment, "viability")) {
    cat("viability selection at recruitment: neutral fecundity, survival of the offspring\n")
  }
  if (identical(x$recruitment, "soft_viability")) {
    cat("soft viability selection at recruitment: neutral fecundity, microsites filled by ",
        "a draw weighted by the fitness of the offspring",
        if (identical(x$microsite_draw, "with_replacement")) ", with replacement",
        "\n", sep = "")
  }
  # a control saved before these settings existed has none of them
  if (identical(x$fecundity_draw, "fixed")) {
    cat("fixed fecundity: the whole part of the expected offspring, plus one with the ",
        "probability of its fractional part\n", sep = "")
  }
  if (isTRUE(x$recruit_survival) || isTRUE(x$recruit_mortality > 0)) {
    cat("survival after recruitment: ",
        if (isTRUE(x$recruit_survival)) "fitness of the recruit" else "1",
        " x (1 - ", format(x$recruit_mortality), ")\n", sep = "")
  }
  invisible(x)
}

#' the checked inputs of simulate_individuals() and what its two life cycles share, as a list:
#' the environment, the names, the kernel, the genetic settings (`gen`) and the recorded steps
#' @noRd
individuals_inputs <- function(landscape, traits, initial, dispersal, n_steps, record_steps,
                               disturbance, evolution, control, pool_from = NULL, env = NULL,
                               env_time = NULL, omega_scale = NULL, env_var_scale = NULL,
                               canalization = NULL, stage_kernels = NULL) {
  if (!inherits(landscape, "mc_landscape")) {
    stop("`landscape` must be an `mc_landscape` object, such as one from ",
         "`landscape_implicit()` or `landscape_grid()`", call. = FALSE)
  }
  if (!inherits(control, "individual_control")) {
    stop("`control` must come from `individual_control()`", call. = FALSE)
  }
  several <- is.list(traits) && !is.data.frame(traits)
  if (!several && !is.data.frame(traits)) {
    stop("`traits` must be a data frame from `species_traits()` or, for a niche of several ",
         "axes, a list of them", call. = FALSE)
  }
  tree <- attr(if (several) traits[[1]] else traits, "tree")
  check_count(n_steps, "n_steps")
  niche <- individuals_niche(landscape, traits, env, env_time, n_steps, several)
  traits <- niche$traits
  if (!is.null(control$omega)) {
    if (several) {
      stop("`omega` of `control` is for a niche of one axis: with a list of `traits`, give ",
           "the widths as the `sigma` of each axis", call. = FALSE)
    }
    if (!length(control$omega) %in% c(1L, nrow(traits))) {
      stop("`omega` of `control` needs one value or one per species (", nrow(traits), ")",
           call. = FALSE)
    }
    traits$sigma <- rep_len(unname(by_reference(control$omega, rownames(traits), "omega")),
                            nrow(traits))
  }
  mc_check_steps(numeric(0), record_steps)
  m <- length(landscape$env)
  k <- nrow(traits)
  if (!is.numeric(dispersal) || !length(dispersal) %in% c(1L, k) || anyNA(dispersal) ||
      any(dispersal < 0 | dispersal > 1)) {
    stop("`dispersal` must be between 0 and 1: one value or one per species (", k, ")",
         call. = FALSE)
  }
  mc_check_disturbance(disturbance, m, n_steps)
  sites <- paste0("site", seq_len(m))
  species <- rownames(traits)
  dispersal <- by_reference(dispersal, species, "dispersal")
  disturbance <- by_reference(disturbance, sites, "disturbance", "sites")
  if (missing(initial) || is.null(initial)) {
    stop("`initial` is needed: a matrix of sites x species with the individuals at the start",
         call. = FALSE)
  }
  initial <- mc_initial(initial, NULL, sites, species)
  dimnames(initial) <- list(sites, species)
  cap <- individuals_microsites(control$microsites, m, n_steps)
  capacity <- individuals_capacity(control$capacity, m, n_steps)
  over <- which(rowSums(initial) > cap$at(1))
  if (length(over)) {
    stop("`initial` has more individuals in a site than its `microsites` (",
         if (cap$uniform) control$microsites else {
           paste0(sites[over[1]], ": ", cap$at(1)[over[1]], " at step 1")
         }, ")", call. = FALSE)
  }
  if (sum(initial) == 0) stop("`initial` has no individuals", call. = FALSE)
  if (!is.null(pool_from)) pool_from <- mc_pool_from(pool_from, initial, sites, species)
  gen <- individuals_genetics(evolution, control, traits, niche)
  # the rows of the individuals: the most microsites that each site has over the run
  if (sum(as.numeric(cap$max)) * 2 * max(gen$n_loci, 1L) > .Machine$integer.max) {
    stop("too many microsites: sites x `microsites` x 2 x loci must be below ",
         .Machine$integer.max, call. = FALSE)
  }
  omega <- individuals_omega_scale(omega_scale, niche, m, n_steps)
  env_var <- individuals_env_var_scale(env_var_scale, m, n_steps)
  canal <- individuals_canalization(canalization, niche, m, n_steps)
  stage <- individuals_stage_kernels(stage_kernels, sites, control)
  kernel <- landscape$dispersal
  if (is.null(kernel)) {
    kernel <- matrix(1 / max(m - 1, 1), m, m)
    diag(kernel) <- 0
  }
  record_steps <- sort(unique(record_steps[record_steps >= 1 & record_steps <= n_steps]))
  list(landscape = landscape, traits = traits, tree = tree, niche = niche,
       env_at = niche$env_at, dynamic = niche$dynamic, m = m, k = k,
       sites = sites, species = species, labels = list(sites, species), initial = initial,
       dispersal = dispersal, disp = rep_len(as.numeric(dispersal), k),
       # one dispersal for all species and no closed sites: sources are drawn by site
       by_species = length(unique(as.numeric(dispersal))) > 1 || !is.null(pool_from),
       pool_from = pool_from, kernel = kernel, n_steps = n_steps, record_steps = record_steps,
       step_names = if (length(record_steps)) step_label(record_steps) else character(0),
       disturbance = disturbance, gen = gen, cap = cap, capacity = capacity, omega = omega,
       env_var = env_var, canal = canal, stage = stage, control = control)
}

#' the `stage_kernels` of simulate_individuals(), checked: NULL, or a list with the matrices
#' `adult` and `offspring` that were given (sites x sites, rows that sum to 1, the diagonal
#' being the probability of staying), named with the sites
#' @noRd
individuals_stage_kernels <- function(stage_kernels, sites, control) {
  if (is.null(stage_kernels)) return(NULL)
  stages <- c("adult", "offspring")
  if (!is.list(stage_kernels) || is.data.frame(stage_kernels) || !length(stage_kernels) ||
      is.null(names(stage_kernels)) || !all(names(stage_kernels) %in% stages) ||
      anyDuplicated(names(stage_kernels))) {
    stop("`stage_kernels` must be `NULL` or a list with the matrices `adult`, `offspring` ",
         "or both", call. = FALSE)
  }
  if (control$selection != "fecundity") {
    stop("`stage_kernels` needs `selection = \"fecundity\"` in `individual_control()`: with ",
         "selection on survival, adults do not move and the offspring settle with ",
         "`dispersal` and the kernel of the landscape", call. = FALSE)
  }
  m <- length(sites)
  out <- list()
  for (stage in names(stage_kernels)) {
    kernel <- stage_kernels[[stage]]
    # an element left as NULL is a stage without a kernel
    if (is.null(kernel)) next
    label <- paste0("`stage_kernels$", stage, "`")
    if (!is.matrix(kernel) || !is.numeric(kernel) || !identical(dim(kernel), c(m, m))) {
      stop(label, " must be a numeric matrix of sites x sites (", m, " x ", m, ")",
           call. = FALSE)
    }
    if (!all(is.finite(kernel)) || any(kernel < 0)) {
      stop(label, " must be finite and without negative values", call. = FALSE)
    }
    off <- which(abs(rowSums(kernel) - 1) > 1e-8)
    if (length(off)) {
      stop(label, " must have rows that sum to 1, the diagonal being the probability of ",
           "staying (row ", off[1], " sums to ", format(sum(kernel[off[1], ])), ")",
           call. = FALSE)
    }
    storage.mode(kernel) <- "double"
    dimnames(kernel) <- list(sites, sites)
    out[[stage]] <- kernel
  }
  if (length(out)) out
}

#' cumulative probabilities of the rows of a kernel (sites x sites), laid end to end with
#' source i shifted by i - 1, so that one findInterval() draws the destinations of all the
#' individuals (see individuals_kernel_draw()); the cumulative sums are capped at 1 and
#' end at 1, so that every row is non-decreasing whatever the rounding
#' @noRd
individuals_kernel_cum <- function(kernel) {
  m <- nrow(kernel)
  cum <- pmin(t(apply(kernel, 1, cumsum)), 1)
  cum[, m] <- 1
  as.vector(t(cum)) + rep(seq_len(m) - 1, each = m)
}

#' the sites drawn for individuals that are in the sites `from`, from the rows of a kernel
#' given as its cumulative probabilities `cum_flat` (individuals_kernel_cum()); the diagonal
#' of the kernel is the probability of staying
#' @noRd
individuals_kernel_draw <- function(from, cum_flat, m) {
  # a deviate below 1 keeps the draw within the row of `from` after it is shifted
  u <- pmin(stats::runif(length(from)), 1 - 2^-30)
  to <- findInterval(u + (from - 1L), cum_flat) - (from - 1L) * m + 1L
  pmin.int(pmax.int(to, 1L), m)
}

#' the traits of simulate_individuals() as a data frame, checked: finite optima, niche
#' breadths greater than 0 and maximum growth rates of 0 or more
#' @noRd
individuals_traits <- function(traits) {
  traits <- as_traits(traits)
  niche <- traits[c("optimum", "sigma", "r_max")]
  ok <- nrow(traits) >= 1 && all(vapply(niche, is.numeric, logical(1))) && !anyNA(niche)
  if (!ok || !all(is.finite(c(traits$optimum, traits$r_max)), traits$sigma > 0,
                  traits$r_max >= 0)) {
    stop("`traits` needs finite `optimum`, `sigma` greater than 0 and finite `r_max` of 0 or ",
         "more, without NA", call. = FALSE)
  }
  traits
}

#' the genetic settings of simulate_individuals() from `evolution` (NULL for none) and
#' `control`: standard deviations per species and, with loci, the frequencies of the founders
#' (species x loci). Stops at the settings of evolution_control() that describe population
#' means
#' @noRd
individuals_genetics <- function(evolution, control, traits, niche) {
  if (is.null(evolution)) evolution <- evolution_control(genetic_var = 0)
  if (!inherits(evolution, "mc_evolution")) {
    stop("`evolution` must be `NULL` or come from `evolution_control()`", call. = FALSE)
  }
  individuals_check_evolution(evolution, niche$several)
  if (niche$several) return(individuals_genetics_mv(evolution, control, niche))
  k <- nrow(traits)
  each <- function(v, name) {
    if (!length(v) %in% c(1, k)) {
      stop("`", name, "` of `evolution` must be one value or one per species (", k, ")",
           call. = FALSE)
    }
    rep_len(as.numeric(by_reference(v, rownames(traits), name)), k)
  }
  loci <- evolution$loci
  g <- each(evolution$genetic_var, "genetic_var")
  out <- list(settings = evolution, inheritance = control$inheritance, loci = loci,
              n_loci = if (is.null(loci)) 0L else as.integer(loci$n),
              sd_g = sqrt(g), sd_seg = sqrt(g / 2),
              sd_e = sqrt(each(evolution$env_var, "env_var")),
              b = each(evolution$plasticity, "plasticity"),
              sd_mut = if (!is.null(evolution$mutation_var)) {
                sqrt(each(evolution$mutation_var, "mutation_var"))
              })
  if (!is.null(loci)) {
    out$start <- loci_pool(traits$optimum, loci, rownames(traits))
    out$mu <- loci_mutation(loci, k, rownames(traits))
  }
  individuals_kit(out, traits, niche, control)
}

#' stops when `evolution` has a setting that simulate_individuals() does not use
#' @noRd
individuals_check_evolution <- function(evolution, several = FALSE) {
  if (!several && (is_covariance(evolution$genetic_var) || is_covariance(evolution$env_var) ||
                   is.matrix(evolution$loci$effect))) {
    stop("covariance matrices in `evolution`, and `loci` with a matrix of effects, need a ",
         "niche of several axes (a list of `traits` and `env`), one trait per axis",
         call. = FALSE)
  }
  changed <- c(
    ne_ratio = !identical(as.numeric(evolution$ne_ratio), 1),
    steps_per_generation = evolution$steps_per_generation != 1,
    founder = !isTRUE(evolution$founder),
    immigrant_selection = !isFALSE(evolution$immigrant_selection),
    variance_selection = !isFALSE(evolution$variance_selection)
  )
  if (any(changed)) {
    stop("simulate_individuals() does not use these settings of `evolution_control()`, which ",
         "must keep their defaults: ", toString(paste0("`", names(changed)[changed], "`")),
         " (drift, founder effects and the selection of immigrants and of the variance ",
         "follow from the individuals)", call. = FALSE)
  }
  invisible(evolution)
}

#' the breeding values (and, with loci, the genotypes: one row per individual, the copy from
#' the mother in the first `n_loci` columns) of the founders of the species `sp`
#' @noRd
individuals_founders <- function(gen, sp, optimum) {
  if (gen$n_loci == 0L) {
    if (gen$mv) return(list(a = individuals_founders_mv(gen, sp), geno = NULL))
    return(list(a = optimum[sp] + stats::rnorm(length(sp), 0, gen$sd_g[sp]), geno = NULL))
  }
  both <- c(seq_len(gen$n_loci), seq_len(gen$n_loci))
  p <- gen$start[sp, both, drop = FALSE]
  # frequencies of 0 and 1 need no random numbers
  geno <- if (all(gen$start %in% c(0, 1))) p else stats::runif(length(p)) < p
  geno <- matrix(as.integer(geno), length(sp), 2L * gen$n_loci)
  list(a = individuals_loci_value(gen, geno, sp), geno = geno)
}

#' the genotypes `geno` (one row per offspring) after mutation: with one probability `mu`, a
#' binomial number of genes change into the other allele; with one per species, each gene
#' changes with the probability of the species `sp` of its offspring
#' @noRd
individuals_mutate <- function(geno, mu, sp) {
  if (length(mu) == 1) {
    n_mut <- stats::rbinom(1, length(geno), mu)
    if (n_mut > 0) {
      hit <- sample.int(length(geno), n_mut)
      geno[hit] <- 1L - geno[hit]
    }
  } else if (any(mu[sp] > 0)) {
    # the probabilities of the offspring (rows) recycle over the genes (columns)
    hit <- which(stats::runif(length(geno)) < rep.int(mu[sp], ncol(geno)))
    geno[hit] <- 1L - geno[hit]
  }
  geno
}

#' the breeding values (and genotypes) of offspring from the rows `mother` and `father` (not
#' used with clonal inheritance) of the breeding values `a` and genotypes `geno`; `sp` is the
#' species of each offspring
#' @noRd
individuals_offspring <- function(gen, a, geno, mother, father, sp) {
  n_new <- length(mother)
  if (gen$n_loci > 0L) {
    # gametes: for each locus, one of the two copies of the parent (column offset 0 or
    # n_loci), read from the genotype matrix by linear index for all offspring at once
    n_loci <- gen$n_loci
    if (gen$inheritance == "clonal") {
      # the whole genotype of the mother, each of its genes changing into the other allele
      # with the mutation probability
      new_geno <- geno[mother, , drop = FALSE]
      new_geno <- individuals_mutate(new_geno, gen$mu, sp)
      return(list(a = individuals_loci_value(gen, new_geno, sp), geno = new_geno))
    }
    rows <- nrow(geno)
    col <- rep(seq_len(n_loci) - 1L, each = n_new)
    draws <- n_new * n_loci
    egg <- geno[rep.int(mother, n_loci) +
                  (col + n_loci * (sample.int(2L, draws, replace = TRUE) - 1L)) * rows]
    sperm <- geno[rep.int(father, n_loci) +
                    (col + n_loci * (sample.int(2L, draws, replace = TRUE) - 1L)) * rows]
    new_geno <- matrix(c(egg, sperm), n_new, 2L * n_loci)
    # mutation: a binomial number of the copies passed change into the other allele
    new_geno <- individuals_mutate(new_geno, gen$mu, sp)
    return(list(a = individuals_loci_value(gen, new_geno, sp), geno = new_geno))
  }
  if (gen$mv) return(list(a = individuals_offspring_mv(gen, a, mother, father, sp), geno = NULL))
  new_a <- if (gen$inheritance == "clonal") {
    a[mother]
  } else {
    (a[mother] + a[father]) / 2 + stats::rnorm(n_new, 0, gen$sd_seg[sp])
  }
  if (!is.null(gen$sd_mut)) new_a <- new_a + stats::rnorm(n_new, 0, gen$sd_mut[sp])
  list(a = new_a, geno = NULL)
}

#' counts, means and variances (n - 1) of the breeding values `a`, and mean phenotypes `z`, of
#' each population, from the site (`patch`) and species (`sp`) of each individual
#' @noRd
individuals_populations <- function(st, patch, sp, a, z = NULL, pl = NULL) {
  if (st$gen$mv) return(individuals_populations_mv(st, patch, sp, a, z, pl))
  mk <- st$m * st$k
  g <- (sp - 1L) * st$m + patch
  n <- tabulate(g, mk)
  s1 <- s2 <- sz <- sp_l <- numeric(mk)
  if (length(g)) {
    r1 <- rowsum(a, g)
    at <- as.integer(rownames(r1))
    s1[at] <- r1
    s2[at] <- rowsum(a^2, g)
    if (!is.null(z)) sz[at] <- rowsum(z, g)
    if (!is.null(pl)) sp_l[at] <- rowsum(pl, g)
  }
  mean <- ifelse(n > 0, s1 / n, NA_real_)
  var <- ifelse(n > 1, pmax(s2 - n * mean^2, 0) / (n - 1), NA_real_)
  shape <- function(v) matrix(v, st$m, st$k, dimnames = st$labels)
  list(n = shape(n), mean = shape(mean), var = shape(var),
       phenotype = if (!is.null(z)) shape(ifelse(n > 0, sz / n, NA_real_)),
       plastic = if (!is.null(pl)) shape(ifelse(n > 0, sp_l / n, NA_real_)))
}

#' frequency of allele 1 at each locus in each population (sites x species x loci; NA where
#' absent) from the genotypes `geno` of the individuals of `patch` and `sp`
#' @noRd
individuals_frequencies <- function(st, patch, sp, geno) {
  n_loci <- st$gen$n_loci
  mk <- st$m * st$k
  freq <- array(NA_real_, c(st$m, st$k, n_loci),
                dimnames = c(st$labels, list(paste0("locus", seq_len(n_loci)))))
  if (length(patch)) {
    g <- (sp - 1L) * st$m + patch
    ones <- rowsum(geno[, seq_len(n_loci), drop = FALSE] +
                     geno[, n_loci + seq_len(n_loci), drop = FALSE], g)
    at <- as.integer(rownames(ones))
    freq[rep(at, n_loci) + rep((seq_len(n_loci) - 1L) * mk, each = length(at))] <-
      ones / (2 * tabulate(g, mk)[at])
  }
  freq
}

#' the records of a run of simulate_individuals(): the arrays of abundances, mean breeding
#' values and variances, the sums of the demography between records and the snapshots, with
#' `add()` to count and `write()` to record a step
#' @noRd
individuals_recorder <- function(st, flow_names) {
  n_rec <- length(st$record_steps)
  dims <- c(st$m, st$k, n_rec)
  names3 <- c(st$labels, list(st$step_names))
  mv <- st$gen$mv
  plastic_on <- st$gen$plastic_on
  rec <- new.env(parent = emptyenv())
  rec$history <- array(0L, dims, dimnames = names3)
  # with several traits, sites x species x traits x steps
  dims_t <- if (mv) c(st$m, st$k, st$gen$q, n_rec) else dims
  names_t <- if (mv) c(st$labels, list(st$gen$axes, st$step_names)) else names3
  rec$mean <- rec$var <- array(NA_real_, dims_t, dimnames = names_t)
  if (plastic_on) rec$plastic <- rec$mean
  # with canalization: the mean shift of the phenotype and the mean share of the variance
  # that is expressed in each population (see individuals_canalized())
  canal_on <- !is.null(st$canal)
  if (canal_on) rec$canalized <- rec$keep2 <- rec$mean
  rec$flow <- matrix(0, n_rec, length(flow_names), dimnames = list(st$step_names, flow_names))
  rec$acc <- stats::setNames(numeric(length(flow_names)), flow_names)
  rec$snapshots <- if (st$control$snapshots) {
    stats::setNames(vector("list", n_rec), st$step_names)
  }
  rec$write <- function(at, patch, sp, a, z, id = NULL, env = NULL, fitness = NULL,
                        pl = NULL, natal = NULL, ck = NULL, cs = NULL) {
    pop <- individuals_populations(st, patch, sp, a, pl = pl)
    if (canal_on) {
      canal <- individuals_canalized(st, patch, sp, a, pl, ck, cs)
      if (mv) {
        rec$canalized[, , , at] <- canal$offset
        rec$keep2[, , , at] <- canal$keep2
      } else {
        rec$canalized[, , at] <- canal$offset
        rec$keep2[, , at] <- canal$keep2
      }
    }
    rec$history[, , at] <- pop$n
    if (mv) {
      rec$mean[, , , at] <- pop$mean
      rec$var[, , , at] <- pop$var
      if (plastic_on) rec$plastic[, , , at] <- pop$plastic
    } else {
      rec$mean[, , at] <- pop$mean
      rec$var[, , at] <- pop$var
      if (plastic_on) rec$plastic[, , at] <- pop$plastic
    }
    rec$flow[at, ] <- rec$acc
    rec$acc[] <- 0
    if (st$control$snapshots) {
      snap <- if (mv) individuals_snapshot_mv(st, id, patch, sp, a, z, env, pl) else {
        data.frame(id = id, site = st$sites[patch], species = st$species[sp],
                   breeding_value = a, phenotype = z, microsite_env = env,
                   stringsAsFactors = FALSE)
      }
      if (plastic_on && !mv) snap$plastic <- pl
      # realised fitness over the next step, filled by fitness(); NA after the last step
      for (f in names(fitness)) snap[[f]] <- rep(fitness[[f]], length(id))
      # the site of the mother at birth, after the columns that existed before it
      snap$natal_site <- st$sites[natal]
      rec$snapshots[[at]] <- snap
    }
    invisible(NULL)
  }
  rec$fitness <- function(at, values) {
    for (f in names(values)) rec$snapshots[[at]][[f]] <- values[[f]]
    invisible(NULL)
  }
  rec
}

#' sources `src` of offspring bound for `dest` that name an empty class (`size` 0), which a draw
#' at the rounded end of the cumulative weights can do, replaced by the last class with weight
#' toward their destination
#' @noRd
individuals_nonempty_source <- function(src, size, weight, dest) {
  off <- which(size[src] == 0L)
  if (length(off)) {
    src[off] <- max.col((weight[dest[off], , drop = FALSE] > 0) + 0, ties.method = "last")
  }
  src
}

#' the life cycle with selection on survival (the demography of Leibold et al. 2019): one row
#' per microsite, ordered by site, species 0 for an empty one. Returns the individuals at the
#' end and the records
#' @noRd
individuals_survival <- function(st) {
  m <- st$m
  k <- st$k
  mk <- m * k
  ctl <- st$control
  gen <- st$gen
  # one row (slot) per microsite that a site has at some step of the run; `cap` is the number
  # of microsites of each site at the step
  caps <- st$cap
  cap <- caps$at(1)
  cap_slots <- caps$max
  resize <- caps$dynamic
  n_slots <- sum(cap_slots)
  # the capacity of the sites at the step: the one number given, so that the arithmetic of
  # such a run is the one it always had, or one per site
  capacity <- if (st$capacity$uniform) ctl$capacity else st$capacity$at(1)
  capacity_dynamic <- st$capacity$dynamic
  birth <- ctl$birth
  base <- 1 - ctl$mortality
  with_loci <- gen$n_loci > 0L
  take <- gen$take
  put <- gen$put
  fit <- gen$fit
  dynamic <- st$dynamic
  plastic_on <- gen$plastic_on
  labile <- gen$labile
  natal <- gen$natal
  sexual <- gen$inheritance == "sexual"
  patches <- seq_len(m)
  patch_first_class <- (patches - 1L) * k + 1L
  by_step <- is.matrix(st$disturbance)
  # arrival[p, j] = P(j -> p): the kernel by source, 1 - dispersal on the diagonal
  arrival <- st$disp[1] * t(st$kernel)
  diag(arrival) <- 1 - st$disp[1]
  # with one dispersal per species or sites that open later (`pool_from`), the sources are the
  # classes (site and species; class (j - 1) k + s) and P(j -> p) is that of the species: a
  # site closed to it is no destination, and its share returns to P(j -> j)
  by_species <- st$by_species
  pool_from <- st$pool_from
  arrival_by_class <- function(step) {
    out <- matrix(0, m, mk)
    for (s in seq_len(k)) {
      to <- st$disp[s] * t(st$kernel)
      diag(to) <- 0
      home <- 1 - st$disp[s]
      if (!is.null(pool_from)) {
        closed <- pool_from[, s] > step
        home <- home + colSums(to[closed, , drop = FALSE])
        to[closed, ] <- 0
      }
      diag(to) <- home
      out[, (patches - 1L) * k + s] <- to
    }
    out
  }
  if (by_species) arrival_class <- arrival_by_class(1)
  open_steps <- unique(pool_from[pool_from > 1])

  # the factors of the sites at the step: on the width of the fitness function (`om`) and on
  # the standard deviation of the environmental deviation (`ev`); NULL without them
  om <- if (!is.null(st$omega)) st$omega$at(1)
  omega_dynamic <- isTRUE(st$omega$dynamic)
  ev_on <- !is.null(st$env_var)
  if (ev_on) ev <- st$env_var$at(1)
  # canalization: kappa of the sites at the step (`kap`) and their environment (`site_env`),
  # the target; each individual keeps the share 1 - kappa of its phenotype (`ck`) and the
  # shift kappa x target (`cs`) of the site and step in which it developed
  canal_on <- !is.null(st$canal)
  canal_dynamic <- isTRUE(st$canal$dynamic)
  if (canal_on) {
    kap <- st$canal$at(1)
    site_env <- st$env_at(1)
  }

  # the environment of each microsite is drawn once
  slot_patch <- rep.int(patches, cap_slots)
  slot_dev <- gen$microsite(n_slots, ctl$microsite_sd)
  slot_env <- take(st$env_at(1), slot_patch) + slot_dev
  sp <- integer(n_slots)
  # founders: the first rowSums(initial) microsites of each site in a random order
  n0 <- as.integer(rowSums(st$initial))
  shuffled <- order(slot_patch + stats::runif(n_slots))
  f_slot <- shuffled[sequence(cap_slots) <= rep.int(n0, cap_slots)]
  # with microsites that change in time, the slots that are microsites now: at the start,
  # the first of each site in that random order, which the founders are among
  if (resize) {
    active <- logical(n_slots)
    active[shuffled[sequence(cap_slots) <= rep.int(cap, cap_slots)]] <- TRUE
  }
  sp[f_slot] <- rep.int(rep(seq_len(k), m), as.vector(t(st$initial)))
  founders <- individuals_founders(gen, sp[f_slot], gen$optimum)
  geno <- if (with_loci) matrix(0L, n_slots, 2L * gen$n_loci)
  if (with_loci) geno[f_slot, ] <- founders$geno
  surv <- numeric(n_slots)
  # `z` is the breeding value plus the environmental deviation; with plasticity, the plastic
  # part `pl` is added to it in the phenotype
  a <- put(gen$blank(n_slots), f_slot, founders$a)
  # the environmental deviation is drawn with the factor of the site and step of settlement
  dev_at <- function(sp_new, at) gen$dev(sp_new, if (ev_on) ev[slot_patch[at]])
  z <- put(gen$blank(n_slots), f_slot, founders$a + dev_at(sp[f_slot], f_slot))
  if (plastic_on) {
    pl <- put(gen$blank(n_slots), f_slot, gen$plastic(take(slot_env, f_slot), sp[f_slot]))
  }
  # canalization of the individuals that develop in the sites `site` at the step
  canal_keep <- function(site) 1 - take(kap, site)
  canal_shift <- function(site) take(kap, site) * take(site_env, site)
  if (canal_on) {
    ck <- put(gen$blank(n_slots), f_slot, canal_keep(slot_patch[f_slot]))
    cs <- put(gen$blank(n_slots), f_slot, canal_shift(slot_patch[f_slot]))
  }
  # the phenotype that selection sees and that is recorded: with canalization,
  # theta + (1 - kappa) (u - theta) for u = a + plastic + eps, written (1 - kappa) u +
  # kappa theta so that kappa = 0 gives u to the last bit
  phenotype <- function(i) {
    u <- if (plastic_on) take(z, i) + take(pl, i) else take(z, i)
    if (canal_on) take(ck, i) * u + take(cs, i) else u
  }
  survive <- function(i) base * fit(phenotype(i), take(slot_env, i), sp[i], om, slot_patch[i])
  surv[f_slot] <- survive(f_slot)

  rec <- individuals_recorder(st, c("steps", "individuals", "occupied", "adults",
                                    "occupied_adults", "deaths", "recruits", "immigrants",
                                    "extinctions"))
  acc <- rec$acc
  # with snapshots: an identifier per individual, the site in which it was born (that of
  # the microsite of its mother; its own for a founder), and the microsites of the last
  # snapshot, whose survival and offspring over the next step are its realised fitness
  snap <- ctl$snapshots
  if (snap) {
    id <- integer(n_slots)
    id[f_slot] <- seq_along(f_slot)
    natal_patch <- integer(n_slots)
    natal_patch[f_slot] <- slot_patch[f_slot]
    next_id <- length(f_slot)
    snap_slot <- NULL
  }
  for (step in seq_len(st$n_steps)) {
    if (resize && step > 1L) {
      # microsites of the step: residents in excess of them are removed at random, as deaths
      cap_new <- caps$at(step)
      if (any(cap_new != cap)) {
        resized <- individuals_resize(sp, active, slot_patch, cap, cap_new, m)
        sp <- resized$sp
        active <- resized$active
        acc[["deaths"]] <- acc[["deaths"]] + resized$removed
        cap <- cap_new
      }
    }
    if (ev_on) ev <- st$env_var$at(step)
    if (omega_dynamic) om <- st$omega$at(step)
    if (capacity_dynamic) capacity <- st$capacity$at(step)
    # 1. disturbance
    p_hit <- if (by_step) st$disturbance[, step] else st$disturbance
    if (any(p_hit > 0)) {
      hit <- stats::runif(m) < p_hit
      if (any(hit)) {
        sp[hit[slot_patch]] <- 0L
        acc[["extinctions"]] <- acc[["extinctions"]] + sum(hit)
      }
    }
    # 2. survival
    occ <- which(sp > 0L)
    if (dynamic) {
      # the environment of the step: that of each microsite, the plastic part of a labile
      # phenotype and the survival probability of every individual follow it
      slot_env <- take(st$env_at(step), slot_patch) + slot_dev
      if (labile) pl <- put(pl, occ, gen$plastic(take(slot_env, occ), sp[occ]))
    }
    if (canal_on) {
      # kappa and the target of the step: those of the recruits of the step and, with labile
      # plasticity, of every individual
      if (canal_dynamic) kap <- st$canal$at(step)
      if (dynamic) site_env <- st$env_at(step)
      if (labile && (dynamic || canal_dynamic)) {
        ck <- put(ck, occ, canal_keep(slot_patch[occ]))
        cs <- put(cs, occ, canal_shift(slot_patch[occ]))
      }
    }
    # a width that changes in time changes the survival probability as the environment does,
    # and so does the canalization of a labile phenotype
    if (dynamic || omega_dynamic || (labile && canal_dynamic)) surv[occ] <- survive(occ)
    keep <- stats::runif(length(occ)) < surv[occ]
    sp[occ[!keep]] <- 0L
    alive <- occ[keep]
    n_alive <- length(alive)
    acc[["deaths"]] <- acc[["deaths"]] + length(occ) - n_alive
    n_ad <- tabulate(slot_patch[alive], m)
    n_in <- integer(m)
    if (snap && !is.null(snap_slot)) {
      fit_survived <- sp[snap_slot] > 0L
      fit_offspring <- integer(length(snap_slot))
    }
    if (n_alive > 0L) {
      # 3. offspring assigned to each site: weight[p, j] = P(j -> p) x contribution of j,
      # the source j being a site or, with dispersal by species, a class
      if (by_species) {
        if (step %in% open_steps) arrival_class <- arrival_by_class(step)
        g <- (slot_patch[alive] - 1L) * k + sp[alive]
        size <- tabulate(g, mk)
        weight <- arrival_class * rep(size * rep(pmax(1 - n_ad / capacity, 0), each = k),
                                      each = m)
      } else {
        contribution <- n_ad * pmax(1 - n_ad / capacity, 0)
        weight <- arrival * rep(contribution, each = m)
      }
      n_src <- ncol(weight)
      expected <- birth * rowSums(weight)
      births <- floor(expected + 0.5)
      low <- expected < 1
      births[low] <- as.numeric(stats::runif(sum(low)) < expected[low])
      n_in <- as.integer(pmin(births, cap - n_ad))
      n_new <- sum(n_in)
      if (n_new > 0L) {
        dest <- rep.int(patches, n_in)
        # source of each offspring: cumulative weights of the sources of each destination
        # laid end to end, so that one findInterval() serves all offspring
        cum <- cumsum(t(weight))
        end <- cum[patches * n_src]
        start <- c(0, end[-m])
        u <- start[dest] + stats::runif(n_new) * (end[dest] - start[dest])
        src <- findInterval(u, cum) + 1L - (dest - 1L) * n_src
        src <- pmin.int(pmax.int(src, 1L), n_src)
        # survivors by class (site and species): `og` lists their microsites class by
        # class, class c at positions first[c] + 1 ... first[c] + size[c]; the survivors of
        # a site are contiguous in it
        if (!by_species) {
          g <- (slot_patch[alive] - 1L) * k + sp[alive]
          size <- tabulate(g, mk)
        }
        og <- alive[order(g)]
        first <- cumsum(size) - size
        if (by_species) {
          # the mother is one of the survivors of the class drawn (a draw at the rounded
          # end of the weights could name an empty class: the last one with weight then)
          src <- individuals_nonempty_source(src, size, weight, dest)
          mother <- og[first[src] + as.integer(stats::runif(n_new) * size[src]) + 1L]
          src <- (src - 1L) %/% k + 1L
        } else {
          mother <- og[first[patch_first_class[src]] +
                         as.integer(stats::runif(n_new) * n_ad[src]) + 1L]
        }
        new_sp <- sp[mother]
        father <- if (sexual) {
          cls <- (src - 1L) * k + new_sp
          og[first[cls] + as.integer(stats::runif(n_new) * size[cls]) + 1L]
        }
        new <- individuals_offspring(gen, a, geno, mother, father, new_sp)
        # 4. settlement: the empty microsites of each site in a random order, the first
        # n_in[site] of them taken (dest is ordered by site, and so are the microsites)
        vacant <- if (resize) which(sp == 0L & active) else which(sp == 0L)
        n_vacant <- cap - n_ad
        vacant <- vacant[order(slot_patch[vacant] + stats::runif(length(vacant)))]
        slot <- vacant[sequence(n_vacant) <= rep.int(n_in, n_vacant)]
        sp[slot] <- new_sp
        if (with_loci) geno[slot, ] <- new$geno
        # written in place: by rows with several traits
        if (gen$mv) {
          a[slot, ] <- new$a
          z[slot, ] <- new$a + dev_at(new_sp, slot)
        } else {
          a[slot] <- new$a
          z[slot] <- new$a + dev_at(new_sp, slot)
        }
        # the plastic part of a recruit: the response to the environment of the microsite in
        # which it settles or, with natal plasticity, of the microsite of its mother
        if (plastic_on) {
          born_in <- if (natal) mother else slot
          pl <- put(pl, slot, gen$plastic(take(slot_env, born_in), new_sp))
        }
        # canalized in the site in which it settles or, with natal plasticity, in that of
        # its mother
        if (canal_on) {
          grown_in <- slot_patch[if (natal) mother else slot]
          ck <- put(ck, slot, canal_keep(grown_in))
          cs <- put(cs, slot, canal_shift(grown_in))
        }
        surv[slot] <- survive(slot)
        if (snap) {
          if (!is.null(snap_slot)) fit_offspring <- tabulate(mother, n_slots)[snap_slot]
          id[slot] <- next_id + seq_len(n_new)
          natal_patch[slot] <- slot_patch[mother]
          next_id <- next_id + n_new
        }
        acc[["recruits"]] <- acc[["recruits"]] + n_new
        acc[["immigrants"]] <- acc[["immigrants"]] + sum(src != dest)
      }
    }
    n_end <- n_ad + n_in
    acc[["steps"]] <- acc[["steps"]] + 1
    acc[["individuals"]] <- acc[["individuals"]] + sum(n_end)
    acc[["adults"]] <- acc[["adults"]] + n_alive
    acc[["occupied_adults"]] <- acc[["occupied_adults"]] + sum(n_ad > 0L)
    acc[["occupied"]] <- acc[["occupied"]] + sum(n_end > 0L)
    if (snap && !is.null(snap_slot)) {
      rec$fitness(snap_at, list(survived = fit_survived, offspring = fit_offspring))
      snap_slot <- NULL
    }
    at <- match(step, st$record_steps)
    if (!is.na(at)) {
      occ <- which(sp > 0L)
      rec$acc <- acc
      rec$write(at, slot_patch[occ], sp[occ], take(a, occ), phenotype(occ),
                id = if (snap) id[occ], env = take(slot_env, occ),
                fitness = list(survived = NA, offspring = NA_integer_),
                pl = if (plastic_on) take(pl, occ), natal = if (snap) natal_patch[occ],
                ck = if (canal_on) take(ck, occ), cs = if (canal_on) take(cs, occ))
      acc[] <- 0
      if (snap) {
        snap_slot <- occ
        snap_at <- at
      }
    }
  }
  occ <- which(sp > 0L)
  list(patch = slot_patch[occ], sp = sp[occ], a = take(a, occ), z = phenotype(occ),
       pl = if (plastic_on) take(pl, occ),
       ck = if (canal_on) take(ck, occ), cs = if (canal_on) take(cs, occ),
       geno = if (with_loci) geno[occ, , drop = FALSE], rec = rec,
       microsite_env = slot_env)
}

#' the life cycle with selection on fecundity: generations that do not overlap and a lottery
#' for the microsites, one row per individual. Returns the individuals at the end and the
#' records
#' @noRd
individuals_fecundity <- function(st) {
  m <- st$m
  k <- st$k
  env <- st$env_at(1)
  gen <- st$gen
  r_max <- gen$r_max
  take <- gen$take
  dynamic <- st$dynamic
  plastic_on <- gen$plastic_on
  labile <- gen$labile
  natal <- gen$natal
  caps <- st$cap
  cap <- caps$at(1)
  # the factors of the sites at the step: on the width of the fitness function (`om`) and on
  # the standard deviation of the environmental deviation (`ev`); NULL without them
  om <- if (!is.null(st$omega)) st$omega$at(1)
  omega_dynamic <- isTRUE(st$omega$dynamic)
  ev_on <- !is.null(st$env_var)
  ev <- if (ev_on) st$env_var$at(1)
  # canalization: kappa of the sites at the step (`kap`); the target is their environment
  canal_on <- !is.null(st$canal)
  canal_dynamic <- isTRUE(st$canal$dynamic)
  if (canal_on) kap <- st$canal$at(1)
  with_loci <- gen$n_loci > 0L
  sexual <- gen$inheritance == "sexual"
  # viability selection at recruitment: neutral fecundity, then survival of each offspring
  # in the site it reached; every random draw of the lottery mode keeps its place otherwise
  viability <- individuals_viability(st$control)
  # soft viability selection: neutral fecundity too, but every offspring is made and the
  # microsites are filled by a draw weighted by the fitness of the offspring
  soft <- individuals_soft_viability(st$control)
  # its draw with replacement (a control saved before this setting existed has none)
  soft_replace <- soft && identical(st$control$microsite_draw, "with_replacement")
  # the share of the offspring of each site that survived at the last step, which sizes the
  # batches of offspring made at the next (1 at the start: the first batch is `cap`)
  if (viability) survived <- rep(1, m)
  dispersal <- st$disp[1]
  by_species <- length(unique(st$disp)) > 1
  pool_from <- st$pool_from
  # kernels of the stages: adults move before they reproduce, and the offspring draw their
  # site from their own kernel, whose diagonal is staying, in place of `dispersal`
  adult_on <- !is.null(st$stage$adult)
  offspring_on <- !is.null(st$stage$offspring)
  if (adult_on) adult_cum <- individuals_kernel_cum(st$stage$adult)
  if (offspring_on) offspring_cum <- individuals_kernel_cum(st$stage$offspring)
  # the number of offspring of an adult: Poisson, or the whole part of its expectation plus
  # one with the probability of its fractional part (a control saved before these settings
  # existed has none of them)
  fixed <- identical(st$control$fecundity_draw, "fixed")
  # survival after recruitment: fitness of the recruit in its site and a mortality that
  # does not depend on the phenotype, in one draw
  recruit_survival <- isTRUE(st$control$recruit_survival)
  recruit_keep <- 1 - (if (is.null(st$control$recruit_mortality)) 0 else
    st$control$recruit_mortality)
  recruit_stage <- recruit_survival || recruit_keep < 1
  by_step <- is.matrix(st$disturbance)
  # cumulative dispersal probabilities of each source site, laid end to end with source i
  # shifted by i - 1, so that one findInterval() draws the destinations of all dispersers
  # (rounding can push a cumulative sum just above 1 before the last column when one site
  # holds almost all of a row; capping at 1 keeps every row non-decreasing)
  cum <- pmin(t(apply(st$kernel, 1, cumsum)), 1)
  cum[, m] <- 1
  cum_flat <- as.vector(t(cum)) + rep(seq_len(m) - 1, each = m)

  # founders: one row per individual, ordered by site
  count0 <- as.vector(t(st$initial))
  patch <- rep.int(rep(seq_len(m), each = k), count0)
  sp <- rep.int(rep(seq_len(k), m), count0)
  founders <- individuals_founders(gen, sp, gen$optimum)
  a <- founders$a
  geno <- founders$geno
  # `z` is the breeding value plus the environmental deviation; with plasticity, the plastic
  # part `pl` is added to it in the phenotype
  # the environmental deviation is drawn with the factor of the site and step of settlement
  z <- a + gen$dev(sp, if (ev_on) ev[patch])
  pl <- if (plastic_on) gen$plastic(take(env, patch), sp)
  # canalization: an individual that develops in the site `site` keeps the share 1 - kappa
  # of its phenotype (`ck`) and has the shift kappa x target (`cs`) of that site at the step
  canal_keep <- function(site) 1 - take(kap, site)
  canal_shift <- function(site) take(kap, site) * take(env, site)
  if (canal_on) {
    ck <- canal_keep(patch)
    cs <- canal_shift(patch)
  }
  # the phenotype that selection sees and that is recorded: with canalization,
  # theta + (1 - kappa) (u - theta) for u = a + plastic + eps, written (1 - kappa) u +
  # kappa theta so that kappa = 0 gives u to the last bit
  phenotype <- function() {
    u <- if (plastic_on) z + pl else z
    if (canal_on) ck * u + cs else u
  }

  # the counts of the stages are columns of the demography only when the stages are on, so
  # that a run without them has the columns it had
  rec <- individuals_recorder(st, c("steps", "individuals", "occupied", "adults", "offspring",
                                    "recruits", "immigrants", "extinctions",
                                    if (adult_on) "adults_moved",
                                    if (recruit_stage) "recruit_deaths"))
  acc <- rec$acc
  none <- integer(0)
  # with snapshots: an identifier per individual and the site in which it was born (that of
  # its mother at reproduction, before dispersal; its own for a founder); the individuals of
  # a snapshot are those at the start of the next step, whose offspring and recruits are
  # their realised fitness
  snap <- st$control$snapshots
  if (snap) {
    id <- seq_along(sp)
    natal_patch <- patch
    next_id <- length(sp)
    snap_at <- NA_integer_
  }
  for (step in seq_len(st$n_steps)) {
    n <- length(patch)
    acc[["adults"]] <- acc[["adults"]] + n
    n_off <- 0L
    born <- integer(n)
    if (adult_on && n > 0) {
      # 0. dispersal of the adults: each draws its site from the row of the one it is in
      # (the diagonal is staying) and reproduces where it arrives; one drawn to a site not
      # yet open to its species stays
      to <- individuals_kernel_draw(patch, adult_cum, m)
      if (!is.null(pool_from)) {
        closed <- pool_from[cbind(to, sp)] > step
        to[closed] <- patch[closed]
      }
      acc[["adults_moved"]] <- acc[["adults_moved"]] + sum(to != patch)
      patch <- to
    }
    if (caps$dynamic) cap <- caps$at(step)
    if (ev_on) ev <- st$env_var$at(step)
    if (omega_dynamic) om <- st$omega$at(step)
    # the environment of the step, which a labile phenotype follows, as it follows the
    # site that an adult reached
    if (dynamic) env <- st$env_at(step)
    if (labile && (dynamic || adult_on)) pl <- gen$plastic(take(env, patch), sp)
    if (canal_on) {
      # kappa of the step: that of the recruits of the step and, with labile plasticity, of
      # the adults, whose canalization follows the environment and kappa of their site
      if (canal_dynamic) kap <- st$canal$at(step)
      if (labile && (dynamic || canal_dynamic || adult_on)) {
        ck <- canal_keep(patch)
        cs <- canal_shift(patch)
      }
    }
    if (n > 0) {
      # 1. reproduction: fecundity follows the phenotype, or is neutral when selection acts
      # on the survival of the offspring
      w <- if (viability || soft) r_max[sp] else {
        r_max[sp] * gen$fit(phenotype(), take(env, patch), sp, om, patch)
      }
      born <- if (fixed) {
        whole <- floor(w)
        as.integer(whole + (stats::runif(n) < w - whole))
      } else {
        stats::rpois(n, w)
      }
      n_off <- sum(born)
    }
    fit_recruits <- integer(n)
    if (n_off == 0L) {
      # the sites are disturbed as in the steps with offspring, and counted
      acc[["extinctions"]] <- acc[["extinctions"]] +
        sum(stats::runif(m) < (if (by_step) st$disturbance[, step] else st$disturbance))
      patch <- sp <- none
      a <- z <- gen$blank(0L)
      if (plastic_on) pl <- gen$blank(0L)
      if (canal_on) ck <- cs <- gen$blank(0L)
      if (with_loci) geno <- geno[none, , drop = FALSE]
      if (snap) id <- natal_patch <- none
    } else {
      acc[["offspring"]] <- acc[["offspring"]] + n_off
      parent <- rep.int(seq_len(n), born)
      dest <- patch[parent]
      moved <- logical(n_off)
      # 2. dispersal: with a kernel of the offspring, each draws its site from the row of
      # the site of its mother (the diagonal is staying), and one drawn to a site not yet
      # open to its species stays; otherwise each offspring leaves with probability
      # `dispersal` (that of its species when they differ)
      n_move <- 0L
      if (offspring_on) {
        to <- individuals_kernel_draw(dest, offspring_cum, m)
        if (!is.null(pool_from)) {
          closed <- pool_from[cbind(to, sp[parent])] > step
          to[closed] <- dest[closed]
        }
        moved <- to != dest
        dest <- to
      } else if (by_species) {
        mover <- which(stats::runif(n_off) < st$disp[sp[parent]])
        n_move <- length(mover)
      } else {
        n_move <- stats::rbinom(1, n_off, dispersal)
        if (n_move > 0) mover <- sample.int(n_off, n_move)
      }
      if (n_move > 0) {
        from <- dest[mover]
        to <- findInterval(stats::runif(n_move) + (from - 1L), cum_flat) - (from - 1L) * m + 1L
        to <- pmin.int(pmax.int(to, 1L), m)
        if (!is.null(pool_from)) {
          # a site not yet open to the species is no destination: the offspring stays
          open <- pool_from[cbind(to, sp[parent[mover]])] <= step
          mover <- mover[open]
          to <- to[open]
        }
        dest[mover] <- to
        moved[mover] <- TRUE
      }
      if (viability) {
        # 3. viability and lottery. Each offspring develops in the site it reached (breeding
        # value, environmental deviation and plastic part of that site at this step; with
        # natal plasticity, the plastic part of the site of its mother) and
        # survives with probability f(z, E); the microsites are then filled with equal
        # probabilities among the survivors. Since survival does not depend on the order of
        # the offspring, taking the offspring of a site in a uniformly random order and
        # keeping the first `cap` survivors is that same lottery, exactly; so the offspring
        # are made in batches, and a site stops making them once it is full. The batch of a
        # site is sized from its share of survivors at the previous step, so that most sites
        # are filled in one round
        ord <- order(dest + stats::runif(n_off))
        present <- tabulate(dest, m)
        offset <- cumsum(present) - present
        made <- integer(m)
        got <- integer(m)
        if (sexual) {
          # fathers: uniform draw within the population (site and species) of the mother,
          # since fecundity is neutral; the mother can be drawn
          g <- (patch - 1L) * k + sp
          og <- order(g)
          size <- tabulate(g, m * k)
          g_off <- cumsum(size) - size
        }
        kept <- kept_a <- kept_z <- kept_pl <- kept_geno <- list()
        round <- 0L
        repeat {
          need <- cap - got
          open <- which(need > 0L & made < present)
          if (!length(open)) break
          round <- round + 1L
          batch <- pmin.int(present[open] - made[open],
                            as.integer(ceiling(1.1 * need[open] / survived[open])) + 4L)
          idx <- ord[rep.int(offset[open] + made[open], batch) + sequence(batch)]
          made[open] <- made[open] + batch
          mum <- parent[idx]
          c_sp <- sp[mum]
          c_father <- if (sexual) {
            gm <- g[mum]
            og[g_off[gm] + as.integer(stats::runif(length(idx)) * size[gm]) + 1L]
          }
          cand <- individuals_offspring(gen, a, geno, mum, c_father, c_sp)
          # the site each offspring reached: its environment and the factors of the site
          c_dest <- dest[idx]
          c_z <- cand$a + gen$dev(c_sp, if (ev_on) ev[c_dest])
          c_env <- take(env, c_dest)
          # with natal plasticity the offspring developed in the site of its mother, and
          # is selected in the site it reached with that plastic part
          if (plastic_on) {
            c_pl <- gen$plastic(if (natal) take(env, patch[mum]) else c_env, c_sp)
          }
          c_u <- if (plastic_on) c_z + c_pl else c_z
          # canalized in the site it reached or, with natal plasticity, in that of its mother
          if (canal_on) {
            c_site <- if (natal) patch[mum] else c_dest
            c_u <- canal_keep(c_site) * c_u + canal_shift(c_site)
          }
          c_fit <- gen$fit(c_u, c_env, c_sp, om, c_dest)
          alive <- which(stats::runif(length(idx)) < c_fit)
          got <- got + tabulate(dest[idx[alive]], m)
          kept[[round]] <- idx[alive]
          kept_a[[round]] <- take(cand$a, alive)
          kept_z[[round]] <- take(c_z, alive)
          if (plastic_on) kept_pl[[round]] <- take(c_pl, alive)
          if (with_loci) kept_geno[[round]] <- cand$geno[alive, , drop = FALSE]
        }
        # the share of survivors of each site, for the batches of the next step
        tried <- made > 0L
        survived[tried] <- pmax(got[tried] / made[tried], 0.05)
        bind <- function(x) if (is.matrix(x[[1]])) do.call(rbind, x) else unlist(x)
        surv <- unlist(kept)
        # the survivors of each site in the order in which they were made, the first `cap`
        # recruit
        by_site <- order(dest[surv])
        rank <- seq_along(surv) - rep.int(cumsum(got) - got, got)
        pick <- by_site[rank <= rep.int(cap, got)]
        winner <- surv[pick]
        mother <- parent[winner]
        n_new <- length(winner)
        new_sp <- sp[mother]
        new_a <- take(bind(kept_a), pick)
        new_geno <- if (with_loci) bind(kept_geno)[pick, , drop = FALSE]
        new_patch <- dest[winner]
        new_z <- take(bind(kept_z), pick)
        if (plastic_on) new_pl <- take(bind(kept_pl), pick)
      } else if (soft) {
        # 3. soft viability. Every offspring develops in the site it reached, as with
        # "viability", and the microsites of a site are filled by a draw without replacement
        # among all its offspring, weighted by their fitness f(z, E): the successive draws
        # of the weighted lottery are those of the smallest keys X / f, with X exponential
        # (Efraimidis & Spirakis 2006), so that one sort serves all sites. A site recruits
        # the smaller of its offspring and its microsites, whatever their phenotypes
        present <- tabulate(dest, m)
        c_sp <- sp[parent]
        c_father <- if (sexual) {
          # fathers: uniform draw within the population (site and species) of the mother,
          # since fecundity is neutral; the mother can be drawn
          g <- (patch - 1L) * k + sp
          og <- order(g)
          size <- tabulate(g, m * k)
          g_off <- cumsum(size) - size
          gm <- g[parent]
          og[g_off[gm] + as.integer(stats::runif(n_off) * size[gm]) + 1L]
        }
        cand <- individuals_offspring(gen, a, geno, parent, c_father, c_sp)
        c_z <- cand$a + gen$dev(c_sp, if (ev_on) ev[dest])
        c_env <- take(env, dest)
        # with natal plasticity the offspring developed in the site of its mother, and
        # competes in the site it reached with that plastic part
        if (plastic_on) {
          c_pl <- gen$plastic(if (natal) take(env, patch[parent]) else c_env, c_sp)
        }
        c_u <- if (plastic_on) c_z + c_pl else c_z
        # canalized in the site it reached or, with natal plasticity, in that of its mother
        if (canal_on) {
          c_site <- if (natal) patch[parent] else dest
          c_u <- canal_keep(c_site) * c_u + canal_shift(c_site)
        }
        c_fit <- gen$fit(c_u, c_env, c_sp, om, dest)
        # an offspring of fitness 0 (a phenotype so far from the optimum that f underflows)
        # has an infinite key: it recruits only when the offspring of positive fitness of
        # its site do not fill the microsites, and those of fitness 0 are then taken in the
        # random order of their X, so that the microsites are filled all the same
        if (soft_replace) {
          # with replacement: a site with more offspring than microsites fills each of them
          # by an independent draw weighted by f, so that an offspring can take several
          # (its copies are identical recruits) and the recruits of a species follow the
          # multinomial f n / sum(f n) of Duraes et al. (2016); a site with no more
          # offspring than microsites keeps them all. Fitness 0 everywhere in a site: equal
          # weights
          by_dest <- split(seq_len(n_off), factor(dest, levels = seq_len(m)))
          winner <- unlist(lapply(seq_len(m), function(j) {
            idx <- by_dest[[j]]
            if (length(idx) <= cap[j]) return(idx)
            w <- c_fit[idx]
            if (!any(w > 0)) w <- NULL
            idx[sample.int(length(idx), cap[j], replace = TRUE, prob = w)]
          }), use.names = FALSE)
        } else {
          draw <- -log(stats::runif(n_off))
          ord <- order(dest, draw / c_fit, draw)
          rank <- seq_len(n_off) - rep.int(cumsum(present) - present, present)
          winner <- ord[rank <= rep.int(cap, present)]
        }
        mother <- parent[winner]
        n_new <- length(winner)
        new_sp <- c_sp[winner]
        new_a <- take(cand$a, winner)
        new_geno <- if (with_loci) cand$geno[winner, , drop = FALSE]
        new_patch <- dest[winner]
        new_z <- take(c_z, winner)
        if (plastic_on) new_pl <- take(c_pl, winner)
      } else {
        # 3. lottery: the offspring of each site in random order, the first `cap` recruit
        ord <- order(dest + stats::runif(n_off))
        present <- tabulate(dest, m)
        rank <- seq_len(n_off) - rep.int(cumsum(present) - present, present)
        winner <- ord[rank <= rep.int(cap, present)]
        mother <- parent[winner]
        n_new <- length(winner)
        new_sp <- sp[mother]
        father <- if (sexual) {
          # fathers: weighted draw within the population (site and species) of the mother
          g <- (patch - 1L) * k + sp
          og <- order(g)
          cw <- cumsum(w[og])
          size <- tabulate(g, m * k)
          last <- cumsum(size)
          first <- last - size + 1L
          gm <- g[mother]
          before <- c(0, cw)[first[gm]]
          pos <- findInterval(before + stats::runif(n_new) * (cw[last[gm]] - before), cw) + 1L
          og[pmin.int(pmax.int(pos, first[gm]), last[gm])]
        }
        new <- individuals_offspring(gen, a, geno, mother, father, new_sp)
        new_a <- new$a
        new_geno <- new$geno
        new_patch <- dest[winner]
        new_z <- new_a + gen$dev(new_sp, if (ev_on) ev[new_patch])
        # the plastic part of a recruit: the response to the environment of its site now
        # or, with natal plasticity, of the site of its mother
        if (plastic_on) {
          new_pl <- gen$plastic(take(env, if (natal) patch[mother] else new_patch), new_sp)
        }
      }
      # the canalization of a recruit: that of the site in which it developed at this step,
      # its own or, with natal plasticity, that of its mother (with viability, the one with
      # which it survived)
      if (canal_on) {
        grown_in <- if (natal) patch[mother] else new_patch
        new_ck <- canal_keep(grown_in)
        new_cs <- canal_shift(grown_in)
      }
      if (recruit_stage && n_new > 0L) {
        # survival after recruitment: each recruit keeps its microsite with probability
        # f(z, E) of its phenotype in its site at this step (1 without `recruit_survival`)
        # times 1 - `recruit_mortality`; the microsites of the dead stay empty
        p_keep <- recruit_keep
        if (recruit_survival) {
          new_u <- if (plastic_on) new_z + new_pl else new_z
          if (canal_on) new_u <- new_ck * new_u + new_cs
          p_keep <- p_keep * gen$fit(new_u, take(env, new_patch), new_sp, om, new_patch)
        }
        alive <- stats::runif(n_new) < p_keep
        if (!all(alive)) {
          acc[["recruit_deaths"]] <- acc[["recruit_deaths"]] + sum(!alive)
          winner <- winner[alive]
          mother <- mother[alive]
          n_new <- length(winner)
          new_patch <- new_patch[alive]
          new_sp <- new_sp[alive]
          new_a <- take(new_a, alive)
          new_z <- take(new_z, alive)
          if (plastic_on) new_pl <- take(new_pl, alive)
          if (canal_on) {
            new_ck <- take(new_ck, alive)
            new_cs <- take(new_cs, alive)
          }
          if (with_loci) new_geno <- new_geno[alive, , drop = FALSE]
        }
      }
      if (snap) {
        fit_recruits <- tabulate(mother, n)
        new_id <- next_id + seq_len(n_new)
        new_natal <- patch[mother]
        next_id <- next_id + n_new
      }
      acc[["recruits"]] <- acc[["recruits"]] + n_new
      acc[["immigrants"]] <- acc[["immigrants"]] + sum(moved[winner])
      # 4. disturbance at the end of the generation
      hit <- stats::runif(m) < (if (by_step) st$disturbance[, step] else st$disturbance)
      if (any(hit)) {
        acc[["extinctions"]] <- acc[["extinctions"]] + sum(hit)
        keep <- !hit[new_patch]
        new_patch <- new_patch[keep]
        new_sp <- new_sp[keep]
        new_a <- take(new_a, keep)
        new_z <- take(new_z, keep)
        if (plastic_on) new_pl <- take(new_pl, keep)
        if (canal_on) {
          new_ck <- take(new_ck, keep)
          new_cs <- take(new_cs, keep)
        }
        if (with_loci) new_geno <- new_geno[keep, , drop = FALSE]
        if (snap) {
          new_id <- new_id[keep]
          new_natal <- new_natal[keep]
        }
      }
      if (snap) {
        id <- new_id
        natal_patch <- new_natal
      }
      if (with_loci) geno <- new_geno
      patch <- new_patch
      sp <- new_sp
      a <- new_a
      z <- new_z
      if (plastic_on) pl <- new_pl
      if (canal_on) {
        ck <- new_ck
        cs <- new_cs
      }
    }
    acc[["steps"]] <- acc[["steps"]] + 1
    acc[["individuals"]] <- acc[["individuals"]] + length(patch)
    acc[["occupied"]] <- acc[["occupied"]] + sum(tabulate(patch, m) > 0L)
    if (snap && !is.na(snap_at)) {
      rec$fitness(snap_at, list(offspring = as.integer(born), recruits = fit_recruits))
      snap_at <- NA_integer_
    }
    at <- match(step, st$record_steps)
    if (!is.na(at)) {
      rec$acc <- acc
      rec$write(at, patch, sp, a, phenotype(), id = if (snap) id, env = take(env, patch),
                fitness = list(offspring = NA_integer_, recruits = NA_integer_), pl = pl,
                natal = if (snap) natal_patch, ck = if (canal_on) ck,
                cs = if (canal_on) cs)
      acc[] <- 0
      if (snap) snap_at <- at
    }
  }
  list(patch = patch, sp = sp, a = a, z = phenotype(), pl = pl, ck = if (canal_on) ck,
       cs = if (canal_on) cs, geno = geno, rec = rec)
}

#' does the `control` of simulate_individuals() ask for viability selection at recruitment? A
#' control made before `recruitment` existed has no such element and means the lottery
#' @noRd
individuals_viability <- function(control) identical(control$recruitment, "viability")

#' does the `control` of simulate_individuals() ask for soft viability selection at
#' recruitment (a draw for the microsites weighted by the fitness of the offspring)?
#' @noRd
individuals_soft_viability <- function(control) {
  identical(control$recruitment, "soft_viability")
}

#' the `mc_sim` object of simulate_individuals() from its inputs `st` and the individuals at
#' the end and the records of a life cycle (`run`)
#' @noRd
individuals_output <- function(st, run) {
  rec <- run$rec
  recorded <- length(st$record_steps) > 0
  if (st$gen$mv) return(individuals_output_sim(st, rec, individuals_evolution_mv(st, run)))
  pop <- individuals_populations(st, run$patch, run$sp, run$a, run$z, run$pl)
  storage.mode(pop$n) <- "integer"
  env <- st$env_at(1)
  plastic_on <- st$gen$plastic_on
  evolution <- list(
    genetic = pop$mean,
    # without plasticity: 0 where present, NA where absent
    plastic = if (plastic_on) pop$plastic else pop$mean * 0,
    phenotype = pop$phenotype,
    history = if (recorded) rec$mean,
    environment = st$env_at(st$n_steps),
    environment_history = if (recorded && st$dynamic) {
      matrix(vapply(st$record_steps, st$env_at, numeric(st$m)), st$m,
             dimnames = list(st$sites, st$step_names))
    } else if (recorded) {
      matrix(env, st$m, length(st$record_steps), dimnames = list(st$sites, st$step_names))
    },
    since_change = since_change(st$env_at, st$n_steps, st$record_steps, st$sites),
    # with plasticity, the reference environment E0 of the reaction norm
    reference = if (plastic_on) st$gen$ref else env,
    genetic_variance = pop$var,
    variance_history = if (recorded) rec$var,
    settings = structure(unclass(st$gen$settings)[setdiff(names(st$gen$settings),
                                                          c("env", "traits"))],
                         class = "mc_evolution")
  )
  # the mean plastic part of each population, which with plasticity during development is not
  # the response to the environment of the step
  if (plastic_on) evolution["plastic_history"] <- list(if (recorded) rec$plastic)
  evolution <- c(evolution, individuals_canalized_fields(st, run))
  if (st$gen$n_loci > 0L) {
    evolution$allele_frequency <- individuals_frequencies(st, run$patch, run$sp, run$geno)
  }
  individuals_output_sim(st, rec, list(evolution = evolution, abundance = pop$n))
}

#' the `mc_sim` object of simulate_individuals() from its inputs `st`, the records `rec` and
#' the list `state` with the `evolution` and the `abundance` at the last step
#' @noRd
individuals_output_sim <- function(st, rec, state) {
  recorded <- length(st$record_steps) > 0
  ctl <- st$control
  survival <- ctl$selection == "survival"
  niche <- st$niche
  out <- list(abundance = state$abundance, history = if (recorded) rec$history,
            record_steps = st$record_steps, n_steps = st$n_steps,
            evolution = state$evolution,
            individuals = rec$snapshots, demography = if (recorded) rec$flow,
            landscape = st$landscape, env = niche$env_frame,
            traits = if (niche$several) niche$trait_list else st$traits, alpha = NULL,
            dispersal = st$dispersal, extirpation = 0, disturbance = st$disturbance,
            pool = NULL, tree = st$tree,
            recruitment = if (individuals_viability(ctl)) {
              "viability"
            } else if (individuals_soft_viability(ctl)) "soft_viability" else "lottery",
            microsites = ctl$microsites, mortality = if (survival) ctl$mortality else 1,
            control = ctl)
  # the factors of the sites and steps, kept only when given, so that a run without them
  # has the elements it had before they existed
  if (!is.null(st$omega)) out$omega_scale <- st$omega$value
  if (!is.null(st$env_var)) out$env_var_scale <- st$env_var$value
  if (!is.null(st$canal)) out$canalization <- st$canal$value
  if (!is.null(st$stage)) out$stage_kernels <- st$stage
  # the capacity by site (and step) of a run with selection on survival; one number is in
  # `control` only, as it always was
  if (survival && !st$capacity$uniform) out$capacity <- ctl$capacity
  structure(out, class = "mc_sim")
}
