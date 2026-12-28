#' Evolution of local populations
#'
#' Settings for the evolution of the niche optimum within each population (a species at a site)
#' during [simulate_metacommunity()] or [mc_dynamics()]. Without them, every population of a
#' species keeps the optimum of the species. With them, each population has its own genetic
#' mean \eqn{\bar z}{zbar}, which responds to selection by the local environment, drifts, mixes
#' with immigrants and starts from a sample of its founders.
#'
#' At each step, in the order of the model:
#'
#' 1. **Seeds** carry the optimum of the species in `traits`, the mean of a regional pool that
#'    does not evolve. They mix with residents in proportion to their numbers; a population
#'    founded by seeds alone starts as below.
#' 2. **Phenotype and growth.** The phenotype is \eqn{p = \bar z + b (E - E_0)}{p = zbar + b
#'    (E - E0)}, a linear reaction norm with slope `plasticity` (b) around the reference
#'    environment \eqn{E_0}{E0}, the mean environment of the sites at the first step. The
#'    plastic part is immediate and reversible: every individual, migrants included, grows
#'    with the phenotype of the site where it is. Growth is the mean fitness of a population
#'    whose phenotypes are normal around \eqn{p}{p} with variance \eqn{P = G + V_E}{P = G +
#'    VE}, under the Gaussian response of [growth_rates()]: \eqn{r = r_{max} \sqrt{\sigma^2 /
#'    (\sigma^2 + P)} \exp(-(E - p)^2 / (2(\sigma^2 + P)))}{r = r_max sqrt(sigma^2 / (sigma^2
#'    + P)) exp(-(E - p)^2 / (2 (sigma^2 + P)))}. The variance widens the response and lowers its
#'    peak (the load); with \eqn{P = 0}{P = 0} it is the response of [growth_rates()].
#' 3. **Selection and drift**, in each population present after reproduction (\eqn{N > 0}):
#'    \deqn{\Delta \bar z = \frac{1}{g} \frac{G}{\sigma^2 + P} (E - p) + \epsilon, \quad
#'    \epsilon \sim N\left(0, \frac{G}{g N_e}\right), \quad N_e = \nu N,}{Delta zbar = (1/g)
#'    G / (sigma^2 + P) (E - p) + e, e ~ N(0, G / (g Ne)), Ne = nu N,}
#'    the response to Gaussian stabilising selection of Lande (1976), with additive genetic
#'    variance \eqn{G}{G} (`genetic_var`), phenotypic variance \eqn{P = G + V_E}{P = G + VE}
#'    (`env_var`), the niche breadth \eqn{\sigma}{sigma} of the species as the width of the
#'    fitness function, \eqn{g}{g} steps per generation (`steps_per_generation`) and the ratio
#'    \eqn{\nu}{nu} of effective to census size (`ne_ratio`), the same fitness function as in
#'    growth. \eqn{G}{G} is constant: it does not erode with drift nor grow when divergent
#'    populations mix.
#' 4. **Gene flow.** After dispersal, the genetic mean of a population is the mean of residents
#'    and immigrants weighted by their numbers. Immigrants carry the mean of the populations
#'    they come from, weighted by the emigrants each sends through the dispersal kernel (or, on
#'    spatially implicit landscapes, by the emigrants of all other sites). A population with no
#'    residents after reproduction and emigration (absent, or lost all its members) is founded
#'    by its \eqn{k}{k} immigrants: with `founder = TRUE`, their mean is drawn from
#'    \eqn{N(\bar z_{in}, (G + V_B)/k)}{N(zbar_in, (G + VB) / k)}, the sampling of a few
#'    individuals, where \eqn{V_B}{VB} is the variance among the means of their sources,
#'    weighted as above. Populations present at the start and those founded by seeds alone are
#'    drawn in the same way around the optimum of the species. Immigrants into a population
#'    with residents carry the expected mean of their sources, without sampling noise. The
#'    phenotype recorded after dispersal (`phenotype` in the output) mixes residents and
#'    immigrants still carrying the plastic response to their site of origin, as when
#'    individuals are sampled right after dispersal; it does not enter the dynamics.
#' 5. Populations lost to extirpation, competition or the `pool` lose their mean.
#'
#' Species with \eqn{G = 0}{G = 0} keep the optimum of the species exactly and draw no random
#' numbers, so with `genetic_var = 0`, `env_var = 0` and `plasticity = 0` the abundances are the
#' same as without evolution for the same seed. With [mc_dynamics()], growth rates come from
#' `env` and `traits` of `evolution`, and `r` only sets the numbers of sites and species.
#'
#' Two cases have known answers, checked in the tests of the package. A population alone,
#' without selection (very wide niche) and of constant size \eqn{N}{N}, accumulates a variance
#' of \eqn{G t / (\nu N)}{G t / (nu N)} after \eqn{t}{t} generations (Lande 1976). Two
#' populations of the same size in environments \eqn{E_1}{E1} and \eqn{E_2}{E2}, exchanging a
#' share \eqn{m}{m} of individuals each generation, with selection \eqn{a = G / (\sigma^2 +
#' P)}{a = G / (sigma^2 + P)} and no drift, reach the divergence \eqn{d^* = (1 - 2m) a (E_1 -
#' E_2) / (1 - (1 - 2m)(1 - a))}{d* = (1 - 2m) a (E1 - E2) / (1 - (1 - 2m)(1 - a))}, which
#' follows from the recursion of the steps above.
#'
#' With a bank of dormant individuals (`dormancy`; see [dormancy_control()]),
#' the bank of each population carries its own genetic state, which pools with that of the
#' active individuals at the start of each step, weighted by their numbers, and slows the
#' response to selection: the genetic mean and, with the options below that have them, the
#' genetic variance (`mutation_var`), the linkage disequilibrium
#' (`variance_selection = "sexual"`), the allele frequencies (`loci`) or the vector of means
#' (several traits). With `immigrant_selection = "two_class"` the bank counts as residents.
#'
#' With consumers (`trophic`; see [trophic_control()]), the environment does
#' not select the consumers, whatever the option below, and the attack rates can depend on
#' the evolving traits (`trait_attack`): trophic selection then changes the means, of one
#' trait or several, and the allele frequencies of `loci`, but not the genetic variance of
#' `variance_selection`, and it does not filter the immigrants of
#' `immigrant_selection = TRUE`. With `recruitment = "lottery"`, consumers stay outside the
#' microsites, and the adults of basal species that survive a step receive the trophic
#' response too, since being eaten selects them. With `dispersal_rule = "habitat_selection"`,
#' an emigrant compares the sites by its own prospects, with the genetic state of its
#' population and the phenotype that it would express in each site, and gene flow follows
#' the emigrants that settle, with every option below (see the section on habitat selection
#' of [trophic_control()]).
#'
#' @section Several traits:
#' With a niche of several environmental axes (a list of `traits` and an `env` with one column
#' per axis in [simulate_metacommunity()]), each population has a vector of genetic means, one
#' trait per axis: the optimum on that axis. `genetic_var` and `env_var` are then covariance
#' matrices \eqn{G}{G} and \eqn{E}{E}, with \eqn{P = G + E}{P = G + E}. The niche breadths
#' make the diagonal matrix \eqn{\Omega}{Omega} of Gaussian selection, and growth and the
#' response to selection are the multivariate versions of the steps above (Lande 1979):
#' \deqn{r = r_{max} \sqrt{\frac{|\Omega|}{|\Omega + P|}} \exp\left(-\frac{1}{2} d^\top
#' (\Omega + P)^{-1} d\right), \quad \Delta \bar z = \frac{1}{g} G (\Omega + P)^{-1} d +
#' \epsilon, \quad \epsilon \sim N\left(0, \frac{G}{g N_e}\right),}{r = r_max sqrt(|Omega| /
#' |Omega + P|) exp(-d' (Omega + P)^-1 d / 2), Delta zbar = G (Omega + P)^-1 d / g + e, e ~
#' N(0, G / (g Ne)),}
#' with \eqn{d}{d} the difference between the environment and the phenotype on each axis and
#' \eqn{r_{max}}{r_max} the product over axes. An axis with an infinite niche breadth
#' (`sigma = Inf`) exerts no selection: its trait, such as a shape that does not affect
#' growth, changes only through its genetic covariance with the selected traits and through
#' drift, the correlated response of Lande (1979). Founders draw their means from
#' \eqn{N(\bar z_{in}, G / k)}{N(zbar_in, G / k)} plus the variance among their sources trait by
#' trait. The environment can change on every axis (`env_time` as a list of matrices), and
#' [simulate_evolving_metacommunity()] takes several traits in the same way. With \eqn{G = 0}{G = 0}
#' the abundances are those without evolution for the same seed.
#'
#' A list of `traits` from [niche_correlation()] adds a correlation \eqn{R}{R} between the
#' axes of the niche of each species: \eqn{\Omega = D R D}{Omega = D R D}, with \eqn{D}{D} the
#' diagonal matrix of the niche breadths, takes the place of the diagonal matrix in the growth
#' rate, in the response to selection and in the fitness of immigrants (`immigrant_selection`),
#' so that the cost of the phenotypic variance, \eqn{\sqrt{|\Omega| / |\Omega +
#' P|}}{sqrt(|Omega| / |Omega + P|)}, and the selection gradient, \eqn{(\Omega + P)^{-1}
#' d}{(Omega + P)^-1 d}, come from the same Gaussian. With \eqn{G = E = 0}{G = E = 0} the
#' growth rate is that of [growth_rates()] with the same correlation, and with \eqn{R}{R} the
#' identity the results are those of independent axes for the same seed. With axes of
#' infinite breadth, \eqn{\Omega}{Omega} is the inverse of the block of \eqn{(D R
#' D)^{-1}}{(D R D)^-1} of the other axes.
#'
#' @param genetic_var Additive genetic variance of the optimum \eqn{G}{G}, in squared units of
#'   the environment, one value or one per species (here and below, in the order of the
#'   species or named with them). For several traits (see the section
#'   Several traits), a covariance matrix with one row and column per trait, or a list with
#'   one per species, such as from [genetic_matrices()]. With `loci`, leave it out: the
#'   variance comes from the allele frequencies.
#' @param ne_ratio Ratio of effective to census population size \eqn{\nu}{nu}: one number
#'   greater than 0; `Inf` turns drift off.
#' @param plasticity Slope of the reaction norm b, one value or one per species: 0 for a fixed
#'   phenotype, 1 for a phenotype that tracks the environment fully around \eqn{E_0}{E0}. For
#'   several traits, one value, one per trait or a matrix of species x traits; the plastic
#'   response of each trait is to its own axis.
#' @param env_var Environmental (non-heritable) variance of the phenotype \eqn{V_E}{VE}, one
#'   value or one per species; for several traits, a covariance matrix (or one per species),
#'   which need not be proportional to `genetic_var`.
#' @param steps_per_generation Time steps per generation \eqn{g}{g}: one number, 1 or more;
#'   selection and drift per step are divided by it; dispersal and demography are per step.
#' @param founder Should populations founded at a step start from the sampled mean of their
#'   founders (`TRUE`) or from the mean of their source (`FALSE`)? `TRUE` or `FALSE`.
#' @param immigrant_selection Should immigrants face viability selection in the site they reach
#'   before they mix with residents? `TRUE`, `FALSE` or `"two_class"`. With `FALSE` (the
#'   default), the immigrants from all sources
#'   join the population and the mean of the merged population is selected. With `TRUE`, the
#'   immigrants from each source arrive in proportion to the mean fitness of their source
#'   phenotype in the new site, relative to a perfectly adapted population (the same Gaussian
#'   as the growth rate, with the variance of the phenotypes), so that maladapted immigrants
#'   are filtered source by source, as individuals are in an individual-based model, and the
#'   mean and variance of the immigrants are those of the survivors. With several traits, the
#'   fitness is the multivariate Gaussian of the growth rate. Needs a spatially explicit
#'   landscape with `immigration = "poisson"`; also in [simulate_evolving_metacommunity()],
#'   where the gene flow that keeps populations together counts only the immigrants that
#'   survive. Used in the article "Replicating Leibold et al. (2019)". With `"two_class"`,
#'   the immigrants arrive in the numbers of the default but are selected as a distinct group
#'   before they merge with the residents, as in [simulate_individuals()], where immigrants
#'   reproduce with their own breeding values: from gene flow to the next selection step the
#'   residents and the immigrants of a population keep their own genetic means, each class
#'   has its mean Gaussian fitness in the site (the Gaussian of the growth rate, with the
#'   variance of the phenotypes) and its own response to selection, and the mean of the
#'   offspring is that of the two shifted classes, weighted by their numbers times their
#'   fitness. The growth rate of the population is the mean of those of the classes,
#'   weighted by their numbers, and the mean recorded after dispersal is that of the merged
#'   population, as with the default. The default, which merges the two before selection,
#'   gives maladapted immigrants the fitness and the response of the mixed mean, and so a
#'   smaller divergence among sites than [simulate_individuals()] when the optima of the
#'   sites are far apart. `"two_class"` works with implicit landscapes, any `immigration`,
#'   both kinds of `recruitment` and several traits (the multivariate Gaussian of the growth
#'   rate); with `recruitment = "lottery"` and `mortality` below 1, the adults that survive
#'   a step count as residents. Under weak selection with gene flow, `"two_class"` still
#'   gives less divergence than [simulate_individuals()] (20% less with G / (sigma^2 + P) =
#'   0.05, m = 0.05 and optima 2 apart), because there the descendants of immigrants stay
#'   distinct for several generations and gene flow raises the genetic variance within sites
#'   above `genetic_var`; neither more classes nor a larger variance alone closes the gap
#'   (`data-raw/validation_two_class_weak.R`). With `steps_per_generation` above 1 the
#'   fitness weights of the classes apply in full at every step. With `trophic`, the classes
#'   also differ in their trophic fitness and response (see [trophic_control()]). Not
#'   available with `loci`, [simulate_evolving_metacommunity()] or [simulate_individuals()].
#' @param mutation_var `NULL` (the default) for a constant genetic variance, or the mutational
#'   variance \eqn{V_m}{Vm} added per generation, one value or one per species. Each population
#'   then carries its own genetic variance, which loses a fraction \eqn{1 / (2 N_e)}{1 / (2 Ne)}
#'   and gains \eqn{V_m}{Vm} each generation (neutral mutation and drift, Lynch & Hill 1986),
#'   so that it approaches \eqn{2 N_e V_m}{2 Ne Vm} in a population of constant size and stays
#'   low in small ones. Founders keep the variance of their sources times
#'   \eqn{1 - 1 / (2k)}{1 - 1 / (2k)} for \eqn{k}{k} founders, and gene flow averages the
#'   variances of residents and immigrants by their numbers. The variance between the means of
#'   residents and immigrants (or of sources) is not added, as if selection removed it, since
#'   selection does not otherwise act on the variance; without this choice, gene flow between
#'   diverged populations inflates the variance without bound. `genetic_var` is then the
#'   variance of the populations at the start and of seeds. Needs a finite `ne_ratio`; one trait
#'   only.
#' @param variance_selection With `mutation_var`, should stabilising selection also remove
#'   genetic variance? `FALSE` (the default) keeps the mutation-drift dynamics alone.
#'   `TRUE` or `"clonal"` removes each generation
#'   \eqn{G^2 / (\sigma^2 + G + V_E)}{G^2 / (sigma^2 + G + VE)}, the reduction of the genetic
#'   variance by Gaussian selection of width \eqn{\sigma}{sigma} on a phenotype of variance
#'   \eqn{G + V_E}{G + VE} (Bulmer 1971), for good. This holds for clonal inheritance, as in
#'   the model of Urban & De Meester (2009); with mutation, the variance then settles near the
#'   balance between mutation and selection (Lande 1975; Turelli 1984) rather than at
#'   \eqn{2 N_e V_m}{2 Ne Vm}, and standing variation is eroded instead of carrying a load.
#'   `"sexual"` is the infinitesimal model with free recombination (Bulmer 1971): the
#'   reduction is linkage disequilibrium \eqn{d}{d}, which gains half of it each generation
#'   and loses half of itself to recombination, so that \eqn{d}{d} settles at
#'   \eqn{-G^2 / (\sigma^2 + G + V_E)}{-G^2 / (sigma^2 + G + VE)} and returns to zero when
#'   selection relaxes. The genic variance \eqn{G - d}{G - d} follows the mutation-drift
#'   dynamics, and \eqn{G}{G} is the genic variance plus \eqn{d}{d}. Gene flow and founders
#'   mix \eqn{d}{d} as they mix \eqn{G}{G}, and seeds carry none. The disequilibrium of each
#'   population at the last step is returned as `linkage_disequilibrium`.
#' @param loci `NULL` (the default) for the infinitesimal model of the steps above, or a list
#'   for a genetic architecture of a few loci of large effect, with `n`, the number of
#'   diploid loci with two alleles and additive effects; `effect`, the effect of one copy of
#'   allele 1 on the optimum, greater than 0; `mutation`, the probability that an allele
#'   changes into the other per generation, between 0 and 0.5, one value or one per species
#'   in the order of `traits`; and, optionally, `origin`,
#'   the optimum with allele 0 at every locus (0 by default). Each population then carries
#'   the frequency \eqn{p_l}{p_l} of allele 1 at each locus, and its genetic mean and variance
#'   follow from them under Hardy-Weinberg proportions and linkage equilibrium:
#'   \eqn{\bar z = origin + 2 a \sum_l p_l}{zbar = origin + 2 a sum(p_l)} and
#'   \eqn{G = 2 a^2 \sum_l p_l (1 - p_l)}{G = 2 a^2 sum(p_l (1 - p_l))}, with \eqn{a}{a} the
#'   `effect`. These take the place of the constant \eqn{G}{G} in growth and selection, so
#'   that the variance is lost when alleles fix and returns with mutation or gene flow.
#'   Selection changes each frequency by the formula of Wright (1937),
#'   \eqn{\Delta p_l = (p_l (1 - p_l) / 2) \, \partial \ln \bar W / \partial p_l}{Delta p_l =
#'   (p_l (1 - p_l) / 2) dlog(W) / dp_l}, with the mean fitness of the growth rate above,
#'   \eqn{\ln \bar W = -\ln(V) / 2 - d^2 / (2 V)}{log(W) = -log(V) / 2 - d^2 / (2 V)},
#'   \eqn{V = \sigma^2 + P}{V = sigma^2 + P} and \eqn{d = E - p}{d = E - p}:
#'   \deqn{\Delta p_l = p_l (1 - p_l) \left[\frac{a d}{V} - \frac{a^2 (1 - 2 p_l)}{2 V}
#'   \left(1 - \frac{d^2}{V}\right)\right].}{Delta p_l = p_l (1 - p_l) [a d / V - a^2
#'   (1 - 2 p_l) / (2 V) (1 - d^2 / V)].}
#'   The first term changes the mean and, summed over loci, is the response of Lande (1976).
#'   The second comes from \eqn{G}{G} in \eqn{V}{V}: near the optimum it moves each locus
#'   towards the fixation of its commoner allele, so that stabilising selection removes
#'   variance until mutation balances it (Barton 1986), and far from the optimum
#'   (\eqn{d^2 > V}{d^2 > V}) it favours variance. With every polymorphic locus at
#'   \eqn{p_l = 1/2}{p_l = 1/2} the second term is zero. Mutation adds
#'   \eqn{\mu (1 - 2 p_l)}{mu (1 - 2 p_l)} per generation. Drift is a binomial sample
#'   of \eqn{2 N_e}{2 Ne} alleles per locus, founders are a sample of
#'   \eqn{2k}{2k} alleles from the frequencies of the immigrants, and gene flow and seeds mix
#'   frequencies by numbers. The pool of each species has the frequencies that give its
#'   optimum in `traits`, with the first loci fixed for allele 1, at most one locus at an
#'   intermediate frequency and the others fixed for allele 0, so that it starts without
#'   variance when the optimum is a whole number of alleles; the optima must lie between
#'   `origin` and `origin + 2 * effect * n`. Populations at the start and seeds carry these
#'   frequencies. An optional `frequency` gives the frequencies of allele 1 in the pool
#'   instead (standing variation): one number between 0 and 1, one per locus, or a matrix of
#'   species x loci; the optima in `traits` are then not used for the pool, whose mean is
#'   `origin` plus `2 * effect` times the sum of the frequencies. The frequencies at the last step are returned as `allele_frequency` and the
#'   variance that follows from them as `genetic_variance`. Not available with
#'   `mutation_var`, `variance_selection`, `immigrant_selection`, several traits or
#'   [simulate_evolving_metacommunity()]. For [simulate_individuals()] with several traits,
#'   `effect` may be a matrix of loci x traits (see its section Several traits).
#' @param initial_mean `NULL` (the default), so that every population present at the start
#'   has the optimum of its species in `traits` as its genetic mean, or the genetic means at
#'   the start in each site: a matrix of sites x species, or with several traits an array of
#'   sites x species x traits. Rows and columns are matched to the sites and species by
#'   their names when the matrix has them, and by position otherwise; species left out and
#'   `NA` entries keep the optimum. Founders are sampled around these means as around the
#'   optimum (`founder`). Only the start changes: seeds and the populations that arrive later
#'   still come from the regional pool at the optimum. Use it to start from local adaptation,
#'   for example from the genetic means at the end of an earlier run, or from maladaptation.
#'   Species without genetic variance keep the optimum, so their entries must be `NA` or
#'   equal to it. Not available with `loci` or in [simulate_individuals()].
#' @param env,traits The environment of each site (a vector, or a function of the step that
#'   returns one) and the traits of the species (from [species_traits()]). Filled in by
#'   [simulate_metacommunity()]; needed only with [mc_dynamics()].
#' @return An `mc_evolution` object, to pass as `evolution`.
#' @references Lande, R. (1976). Natural selection and random genetic drift in phenotypic
#'   evolution. *Evolution*, 30, 314--334. \doi{10.1111/j.1558-5646.1976.tb00911.x}
#'
#'   Lande, R. (1979). Quantitative genetic analysis of multivariate evolution, applied to
#'   brain:body size allometry. *Evolution*, 33, 402--416.
#'   \doi{10.1111/j.1558-5646.1979.tb04694.x}
#'
#'   Bulmer, M. G. (1971). The effect of selection on genetic variability. *The American
#'   Naturalist*, 105, 201--211. \doi{10.1086/282718}
#'
#'   Lande, R. (1975). The maintenance of genetic variability by mutation in a polygenic
#'   character with linked loci. *Genetical Research*, 26, 221--235.
#'   \doi{10.1017/S0016672300016037}
#'
#'   Turelli, M. (1984). Heritable genetic variation via mutation-selection balance: Lerch's
#'   zeta meets the abdominal bristle. *Theoretical Population Biology*, 25, 138--193.
#'   \doi{10.1016/0040-5809(84)90017-0}
#'
#'   Lynch, M. & Hill, W. G. (1986). Phenotypic evolution by neutral mutation. *Evolution*, 40,
#'   915--935. \doi{10.1111/j.1558-5646.1986.tb00561.x}
#'
#'   Wright, S. (1937). The distribution of gene frequencies in populations. *Proceedings of
#'   the National Academy of Sciences*, 23, 307--320. \doi{10.1073/pnas.23.6.307}
#'
#'   Barton, N. H. (1986). The maintenance of polygenic variation through a balance between
#'   mutation and stabilizing selection. *Genetical Research*, 47, 209--216.
#'   \doi{10.1017/S0016672300023156}
#' @family simulate metacommunities
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' set.seed(1)
#' ls <- landscape_implicit(20)
#' tr <- treeshapesim::sim_tree_shape(10)
#' traits <- species_traits(tr)
#' sim <- simulate_metacommunity(ls, traits, competition_matrix(tr, "phylo"),
#'                               dispersal = 0.001, n_steps = 300,
#'                               evolution = evolution_control(genetic_var = 4, ne_ratio = 0.5))
#' # local genetic means follow the environment of each site
#' head(sim$evolution$genetic[, 1:4])
#' @export
evolution_control <- function(genetic_var, ne_ratio = 1, plasticity = 0, env_var = 0,
                              steps_per_generation = 1, founder = TRUE, env = NULL,
                              traits = NULL, immigrant_selection = FALSE, mutation_var = NULL,
                              variance_selection = FALSE, loci = NULL, initial_mean = NULL) {
  if (!is.null(loci)) {
    loci <- check_loci(loci)
    check_loci_settings(!missing(genetic_var), env_var, mutation_var, variance_selection,
                        immigrant_selection, several = is.matrix(loci$effect))
    # the variance comes from the allele frequencies
    genetic_var <- 0
  }
  if (missing(genetic_var)) stop("`genetic_var` is needed", call. = FALSE)
  evolution_check_variances(genetic_var, env_var)
  # Inf turns drift off
  check_number(ne_ratio, "ne_ratio", lower = 0, open = c(TRUE, FALSE),
               finite = FALSE)
  if (!is.numeric(plasticity) || length(plasticity) < 1 || !all(is.finite(plasticity))) {
    stop("`plasticity` must be one or more finite numbers", call. = FALSE)
  }
  check_number(steps_per_generation, "steps_per_generation", lower = 1)
  check_flag(founder, "founder")
  check_immigrant_selection(immigrant_selection)
  if (!is.null(mutation_var)) {
    if (!is_variances(mutation_var)) {
      stop("`mutation_var` must be one or more finite, non-negative numbers", call. = FALSE)
    }
    if (!is.finite(ne_ratio)) {
      stop("`mutation_var` needs drift: a finite `ne_ratio`", call. = FALSE)
    }
  }
  check_variance_selection(variance_selection, mutation_var)
  check_initial_mean(initial_mean, loci)
  out <- list(genetic_var = genetic_var, ne_ratio = ne_ratio, plasticity = plasticity,
              env_var = env_var, steps_per_generation = steps_per_generation,
              founder = founder, env = env, traits = traits,
              immigrant_selection = immigrant_selection, mutation_var = mutation_var,
              variance_selection = variance_selection)
  # kept out of the settings without loci, so that they are as they were
  if (!is.null(loci)) out$loci <- loci
  if (!is.null(initial_mean)) out$initial_mean <- initial_mean
  structure(out, class = "mc_evolution")
}

#' `initial_mean` of evolution_control(): NULL, or a numeric matrix (or 3-d array) without
#' infinite values
#' @noRd
check_initial_mean <- function(initial_mean, loci) {
  if (is.null(initial_mean)) return(invisible(NULL))
  if (!is.numeric(initial_mean) || !length(dim(initial_mean)) %in% 2:3 ||
        any(is.infinite(initial_mean))) {
    stop("`initial_mean` must be a numeric matrix of sites x species (or an array of sites x ",
         "species x traits) of finite values or NA", call. = FALSE)
  }
  if (!is.null(loci)) {
    stop("`initial_mean` is not available with `loci`: the genetic means come from the ",
         "allele frequencies", call. = FALSE)
  }
  invisible(NULL)
}

#' the genetic means at the start of every population (sites x species, or sites x species x
#' traits), from `initial_mean` of the settings `evolution` where given and from the pool
#' `pool_mean` elsewhere
#' @noRd
initial_means <- function(evolution, pool_mean, sites, species, fixed) {
  given <- evolution$initial_mean
  if (is.null(given)) return(pool_mean)
  d <- dim(pool_mean)
  if (length(dim(given)) != length(d)) {
    stop("`initial_mean` must have ", length(d), " dimensions here: sites x species",
         if (length(d) == 3) " x traits", call. = FALSE)
  }
  rows <- initial_mean_index(rownames(given), nrow(given), sites, "sites")
  cols <- initial_mean_index(colnames(given), ncol(given), species, "species")
  if (length(d) == 3 && dim(given)[3] != d[3]) {
    stop("`initial_mean` needs one layer per trait (", d[3], ")", call. = FALSE)
  }
  out <- pool_mean
  if (length(d) == 2) {
    out[rows, cols] <- given
    out[is.na(out)] <- pool_mean[is.na(out)]
    differ <- abs(out - pool_mean) > 0
  } else {
    out[rows, cols, ] <- given
    out[is.na(out)] <- pool_mean[is.na(out)]
    differ <- apply(abs(out - pool_mean) > 0, 1:2, any)
  }
  moved <- colSums(differ) > 0 & fixed
  if (any(moved)) {
    stop("species without genetic variance keep their optimum: leave them out of ",
         "`initial_mean` or set them to NA (", paste(species[moved], collapse = ", "), ")",
         call. = FALSE)
  }
  out
}

#' the positions of the rows or columns of `initial_mean` among `labels`: by name when it has
#' names, all of them in order otherwise
#' @noRd
initial_mean_index <- function(names, n, labels, what) {
  if (is.null(names)) {
    if (n != length(labels)) {
      stop("`initial_mean` without names needs one ", if (what == "sites") "site" else what,
           " per ",
           if (what == "sites") "row" else "column", " (", length(labels), ")", call. = FALSE)
    }
    return(seq_along(labels))
  }
  idx <- match(names, labels)
  if (anyNA(idx)) {
    stop("`initial_mean` names ", what, " that are not in the simulation: ",
         paste(names[is.na(idx)], collapse = ", "), call. = FALSE)
  }
  idx
}

#' stops unless `immigrant_selection` is `FALSE`, `TRUE` or "two_class"
#' @noRd
check_immigrant_selection <- function(immigrant_selection) {
  if (!identical(immigrant_selection, "two_class") &&
        (!is.logical(immigrant_selection) || length(immigrant_selection) != 1 ||
           is.na(immigrant_selection))) {
    stop("`immigrant_selection` must be TRUE, FALSE or \"two_class\"", call. = FALSE)
  }
  invisible(immigrant_selection)
}

#' stops unless `variance_selection` is `FALSE`, `TRUE`, "clonal" or "sexual", and needs
#' `mutation_var` when it is not `FALSE`
#' @noRd
check_variance_selection <- function(variance_selection, mutation_var) {
  named <- is.character(variance_selection) && length(variance_selection) == 1 &&
    variance_selection %in% c("clonal", "sexual")
  if (!named) check_flag(variance_selection, "variance_selection")
  if (!isFALSE(variance_selection) && is.null(mutation_var)) {
    stop("`variance_selection` needs `mutation_var`", call. = FALSE)
  }
  invisible(variance_selection)
}

#' is `v` a covariance matrix or a list of them (several traits; checked when the simulation
#' starts)?
#' @noRd
is_covariance <- function(v) is.matrix(v) || is.list(v)

#' is `v` one or more finite, non-negative numbers?
#' @noRd
is_variances <- function(v) {
  is.numeric(v) && length(v) >= 1 && all(is.finite(v)) && all(v >= 0)
}

#' stops unless the genetic and the environmental variances are variances or covariance matrices
#' @noRd
evolution_check_variances <- function(genetic_var, env_var) {
  if (!is_covariance(genetic_var) && !is_variances(genetic_var)) {
    stop("`genetic_var` must be one or more finite, non-negative numbers, or covariance ",
         "matrices", call. = FALSE)
  }
  if (!is_covariance(env_var) && !is_variances(env_var)) {
    stop("`env_var` must be one or more finite, non-negative numbers, or covariance matrices",
         call. = FALSE)
  }
  invisible(genetic_var)
}

#' @export
print.mc_evolution <- function(x, ...) {
  show <- function(v) {
    if (is.list(v)) return(paste(length(v), "matrices"))
    if (is.matrix(v)) return(paste0(nrow(v), " x ", ncol(v), " matrix"))
    format(v)
  }
  g <- if (is.null(x$loci)) show(x$genetic_var) else "from the loci"
  cat("<mc_evolution> G =", g, "| Ne/N =", format(x$ne_ratio),
      "| plasticity =", show(x$plasticity), "| VE =", show(x$env_var),
      "| steps per generation =", format(x$steps_per_generation),
      "| founder sampling:", x$founder,
      if (!is.null(x$loci)) paste("| loci:", x$loci$n, "of effect", show(x$loci$effect)),
      "\n")
  invisible(x)
}

#' the state of evolution inside mc_dynamics(): checks the settings against the sites and
#' species and returns the functions that the loop calls
#' @noRd
evolution_state <- function(evolution, m, k_all, species) {
  traits <- evolution_state_traits(evolution, k_all, species)
  env_fun <- if (is.function(evolution$env)) evolution$env else {
    function(step) evolution$env
  }
  e1 <- env_fun(1)
  if (length(e1) != m) stop("`env` of `evolution` needs one value per site (", m, ")",
                            call. = FALSE)
  each <- function(name) evolution_each(evolution[[name]], k_all, rownames(traits), name)
  list(env = function(step) unname(as.numeric(env_fun(step))), ref = mean(e1),
       optimum = traits$optimum, sigma = traits$sigma, r_max = traits$r_max,
       g = each("genetic_var"), b = each("plasticity"),
       ve = each("env_var"), nu = evolution$ne_ratio,
       per = evolution$steps_per_generation, founder = evolution$founder,
       imm_sel = isTRUE(evolution$immigrant_selection),
       two_class = identical(evolution$immigrant_selection, "two_class"),
       dyn = !is.null(evolution$mutation_var) || !is.null(evolution$loci),
       loci_on = !is.null(evolution$loci), loci = evolution$loci,
       loci_pool = if (!is.null(evolution$loci)) loci_pool(traits$optimum, evolution$loci,
                                                              rownames(traits)),
       loci_mu = if (!is.null(evolution$loci)) loci_mutation(evolution$loci, k_all,
                                                              rownames(traits)),
       vm = if (is.null(evolution$mutation_var)) NULL else each("mutation_var"),
       vsel = !isFALSE(evolution$variance_selection %||% FALSE),
       sexual = identical(evolution$variance_selection, "sexual"))
}

#' a setting of `evolution` (`name`) for every species, from one value or one per species
#' (`k_all`), in the order of `species` when it is named with them
#' @noRd
evolution_each <- function(x, k_all, species = NULL, name = "evolution") {
  if (!length(x) %in% c(1, k_all)) stop("settings of `evolution` take one value or one per ",
                                        "species (", k_all, ")", call. = FALSE)
  rep_len(unname(by_reference(x, species, name)), k_all)
}

#' checks the settings of `evolution` for one trait and returns its table of traits, with one
#' row per species, in the order of `species` when they are named
#' @noRd
evolution_state_traits <- function(evolution, k_all, species) {
  if (!inherits(evolution, "mc_evolution")) {
    stop("`evolution` is not an object from `evolution_control()`", call. = FALSE)
  }
  if (is.null(evolution$env) || is.null(evolution$traits)) {
    stop("`evolution` needs `env` and `traits` with `mc_dynamics()`", call. = FALSE)
  }
  traits <- as_traits(evolution$traits)
  if (nrow(traits) != k_all) {
    stop("`traits` of `evolution` need one row per species (", k_all, ")", call. = FALSE)
  }
  if (!is.null(species) && all(species %in% rownames(traits))) traits <- traits[species, ]
  if (is_covariance(evolution$genetic_var) || is_covariance(evolution$env_var)) {
    stop("covariance matrices in `evolution` need a niche of several axes (a list of ",
         "`traits`), one trait per axis", call. = FALSE)
  }
  if (is.matrix(evolution$loci$effect)) {
    stop("`loci` with a matrix of effects are for `simulate_individuals()` with several traits",
         call. = FALSE)
  }
  traits
}

#' the width of Gaussian selection toward the environment in each population (sites x alive
#' species): the genetic variance `g` plus sigma^2 + VE of its species, and infinite for
#' the species that the environment does not select (the consumers of `trophic`, `env_sel` of
#' the evolutionary state `ev`), so that their response to the environment is 0, their
#' Gaussian fitness 1 and their loss of variance to selection 0, in every formula that takes it
#' @noRd
selection_width <- function(ev, alive, g) {
  width <- g + matrix(ev$sigma[alive]^2 + ev$ve[alive], nrow(g), ncol(g), byrow = TRUE)
  if (!is.null(ev$env_sel)) width[, !ev$env_sel[alive]] <- Inf
  width
}

#' immigrants filtered by viability selection in the site they reach (immigrant_selection =
#' TRUE): the expected number from each source is weighted by the fitness of the source
#' phenotype in the destination; returns the expected numbers and the mean and variance of the
#' genetic means, and the mean phenotype, of the immigrants that arrive (sites x species)
#' @noRd
immigrants_selected <- function(em, za, pa, e, width, disp_matrix, vg = NULL) {
  m <- nrow(em)
  k <- ncol(em)
  if (!is.matrix(width)) width <- matrix(width, m, k, byrow = TRUE)
  if (is.null(vg)) vg <- matrix(0, m, k)
  lam <- zi <- z2 <- pi <- vi <- matrix(0, m, k)
  for (s in seq_len(k)) {
    src <- em[, s] > 0
    if (!any(src)) next
    # w[j, i]: fitness of the phenotype of source j in site i, relative to the optimum
    w <- exp(-outer(pa[src, s], e, "-")^2 / (2 * width[src, s]))
    flow <- species_kernel(disp_matrix, s)[src, , drop = FALSE] * w * em[src, s]
    lam[, s] <- colSums(flow)
    zi[, s] <- colSums(flow * za[src, s])
    z2[, s] <- colSums(flow * za[src, s]^2)
    pi[, s] <- colSums(flow * pa[src, s])
    vi[, s] <- colSums(flow * vg[src, s])
  }
  has <- lam > 0
  zi[has] <- zi[has] / lam[has]
  pi[has] <- pi[has] / lam[has]
  vi[has] <- vi[has] / lam[has]
  z2[has] <- pmax(z2[has] / lam[has] - zi[has]^2, 0)
  zi[!has] <- za[!has]
  pi[!has] <- pa[!has]
  vi[!has] <- vg[!has]
  list(lambda = lam, mean = zi, between = z2, phenotype = pi, variance = vi)
}

#' growth rates of the phenotypes p (sites x species) in environment e: the mean fitness under
#' the response of growth_rates() of phenotypes with variance v around p (v = 0 gives it exactly)
#' the same with the variance v as a matrix (sites x species), one value per population
#' @noRd
evolution_growth_cells <- function(p, e, sigma, r_max, v) {
  width <- sweep(v, 2, sigma^2, "+")
  r <- exp(-(e - p)^2 / (2 * width))
  shrink <- sqrt(sweep(1 / width, 2, sigma^2, "*"))
  shrink[, !is.finite(sigma)] <- 1
  sweep(r * shrink, 2, r_max, "*")
}

evolution_growth <- function(p, e, sigma, r_max, v = 0) {
  width <- sigma^2 + v
  r <- exp(-sweep((e - p)^2, 2, 2 * width, "/"))
  # a niche of infinite breadth: no selection and no cost of the variance
  shrink <- ifelse(is.finite(sigma), sqrt(sigma^2 / width), 1)
  sweep(r, 2, r_max * shrink, "*")
}

#' mean trait of the immigrants into each site, from the emigrants em and their trait x
#' (sites x species), through the dispersal matrix or, without it, from all other sites
#' @noRd
immigrant_mean <- function(em, x, disp_matrix, fallback) {
  x[is.na(x)] <- 0
  if (!is.null(disp_matrix)) {
    num <- kernel_flow(disp_matrix, em * x)
    den <- kernel_flow(disp_matrix, em)
  } else {
    num <- sweep(-(em * x), 2, colSums(em * x), "+")
    den <- sweep(-em, 2, colSums(em), "+")
  }
  out <- num / den
  out[!is.finite(out)] <- fallback[!is.finite(out)]
  out
}

#' the genetic variance g (sites x species) after a fraction f of a generation (a number or a
#' matrix) in populations of size n: drift removes 1 / (2 Ne) and mutation adds Vm per generation
#' (Lynch & Hill 1986) and, with `variance_selection`, Gaussian selection of width `width`
#' (= g + sigma^2 + VE) removes g^2 / width (Bulmer 1971)
#' @noRd
variance_update <- function(g, n, width, ev, alive, f) {
  m <- nrow(g)
  k <- ncol(g)
  vm <- matrix(ev$vm[alive], m, k, byrow = TRUE)
  keep <- pmax(1 - 1 / (2 * ev$nu * n), 0)^f
  sel <- if (isTRUE(ev$vsel)) g^2 / width else 0
  pmax(g * keep + f * (vm - sel), 0)
}

#' the genetic variance g and its linkage disequilibrium d (sites x species) after a fraction f
#' of a generation, with sexual reproduction and free recombination: the genic variance g - d
#' loses 1 / (2 Ne) and gains Vm per generation, and d loses half of itself per generation to
#' recombination and gains -g^2 / (2 width) from Gaussian selection (Bulmer 1971), so that it
#' settles at -g^2 / width and returns to zero when selection relaxes; a list of g and d
#' @noRd
variance_update_sexual <- function(g, d, n, width, ev, alive, f) {
  m <- nrow(g)
  k <- ncol(g)
  vm <- matrix(ev$vm[alive], m, k, byrow = TRUE)
  keep <- pmax(1 - 1 / (2 * ev$nu * n), 0)^f
  half <- 2^(-f)
  genic <- pmax((g - d) * keep + f * vm, 0)
  d_new <- pmin(d * keep * half - (1 - half) * g^2 / width, 0)
  d_new <- pmax(d_new, -genic)
  list(g = genic + d_new, d = d_new)
}
