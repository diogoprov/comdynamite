# Evolution of local populations

Settings for the evolution of the niche optimum within each population
(a species at a site) during
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
or
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md).
Without them, every population of a species keeps the optimum of the
species. With them, each population has its own genetic mean \\\bar z\\,
which responds to selection by the local environment, drifts, mixes with
immigrants and starts from a sample of its founders.

## Usage

``` r
evolution_control(
  genetic_var,
  ne_ratio = 1,
  plasticity = 0,
  env_var = 0,
  steps_per_generation = 1,
  founder = TRUE,
  env = NULL,
  traits = NULL,
  immigrant_selection = FALSE,
  mutation_var = NULL,
  variance_selection = FALSE,
  loci = NULL,
  initial_mean = NULL
)
```

## Arguments

- genetic_var:

  Additive genetic variance of the optimum \\G\\, in squared units of
  the environment, one value or one per species (here and below, in the
  order of the species or named with them). For several traits (see the
  section Several traits), a covariance matrix with one row and column
  per trait, or a list with one per species, such as from
  [`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md).
  With `loci`, leave it out: the variance comes from the allele
  frequencies.

- ne_ratio:

  Ratio of effective to census population size \\\nu\\: one number
  greater than 0; `Inf` turns drift off.

- plasticity:

  Slope of the reaction norm b, one value or one per species: 0 for a
  fixed phenotype, 1 for a phenotype that tracks the environment fully
  around \\E_0\\. For several traits, one value, one per trait or a
  matrix of species x traits; the plastic response of each trait is to
  its own axis.

- env_var:

  Environmental (non-heritable) variance of the phenotype \\V_E\\, one
  value or one per species; for several traits, a covariance matrix (or
  one per species), which need not be proportional to `genetic_var`.

- steps_per_generation:

  Time steps per generation \\g\\: one number, 1 or more; selection and
  drift per step are divided by it; dispersal and demography are per
  step.

- founder:

  Should populations founded at a step start from the sampled mean of
  their founders (`TRUE`) or from the mean of their source (`FALSE`)?
  `TRUE` or `FALSE`.

- env, traits:

  The environment of each site (a vector, or a function of the step that
  returns one) and the traits of the species (from
  [`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md)).
  Filled in by
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md);
  needed only with
  [`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md).

- immigrant_selection:

  Should immigrants face viability selection in the site they reach
  before they mix with residents? `TRUE`, `FALSE` or `"two_class"`. With
  `FALSE` (the default), the immigrants from all sources join the
  population and the mean of the merged population is selected. With
  `TRUE`, the immigrants from each source arrive in proportion to the
  mean fitness of their source phenotype in the new site, relative to a
  perfectly adapted population (the same Gaussian as the growth rate,
  with the variance of the phenotypes), so that maladapted immigrants
  are filtered source by source, as individuals are in an
  individual-based model, and the mean and variance of the immigrants
  are those of the survivors. With several traits, the fitness is the
  multivariate Gaussian of the growth rate. Needs a spatially explicit
  landscape with `immigration = "poisson"`; also in
  [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md),
  where the gene flow that keeps populations together counts only the
  immigrants that survive. Used in the article "Replicating Leibold et
  al. (2019)". With `"two_class"`, the immigrants arrive in the numbers
  of the default but are selected as a distinct group before they merge
  with the residents, as in
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
  where immigrants reproduce with their own breeding values: from gene
  flow to the next selection step the residents and the immigrants of a
  population keep their own genetic means, each class has its mean
  Gaussian fitness in the site (the Gaussian of the growth rate, with
  the variance of the phenotypes) and its own response to selection, and
  the mean of the offspring is that of the two shifted classes, weighted
  by their numbers times their fitness. The growth rate of the
  population is the mean of those of the classes, weighted by their
  numbers, and the mean recorded after dispersal is that of the merged
  population, as with the default. The default, which merges the two
  before selection, gives maladapted immigrants the fitness and the
  response of the mixed mean, and so a smaller divergence among sites
  than
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
  when the optima of the sites are far apart. `"two_class"` works with
  implicit landscapes, any `immigration`, both kinds of `recruitment`
  and several traits (the multivariate Gaussian of the growth rate);
  with `recruitment = "lottery"` and `mortality` below 1, the adults
  that survive a step count as residents. Under weak selection with gene
  flow, `"two_class"` still gives less divergence than
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
  (20% less with G / (sigma^2 + P) = 0.05, m = 0.05 and optima 2 apart),
  because there the descendants of immigrants stay distinct for several
  generations and gene flow raises the genetic variance within sites
  above `genetic_var`; neither more classes nor a larger variance alone
  closes the gap (`data-raw/validation_two_class_weak.R`). With
  `steps_per_generation` above 1 the fitness weights of the classes
  apply in full at every step. With `trophic`, the classes also differ
  in their trophic fitness and response (see
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)).
  Not available with `loci`,
  [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)
  or
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md).

- mutation_var:

  `NULL` (the default) for a constant genetic variance, or the
  mutational variance \\V_m\\ added per generation, one value or one per
  species. Each population then carries its own genetic variance, which
  loses a fraction \\1 / (2 N_e)\\ and gains \\V_m\\ each generation
  (neutral mutation and drift, Lynch & Hill 1986), so that it approaches
  \\2 N_e V_m\\ in a population of constant size and stays low in small
  ones. Founders keep the variance of their sources times \\1 - 1 /
  (2k)\\ for \\k\\ founders, and gene flow averages the variances of
  residents and immigrants by their numbers. The variance between the
  means of residents and immigrants (or of sources) is not added, as if
  selection removed it, since selection does not otherwise act on the
  variance; without this choice, gene flow between diverged populations
  inflates the variance without bound. `genetic_var` is then the
  variance of the populations at the start and of seeds. Needs a finite
  `ne_ratio`; one trait only.

- variance_selection:

  With `mutation_var`, should stabilising selection also remove genetic
  variance? `FALSE` (the default) keeps the mutation-drift dynamics
  alone. `TRUE` or `"clonal"` removes each generation \\G^2 /
  (\sigma^2 + G + V_E)\\, the reduction of the genetic variance by
  Gaussian selection of width \\\sigma\\ on a phenotype of variance
  \\G + V_E\\ (Bulmer 1971), for good. This holds for clonal
  inheritance, as in the model of Urban & De Meester (2009); with
  mutation, the variance then settles near the balance between mutation
  and selection (Lande 1975; Turelli 1984) rather than at \\2 N_e V_m\\,
  and standing variation is eroded instead of carrying a load.
  `"sexual"` is the infinitesimal model with free recombination (Bulmer
  1971): the reduction is linkage disequilibrium \\d\\, which gains half
  of it each generation and loses half of itself to recombination, so
  that \\d\\ settles at \\-G^2 / (\sigma^2 + G + V_E)\\ and returns to
  zero when selection relaxes. The genic variance \\G - d\\ follows the
  mutation-drift dynamics, and \\G\\ is the genic variance plus \\d\\.
  Gene flow and founders mix \\d\\ as they mix \\G\\, and seeds carry
  none. The disequilibrium of each population at the last step is
  returned as `linkage_disequilibrium`.

- loci:

  `NULL` (the default) for the infinitesimal model of the steps above,
  or a list for a genetic architecture of a few loci of large effect,
  with `n`, the number of diploid loci with two alleles and additive
  effects; `effect`, the effect of one copy of allele 1 on the optimum,
  greater than 0; `mutation`, the probability that an allele changes
  into the other per generation, between 0 and 0.5, one value or one per
  species in the order of `traits`; and, optionally, `origin`, the
  optimum with allele 0 at every locus (0 by default). Each population
  then carries the frequency \\p_l\\ of allele 1 at each locus, and its
  genetic mean and variance follow from them under Hardy-Weinberg
  proportions and linkage equilibrium: \\\bar z = origin + 2 a \sum_l
  p_l\\ and \\G = 2 a^2 \sum_l p_l (1 - p_l)\\, with \\a\\ the `effect`.
  These take the place of the constant \\G\\ in growth and selection, so
  that the variance is lost when alleles fix and returns with mutation
  or gene flow. Selection changes each frequency by the formula of
  Wright (1937), \\\Delta p_l = (p_l (1 - p_l) / 2) \\ \partial \ln \bar
  W / \partial p_l\\, with the mean fitness of the growth rate above,
  \\\ln \bar W = -\ln(V) / 2 - d^2 / (2 V)\\, \\V = \sigma^2 + P\\ and
  \\d = E - p\\: \$\$\Delta p_l = p_l (1 - p_l) \left\[\frac{a d}{V} -
  \frac{a^2 (1 - 2 p_l)}{2 V} \left(1 -
  \frac{d^2}{V}\right)\right\].\$\$ The first term changes the mean and,
  summed over loci, is the response of Lande (1976). The second comes
  from \\G\\ in \\V\\: near the optimum it moves each locus towards the
  fixation of its commoner allele, so that stabilising selection removes
  variance until mutation balances it (Barton 1986), and far from the
  optimum (\\d^2 \> V\\) it favours variance. With every polymorphic
  locus at \\p_l = 1/2\\ the second term is zero. Mutation adds \\\mu
  (1 - 2 p_l)\\ per generation. Drift is a binomial sample of \\2 N_e\\
  alleles per locus, founders are a sample of \\2k\\ alleles from the
  frequencies of the immigrants, and gene flow and seeds mix frequencies
  by numbers. The pool of each species has the frequencies that give its
  optimum in `traits`, with the first loci fixed for allele 1, at most
  one locus at an intermediate frequency and the others fixed for allele
  0, so that it starts without variance when the optimum is a whole
  number of alleles; the optima must lie between `origin` and
  `origin + 2 * effect * n`. Populations at the start and seeds carry
  these frequencies. An optional `frequency` gives the frequencies of
  allele 1 in the pool instead (standing variation): one number between
  0 and 1, one per locus, or a matrix of species x loci; the optima in
  `traits` are then not used for the pool, whose mean is `origin` plus
  `2 * effect` times the sum of the frequencies. The frequencies at the
  last step are returned as `allele_frequency` and the variance that
  follows from them as `genetic_variance`. Not available with
  `mutation_var`, `variance_selection`, `immigrant_selection`, several
  traits or
  [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md).
  For
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
  with several traits, `effect` may be a matrix of loci x traits (see
  its section Several traits).

- initial_mean:

  `NULL` (the default), so that every population present at the start
  has the optimum of its species in `traits` as its genetic mean, or the
  genetic means at the start in each site: a matrix of sites x species,
  or with several traits an array of sites x species x traits. Rows and
  columns are matched to the sites and species by their names when the
  matrix has them, and by position otherwise; species left out and `NA`
  entries keep the optimum. Founders are sampled around these means as
  around the optimum (`founder`). Only the start changes: seeds and the
  populations that arrive later still come from the regional pool at the
  optimum. Use it to start from local adaptation, for example from the
  genetic means at the end of an earlier run, or from maladaptation.
  Species without genetic variance keep the optimum, so their entries
  must be `NA` or equal to it. Not available with `loci` or in
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md).

## Value

An `mc_evolution` object, to pass as `evolution`.

## Details

At each step, in the order of the model:

1.  **Seeds** carry the optimum of the species in `traits`, the mean of
    a regional pool that does not evolve. They mix with residents in
    proportion to their numbers; a population founded by seeds alone
    starts as below.

2.  **Phenotype and growth.** The phenotype is \\p = \bar z + b (E -
    E_0)\\, a linear reaction norm with slope `plasticity` (b) around
    the reference environment \\E_0\\, the mean environment of the sites
    at the first step. The plastic part is immediate and reversible:
    every individual, migrants included, grows with the phenotype of the
    site where it is. Growth is the mean fitness of a population whose
    phenotypes are normal around \\p\\ with variance \\P = G + V_E\\,
    under the Gaussian response of
    [`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md):
    \\r = r\_{max} \sqrt{\sigma^2 / (\sigma^2 + P)} \exp(-(E - p)^2 /
    (2(\sigma^2 + P)))\\. The variance widens the response and lowers
    its peak (the load); with \\P = 0\\ it is the response of
    [`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md).

3.  **Selection and drift**, in each population present after
    reproduction (\\N \> 0\\): \$\$\Delta \bar z = \frac{1}{g}
    \frac{G}{\sigma^2 + P} (E - p) + \epsilon, \quad \epsilon \sim
    N\left(0, \frac{G}{g N_e}\right), \quad N_e = \nu N,\$\$ the
    response to Gaussian stabilising selection of Lande (1976), with
    additive genetic variance \\G\\ (`genetic_var`), phenotypic variance
    \\P = G + V_E\\ (`env_var`), the niche breadth \\\sigma\\ of the
    species as the width of the fitness function, \\g\\ steps per
    generation (`steps_per_generation`) and the ratio \\\nu\\ of
    effective to census size (`ne_ratio`), the same fitness function as
    in growth. \\G\\ is constant: it does not erode with drift nor grow
    when divergent populations mix.

4.  **Gene flow.** After dispersal, the genetic mean of a population is
    the mean of residents and immigrants weighted by their numbers.
    Immigrants carry the mean of the populations they come from,
    weighted by the emigrants each sends through the dispersal kernel
    (or, on spatially implicit landscapes, by the emigrants of all other
    sites). A population with no residents after reproduction and
    emigration (absent, or lost all its members) is founded by its \\k\\
    immigrants: with `founder = TRUE`, their mean is drawn from \\N(\bar
    z\_{in}, (G + V_B)/k)\\, the sampling of a few individuals, where
    \\V_B\\ is the variance among the means of their sources, weighted
    as above. Populations present at the start and those founded by
    seeds alone are drawn in the same way around the optimum of the
    species. Immigrants into a population with residents carry the
    expected mean of their sources, without sampling noise. The
    phenotype recorded after dispersal (`phenotype` in the output) mixes
    residents and immigrants still carrying the plastic response to
    their site of origin, as when individuals are sampled right after
    dispersal; it does not enter the dynamics.

5.  Populations lost to extirpation, competition or the `pool` lose
    their mean.

Species with \\G = 0\\ keep the optimum of the species exactly and draw
no random numbers, so with `genetic_var = 0`, `env_var = 0` and
`plasticity = 0` the abundances are the same as without evolution for
the same seed. With
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md),
growth rates come from `env` and `traits` of `evolution`, and `r` only
sets the numbers of sites and species.

Two cases have known answers, checked in the tests of the package. A
population alone, without selection (very wide niche) and of constant
size \\N\\, accumulates a variance of \\G t / (\nu N)\\ after \\t\\
generations (Lande 1976). Two populations of the same size in
environments \\E_1\\ and \\E_2\\, exchanging a share \\m\\ of
individuals each generation, with selection \\a = G / (\sigma^2 + P)\\
and no drift, reach the divergence \\d^\* = (1 - 2m) a (E_1 - E_2) /
(1 - (1 - 2m)(1 - a))\\, which follows from the recursion of the steps
above.

With a bank of dormant individuals (`dormancy`; see
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)),
the bank of each population carries its own genetic state, which pools
with that of the active individuals at the start of each step, weighted
by their numbers, and slows the response to selection: the genetic mean
and, with the options below that have them, the genetic variance
(`mutation_var`), the linkage disequilibrium
(`variance_selection = "sexual"`), the allele frequencies (`loci`) or
the vector of means (several traits). With
`immigrant_selection = "two_class"` the bank counts as residents.

With consumers (`trophic`; see
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)),
the environment does not select the consumers, whatever the option
below, and the attack rates can depend on the evolving traits
(`trait_attack`): trophic selection then changes the means, of one trait
or several, and the allele frequencies of `loci`, but not the genetic
variance of `variance_selection`, and it does not filter the immigrants
of `immigrant_selection = TRUE`. With `recruitment = "lottery"`,
consumers stay outside the microsites, and the adults of basal species
that survive a step receive the trophic response too, since being eaten
selects them. With `dispersal_rule = "habitat_selection"`, an emigrant
compares the sites by its own prospects, with the genetic state of its
population and the phenotype that it would express in each site, and
gene flow follows the emigrants that settle, with every option below
(see the section on habitat selection of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)).

## Several traits

With a niche of several environmental axes (a list of `traits` and an
`env` with one column per axis in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)),
each population has a vector of genetic means, one trait per axis: the
optimum on that axis. `genetic_var` and `env_var` are then covariance
matrices \\G\\ and \\E\\, with \\P = G + E\\. The niche breadths make
the diagonal matrix \\\Omega\\ of Gaussian selection, and growth and the
response to selection are the multivariate versions of the steps above
(Lande 1979): \$\$r = r\_{max} \sqrt{\frac{\|\Omega\|}{\|\Omega + P\|}}
\exp\left(-\frac{1}{2} d^\top (\Omega + P)^{-1} d\right), \quad \Delta
\bar z = \frac{1}{g} G (\Omega + P)^{-1} d + \epsilon, \quad \epsilon
\sim N\left(0, \frac{G}{g N_e}\right),\$\$ with \\d\\ the difference
between the environment and the phenotype on each axis and \\r\_{max}\\
the product over axes. An axis with an infinite niche breadth
(`sigma = Inf`) exerts no selection: its trait, such as a shape that
does not affect growth, changes only through its genetic covariance with
the selected traits and through drift, the correlated response of Lande
(1979). Founders draw their means from \\N(\bar z\_{in}, G / k)\\ plus
the variance among their sources trait by trait. The environment can
change on every axis (`env_time` as a list of matrices), and
[`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)
takes several traits in the same way. With \\G = 0\\ the abundances are
those without evolution for the same seed.

A list of `traits` from
[`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md)
adds a correlation \\R\\ between the axes of the niche of each species:
\\\Omega = D R D\\, with \\D\\ the diagonal matrix of the niche
breadths, takes the place of the diagonal matrix in the growth rate, in
the response to selection and in the fitness of immigrants
(`immigrant_selection`), so that the cost of the phenotypic variance,
\\\sqrt{\|\Omega\| / \|\Omega + P\|}\\, and the selection gradient,
\\(\Omega + P)^{-1} d\\, come from the same Gaussian. With \\G = E = 0\\
the growth rate is that of
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md)
with the same correlation, and with \\R\\ the identity the results are
those of independent axes for the same seed. With axes of infinite
breadth, \\\Omega\\ is the inverse of the block of \\(D R D)^{-1}\\ of
the other axes.

## References

Lande, R. (1976). Natural selection and random genetic drift in
phenotypic evolution. *Evolution*, 30, 314–334.
[doi:10.1111/j.1558-5646.1976.tb00911.x](https://doi.org/10.1111/j.1558-5646.1976.tb00911.x)

Lande, R. (1979). Quantitative genetic analysis of multivariate
evolution, applied to brain:body size allometry. *Evolution*, 33,
402–416.
[doi:10.1111/j.1558-5646.1979.tb04694.x](https://doi.org/10.1111/j.1558-5646.1979.tb04694.x)

Bulmer, M. G. (1971). The effect of selection on genetic variability.
*The American Naturalist*, 105, 201–211.
[doi:10.1086/282718](https://doi.org/10.1086/282718)

Lande, R. (1975). The maintenance of genetic variability by mutation in
a polygenic character with linked loci. *Genetical Research*, 26,
221–235.
[doi:10.1017/S0016672300016037](https://doi.org/10.1017/S0016672300016037)

Turelli, M. (1984). Heritable genetic variation via mutation-selection
balance: Lerch's zeta meets the abdominal bristle. *Theoretical
Population Biology*, 25, 138–193.
[doi:10.1016/0040-5809(84)90017-0](https://doi.org/10.1016/0040-5809%2884%2990017-0)

Lynch, M. & Hill, W. G. (1986). Phenotypic evolution by neutral
mutation. *Evolution*, 40, 915–935.
[doi:10.1111/j.1558-5646.1986.tb00561.x](https://doi.org/10.1111/j.1558-5646.1986.tb00561.x)

Wright, S. (1937). The distribution of gene frequencies in populations.
*Proceedings of the National Academy of Sciences*, 23, 307–320.
[doi:10.1073/pnas.23.6.307](https://doi.org/10.1073/pnas.23.6.307)

Barton, N. H. (1986). The maintenance of polygenic variation through a
balance between mutation and stabilizing selection. *Genetical
Research*, 47, 209–216.
[doi:10.1017/S0016672300023156](https://doi.org/10.1017/S0016672300023156)

## See also

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`coexistence_mechanisms()`](https://provetelab.org/comdynamite/reference/coexistence_mechanisms.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md),
[`critical_rate()`](https://provetelab.org/comdynamite/reference/critical_rate.md),
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md),
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md),
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md),
[`incipient_rates()`](https://provetelab.org/comdynamite/reference/incipient_rates.md),
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
[`loci_effects_for_G()`](https://provetelab.org/comdynamite/reference/loci_effects_for_G.md),
[`logistic_gradients()`](https://provetelab.org/comdynamite/reference/logistic_gradients.md),
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md),
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md),
[`persistence()`](https://provetelab.org/comdynamite/reference/persistence.md),
[`range_history()`](https://provetelab.org/comdynamite/reference/range_history.md),
[`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md),
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
[`simulate_logistic()`](https://provetelab.org/comdynamite/reference/simulate_logistic.md),
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
[`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md),
[`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md),
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md),
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md),
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)

## Examples

``` r
set.seed(1)
ls <- landscape_implicit(20)
tr <- treeshapesim::sim_tree_shape(10)
traits <- species_traits(tr)
sim <- simulate_metacommunity(ls, traits, competition_matrix(tr, "phylo"),
                              dispersal = 0.001, n_steps = 300,
                              evolution = evolution_control(genetic_var = 4, ne_ratio = 0.5))
# local genetic means follow the environment of each site
head(sim$evolution$genetic[, 1:4])
#>             t1       t2       t3       t4
#> site1 33.82137 35.20115       NA 19.62512
#> site2 41.21913       NA 37.06979 23.92967
#> site3 57.64955 65.25984 57.58140 48.50037
#> site4 88.43806 91.00418 92.88088       NA
#> site5 28.77965 67.32722       NA 13.15587
#> site6 85.50623 91.24391 89.18069       NA
```
