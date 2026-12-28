# Simulate a metacommunity

Runs the process-based model of Thompson et al. (2020) on a landscape.
At each time step, abundances are drawn as \\N' \sim \mathrm{Poisson}(r
N / (1 + N \alpha'))\\, where \\r\\ holds the growth rates of each
species at each site
([`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md))
and \\\alpha\\ the competition coefficients
([`competition_matrix()`](https://provetelab.org/comdynamite/reference/competition_matrix.md)).
Each individual then emigrates with probability `dispersal`, and
emigrants are redistributed among sites:

## Usage

``` r
simulate_metacommunity(
  landscape,
  traits,
  alpha,
  dispersal = 0.01,
  n_steps = 1000,
  env_time = NULL,
  seed_steps = seq(10, 100, 10),
  seed_mean = 0.5,
  record_steps = NULL,
  extirpation = 0,
  pool = NULL,
  initial = NULL,
  immigration = c("poisson", "multinomial"),
  env = NULL,
  evolution = NULL,
  disturbance = 0,
  pool_from = NULL,
  recruitment = c("beverton_holt", "lottery"),
  microsites = NULL,
  mortality = 1,
  dispersal_time = NULL,
  kernels = NULL,
  kernel_step = NULL,
  kernel_group = NULL,
  dispersal_site = NULL,
  disturbance_sensitivity = 1,
  trophic = NULL,
  dormancy = NULL,
  dispersal_rule = c("passive", "habitat_selection"),
  disperser_survival = 1,
  counterfactual = NULL,
  habitat_time = NULL
)
```

## Arguments

- landscape:

  An `mc_landscape` object.

- traits:

  Species traits from
  [`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md),
  or, for a niche with several environmental axes, a list of them, one
  per column of `env`, with the same species; see
  [`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md).

- alpha:

  Competition matrix from
  [`competition_matrix()`](https://provetelab.org/comdynamite/reference/competition_matrix.md).
  Species are matched to the rows of `traits` by name, or by position if
  `alpha` has no names.

- dispersal:

  Emigration probability, between 0 and 1: one value or one per species,
  in the order of `traits` or named with the species, as in every
  argument with one value per species; arguments with one value or row
  per site may be named with the sites (`site1`, `site2`, ...).

- n_steps:

  Number of time steps, one whole number, 1 or more.

- env_time:

  Optional matrix (sites x `n_steps`) with the environment at each step,
  e.g. from
  [`env_over_time()`](https://provetelab.org/comdynamite/reference/env_over_time.md).
  If `NULL`, the environment of the landscape is constant. With `env`
  (several axes), a list with one such matrix per column of `env`
  (matched by name when named), or an array of sites x steps x axes.

- seed_steps:

  Steps at which individuals are added during colonisation, a numeric
  vector without `NA` (`numeric(0)` for none).

- seed_mean:

  Mean number of individuals of each species added to each site at each
  seeding step (and at the start), finite numbers, 0 or more: one value,
  or one per species (in the order of the species of `traits`), for
  colonisation from a region where some species are commoner than others
  (species born by speciation get none). With lineages from
  [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
  give the `seed_mean` that it returns, which divides the seeds of each
  species among its lineages; seeds with another `seed_mean` are an
  error.

- record_steps:

  Optional steps at which abundances are recorded, a numeric vector
  without `NA`; steps outside 1 to `n_steps` are dropped.

- extirpation:

  Probability that a population is lost at each time step, between 0 and
  1: one value or one per species. With lineages from
  [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
  the lineages of a species in a site are lost together, here and with
  `disturbance_sensitivity`.

- pool:

  Optional matrix (sites x species), logical or 0/1, with the sites
  where each species can occur.

- initial:

  Optional matrix (sites x species) of abundances or 0/1 presences at
  the start, only where `pool` allows.

- immigration:

  How emigrants reach other sites on spatially explicit landscapes:
  `"poisson"` (the default, as in the code of Thompson et al. 2020) or
  `"multinomial"`, which conserves them and is recommended for low
  dispersal (see Details). Spatially implicit landscapes are always
  multinomial.

- env:

  Optional environmental axes of each site, a matrix or data frame with
  one row per site and one column per element of `traits` (such as the
  `env` of several landscapes on the same grid). Needed when `traits` is
  a list; replaces the `env` of `landscape`. With `env_time`, it gives
  the axes (names and number), and the environment of each step comes
  from `env_time`. Columns without names take the names of `traits`, or
  `axis1`, `axis2`, ...

- evolution:

  Optional settings from
  [`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
  for the evolution of the niche optimum within each population:
  selection by the local environment, drift, gene flow, founder sampling
  and plasticity. `NULL` (the default) keeps the optimum of each species
  in all its populations, as before. With a niche of several axes, one
  trait evolves per axis, with covariance matrices \\G\\ and \\E\\ (see
  the section Several traits of
  [`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
  and
  [`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md));
  a correlation between the axes of the niche
  ([`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md))
  enters growth and selection. It stops with species that are lineages
  from
  [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md):
  each lineage would evolve its own optimum, and the lineages of a
  species must share it.

- disturbance:

  Probability that a site is disturbed at each time step, losing all its
  populations unless `disturbance_sensitivity` is below 1: one value (0,
  the default, for none), or a matrix of sites x steps with the
  probability of each site at each step, for disturbances that vary in
  space and time, such as the seasonal floods of
  [`river_floods()`](https://provetelab.org/comdynamite/reference/river_floods.md).

- pool_from:

  Optional matrix (sites x species) with the first step at which each
  species can occur in each site (1 for the start), for example to open
  a new site to two species at different times, as in the
  colonisation-time experiments of Urban & De Meester (2009). Combined
  with `pool`. Until then, seeds of that species do not establish there
  and the site is not a destination of its emigrants: those that would
  go there stay in their site, so that a closed site is not a sink
  (sites outside `pool` are).

- recruitment:

  How populations grow at each step: `"beverton_holt"` (the default),
  the Beverton-Holt competition of Thompson et al. (2020), or
  `"lottery"`, recruitment into a fixed number of microsites per site,
  as in the individual-based models of Urban & De Meester (2009) and
  Leibold et al. (2019). With a lottery, each adult survives the step
  with probability `1 - mortality`; adults produce Poisson offspring
  with mean equal to their growth rate (fecundity times the fitness of
  their phenotype, so that selection acts on recruits); offspring
  emigrate with probability `dispersal`; and the microsites left vacant
  by the survivors in each site are filled by a draw without replacement
  among the offspring present there (local and immigrant), so that
  emigration costs the site of origin little while offspring outnumber
  the vacancies. Competition is through the shared microsites, so
  `alpha` is not used. With `evolution`, one trait or several (a list of
  `traits`), with `steps_per_generation = 1`: drift acts on the
  survivors and on the recruits, which are samples of the adults and of
  the offspring. With `trophic`, the microsites limit basal species only
  and consumers stay outside them (see the section on recruitment by
  lottery of
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)).
  Not available in
  [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md).

- microsites:

  With `recruitment = "lottery"`, the number of microsites of each site
  (one value or one per site), whole numbers, 1 or more. `initial` must
  fit in them (with `trophic`, counting basal species only); seeds take
  vacant microsites by lottery with the residents. In the colonisation
  history, `immigrants` and the migrant load count immigrant recruits,
  and `propagule` the individuals of a new population after recruitment.

- mortality:

  With `recruitment = "lottery"`, the probability that an adult dies at
  each step, whatever its phenotype, one number greater than 0 and up to
  1: 1 (the default) for discrete generations, lower values for
  overlapping generations, with a generation time of about
  `1 / mortality` steps. With `evolution`, selection, mutation and the
  loss of variance to selection act on recruits, so that their effect
  per step scales with the share of recruits in the population; drift
  comes from the sampling of both survivors and recruits, so that it
  approaches that of a Moran model at low mortality; founders are
  sampled once, when they recruit; `steps_per_generation` must stay 1.

- dispersal_time:

  Optional change of emigration through time: a vector with one
  multiplier of `dispersal` per step (probabilities above 1 are set to
  1), or a matrix with one row per step and one column, or one per
  species, of emigration probabilities. For example, a dispersal pulse
  during floods or a breeding migration in some steps. `NULL` (the
  default) keeps `dispersal` at every step.

- kernels, kernel_step:

  Optional change of the routes of dispersal through time: `kernels` is
  a list of dispersal matrices (sites x sites, e.g. from
  [`dispersal_kernel()`](https://provetelab.org/comdynamite/reference/dispersal_kernel.md)
  or the `dispersal` of other landscapes on the same sites; rows are
  rescaled to sum to 1 and the diagonal is ignored), and `kernel_step`
  gives, for each step, the index or name of the matrix used. For
  example, a matrix of connected ponds for flood steps and one of
  isolated ponds for dry steps. Only for spatially explicit landscapes;
  `NULL` (the default) keeps the dispersal matrix of `landscape`.

- kernel_group:

  Optional routes of dispersal by group of species: one group per
  species, given as a column name or index of `kernel_step`, which is
  then a matrix with one row per step and one column per group, holding
  the index or name of the matrix of `kernels` used by that group at
  that step. For example, long-distance migrants and sedentary fish of
  the same river, each with a matrix for high and one for low water. A
  run in which every group uses the same matrix gives the same results
  as a vector `kernel_step`, except that with
  `immigration = "multinomial"` the random numbers may be drawn in
  another order. With `evolution` (one or several traits, with or
  without immigrant selection), gene flow follows the routes of each
  species. `NULL` (the default) for one route for all species.

- dispersal_site:

  Optional change of emigration among sites: a matrix with one row per
  site and one column per step of multipliers of the emigration
  probability (probabilities above 1 are set to 1), applied on top of
  `dispersal` and `dispersal_time`. For example, a dispersal pulse only
  in the floodplain at high water. `NULL` (the default) for the same
  emigration at every site.

- disturbance_sensitivity:

  Probability that a population is lost when its site is disturbed,
  between 0 and 1: one value or one per species. 1 (the default) removes
  all the populations of a disturbed site, as without this argument;
  lower values let species that resist the disturbance (for instance
  drought-tolerant or air-breathing fish when a lake dries out) keep
  their populations.

- trophic:

  Optional settings from
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
  that make some species consumers of others. With `evolution`, the
  attack rates can depend on the evolving trait (`trait_attack`). With
  `recruitment = "lottery"`, consumers stay outside the microsites,
  which limit basal species only; `basal = "ricker"` is then an error.
  `dispersal_rule = "habitat_selection"` needs `trophic` with
  `deterministic = TRUE`.

- dormancy:

  Optional settings from
  [`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)
  for a local bank of dormant individuals in each population. Not
  available with a lottery, by design (see
  [`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)).
  With `evolution`, the bank keeps its own genetic state (the mean of
  the optimum and, with the options of
  [`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
  that have them, the genetic variance, the linkage disequilibrium, the
  allele frequencies or the means of several traits), which pools with
  that of the active individuals at each step.

- dispersal_rule:

  How the emigrants of a species settle: `"passive"` (the default), in
  the sites they reach, or `"habitat_selection"`, after McPeek et al.
  (2024): the emigrants that go from site \\i\\ to site \\j\\ (through
  the dispersal matrix, or to every other site equally in an implicit
  landscape) settle in \\j\\ only if the per capita growth rate of their
  species there is strictly greater than in \\i\\, and otherwise return
  to \\i\\. The rate compared is the expected per capita change of the
  species at the next step (growth, competition and, with `trophic`,
  consumption), from the abundances of all species after reproduction
  and before dispersal, so that species with the same parameters have
  the same rate (see
  [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md)).
  The engine reproduces and then disperses, whereas McPeek et al. (2024)
  disperse and then regulate the populations: the sequence of events is
  the same and only the census differs, since the abundances returned
  here are those after dispersal and theirs those after regulation.
  Habitat selection works on expected flows, so it needs `trophic` with
  `deterministic = TRUE` (an `attack` matrix of zeros for species
  without consumers) and stops otherwise, by design; for the same reason
  a lottery must be the mean-field one of `deterministic = TRUE`. With
  `pool_from`, a site closed to a species is not a destination: the
  emigrants that would head there do not leave and do not pay
  `disperser_survival`. With `evolution`, an emigrant compares its own
  prospects and not those of the residents, and with
  `recruitment = "lottery"` the dispersers are the offspring before
  recruitment; both rules are given in the section on habitat selection
  of
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md).
  With `dormancy`, an emigrant that settles is active at the next step
  with the germination probability \\g\\ of that step and otherwise
  stays dormant and survives with probability \\s\\, so the rate
  compared is \\g w + (1 - g) s\\, where \\w\\ is the per capita change
  of the active individuals, with competition from the active part \\g
  (N + D)\\ of the population and its bank.

- disperser_survival:

  Probability that an emigrant survives dispersal, between 0 and 1: one
  value or one per species. With habitat selection, the emigrants that
  return to their site pay it too, as the cost of testing another site.
  In runs with random draws, the immigrants that survive are a binomial
  draw; with 1 (the default) nothing is drawn and results are as before.

- counterfactual:

  Optional settings from
  [`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md),
  which switch off local adaptation, immigration, gene flow or
  colonisation from one step on, for
  [`rescue_partition()`](https://provetelab.org/comdynamite/reference/rescue_partition.md).
  `NULL` (the default) changes nothing. The output then holds them as
  `counterfactual`, with the cells occupied at that step.

- habitat_time:

  Optional loss (and restoration) of habitat through time: a logical
  matrix with one row per site and one column per step, `TRUE` where the
  site is habitat, or a function of the step that returns one such value
  per site (as `env` may be). At a step where a site is not habitat, its
  populations (and its dormant bank) are gone at the end of the step,
  after they have sent out their emigrants, and the seeds and immigrants
  that would reach it die on the way, so the flows to the other sites do
  not change and the loss of habitat also costs dispersers. With
  `dispersal_rule = "habitat_selection"`, emigrants do not choose a site
  that is not habitat. A site that becomes habitat again is open to
  colonisation. For example, deforestation during the run, whose effect
  on rescue
  [`rescue_partition()`](https://provetelab.org/comdynamite/reference/rescue_partition.md)
  can measure. Routes between sites are changed through time with
  `kernels` and `kernel_step`. `NULL` (the default) keeps every site as
  habitat.

## Value

An `mc_sim` object: a list with `abundance` (sites x species matrix at
the last step), `history` (sites x species x recorded steps array, or
`NULL`), and the `landscape`, `traits`, `alpha`, `dispersal`,
`extirpation` and `pool` used, `env` when given, and `tree` when the
traits came from
[`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md)
with a tree, the colonisation history (`arrival`, `propagule`,
`immigrants`, `migrant_load`; see the section Colonisation history),
`n_steps`, and the settings `dispersal_time`, `kernels` (rescaled),
`kernel_step`, `kernel_group`, `dispersal_site`, `habitat_time`,
`disturbance_sensitivity` (one per species), `disturbance`,
`recruitment`, `microsites`, `mortality`, `dispersal_rule` and
`disperser_survival`. With `dormancy`, also the dormant individuals at
the last step (`bank`, sites x species) and at `record_steps`
(`bank_history`); `abundance` and `history` then hold the active
individuals. With `evolution`, also `evolution`, a list with the genetic
mean of the optimum in each population (`genetic`), the plastic part of
its phenotype at the last step (`plastic`), the phenotype after
dispersal (`phenotype`, which mixes residents and immigrants), the
genetic means and the environment at `record_steps` (`history`,
`environment_history`), the steps since the environment of each site
last changed on any axis (`since_change`, a list with `end`, one value
per site at the last step, and `history`, sites x recorded steps; 0 in
the step of a change and the step itself where the environment never
changed), the per capita growth rate of the niche that each population
had in each step of `record_steps` (`growth_history`, sites x species x
recorded steps, the rate of an immigrant at the mean of the pool where
the species was absent, `NA` for species out of the run), the reference
environment and the settings, and, with `mutation_var`, the genetic
variance of each population at the last step (`genetic_variance`); `NA`
where a population is absent. With `loci`, `allele_frequency` is an
array of sites x species x loci with the frequency of allele 1 at each
locus in each population at the last step, `NA` where a population is
absent, and `genetic_variance` is the variance that follows from them.
With `dormancy`, also the genetic mean of the bank of each population at
the last step (`bank_genetic`, `NA` where the bank is empty) and at
`record_steps` (`bank_history`), with the traits as a third dimension
when there are several, and, with the options that have them, the
genetic variance (`bank_genetic_variance`), the linkage disequilibrium
(`bank_linkage_disequilibrium`) and the allele frequencies
(`bank_allele_frequency`) of the banks at the last step. With several
evolving traits, `genetic`, `plastic` and `phenotype` are arrays of
sites x species x traits, `history` has the recorded steps as a fourth
dimension, and `genetic_var`, `env_var` (one matrix per species) and
`plasticity` (species x traits) are kept. With a niche of several axes,
[`as_mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
keeps every axis (`env` and one `optimum_` column of traits per axis),
while
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md)
uses the first axis unless given `trait` and `env`, and
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md)
needs a single axis unless the traits evolved (`source = "evolution"`,
one column per trait).

## Details

- spatially implicit landscapes
  ([`landscape_implicit()`](https://provetelab.org/comdynamite/reference/landscape_implicit.md)):
  the emigrants of each species are distributed multinomially, each site
  receiving them with probability proportional to the number of
  emigrants from the other sites (a uniform kernel; an individual may
  return to its own site);

- spatially explicit landscapes
  ([`landscape_grid()`](https://provetelab.org/comdynamite/reference/landscape_grid.md)):
  the number of immigrants of each species at each site is drawn from a
  Poisson distribution whose mean is the expected flow of emigrants
  through the dispersal kernel. This approximation does not conserve the
  number of dispersing individuals exactly, but has the right
  expectation. The code of Thompson et al. (2020) does the same. Few
  emigrants may then produce no immigrant, so with `extirpation` and low
  dispersal, recolonisation is rarer than in mcomsimr, which conserves
  dispersers. With `immigration = "multinomial"`, the emigrants of each
  species at each site are instead distributed among the other sites
  multinomially, with the probabilities of the kernel, which conserves
  them. It costs about as much as the Poisson draw at low dispersal and
  up to 20 times more at high dispersal, where the two give nearly the
  same results. Use it for low dispersal (below about 0.01), especially
  with `extirpation` or an environment that changes in time
  (`env_time`), and for studies of long-term persistence: against
  mcomsimr with an environment from
  [`env_space_time()`](https://provetelab.org/comdynamite/reference/env_space_time.md),
  the Poisson draw gave 16% to 26% lower local richness at dispersal
  0.001 on a grid, and the multinomial draw 6% or less, of either sign
  (see the validation article on the package website).

After dispersal, each population is lost with probability `extirpation`,
independently of its size. Thompson et al. (2020) used 0.002 in their
competition-colonisation scenario and no extirpation in the others. With
`disturbance`, each site then loses all its populations at once with
that probability, as the patch extinctions of Leibold et al. (2019); the
site is recolonised by dispersal.

During colonisation, Poisson(`seed_mean`) individuals of every species
are added to every site at each of the `seed_steps`. After the last of
these, species absent from all sites can never return and are no longer
computed.

Distributions from elsewhere, such as ranges, biogeographic
reconstructions or the output of gen3sis, enter as `pool` and `initial`.
With `pool`, a species can only occur where its value is `TRUE` (or 1):
seeds go only there, and individuals that disperse to other sites are
lost, as in a hostile matrix. A species without any site in `pool` dies
out. `initial` replaces the first draw of Poisson(`seed_mean`)
individuals with given abundances, or with one individual where a matrix
of presences has 1; seeding still follows `seed_steps`, so use
`seed_steps = numeric(0)` to start from `initial` alone. Both take one
row per site and one column per species, named by species. Rows are
matched by name when they have names (`site1`, `site2` and so on in
`simulate_metacommunity()`) and by position otherwise. Without them,
results with the same seed are the same as before they existed. A tree
from elsewhere, such as one simulated with gen3sis or a model of
state-dependent diversification, enters through
[`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md);
drop extinct lineages first, since they have no distribution.

## Colonisation history

The simulation records, for every population (a species at a site)
present at the last step, when and how it was founded, for
arrival-dependent trait deviations in
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md)
(founder effects and monopolization):

- `arrival`, the step at which the population was last founded: the
  first step at whose end it is present after being absent at the end of
  the previous one. Populations present at the end of step 1, from
  `initial` or the first draw of seeds, have arrival 1; a population
  lost to extirpation or competition and founded again gets the step of
  the new arrival.

- `propagule`, the number of founders: the seeds (or `initial`
  individuals) and immigrants that reached the site at the step of
  arrival.

- `immigrants`, the number of immigrants and seeds that reached the
  population after its arrival.

- `migrant_load`, the sum over the steps since arrival of the share of
  the population made up of newcomers: immigrants over the abundance
  after dispersal, plus seeds over the abundance before reproduction.
  Each newcomer carries the species mean, so under complete mixing a
  deviation of the population shrinks by a factor \\1 - m_t \approx
  e^{-m_t}\\ at a step where newcomers make up a share \\m_t\\, and by
  about \\e^{-L}\\ over the steps with migrant load \\L\\.

Each is a sites x species matrix, `NA` for populations absent at the
last step. Recording them takes no random draws, so abundances are the
same as without them for the same seed.
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md)
returns them as a table.

## Article and archived code

The article of Thompson et al. (2020) and the code archived with it
([doi:10.5281/zenodo.3708350](https://doi.org/10.5281/zenodo.3708350) )
differ in points that change results. Beta is gamma / alpha in the code
and in their figures, but gamma - alpha in their Table 1. Their
environment is converted to ranks, so it is uniform between 0 and 1, and
the lowest dispersal is 0.00001, not 0.0001. Emigrants are Poisson in
the code and binomial in the article, which comdynamite follows. In
their competition-colonisation scenario, the code also halves the
immigrants. See the article "Validating the model of Thompson et al.
(2020)" on the package website for the complete list.

## References

Thompson, P. L., Guzman, L. M., De Meester, L., Horváth, Z., Ptacnik,
R., Vanschoenwinkel, B., Viana, D. S., & Chase, J. M. (2020). A
process-based metacommunity framework linking local and regional scale
community ecology. *Ecology Letters*, 23, 1314–1329.
[doi:10.1111/ele.13568](https://doi.org/10.1111/ele.13568)

Urban, M. C., & De Meester, L. (2009). Community monopolization: local
adaptation enhances priority effects in an evolving metacommunity.
*Proceedings of the Royal Society B*, 276, 4129–4138.
[doi:10.1098/rspb.2009.1382](https://doi.org/10.1098/rspb.2009.1382)

Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., &
Vanoverbeke, J. (2019). Regional neutrality evolves through local
adaptive niche evolution. *Proceedings of the National Academy of
Sciences*, 116, 2612–2617.
[doi:10.1073/pnas.1808615116](https://doi.org/10.1073/pnas.1808615116)

McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The
evolution of passive dispersal versus habitat selection have differing
emergent consequences in metacommunities. *Philosophical Transactions of
the Royal Society B*, 379, 20230126.
[doi:10.1098/rstb.2023.0126](https://doi.org/10.1098/rstb.2023.0126)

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
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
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
[`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md),
[`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md),
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md),
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md),
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)

## Examples

``` r
set.seed(1)
ls <- landscape_implicit(30)
tr <- treeshapesim::sim_tree_shape(20)
sim <- simulate_metacommunity(ls, species_traits(tr),
                              competition_matrix(tr, "phylo"),
                              dispersal = 0.01, n_steps = 200)
sim
#> <mc_sim> 30 sites x 20 species
#> species persisting: 18 of 20 
#> mean local richness: 7.03 
# a niche with two environmental axes
ls2 <- landscape_implicit(30)
niche2 <- species_traits(tr, rmax_range = c(1, 1))
sim2 <- simulate_metacommunity(ls, list(species_traits(tr), niche2),
                               competition_matrix(tr, "phylo"), n_steps = 200,
                               env = cbind(ls$env, ls2$env))
```
