# Settings for a dormant bank in a metacommunity

Gives each population of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
or
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
a local bank of dormant individuals (seeds, eggs, cysts), as in the
metacommunity model with seed banks of Wisnoski & Shoemaker (2022),
which extends that of Thompson et al. (2020). At the start of each step,
the individuals of a population, active and dormant, become active with
probability \\g\\ (`germination`), and those that stay dormant survive
in the bank with probability \\s\\ (`survival`): \$\$G \sim
\mathrm{Binomial}(N + D, g), \qquad D' \sim \mathrm{Binomial}(N + D - G,
s).\$\$ Only the active individuals \\G\\ grow, compete, are eaten,
disperse and are lost to extirpation; the bank does not disperse (a
trade-off between dormancy and dispersal, the negative covariation of
Wisnoski et al. 2019) and is not counted in the abundances, which remain
those of the active individuals after growth and dispersal. The bank is
returned separately as `bank` (and `bank_history` with `record_steps`).

For consumers of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
`cue_half` makes germination depend on food, as in predators whose
resting cysts hatch when prey arrive: the probability becomes \\g F /
(F + K)\\, where \\F = \sum_j a\_{ij} N_j\\ is the encounter rate with
the active prey of the site at the start of the step and \\K\\ is
`cue_half`, so that nothing hatches without prey. When a site is
disturbed, each dormant population is lost with probability
`bank_disturbance`: 0 (the default) keeps the bank, as in disturbances
that kill only active individuals (Wisnoski et al. 2019), and 1 removes
it, as when a habitat is replaced.

With `env_cue = TRUE`, germination also depends on the environment, as
when rain, hydroperiod or temperature cue the end of dormancy: the
probability that an individual of species \\i\\ becomes active at site
\\x\\ in step \\t\\ is \$\$g_i(x, t) = g\_{\min} + (g_i - g\_{\min})
f_i(E(x, t)),\$\$ where \\f_i\\ is the niche response of the species
used for growth, scaled to a maximum of 1 (its growth rate divided by
`r_max`), \\E(x, t)\\ is the environment of the site in that step (from
`env_time` when it changes), and \\g\_{\min}\\ is `germination_min`.
Species then differ in the steps in which they leave the bank, and a
long-lived bank (high `survival`) buffers the years in which they do
not, the two ingredients of the storage effect (Chesson 2000) that come
from recruitment. With `evolution`, the cue still follows the optimum
and the breadth of the species in `traits`, not the genetic mean, the
plasticity or the variance of each population, so that germination does
not evolve and stops matching growth where populations diverge from the
optimum of the species. The cue needs the niche traits, so it works with
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
and not with
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
called directly, which receives growth rates rather than niches, so that
the niche response that scales germination is not defined there; with a
food cue as well (`cue_half`), the two factors multiply.

The bank does not work with `recruitment = "lottery"`, by design: it
takes individuals out of the population at the start of each step, which
in the lottery would free the microsites of adults, and the lottery
already has a stage that stores recruitment through good and bad steps,
the adults that survive (`mortality` below 1). A bank of propagules that
compete for microsites would be a different model. With
`dispersal_rule = "habitat_selection"`, emigrants compare sites by their
expected per capita change including germination and survival in the
bank (see `dispersal_rule` in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)).

With `evolution` (see
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)),
the bank is a genetic memory of the population: it keeps the genotypes
of earlier steps, which slows the response to selection (Templeton &
Levin 1979; Hairston & De Stasio 1988). The bank of each population
carries its own genetic mean of the optimum, \\\bar z_b\\. At the start
of each step the active (\\N\\, mean \\\bar z\\) and dormant (\\D\\)
individuals pool, with mean \$\$\bar z_p = \frac{N \bar z + D \bar
z_b}{N + D},\$\$ and the individuals that become active and those that
stay dormant both take \\\bar z_p\\. Only the active individuals are
then selected, drift, mutate and receive gene flow, as without a bank;
the dormant ones keep \\\bar z_p\\ until the next step. A population
that loses its active individuals while its bank persists is founded
again by germination with the mean of its bank, not with that of the
regional pool.

The same rule holds for the rest of the genetic state, with every option
of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).
With a genetic variance that changes (`mutation_var`, with or without
`variance_selection`), the bank carries its own variance, and the pooled
variance is \\(N G + D G_b) / (N + D)\\; with
`variance_selection = "sexual"`, the same for the linkage
disequilibrium. With `loci`, the bank carries its own allele
frequencies, each locus pools as \\(N p + D p_b) / (N + D)\\, and the
mean and the variance of both parts follow from the frequencies. With
several traits, the vector of means pools trait by trait. A population
founded again from its bank takes the variance, the frequencies or the
vector of means of the bank. With `immigrant_selection = TRUE`,
immigrants are selected before they join the active individuals, as
without a bank, and the bank is not affected; with `"two_class"`, the
bank counts as residents, so that the share of immigrants after pooling
is \\q N / (N + D)\\, with \\q\\ their share among the active
individuals, and the mean of the immigrant class does not change.

The state of the banks is returned in `evolution`, `NA` where the bank
is empty: the means as `bank_genetic` (sites x species, or sites x
species x traits with several traits) and, with `record_steps`,
`bank_history`; the variances as `bank_genetic_variance` (with
`mutation_var` or `loci`); the linkage disequilibrium as
`bank_linkage_disequilibrium` (`variance_selection = "sexual"`); and the
allele frequencies as `bank_allele_frequency` (sites x species x loci).

With `germination = 1` for every species the bank stays empty and
results are the same as without `dormancy`, for the same seed. With
`deterministic = TRUE` in `trophic`, the transitions use expected
values.

## Usage

``` r
dormancy_control(
  germination,
  survival = 1,
  cue_half = NULL,
  bank_disturbance = 0,
  env_cue = FALSE,
  germination_min = 0
)
```

## Arguments

- germination:

  Probability that an individual is active in a step, greater than 0 and
  up to 1: one value or one per species (named, or in the order of the
  species).

- survival:

  Probability that a dormant individual survives a step in the bank,
  between 0 and 1: one value or one per species.

- cue_half:

  Optional half-saturation constants of food-dependent germination,
  positive numbers in the units of attack rate times abundance: one
  value or one per species, with `NA` for species whose germination does
  not depend on food. Needs `trophic`, and applies only to consumers.
  `NULL` (the default) for germination that does not depend on food.

- bank_disturbance:

  Probability that a dormant population is lost when its site is
  disturbed (see `disturbance` in
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)),
  between 0 and 1: one value or one per species.

- env_cue:

  Should germination depend on how well the environment of the site in
  each step matches the niche of the species? `FALSE` (the default) for
  germination that does not depend on the environment.

- germination_min:

  With `env_cue`, the germination probability in an environment where
  the niche response is 0, between 0 and `germination`: one value or one
  per species. 0 (the default) lets the bank close completely in poor
  steps.

## Value

A list of class `dormancy_control` with the settings.

## Conventions

The survival of dormant individuals follows equation 4 of Wisnoski &
Shoemaker (2022): an individual that does not germinate survives in the
bank with probability \\s\\. Their code (`metacom-seedbank`) uses
\\s(1 - g)\\ instead. With constant germination the two give the same
transitions when `survival` is set to \\s(1 - g)\\, so no argument
switches between them; the replication of their article
(`data-raw/replication_wisnoski2022.R` in the source of the package)
checks both. Their code also adds the seeds of the first steps to the
bank, while here seeds arrive among the active and dormant individuals
before germination (see `seed_steps` in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)),
so that they germinate with probability \\g\\ like the rest.

The two cues have no published counterpart against which their forms
were chosen, and their forms are choices of this package. The food cue
(`cue_half`) is a saturating function of the encounter rate with prey,
of the same form as the type II functional response of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md).
The environmental cue (`env_cue`) reuses the niche response of growth
rather than a separate response of germination, so that a species
germinates most where it grows best; germination and growth then respond
to the environment together, which is the case the storage effect needs,
but not the only one found in nature. The environmental cue follows the
annual plant model with a seed bank of Chesson (1994) in one site
without dispersal or seeding, and produces a storage effect that
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md)
measures (`data-raw/validation_dormancy_storage_effect.R`).

With `evolution`, the split between active and dormant individuals adds
no drift: both parts take the pooled state exactly, although each is a
sample of the pooled population, so that with few individuals the two
parts differ less here than they would by sampling. Drift acts on the
active individuals after reproduction, as without a bank. Seeds from the
regional pool mix with the active individuals before they pool with the
bank. The pooled state follows the rule by which the engine mixes
residents and immigrants in gene flow, with the bank in the place of the
immigrants: the pooled variance is the mean of the variances of the two
parts, without a term for the difference between their means (see
`mutation_var` in
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)),
so that a bank that lags behind the active individuals does not raise
the variance when it germinates; with a fixed `genetic_var` the variance
is the same in both parts. The means of the active individuals and of
the bank follow a recursion written apart from the engine, and the
response to an abrupt change of the optimum is slower with a bank and
with lower germination (`data-raw/validation_dormancy_evolution.R`); so
do the variances, the linkage disequilibrium and the vectors of means of
several traits, and with loci the same slower response is found
(`data-raw/validation_dormancy_evolution_2.R`). With habitat selection
and `evolution`, an emigrant compares \\g w + (1 - g) s\\ with its own
\\w\\ in each site, from the genetic state of the active individuals of
its population (see the section on habitat selection of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)).

## References

Chesson, P. (1994). Multispecies competition in variable environments.
*Theoretical Population Biology*, 45, 227–276.
[doi:10.1006/tpbi.1994.1013](https://doi.org/10.1006/tpbi.1994.1013)

Chesson, P. (2000). Mechanisms of maintenance of species diversity.
*Annual Review of Ecology and Systematics*, 31, 343–366.
[doi:10.1146/annurev.ecolsys.31.1.343](https://doi.org/10.1146/annurev.ecolsys.31.1.343)

Hairston, N. G., Jr., & De Stasio, B. T., Jr. (1988). Rate of evolution
slowed by a dormant propagule pool. *Nature*, 336, 239–242.
[doi:10.1038/336239a0](https://doi.org/10.1038/336239a0)

Templeton, A. R., & Levin, D. A. (1979). Evolutionary consequences of
seed pools. *The American Naturalist*, 114, 232–249.
[doi:10.1086/283471](https://doi.org/10.1086/283471)

Wisnoski, N. I., Leibold, M. A., & Lennon, J. T. (2019). Dormancy in
metacommunities. *The American Naturalist*, 194, 135–151.
[doi:10.1086/704168](https://doi.org/10.1086/704168)

Wisnoski, N. I., & Shoemaker, L. G. (2022). Seed banks alter
metacommunity diversity: the interactive effects of competition,
dispersal and dormancy. *Ecology Letters*, 25, 740–753.
[doi:10.1111/ele.13944](https://doi.org/10.1111/ele.13944)

## See also

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`coexistence_mechanisms()`](https://provetelab.org/comdynamite/reference/coexistence_mechanisms.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md),
[`critical_rate()`](https://provetelab.org/comdynamite/reference/critical_rate.md),
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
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
land <- landscape_grid(side = 5)
tr <- species_traits(4)
bank <- dormancy_control(germination = 0.3, survival = 0.9)
#> dormancy_control() implements the method of:
#>   Wisnoski, N. I., & Shoemaker, L. G. (2022). Seed banks alter metacommunity diversity: the interactive effects of competition, dispersal and dormancy. Ecology Letters, 25, 740-753. https://doi.org/10.1111/ele.13944
#>   Wisnoski, N. I., Leibold, M. A., & Lennon, J. T. (2019). Dormancy in metacommunities. The American Naturalist, 194, 135-151. https://doi.org/10.1086/704168
#>   Chesson, P. (1994). Multispecies competition in variable environments. Theoretical Population Biology, 45, 227-276. https://doi.org/10.1006/tpbi.1994.1013
#>   Chesson, P. (2000). Mechanisms of maintenance of species diversity. Annual Review of Ecology and Systematics, 31, 343-366. https://doi.org/10.1146/annurev.ecolsys.31.1.343
#>   Templeton, A. R., & Levin, D. A. (1979). Evolutionary consequences of seed pools. The American Naturalist, 114, 232-249. https://doi.org/10.1086/283471
#>   Hairston, N. G., Jr., & De Stasio, B. T., Jr. (1988). Rate of evolution slowed by a dormant propagule pool. Nature, 336, 239-242. https://doi.org/10.1038/336239a0
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
sim <- simulate_metacommunity(land, tr, alpha = matrix(0.05, 4, 4), n_steps = 50,
                              dormancy = bank)
colSums(sim$abundance)
#>  sp1  sp2  sp3  sp4 
#>  463 1010    5   13 
colSums(sim$bank)
#>  sp1  sp2  sp3  sp4 
#>  751 1914   20   43 

# germination cued by an environment that fluctuates from step to step
env_time <- matrix(rep(stats::runif(50, 20, 80), each = 25), 25, 50)
cued <- dormancy_control(germination = 0.5, survival = 0.95, env_cue = TRUE)
sim <- simulate_metacommunity(land, tr, alpha = matrix(0.05, 4, 4), n_steps = 50,
                              env_time = env_time, dormancy = cued)
colSums(sim$bank)
#>  sp1  sp2  sp3  sp4 
#>  169 1357   24   18 
```
