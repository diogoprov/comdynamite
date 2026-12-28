# Life cycle of an individual-based simulation

Settings of the individuals of
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md):
how selection acts, how breeding values are inherited, and the
demography of a site. The defaults of `selection`, `microsites`,
`capacity`, `birth` and `mortality` are those of the model of Leibold et
al. (2019); the genetic settings are those of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).

## Usage

``` r
individual_control(
  selection = c("survival", "fecundity"),
  inheritance = c("sexual", "clonal"),
  microsites = 600,
  capacity = 400,
  birth = 2,
  mortality = 0.1,
  microsite_sd = 0,
  omega = NULL,
  snapshots = FALSE,
  plasticity = c("developmental", "labile", "natal"),
  recruitment = c("lottery", "viability", "soft_viability"),
  recruit_survival = FALSE,
  recruit_mortality = 0,
  fecundity_draw = c("poisson", "fixed"),
  microsite_draw = c("without_replacement", "with_replacement")
)
```

## Arguments

- selection:

  `"survival"` (the default) for the demography of Leibold et al.
  (2019), with overlapping generations, survival that depends on the
  phenotype and births that fall as a site fills, or `"fecundity"` for
  generations that do not overlap, fecundity that depends on the
  phenotype and a lottery for the microsites. See the sections of
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md).

- inheritance:

  `"sexual"` (the default): an offspring has two parents of the same
  species and site; or `"clonal"`: it has the breeding value of its
  mother or, with explicit `loci`, her whole genotype (see the section
  Inheritance of
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)).

- microsites:

  Number of microsites of each site, the most individuals it can hold:
  whole numbers of 1 or more, as one value for all sites, a vector with
  one per site, or a matrix with one row per site and at least as many
  columns as steps, for microsites that change in time. With
  `selection = "survival"`, residents in excess of the microsites of a
  step are removed at random at its start. See the section Selection,
  environmental variance and microsites by site and step of
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md).

- capacity:

  With `selection = "survival"`, the number of individuals \\K\\ at
  which the births of a site stop: numbers greater than 0, as one value
  for all sites, a vector with one per site, or a matrix with one row
  per site and at least as many columns as steps, for a capacity that
  changes in time (read as `microsites` is). With fewer `microsites`
  than `capacity`, births never stop and the microsites limit the site;
  with `Inf`, the birth rate per individual is constant. The same value
  everywhere gives the run of that one number.

- birth:

  With `selection = "survival"`, the birth rate \\b\\ per individual and
  step in an empty site: one finite number greater than 0.

- mortality:

  With `selection = "survival"`, the probability \\d\\ that an
  individual dies in a step whatever its phenotype: one number from 0
  and less than 1. A generation lasts about `1 / mortality` steps.

- microsite_sd:

  With `selection = "survival"`, the standard deviation of the
  environment among the microsites of a site, in the units of the
  environment: one finite number, 0 (the default, for none) or more.
  With a niche of several axes, it applies to every axis, with
  independent deviations.

- omega:

  Optional width \\\omega\\ of the Gaussian fitness function, in the
  units of the environment: `NULL` (the default) to use `sigma` of
  `traits`, or finite numbers greater than 0, one value or one per
  species in the order of `traits` or named with the species. In Leibold
  et al. (2019) \\\omega\\ = 0.2 on an environment from 0 to 1, that is
  20 on the scale of 0 to 100 used in the examples. For a niche of one
  axis only: with several, the function stops, and the widths are the
  `sigma` of each axis.

- snapshots:

  Should the individuals present at each recorded step be kept (their
  identifier, site, species, breeding value, phenotype and environment,
  and their survival and offspring over the next step)? `TRUE` or
  `FALSE` (the default); they can take much memory.

- plasticity:

  When the plastic part of the phenotype is set, with `plasticity` in
  [`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md):
  `"developmental"` (the default), from the environment at the step in
  which the individual settles, fixed for life; `"labile"`, from the
  environment of each step; or `"natal"`, from the environment of its
  mother at the step in which it is born, before dispersal, fixed for
  life, so that immigrants carry the plastic phenotype of their origin.
  See the section Plasticity of
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md).

- recruitment:

  With `selection = "fecundity"`, the stage at which selection acts:
  `"lottery"` (the default), on the fecundity of the adults, the
  microsites being filled by a lottery among their offspring; or
  `"viability"`, on the survival of the offspring: every adult leaves a
  Poisson number of offspring with mean `r_max`, each offspring survives
  with probability \\f(z, E)\\ in the site it reached, and the lottery
  is among the survivors, so that the individuals of a snapshot have
  been selected in their own generation; or `"soft_viability"`, on who
  recruits: every adult leaves a Poisson number of offspring with mean
  `r_max`, and the microsites of a site are filled by a draw without
  replacement among all the offspring that reached it, weighted by
  \\f(z, E)\\, so that a site recruits the smaller of its offspring and
  its microsites whatever their phenotypes (soft selection), where
  `"viability"` leaves microsites empty when few offspring survive (hard
  selection). With `selection = "survival"`, `"viability"` and
  `"soft_viability"` stop. See the section Selection on fecundity of
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md).

- recruit_survival:

  With `selection = "fecundity"`, should each recruit, once the
  microsites are filled, survive with probability \\f(z, E)\\ of its
  phenotype in its site? `TRUE` or `FALSE` (the default). The microsites
  of those that die stay empty (hard selection after recruitment) and
  the survivors are the adults of the next step. With any `recruitment`;
  with `selection = "survival"`, `TRUE` stops. See the section Stage
  kernels and survival after recruitment of
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md).

- recruit_mortality:

  With `selection = "fecundity"`, the probability that a recruit dies
  after the microsites are filled whatever its phenotype: one number
  from 0 (the default, for none) and less than 1. With
  `recruit_survival`, a recruit survives with the product of the two
  probabilities. It is apart from `mortality`, which is that of
  `selection = "survival"`; with that selection, a value above 0 stops.

- fecundity_draw:

  With `selection = "fecundity"`, how the number of offspring of an
  adult is drawn from its expected number \\w\\ (`r_max` times its
  fitness with `recruitment = "lottery"`, `r_max` otherwise):
  `"poisson"` (the default), a Poisson number with mean \\w\\; or
  `"fixed"`, the whole part of \\w\\ plus one with probability equal to
  its fractional part, which is exactly \\w\\ when it is whole. With
  `selection = "survival"`, `"fixed"` stops.

- microsite_draw:

  With `recruitment = "soft_viability"`, how the microsites of a site
  with more offspring than microsites are filled:
  `"without_replacement"` (the default), a draw weighted by \\f(z, E)\\
  among the offspring, each taking at most one microsite; or
  `"with_replacement"`, an independent weighted draw for each microsite,
  so that an offspring can take several and leaves as many identical
  recruits, as in the lottery of Durães et al. (2016). With another
  `recruitment`, `"with_replacement"` stops. See the section Stage
  kernels and survival after recruitment of
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md).

## Value

A list of class `individual_control` with the settings, to pass as
`control`.

## References

Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., &
Vanoverbeke, J. (2019). Regional neutrality evolves through local
adaptive niche evolution. *Proceedings of the National Academy of
Sciences*, 116, 2612–2617.
[doi:10.1073/pnas.1808615116](https://doi.org/10.1073/pnas.1808615116)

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
individual_control()
#> <individual_control> selection on survival | sexual inheritance | 600 microsites per site
#> capacity = 400 | birth = 2 | mortality = 0.1 | SD among microsites = 0 
individual_control(selection = "fecundity", inheritance = "clonal", microsites = 100)
#> <individual_control> selection on fecundity | clonal inheritance | 100 microsites per site
individual_control(selection = "fecundity", recruitment = "viability")
#> <individual_control> selection on fecundity | sexual inheritance | 600 microsites per site
#> viability selection at recruitment: neutral fecundity, survival of the offspring
individual_control(selection = "fecundity", recruitment = "soft_viability")
#> <individual_control> selection on fecundity | sexual inheritance | 600 microsites per site
#> soft viability selection at recruitment: neutral fecundity, microsites filled by a draw weighted by the fitness of the offspring
# every adult leaves exactly `r_max` offspring; a recruit survives with 0.2 f(z, E)
individual_control(selection = "fecundity", recruitment = "soft_viability",
                   fecundity_draw = "fixed", recruit_survival = TRUE,
                   recruit_mortality = 0.8)
#> <individual_control> selection on fecundity | sexual inheritance | 600 microsites per site
#> soft viability selection at recruitment: neutral fecundity, microsites filled by a draw weighted by the fitness of the offspring
#> fixed fecundity: the whole part of the expected offspring, plus one with the probability of its fractional part
#> survival after recruitment: fitness of the recruit x (1 - 0.8)
# a capacity for each of three sites
individual_control(capacity = c(100, 200, 400))
#> <individual_control> selection on survival | sexual inheritance | 600 microsites per site
#> capacity = 100 to 400 | birth = 2 | mortality = 0.1 | SD among microsites = 0 
```
