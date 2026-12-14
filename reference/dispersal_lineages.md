# Clonal lineages that differ in dispersal propensity

**Experimental.** Splits each species into clonal lineages that differ
only in the fraction of individuals that emigrate at each step, as in
the model of the evolution of dispersal of McPeek et al. (2024). There
is no mutation: the propensity of a species evolves by the change in the
frequencies of its lineages. The inputs of the engine are expanded into
blocks, so that the lineages of a species have the same growth rates,
compete with and eat the same species at the same rates, and so share
the per capita growth rate of the species in each site. The result goes
to
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
(`r`, `alpha`, `dispersal`, `species`, `initial`) and
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
(`attack`, `handling`, `efficiency`, `mortality`, `interference`), with
`dispersal_rule` for passive dispersal or habitat selection;
[`summary()`](https://rdrr.io/r/base/summary.html) gives the frequencies
of the propensities in the abundances of a run.

## Usage

``` r
dispersal_lineages(
  species,
  propensity = seq(0, 1, 0.05),
  alpha = NULL,
  attack = NULL,
  handling = NULL,
  efficiency = NULL,
  mortality = NULL,
  interference = NULL,
  r = NULL,
  initial = NULL,
  traits = NULL
)
```

## Arguments

- species:

  Names of the species, without repeats.

- propensity:

  Dispersal propensities of the lineages, between 0 and 1 and without
  repeats: a vector for the same lineages in every species, or a list
  named by species with one vector for each.

- alpha:

  Optional competition matrix (species x species), named by species or
  in the order of `species`.

- attack:

  Optional attack rates, as in
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md):
  a matrix (species x species) or an array with one matrix per site.

- handling, efficiency:

  Optional matrices like `attack`; single values are returned as they
  are.

- mortality, interference:

  Optional rates with one value per species, or, for `mortality`, a
  matrix of sites x species; single values are returned as they are.

- r:

  Optional matrix (sites x species) of growth rates.

- initial:

  Optional matrix (sites x species) of abundances at the start, divided
  equally among the lineages of each species.

- traits:

  Optional data frame with one row per species, named by species or in
  the order of `species`.

## Value

A list of class `dispersal_lineages` with `lineages` (a data frame with
the `lineage`, its `species` and its `propensity`), `species` (the names
of the lineages, the species of the engine), `dispersal` (their
propensities) and each of the other arguments given, expanded to the
lineages.

## References

McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The
evolution of passive dispersal versus habitat selection have differing
emergent consequences in metacommunities. *Philosophical Transactions of
the Royal Society B*, 379, 20230126.
[doi:10.1098/rstb.2023.0126](https://doi.org/10.1098/rstb.2023.0126)

## See also

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md),
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md),
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md),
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
# a resource and its consumer in four patches, two of them poor for the resource; each
# species has three lineages, and dispersers settle only where their fitness is higher
sp <- c("R", "N")
a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
alpha <- matrix(c(0.2, 0, 0, 0), 2, dimnames = list(sp, sp))
r <- cbind(R = exp(c(2, 2, 1, 1)), N = 1)
lin <- dispersal_lineages(sp, c(0, 0.1, 0.5), alpha = alpha, attack = a, r = r,
                          initial = matrix(3, 4, 2, dimnames = list(NULL, sp)))
#> dispersal_lineages() implements the method of:
#>   McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The evolution of passive dispersal versus habitat selection have differing emergent consequences in metacommunities. Philosophical Transactions of the Royal Society B, 379, 20230126. https://doi.org/10.1098/rstb.2023.0126
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
troph <- trophic_control(lin$attack, efficiency = 0.1, mortality = 0.2, basal = "ricker",
                         deterministic = TRUE, threshold = 0)
#> trophic_control() implements the method of:
#>   Haegeman, B., & Loreau, M. (2014). General relationships between consumer dispersal, resource dispersal and metacommunity diversity. Ecology Letters, 17, 175-184. https://doi.org/10.1111/ele.12214
#>   Beddington, J. R. (1975). Mutual interference between parasites or predators and its effect on searching efficiency. Journal of Animal Ecology, 44, 331-340. https://doi.org/10.2307/3866
#>   DeAngelis, D. L., Goldstein, R. A., & O'Neill, R. V. (1975). A model for trophic interaction. Ecology, 56, 881-892. https://doi.org/10.2307/1936298
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
out <- mc_dynamics(lin$r, lin$alpha, dispersal = lin$dispersal, n_steps = 500,
                   seed_steps = numeric(0), initial = lin$initial, species = lin$species,
                   trophic = troph, dispersal_rule = "habitat_selection",
                   disperser_survival = 0.9)
summary(lin, out, groups = c("rich", "rich", "poor", "poor"))$mean
#>   species group abundance mean_propensity var_propensity
#> 1       R   all 16.004992    1.649963e-03   1.622739e-04
#> 2       N   all  5.596707    8.727946e-04   8.651769e-05
#> 3       R  poor  8.000783    3.300633e-03   3.191691e-04
#> 4       N  poor  0.798370    1.743710e-17   1.743710e-18
#> 5       R  rich  8.004209    2.235181e-17   2.235181e-18
#> 6       N  rich  4.798337    1.018014e-03   1.007651e-04
```
