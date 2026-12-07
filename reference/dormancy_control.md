# Settings for a dormant bank in a metacommunity

**Experimental.** Gives each population of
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
  bank_disturbance = 0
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

## Value

A list of class `dormancy_control` with the settings.

## References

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
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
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
```
