# Statistics of a metacommunity by trophic level

The community and temporal statistics of
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md),
computed separately for the species of each trophic level, so that
diversity and its variation in space and time can be compared among
levels of a food web, as in the multitrophic metacommunity framework of
Guzman et al. (2019). For each level, `species` is the number of species
assigned to it and `persisting` the share of them with individuals at
the end (in `abundance`, or in the last step of an array). The other
columns have the meanings given in
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md):
`alpha`, `gamma`, `beta`, `occupancy`, `occupancy_sd`, `abundance`,
`evenness`, `evenness_regional` and `sad_sd`, and, with two or more
steps, `cv_population`, `cv_site`, `cv_regional` and `turnover`. A level
without individuals has `alpha` and `gamma` 0 and `NA` for the
statistics that need individuals.

## Usage

``` r
trophic_stats(x, levels = NULL)
```

## Arguments

- x:

  An `mc_sim` object, an `mc_data` object (its `comm` and, if present,
  `series`), a matrix or data frame with one row per site and one column
  per species, or an array of sites x species x steps. The columns must
  be named by species, and the abundances must be numbers, 0 or more,
  without missing or infinite values. From an `mc_sim`, the statistics
  that are not temporal come from `abundance` and the temporal ones from
  `history`.

- levels:

  The trophic level of each species: a numeric or character vector
  (finite numbers or labels) with unique species names, holding at least
  every species of `x`, or a `trophic_control` object, from which
  [`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md)
  takes them. For an `mc_sim` simulated with `trophic`, the levels of
  its settings by default; otherwise required. Species without a level
  (`NA`) are left out, and it is an error if no species of `x` has a
  level.

## Value

A data frame with one row per level, in increasing order: `level`,
`species`, `persisting` and the statistics above.

## Details

The function only splits the species: for the species \\S_g\\ of level
\\g\\, each statistic is the one
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md)
gives for the columns \\S_g\\ of `x`, and `persisting` is the share of
\\S_g\\ whose abundance summed over the sites is above 0.

## Conventions

- The levels are those of
  [`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md)
  unless given: the shortest chain to a basal species, from binary
  links. This is one of several definitions (see the Conventions of
  [`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md));
  prey-averaged or other fractional levels can be given in `levels`, and
  then each distinct value is one group, so round or bin them first.

- `persisting` is judged on the last step alone (`abundance` of an
  `mc_sim` or `mc_data`, the last step of an array): a species that went
  extinct and recolonised counts as persisting, and one absent at the
  last step does not, whatever its history.

- `species` counts the species assigned to the level, extinct ones
  included, so that `persisting` has the same denominator in every run
  of the same food web.

- Species whose level is `NA` (consumers that reach no basal species, or
  species the user leaves without a level) are left out of every row
  instead of forming a group.

## Limits

- From an `mc_sim` simulated with `trait_attack`, or with attack rates
  per site, the default levels are those of the base rates, with a link
  counted if present in any site (see the Limits of
  [`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md)).

- [`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
  returns a plain list without species names or settings, which is
  refused: give its `history` (or `abundance`) with the species named,
  and `levels`.

- The result of
  [`food_web_dynamics()`](https://provetelab.org/comdynamite/reference/food_web_dynamics.md)
  is refused by design: that model has one site and one population per
  level, so there is no diversity within a level to summarise; its
  abundances by level are already the columns `R`, `N` and `P`.

- The individual-based engine is not covered: give the abundances of
  [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
  as a matrix or array, with `levels`.

## References

Guzman, L. M., Germain, R. M., Forbes, C., Straus, S., O'Connor, M. I.,
Gravel, D., Srivastava, D. S., & Thompson, P. L. (2019). Towards a
multi-trophic extension of metacommunity ecology. *Ecology Letters*, 22,
19–33. [doi:10.1111/ele.13162](https://doi.org/10.1111/ele.13162)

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
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
[`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md),
[`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md),
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md),
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md)

## Examples

``` r
set.seed(1)
sp <- c("R1", "R2", "R3", "C")
traits <- data.frame(optimum = c(30, 50, 70, 50), sigma = 20, r_max = c(3, 3, 3, 1),
                     row.names = sp)
a <- matrix(0, 4, 4, dimnames = list(sp, sp))
a["C", c("R1", "R2", "R3")] <- 0.05
sim <- simulate_metacommunity(landscape_grid(4), traits, diag(0.05, 4), n_steps = 100,
                              dispersal = c(0.05, 0.05, 0.05, 0.2),
                              trophic = trophic_control(a, efficiency = 0.5,
                                                        mortality = 0.5),
                              record_steps = seq(60, 100, by = 10))
trophic_stats(sim)
#>   level species persisting  alpha gamma     beta occupancy occupancy_sd
#> 1     1       3          1 2.0000     3 1.500000 0.6666667   0.03608439
#> 2     2       1          1 0.9375     1 1.066667 0.9375000           NA
#>   abundance  evenness evenness_regional    sad_sd cv_population   cv_site
#> 1   22.7500 0.7132637         0.9371045 0.4806183     1.1563279 0.5784264
#> 2   10.1875        NA                NA        NA     0.4708812 0.4708812
#>   cv_regional  turnover
#> 1   0.3172228 0.4102803
#> 2   0.1524290 0.2923930
```
