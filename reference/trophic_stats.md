# Statistics of a metacommunity by trophic level

**Experimental.** The community and temporal statistics of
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

  An `mc_sim` object, a matrix with one row per site and one column per
  species, or an array of sites x species x steps. From an `mc_sim`, the
  statistics that are not temporal come from `abundance` and the
  temporal ones from `history`.

- levels:

  The trophic level of each species: a vector named by species (numbers
  or labels), or a `trophic_control` object, from which
  [`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md)
  takes them. For an `mc_sim` simulated with `trophic`, the levels of
  its settings by default. Species without a level (`NA`) are left out.

## Value

A data frame with one row per level, in increasing order: `level`,
`species`, `persisting` and the statistics above.

## References

Guzman, L. M., Germain, R. M., Forbes, C., Straus, S., O'Connor, M. I.,
Gravel, D., Srivastava, D. S., & Thompson, P. L. (2019). Towards a
multi-trophic extension of metacommunity ecology. *Ecology Letters*, 22,
19–33. [doi:10.1111/ele.13162](https://doi.org/10.1111/ele.13162)

## See also

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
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
