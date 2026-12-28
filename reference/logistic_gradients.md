# Gradients of the seven scenarios of Peres-Neto et al. (2012)

Two gradients on a transect, as in Appendix C of Peres-Neto et al.
(2012). Unless stated, `x` is evenly spaced on \[-15, 15\] and `y` is
`x` in random order, so that the two are independent.

## Usage

``` r
logistic_gradients(scenario, n_sites = 31)
```

## Arguments

- scenario:

  Number of the scenario, one whole number from 1 to 7.

- n_sites:

  Number of sites, one whole number, at least 4 (8 for scenarios 5 to
  7).

## Value

Data frame with one row per site: `x` and `y`, the gradients that
generate the data, and `x_test` and `y_test`, the ones to analyse.

## Details

1.  The two gradients are equally important and independent.

2.  They are equally important and correlated: `y` is `x` plus a N(0, 1)
    error.

3.  They are independent, and `y` is less important: data come from `y`,
    and `y_test` is `y` with unit variance plus a N(0, 1) error. On the
    scale of `y` this error would have no effect, and with unit variance
    the results agree with Table 5.

4.  Neither is important: data come from scenario 1, and `x_test` and
    `y_test` are N(0, 1) deviates, to estimate the type I error.

5.  `y` has a broad spatial scale, the first Moran's eigenvector map
    (MEM), and `x` is in random order along the transect.

6.  `y` has an intermediate spatial scale, the third MEM, and `x` is as
    in scenario 5.

7.  `x` is the first MEM and `y` the third.

MEMs are rescaled to \[-15, 15\].

## References

Peres-Neto, P. R., Leibold, M. A., & Dray, S. (2012). Assessing the
effects of spatial contingency and environmental filtering on
metacommunity phylogenetics. *Ecology*, 93, S14–S30.
[doi:10.1890/11-0494.1](https://doi.org/10.1890/11-0494.1)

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
head(logistic_gradients(6))
#>     x          y x_test     y_test
#> 1 -13  -5.740251    -13  -5.740251
#> 2 -10 -10.606602    -10 -10.606602
#> 3  -6 -13.858193     -6 -13.858193
#> 4  13 -15.000000     13 -15.000000
#> 5  14 -13.858193     14 -13.858193
#> 6  -1 -10.606602     -1 -10.606602
```
