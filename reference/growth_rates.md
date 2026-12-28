# Growth rates of each species at each site

Density-independent growth rate of species \\j\\ at site \\i\\, \\r_j
\exp(-(E_i - \theta_j)^2 / (2 \sigma_j^2))\\, with \\r_j\\ = `r_max`,
\\\theta_j\\ = `optimum` and \\\sigma_j\\ = `sigma`: a Gaussian response
whose standard deviation is the niche breadth `sigma`. This `sigma`
equals \\\sqrt{2}\\ times the niche breadth parameter of Thompson et al.
(2020).

## Usage

``` r
growth_rates(env, traits)
```

## Arguments

- env:

  Environment of each site; for several axes, a matrix, data frame or
  list with one axis per column or element, in the order of `traits`.

- traits:

  Data frame from
  [`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md),
  or any data frame with columns `optimum`, `sigma` and `r_max`; for
  several axes, a list of them with the same species.

## Value

Numeric matrix with one row per site and one column per species: the
density-independent growth rate of each species at each site.

## Details

With several environmental axes, each species has a response to each
axis and the growth rate is the product of the responses, as in
[`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md):
a Gaussian niche in several dimensions whose axes are independent (no
correlation between the responses to different axes), with the optimum
and breadth of each axis in its own set of traits. The maxima multiply
too, so give the traits of all but one axis `r_max` of 1, for example
with `species_traits(rmax_range = c(1, 1))`.

A list of traits passed through
[`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md)
gives the responses to the axes a correlation \\R\\: the growth rate is
then \\\prod_a r_a \exp(-d^\top R^{-1} d / 2)\\, with \\d_a = (E_a -
\theta_a)/\sigma_a\\, a multivariate Gaussian niche whose covariance has
the breadths \\\sigma_a\\ on the diagonal. A positive correlation
favours sites where both axes depart from the optima in the same
direction. With \\R\\ the identity, it is the product above.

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
g <- growth_rates(seq(0, 100, 10), species_traits(3))
round(g, 2)
#>        sp1  sp2  sp3
#>  [1,] 3.13 0.00 7.61
#>  [2,] 3.94 0.00 0.00
#>  [3,] 4.28 0.00 0.00
#>  [4,] 4.00 0.00 0.00
#>  [5,] 3.23 0.00 0.00
#>  [6,] 2.25 0.01 0.00
#>  [7,] 1.35 0.07 0.00
#>  [8,] 0.70 0.52 0.00
#>  [9,] 0.31 2.15 0.00
#> [10,] 0.12 5.02 0.00
#> [11,] 0.04 6.66 0.00
```
