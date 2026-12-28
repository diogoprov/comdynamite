# Critical rate of environmental change

The fastest steady change of the environment that a population can
follow by evolution and still grow, in the model of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
for each species. Use it to set the `trend` of
[`env_over_time()`](https://provetelab.org/comdynamite/reference/env_over_time.md)
relative to what the species can track, for example
`trend = 0.5 * min(critical_rate(evolution, traits))`.

## Usage

``` r
critical_rate(evolution, traits, size = Inf)
```

## Arguments

- evolution:

  Settings from
  [`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
  with one trait.

- traits:

  Traits of the species, from
  [`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md):
  their `sigma` (niche breadth) and `r_max`.

- size:

  Census size of the population, for the drift of its mean: one number
  greater than 0, or `Inf` (the default) for no drift. Without drift
  (`ne_ratio = Inf`), `size` does not matter.

## Value

Named numeric vector, the critical rate of each species in units of the
environment per step.

## Details

This is the critical rate of Bürger & Lynch (1995, eq. 10), written for
the model of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
at low density. When the environment rises by \\k\\ per step, the
phenotype \\p = \bar z + b (E - E_0)\\ settles at a constant lag \\L =
E - p\\ behind it, at which selection moves the genetic mean by \\(1 -
b) k\\ per step: \$\$L = \frac{\|1 - b\| \\ k}{a}, \quad a = \frac{G}{g
(\sigma^2 + P)},\$\$ with \\g\\ steps per generation. With drift, the
mean of a population varies around its expected value with variance
\\V\\, which follows \\V' = (1 - a)^2 V + G / (g N_e)\\ (their eq. 6b)
and settles at \\V = G / (g N_e (1 - (1 - a)^2))\\, with \\N_e\\ =
`ne_ratio` \\\times\\ `size`; \\V = 0\\ with `size = Inf`. The expected
growth rate at the lag is \\r\_{max} \sqrt{\sigma^2 / V\_\lambda}
\exp(-L^2 / (2 V\_\lambda))\\, with \\V\_\lambda = \sigma^2 + P + V\\,
and the population grows while it is above 1. The critical rate is the
\\k\\ at which it equals 1: \$\$k_c = \frac{a}{\|1 - b\|} \sqrt{2
V\_\lambda \ln\left(r\_{max} \sqrt{\sigma^2 / V\_\lambda}\right)}.\$\$
With one step per generation and no plasticity it is their eq. 10, with
\\\sigma^2\\ as their \\\omega^2\\, \\r\_{max}\\ as their \\B\\ and no
fluctuation of the optimum. Plasticity is not in their model: here it
reduces the change that evolution must follow to \\(1 - b) k\\. The rate
is 0 when the population cannot grow even at the optimum, and `Inf` when
plasticity follows the environment exactly (\\b = 1\\) or the niche is
infinitely wide. The variance \\V\\ lowers the peak of the expected
growth rate and widens it, so \\k_c\\ rises with \\V\\ when \\r\_{max}
\sqrt{\sigma^2 / V\_\lambda} \> e^{1/2}\\ and falls otherwise. As Bürger
& Lynch (1995) show, a finite population can still go extinct below this
rate, by demographic stochasticity and the loss of genetic variance,
which this model keeps constant unless `mutation_var` is set.

Diniz-Filho & Bini (2019) use this maximum sustainable evolutionary rate
as the quantity to compare with the rate of climate change.

## References

Diniz-Filho, J. A. F., & Bini, L. M. (2019). Will life find a way out?
Evolutionary rescue and Darwinian adaptation to climate change.
*Perspectives in Ecology and Conservation*, 17, 117–121.
[doi:10.1016/j.pecon.2019.06.001](https://doi.org/10.1016/j.pecon.2019.06.001)

Bürger, R., & Lynch, M. (1995). Evolution and extinction in a changing
environment: a quantitative-genetic analysis. *Evolution*, 49, 151–163.
[doi:10.1111/j.1558-5646.1995.tb05967.x](https://doi.org/10.1111/j.1558-5646.1995.tb05967.x)

## See also

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`coexistence_mechanisms()`](https://provetelab.org/comdynamite/reference/coexistence_mechanisms.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md),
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
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md),
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)

## Examples

``` r
tr <- species_traits(3)
ev <- evolution_control(genetic_var = 4, env_var = 1, ne_ratio = 0.5)
critical_rate(ev, tr)
#>       sp1       sp2       sp3 
#> 0.8010798 1.7064150 0.5211511 
# with the drift of the mean in populations of 50
critical_rate(ev, tr, size = 50)
#>       sp1       sp2       sp3 
#> 0.8069698 1.7166644 0.5249645 
```
