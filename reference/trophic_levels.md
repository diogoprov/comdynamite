# Trophic level of each species

**Experimental.** Assigns each species of a food web to a trophic level
from the links in `attack` of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md):
basal species, which eat no other species, are level 1, and a consumer
is one level above the lowest of its prey, so that its level is the
length of the shortest food chain from it to a basal species, counted in
species. With an array of attack rates (one matrix per site), a link
counts if its rate is positive in any site. A consumer that reaches no
basal species through its prey, for example one of two consumers that
eat only each other, gets `NA`.

## Usage

``` r
trophic_levels(x)
```

## Arguments

- x:

  A `trophic_control` object, an `mc_sim` object simulated with
  `trophic`, or a matrix (or array) of attack rates with consumers on
  rows and prey on columns, named by species.

## Value

An integer vector of levels, named by species.

## Details

The shortest chain gives whole levels, which can group species for
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md).
With omnivory, other definitions place a consumer between levels (for
example, one plus the mean level of its prey); give such levels directly
to
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)
if needed.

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
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)

## Examples

``` r
sp <- c("R1", "R2", "N", "P", "O")
a <- matrix(0, 5, 5, dimnames = list(sp, sp))
a["N", c("R1", "R2")] <- 0.1
a["P", "N"] <- 0.1
a["O", c("R1", "P")] <- 0.1 # an omnivore
trophic_levels(trophic_control(a))
#> R1 R2  N  P  O 
#>  1  1  2  3  2 
```
