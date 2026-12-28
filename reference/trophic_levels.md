# Trophic level of each species

Assigns each species of a food web to a trophic level from the links in
`attack` of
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
  `trophic`, or a square matrix of attack rates with consumers on rows
  and prey on columns, or an array of such matrices (consumers x prey x
  sites). The rates must be finite numbers, 0 or more, without missing
  values and with a diagonal of 0; rows and columns must carry the same
  species names in the same order, each name once.

## Value

An integer vector of levels (1 or more, or `NA`), named by species.

## Details

With \\a\_{ij}\\ the rate at which consumer \\i\\ attacks prey \\j\\,
the level of species \\i\\ is \$\$TL_i = 1 \quad \textrm{if } a\_{ij} =
0 \textrm{ for every } j, \qquad TL_i = 1 + \min\_{j:\\ a\_{ij} \> 0}
TL_j \quad \textrm{otherwise,}\$\$ solved from the basal species
upwards. The result is the same as one plus the shortest path, in links,
from the species to any basal species in the directed graph with one
edge from each consumer to each of its prey.

## Conventions

Trophic level has competing definitions, which agree in a food chain and
differ with omnivory (Williams & Martinez 2004): the shortest chain to a
basal species, used here; the prey-averaged level, one plus the mean
level of the prey; and the short-weighted level, the mean of the two.
The shortest chain is the choice of the package because it gives whole
levels, which can group species for
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md),
and needs no diet proportions. For fractional levels, compute them
elsewhere and give them to `levels` of
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md).
The other conventions follow from this choice:

- links are binary and unweighted: a link exists when its attack rate is
  above 0, whatever its size, and handling times, efficiencies and
  abundances are not used;

- cannibalism is refused: the diagonal of the attack rates must be 0, as
  in
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md);

- a species that neither eats nor is eaten counts as basal (level 1);

- the levels describe the links that are possible, not those realised:
  an extinct prey still counts for the level of its consumers.

## Limits

- With `trait_attack` in
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
  the levels come from the base rates in `attack` alone. The functions
  of `trait_attack` scale these rates and can bring a rate to 0 as a
  trait evolves, but they cannot create a link whose base rate is 0, so
  the levels are those of the links that the settings allow.

- With an array of attack rates, one set of levels is returned for the
  whole metacommunity, from the links present in any site; the levels
  within one site may be higher, or `NA`, where some links are absent.

- [`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
  returns a plain list without its settings: give the attack rates or
  the `trophic_control` object used, not its result.

## References

Williams, R. J., & Martinez, N. D. (2004). Limits to trophic levels and
omnivory in complex food webs: Theory and data. *The American
Naturalist*, 163, 458–468.
[doi:10.1086/381964](https://doi.org/10.1086/381964)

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
