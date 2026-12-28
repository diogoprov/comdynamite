# Switch off mechanisms of persistence from a step on

Settings for the `counterfactual` argument of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md):
from step `step` on, each switch set to `FALSE` removes one mechanism by
which populations persist, while the rest of the simulation runs as
before. Run with the same seed, the simulations with and without a
mechanism are identical until `step`, so the difference in an outcome
measures what that mechanism contributed.
[`rescue_partition()`](https://provetelab.org/comdynamite/reference/rescue_partition.md)
runs the combinations of switches and divides the persistence among the
mechanisms.

## Usage

``` r
counterfactual_control(
  step,
  adaptation = TRUE,
  immigration = TRUE,
  gene_flow = TRUE,
  colonisation = TRUE,
  without_adaptation = c("freeze", "no_variance"),
  blocked = c("die", "stay")
)
```

## Arguments

- step:

  The step from which the switches act, the onset of the change
  (\\t_0\\): one whole number, 1 or more, at most the `n_steps` of the
  simulation.

- adaptation, immigration, gene_flow, colonisation:

  Keep each mechanism: `TRUE` or `FALSE`.

- without_adaptation:

  What `adaptation = FALSE` does: `"freeze"` the genetic means and keep
  the genetic variance in the phenotypic variance, or also remove that
  variance, `"no_variance"`.

- blocked:

  What happens to the individuals that would reach a closed cell: they
  `"die"` on the way, or `"stay"` in their site.

## Value

An `mc_counterfactual` object, to pass as `counterfactual`. The `mc_sim`
that the simulation returns holds it as `counterfactual`, with
`occupied`, the cells (sites x species) occupied at the start of `step`.

## Details

The cells (sites x species) occupied at the start of `step` are
recorded. From then on:

- `adaptation = FALSE` (**A**) freezes the genetic means of all
  populations: no selection, no drift, no sampling of founders, and,
  with `mutation_var`, no change of the genetic variance. The genetic
  variance \\G\\ stays in the phenotypic variance \\P = G + V_E\\, so
  the cost that the variance takes from growth (the load
  \\\sqrt{\sigma^2 / (\sigma^2 + P)}\\ of
  [`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md))
  is the same as with adaptation. Setting `genetic_var = 0` instead
  would change the load and the adaptation at once. Gene flow still
  mixes the means of residents and immigrants, and plasticity still
  acts.

- `immigration = FALSE` (**D**) stops the arrival of individuals of a
  species in the cells that it occupied at `step`, also after a local
  extinction (recolonisation). Seeds from the regional pool are stopped
  too.

- `gene_flow = FALSE` (**F**) keeps those immigrants but takes away what
  they carry: they arrive with the genetic mean (and variance) of the
  population that receives them, or, if it is gone, with those it had at
  `step`. Their number does not change. It has no effect with
  `immigration = FALSE`.

- `colonisation = FALSE` (**T**) stops the arrival of a species in the
  cells that it did not occupy at `step`: both the shift of its range
  and the turnover of species in each site.

By default (`blocked = "die"`), blocked individuals emigrate and die on
the way, so the sources lose the same emigrants in every scenario. With
`blocked = "stay"`, those that would go to a closed cell stay home
instead, as with `pool_from` of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md):
the flows into open cells are unchanged, and the sources keep the rest.
With all four switches `TRUE`, the simulation is the same as without
`counterfactual`, for the same seed, whatever `without_adaptation` and
`blocked`.

`without_adaptation` sets what `adaptation = FALSE` means. `"freeze"`
(the default) is the description above: the means stop, and \\G\\ stays
in \\P\\, with its load. `"no_variance"` also takes \\G\\ out of \\P\\
from `step` on, as if the populations had no genetic variance: the means
stop, and the load of \\G\\ on growth goes too. The two give the bounds
of the effect of adaptation: with the load (a population that cannot
adapt but pays for its variance) or without it (one with no variance at
all).

`adaptation = FALSE` and `gene_flow = FALSE` work with one trait (not
with a niche of several axes, `loci` or
`immigrant_selection = "two_class"`). `adaptation = FALSE` also excludes
`immigrant_selection = TRUE`, which selects immigrants, and `dormancy`,
whose banks keep their own genetic means. `gene_flow = FALSE` excludes
seeds (`seed_steps`) from `step` on.

## References

Hufbauer, R. A., Szűcs, M., Kasyon, E., Youngberg, C., Koontz, M. J.,
Richards, C. M., Tuff, T., & Melbourne, B. A. (2015). Three types of
rescue can avert extinction in a changing environment. *Proceedings of
the National Academy of Sciences*, 112, 10557–10562.
[doi:10.1073/pnas.1504732112](https://doi.org/10.1073/pnas.1504732112)

## See also

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`coexistence_mechanisms()`](https://provetelab.org/comdynamite/reference/coexistence_mechanisms.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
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
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md),
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)

## Examples

``` r
set.seed(1)
ls <- landscape_implicit(6)
tr <- species_traits(3)
a <- competition_matrix(3, "none")
off <- counterfactual_control(step = 20, immigration = FALSE, colonisation = FALSE)
sim <- simulate_metacommunity(ls, tr, a, dispersal = 0.1, n_steps = 40, seed_steps = 1:5,
                              counterfactual = off)
sim$counterfactual
#> <mc_counterfactual> from step 20 | on: A F | off: D T 
#> cells occupied at step 20: 9 of 18
```
