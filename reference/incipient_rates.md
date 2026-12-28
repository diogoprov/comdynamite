# Rates of initiation and extinction of good and incipient lineages

Estimates, from a run of
[`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md),
the rate at which good and incipient lineages give rise to new lineages
and the rate at which they go extinct. These are the four rates of the
protracted birth-death model (Etienne & Rosindell 2012) when the two
states may differ: \\b_G\\, \\b_I\\, \\\mu_G\\ and \\\mu_I\\. In that
model they are parameters; here they result from the dynamics, since
completion only changes what is recognised as a species (see
[`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md)).

## Usage

``` r
incipient_rates(x)
```

## Arguments

- x:

  An `mc_evolving` object, from
  [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md).

## Value

A data frame with one row per `state`, `"good"` and `"incipient"`, the
`exposure` in lineage-generations, the number of `initiations` and
`extinctions`, and the `initiation_rate` and `extinction_rate` per
lineage and generation. The rates are `NA` without exposure, as for
incipient lineages when `completion` is 0.

## Details

A lineage is incipient from its birth and good from the first generation
at or after its time of `completion`; the species at the start are good.
Each rate is the number of events over the exposure, the generations
that the lineages went through in that state, summed over all lineages,
extinct ones included. A lineage is exposed from the generation after
its birth to the one of its end, and each generation counts for the
state the lineage has in it, so an event and the generation in which it
happens always go to the same state. A new lineage counts as an
initiation of the state of its parent at that time, so a budding that
forms several lineages at once counts once for each, and an extinction
counts for the state of the lineage at its end. The rates are the
maximum likelihood estimates when they are constant in time and equal
among the lineages in the same state, and an average otherwise.

## Shape of the trees

The shape of the trees is measured by the package treeshapesim:
[`treeshapesim::tree_shape()`](https://provetelab.org/treeshapesim/reference/tree_shape.html)
gives the \\\gamma\\ statistic and the Colless index normalised by the
Yule expectation, and
[`treeshapesim::fit_shape()`](https://provetelab.org/treeshapesim/reference/fit_shape.html)
the \\\beta\\ of Aldous. The tree of the good species is `x$tree`. That
of the extant lineages is `x$tree_full` without the extinct ones, as in
the example. Both functions need at least three tips.

## References

Etienne, R. S., & Rosindell, J. (2012). Prolonging the past counteracts
the pull of the present: protracted speciation can explain observed
slowdowns in diversification. *Systematic Biology*, 61, 204–213.
[doi:10.1093/sysbio/syr091](https://doi.org/10.1093/sysbio/syr091)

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
ls <- landscape_grid(5, disp_scale = 0.5)
ancestor <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
sim <- simulate_evolving_metacommunity(
  ls, ancestor, dispersal = 0.01, extirpation = 0.02, n_steps = 200,
  speciation = speciation_control("fission", rate = 0.02, completion = 30))
incipient_rates(sim)
#>       state exposure initiations extinctions initiation_rate extinction_rate
#> 1      good      648          12           1     0.018518519     0.001543210
#> 2 incipient      283           1           1     0.003533569     0.003533569
# the shape of the tree of species and of the tree of extant lineages
lineages <- ape::keep.tip(sim$tree_full, names(sim$lineage_species))
rbind(species = treeshapesim::tree_shape(sim$tree),
      lineages = treeshapesim::tree_shape(lineages))
#>                gamma    colless
#> species  -2.07322996 -0.2135100
#> lineages  0.04487366 -0.2856418
```
