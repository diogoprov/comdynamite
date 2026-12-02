# Frequencies of the dispersal propensities of each species

Frequencies of the dispersal propensities of each species

## Usage

``` r
# S3 method for class 'dispersal_lineages'
summary(object, abundance, groups = NULL, ...)
```

## Arguments

- object:

  Lineages from
  [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md).

- abundance:

  Abundances of the lineages (sites x lineages, named by lineage or in
  their order), or the result of
  [`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
  or
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
  run with them.

- groups:

  Optional group of each site (for example the type of patch), one value
  per site; the summary is given for all the sites (`"all"`) and for
  each group.

- ...:

  Not used.

## Value

A list with two data frames. `frequency` has, for each `species`,
`group` of sites and `propensity`, the summed `abundance` of the lineage
and its `frequency` in the species (`NA` where the species is absent).
`mean` has, for each `species` and `group`, the `abundance` of the
species and the mean and variance of the propensity among its
individuals (`mean_propensity`, `var_propensity`).

## Examples

``` r
lin <- dispersal_lineages(c("a", "b"), c(0, 0.5, 1))
n <- matrix(1:12, 2, 6, dimnames = list(NULL, lin$species))
summary(lin, n, groups = c("good", "bad"))
#> $frequency
#>    species group propensity abundance frequency
#> 1        a   all        0.0         3 0.1428571
#> 2        a   all        0.5         7 0.3333333
#> 3        a   all        1.0        11 0.5238095
#> 4        b   all        0.0        15 0.2631579
#> 5        b   all        0.5        19 0.3333333
#> 6        b   all        1.0        23 0.4035088
#> 7        a   bad        0.0         2 0.1666667
#> 8        a   bad        0.5         4 0.3333333
#> 9        a   bad        1.0         6 0.5000000
#> 10       b   bad        0.0         8 0.2666667
#> 11       b   bad        0.5        10 0.3333333
#> 12       b   bad        1.0        12 0.4000000
#> 13       a  good        0.0         1 0.1111111
#> 14       a  good        0.5         3 0.3333333
#> 15       a  good        1.0         5 0.5555556
#> 16       b  good        0.0         7 0.2592593
#> 17       b  good        0.5         9 0.3333333
#> 18       b  good        1.0        11 0.4074074
#> 
#> $mean
#>   species group abundance mean_propensity var_propensity
#> 1       a   all        21       0.6904762      0.1303855
#> 2       b   all        57       0.5701754      0.1617421
#> 3       a   bad        12       0.6666667      0.1388889
#> 4       b   bad        30       0.5666667      0.1622222
#> 5       a  good         9       0.7222222      0.1172840
#> 6       b  good        27       0.5740741      0.1611797
#> 
```
