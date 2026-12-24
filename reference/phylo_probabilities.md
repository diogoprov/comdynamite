# Probabilities per species with phylogenetic signal

Draws one probability per species, such as the detection or availability
of
[`observe_detection()`](https://provetelab.org/comdynamite/reference/observe_detection.md),
from a trait that evolves on the tree, so that close relatives have
similar probabilities. This is the case in which imperfect detection can
be confused with community assembly: when whole clades are hard to
detect, the recorded communities lack them, as they would under
environmental filtering (Si et al. 2018).

## Usage

``` r
phylo_probabilities(tree, mean, sd = 1, lambda = 1, latent = NULL)
```

## Arguments

- tree:

  A `phylo` tree with branch lengths. The probabilities are named by its
  tips.

- mean:

  Mean probability over the species, strictly between 0 and 1.

- sd:

  Standard deviation of the probabilities on the logit scale, 0 or more.
  0 gives every species `mean`.

- lambda:

  Pagel's lambda of the latent trait, between 0 and 1. Ignored with
  `latent`.

- latent:

  Optional latent trait to use instead of the Brownian draw: a numeric
  vector named by the tips of `tree`, or a one-column matrix with them
  as row names (as from
  [`trait_ou()`](https://provetelab.org/comdynamite/reference/trait_ou.md)).
  Only its ranks and relative spacing matter, since it is standardised.

## Value

A numeric vector of probabilities named by the tips of `tree`, ready for
`detection`, `availability` or `step_availability` of
[`observe_detection()`](https://provetelab.org/comdynamite/reference/observe_detection.md).
The attribute `latent` holds the standardised latent trait and
`intercept` the intercept \\b\\ on the logit scale.

## Details

A latent trait \\z\\ is drawn by Brownian motion with Pagel's lambda
([`trait_bm()`](https://provetelab.org/comdynamite/reference/trait_bm.md)),
or given as `latent`, and standardised to mean 0 and standard deviation
1 over the species. The probability of species \\j\\ is then \$\$p_j =
\mathrm{logit}^{-1}(b + s z_j),\$\$ with \\s\\ = `sd`, the standard
deviation on the logit scale, and the intercept \\b\\ chosen so that the
mean of \\p\\ over the species equals `mean` exactly. With `lambda = 1`
the trait has the signal of Brownian motion; with `lambda = 0` the
values of the species are independent and have the same distribution,
which makes a control without signal for the same `mean` and `sd`. Other
models of evolution, such as
[`trait_ou()`](https://provetelab.org/comdynamite/reference/trait_ou.md),
enter through `latent`.

## References

Si, X., Cadotte, M. W., Zhao, Y., Zhou, H., Zeng, D., Li, J., Jin, T.,
Ren, P., Wang, Y., Ding, P., & Tingley, M. W. (2018). The importance of
accounting for imperfect detection when estimating functional and
phylogenetic community structure. *Ecology*, 99, 2103–2112.
[doi:10.1002/ecy.2438](https://doi.org/10.1002/ecy.2438)

## See also

[`observe_detection()`](https://provetelab.org/comdynamite/reference/observe_detection.md),
[`trait_bm()`](https://provetelab.org/comdynamite/reference/trait_bm.md),
[`trait_ou()`](https://provetelab.org/comdynamite/reference/trait_ou.md).

Other inference:
[`abc_calibrate()`](https://provetelab.org/comdynamite/reference/abc_calibrate.md),
[`abc_choose()`](https://provetelab.org/comdynamite/reference/abc_choose.md),
[`abc_cv()`](https://provetelab.org/comdynamite/reference/abc_cv.md),
[`abc_diagnose()`](https://provetelab.org/comdynamite/reference/abc_diagnose.md),
[`abc_fit()`](https://provetelab.org/comdynamite/reference/abc_fit.md),
[`abc_ppc()`](https://provetelab.org/comdynamite/reference/abc_ppc.md),
[`abc_recovery()`](https://provetelab.org/comdynamite/reference/abc_recovery.md),
[`abc_sequential()`](https://provetelab.org/comdynamite/reference/abc_sequential.md),
[`abc_table()`](https://provetelab.org/comdynamite/reference/abc_table.md),
[`fold_summarise()`](https://provetelab.org/comdynamite/reference/fold_summarise.md),
[`nobs.mc_node_test()`](https://provetelab.org/comdynamite/reference/nobs.mc_node_test.md),
[`observe_detection()`](https://provetelab.org/comdynamite/reference/observe_detection.md),
[`plot.mc_abc_choice()`](https://provetelab.org/comdynamite/reference/plot.mc_abc_choice.md),
[`plot.mc_abc_fit()`](https://provetelab.org/comdynamite/reference/plot.mc_abc_fit.md),
[`spatial_folds()`](https://provetelab.org/comdynamite/reference/spatial_folds.md)

## Examples

``` r
set.seed(1)
tree <- ape::rcoal(10)
p <- phylo_probabilities(tree, mean = 0.3, sd = 1.5)
round(p, 2)
#>   t6   t4   t9   t8   t2   t7   t1   t3  t10   t5 
#> 0.42 0.04 0.03 0.15 0.44 0.24 0.78 0.60 0.17 0.12 
#> attr(,"latent")
#>           t6           t4           t9           t8           t2           t7 
#>  0.579692454 -1.359405218 -1.444752091 -0.347247950  0.638127443  0.009162535 
#>           t1           t3          t10           t5 
#>  1.653160702  1.062904342 -0.284602554 -0.507039664 
#> attr(,"intercept")
#> [1] -1.188105
mean(p)
#> [1] 0.3
# without signal, for comparison
p0 <- phylo_probabilities(tree, mean = 0.3, sd = 1.5, lambda = 0)
# with an Ornstein-Uhlenbeck trait
z <- trait_ou(tree, alpha = 2)
phylo_probabilities(tree, mean = 0.3, latent = z)
#>        t6        t4        t9        t8        t2        t7        t1        t3 
#> 0.2736434 0.1861183 0.1377529 0.4282290 0.2165067 0.0904708 0.1962946 0.6157121 
#>       t10        t5 
#> 0.6829607 0.1723116 
#> attr(,"latent")
#>          t6          t4          t9          t8          t2          t7 
#>  0.01468468 -0.48453282 -0.84318038  0.70181957 -0.29524091 -1.31700003 
#>          t1          t3         t10          t5 
#> -0.41871651  1.46228725  1.75831178 -0.57843264 
#> attr(,"intercept")
#> [1] -0.9909
tree <- treeshapesim::sim_tree_shape(8)
sim <- simulate_metacommunity(landscape_grid(side = 4), species_traits(tree, 0.5),
                              competition_matrix(tree, "none"), dispersal = 0.05,
                              n_steps = 40)
seen <- observe_detection(sim, detection = phylo_probabilities(tree, 0.1, sd = 2),
                          visits = 3, record = "presence")
```
