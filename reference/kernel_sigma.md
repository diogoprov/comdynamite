# Axial standard deviation of a dispersal kernel

The axial standard deviation \\\sigma\\ of the dispersal distances of a
kernel on discrete sites, as used for Wright's dispersal neighbourhood
in [`wright()`](https://provetelab.org/comdynamite/reference/wright.md).
For emigrants from site \\s\\, with probability \\p\_{st}\\ of reaching
site \\t\\ at distance \\D\_{st}\\, \$\$\sigma_s = \sqrt{\frac{1}{n}
\sum_t p\_{st} D\_{st}^2},\$\$ with \\n\\ the number of dimensions of
the landscape: the mean squared distance of an isotropic kernel in two
dimensions is the sum of the variances along its two axes. For a
continuous isotropic kernel in two dimensions whose density falls as
\\\exp(-r/a)\\ with distance \\r\\, \\\sigma = \sqrt 3\\ a\\, and for a
Gaussian kernel with standard deviation \\a\\ on each axis, \\\sigma =
a\\. On a finite set of sites, emigrants from sites near an edge cannot
go beyond it, so their \\\sigma\\ is smaller, and a coarse grid does not
represent the kernel well near its centre; the value of interior sites
of a fine grid approaches the continuous one.

## Usage

``` r
kernel_sigma(kernel, dist, dimensions = 2)
```

## Arguments

- kernel:

  Square matrix of dispersal probabilities with source sites on rows,
  such as the result of
  [`dispersal_kernel()`](https://provetelab.org/comdynamite/reference/dispersal_kernel.md);
  rows are rescaled to sum to 1 and the diagonal is ignored, since
  emigrants leave their site.

- dist:

  Square matrix of distances among the same sites, or a `dist` object.
  Sites are matched by name when `kernel` and `dist` have names.

- dimensions:

  Number of dimensions of the landscape, 1 or 2.

## Value

A numeric vector with \\\sigma\\ for emigrants from each site, named as
the rows of `kernel`.

## References

Richardson, J. L., Urban, M. C., Bolnick, D. I., & Skelly, D. K. (2014).
Microgeographic adaptation and the spatial scale of evolution. *Trends
in Ecology & Evolution*, 29, 165–176.
[doi:10.1016/j.tree.2014.01.002](https://doi.org/10.1016/j.tree.2014.01.002)

## See also

Other trait variation among individuals:
[`coef.drift_test()`](https://provetelab.org/comdynamite/reference/coef.drift_test.md),
[`coef.mc_trait_gradient()`](https://provetelab.org/comdynamite/reference/coef.mc_trait_gradient.md),
[`coef.population_shifts()`](https://provetelab.org/comdynamite/reference/coef.population_shifts.md),
[`community_index()`](https://provetelab.org/comdynamite/reference/community_index.md),
[`drift_test()`](https://provetelab.org/comdynamite/reference/drift_test.md),
[`function_change()`](https://provetelab.org/comdynamite/reference/function_change.md),
[`neighbour_metrics`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md),
[`nested_variance()`](https://provetelab.org/comdynamite/reference/nested_variance.md),
[`null_intervals()`](https://provetelab.org/comdynamite/reference/null_intervals.md),
[`plot.mc_trait_gradient()`](https://provetelab.org/comdynamite/reference/plot.mc_trait_gradient.md),
[`plot.mc_trait_gradient_bayes()`](https://provetelab.org/comdynamite/reference/plot.mc_trait_gradient_bayes.md),
[`plot.mc_trait_gradient_phylo()`](https://provetelab.org/comdynamite/reference/plot.mc_trait_gradient_phylo.md),
[`plot.nested_variance()`](https://provetelab.org/comdynamite/reference/plot.nested_variance.md),
[`plot.trait_flex()`](https://provetelab.org/comdynamite/reference/plot.trait_flex.md),
[`plot.trait_rarefaction()`](https://provetelab.org/comdynamite/reference/plot.trait_rarefaction.md),
[`plot.tstats()`](https://provetelab.org/comdynamite/reference/plot.tstats.md),
[`plot_population_traits()`](https://provetelab.org/comdynamite/reference/plot_population_traits.md),
[`population_shifts()`](https://provetelab.org/comdynamite/reference/population_shifts.md),
[`population_stats()`](https://provetelab.org/comdynamite/reference/population_stats.md),
[`print.trait_flex()`](https://provetelab.org/comdynamite/reference/print.trait_flex.md),
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md),
[`subsample_individuals()`](https://provetelab.org/comdynamite/reference/subsample_individuals.md),
[`trait_change()`](https://provetelab.org/comdynamite/reference/trait_change.md),
[`trait_densities()`](https://provetelab.org/comdynamite/reference/trait_densities.md),
[`trait_flex()`](https://provetelab.org/comdynamite/reference/trait_flex.md),
[`trait_gradient()`](https://provetelab.org/comdynamite/reference/trait_gradient.md),
[`trait_gradient_bayes()`](https://provetelab.org/comdynamite/reference/trait_gradient_bayes.md),
[`trait_gradient_phylo()`](https://provetelab.org/comdynamite/reference/trait_gradient_phylo.md),
[`trait_gradient_test()`](https://provetelab.org/comdynamite/reference/trait_gradient_test.md),
[`trait_gradient_weights()`](https://provetelab.org/comdynamite/reference/trait_gradient_weights.md),
[`trait_rarefaction()`](https://provetelab.org/comdynamite/reference/trait_rarefaction.md),
[`tstats()`](https://provetelab.org/comdynamite/reference/tstats.md),
[`tstats_summary()`](https://provetelab.org/comdynamite/reference/tstats_summary.md),
[`wright()`](https://provetelab.org/comdynamite/reference/wright.md)

## Examples

``` r
grid <- expand.grid(x = seq(-10, 10, by = 0.5), y = seq(-10, 10, by = 0.5))
d <- as.matrix(stats::dist(grid))
centre <- which(grid$x == 0 & grid$y == 0)
# close to sqrt(3) for an exponential kernel with scale 1
kernel_sigma(dispersal_kernel(d, scale = 1), d)[centre]
#>      841 
#> 1.759564 
```
