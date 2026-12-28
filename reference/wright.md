# Divergence between populations in units of dispersal neighbourhoods

Computes the wright of Richardson et al. (2014, Box 2), a measure of the
divergence of a trait between two populations relative to the dispersal
of the organism, for every pair of populations: \$\$w = \frac{\|\bar
x_1 - \bar x_2\|}{d\\ s_p},\$\$ where \\\bar x_1\\ and \\\bar x_2\\ are
the mean traits of the two populations, \\s_p\\ the pooled standard
deviation within populations and \\d\\ the distance between them in
dispersal neighbourhoods. The units of the wright are trait standard
deviations per neighbourhood.

## Usage

``` r
wright(
  x,
  group,
  dist,
  sigma,
  k = 4,
  pooling = c("pair", "all"),
  test = c("welch", "none"),
  p_adjust = "BH",
  level = 0.05
)
```

## Arguments

- x:

  Numeric vector with the trait of each individual, without missing
  values.

- group:

  Population of each individual, a vector of the same length as `x`
  (converted to character), in the same order or with the same names.
  Each population needs a row and a column of `dist` with its name.

- dist:

  Distances among populations: a square symmetric matrix with row and
  column names, or a `dist` object with labels, in the units of `sigma`.

- sigma:

  Axial standard deviation of dispersal distances, one or more positive
  numbers. With several, the result has one row per pair and value.

- k:

  Correction for the kurtosis of the kernel in the area of the
  neighbourhood, one positive number: 4 for a normal kernel, lower for
  leptokurtic ones.

- pooling:

  Which populations enter \\s_p\\: `"pair"` (the default), the two
  populations of each pair, as in the haldane, or `"all"`, all the
  populations given.

- test:

  `"welch"` (the default) for a Welch two-sample t test of the
  difference of means of each pair, or `"none"`.

- p_adjust:

  Method of [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  for the p-values of all pairs, one string.

- level:

  Level at which an adjusted p-value counts as significant for
  `microgeographic`, one number between 0 and 1.

## Value

A data frame with one row per pair of populations (and value of
`sigma`): `population_1`, `population_2`, `n_1` and `n_2` (individuals),
`distance`, `difference` (the absolute difference of means), `s_p`,
`difference_sd` (the difference in units of `s_p`), `sigma`, `d`
(distance in neighbourhood radii), `w` (the wright), `p`, `p_adjusted`
and `microgeographic`. The test needs two or more individuals in each
population of the pair, with some variance in at least one, and gives
`NA` otherwise or with `test = "none"`; `w` is `Inf` for populations at
the same place that differ.

## Details

Wright's dispersal neighbourhood is a circle whose area is \\k \pi
\sigma^2\\, where \\\sigma\\ is the axial standard deviation of
dispersal distances and \\k = 4\\ for a normal kernel, with lower values
for leptokurtic kernels (equation I of Richardson et al. 2014). Its
radius is therefore \\\sigma \sqrt k\\, or \\2\sigma\\ for a normal
kernel, and the distance in neighbourhoods is taken here as \\d = D /
(\sigma \sqrt k)\\, with \\D\\ the distance between the populations.
This reading of Box 2 counts neighbourhoods by their radius, so that \\d
\< 1\\ means that the populations are closer than one neighbourhood
radius, which is the condition of microgeographic divergence given
there; the article does not write the formula for \\d\\ explicitly.
`microgeographic` marks the pairs with \\d \< 1\\ and a significant
difference of means.

Richardson et al. (2014) defined the wright for genetically determined
traits, and asked also that the divergence be shown to be adaptive. With
traits measured in the field, or with the phenotypes of
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md),
which include plasticity, the result is a phenotypic wright, and a
significant difference is not evidence of adaptation by itself. The
value of \\\sigma\\ is rarely known for natural populations: giving
several values shows how the conclusion depends on it. In a simulation
it can be computed from the dispersal kernel with
[`kernel_sigma()`](https://provetelab.org/comdynamite/reference/kernel_sigma.md).
In simulations with known dispersal (article "What the wright can and
cannot tell"), the size of the phenotypic wright did not identify
whether divergence came from local selection, plasticity or drift, since
their ranking changed with the dispersal kernel; the association between
divergence and environmental difference, given distance, separated them
better.

## References

Richardson, J. L., Urban, M. C., Bolnick, D. I., & Skelly, D. K. (2014).
Microgeographic adaptation and the spatial scale of evolution. *Trends
in Ecology & Evolution*, 29, 165–176.
[doi:10.1016/j.tree.2014.01.002](https://doi.org/10.1016/j.tree.2014.01.002)

## See also

[`kernel_sigma()`](https://provetelab.org/comdynamite/reference/kernel_sigma.md)
for the \\\sigma\\ of a dispersal kernel.

Other trait variation among individuals:
[`coef.drift_test()`](https://provetelab.org/comdynamite/reference/coef.drift_test.md),
[`coef.mc_trait_gradient()`](https://provetelab.org/comdynamite/reference/coef.mc_trait_gradient.md),
[`coef.population_shifts()`](https://provetelab.org/comdynamite/reference/coef.population_shifts.md),
[`community_index()`](https://provetelab.org/comdynamite/reference/community_index.md),
[`drift_test()`](https://provetelab.org/comdynamite/reference/drift_test.md),
[`function_change()`](https://provetelab.org/comdynamite/reference/function_change.md),
[`kernel_sigma()`](https://provetelab.org/comdynamite/reference/kernel_sigma.md),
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
[`tstats_summary()`](https://provetelab.org/comdynamite/reference/tstats_summary.md)

## Examples

``` r
set.seed(1)
coords <- cbind(x = c(0, 0.5, 3), y = 0)
rownames(coords) <- c("A", "B", "C")
trait <- c(stats::rnorm(20, 10), stats::rnorm(20, 10.2), stats::rnorm(20, 12))
pond <- rep(rownames(coords), each = 20)
wright(trait, pond, stats::dist(coords), sigma = c(0.25, 1))
#> wright() implements the method of:
#>   Richardson, J. L., Urban, M. C., Bolnick, D. I., & Skelly, D. K. (2014). Microgeographic adaptation and the spatial scale of evolution. Trends in Ecology & Evolution, 29, 165-176. https://doi.org/10.1016/j.tree.2014.01.002
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
#>   population_1 population_2 n_1 n_2 distance  difference       s_p
#> 1            A            B  20  20      0.5 0.003004605 0.8925552
#> 2            A            C  20  20      3.0 1.948272896 0.8630424
#> 3            B            C  20  20      2.5 1.945268291 0.8411092
#> 4            A            B  20  20      0.5 0.003004605 0.8925552
#> 5            A            C  20  20      3.0 1.948272896 0.8630424
#> 6            B            C  20  20      2.5 1.945268291 0.8411092
#>   difference_sd sigma    d           w            p   p_adjusted
#> 1   0.003366296  0.25 1.00 0.003366296 9.915624e-01 9.915624e-01
#> 2   2.257447488  0.25 6.00 0.376241248 1.729586e-08 2.594379e-08
#> 3   2.312741668  0.25 5.00 0.462548334 9.593423e-09 2.594379e-08
#> 4   0.003366296  1.00 0.25 0.013465184 9.915624e-01 9.915624e-01
#> 5   2.257447488  1.00 1.50 1.504964992 1.729586e-08 2.594379e-08
#> 6   2.312741668  1.00 1.25 1.850193335 9.593423e-09 2.594379e-08
#>   microgeographic
#> 1           FALSE
#> 2           FALSE
#> 3           FALSE
#> 4           FALSE
#> 5           FALSE
#> 6           FALSE
```
