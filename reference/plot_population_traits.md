# Plot the trait distributions of populations within communities

Draws, in one panel per site, the trait probability density of each
population from
[`trait_densities()`](https://provetelab.org/comdynamite/reference/trait_densities.md),
filled with the colour of its species and with adjustable transparency,
the density of the community as a black line and the individuals as a
rug. With `weighted = TRUE` (the default) each population is scaled by
its relative abundance, so that the populations of a site add up to the
community line; with `weighted = FALSE` every population integrates to
one, which shows the shape of rare populations.

## Usage

``` r
plot_population_traits(
  individuals,
  trait = "trait",
  site = "site",
  species = "species",
  abundance = NULL,
  sites = NULL,
  weighted = TRUE,
  community = TRUE,
  rug = TRUE,
  alpha = 0.35,
  colours = NULL,
  highlight = NULL,
  bw = NULL,
  n = 512,
  ncol = NULL,
  scales = "free_y"
)
```

## Arguments

- individuals:

  Data frame with one row per individual.

- trait:

  Name of the column with the trait. One character string.

- site, species:

  Names of the columns with the site and the species. One character
  string each.

- abundance:

  Name of a column with the abundance of each population (the same value
  for all its individuals), or `NULL` to weight populations by the
  number of individuals measured. One character string or `NULL`.

- sites:

  Sites to draw; `NULL` (the default) draws all.

- weighted:

  Scale the population densities by their relative abundances? `TRUE` or
  `FALSE`.

- community:

  Draw the density of the community? `TRUE` or `FALSE`.

- rug:

  Draw the individuals as a rug? `TRUE` or `FALSE`.

- alpha:

  Transparency of the population densities: one number from 0
  (transparent) to 1 (opaque).

- colours:

  Colours of the species: unnamed, in the order of first appearance in
  `individuals`, or named by species. `NULL` (the default) uses the
  Okabe-Ito palette for up to seven species and
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)
  (`"Dark 3"`) for more. With `highlight`, the colours of the
  highlighted species only.

- highlight:

  Species to draw in colour, on top of the others, which are drawn in
  grey and left out of the legend. Useful when a site holds many
  species, whose colours cannot all be told apart.

- bw:

  Bandwidth of the kernel (one number greater than 0), or `NULL` for the
  rule above.

- n:

  Number of points of the grid of trait values. One whole number, 2 or
  more.

- ncol, scales:

  Passed to
  [`ggplot2::facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html):
  one whole number (or `NULL`) and one character string.

## Value

A ggplot object.

## Details

With many species, `highlight` draws a few of them in colour and the
rest in grey. For traits whose spread grows with their mean, such as
body size, see the note on the bandwidth in
[`trait_densities()`](https://provetelab.org/comdynamite/reference/trait_densities.md).

The ggplot object can be changed further, for instance with
`+ ggplot2::facet_wrap(~ site, ncol = 2)`,
`+ ggplot2::scale_fill_viridis_d()` or `+ ggplot2::theme_classic()`.

## See also

[`trait_densities()`](https://provetelab.org/comdynamite/reference/trait_densities.md),
[`tstats()`](https://provetelab.org/comdynamite/reference/tstats.md).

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
set.seed(1)
ind <- data.frame(site = rep(paste0("s", 1:4), each = 40),
                  species = sample(c("a", "b", "c"), 160, replace = TRUE))
ind$size <- c(a = 10, b = 14, c = 17)[ind$species] + rnorm(160)
plot_population_traits(ind, "size")

plot_population_traits(ind, "size", weighted = FALSE, alpha = 0.2, sites = c("s1", "s2"))
```
