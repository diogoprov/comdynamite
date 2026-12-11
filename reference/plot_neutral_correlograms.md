# Plot the correlograms of neutral_correlograms()

Draws the Moran's I correlogram of each species, for the observed
abundances and, when
[`neutral_correlograms()`](https://provetelab.org/comdynamite/reference/neutral_correlograms.md)
was given `env`, for the abundances predicted by the pure spatial
fraction. Filled points are significant at `level`. Each correlogram is
labelled with its species name at its last distance class; the labels
are placed by ggrepel when it is installed, so that they do not overlap,
and drawn in place otherwise.

## Usage

``` r
plot_neutral_correlograms(
  x,
  level = 0.05,
  colour = "#0072B2",
  colour_species = FALSE,
  labels = TRUE,
  label_size = 3
)
```

## Arguments

- x:

  The result of
  [`neutral_correlograms()`](https://provetelab.org/comdynamite/reference/neutral_correlograms.md).

- level:

  Significance level for the filled points.

- colour:

  Colour of the lines and points, when `colour_species` is `FALSE`.

- colour_species:

  Give each species its own colour, in its line, points and label? The
  colours come from the default discrete scale of ggplot2; add
  [`ggplot2::scale_colour_manual()`](https://ggplot2.tidyverse.org/reference/scale_manual.html)
  to the plot to choose them. Without `labels`, a legend shows the
  species.

- labels:

  Label each correlogram with its species name? Underscores in the names
  are shown as spaces.

- label_size:

  Size of the labels, in mm.

## Value

A ggplot object.

## See also

Other environment and space:
[`neutral_correlograms()`](https://provetelab.org/comdynamite/reference/neutral_correlograms.md),
[`phylo_vector()`](https://provetelab.org/comdynamite/reference/phylo_vector.md),
[`plot.mc_phylo_vector()`](https://provetelab.org/comdynamite/reference/plot.mc_phylo_vector.md),
[`plot_trait_partition()`](https://provetelab.org/comdynamite/reference/plot_trait_partition.md),
[`summary.neutral_correlograms()`](https://provetelab.org/comdynamite/reference/summary.neutral_correlograms.md),
[`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md)

## Examples

``` r
set.seed(2)
coords <- expand.grid(x = 1:10, y = 1:10)
near <- exp(-as.matrix(dist(coords)) / 2)
comm <- sapply(1:6, function(i) as.numeric(near %*% rnorm(100)))
colnames(comm) <- paste0("sp", 1:6)
plot_neutral_correlograms(neutral_correlograms(comm, coords, n_classes = 8, n_perm = 9))
```
