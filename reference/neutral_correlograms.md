# Spatial autocorrelation test of neutral and niche patterns in species abundances

Applies the protocol of Diniz-Filho et al. (2012), which adapts the test
of Sokal & Wartenberg (1983) for isolation by distance to species
abundances. It asks whether the spatial structure of abundances is what
neutral dynamics with limited dispersal would produce, or whether
species share responses to a spatially structured factor.

## Usage

``` r
neutral_correlograms(
  comm,
  coords,
  env = NULL,
  space = NULL,
  n_classes = NULL,
  classes = c("equal_width", "equal_frequency"),
  truncation = NULL,
  mem_moran = 0.1,
  n_perm = 999,
  level = 0.05
)
```

## Arguments

- comm:

  A matrix or data frame of sites x species with abundances, species
  names in the columns. Missing values are not allowed.

- coords:

  A matrix or data frame of site coordinates, one row per site, in a
  projected system: distances are Euclidean. Sites are matched by name
  when `comm` and `coords` have names.

- env:

  Optional environmental predictors, one row per site, numeric columns.
  With `env`, the abundances are partitioned and the protocol is
  repeated on the abundances predicted by the pure spatial fraction.

- space:

  Optional spatial predictors, one row per site. `NULL` (the default)
  builds PCNM eigenvectors from `coords` when `env` is given.

- n_classes:

  Number of distance classes of the correlograms. `NULL` (the default)
  uses Sturges' rule on the number of pairs of sites; Diniz-Filho et
  al. (2012) used 20.

- classes:

  `"equal_width"` (the default), classes of equal width from 0 to the
  largest distance, or `"equal_frequency"`, classes with about the same
  number of pairs of sites.

- truncation:

  Truncation distance of the PCNM, in the units of `coords`. `NULL` (the
  default) uses the longest edge of the minimum spanning tree.

- mem_moran:

  PCNM eigenvectors are kept when their Moran's I in the first distance
  class is above this value (0.1, as in Diniz-Filho et al. 2012).

- n_perm:

  Number of permutations of the Mantel test.

- level:

  Significance level of the Moran's I coefficients, used for the
  intercept.

## Value

A list of class `neutral_correlograms` with `classes` (the bounds,
midpoints and number of pairs of each distance class), `n_sites`,
`level`, `observed` (the analysis of `comm`) and, with `env`,
`partition` (the fractions, with `r2` and `r2_adjusted`),
`partition_species` (the fractions of each species), `n_space` (the
number of spatial predictors) and `spatial` (the analysis of the
abundances predicted by the pure spatial fraction). Each analysis holds
`correlograms` (species x classes of Moran's I), `p_values`, `species`
(a data frame with \\I_1\\ and the intercept of each species),
`manhattan` and `correlation` (species x species matrices), and `mantel`
(the correlation, its p-value and the means of the two matrices).

## Details

Under neutral dynamics with limited and similar dispersal, species
abundances are spatially structured, but each species drifts on its own.
This gives three predictions: (i) the abundances of different species
are uncorrelated; (ii) their Moran's I correlograms are similar, with
positive autocorrelation at short distances; and (iii) there is no
relationship between the similarity of two correlograms and the
correlation between the two abundance surfaces. When some species
respond to a common environmental gradient, they become correlated with
each other and their correlograms become similar, so that pairs of
species with similar correlograms (small Manhattan distance) tend to be
correlated, and the Mantel correlation between the two matrices moves
away from zero (negative, with the matrices compared here).

The protocol has these steps:

1.  A Moran's I correlogram for each species, with `n_classes` distance
    classes of equal width (or with equal numbers of pairs of sites).
    Each coefficient is tested against its expectation under
    randomization (Cliff & Ord), two-sided. The coefficient of the first
    class (\\I_1\\) measures the strength of the spatial pattern, and
    the intercept is the midpoint of the first class whose coefficient
    is not significant at `level`.

2.  The Manhattan distance between each pair of correlograms, \\M\_{ij}
    = \sum_k \|I\_{ik} - I\_{jk}\| / k\\, from 0 for identical profiles
    to 2.

3.  The Pearson correlation between the abundances of each pair of
    species (matrix \\R\\).

4.  A Mantel test between \\M\\ and \\R\\, with species as replicates:
    the labels of the species of \\R\\ are permuted, and the p-value is
    two-sided.

With `env`, the abundances are also partitioned by redundancy analysis
into a pure environmental fraction \[a\], a spatially structured
environmental fraction \[b\], a pure spatial fraction \[c\], and a
residual \[d\], with adjusted \\R^2\\ (Peres-Neto et al. 2006). The
abundances predicted by the pure spatial fraction are the fitted values
of the model with environment and space minus those of the model with
environment alone, and the same protocol is applied to them. If the
variation partitioning separates niche from neutral components, the pure
spatial abundances should meet the three predictions whatever the number
of species that respond to the environment; if they do not, the pure
spatial fraction holds spatially structured factors missing from `env`.

Without `space`, the spatial predictors are principal coordinates of
neighbour matrices (PCNM, Borcard & Legendre 2002) built from `coords`:
distances above `truncation` are set to four times `truncation`, the
matrix is double-centred, and the eigenvectors with positive eigenvalues
are kept, as in Diniz-Filho et al. (2012), only when their Moran's I in
the first distance class is above `mem_moran`. The default truncation is
the longest edge of the minimum spanning tree of the sites, so that
every site is connected. Diniz-Filho et al. (2012) used instead a
distance close to the intercept of the correlograms; give it in
`truncation` to follow them.

Species without variation in abundance have no correlogram and are left
out, with a warning. Abundances are analysed as given; transform them
first if needed.

## References

Borcard, D., & Legendre, P. (2002). All-scale spatial analysis of
ecological data by means of principal coordinates of neighbour matrices.
*Ecological Modelling*, 153, 51–68.
[doi:10.1016/S0304-3800(01)00501-4](https://doi.org/10.1016/S0304-3800%2801%2900501-4)

Diniz-Filho, J. A. F., Siqueira, T., Padial, A. A., Rangel, T. F.,
Landeiro, V. L., & Bini, L. M. (2012). Spatial autocorrelation analysis
allows disentangling the balance between neutral and niche processes in
metacommunities. *Oikos*, 121, 201–210.
[doi:10.1111/j.1600-0706.2011.19563.x](https://doi.org/10.1111/j.1600-0706.2011.19563.x)

Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006).
Variation partitioning of species data matrices: estimation and
comparison of fractions. *Ecology*, 87, 2614–2625.
[doi:10.1890/0012-9658(2006)87\[2614:VPOSDM\]2.0.CO;2](https://doi.org/10.1890/0012-9658%282006%2987%5B2614%3AVPOSDM%5D2.0.CO%3B2)

Sokal, R. R., & Wartenberg, D. E. (1983). A test of spatial
autocorrelation analysis using an isolation-by-distance model.
*Genetics*, 105, 219–237.
[doi:10.1093/genetics/105.1.219](https://doi.org/10.1093/genetics/105.1.219)

## See also

[`plot_neutral_correlograms()`](https://provetelab.org/comdynamite/reference/plot_neutral_correlograms.md)
to draw the correlograms.

Other environment and space:
[`phylo_vector()`](https://provetelab.org/comdynamite/reference/phylo_vector.md),
[`plot.mc_phylo_vector()`](https://provetelab.org/comdynamite/reference/plot.mc_phylo_vector.md),
[`plot_neutral_correlograms()`](https://provetelab.org/comdynamite/reference/plot_neutral_correlograms.md),
[`plot_trait_partition()`](https://provetelab.org/comdynamite/reference/plot_trait_partition.md),
[`summary.neutral_correlograms()`](https://provetelab.org/comdynamite/reference/summary.neutral_correlograms.md),
[`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md)

## Examples

``` r
# simulated abundances on a 12 x 12 grid: smooth random surfaces for 8 species that
# drift independently, and 4 more species that also follow a west-east gradient
set.seed(2)
coords <- expand.grid(x = 1:12, y = 1:12)
near <- exp(-as.matrix(dist(coords)) / 2)
surface <- function() as.numeric(near %*% rnorm(nrow(coords)))
comm <- sapply(1:12, function(i) surface() + if (i > 8) coords$x else 0)
colnames(comm) <- paste0("sp", 1:12)
out <- neutral_correlograms(comm, coords, env = cbind(east = coords$x), n_classes = 10,
                            n_perm = 99)
#> neutral_correlograms() implements the method of:
#>   Diniz-Filho, J. A. F., Siqueira, T., Padial, A. A., Rangel, T. F., Landeiro, V. L., & Bini, L. M. (2012). Spatial autocorrelation analysis allows disentangling the balance between neutral and niche processes in metacommunities. Oikos, 121, 201-210. https://doi.org/10.1111/j.1600-0706.2011.19563.x
#>   Sokal, R. R., & Wartenberg, D. E. (1983). A test of spatial autocorrelation analysis using an isolation-by-distance model. Genetics, 105, 219-237. https://doi.org/10.1093/genetics/105.1.219
#>   Borcard, D., & Legendre, P. (2002). All-scale spatial analysis of ecological data by means of principal coordinates of neighbour matrices. Ecological Modelling, 153, 51-68. https://doi.org/10.1016/S0304-3800(01)00501-4
#>   Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006). Variation partitioning of species data matrices: estimation and comparison of fractions. Ecology, 87, 2614-2625. https://doi.org/10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2
#>   Clifford, P., Richardson, S., & Hémon, D. (1989). Assessing the significance of the correlation between two spatial processes. Biometrics, 45, 123-134. https://doi.org/10.2307/2532039
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
out
#> <neutral_correlograms> 10 distance classes
#> Abundances: 12 species; mean Moran's I in the first class 0.867
#>   mean correlation among abundances -0.0384; mean Manhattan distance among correlograms 0.398
#>   Mantel r (Manhattan x correlation) -0.269, p = 0.06
#> Adjusted fractions: [a] 0.0243, [b] 0.5800, [c] 0.3772, [d] 0.0186 (40 spatial predictors)
#> Pure spatial abundances [c]: 12 species; mean Moran's I in the first class 0.83
#>   mean correlation among abundances -0.0038; mean Manhattan distance among correlograms 0.271
#>   Mantel r (Manhattan x correlation) -0.149, p = 0.4
#> Under neutral dynamics: correlations near 0, similar correlograms, Mantel r near 0
```
