# Per-species diagnostics of neutral_correlograms()

Tabulates, for each species, the quantities that enter the protocol of
Diniz-Filho et al. (2012). The protocol tests neutrality at the level of
the assemblage: species are the replicates of one Mantel test, and a
single species has no test of its own, since a species that tracks a
spatially structured environment and one limited by dispersal can have
the same correlogram. These diagnostics therefore describe how each
species enters the overall result; they do not classify species as
neutral or niche-driven.

## Usage

``` r
# S3 method for class 'neutral_correlograms'
summary(
  object,
  threshold = 0.2,
  level = NULL,
  adjust = "holm",
  correction = c("clifford", "none"),
  n_perm = 999,
  ...
)
```

## Arguments

- object:

  The result of
  [`neutral_correlograms()`](https://provetelab.org/comdynamite/reference/neutral_correlograms.md).

- threshold:

  Manhattan distance below which two correlograms are counted as
  similar.

- level:

  Significance level of the correlations among abundances. `NULL` (the
  default) uses the level given to
  [`neutral_correlograms()`](https://provetelab.org/comdynamite/reference/neutral_correlograms.md).

- adjust:

  Method of [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  for the p-values of the correlations.

- correction:

  `"clifford"` (the default) tests the correlations among abundances
  with the effective number of sites of Clifford et al. (1989); `"none"`
  with the number of sites.

- n_perm:

  Number of permutations of the per-species Mantel correlations.

- ...:

  Not used.

## Value

A list of class `summary.neutral_correlograms` with `observed` and, with
`env`, `spatial`, data frames with one row per species, and the settings
used.

## Details

For each species, the table has:

- `I1`, `p1` and `intercept`: Moran's I in the first distance class, its
  p-value, and the midpoint of the first class whose coefficient is not
  significant.

- `a`, `b`, `c` and `d` (with `env`): the adjusted fractions of the
  variation of the species explained by environment alone, by spatially
  structured environment, by space alone, and left unexplained, from the
  same models as the partition of the assemblage.

- `partners` and `partner_names`: the number and names of the other
  species whose correlogram is similar (Manhattan distance below
  `threshold`) and whose abundances are correlated with those of the
  species (Pearson correlation with a p-value below `level` after
  adjustment by `adjust` over all pairs; see below for the test).
  Diniz-Filho et al. (2012) expected such groups of species when some
  respond to a common factor, and gave 0.2 as a rough critical value of
  the Manhattan distance among correlograms.

- `mantel_r` and `mantel_p`: the correlation between the row of the
  species in the matrix of Manhattan distances and its row in the matrix
  of correlations, and its two-sided p-value from permutations of the
  species. A negative value means that the species is more correlated
  with the species whose correlograms resemble its own.

Spatial autocorrelation reduces the effective number of sites, so that
the usual test of a correlation between two autocorrelated surfaces
gives p-values that are too small. With `correction = "clifford"` (the
default), each correlation is tested with the effective number of sites
of Clifford et al. (1989), \\n' = 1 + 1/\hat\sigma^2_r\\, where
\\\hat\sigma^2_r = (n + \sum_k n_k I\_{x}(k) I\_{y}(k)) / n^2\\, \\n_k\\
is the number of ordered pairs of sites in distance class \\k\\, and
\\I_x(k)\\ and \\I_y(k)\\ are the Moran's I of the two species in that
class, already in the correlograms. `"none"` uses the number of sites.
The same table is given for the abundances predicted by the pure spatial
fraction, where the tests of the correlations are less meaningful, since
those abundances are combinations of a few spatial predictors.

## References

Clifford, P., Richardson, S., & Hémon, D. (1989). Assessing the
significance of the correlation between two spatial processes.
*Biometrics*, 45, 123–134.
[doi:10.2307/2532039](https://doi.org/10.2307/2532039)

Diniz-Filho, J. A. F., Siqueira, T., Padial, A. A., Rangel, T. F.,
Landeiro, V. L., & Bini, L. M. (2012). Spatial autocorrelation analysis
allows disentangling the balance between neutral and niche processes in
metacommunities. *Oikos*, 121, 201–210.
[doi:10.1111/j.1600-0706.2011.19563.x](https://doi.org/10.1111/j.1600-0706.2011.19563.x)

## See also

Other environment and space:
[`neutral_correlograms()`](https://provetelab.org/comdynamite/reference/neutral_correlograms.md),
[`phylo_vector()`](https://provetelab.org/comdynamite/reference/phylo_vector.md),
[`plot.mc_phylo_vector()`](https://provetelab.org/comdynamite/reference/plot.mc_phylo_vector.md),
[`plot_neutral_correlograms()`](https://provetelab.org/comdynamite/reference/plot_neutral_correlograms.md),
[`plot_trait_partition()`](https://provetelab.org/comdynamite/reference/plot_trait_partition.md),
[`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md)

## Examples

``` r
set.seed(2)
coords <- expand.grid(x = 1:12, y = 1:12)
near <- exp(-as.matrix(dist(coords)) / 2)
surface <- function() as.numeric(near %*% rnorm(nrow(coords)))
comm <- sapply(1:8, function(i) surface() + if (i > 5) coords$x else 0)
colnames(comm) <- paste0("sp", 1:8)
out <- neutral_correlograms(comm, coords, env = cbind(east = coords$x), n_classes = 10,
                            n_perm = 99)
summary(out, n_perm = 99)
#> <summary.neutral_correlograms> 8 species, 144 sites
#> partners: similar correlograms (Manhattan < 0.2) and correlated abundances (holm-adjusted p < 0.05, effective number of sites of Clifford et al. 1989)
#> Abundances (Mantel r -0.11, p = 0.54)
#>  species    I1 p1 intercept     a     b     c     d partners mantel_r mantel_p
#>      sp1 0.835  0    10.112 0.007 0.150 0.805 0.038        0    0.711     0.07
#>      sp2 0.847  0        NA 0.001 0.269 0.663 0.067        0   -0.170     0.71
#>      sp3 0.823  0        NA 0.005 0.092 0.870 0.034        0    0.168     0.70
#>      sp4 0.937  0        NA 0.004 0.150 0.826 0.020        0   -0.268     0.51
#>      sp5 0.861  0     5.445 0.001 0.367 0.596 0.036        0   -0.458     0.33
#>      sp6 0.812  0        NA 0.047 0.741 0.200 0.012        0   -0.257     0.55
#>      sp7 0.914  0        NA 0.025 0.757 0.212 0.006        0   -0.206     0.57
#>      sp8 0.719  0        NA 0.086 0.457 0.431 0.026        0   -0.218     0.63
#>  partner_names
#>               
#>               
#>               
#>               
#>               
#>               
#>               
#>               
#> Pure spatial abundances [c] (Mantel r -0.29, p = 0.08)
#>  species    I1 p1 intercept partners mantel_r mantel_p partner_names
#>      sp1 0.853  0        NA        0   -0.339     0.45              
#>      sp2 0.811  0     7.000        0   -0.550     0.23              
#>      sp3 0.847  0        NA        0   -0.509     0.24              
#>      sp4 0.950  0        NA        0   -0.620     0.13              
#>      sp5 0.785  0     3.889        0    0.560     0.10              
#>      sp6 0.829  0     3.889        0   -0.348     0.39              
#>      sp7 0.914  0    11.667        0   -0.132     0.74              
#>      sp8 0.786  0        NA        0   -0.572     0.17              
#> Diagnostics of each species, not tests of neutrality: the protocol tests the assemblage as a whole
```
