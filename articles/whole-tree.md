# Testing the whole tree

[`node_test()`](https://provetelab.org/comdynamite/reference/node_test.md)
asks which clades respond to the environment. Peres-Neto & Kembel (2015)
proposed two frameworks that ask whether phylogenetic composition
follows the environment across the whole tree, and both are in the
package. The results below are simulated.

``` r

library(comdynamite)

set.seed(1)
tree <- treeshapesim::sim_tree_shape(20)
traits <- species_traits(tree, lambda = 1, optima_range = c(-1, 101), rmax_range = c(0, 30))
env <- runif(50, 0, 100)
comm <- simulate_static(traits, env, incidence = TRUE)$abundance
keep <- rowSums(comm) > 0
comm <- comm[keep, ]
env <- env[keep]
```

## Phylogenetic community composition

[`pcc_test()`](https://provetelab.org/comdynamite/reference/pcc_test.md)
takes the principal coordinates of the distances among species, averages
them within sites, and regresses each average on the predictors. The
test statistic is the variance of the adjusted R2 across eigenvectors,
and the value to report is the mean of the positive adjusted R2.

``` r

pcc <- pcc_test(comm, tree, env, n_perm = 199)
#> pcc_test() implements the method of:
#>   Peres-Neto, P. R., & Kembel, S. W. (2015). Phylogenetic gradient analysis: environmental drivers of phylogenetic variation across ecological communities. Plant Ecology, 216, 709-724. https://doi.org/10.1007/s11258-014-0405-0
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
pcc
#> <mc_pcc> phylogenetic community composition
#> mean positive adjusted R2: 0.0965 
#> permutations: 199 free of sites, 199 of species; smallest possible p: 0.005
#> p (sites): 0.005  p (species): 0.005  p (max): 0.005
```

## Phylogenetic beta diversity

[`phylo_beta_test()`](https://provetelab.org/comdynamite/reference/phylo_beta_test.md)
starts from the distance between communities given by
[`phylo_beta()`](https://provetelab.org/comdynamite/reference/phylo_beta.md),
the mean phylogenetic distance between their species, and fits a
distance-based redundancy analysis.

``` r

beta <- phylo_beta_test(comm, tree, env, n_perm = 199)
#> phylo_beta_test() implements the method of:
#>   Peres-Neto, P. R., & Kembel, S. W. (2015). Phylogenetic gradient analysis: environmental drivers of phylogenetic variation across ecological communities. Plant Ecology, 216, 709-724. https://doi.org/10.1007/s11258-014-0405-0
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
beta
#> <mc_phylo_beta> phylogenetic beta diversity
#> adjusted R2: 0.221  pseudo-F: 14.9 
#> permutations: 199 free of sites, 199 of species; smallest possible p: 0.005
#> p (sites): 0.005  p (species): 0.005  p (max): 0.005
```

`scores` holds the sites on the principal coordinates of the predicted
matrix, which the authors suggest using to order sites in a heatmap of
the community matrix.
[`plot_phylo_beta()`](https://provetelab.org/comdynamite/reference/plot_phylo_beta.md)
draws it, with species in the order of the tree, so that clades replace
each other along the sites when composition follows the environment.

``` r

plot_phylo_beta(beta, comm, tree)
```

![](whole-tree_files/figure-html/unnamed-chunk-5-1.png)

## Principal coordinates of phylogenetic structure

[`pcps_test()`](https://provetelab.org/comdynamite/reference/pcps_test.md)
computes the principal coordinates of phylogenetic structure (Duarte
2011; Duarte et al. 2016), the method of the package PCPS (Debastiani &
Duarte 2014). By phylogenetic fuzzy weighting (Pillar & Duarte 2010),
each species shares its relative abundance with its relatives, in
proportion to their similarity on the tree, and the principal
coordinates of the resulting matrix order sites by phylogenetic
composition. The test covers all the dissimilarity and, separately, each
axis in `axes`, whose `share` is its part of the variation.

``` r

pcps <- pcps_test(comm, tree, env, n_perm = 199)
#> pcps_test() implements the method of:
#>   Pillar, V. D., & Duarte, L. D. S. (2010). A framework for metacommunity analysis of phylogenetic structure. Ecology Letters, 13, 587-596. https://doi.org/10.1111/j.1461-0248.2010.01456.x
#>   Duarte, L. D. S., Debastiani, V. J., Freitas, A. V. L., & Pillar, V. D. (2016). Dissecting phylogenetic fuzzy weighting: theory and application in metacommunity phylogenetics. Methods in Ecology and Evolution, 7, 937-946. https://doi.org/10.1111/2041-210X.12547
#>   Debastiani, V. J., & Duarte, L. D. S. (2014). PCPS -- an R-package for exploring phylogenetic eigenvectors across metacommunities. Frontiers of Biogeography, 6. https://doi.org/10.21425/F5FBG22943
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
pcps
#> <mc_pcps> principal coordinates of phylogenetic structure
#> permutations: 199 free of sites, 199 of species; smallest possible p: 0.005
#>   test share     r2 statistic p_site p_species p_max
#>  whole 1.000 0.4989    47.793  0.005     0.025 0.025
#>  pcps1 0.541 0.9126   500.958  0.005     0.075 0.075
#>  pcps2 0.137 0.0133     0.648  0.445     0.735 0.735
```

Unlike the method of
[`pcc_test()`](https://provetelab.org/comdynamite/reference/pcc_test.md),
which works on eigenvectors of the tree, this one takes eigenvectors of
the sites, so `scores` can be plotted against the environment.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the sites
on the first two axes, coloured by the environment, with each species as
an arrow from the correlation of its column of the matrix P with the
axes.

``` r

plot(pcps)
```

![](whole-tree_files/figure-html/unnamed-chunk-7-1.png)

With many species the arrows are hard to read. `clades` draws the
species as stars grouped into clades instead, either the k deepest
clades of the tree or groups given by name, such as families, as in Fig.
1 of Debastiani & Duarte (2014). The plot then shows which lineages go
with which sites.

``` r

plot(pcps, clades = 4, species_labels = FALSE)
```

![](whole-tree_files/figure-html/unnamed-chunk-8-1.png)

The package PCPS also draws a curve of phylogenetic signal at the
metacommunity level (`pcps.curve()`), from regressions of
community-weighted mean traits on an increasing number of axes. In
simulations by its authors, the curve of traits with low or high
phylogenetic signal did not depart from that expected under Brownian
motion (Duarte et al. 2018).

We tested the curve in `data-raw/validation_pcps_curve.R`, with criteria
set in advance: 15 scenarios that cross the signal in the trait with the
signal in the distributions, or in which the trait is the environmental
filter, each with 30 or 100 sites and species, 1000 replicates and 199
null draws. Each curve was summarised by its area relative to the 1:1
line. The table gives the rejection rate at 5% in the worst scenario of
each criterion.

| Null model and statistic | Type I error (at most 0.07) | Power (at least 0.80) | Rejections for another reason (at most 0.07) |
|----|----|----|----|
| Brownian traits (Duarte et al. 2018), area | 0.055 | 0.128 | 0.328 |
| Tips shuffled (Debastiani & Duarte 2014), area | 0.060 | 0.181 | 0.196 |
| Tips shuffled, mean R2 over the axes | 0.065 | 0.916 | 0.137 |

Power was measured with 100 sites and species. For the Brownian null it
is the lower of the powers against a trait without signal and against
one with more signal than under Brownian motion; for the tips shuffled,
there was signal in both the trait and the distributions. The last
column refers to a Brownian trait that is itself the filter, for the
first null, and to signal in the distributions but not in the trait, for
the second. The third row was added after a pilot and before the full
run, which used another seed.

No row meets the three criteria, so comdynamite does not implement the
curve. Shuffling the tips with the mean R2 detects signal well, but a
rejection does not show that the signal is in the trait. Reading the
figure axis by axis, as a departure from the 95% envelope anywhere,
rejected a true null in up to 40% (Brownian traits) and 65% (tips
shuffled) of the replicates. Correcting the regression of the
community-weighted mean on the environment for phylogeny only when the
curve departs from the null with shuffled tips raised the type I error
by up to 0.285 over always correcting. This rule is ours, since Duarte
et al. (2018) give none. The curve does not replace a direct test of
phylogenetic signal in the trait, which we did not compare here.

When sites are neighbours and the environment and the communities are
both autocorrelated, free permutations of sites reject far too often.
`site_permutations` takes a restricted null model, such as
[`torus_permutations()`](https://provetelab.org/comdynamite/reference/torus_permutations.md)
on a complete grid, in
[`pcc_test()`](https://provetelab.org/comdynamite/reference/pcc_test.md),
[`phylo_beta_test()`](https://provetelab.org/comdynamite/reference/phylo_beta_test.md)
and
[`pcps_test()`](https://provetelab.org/comdynamite/reference/pcps_test.md)
alike. The help of
[`pcps_test()`](https://provetelab.org/comdynamite/reference/pcps_test.md)
gives the rates, including those in a landscape with edges, where the
torus still rejects too often when fields are broad.

## Reading the two p-values

All these functions permute sites, which breaks the link between
composition and environment, and species across the tips, which breaks
the link between composition and phylogeny. The association requires
both links, so the p-value to report is `p_max`, the larger of the two.
A small `p_site` with a large `p_species` says that composition follows
the environment, but that the phylogeny adds nothing to it.

The scripts `data-raw/validation_pcc.R` and
`data-raw/validation_phylo_beta.R` compare the rejection rates of these
tests with those published.

## Sites that are neighbours

Permutations of sites treat them as exchangeable. When they are
neighbours, `site_permutations` takes a restricted null model, such as
those of
[`torus_permutations()`](https://provetelab.org/comdynamite/reference/torus_permutations.md)
for a grid on a torus.

Real landscapes have edges, however, and the predictor is often
continuous. We compared six nulls for the site test of
[`pcps_test()`](https://provetelab.org/comdynamite/reference/pcps_test.md)
in `data-raw/validation_continuous_nulls.R`. Communities of 12 species
followed a hidden environment, a Gaussian field with exponential
covariance, while the measured predictor was a second, independent field
with the same covariance (no relation), or correlated with the first at
0.6 (power). Landscapes were a 20 x 20 grid, an L-shaped region of 280
random points and a 50 x 8 strip, with ranges of 2, 5 and 10 cells, 200
replicates and 199 null draws each. The nulls were free permutations,
the torus (grid only), Moran spectral randomisation (MSR; Wagner & Dray
2015), an ad hoc rotation and shift of the map wrapped within its
bounding box, a parametric surrogate (a Gaussian field with the range
fitted to the predictor by maximum likelihood, given the observed values
by rank) and variogram matching (Viladomat et al. 2014), in which the
predictor is permuted, smoothed over its nearest neighbours and rescaled
so that its variogram matches the observed one.

Rejection rates without a relation (nominal 0.05; with 200 replicates,
rates between about 0.02 and 0.08 are compatible with it):

| Landscape | Range | Free | Torus | MSR   | Shift and rotate | Parametric | Variogram |
|-----------|-------|------|-------|-------|------------------|------------|-----------|
| Grid      | 2     | 0.24 | 0.055 | 0.045 | 0.050            | 0.030      | 0.035     |
| Grid      | 5     | 0.60 | 0.100 | 0.075 | 0.085            | 0.055      | 0.055     |
| Grid      | 10    | 0.73 | 0.140 | 0.080 | 0.135            | 0.080      | 0.085     |
| L-shape   | 2     | 0.27 |       | 0.085 | 0.055            | 0.060      | 0.070     |
| L-shape   | 5     | 0.49 |       | 0.160 | 0.095            | 0.080      | 0.075     |
| L-shape   | 10    | 0.65 |       | 0.230 | 0.120            | 0.085      | 0.090     |
| Strip     | 2     | 0.32 |       | 0.025 | 0.055            | 0.035      | 0.025     |
| Strip     | 5     | 0.65 |       | 0.055 | 0.060            | 0.070      | 0.055     |
| Strip     | 10    | 0.79 |       | 0.095 | 0.080            | 0.100      | 0.070     |

Free permutations rejected in 24% to 79% of the landscapes. No
restricted null stayed at 0.05 in every case, since all of them became
liberal as the range approached the size of the landscape, when there
are few independent patches of environment left to compare. Variogram
matching came closest (mean 0.062, at most 0.09), followed by the
parametric surrogate (mean 0.066, at most 0.10). MSR worked on the grid
and the strip but not in the L-shaped region (up to 0.23), and the torus
and the rotation were liberal on the grid from a range of 5. Power at a
correlation of 0.6 was similar among the restricted nulls (0.90 to 0.94
on average), so the gain in type I error did not cost power. Variogram
matching took about 5 s per test with 199 draws, MSR about 3 s and the
parametric surrogate under 0.5 s. The parametric and variogram
surrogates were drawn with
[`env_surrogates()`](https://provetelab.org/comdynamite/reference/env_surrogates.md),
the code of the package.

The two that came closest are options of the tests, as
`null = "variogram"` or `null = "parametric"` with the coordinates of
the sites, and
[`env_surrogates()`](https://provetelab.org/comdynamite/reference/env_surrogates.md)
draws them for other uses, such as null environments for simulations:

``` r

pcps_test(comm, tree, env, null = "variogram", coords = coords)
```

With fields as broad as the landscape, p values near 0.05 still deserve
caution.

The same surrogates serve as null environments for the simulator. Given
a landscape,
[`env_surrogates()`](https://provetelab.org/comdynamite/reference/env_surrogates.md)
returns landscapes with the environment moved but its spatial structure
kept, so a simulated pattern can be compared between the observed
landscape and landscapes where the environment is equally autocorrelated
but placed elsewhere:

``` r

grid <- landscape_grid(20, torus = FALSE)
nulls <- env_surrogates(grid, n = 99, method = "parametric")
# traits and alpha as in the introductory vignette; here, the decay of similarity with distance
statistic <- function(land) {
  summary_stats(simulate_metacommunity(land, traits, alpha, n_steps = 500))[["decay"]]
}
observed <- statistic(grid)
null <- vapply(nulls, statistic, numeric(1))
```

For an environment that changes in time,
`env_surrogates(env_time, coords, method = "parametric")` moves the
whole series of each site to another site, which keeps the dynamics of
each site and changes only their place.

`data-raw/real_data_nulls.R` applies these nulls to the two example data
sets, with 999 draws. For the 314 lakes of `daphniids`, with nine
predictors, the relation of phylogenetic composition to the environment
held under every null: `p_site` was 0.001 for the whole dissimilarity,
the first principal coordinate and
[`phylo_beta_test()`](https://provetelab.org/comdynamite/reference/phylo_beta_test.md),
with free permutations and with both surrogates. Only the second
coordinate changed, from 0.050 with free permutations and 0.043 with
parametric surrogates to 0.123 with the variogram. `p_max` stayed above
0.1 in every case, as in the analysis of clades, since 13 species give
permutations of species little power. For the 40 ponds of `anurans`, in
two cities, the surrogates were drawn within each city with great-circle
distances (`env_surrogates(..., lonlat = TRUE, strata = city)`, passed
to the tests as `null`), and compared with free permutations and with
permutations within each city. No test came below 0.05 under any null
(`p_site` 0.06 to 0.67), so in these ponds the nulls do not change the
conclusion.

## References

Debastiani, V. J., & Duarte, L. D. S. (2014). PCPS – an R-package for
exploring phylogenetic eigenvectors across metacommunities. *Frontiers
of Biogeography*, 6, 144–148. <https://doi.org/10.21425/F5FBG22943>

Duarte, L. D. S. (2011). Phylogenetic habitat filtering influences
forest nucleation in grasslands. *Oikos*, 120, 208–215.
<https://doi.org/10.1111/j.1600-0706.2010.18898.x>

Duarte, L. D. S., Debastiani, V. J., Carlucci, M. B., & Diniz-Filho, J.
A. F. (2018). Analyzing community-weighted trait means across
environmental gradients: should phylogeny stay or should it go?
*Ecology*, 99, 385–398. <https://doi.org/10.1002/ecy.2081>

Duarte, L. D. S., Debastiani, V. J., Freitas, A. V. L., & Pillar, V. D.
(2016). Dissecting phylogenetic fuzzy weighting: theory and application
in metacommunity phylogenetics. *Methods in Ecology and Evolution*, 7,
937–946. <https://doi.org/10.1111/2041-210X.12547>

Peres-Neto, P. R., & Kembel, S. W. (2015). Phylogenetic gradient
analysis: environmental drivers of phylogenetic variation across
ecological communities. *Plant Ecology*, 216, 709–724.
<https://doi.org/10.1007/s11258-014-0405-0>

Pillar, V. D., & Duarte, L. D. S. (2010). A framework for metacommunity
analysis of phylogenetic structure. *Ecology Letters*, 13, 587–596.
<https://doi.org/10.1111/j.1461-0248.2010.01456.x>

Viladomat, J., Mazumder, R., McInturff, A., McCauley, D. J., & Hastie,
T. (2014). Assessing the significance of global and local correlations
under spatial autocorrelation: a nonparametric approach. *Biometrics*,
70, 409–418. <https://doi.org/10.1111/biom.12139>

Wagner, H. H., & Dray, S. (2015). Generating spatially constrained null
models for irregularly spaced data using Moran spectral randomization
methods. *Methods in Ecology and Evolution*, 6, 1169–1178.
<https://doi.org/10.1111/2041-210X.12407>
