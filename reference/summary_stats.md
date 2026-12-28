# Summary statistics of a metacommunity

The same statistics for simulated and observed data, so that they can be
compared or used for inference. Each statistic that lacks its inputs is
`NA`, so the result always has the same names and results can be bound
by rows.

## Usage

``` r
summary_stats(
  x,
  tree = NULL,
  trait = NULL,
  env = NULL,
  coords = NULL,
  n_null = 99,
  temporal_pairs = NULL,
  temporal_index = c("sorensen", "jaccard"),
  baseline = NULL,
  trajectory = FALSE,
  internal = FALSE
)
```

## Arguments

- x:

  An
  [`mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
  object, an `mc_sim` object, a matrix with one row per site and one
  column per species, or an array of sites x species x steps. In an
  array, the last step gives the statistics that are not temporal. From
  an `mc_sim`, these come from `abundance` and the temporal ones from
  `history`, and `env`, `coords` and `trait` default to those of the
  simulation, the trait being the environmental optimum. From an
  `mc_data` object, they default to its parts: the trait is the column
  `optimum`, or the only numeric column of `traits`, and `env` the only
  numeric column of `env`.

- tree:

  Optional `phylo` object, matched to species by name.

- trait:

  Optional numeric vector with one value per species, named by species.
  For a simulation, the optimum of each species by default; with a niche
  of several axes, the optimum on the first axis.

- env:

  Optional numeric vector with one value per site, matched to the sites
  of `x` by name when both have names. For a simulation, the environment
  that set growth by default; with a niche of several axes, the first
  axis.

- coords:

  Optional matrix or data frame with one row per site and the
  coordinates in columns, matched by name in the same way.

- n_null:

  Number of shuffles of species for `ses_mpd` and `ses_mntd`. One whole
  number, 2 or more.

- temporal_pairs:

  Pairs of steps for the incidence dissimilarity between steps. `NULL`
  (the default) for none, `"consecutive"`, `"all"`, or a matrix with one
  row per pair and two columns, with the positions of the steps (whole
  numbers) or their names in the third `dimnames` of the series
  (character).

- temporal_index:

  `"sorensen"` (the default) or `"jaccard"`, the incidence dissimilarity
  of `temporal_pairs`, `baseline` and `trajectory`.

- baseline:

  Optional second observation of the same sites, species and steps as
  `x`, in the same order or with the same names: an array of sites x
  species x steps, a matrix when `x` has one step, an
  [`mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
  object or an `mc_sim`. `NULL` (the default) for none.

- trajectory:

  Add the trajectory statistics of each site (`TRUE` or `FALSE`, the
  default)?

- internal:

  Add the statistics of the internal structure, among sites and among
  species (`TRUE` or `FALSE`, the default)?

## Value

Named numeric vector. Without `temporal_pairs`, `baseline` and
`trajectory`, it has the same names whatever the inputs; `internal` adds
the same names whatever the inputs.

## Details

`alpha`, `gamma` and `beta` are the mean number of species per site, the
number of species in all sites and \\\gamma / \alpha\\. `occupancy` and
`occupancy_sd` are the mean and the standard deviation of the share of
sites each species occupies, over the species present. `abundance` is
the mean number of individuals per site, `evenness` the mean Pielou
evenness of sites with two or more species, `evenness_regional` the same
for all sites together and `sad_sd` the standard deviation of the
logarithm of regional abundances, which describes the species abundance
distribution. With 0/1 data, these last four describe frequencies of
occurrence.

`ses_mpd` and `ses_mntd` need `tree`. They are the standardised effect
sizes of the mean pairwise distance and of the mean nearest taxon
distance, from presences, averaged over sites with two or more species.
The null model shuffles species across the tips, as
`null.model = "taxa.labels"` of
[`picante::ses.mpd()`](https://rdrr.io/pkg/picante/man/ses.mpd.html), so
the pool is all the species shared by `x` and `tree`, including those
without individuals. Compare results only between data with the same
pool. This is the only part that uses random numbers.

`decay` needs `coords`. It is the correlation between Bray-Curtis
dissimilarity and distance among occupied sites. `trait_env` needs
`trait` and `env`: the correlation between the mean trait of each site,
weighted by abundance, and the environment. `trait_sd` is the standard
deviation of the trait among all individuals. `trait_k` needs `trait`
and `tree`: Blomberg's K (Blomberg et al. 2003) of the trait over all
the species shared by `trait` and `tree`, including those without
individuals, as
[`picante::Kcalc()`](https://rdrr.io/pkg/picante/man/Kcalc.html) gives
it. For a simulation the trait is the optimum, which is not observed in
the field; the K of a measured trait carries less of the signal of the
optima.

`niche_k` and `niche_dist_cor` need `env` and `tree`, and use only what
can be observed. The realised niche position of each species present is
the mean environment of the sites it occupies, weighted by its
abundance. `niche_k` is Blomberg's K of these positions, and
`niche_dist_cor` the correlation between the phylogenetic distance of
pairs of species and the absolute difference of their positions: the
statistic of a Mantel test, without the test, which has little power as
a test of phylogenetic signal (Harmon & Glor 2010) but may still carry
information as a summary.

The temporal statistics need at least two steps, from `history` or an
array. `cv_population`, `cv_site` and `cv_regional` are mean
coefficients of variation over time: of each species in each site, of
the individuals of each site, and of each species in all sites, leaving
out those that are always absent. `turnover` is the mean Bray-Curtis
dissimilarity of a site between consecutive steps. Guzman et al. (2022)
found that temporal statistics added explanatory power, and that
dispersal depended on them.

Three groups of temporal statistics from incidences are off by default
and are added to the end of the vector when asked for. They turn
abundances into presences (more than zero) and use the dissimilarity of
`temporal_index`: Sørensen, \\1 - 2a / (r_1 + r_2)\\, or Jaccard, \\1 -
a / (r_1 + r_2 - a)\\, with \\a\\ the number of species shared and
\\r_1\\ and \\r_2\\ the richness of the two samples. Their prefix is
`sor` or `jac`. The dissimilarity between two samples without species is
undefined (0 / 0): it is `NA` and left out of every mean, never counted
as 0 or 1, and the share of comparisons left out is itself a statistic.
A sample without species against one with species has dissimilarity 1.

With `temporal_pairs`, `sor_<a>_<b>` is the mean over sites of the
dissimilarity of each site between steps `a` and `b`, one statistic per
pair, which suits surveys that are not evenly spaced. The steps are
named by the third `dimnames` of the series when present, and by their
position otherwise. `sor_undefined` is the share of the comparisons
(sites x pairs) left out.

With `baseline`, a second and independent observation of the same sites,
species and steps, such as another call of
[`observe_detection()`](https://provetelab.org/comdynamite/reference/observe_detection.md)
on the same simulation or a second visit, `sor_within` is the mean over
sites and steps of the dissimilarity between the two observations of the
same site and step: the change expected from detection alone, against
which the change between steps can be read. `sor_within_undefined` is
the share of the comparisons (sites x steps) left out.

With `trajectory = TRUE`, each site is a trajectory among its steps in
the space of the dissimilarity, as in community trajectory analysis (De
Cáceres et al. 2019). `traj_length` is the mean over sites of the path
length, the sum of the dissimilarities between consecutive steps;
`traj_net` that of the net change, the dissimilarity between the first
and the last step; and `traj_directionality` that of the directionality,
which needs three steps or more. The three follow the definitions of the
R package ecotraj (`trajectoryLengths()` and
`trajectoryDirectionality()` with `add = TRUE`), against which they are
compared in `data-raw/validation_temporal_incidence.R`. For every
triplet of steps \\i \< j \< k\\ of a site, with \\a = d\_{ij}\\, \\b =
d\_{jk}\\ and \\c = d\_{ik}\\, the angle between the two segments is
\\\theta = 180 - \arccos((a^2 + b^2 - c^2) / 2ab)\\ degrees, and the
directionality is the mean of \\(180 - \theta) / 180\\ weighted by \\a +
b\\: 1 for a straight path and lower for one that turns back. When a
triplet fails the triangle inequality, which the Sørensen dissimilarity
allows and the Jaccard does not, the smallest constant that restores it
is added to its three dissimilarities before the angle is computed; the
directionality of ecotraj then differs in one case, a triplet in which
one of the two segments is longer than the sum of the other two sides,
where the path turns back fully: here it always counts as an angle of
180 degrees, while ecotraj 1.2.2 leaves it out when rounding makes its
angle undefined. As in ecotraj, a triplet in which a dissimilarity is
zero has no angle and is left out, including one that returns to the
composition of its first step; a site whose triplets are all left out,
such as one that never changes, has no directionality and is left out of
that mean only. A site without species in two or more steps has
undefined dissimilarities and is left out of the three means;
`traj_undefined` is the share of such sites.

With `internal = TRUE`, statistics of the internal structure of the
metacommunity, which the means above hide (Leibold et al. 2022), are
added at the end, with the prefix `int`. They come from the last step
and summarise the differences among sites and among species, so their
names do not depend on the sites or species. The contribution of each
site (LCBD) and of each species (SCBD) to beta diversity follows
Legendre & De Cáceres (2013): the variance of the Hellinger-transformed
abundances of the sites with individuals, split by site and by species.
Among sites: `int_alpha_sd`, the standard deviation of richness;
`int_lcbd_cv`, the coefficient of variation of LCBD; `int_lcbd_alpha`,
the correlation between LCBD and richness; and the correlations of
richness and of LCBD with the environmental distinctiveness of the site,
the absolute difference between its environment and the mean
(`int_alpha_env`, `int_lcbd_env`, which need `env`), and with its
isolation, the mean distance to the other sites (`int_alpha_isolation`,
`int_lcbd_isolation`, which need `coords`). Among the species present:
`int_scbd_cv`, the coefficient of variation of SCBD, and the
correlations with occupancy, the share of sites occupied, of SCBD
(`int_scbd_occupancy`), of the logarithm of the mean abundance where
present (`int_abundance_occupancy`, the abundance-occupancy relationship
of Gaston et al. 2000, undefined with 0/1 data), and, with `env`, of the
breadth of the realised niche, the standard deviation of the environment
of the sites weighted by abundance (`int_breadth_occupancy`), and of its
marginality, the absolute difference between the realised niche position
and the mean environment (`int_marginality_occupancy`). All are Pearson
correlations, `NA` with fewer than three values or without variance.

With these options the names depend only on the arguments and on the
steps of `x`, never on the values, so results with the same design can
still be bound by rows.

## References

Blomberg, S. P., Garland, T., & Ives, A. R. (2003). Testing for
phylogenetic signal in comparative data: behavioral traits are more
labile. *Evolution*, 57, 717–745.
[doi:10.1111/j.0014-3820.2003.tb00285.x](https://doi.org/10.1111/j.0014-3820.2003.tb00285.x)

De Cáceres, M., Coll, L., Legendre, P., Allen, R. B., Wiser, S. K.,
Fortin, M.-J., Condit, R., & Hubbell, S. (2019). Trajectory analysis in
community ecology. *Ecological Monographs*, 89, e01350.
[doi:10.1002/ecm.1350](https://doi.org/10.1002/ecm.1350)

Harmon, L. J., & Glor, R. E. (2010). Poor statistical performance of the
Mantel test in phylogenetic comparative analyses. *Evolution*, 64,
2173–2178.
[doi:10.1111/j.1558-5646.2010.00973.x](https://doi.org/10.1111/j.1558-5646.2010.00973.x)

Gaston, K. J., Blackburn, T. M., Greenwood, J. J. D., Gregory, R. D.,
Quinn, R. M., & Lawton, J. H. (2000). Abundance-occupancy relationships.
*Journal of Applied Ecology*, 37(S1), 39–59.
[doi:10.1046/j.1365-2664.2000.00485.x](https://doi.org/10.1046/j.1365-2664.2000.00485.x)

Guzman, L. M., Thompson, P. L., Viana, D. S., Vanschoenwinkel, B.,
Horváth, Z., Ptacnik, R., Jeliazkov, A., Gascón, S., Lemmens, P.,
Anton-Pardo, M., Langenheder, S., De Meester, L., & Chase, J. M. (2022).
Accounting for temporal change in multiple biodiversity patterns
improves the inference of metacommunity processes. *Ecology*, 103,
e3683. [doi:10.1002/ecy.3683](https://doi.org/10.1002/ecy.3683)

Legendre, P., & De Cáceres, M. (2013). Beta diversity as the variance of
community data: dissimilarity coefficients and partitioning. *Ecology
Letters*, 16, 951–963.
[doi:10.1111/ele.12141](https://doi.org/10.1111/ele.12141)

Leibold, M. A., Rudolph, F. J., Blanchet, F. G., De Meester, L., Gravel,
D., Hartig, F., Peres-Neto, P., Shoemaker, L., & Chase, J. M. (2022).
The internal structure of metacommunities. *Oikos*, 2022(1).
[doi:10.1111/oik.08618](https://doi.org/10.1111/oik.08618)

## See also

Other simulation studies:
[`as.data.frame.mc_sim()`](https://provetelab.org/comdynamite/reference/as.data.frame.mc_sim.md),
[`equilibrium_check()`](https://provetelab.org/comdynamite/reference/equilibrium_check.md),
[`rescue_partition()`](https://provetelab.org/comdynamite/reference/rescue_partition.md),
[`run_scenarios()`](https://provetelab.org/comdynamite/reference/run_scenarios.md)

## Examples

``` r
set.seed(1)
tree <- treeshapesim::sim_tree_shape(15)
sim <- simulate_metacommunity(landscape_grid(side = 5), species_traits(tree),
                              competition_matrix(tree, "phylo"), n_steps = 60,
                              seed_steps = 1:5, record_steps = seq(40, 60, by = 5))
round(summary_stats(sim, tree, n_null = 19), 3)
#>             alpha             gamma              beta         occupancy 
#>             5.720            13.000             2.273             0.440 
#>      occupancy_sd         abundance          evenness evenness_regional 
#>             0.334           239.720             0.766             0.841 
#>            sad_sd           ses_mpd          ses_mntd             decay 
#>             1.185             0.185            -0.251             0.163 
#>         trait_env          trait_sd           trait_k           niche_k 
#>             0.951            19.708             0.720             1.036 
#>    niche_dist_cor     cv_population           cv_site       cv_regional 
#>             0.201             0.771             0.082             0.275 
#>          turnover 
#>             0.107 
# incidence between chosen steps, a baseline from two observations and trajectories
first <- observe_detection(sim, detection = 0.3)
second <- observe_detection(sim, detection = 0.3)
out <- summary_stats(first, temporal_pairs = rbind(c(1, 3), c(3, 5)), baseline = second,
                     trajectory = TRUE)
round(out[!names(out) %in% names(summary_stats(first))], 3)
#>    sor_step40_step50    sor_step50_step60        sor_undefined 
#>                0.136                0.137                0.000 
#>           sor_within sor_within_undefined          traj_length 
#>                0.040                0.000                0.481 
#>             traj_net  traj_directionality       traj_undefined 
#>                0.165                0.389                0.000 
# the internal structure, among sites and among species
inner <- summary_stats(sim, internal = TRUE, n_null = 19)
round(inner[startsWith(names(inner), "int_")], 3)
#>              int_alpha_sd             int_alpha_env       int_alpha_isolation 
#>                     1.568                    -0.527                     0.087 
#>               int_lcbd_cv            int_lcbd_alpha              int_lcbd_env 
#>                     0.631                    -0.601                     0.896 
#>        int_lcbd_isolation               int_scbd_cv        int_scbd_occupancy 
#>                    -0.212                     0.658                     0.540 
#>   int_abundance_occupancy     int_breadth_occupancy int_marginality_occupancy 
#>                    -0.018                     0.915                    -0.722 
```
