# Eco-evolutionary partition of trait change over time

Splits the change of the community-weighted mean trait between recorded
steps into the change in the relative abundance of species (sorting),
the arrival and loss of species (turnover), the change within species
and their covariance, and splits the change within species into a
genetic and a plastic part when the genetic means are known. For a
simulation with evolution, it can also split the change in the growth
rate of each population into the effects of evolution, plasticity and
the environment, following the genotype-phenotype-environment partition
of Ellner et al. (2011).

## Usage

``` r
trait_change(
  x,
  steps = NULL,
  growth = NULL,
  trait = "trait",
  genetic = NULL,
  site = "site",
  species = "species",
  step = "step",
  abundance = "abundance",
  cross = NULL,
  lineage = NULL
)
```

## Arguments

- x:

  A simulation with `evolution` and `record_steps` (from
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
  or
  [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)),
  or a data frame with one row per population and step and the columns
  named by `site`, `species`, `step`, `abundance`, `trait` and,
  optionally, `genetic`.

- steps:

  The steps to compare, in increasing order; consecutive pairs are
  compared. At least two. `NULL` (the default) takes all recorded steps.

- growth:

  Also split the change in the growth rate of each population? `TRUE` or
  `FALSE`; `NULL` (the default) is `TRUE` for a simulation with one
  evolving trait and `FALSE` otherwise. Not available for data frames.

- trait:

  For a data frame, the name of the column with the mean phenotype of
  each population. For a simulation with several evolving traits, the
  name or number of the trait; ignored with one trait.

- genetic:

  For a data frame, the name of a column with the genetic mean of each
  population (from a common garden, for example), or `NULL` to leave the
  change within species unsplit. One character string or `NULL`.

- site, species, step, abundance:

  For a data frame, the names of its columns with the site, the species,
  the step (numbers) and the abundance of each population. One character
  string each.

- cross:

  For a data frame with two steps, the name of a column with the mean
  phenotype of each population raised in the environment of the other
  step (from a common garden or a reciprocal transplant), for the
  reaction-norm partition; `NULL` (the default) to derive it from
  `genetic` without evolution of plasticity. One character string or
  `NULL`.

- lineage:

  For a data frame, the name of a column with the genetic lineage
  (clone, genotype) of each row within its species, for the
  Price-Reaction-Norm partition; it needs `genetic` or `cross`. `NULL`
  (the default) for none. One character string or `NULL`.

## Value

A list of class `trait_change` with `community`, a data frame with one
row per site and pair of steps (`site`, `from`, `to`, `mean_from`,
`mean_to`, `total`, `sorting`, `turnover`, `within`, `covariance`,
`genetic`, `plastic`, `cov_genetic`, `cov_plastic`), and `growth`, a
data frame with one row per population present at both steps of each
pair (`site`, `species`, `from`, `to`, `total`, `genetic`, `plastic`,
`environment`) or `NULL`, and `reaction_norm`, a data frame with one row
per site and pair of steps (`site`, `from`, `to`, `total`, `gain`,
`loss`, `plasticity`, `constitutive`, `plasticity_evolution`, `sorting`,
`sorting_constitutive`, `sorting_plasticity`), or `NULL` without genetic
means or `cross`, and `prn`, the same for the Price-Reaction-Norm
partition (`total`, `gain`, `loss`, `sorting`, `sorting_lineage`,
`sorting_genetic`, `sorting_plasticity`, `sorting_lineage_turnover`,
`lineage_sorting`, `within_genetic`, `plasticity_evolution`,
`plasticity`, `lineage_turnover`), or `NULL` without `lineage`.
[summary()](https://provetelab.org/comdynamite/reference/summary.trait_change.md)
averages them over sites and populations, and
[plot()](https://provetelab.org/comdynamite/reference/plot.trait_change.md)
draws the averages.

## Details

**Community level.** In each site, with \\p_j\\ the relative abundance
of species \\j\\ and \\z_j\\ its mean phenotype, the community mean is
\\\bar z = \sum_j p_j z_j\\. Between two steps (0 and 1), its change is
split without residual into

- `sorting`: \\\sum_S \Delta p_j z\_{j0}\\, over the species \\S\\
  present at both steps;

- `turnover`: \\\sum\_{gained} p\_{j1} z\_{j1} - \sum\_{lost} p\_{j0}
  z\_{j0}\\, the species that arrived or were lost;

- `within`: \\\sum_S p\_{j0} \Delta z_j\\, the change within species;

- `covariance`: \\\sum_S \Delta p_j \Delta z_j\\, positive when the
  species that increased are those whose trait changed in the same
  direction as the mean.

This is the temporal counterpart of the partition among sites of
[`trait_flex()`](https://provetelab.org/comdynamite/reference/trait_flex.md)
(Lepš et al. 2011). Among the species present at both steps it follows
the Price (1970) equation, with the relative abundance in place of
fitness: `sorting` is its selection term (the covariance between
relative growth and trait) and `within` plus `covariance` its
transmission term (the change within species, weighted by the abundances
at step 1), as in the continuous-time form used by Ellner et al. (2011).
As the phenotype is the genetic mean plus the plastic part, \\z_j =
g_j + b_j (E - E_0)\\, `within` and `covariance` are each the sum of a
genetic part (`genetic`, `cov_genetic`, from \\\Delta g_j\\) and a
plastic part (`plastic`, `cov_plastic`, from the change in the plastic
part). Without genetic means (a data frame without `genetic`), these
parts are `NA`. Sites empty at either step give `NA`. For a simulation
of individuals with canalization (`canalization` of
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)),
the phenotype is the mean canalized one and the plastic part is the
whole non-heritable part: the plastic part plus the canalization offset
of the population, so that the genetic and plastic parts still add up to
`within` and `covariance`.

**Reaction norms (Govaert et al. 2016).** When the genetic and plastic
parts are known, or the phenotype of each population in the environment
of the other step is given (`cross`), the change is also split as in the
reaction-norm approach of Govaert et al. (2016, eqns 5 and 7), in
`reaction_norm`. With \\z\_{kl}\\ the mean phenotype of a species with
the genetic state of step \\k\\ in the environment of step \\l\\ (1 for
`from`, 2 for `to`) and \\q_1, q_2\\ its relative abundances, over the
species present at both steps:

- `plasticity`: \\\sum q_1 (z\_{12} - z\_{11})\\;

- `constitutive`: \\\sum q_1 (z\_{21} - z\_{11})\\, constitutive
  evolution;

- `plasticity_evolution`: \\\sum q_1 (\[z\_{22} - z\_{21}\] -
  \[z\_{12} - z\_{11}\])\\;

- `sorting`: \\\sum z\_{12} (q_2 - q_1)\\, species sorting;

- `sorting_constitutive`: \\\sum (q_2 - q_1)(z\_{21} - z\_{11})\\;

- `sorting_plasticity`: \\\sum (q_2 - q_1)(\[z\_{22} - z\_{21}\] -
  \[z\_{12} - z\_{11}\])\\;

and, over the species gained or lost (their eqn 7), `gain`:
\\\sum\_{gained} q_2 z\_{22}\\ and `loss`: \\-\sum\_{lost} q_1
z\_{11}\\. The relative abundances are those in the whole community, so
that the eight terms add up to `total` exactly; this is their eqn E.5
(Supplementary Information E). Eqn 5 does not separate the sorting of
genetic lineages within species, which their eqn 6 (the
Price-Reaction-Norm equation) does and which the model of this package
does not have. In a simulation, and in a data frame with `genetic` and
without `cross`, the plastic part of a population does not depend on its
genetic state, so that \\z\_{12} = g_1 + (z_2 - g_2)\\ and \\z\_{21} =
g_2 + (z_1 - g_1)\\: plasticity does not evolve, and
`plasticity_evolution` and `sorting_plasticity` are 0. Compared with
`community`, `constitutive` is `genetic`, `sorting_constitutive` is
`cov_genetic`, and `sorting` is `sorting` plus `cov_plastic`: Govaert et
al. evaluate sorting at the phenotypes of the environment of step 2.

**Lineages: the Price-Reaction-Norm equation (Govaert et al. 2016).**
With `lineage`, the column of the genetic lineage (clone, genotype)
within each species, and `genetic` or `cross`, `prn` gives their eqn 6
over the species present at both steps, with the gain and loss of
species (their eqn E.6). With \\q^i_k\\ and \\q^{ij}\_k\\ the relative
abundances of species \\i\\ and of its lineage \\j\\ in the whole
community, \\p^{ij}\_k = q^{ij}\_k / q^i_k\\ the frequency of the
lineage within its species, \\z^{ij}\_{kl}\\ the phenotype of the
lineage with the genetic state of step \\k\\ in the environment of step
\\l\\, and \\z^i\_{kl} = \sum_j p^{ij}\_k z^{ij}\_{kl}\\:

- `sorting`: \\\sum_i z^i\_{12} (q^i_2 - q^i_1)\\, species sorting;

- `lineage_sorting`: \\\sum_i q^i_1 \sum_j z^{ij}\_{22} (p^{ij}\_2 -
  p^{ij}\_1)\\;

- `within_genetic`: \\\sum_i q^i_1 \sum_j p^{ij}\_1 (z^{ij}\_{21} -
  z^{ij}\_{11})\\, genetic change within lineages;

- `plasticity_evolution`: the same with \\\[z^{ij}\_{22} -
  z^{ij}\_{21}\] - \[z^{ij}\_{12} - z^{ij}\_{11}\]\\;

- `plasticity`: the same with \\z^{ij}\_{12} - z^{ij}\_{11}\\;

- `sorting_lineage`, `sorting_genetic`, `sorting_plasticity`: the
  interactions of species sorting with lineage sorting, genetic change
  and the evolution of plasticity, the three terms above with \\q^i_2 -
  q^i_1\\ in place of \\q^i_1\\;

- `gain`, `loss`: as in `reaction_norm`.

Their equations assume the same lineages at both steps. Lineages gained
or lost within a species present at both steps are kept apart, as in
their eqn E.3 for the Price-in-Price equation: the sums over lineages
above run over the lineages present at both steps, and
`lineage_turnover` is \\\sum_i q^i_1 (\sum\_{gained} p^{ij}\_2
z^{ij}\_{22} - \sum\_{lost} p^{ij}\_1 z^{ij}\_{11})\\, and
`sorting_lineage_turnover` the same with \\q^i_2 - q^i_1\\ in place of
\\q^i_1\\ and \\z^{ij}\_{12}\\ in place of \\z^{ij}\_{11}\\. These two
terms are derived here, not taken from their paper; with them the
thirteen terms add up to `total` exactly. The species means
\\z^i\_{kl}\\ are those of their Supplementary Information A (eqn A.15).
In their eqns A.17 and E.6, the genetic change within lineages is
printed with \\z^i\_{21} - z^i\_{11}\\ of the species; the derivation
that leads to it (their eqns A.8 and A.16) and eqn 6 of their main text
have those of the lineages, which are used here, and only with them do
the terms add up to the change. With one lineage per species,
`lineage_sorting`, `sorting_lineage` and the turnover of lineages are 0,
and the rest is `reaction_norm`. Without `cross`, the phenotype of a
lineage in the environment of the other step is its genetic mean plus
its own plastic part at that step, or, for a lineage absent at that
step, the mean plastic part of its species there. In `community` and
`reaction_norm`, the lineages of a species are pooled: their abundances
summed and their phenotypes averaged, weighted by abundance.

**Individuals.** A data frame with several rows per population, such as
the output of
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md)
with several steps, is reduced to the mean of `trait`, `genetic` and
`cross` in each population; the rows of a population must share its
`abundance`.

In a simulation, the phenotype of a population is its genetic mean plus
its plastic response to the environment of the site at that step, as in
its growth; the `phenotype` recorded by
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
after dispersal, which mixes in immigrants still carrying the response
to their site of origin, is not used.

**Population level (`growth = TRUE`).** For each population present at
both steps, the response is its per-capita growth rate, \\X = \log
\lambda\\, with \\\lambda\\ the Gaussian niche response of the
simulation (the growth rate of a population of mean phenotype \\z\\ and
phenotypic variance \\G + V_E\\ in environment \\E\\). Ellner et al.
(2011, eqns 5 and 6) split the rate of change of such a response into
evolution (the change of the genetic mean), non-heritable trait change
(here plasticity) and the direct effect of the environment, through its
partial derivatives in continuous time. For changes between samples,
Hairston et al. (2005, eqn 8) compute the effect of evolution and of
ecological change on \\X\\ by moving one variable at a time from its
value at step 0 to its value at step 1 and averaging the two orders
(evolution first or ecology first). The same is done here with three
components (genetic mean, plastic part, environment): the contribution
of each is its effect averaged over the six orders of change (the
Shapley value), which reduces to their eqn 8 with two components, so
that `genetic`, `plastic` and `environment` add up to the change in
\\X\\ exactly. The phenotypic variance is held at \\G + V_E\\ of the
settings, so that \\X\\ depends on the trait only through its mean (the
"population mean assumption" of Ellner et al. 2011); with
`mutation_var`, `loci` or `variance_selection`, where the variance of
each population changes, the partition ignores that change. With the
canalization of
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
the plastic component is that of the plastic part plus the canalization
offset, and the partition likewise ignores the change of the expressed
variance. It needs a simulation with one evolving trait and a table of
traits with `sigma` and `r_max`.

## References

Govaert, L., Pantel, J. H., & De Meester, L. (2016). Eco-evolutionary
partitioning metrics: assessing the importance of ecological and
evolutionary contributions to population and community change. *Ecology
Letters*, 19, 839–853.
[doi:10.1111/ele.12632](https://doi.org/10.1111/ele.12632)

Ellner, S. P., Geber, M. A., & Hairston, N. G. (2011). Does rapid
evolution matter? Measuring the rate of contemporary evolution and its
impacts on ecological dynamics. *Ecology Letters*, 14, 603–614.
[doi:10.1111/j.1461-0248.2011.01616.x](https://doi.org/10.1111/j.1461-0248.2011.01616.x)

Hairston, N. G., Ellner, S. P., Geber, M. A., Yoshida, T., & Fox, J. A.
(2005). Rapid evolution and the convergence of ecological and
evolutionary time. *Ecology Letters*, 8, 1114–1127.
[doi:10.1111/j.1461-0248.2005.00812.x](https://doi.org/10.1111/j.1461-0248.2005.00812.x)

Lepš, J., de Bello, F., Šmilauer, P., & Doležal, J. (2011). Community
trait response to environment: disentangling species turnover vs
intraspecific trait variability effects. *Ecography*, 34, 856–863.
[doi:10.1111/j.1600-0587.2010.06904.x](https://doi.org/10.1111/j.1600-0587.2010.06904.x)

Price, G. R. (1970). Selection and covariance. *Nature*, 227, 520–521.
[doi:10.1038/227520a0](https://doi.org/10.1038/227520a0)

## See also

[`trait_flex()`](https://provetelab.org/comdynamite/reference/trait_flex.md)
for the partition among sites,
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).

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
set.seed(8)
ls <- landscape_grid(4)
tr <- ape::rcoal(4)
warming <- outer(ls$env, 0.5 * seq_len(60), "+")
sim <- simulate_metacommunity(ls, species_traits(tr), competition_matrix(tr, "phylo"),
                              n_steps = 60, record_steps = c(20, 40, 60),
                              env_time = warming,
                              evolution = evolution_control(1, plasticity = 0.3))
res <- trait_change(sim)
summary(res)
#> $community
#>   from to sites    total   sorting turnover   within  covariance   genetic
#> 1   20 40    16 4.131249 0.3248678 0.599777 3.241487 -0.03488294 0.2442858
#> 2   40 60    16 6.839728 0.7508296 2.560395 3.677656 -0.14915226 0.6892079
#>    plastic cov_genetic cov_plastic
#> 1 2.997201 -0.01718681 -0.01769612
#> 2 2.988448 -0.08032792 -0.06882434
#> 
#> $growth
#>   from to populations      total    genetic    plastic environment abs_genetic
#> 1   20 40          20 -0.2006079 0.05391784 0.10908244  -0.3636081  0.08163840
#> 2   40 60          20 -0.1593284 0.04639991 0.08816927  -0.2938976  0.06666017
#>   abs_plastic abs_environment
#> 1   0.2641327       0.8804424
#> 2   0.2430454       0.8101514
#> 
#> $reaction_norm
#>   from to sites    total      gain        loss plasticity constitutive
#> 1   20 40    16 4.131249 0.6591623 -0.05938534   2.997201    0.2442858
#> 2   40 60    16 6.839728 2.8465314 -0.28613645   2.988448    0.6892079
#>   plasticity_evolution   sorting sorting_constitutive sorting_plasticity
#> 1          -2.6504e-17 0.3071717          -0.01718681       2.632268e-17
#> 2           0.0000e+00 0.6820053          -0.08032792       0.000000e+00
#> 
#> $prn
#> NULL
#> 
if (requireNamespace("ggplot2", quietly = TRUE)) plot(res)


# field data: phenotypes over time, without genetic means
d <- data.frame(site = "a", species = rep(c("x", "y"), 2), step = rep(1:2, each = 2),
                abundance = c(10, 10, 5, 15), trait = c(1, 3, 1.5, 3))
trait_change(d)$community
#>   site from to mean_from mean_to total sorting turnover within covariance
#> 1    a    1  2         2   2.625 0.625     0.5        0   0.25     -0.125
#>   genetic plastic cov_genetic cov_plastic
#> 1      NA      NA          NA          NA

# a common garden: the phenotype of each population in the environment of the other date
d$cross <- c(1.4, 3.2, 1.2, 2.9)
trait_change(d, cross = "cross")$reaction_norm
#>   site from to total gain loss plasticity constitutive plasticity_evolution
#> 1    a    1  2 0.625    0    0        0.3         0.05                 -0.1
#>   sorting sorting_constitutive sorting_plasticity
#> 1    0.45               -0.075      -5.551115e-17

# two clones of each species, in a common garden
clones <- data.frame(site = "a", species = rep(c("x", "y"), each = 2, times = 2),
                     clone = rep(c("x1", "x2", "y1", "y2"), 2), step = rep(1:2, each = 4),
                     abundance = c(6, 4, 5, 5, 2, 6, 3, 9),
                     trait = c(1, 1.4, 3, 3.6, 1.6, 2, 3.1, 4),
                     cross = c(1.3, 1.7, 3.2, 3.8, 1.2, 1.7, 2.9, 3.7))
trait_change(clones, cross = "cross", lineage = "clone")$prn
#>   site from to total gain loss sorting sorting_lineage sorting_genetic
#> 1    a    1  2 0.795    0    0   0.204          0.0085          -0.024
#>   sorting_plasticity sorting_lineage_turnover lineage_sorting within_genetic
#> 1             -0.001                        0          0.1825           0.12
#>   plasticity_evolution plasticity lineage_turnover
#> 1                0.055       0.25                0

# individuals sampled at two dates, reduced to the means of their populations
ind <- sample_individuals(sim, n = 10, step = c(40, 60))
trait_change(ind)$community
#>      site from to mean_from   mean_to       total      sorting   turnover
#> 1   site1   40 60 100.00407  99.85251 -0.15155407   1.03674206 -0.4768285
#> 2   site2   40 60  99.87975 100.27588  0.39613065   0.00000000  0.0000000
#> 3   site3   40 60 100.16201  99.85791 -0.30409415   0.00000000  0.0000000
#> 4   site4   40 60  99.54125  99.24845 -0.29279739  -0.01646851  0.0000000
#> 5   site5   40 60  46.47407  66.29480 19.82072381 -17.12202655 36.6295896
#> 6   site6   40 60  99.66479  99.60640 -0.05839217   1.13922558 -0.5521685
#> 7   site7   40 60  99.07800  99.83694  0.75894334   1.69444011 -0.8004743
#> 8   site8   40 60  46.76718  47.70979  0.94260549  -1.16917960  2.4780534
#> 9   site9   40 60  46.16201  46.35151  0.18949830   0.00000000  0.0000000
#> 10 site10   40 60  47.24704  47.30986  0.06282326  -0.08619489  0.0000000
#> 11 site11   40 60  46.22842  47.11077  0.88234688  -0.62470843  1.3438357
#> 12 site12   40 60  46.68196  46.01485 -0.66710821   0.00000000  0.0000000
#> 13 site13   40 60  47.79443  46.51626 -1.27817326   1.07025604 -2.3085496
#> 14 site14   40 60  47.59824  48.32539  0.72714293   1.35714176  0.0000000
#> 15 site15   40 60  49.87837  80.92838 31.05001822  30.76906298  0.0000000
#> 16 site16   40 60  46.04337  47.78083  1.73746423  -1.00094278  2.1822728
#>         within    covariance genetic plastic cov_genetic cov_plastic
#> 1  -0.70413288 -0.0073347174      NA      NA          NA          NA
#> 2   0.39613065  0.0000000000      NA      NA          NA          NA
#> 3  -0.30409415  0.0000000000      NA      NA          NA          NA
#> 4  -0.27659903  0.0002701427      NA      NA          NA          NA
#> 5   0.49583788 -0.1826771144      NA      NA          NA          NA
#> 6  -0.63811458 -0.0073346503      NA      NA          NA          NA
#> 7  -0.13273399 -0.0022885171      NA      NA          NA          NA
#> 8  -0.37565979  0.0093914949      NA      NA          NA          NA
#> 9   0.18949830  0.0000000000      NA      NA          NA          NA
#> 10  0.14766392  0.0013542323      NA      NA          NA          NA
#> 11  0.16545553 -0.0022358855      NA      NA          NA          NA
#> 12 -0.66710821  0.0000000000      NA      NA          NA          NA
#> 13 -0.03896295 -0.0009167752      NA      NA          NA          NA
#> 14 -0.61017463 -0.0198241993      NA      NA          NA          NA
#> 15 -0.28908953  0.5700447680      NA      NA          NA          NA
#> 16  0.56849271 -0.0123585371      NA      NA          NA          NA
```
