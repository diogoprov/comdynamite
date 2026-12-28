# Intraspecific variability and species turnover in community trait means

Splits the variation among sites of the community-weighted mean of a
trait into the parts due to species turnover, to intraspecific
variability and to their covariation, following Lepš et al. (2011), from
the trait values of individuals.

## Usage

``` r
trait_flex(
  individuals,
  traits = "trait",
  site = "site",
  species = "species",
  abundance = NULL,
  formula = ~1,
  env = NULL,
  na_action = c("omit", "fail")
)
```

## Arguments

- individuals:

  Data frame with one row per individual.

- traits:

  Names of the columns with trait values (a character vector).

- site, species:

  Names of the columns with the site and the species, without missing
  values. One character string each.

- abundance:

  Name of a column with the abundance of each population (the same value
  for all its individuals, 0 or more, and not 0 for every population of
  a site), or `NULL` to weight by the number of individuals measured.
  One character string or `NULL`.

- formula:

  One-sided formula with variables of `env`, with an intercept; `~ 1`
  (the default) gives the total sums of squares only. With several
  terms, `explained` is the sum of squares of the whole model and `p`
  the p-value of its F test.

- env:

  Data frame with one row per site, a column named like `site` and the
  variables of `formula`; it is matched to the sites by name. Sites with
  missing values in these variables are left out of all sums of squares,
  with a warning.

- na_action:

  What to do with missing values: individuals with a missing trait value
  are left out of that trait's means, with a message giving their
  number, and sites with missing values in `env` are left out of the
  model with a warning (`"omit"`, the default); or the function stops on
  either (`"fail"`).

## Value

A list with `decomposition`, a data frame with one row per trait and
component (`turnover`, `intraspecific`, `covariation`, `total`) and the
columns `explained`, `residual`, `total` (sums of squares) and `p` (of
the regression, `NA` for the covariation and without a model), and
`sites`, a data frame with the specific and fixed means and their
difference for each site and trait, `model`, a data frame with the site
values of each trait and component (`turnover`, `intraspecific`,
`total`) as `response`, with their `fitted` values and residuals (the
site mean without a model), and `formula`. The list has class
`trait_flex`, with
[print()](https://provetelab.org/comdynamite/reference/print.trait_flex.md),
[plot()](https://provetelab.org/comdynamite/reference/plot.trait_flex.md),
[formula()](https://provetelab.org/comdynamite/reference/print.trait_flex.md),
[fitted()](https://provetelab.org/comdynamite/reference/print.trait_flex.md),
[residuals()](https://provetelab.org/comdynamite/reference/print.trait_flex.md)
and
[nobs()](https://provetelab.org/comdynamite/reference/print.trait_flex.md)
methods.

## Details

At each site, the "specific" mean weights the mean trait of each
population (a species at the site) by its abundance, and the "fixed"
mean weights the mean of the species over all individuals in the data by
the same abundances. Their difference is the part of the community mean
due to intraspecific variability. The sums of squares among sites of the
specific mean (total), of the fixed mean (turnover) and of the
difference (intraspecific) are related by \$\$SS\_{total} =
SS\_{turnover} + SS\_{intraspecific} + SS\_{covariation};\$\$ a positive
covariation means that turnover and intraspecific variability move the
community mean the same way. With a `formula`, each of the three site
means is regressed on the variables of `env`, and the sums of squares
are split into the parts explained by the model and the residuals, with
the p-value of each regression.

Each p-value is that of the parametric F test of one regression, fitted
separately to the specific mean, to the fixed mean and to their
difference, as in the function `traitflex.anova()` of the package cati.
The fixed means use species means estimated from the same individuals,
so the deviations of the populations of a species from its mean average
to zero over the sites where it occurs. When species turnover follows
the variables of `formula`, each species occupies one part of the
gradient, and this constraint removes part of the variation of the
intraspecific component along those variables: a response to the
environment shared by all species is partly counted as turnover (and
covariation), its intraspecific sum of squares is underestimated, and
the F test of the intraspecific component becomes conservative. In
simulations with 20 sites of 30 individuals and five species whose
proportions shift along the gradient (the relative abundance of the
species at each extreme changing about 7, 55 and 3000 times between the
ends of the gradient), an intraspecific slope of 1 was estimated as
0.84, 0.59 and 0.33 (0.99 without turnover), and without any
intraspecific response the test rejected at the 5% level in 3.6%, 1.6%
and 0.2% of 3000 data sets (4.6% without turnover, and 4.9% of 20000 in
the second case when the true species means replaced the estimated
ones). Turnover along a variable unrelated to those of `formula` left
the rate near 5% (4.6% and 5.5% of 3000 data sets in the last two
cases). A non-significant intraspecific component under strong turnover
along the modelled variables is thus weak evidence against an
intraspecific response.

Abundances are those of the `abundance` column when given (one value per
population, as in
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md)),
otherwise the number of individuals measured. Individuals with a missing
trait value are left out of the population means, the species means and
the counts of that trait together, so that both community means use the
same populations and weights.

## References

Lepš, J., de Bello, F., Šmilauer, P., & Doležal, J. (2011). Community
trait response to environment: disentangling species turnover vs
intraspecific trait variability effects. *Ecography*, 34, 856–863.
[doi:10.1111/j.1600-0587.2010.06904.x](https://doi.org/10.1111/j.1600-0587.2010.06904.x)

## See also

[`tstats()`](https://provetelab.org/comdynamite/reference/tstats.md),
[`nested_variance()`](https://provetelab.org/comdynamite/reference/nested_variance.md).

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
ind <- data.frame(site = rep(paste0("s", 1:6), each = 20),
                  species = sample(c("a", "b", "c"), 120, replace = TRUE))
env <- data.frame(site = paste0("s", 1:6), moisture = 1:6)
ind$trait <- c(a = 10, b = 20, c = 30)[ind$species] +
  env$moisture[match(ind$site, env$site)] + rnorm(120)
res <- trait_flex(ind, formula = ~ moisture, env = env)
res$decomposition
#>   trait     component explained   residual     total            p
#> 1 trait      turnover  5.629562 2.43805361  8.067616 3.843592e-02
#> 2 trait intraspecific 17.195890 0.14776307 17.343653 2.729729e-05
#> 3 trait   covariation 19.677940 0.08327175 19.761212           NA
#> 4 trait         total 42.503393 2.66908843 45.172481 1.335888e-03
if (requireNamespace("ggplot2", quietly = TRUE)) plot(res)
```
