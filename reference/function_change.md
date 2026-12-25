# Extended Price partition of the change in a summed function

Splits the change between two steps in a function that is the sum of the
contributions of the species of a site, such as their total abundance or
biomass, into the effects of species loss, species gain and the change
in the contribution of the species present at both steps, with the
extended Price equation partition of Fox & Kerr (2012).

## Usage

``` r
function_change(
  x,
  steps = NULL,
  baseline = c("previous", "first"),
  value = "abundance",
  site = "site",
  species = "species",
  step = "step"
)
```

## Arguments

- x:

  The contributions of the species: a simulation with recorded steps
  (its abundances, from `history`), an
  [`mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
  object with `series` (such as the output of
  [`observe_detection()`](https://provetelab.org/comdynamite/reference/observe_detection.md)),
  an array of sites x species x steps with the steps in its third
  dimnames (such as `step10`), or a data frame with one row per site,
  species and step and the columns named by `site`, `species`, `step`
  and `value`. In a data frame, several rows for a site, species and
  step (individuals, as from
  [`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md))
  must share their `value`, such as the abundance of the population.

- steps:

  The steps to compare, in increasing order. At least two. `NULL` (the
  default) takes all the steps of `x`.

- baseline:

  `"previous"` (the default) compares each step with the one before it;
  `"first"` compares each step with the first.

- value, site, species, step:

  For a data frame, the names of its columns with the contribution of
  each species (by default `"abundance"`), the site, the species and the
  step (numbers). One character string each.

## Value

A data frame of class `function_change` with one row per site and pair
of steps: `site`, `from`, `to`, the numbers of species `s_from`, `s_to`
and `shared`, the totals `total_from` and `total_to`, `total` (their
difference), and the five components, which add up to `total`.

## Details

At a baseline step, the site has \\s\\ species with contributions
\\z_i\\, total \\T = \sum z_i\\ and mean \\\bar z = T / s\\; at the
comparison step it has \\s'\\ species with contributions \\z'\_j\\,
total \\T'\\ and mean \\\bar z'\\; \\s_c\\ species are present at both,
with mean contributions \\\bar z_c\\ and \\\bar z'\_c\\. Fox & Kerr
(2012, eqns 1 and 2) split \\\Delta T = T' - T\\ without residual into

- `sre_loss`: \\(s_c - s) \bar z\\, the species richness effect of
  species loss, the change expected if the lost species were a random
  draw of the baseline;

- `sre_gain`: \\(s' - s_c) \bar z'\\, the species richness effect of
  species gain;

- `sce_loss`: \\s_c (\bar z_c - \bar z)\\, the species composition
  effect of loss, positive when the lost species contributed less than
  the average species of the baseline (non-random loss, the analogue of
  selection);

- `sce_gain`: \\-s_c (\bar z'\_c - \bar z')\\, the species composition
  effect of gain, positive when the gained species contribute more than
  the average species of the comparison step (non-random gain, the
  analogue of immigration);

- `cde`: \\s_c (\bar z'\_c - \bar z_c)\\, the context dependence effect,
  the change in the contributions of the species present at both steps.

A species is present where its contribution is above 0. Fox & Kerr
(2012) assume that the two steps share at least one species; where they
share none, or where a step has no species, the components are `NA` and
only `total` is given. They compare two sites; here each site is
compared with itself between steps, which is the same partition with the
earlier step as the baseline.

## References

Fox, J. W., & Kerr, B. (2012). Analyzing the effects of species gain and
loss on ecosystem function using the extended Price equation partition.
*Oikos*, 121, 290–298.
[doi:10.1111/j.1600-0706.2011.19656.x](https://doi.org/10.1111/j.1600-0706.2011.19656.x)

Price, G. R. (1970). Selection and covariance. *Nature*, 227, 520–521.
[doi:10.1038/227520a0](https://doi.org/10.1038/227520a0)

## See also

[`trait_change()`](https://provetelab.org/comdynamite/reference/trait_change.md)
for the change of the community-weighted mean trait.

Other trait variation among individuals:
[`coef.drift_test()`](https://provetelab.org/comdynamite/reference/coef.drift_test.md),
[`coef.mc_trait_gradient()`](https://provetelab.org/comdynamite/reference/coef.mc_trait_gradient.md),
[`coef.population_shifts()`](https://provetelab.org/comdynamite/reference/coef.population_shifts.md),
[`community_index()`](https://provetelab.org/comdynamite/reference/community_index.md),
[`drift_test()`](https://provetelab.org/comdynamite/reference/drift_test.md),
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
[`tstats_summary()`](https://provetelab.org/comdynamite/reference/tstats_summary.md),
[`wright()`](https://provetelab.org/comdynamite/reference/wright.md)

## Examples

``` r
# one site, two years: species c is lost and species d gained
d <- data.frame(site = "a", species = c("a", "b", "c", "a", "b", "d"),
                step = rep(1:2, each = 3), abundance = c(10, 5, 1, 12, 5, 8))
res <- function_change(d)
#> function_change() implements the method of:
#>   Fox, J. W., & Kerr, B. (2012). Analyzing the effects of species gain and loss on ecosystem function using the extended Price equation partition. Oikos, 121, 290-298. https://doi.org/10.1111/j.1600-0706.2011.19656.x
#>   Price, G. R. (1970). Selection and covariance. Nature, 227, 520-521. https://doi.org/10.1038/227520a0
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
res
#>   site from to s_from s_to shared total_from total_to total  sre_loss sre_gain
#> 1    a    1  2      3    3      2         16       25     9 -5.333333 8.333333
#>   sce_loss   sce_gain cde
#> 1 4.333333 -0.3333333   2
rowSums(res[c("sre_loss", "sre_gain", "sce_loss", "sce_gain", "cde")])
#> [1] 9

# the total abundance of a simulated metacommunity
set.seed(2)
sim <- simulate_metacommunity(landscape_grid(3), species_traits(5),
                              competition_matrix(5, "none"), n_steps = 30,
                              record_steps = c(10, 20, 30), extirpation = 0.05)
summary(function_change(sim)[c("sre_loss", "sre_gain", "sce_loss", "sce_gain", "cde")])
#>     sre_loss          sre_gain        sce_loss          sce_gain     
#>  Min.   :-37.000   Min.   : 0.00   Min.   :0.00000   Min.   :-46.00  
#>  1st Qu.:  0.000   1st Qu.: 0.00   1st Qu.:0.00000   1st Qu.:-24.62  
#>  Median :  0.000   Median :17.50   Median :0.00000   Median : -6.00  
#>  Mean   : -3.083   Mean   :17.88   Mean   :0.08333   Mean   :-14.04  
#>  3rd Qu.:  0.000   3rd Qu.:32.38   3rd Qu.:0.00000   3rd Qu.:  0.00  
#>  Max.   :  0.000   Max.   :47.00   Max.   :1.00000   Max.   :  0.00  
#>  NAs    :6         NAs    :6       NAs    :6         NAs    :6       
#>       cde        
#>  Min.   :-12.00  
#>  1st Qu.:  0.75  
#>  Median :  7.00  
#>  Mean   : 19.75  
#>  3rd Qu.: 41.25  
#>  Max.   : 84.00  
#>  NAs    :6       
```
