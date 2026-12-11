# Draw species trait values from their means and standard errors

Traits such as body size are usually measured on a few individuals per
species, some on one, so a species mean carries measurement error.
Drawing the value of each species from its mean and standard error in
each simulation propagates that error into a reference table of
[`abc_table()`](https://provetelab.org/comdynamite/reference/abc_table.md),
instead of treating the means as known. Use it inside `simulate`, for
example to give the emigration probability of each species from its body
size by an allometric relation, or the `optima`, `sigma` or `r_max` of
[`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md).

## Usage

``` r
draw_trait_means(mean, se, scale = c("identity", "log"), se_missing = NULL)
```

## Arguments

- mean:

  Numeric vector of species means, named by species. On the `"log"`
  scale every mean must be above 0.

- se:

  Numeric vector of standard errors, 0 or more, in the order of `mean`
  or named by species as `mean` is; `NA` for a species without one.

- scale:

  `"identity"` for normal draws or `"log"` for lognormal draws with the
  same mean and standard deviation.

- se_missing:

  Optional standard error, 0 or more, for the species whose `se` is
  `NA`. `NULL`, the default, stops if any `se` is `NA`.

## Value

Named numeric vector with one drawn value per species, in the order of
`mean`, with the attribute `"se_missing"`: the names of the species
whose standard error was `se_missing` (empty when none).

## Details

On the `"identity"` scale each value is drawn from a normal distribution
with the mean and the standard error of the species. On the `"log"`
scale, for positive traits such as body size, it is drawn from a
lognormal distribution with the same mean and standard deviation: \\\log
X \sim N(\mu, s^2)\\ with \\s^2 = \log(1 + (SE / m)^2)\\ and \\\mu =
\log m - s^2 / 2\\, so that the values stay positive and their mean and
standard deviation are the mean \\m\\ and the standard error.

A species measured on one individual has no standard error. Its `se` is
then `NA`, which stops unless `se_missing` gives the value to use
instead, such as the standard error of a species with the median sample
size, or 0 to keep its mean. These species are listed in the attribute
`"se_missing"` of the result.

## See also

Other species traits:
[`arrival_ages()`](https://provetelab.org/comdynamite/reference/arrival_ages.md),
[`as_herodotools()`](https://provetelab.org/comdynamite/reference/as_herodotools.md),
[`food_web_rates()`](https://provetelab.org/comdynamite/reference/food_web_rates.md),
[`history_rates()`](https://provetelab.org/comdynamite/reference/history_rates.md),
[`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md),
[`paint_regimes()`](https://provetelab.org/comdynamite/reference/paint_regimes.md),
[`partner_turnover()`](https://provetelab.org/comdynamite/reference/partner_turnover.md),
[`plot.rate_matrix()`](https://provetelab.org/comdynamite/reference/plot.rate_matrix.md),
[`plot_rates()`](https://provetelab.org/comdynamite/reference/plot_rates.md),
[`plot_traits()`](https://provetelab.org/comdynamite/reference/plot_traits.md),
[`rate_matrix()`](https://provetelab.org/comdynamite/reference/rate_matrix.md),
[`region_pool()`](https://provetelab.org/comdynamite/reference/region_pool.md),
[`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md),
[`tip_history_metrics()`](https://provetelab.org/comdynamite/reference/tip_history_metrics.md),
[`trait_bm()`](https://provetelab.org/comdynamite/reference/trait_bm.md),
[`trait_mk()`](https://provetelab.org/comdynamite/reference/trait_mk.md),
[`trait_ou()`](https://provetelab.org/comdynamite/reference/trait_ou.md),
[`trait_rates()`](https://provetelab.org/comdynamite/reference/trait_rates.md),
[`turnover_rates()`](https://provetelab.org/comdynamite/reference/turnover_rates.md)

## Examples

``` r
svl <- c(sp1 = 32.1, sp2 = 45.0, sp3 = 21.4)
svl_se <- c(sp1 = 0.8, sp2 = 2.5, sp3 = NA)  # sp3 was measured on one individual
set.seed(1)
size <- draw_trait_means(svl, svl_se, scale = "log", se_missing = 1.5)
size
#>      sp1      sp2      sp3 
#> 31.59300 45.39111 20.13461 
#> attr(,"se_missing")
#> [1] "sp3"
# an allometric emigration probability, one per species, for simulate_metacommunity()
dispersal <- pmin(0.01 * (size / 30)^1.5, 1)
```
