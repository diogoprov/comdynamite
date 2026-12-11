# Null models for the temporal change in composition

Tests whether the composition of the sites changes through time more, or
less, than when the same records are rearranged in time within each
site. The statistics of the observed series are compared with those of
`n` rearranged series, which gives a standardised effect size and a
permutation p value for each statistic. Nothing moves between sites or
between species, so differences among sites and among species are kept
by every algorithm.

## Usage

``` r
temporal_null(
  x,
  algorithm = c("permute", "shift", "communities"),
  statistic = NULL,
  n = 999,
  pairs = "consecutive",
  index = c("sorensen", "jaccard"),
  alternative = c("two.sided", "greater", "less")
)
```

## Arguments

- x:

  An array of sites x species x steps, an
  [`mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
  object with `series` or an `mc_sim` with `history`, with abundances or
  incidences.

- algorithm:

  `"permute"`, `"shift"` or `"communities"`; see Details.

- statistic:

  `NULL` (the default) for the built-in statistics, or a function that
  takes an array like `x` and returns a numeric vector, with the same
  length (and names, if any) for every array.

- n:

  Number of null draws, one whole number, 1 or more.

- pairs:

  Pairs of steps for the built-in dissimilarities, as `temporal_pairs`
  of
  [`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md):
  `"consecutive"` (the default), `"all"` or a matrix with two columns of
  positions or names of steps.

- index:

  `"sorensen"` (the default) or `"jaccard"`, the dissimilarity of the
  built-in statistics.

- alternative:

  `"two.sided"` (the default), `"greater"` or `"less"`: the side of the
  p value.

## Value

A list of class `temporal_null` with `table`, a data frame with one row
per statistic and the columns `statistic`, `observed`, `null_mean`,
`null_sd`, `ses` (the observed value minus the mean of the null draws,
over their standard deviation; `NA` when they do not vary), `p` and `n`
(the draws in which the statistic was defined); `null`, a matrix with
one row per draw and one column per statistic; and `algorithm`,
`alternative`, `steps` and `log10_configurations`. The p value counts
the observed value among the draws: for `"greater"`, the number of draws
equal to or greater than the observed value plus 1, over the number of
draws plus 1; for `"less"`, the same with the draws equal to or smaller;
and for `"two.sided"`, twice the smaller of the two, at most

1.  Values within `sqrt(.Machine$double.eps)` of the observed one count
    as equal.

## Details

The three algorithms keep different parts of the data:

- `"permute"` permutes the series of each species of each site in time,
  independently of the other species and sites. It keeps how often each
  species occurred in each site (and its abundances), and breaks the
  order of the steps, the temporal autocorrelation of each species and
  the co-occurrence of species in the same step. Its null hypothesis is
  that the records of a species in a site are exchangeable in time.

- `"shift"` rotates the series of each species of each site by an offset
  drawn with equal probability from 0 to the number of steps minus 1,
  independently, and what leaves at the end returns at the start. It
  keeps what `"permute"` keeps and also the order of the records of each
  species around the circle, and breaks the synchrony among species. Its
  null hypothesis is that the distribution of each series does not
  change under rotation, which holds for exchangeable series and for
  circular ones, such as whole seasonal cycles. It does not hold for a
  series that is autocorrelated but not circular: a rotation joins the
  two ends of the series and separates two neighbours, so every rotated
  series has one junction where it changes more than between true
  neighbours, and its first and last steps were neighbours in the
  observed series. The test then rejects far too often (see Validation).

- `"communities"` permutes the whole communities of each site in time,
  independently among sites. It keeps every community, and so the
  co-occurrence of species and all the dissimilarities among the steps
  of a site, and breaks only their order. It can only change statistics
  that depend on the order of the steps, such as the dissimilarity
  between two given steps, the path length, the net change and the
  directionality; statistics that treat the steps alike, such as the
  mean dissimilarity among all pairs of steps or the temporal
  coefficients of variation, are the same in every draw. The path
  length, the net change and the directionality are also the same for an
  order and its reverse.

By default the statistics are the incidence-based ones of
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md):
the mean over sites of the dissimilarity of each site between the
`pairs` of steps (`sor_<a>_<b>` or `jac_<a>_<b>`), and the mean path
length, net change and directionality of the trajectories of the sites
(`traj_length`, `traj_net`, `traj_directionality`). As there, two steps
without species have no dissimilarity and are left out; `"permute"` and
`"shift"` change which steps of a site are empty, so the sites that
enter a mean may differ among draws. `statistic` replaces them with any
function of the array.

## Number of steps

With two steps, none of the algorithms can change an incidence
dissimilarity between the two: a species present in both, or in neither,
stays so, and the others only swap steps, which keeps the number of
species shared and the sum of the two richnesses. The built-in
statistics therefore need three steps or more, and a `statistic` of the
user two.

With few steps there are few distinct rearrangements. For each site,
`"communities"` has at most \\T!\\ orders of \\T\\ steps (6 with three
steps, 24 with four), and half of them for the statistics that are the
same for an order and its reverse; for each species in each site,
`"shift"` has at most \\T\\ rotations, and `"permute"` \\T! / \prod_v
m_v!\\ orders, with \\m_v\\ the number of steps with the value \\v\\
(for incidences, the number of ways of placing the presences: 3 with one
or two presences in three steps, 1 for a species always present or
always absent). The numbers multiply over sites, or over species and
sites, and their logarithm is returned in `log10_configurations`;
identical communities and periodic series are counted once. The smallest
p value that can be reached is about one over this number: when it is
smaller than `n`, the function warns, since the draws then repeat the
same few rearrangements.

## Validation

`data-raw/validation_temporal_null.R` reports the checks of the
algorithms and the rates of rejection below, at the 5% level with
two-sided tests and 199 draws, for 20 sites and 15 species (simulated
data, 500 or 1000 data sets per case).

With series exchangeable in time (each species present in each step of a
site with its own constant probability, 6 steps), the rate of rejection
of the three algorithms was 0.044 to 0.055 for the dissimilarity between
two consecutive steps, the path length, the net change and the
directionality. With a third of the species of each site arriving or
leaving for good, the net change and the directionality were above the
null in every data set, for the three algorithms.

With autocorrelated series (two-state Markov chains with a lag-1
autocorrelation of 0.6, 12 steps, no trend), `"permute"` and
`"communities"` rejected in nearly every data set for the path length
and the directionality (0.71 to 0.77 for the net change): a rejection
means that the records are not exchangeable in time, which
autocorrelation alone produces, and not that there is a trend. `"shift"`
kept the nominal level when the chains were circular (0.036 to 0.061),
and not when they were not: 0.13 for the dissimilarity between two
consecutive steps, and 0.99 or more for the path length, the net change
and the directionality; with 24 steps, 0.08, 0.95, 1.00 and 0.72. None
of the three algorithms therefore gives a test of trend with a nominal
error rate for series that are autocorrelated and not circular.

## See also

[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md)
for the statistics;
[`torus_permutations()`](https://provetelab.org/comdynamite/reference/torus_permutations.md)
and
[`env_surrogates()`](https://provetelab.org/comdynamite/reference/env_surrogates.md)
for null models in space.

Other restricted null models:
[`env_surrogates()`](https://provetelab.org/comdynamite/reference/env_surrogates.md),
[`patch_permutations()`](https://provetelab.org/comdynamite/reference/patch_permutations.md),
[`rigid_permutations()`](https://provetelab.org/comdynamite/reference/rigid_permutations.md),
[`torus_permutations()`](https://provetelab.org/comdynamite/reference/torus_permutations.md)

## Examples

``` r
# 12 sites in which a third of the species arrive or leave for good (simulated)
set.seed(1)
series <- array(rbinom(12 * 10 * 6, 1, 0.4), c(12, 10, 6))
for (site in 1:12) for (species in 1:3) {
  series[site, species, ] <- as.numeric(1:6 > sample(5, 1))
}
temporal_null(series, "permute", n = 199)
#> Null model for temporal change: "permute", 199 draws, 6 steps, two.sided p
#>            statistic observed null_mean null_sd    ses    p   n
#>              sor_1_2    0.701     0.545  0.0588  2.670 0.02 199
#>              sor_2_3    0.505     0.538  0.0517 -0.651 0.52 199
#>              sor_3_4    0.497     0.546  0.0601 -0.807 0.42 199
#>              sor_4_5    0.353     0.550  0.0538 -3.660 0.01 199
#>              sor_5_6    0.280     0.539  0.0556 -4.660 0.01 199
#>          traj_length    2.340     2.720  0.0977 -3.910 0.01 199
#>             traj_net    0.692     0.537  0.0552  2.810 0.02 199
#>  traj_directionality    0.383     0.308  0.0184  4.090 0.01 199
# only the order of the communities
temporal_null(series, "communities", n = 199, pairs = rbind(c(1, 6)))
#> Null model for temporal change: "communities", 199 draws, 6 steps, two.sided p
#>            statistic observed null_mean null_sd   ses    p   n
#>              sor_1_6    0.692     0.554  0.0663  2.08 0.03 199
#>          traj_length    2.340     2.770  0.1010 -4.35 0.01 199
#>             traj_net    0.692     0.554  0.0663  2.08 0.03 199
#>  traj_directionality    0.383     0.305  0.0197  3.95 0.01 199
# a statistic of the user: change in mean richness from the first to the last step
gain <- function(a) c(gain = mean(rowSums(a[, , 6] > 0) - rowSums(a[, , 1] > 0)))
temporal_null(series, "shift", statistic = gain, n = 199)$table
#>   statistic observed    null_mean  null_sd      ses    p   n
#> 1      gain 2.833333 -0.006281407 0.609268 4.660699 0.01 199
```
