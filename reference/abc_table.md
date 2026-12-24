# Reference table for approximate Bayesian computation

Draws parameters from uniform priors, simulates one data set per draw
and summarises it, as the first step of inference by approximate
Bayesian computation (ABC). What `setup` returns is drawn once and
shared by every simulation, so it should hold what is fixed by the data,
such as the observed tree and landscape. A parameter that spans orders
of magnitude, such as dispersal, is better drawn on the log scale and
transformed back inside `simulate`.

## Usage

``` r
abc_table(
  prior,
  simulate,
  n,
  setup = NULL,
  summarise = function(sim, shared) summary_stats(sim, shared$tree),
  seed = 1
)
```

## Arguments

- prior:

  Named list with one numeric vector of length 2 per parameter, the
  lower and upper limits of its uniform prior.

- simulate:

  Function of `scenario`, a list with one value per parameter, and
  `shared`, what `setup` returned, which gives a simulation. As in
  [`run_scenarios()`](https://provetelab.org/comdynamite/reference/run_scenarios.md).

- n:

  Number of simulations. One whole number, 1 or more.

- setup:

  Optional function without arguments that gives what all simulations
  share.

- summarise:

  Function of `sim` and `shared` that gives a named numeric vector. The
  default is
  [`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md),
  with `shared$tree` if there is one.

- seed:

  Integer that sets all the seeds. One finite whole number.

## Value

An `mc_abc_table`: a data frame with one row per simulation, the
parameters and the statistics, with the attributes `prior`,
`parameters`, `statistics` and `seed`.

## See also

[`abc_fit()`](https://provetelab.org/comdynamite/reference/abc_fit.md)
to estimate the parameters,
[`abc_recovery()`](https://provetelab.org/comdynamite/reference/abc_recovery.md)
to check whether they can be recovered.

Other inference:
[`abc_calibrate()`](https://provetelab.org/comdynamite/reference/abc_calibrate.md),
[`abc_choose()`](https://provetelab.org/comdynamite/reference/abc_choose.md),
[`abc_cv()`](https://provetelab.org/comdynamite/reference/abc_cv.md),
[`abc_diagnose()`](https://provetelab.org/comdynamite/reference/abc_diagnose.md),
[`abc_fit()`](https://provetelab.org/comdynamite/reference/abc_fit.md),
[`abc_ppc()`](https://provetelab.org/comdynamite/reference/abc_ppc.md),
[`abc_recovery()`](https://provetelab.org/comdynamite/reference/abc_recovery.md),
[`abc_sequential()`](https://provetelab.org/comdynamite/reference/abc_sequential.md),
[`fold_summarise()`](https://provetelab.org/comdynamite/reference/fold_summarise.md),
[`nobs.mc_node_test()`](https://provetelab.org/comdynamite/reference/nobs.mc_node_test.md),
[`observe_detection()`](https://provetelab.org/comdynamite/reference/observe_detection.md),
[`phylo_probabilities()`](https://provetelab.org/comdynamite/reference/phylo_probabilities.md),
[`plot.mc_abc_choice()`](https://provetelab.org/comdynamite/reference/plot.mc_abc_choice.md),
[`plot.mc_abc_fit()`](https://provetelab.org/comdynamite/reference/plot.mc_abc_fit.md),
[`spatial_folds()`](https://provetelab.org/comdynamite/reference/spatial_folds.md)

## Examples

``` r
shared_pool <- function() {
  list(tree = treeshapesim::sim_tree_shape(10), landscape = landscape_implicit(8))
}
one_run <- function(scenario, shared) {
  simulate_metacommunity(shared$landscape, species_traits(shared$tree, scenario$lambda),
                         competition_matrix(shared$tree, "none"),
                         dispersal = 10^scenario$log_dispersal, n_steps = 30,
                         seed_steps = 1:3)
}
prior <- list(log_dispersal = c(-3, -0.3), lambda = c(0, 1))
table <- abc_table(prior, one_run, n = 20, setup = shared_pool)
#> simulate_metacommunity() implements the method of:
#>   Thompson, P. L., Guzman, L. M., De Meester, L., Horváth, Z., Ptacnik, R., Vanschoenwinkel, B., Viana, D. S., & Chase, J. M. (2020). A process-based metacommunity framework linking local and regional scale community ecology. Ecology Letters, 23, 1314-1329. https://doi.org/10.1111/ele.13568
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
head(table[, 1:5])
#>   log_dispersal    lambda alpha gamma     beta
#> 1    -2.2831266 0.9347052 2.750    10 3.636364
#> 2    -1.9952655 0.2121425 4.500     8 1.777778
#> 3    -1.4532959 0.6516738 6.250     8 1.280000
#> 4    -0.5478390 0.1255551 7.250     8 1.103448
#> 5    -2.4554588 0.2672207 3.625     8 2.206897
#> 6    -0.5743479 0.3861141 4.875     5 1.025641
```
