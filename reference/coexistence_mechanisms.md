# Coexistence mechanisms of a simulation

Partitions the growth rate of each species in a run of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
into the contributions of variation in the environment, variation in
competition and their covariance, by the simulation approach of Ellner
et al. (2016, 2019), in time (relative nonlinearity and the temporal
storage effect) or in space (spatial relative nonlinearity, the spatial
storage effect and the fitness-density covariance). Unlike
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md),
it also works with `evolution`, where the growth rates come from the
phenotypes of the populations.

## Usage

``` r
coexistence_mechanisms(
  sim,
  env_time = NULL,
  steps = NULL,
  scale = c("temporal", "spatial")
)

# S3 method for class 'coexistence_mechanisms'
print(x, digits = 4, ...)
```

## Arguments

- sim:

  An `mc_sim` object from
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
  with Beverton-Holt recruitment and without disturbance, losses of the
  bank or trophic interactions (a
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
  with all attack rates 0, as used for deterministic runs, is allowed).
  With `evolution` (not yet together with `dormancy`), the run must also
  record the steps in `steps`.

- env_time:

  The `env_time` given to
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
  for the run, which the output does not keep. `NULL` for a run in a
  constant environment.

- steps:

  The steps to use, each with the state recorded at the end of the step
  before. `NULL` (the default) uses every step after the first recorded
  one, when the recorded steps are consecutive.

- scale:

  `"temporal"` for the decomposition over time within sites, or
  `"spatial"` for the decomposition over sites within steps.

- x:

  A `coexistence_mechanisms` object.

- digits:

  Number of significant digits printed.

- ...:

  Passed to [`print()`](https://rdrr.io/r/base/print.html).

## Value

A data frame of class `coexistence_mechanisms`, one row per species,
with `baseline`, `environment`, `competition`, `interaction` and
`storage`, and with `scale = "temporal"` their sum `rbar`, or with
`scale = "spatial"` the `density_covariance` and the sum `growth`; also
`n` (site-steps, or steps, averaged over) and `present` (whether the
species was present at the start of any of them). Components of a
species whose rate is 0 somewhere, so that \\\log \rho\\ is infinite,
are `NA`. The attributes `scale` and `steps` keep the settings.

## Details

The model is that of
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md):
in site \\x\\ and step \\t\\, from the state at the start of the step
(active plus dormant individuals, \\T\\), the per capita rate of
increase of species \\j\\ is \$\$\rho_j = s_j (1 - g_j) + \lambda_j g_j
/ (1 + \kappa_j),\$\$ with the environmental factors \\\lambda_j\\
(growth rate of the niche) and \\g_j\\ (germination, cued by the
environment with `env_cue` of
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)),
the competitive factor \\\kappa_j = \sum_k \alpha\_{jk} g_k T_k\\ and
the survival in the bank \\s_j\\. With `evolution`, \\\lambda_j\\ is the
rate the run recorded for each population in each step (`growth_history`
of `evolution`), which depends on its phenotype; for a species absent
from a site, it is the rate of an immigrant at the mean of the pool. A
species that never takes part in the run (no individuals and no
arrivals) has no recorded rate and its components are `NA`: to measure
the growth of an invader with evolution, keep it in the run at low
density, as Ellner et al. (2016) do with invaders in their simulations.

Following the functional decomposition of Ellner et al. (2019, eqns 14,
15 and 23), "removing the variation" of a factor sets it to its average,
and removing the covariance of the factors pairs each value of one with
every value of the other (the expectation of the random shuffling of
Ellner et al. 2016, computed exactly, so the result has no Monte Carlo
error):

- `baseline`: \\\varepsilon^0\\, the rate with every factor at its
  average;

- `environment`: \\\varepsilon^E\\, the change when the environmental
  factors vary and competition stays at its average;

- `competition`: \\\varepsilon^C\\, the change when competition varies
  and the environment stays at its average;

- `interaction`: \\\varepsilon^{(E\\C)}\\, the further change when both
  vary independently of each other;

- `storage`: \\\varepsilon^{(EC)}\\, the further change from their
  covariance.

With `scale = "temporal"`, the averages are taken over the steps within
each site, the rate is \\\log \rho\\ and the components are averaged
over sites; they add up to `rbar`, the mean of \\\log \rho\\, as in
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md),
whose `component` estimates `storage` by random permutations. With
`scale = "spatial"`, the averages are taken over the sites within each
step and the rate is \\\rho - 1\\; the growth of the whole population in
a step, \\\tilde\lambda_j - 1 = \sum_x T_x \rho_x / \sum_x T_x - 1\\,
adds the fitness-density covariance \\\mathrm{Cov}\_x(\nu_j, \rho_j)\\,
with \\\nu\\ the density in each site relative to the mean density
(Ellner et al. 2019, eqns 22 and 23), so that the six components add up
to `growth`. The spatial components are averaged over the steps in which
the species is present in some site; for a species never present, over
every step, without a density covariance, and `growth` is then the
growth of an invader spread evenly over the sites.

Invader-resident comparisons are differences of these components between
a species absent from the run (the invader) and the residents; Ellner et
al. (2019) suggest weighting the residents equally rather than with the
scaling factors of Chesson (1994). Their terms are not identical to the
small-variance terms of standard modern coexistence theory: the
`interaction` term, for instance, comes from higher-order terms that it
drops (Ellner et al. 2019).

## References

Chesson, P. (1994). Multispecies competition in variable environments.
*Theoretical Population Biology*, 45, 227–276.
[doi:10.1006/tpbi.1994.1013](https://doi.org/10.1006/tpbi.1994.1013)

Chesson, P. (2000). Mechanisms of maintenance of species diversity.
*Annual Review of Ecology and Systematics*, 31, 343–366.
[doi:10.1146/annurev.ecolsys.31.1.343](https://doi.org/10.1146/annurev.ecolsys.31.1.343)

Ellner, S. P., Snyder, R. E., & Adler, P. B. (2016). How to quantify the
temporal storage effect using simulations instead of math. *Ecology
Letters*, 19, 1333–1342.
[doi:10.1111/ele.12672](https://doi.org/10.1111/ele.12672)

Ellner, S. P., Snyder, R. E., Adler, P. B., & Hooker, G. (2019). An
expanded modern coexistence theory for empirical applications. *Ecology
Letters*, 22, 3–18.
[doi:10.1111/ele.13159](https://doi.org/10.1111/ele.13159)

## See also

[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md)
for the environment-competition covariance and the storage effect alone;
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)
and
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md),
[`critical_rate()`](https://provetelab.org/comdynamite/reference/critical_rate.md),
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md),
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md),
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md),
[`incipient_rates()`](https://provetelab.org/comdynamite/reference/incipient_rates.md),
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
[`loci_effects_for_G()`](https://provetelab.org/comdynamite/reference/loci_effects_for_G.md),
[`logistic_gradients()`](https://provetelab.org/comdynamite/reference/logistic_gradients.md),
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md),
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md),
[`persistence()`](https://provetelab.org/comdynamite/reference/persistence.md),
[`range_history()`](https://provetelab.org/comdynamite/reference/range_history.md),
[`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md),
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
[`simulate_logistic()`](https://provetelab.org/comdynamite/reference/simulate_logistic.md),
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
[`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md),
[`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md),
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md),
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md),
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)

## Examples

``` r
sp <- c("A", "B")
traits <- data.frame(optimum = c(35, 65), sigma = 15, r_max = 20, row.names = sp)
alpha <- matrix(0.01, 2, 2, dimnames = list(sp, sp))
set.seed(1)
env_time <- matrix(stats::runif(2 * 300, 20, 80), 2, 300)
initial <- matrix(c(10, 10, 0, 0), 2, 2, dimnames = list(NULL, sp))
sim <- simulate_metacommunity(
  landscape_implicit(n_sites = 2, env_range = c(20, 80)), traits, alpha,
  dispersal = 0, n_steps = 300, env_time = env_time, seed_steps = numeric(0),
  initial = initial, record_steps = 1:300,
  dormancy = dormancy_control(0.5, 0.9, env_cue = TRUE, germination_min = 0.02),
  trophic = trophic_control(matrix(0, 2, 2, dimnames = list(sp, sp)),
                            deterministic = TRUE, threshold = 1e-300))
cm <- coexistence_mechanisms(sim, env_time, steps = 101:300)
#> coexistence_mechanisms() implements the method of:
#>   Chesson, P. (1994). Multispecies competition in variable environments. Theoretical Population Biology, 45, 227-276. https://doi.org/10.1006/tpbi.1994.1013
#>   Chesson, P. (2000). Mechanisms of maintenance of species diversity. Annual Review of Ecology and Systematics, 31, 343-366. https://doi.org/10.1146/annurev.ecolsys.31.1.343
#>   Ellner, S. P., Snyder, R. E., & Adler, P. B. (2016). How to quantify the temporal storage effect using simulations instead of math. Ecology Letters, 19, 1333-1342. https://doi.org/10.1111/ele.12672
#>   Ellner, S. P., Snyder, R. E., Adler, P. B., & Hooker, G. (2019). An expanded modern coexistence theory for empirical applications. Ecology Letters, 22, 3-18. https://doi.org/10.1111/ele.13159
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
cm
#> Coexistence mechanisms (temporal) over 200 steps
#>    baseline environment competition interaction storage      rbar   n present
#> A -0.005825      0.1079      0.1589    -0.02522 -0.2353 0.0004817 400    TRUE
#> B -0.037098      0.1042      0.1477    -0.02286  0.1810 0.3728633 400   FALSE
# B is absent: invader minus resident, component by component (equal weights)
cm["B", 1:6] - cm["A", 1:6]
#>     baseline  environment competition interaction   storage      rbar
#> B -0.0312731 -0.003701256 -0.01126254 0.002362041 0.4162564 0.3723816
```
