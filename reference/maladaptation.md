# Maladaptation of populations in a simulation with evolution

Measures how far the mean phenotype of each population is from the
environment of its site in a simulation run with `evolution`
([`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)),
and the share of growth lost because of that distance (the lag load).

## Usage

``` r
maladaptation(x, step = NULL)
```

## Arguments

- x:

  A simulation from
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
  or
  [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)
  run with `evolution`.

- step:

  `NULL` (the default) for the last step, or one or more steps (numbers,
  none missing or infinite) kept with `record_steps`.

## Value

A data frame with one row per population present: `step` (with several
steps), `site`, `species`, `abundance`, then `env`, `phenotype` and
`deviation` (\\E - \bar p\\), or with several traits `env_<trait>`,
`phenotype_<trait>` and `deviation_<trait>` for each trait, then
`since_change` (the steps since the environment of the site last
changed, `NA` for simulations made with older versions of the package),
then `distance` (\\\|d\| / \sqrt{\sigma^2 + P}\\, or the Mahalanobis
distance) and `load`.

## Details

The phenotype of a population is its genetic mean plus its plastic
response, \\\bar p = \bar z + b (E - E_0)\\, and its deviation is \\d =
E - \bar p\\. Under the Gaussian niche of
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md),
with niche breadth \\\sigma\\ and phenotypic variance \\P\\ around the
mean, the growth of the population is that of a population with the same
variance centred on the environment times \$\$1 - L =
\exp\left(-\frac{d^2}{2 (\sigma^2 + P)}\right),\$\$ so the load \\L\\
goes from 0 (the mean phenotype matches the site) towards 1. It does not
depend on `r_max` and it excludes the cost of the variance itself (the
standing load). With several evolving traits (one per niche axis), \\d^2
/ (\sigma^2 + P)\\ becomes the squared Mahalanobis distance \\d^\top
(\Omega + P)^{-1} d\\ over the axes with a finite niche breadth, which
also counts the covariances among traits, and the correlation between
the axes of the niche when the traits come from
[`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md)
(\\\Omega = D R D\\); axes with `sigma = Inf` add a deviation but no
load. For evolving metacommunities
([`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)),
the population of a species in a site can hold several lineages: its
phenotype is their mean weighted by abundance and \\P\\ adds the
variance among them, so the load is that of a single Gaussian population
with that mean and variance, an approximation of the mean load of the
lineages.

For a simulation of individuals with canalization (`canalization` of
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)),
the phenotype of a population also has its canalization offset, the mean
over its individuals of \\\kappa (\theta - a - b (e - E_0))\\, so that
\\\bar p\\ is the mean canalized phenotype without the environmental
deviations, and \\P\\ is the variance that is expressed: the one used
without canalization times the mean of \\(1 - \kappa)^2\\ of the
individuals of the population. With several traits, the variance of each
trait is multiplied by the mean of its axis and the covariance between
two traits by the square root of the product of their means.

With an environment that changes in steps (`env_time`, for example
annual series of urban cover or
[`env_pulse()`](https://provetelab.org/comdynamite/reference/env_pulse.md)),
`since_change` gives the time each population has had to respond to the
last change. The decay of the load with this time separates a lag of
genetic adaptation (the load falls over generations) from plasticity (it
falls at once, in the step of the change). The environment counts as
changed in a step whenever it differs from that of the step before, so a
continuous trend (as in
[`env_space_time()`](https://provetelab.org/comdynamite/reference/env_space_time.md))
resets it every step; round the environment to the resolution of
interest before the simulation to count only larger changes.

Maladaptation can come from gene flow (immigrants with the means of
other sites; see also `migrant_load` in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)),
drift and founder effects in small populations, a lag behind an
environment that changes (`env_time`), genetic constraints (little
genetic variance in the direction of selection, see
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md))
and plasticity of the wrong sign or size.

## See also

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`coexistence_mechanisms()`](https://provetelab.org/comdynamite/reference/coexistence_mechanisms.md),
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
set.seed(1)
land <- landscape_grid(6, disp_scale = 0.5)
traits <- data.frame(optimum = 50, sigma = 15, r_max = 4, row.names = "sp1")
alpha <- matrix(0.05, dimnames = list("sp1", "sp1"))
sim <- simulate_metacommunity(land, traits, alpha, dispersal = 0.1, n_steps = 100,
                              evolution = evolution_control(genetic_var = 4))
m <- maladaptation(sim)
head(m)
#>    site species abundance      env phenotype  deviation since_change   distance
#> 1 site1     sp1        59 43.46595  45.40789  -1.941941          100 0.12832708
#> 2 site2     sp1        16 64.22883  47.96264  16.266185          100 1.07489978
#> 3 site3     sp1         2 77.89147  49.43700  28.454463          100 1.88032385
#> 4 site4     sp1        38 60.49333  51.26760   9.225728          100 0.60965328
#> 5 site5     sp1        35 47.81180  49.24181  -1.430003          100 0.09449729
#> 6 site6     sp1        36 34.66835  45.85711 -11.188763          100 0.73937428
#>          load
#> 1 0.008200114
#> 2 0.438815060
#> 3 0.829293383
#> 4 0.169592354
#> 5 0.004454916
#> 6 0.239163783
# sites far from the regional mean keep immigrants from the centre: more maladapted
plot(abs(m$env - 50), m$load)
```
