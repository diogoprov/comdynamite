# Environment-competition covariance and the temporal storage effect of a simulation

Measures, from a run of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
the ingredients of the temporal storage effect (Chesson 1994, 2000) and
the storage-effect component of the growth rate of each species, by the
simulation method of Ellner et al. (2016).

## Usage

``` r
storage_effect(sim, env_time = NULL, steps = NULL, n_perm = 200)

# S3 method for class 'storage_effect'
print(x, digits = 4, ...)
```

## Arguments

- sim:

  An `mc_sim` object from
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
  with Beverton-Holt recruitment and without `evolution`, disturbance,
  losses of the bank or trophic interactions (a
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
  with all attack rates 0, as used for deterministic runs, is allowed).

- env_time:

  The `env_time` given to
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
  for the run, which the output does not keep. `NULL` for a run in a
  constant environment.

- steps:

  The steps to use, each with the state recorded at the end of the step
  before. `NULL` (the default) uses every step after the first recorded
  one, when the recorded steps are consecutive.

- n_perm:

  Number of permutations of the competition series.

- x:

  A `storage_effect` object.

- digits:

  Number of significant digits printed.

- ...:

  Passed to [`print()`](https://rdrr.io/r/base/print.html).

## Value

A data frame of class `storage_effect`, one row per species, with
`cov_ec` and `cor_ec` (covariance and correlation of \\\mathcal{E}\\ and
\\\mathcal{C}\\), `rbar`, `rbar_perm`, `component` (`rbar - rbar_perm`),
`n` (site-steps) and `present` (whether the species was present at the
start of any of them). The series are kept in the attribute `series`, a
list with the arrays (sites x species x steps) `E`, `C` and `log_rho`.
Species whose environmental response is 0 somewhere have `-Inf` in `E`
and `NA` in `cov_ec` and `cor_ec`.

## Details

In each site \\x\\ and step \\t\\, from the state at the start of the
step (active plus dormant individuals, \\T\\), the per capita rate of
increase of species \\j\\ before dispersal is \$\$\rho_j = s_j (1 -
g_j) + \lambda_j g_j / (1 + \sum_k \alpha\_{jk} g_k T_k),\$\$ with
\\\lambda_j\\ the growth rate of the niche in the environment of the
step, \\g_j\\ the germination probability of the step (cued by the
environment with `env_cue` of
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md))
and \\s_j\\ the survival in the bank; without a bank, \\g_j = 1\\ and
\\s_j = 0\\. This is the annual plant model of Chesson (1994), which the
engine follows in one site without dispersal or seeding. The
environmental response is \\\mathcal{E}\_j = \log(\lambda_j g_j)\\ and
the competitive response \\\mathcal{C}\_j = \log(1 + \sum_k \alpha\_{jk}
g_k T_k)\\.

For each species, pooled over sites and steps, the function returns the
covariance and correlation of \\\mathcal{E}\\ and \\\mathcal{C}\\, the
mean of \\\log \rho\\ (\\\bar r\\), the same mean with the competition
series \\\sum_k \alpha\_{jk} g_k T_k\\ permuted in time within each site
(\\\bar r^\\\\, averaged over `n_perm` permutations, the same for every
species) and the difference \\\bar r - \bar r^\\\\. The permutation
keeps the distributions of environment and competition and breaks only
their covariance, so the difference is the part of the growth rate that
comes from that covariance.

For a species absent from the run, \\\bar r\\ is its invasion growth
rate against the residents. The storage effect of an invader \\i\\ is
then \\\Delta_i = (\bar r_i - \bar r_i^\\) - q\_{ir} (\bar r_r - \bar
r_r^\\)\\, summed over residents \\r\\, with the scaling factors
\\q\_{ir}\\ of Ellner et al. (2016). For species that are mirror images
of each other, \\q\_{ir} = 1\\; otherwise the scaling factors are left
to the user. When \\\mathcal{E}\\ and \\\mathcal{C}\\ enter \\\log
\rho\\ additively (without a bank, or with \\s = 0\\), the permutation
does not change the mean and the difference is 0: the storage effect
needs a buffer.

The state at the start of step \\t\\ is the state recorded at the end of
step \\t - 1\\, so the run must record every step from the one before
the first of `steps` (`record_steps` of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)).
In the steps with seeding (`seed_steps`), the seeds enter before
germination and the recorded state lacks them, so those steps are better
left out of `steps`. With random draws, \\\rho\\ is the expected rate
given the state, not the realised one.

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

## See also

[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)
for the bank and the environmental cue of germination.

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
# B is absent: its rbar is its invasion growth rate against A
set.seed(2)
se <- storage_effect(sim, env_time, steps = 101:300, n_perm = 50)
#> storage_effect() implements the method of:
#>   Chesson, P. (1994). Multispecies competition in variable environments. Theoretical Population Biology, 45, 227-276. https://doi.org/10.1006/tpbi.1994.1013
#>   Chesson, P. (2000). Mechanisms of maintenance of species diversity. Annual Review of Ecology and Systematics, 31, 343-366. https://doi.org/10.1146/annurev.ecolsys.31.1.343
#>   Ellner, S. P., Snyder, R. E., & Adler, P. B. (2016). How to quantify the temporal storage effect using simulations instead of math. Ecology Letters, 19, 1333-1342. https://doi.org/10.1111/ele.12672
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
se
#> Environment-competition covariance and storage-effect components over 200 steps
#>   cov_ec  cor_ec      rbar rbar_perm component   n present
#> A  1.760  0.9796 0.0004817    0.2358   -0.2353 400    TRUE
#> B -1.122 -0.6608 0.3728633    0.1920    0.1809 400   FALSE
# the storage effect of B (the two species are mirror images: scaling factor 1)
se["B", "component"] - se["A", "component"]
#> [1] 0.416144
```
