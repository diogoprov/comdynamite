# Effects of loci that give a genetic covariance matrix

Builds the `effect` of the `loci` of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
for which the founders of
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
carry the additive genetic covariance matrix `G0`. With `n_loci` diploid
loci of two alleles, additive effects \\e_l\\ (one row of the matrix per
locus, one column per trait) and allele 1 at frequency \\p\\ at every
locus, under Hardy-Weinberg proportions and linkage equilibrium the
covariance of the breeding values is \\G = 2 \sum_l p (1 - p) e_l
e_l^T\\. The effects returned give \\G = G_0\\, for any positive
definite `G0`, which need not be proportional to the environmental or to
the phenotypic covariance matrix.

## Usage

``` r
loci_effects_for_G(G0, n_loci, frequency = 0.5)
```

## Arguments

- G0:

  The additive genetic covariance matrix to obtain: a symmetric positive
  definite matrix of traits x traits, or one number greater than 0 for
  one trait.

- n_loci:

  The number of loci, greater than the number of traits.

- frequency:

  The frequency of allele 1 at every locus in the founders, one number
  greater than 0 and smaller than 1; the same value goes in `frequency`
  of `loci`.

## Value

A matrix of `n_loci` x traits with the effect of one copy of allele 1 at
each locus on each trait, with the column names of `G0`, to pass as
`effect` of `loci`. For one trait, the one number that `loci` takes
there, the same effect at every locus:
`sqrt(G0 / (2 * frequency * (1 - frequency) * n_loci))`.

## Details

The matrix of effects is \\Q R\\, with \\R\\ the Cholesky factor of
\\G_0 / (2 p (1 - p))\\ (\\R^T R\\ equal to it; that of \\G_0\\ divided
by \\\sqrt{2 p (1 - p)}\\) and \\Q\\ a matrix of loci x traits with
orthonormal columns that are orthogonal to the vector of ones, so that
\\(Q R)^T Q R = R^T R\\ and the effects on each trait sum to zero. The
columns of \\Q\\ are cosines, \\Q\_{lj} = \sqrt{2 / n} \cos(\pi (l -
1/2) j / n)\\ for locus \\l\\ of \\n\\ and trait \\j\\ (the basis of the
discrete cosine transform), so that every locus has an effect and no
random number is drawn: the same arguments always give the same effects.
There are \\n - 1\\ such columns, hence more loci than traits. Since the
effects sum to zero, a genotype with allele 1 at every locus has the
breeding value of one with allele 0 at every locus, and with
`frequency = 0.5` the mean of the founders is the optimum of the species
whatever the effects.

The covariance is that of the pool from which the founders are drawn; in
a sample of \\N\\ founders it varies around `G0`, and it then changes
with drift, selection, mutation and gene flow.

## See also

[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
for `loci`,
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
for the individuals that carry them,
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md)
for covariance matrices among species.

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
G0 <- matrix(c(1, 0.6, 0.6, 2), 2, dimnames = list(NULL, c("size", "timing")))
effect <- loci_effects_for_G(G0, n_loci = 20)
# the covariance of the breeding values in the founders is G0
2 * 0.5 * (1 - 0.5) * crossprod(effect)
#>        size timing
#> size    1.0    0.6
#> timing  0.6    2.0
colSums(effect)
#>          size        timing 
#>  3.261280e-16 -4.510281e-17 
# as the `effect` of the loci of a simulation of individuals with two traits
evolution <- evolution_control(
  env_var = diag(2),
  loci = list(n = 20, effect = effect, mutation = 1e-4, frequency = 0.5))
ls <- landscape_implicit(4)
sp <- data.frame(optimum = 0, sigma = 5, r_max = 5, row.names = "sp1")
set.seed(1)
sim <- simulate_individuals(
  ls, list(size = sp, timing = sp), matrix(200, 4, 1, dimnames = list(NULL, "sp1")),
  env = data.frame(size = rep(0, 4), timing = rep(0, 4)), n_steps = 1, record_steps = 1,
  evolution = evolution,
  control = individual_control(selection = "fecundity", microsites = 200,
                               snapshots = TRUE))
#> simulate_individuals() implements the method of:
#>   Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., & Vanoverbeke, J. (2019). Regional neutrality evolves through local adaptive niche evolution. Proceedings of the National Academy of Sciences, 116, 2612-2617. https://doi.org/10.1073/pnas.1808615116
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
ind <- sim$individuals[[1]]
cov(ind[ind$site == ind$site[1], c("breeding_value_size", "breeding_value_timing")])
#>                       breeding_value_size breeding_value_timing
#> breeding_value_size             1.2246754             0.8721386
#> breeding_value_timing           0.8721386             2.2186717
```
