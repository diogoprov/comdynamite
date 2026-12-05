# Plasticity and several traits in the individual-based engine

The individual-based engine,
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
follows every individual, so drift, founder effects and the erosion of
genetic variance arise from the fate of the individuals rather than from
equations for population means. It now takes three settings that the
population engine,
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
already had: an environment that varies in time (`env_time`), phenotypic
plasticity, and several traits with genetic and environmental covariance
matrices. It also takes loci with effects on several traits, so that the
genetic covariance matrix G is built from allele frequencies and erodes
under drift. With these settings the individual-based engine can check
the population engine where its assumptions are weakest: small
populations, strong selection with migration, and genetic matrices that
are not proportional to the phenotypic ones. This article describes the
settings and reports their validation, with criteria fixed before
running (`data-raw/validation_individuals_mv.R`). All data are
simulated.

## The settings

The phenotype of an individual is z = a + b (e - E_0) + \epsilon, with a
its breeding value, b the slope of the reaction norm (`plasticity` of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)),
e the environment, E_0 the mean environment of the sites at the first
step, as in the population engine, and \epsilon an environmental
deviation. `individual_control(plasticity = )` sets which environment
enters:

- `"developmental"` (the default): the environment of the microsite
  (selection on survival) or of the site (selection on fecundity) in the
  step in which the individual settles, kept for life. With overlapping
  generations, the plastic part of a population then follows a change of
  the environment only as old individuals are replaced;
- `"labile"`: the environment of each step, as in the population engine.

The plastic part is not inherited. With `env_time`, survival
probabilities and fecundities follow the environment of each step.

With a list of `traits`, one per axis of the niche, the engine follows
one trait per axis. `genetic_var` and `env_var` are then covariance
matrices G and E, with P = G + E, and fitness is the multivariate
Gaussian of the niche, which also accepts correlated axes
([`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md))
and axes with `sigma = Inf`, which exert no selection. Founders are
drawn from N(0, G) around the optima, and, with sexual inheritance, an
offspring has the mean of its parents plus a segregation deviation from
N(0, G / 2). With `loci`, `effect` may be a matrix of loci x traits.
Founders are then drawn from `frequency`, and G = 2 \sum_l p_l (1 - p_l)
e_l e_l^\top, with p_l the frequency and e_l the effects of locus l,
changes as the frequencies drift.

## Criteria and results

Nine criteria were fixed and committed before running. V0 to V2 are
exact and are also tests of the package; V3 to V8 are statistical, with
tolerances fixed in advance. Unless stated, the life cycle is selection
on fecundity, inheritance is sexual and demes are isolated, so that they
are replicates.

|  | Test | Result | Tolerance |
|----|----|----|----|
| V0 | Defaults (one trait, no `env_time`, no plasticity) against the engine before the change, 8 cases | identical | bit for bit |
| V1 | `env_time` that repeats the environment against no `env_time` | identical | bit for bit |
| V2 | Phenotype without variance against a + b(e - E_0), both kinds of plasticity | identical | bit for bit |
| V3 | Within-deme covariance of breeding values against G, 3 traits, no selection | largest deviation 0.009 | 0.1 |
| V4 | Correlated response, ratio of changes on an unselected and a selected axis against G\_{12}/G\_{11} = 0.5 | 0.493 | 10% |
| V5 | Neutral divergence among demes of 25: shape of B against G; \mathrm{tr}(B) against t\\\mathrm{tr}(G)/N | 0.011; 2.363 against 2.4 | 0.1; 15% |
| V6 | Erosion of G with loci, \mathrm{tr}(G_t)/\mathrm{tr}(G_0) against (1 - 1/2N)^t, t = 50 | N = 10: 0.072 against 0.077; N = 25: 0.359 against 0.364 | 10% |
| V7 | Equilibrium divergence between two sites on two axes against the population engine | +5.8% and +5.6% | 10% |
| V8 | Plastic part after a step change: labile; developmental with overlapping generations | exact; -0.2\\ to +1.6\\ | 10^{-12}; 15% |

All criteria passed. In V6 the shape of G was also kept (largest
deviation 0.005), as expected when drift changes all allele frequencies
alike. The deficit of 6.3% with N = 10 was anticipated in the criteria:
the draw of the founders is one more round of sampling, and against (1 -
1/2N)^{t + 1} the difference is 1.4%. In V8 the labile phenotype changed
in the same step as the environment, whereas the developmental one
followed the replacement of the individuals alive before the change,
within 1.6% of that expectation.

Within demes, the realised covariance of breeding values was 2% to 6%
larger than the genic matrix 2 \sum_l \hat p_l (1 - \hat p_l) e_l
e_l^\top computed from the allele frequencies of the same individuals. A
post hoc analysis
(`data-raw/validation_individuals_realised_g_posthoc.R`), added after
seeing this excess and with its criteria fixed before running, showed
that it is a property of the estimators, not of the engine. Fathers are
drawn among the adults of the mother’s site, the mother included, so
with no selection the 2N gene copies of a locus are independent draws
from the allele frequency of the parents. The realised covariance, with
N - 1 in the denominator, is then unbiased, whereas the genic matrix
from the frequencies of the offspring themselves carries one more round
of sampling and has expectation 1 - 1/2N times the true value, so the
expected ratio is 2N/(2N - 1). With 20 loci and 50,000 to 200,000 demes
of 5 to 100 individuals, the ratio was within 0.05% of 2N/(2N - 1) for
every N (largest deviation 1.1 standard errors), and the same held with
a single locus, where there is no linkage disequilibrium (largest
deviation 1.2 standard errors). A first run with 50 times fewer demes
had failed its tolerance of 1% at N = 10 (+1.6%), a tolerance smaller
than the standard error of that run. The genic matrix of a small deme
therefore underestimates the variance among its individuals by a factor
of 1 - 1/2N, 5% with N = 10.

## A difference between the engines

V7 passed, but the individual-based engine gave a divergence about 6%
larger than the population engine on both axes, with a standard error of
0.6%, so the difference is systematic rather than noise. The population
engine was within 0.3% of the equilibrium d^\* of its own recursion. An
analysis after the run, not part of the validation
(`data-raw/validation_individuals_v7_posthoc.R`), traced the difference
to the way immigrants are selected. The ratio of the divergence to d^\*
on the two axes was:

| Migration m | Individual-based engine | Two-class recursion | Population engine, `immigrant_selection = TRUE` |
|----|----|----|----|
| 0 | 1.007, 0.992 |  |  |
| 0.005 | 1.033, 1.011 | 1.032, 1.020 | 1.059, 1.038 |
| 0.02 | 1.072, 1.044 | 1.061, 1.051 | 1.141, 1.118 |
| 0.05 | 1.050, 1.058 | 1.058, 1.054 | 1.185, 1.173 |
| 0.1 | 1.031, 1.028 | 1.041, 1.039 | 1.212, 1.205 |

The excess vanished without migration. In the individual-based engine,
immigrants reproduce with their own breeding values, and their lower
fitness reduces their fecundity before recombination merges them with
residents, so they are selected as a distinct group. The population
engine, by default, merges immigrants and residents into one mean and
then selects it. A deterministic recursion with two Gaussian classes,
residents and immigrants, each reweighted by its mean fitness and
shifted by its own response before the offspring form one class,
reproduced the excess of the individual-based engine within about one
percentage point. The remaining point agrees with the realised
covariance of breeding values within sites, which exceeds the genic G by
2N/(2N - 1) (previous section). With clonal inheritance, immigrant
lineages keep their identity and the excess rose to 34% and 16% (m =
0.02). Selecting immigrants before mixing in the population engine
overshoots the individual-based engine with sexual inheritance, because
recombination dilutes the immigrant group after one generation. With
moderate migration between divergent sites, the population engine with
its defaults therefore seems to underestimate the equilibrium divergence
by a few percent.

The gap is much larger when the optima of the sites differ by more than
the width of selection. With two sites, one trait, W = \sigma^2 + P = 1
and the optima D = 2 to 4 apart and constant demography (a lottery), the
merged population engine fell 27% to 57% short of the divergence of the
individual-based engine (up to 2.4 times), and with Beverton-Holt
demography the merged mean lowered the fitness of the whole population
of one site, which shrank, received relatively more immigrants and
became a sink adapted to the other site, with a divergence near 0. The
individual-based engine kept both sites full and adapted, because
maladapted immigrants were filtered before they merged.
`immigrant_selection = "two_class"` in
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
keeps residents and immigrants as two classes from gene flow to the next
selection step, each with its own fitness and response, and was
validated against criteria fixed before running
(`data-raw/validation_two_class.R`). With constant demography it matched
the two-class recursion within 0.01% with one trait and within 0.11%
with two traits (the design of V7; tolerance 1%). Against the
individual-based engine, with the population engine also on a lottery,
it was within 2.7% in four cells of K = G/W, m and D (tolerance 5%),
where the merged default was 27% to 100% short. With Beverton-Holt it
kept the smaller population at 0.94 to 0.97 of the larger one, where the
default collapsed one site. In the remaining cell, with weak selection
(K = 0.05, D = 2), reported without a criterion, it fell 20% short of
the individual-based engine. A likely reason, not tested, is that with
weak selection the descendants of immigrants stay distinct for more than
the one generation that two classes keep. For strongly divergent sites,
`"two_class"` is therefore the closer approximation to the
individual-based engine.

## Using the settings

``` r

ls <- landscape_grid(side = 3, disp_scale = 0.5)
ev <- evolution_control(genetic_var = 0.5, env_var = 0.2, plasticity = 0.3)
sim <- simulate_individuals(ls, traits, initial, dispersal = 0.05, n_steps = 200,
                            evolution = ev, env_time = env_time,
                            control = individual_control(plasticity = "developmental"))
```

Here `traits` comes from
[`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md),
`initial` is a matrix of sites x species with whole numbers of
individuals, and `env_time` is a matrix of sites x steps. For several
traits, `traits` is a list with one table per axis, `env` has one column
per axis, `env_time` is a list of matrices, and `genetic_var` and
`env_var` are covariance matrices.
