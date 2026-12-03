# Habitat selection and the evolution of dispersal

McPeek, Resetarits & Holt (2024) compared two dispersal strategies in
simple food webs on a set of patches. With passive dispersal, a fixed
fraction of each population leaves its patch every generation. With
demographic habitat selection, the dispersers settle in another patch
only if their species has a higher fitness there than at home, and
otherwise return. They also let the propensity to disperse of each
species evolve, in an environment where one density-independent
parameter fluctuates among patches and generations. They found that both
strategies distort abundances away from those of a constant environment,
that habitat selection distorts them more often and more strongly, and
that the propensity to disperse evolves differently under the two
strategies. This article describes how the engine reproduces their model
and reports a replication of their design, with criteria fixed before
running (`data-raw/replication_mcpeek2024.R`), after an earlier test
built from their abstract alone (`data-raw/validation_mcpeek2024.R`).

## The model and the engine

The model runs in discrete time. The fitness of a species in a patch
depends on the total abundances there. In the diamond module, a resource
R grows as \exp(c - d R - a\_{11}N_1 - a\_{12}N_2), two consumers N_i as
\exp(b_i a\_{1i} R - m\_{i1} P - f_i), and a predator P as
\exp(n(m\_{11}N_1 + m\_{21}N_2) - x). In the default of the authors’
code the patches form a torus of two types, which differ in c and x; in
the article all patches share the same mean parameters. Each species is
split into clonal lineages that differ only in their propensity to
disperse, and evolution is the change in the frequencies of these
lineages. Dispersers go to the 8 neighbouring patches (local extent), to
every other patch (directed extent) or to a common pool (passive
dispersal only), and survive dispersal with a fixed probability, also
paid by those that return.

Four pieces of the package build this model:

- `trophic_control(basal = "ricker")`, for a basal species whose growth
  falls exponentially with competition; with `step_length = 1` and no
  handling time, the consumers of
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
  grow as in the model;
- a matrix of sites x species in the `mortality` of
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
  for the mortality of the predator that differs among patches, or a
  function of the time step that returns such a matrix, for a mortality
  that also changes in time;
- `dispersal_rule = "habitat_selection"` and `disperser_survival` in
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
  and
  [`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md);
- [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
  which splits each species into lineages with given propensities and
  expands the inputs of the engine into blocks, so that the lineages of
  a species share its fitness, with a
  [`summary()`](https://rdrr.io/r/base/summary.html) of the propensities
  by species and group of sites.

The model disperses and then regulates, whereas the engine reproduces
and then disperses. The sequence of events is the same, and only the
point of the census differs. Habitat selection works on expected flows,
so it needs `trophic_control(deterministic = TRUE)`.

## Equivalence

We transcribed the dynamics of the authors’ Java code (CC BY 4.0) into
plain R loops, independent of the engine, and compared both in 30 cases:
the modules with one consumer, with one consumer and a predator, and the
diamond; passive dispersal with the three extents and habitat selection
with the local and directed ones; and a survival of dispersers of 1 and
0.9. After 500 generations, the abundances of every patch and lineage
differed by at most 6 \times 10^{-14} in relative value, against a
threshold of 10^{-8} fixed in advance. Where the exact abundance is 0,
the measure was changed to an absolute difference below 10^{-12}, after
a development run and before the full run.

The development run also showed a property of the model. When all
patches start with the same abundances and the environment does not
vary, patches of the same type stay equal, and the strict comparison of
their fitnesses under habitat selection then depends on the order of
floating-point sums. In the transcription, patches of the same type
differed by 10^{-16} after one generation and by 0.1 after four with the
directed extent. The runs of the earlier test therefore started from
abundances drawn at random in each patch.

For the replication, we extended the transcription so that each patch
and generation takes its own parameters, and compared it with the engine
in the diamond with noise in c, f_1 or x and both strategies (criterion
R0, 6 cases with the same draws). After 500 generations the largest
relative difference was 8.4 \times 10^{-14}, against the same threshold
of 10^{-8}.

## Replication of the design of the article

The design follows the article and the defaults of the authors’ code.
Sixteen patches share the same mean parameters (c = 2, d = 0.2, a\_{11}
= 0.5, a\_{12} = 0.45, b_1 = b_2 = 0.1, f_1 = f_2 = 0.2, m\_{11} = 0.32,
m\_{21} = 0.2, n = 0.1, x = 0.05), and dispersers go to every other
patch with equal probability and no cost. Each species has 21 lineages
with propensities from 0 to 1 by 0.05. In each run one parameter is
drawn independently for each patch and generation: c \sim N(2, 0.5), f_k
\sim N(0.2, 0.1) or x \sim N(0.05, 0.025), with f_k and x set to 0.001
below that value, as in the code. The 13 combinations of module
(resource alone, one consumer, one consumer and a predator, the diamond)
and source of variation of their tables were run with each strategy, in
100 replicates of 50000 generations, with paired seeds between
strategies. The draws of a run are made beforehand, so that `r` of
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
and `mortality` of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
are functions of the step.

The abundance of a species is its mean per patch over the last 5000
generations and the replicates; its distortion is the ratio of this
abundance to that of the same module without noise (their Table 2). The
mean propensity is weighted by the abundance of each lineage at the last
generation (their Table 1, where we converted a polymorphism into its
mean and “no selection” into 0.5). Without noise, the engine gave the
abundances without dispersal of the article (for example, in the
diamond, R 5.45, N_1 0.98, N_2 0.93, P 0.23). Four criteria were fixed
and committed before any run:

- R1, the mean propensity is within 0.1 of Table 1 in at least 80% of
  the cells of a strategy;
- R2a, at least 80% of the numeric cells of Table 2 fall in the same
  category, inflated (above 1.02), depressed (below 0.98) or unchanged;
  R2b, at least 80% are within 0.1 of the ratio of the table; R2c, every
  extinction, and every species absent without noise and present with
  it, matches;
- R3, the mean of \|\text{ratio} - 1\| and the number of cells outside
  \[0.98, 1.02\] are larger with habitat selection than with passive
  dispersal.

All criteria passed with both strategies:

| Criterion                 | Passive dispersal    | Habitat selection |
|---------------------------|----------------------|-------------------|
| R1, propensity within 0.1 | 31 of 37 cells (84%) | 39 of 39          |
| R2a, same category        | 35 of 36             | 36 of 36          |
| R2b, ratio within 0.1     | 36 of 36             | 36 of 36          |
| R2c, extinctions          | 3 of 3               | 3 of 3            |

The largest difference between our ratios and those of Table 2 was
0.016. Under passive dispersal, the propensity of the species whose
parameter fluctuates evolved to the values of Table 1 (0.80 to 0.94,
differences of at most 0.003); for the resource with noise in c, 0.94 is
the (n - 1)/n with n = 16 patches that their appendix derives. Under
habitat selection, the largest difference from Table 1 was 0.024. R3
also passed, with values close to those of the article:

| Source | Mean \|ratio - 1\|, passive | Mean \|ratio - 1\|, habitat selection | Cells outside \[0.98, 1.02\], passive | Cells outside \[0.98, 1.02\], habitat selection |
|----|----|----|----|----|
| Engine | 0.102 | 0.308 | 16 | 30 |
| Article | 0.104 | 0.308 | 17 | 30 |

Seven cells disagreed. With passive dispersal, six cells marked as “no
selection” in Table 1 had mean propensities away from 0.5: N_1 in the
diamond with noise in c (0.28) and in x (0.25), N_2 in the diamond with
noise in x (0.38), N_1 in the module with one consumer and a predator
with noise in x (0.34), and R with noise in f in the two modules with a
predator (0.63 and 0.61). The frequencies of the types in these cells
were spread over the whole range, which suggests weak selection rather
than its absence; the article does not report the test behind “no
selection”, so we cannot tell whether these cells would differ from its
own runs. One ratio fell in a different category: N_2 in the diamond
with noise in x, 1.005 against 1.021. Without a criterion, the
frequencies of the types also reproduced most polymorphisms of Table 1
under habitat selection, for example 0.61 at the propensity 0.15 and
0.37 at 1 for R with noise in f in the module with one consumer
(article: 0.60 and 0.40). With noise in c in the module with N_2 and a
predator, however, the means over replicates placed all of the predator
at the propensity 1, whereas the article reports a polymorphism of 0 and
1, although the mean propensity agreed with the table (1.00 against
0.98).

## An earlier test built from the abstract

Before the full text was available, we tested the three claims of the
abstract with criteria built from it. We used the diamond with the
default parameters of the Java code, on a grid of 4 x 4 patches with
half of each type, with the local and directed extents and a survival of
dispersers of 1 or 0.9, over 20000 generations. The distortion D of a
species in a type of patch is the relative difference between its mean
abundance in the metacommunity and in the same patches without
dispersal, over the last 5000 generations, with a propensity of 0.1 for
every species. Three criteria were fixed before running:

- V2a, with passive dispersal, the largest \|D\| exceeds 0.05 in each of
  the four scenarios;
- V2b, the mean \|D\| is larger with habitat selection than with passive
  dispersal in at least three of the four scenarios;
- V2c, with 21 lineages per species (propensities from 0 to 1), the mean
  evolved propensity differs between the strategies by more than 0.1 in
  at least two of the four species, in both extents.

V2a passed. With passive dispersal, the largest \|D\| was between 1.28
and 1.57: the second consumer and the predator went extinct in the
patches of type 1, where they persist in isolation, and the first
consumer more than doubled in both types of patch.

V2b failed, and in the direction opposite to the claim. Habitat
selection distorted abundances much less than passive dispersal in the
four scenarios:

| Extent   | Survival | Mean \|D\|, passive | Mean \|D\|, habitat selection |
|----------|----------|---------------------|-------------------------------|
| local    | 1        | 0.866               | 0.022                         |
| directed | 1        | 0.863               | 0.023                         |
| local    | 0.9      | 0.796               | 0.416                         |
| directed | 0.9      | 0.793               | 0.427                         |

V2c also failed. With passive dispersal, the mean propensity fell to
nearly 0 in the four species. With habitat selection, it stayed at 0.037
in the first consumer and 0.050 in the second, and fell to nearly 0 in
the resource and the predator. The differences between strategies were
therefore smaller than 0.1. The transcription of the Java code, at its
own census, gave the same outcome for the three criteria.

The full text showed that these scenarios differed from those of the
article in design, not only in detail: they had two types of patch, no
temporal variation and, in half of the scenarios, a cost of dispersal,
and their distortion compared the metacommunity with isolated patches.
The criteria V2a to V2c therefore do not test the results of the
article. Without temporal variation, dispersal carries no benefit, which
seems to explain why the propensity fell under both strategies, in
agreement with the appendix of the article, where the propensity
favoured under passive dispersal depends on the variance of fitness. The
replication above tests the design of the article.

## Using the pieces

``` r

lin <- dispersal_lineages(c("R", "N"), propensity = seq(0, 1, by = 0.25),
                          alpha = matrix(c(0.2, 0, 0, 0), 2, 2),
                          attack = matrix(c(0, 0.5, 0, 0), 2, 2))
troph <- trophic_control(lin$attack, efficiency = 0.1, mortality = 0.2, step_length = 1,
                         deterministic = TRUE, basal = "ricker")
```

## Summary

The engine reproduces the model of McPeek et al. (2024) to numerical
precision, with passive dispersal and with habitat selection, in a
constant and in a fluctuating environment. With their design, it
reproduced the evolved propensities of their Table 1 and the abundance
distortions of their Table 2 within the tolerances fixed in advance,
including the larger and more frequent distortions under habitat
selection. The disagreements were six cells of no selection under
passive dispersal, one category of distortion and one polymorphism. An
earlier test with a different design, built from their abstract, did not
test their results.

## References

McPeek, M. A., Resetarits, W. J., & Holt, R. D. (2024). The evolution of
passive dispersal versus habitat selection have differing emergent
consequences in metacommunities. *Philosophical Transactions of the
Royal Society B*, 379, 20230126.
<https://doi.org/10.1098/rstb.2023.0126>
