# Habitat selection and the evolution of dispersal

McPeek, Resetarits & Holt (2024) compared two dispersal strategies in
simple food webs on a grid of patches. With passive dispersal, a fixed
fraction of each population leaves its patch every generation. With
demographic habitat selection, the dispersers settle in another patch
only if their species has a higher fitness there than at home, and
otherwise return. They also let the propensity to disperse of each
species evolve. According to their abstract, both strategies distort
abundances away from those favoured by local conditions, habitat
selection distorts them more, and the propensity to disperse evolves
differently under the two strategies. This article describes how the
engine reproduces their model and reports a test of those three claims,
with criteria fixed before running. The script is
`data-raw/validation_mcpeek2024.R`.

## The model and the engine

The model runs in discrete time. The fitness of a species in a patch
depends on the total abundances there. In the diamond module, a resource
R grows as \exp(c - d R - a\_{11}N_1 - a\_{12}N_2), two consumers N_i as
\exp(b_i a\_{1i} R - m\_{i1} P - f_i), and a predator P as
\exp(n(m\_{11}N_1 + m\_{21}N_2) - x). The patches form a torus of two
types, which differ in c and x. Each species is split into clonal
lineages that differ only in their propensity to disperse, and evolution
is the change in the frequencies of these lineages. Dispersers go to the
8 neighbouring patches (local extent), to every other patch (directed
extent) or to a common pool (passive dispersal only), and survive
dispersal with a fixed probability, also paid by those that return.

Four pieces of the package build this model:

- `trophic_control(basal = "ricker")`, for a basal species whose growth
  falls exponentially with competition; with `step_length = 1` and no
  handling time, the consumers of
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
  grow as in the model;
- a matrix of sites x species in the `mortality` of
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
  for the mortality of the predator that differs between types of patch;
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
directed extent. The runs below therefore start from abundances drawn at
random in each patch.

## The claims of the abstract

We used the diamond with the default parameters of the Java code, on a
grid of 4 x 4 patches with half of each type, with the local and
directed extents and a survival of dispersers of 1 or 0.9, over 20000
generations. The distortion D of a species in a type of patch is the
relative difference between its mean abundance in the metacommunity and
in the same patches without dispersal, over the last 5000 generations,
with a propensity of 0.1 for every species. Three criteria were fixed
before running:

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

After this run we obtained the full text of McPeek et al. (2024), which
shows that our scenarios differed from theirs in design, not only in
detail. Their 16 patches had the same mean parameters, dispersal went to
every other patch at no cost, and in each run one density-independent
parameter (c, f_k or x) varied at random among patches and generations,
with standard deviations of 0.5, 0.1 and 0.025. Their distortion is the
ratio of the abundance of a species with this spatiotemporal variation
to its abundance without it, the abundance inflation that dispersal
produces under fluctuating fitness. Our runs had two types of patch, no
temporal variation and, in half of the scenarios, a cost of dispersal,
and our distortion compared the metacommunity with isolated patches. The
criteria V2a to V2c were therefore built from the abstract alone and do
not test the results of the article. Without temporal variation,
dispersal carries no benefit, which seems to explain why the propensity
fell under both strategies, in agreement with their appendix, where the
propensity favoured under passive dispersal depends on the variance of
fitness. A replication of their design, with criteria fixed before
running, remains to be done.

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
precision, with passive dispersal and with habitat selection. Passive
dispersal distorted abundances strongly, as they reported. In our
scenarios, however, habitat selection distorted abundances less than
passive dispersal, and the propensity to disperse evolved to low values
under both strategies. These results come from a 4 x 4 grid with two
types of patch, the default parameters of the authors’ code and an
environment constant in time, a design that differs from that of their
article, so they do not test its results.

## References

McPeek, M. A., Resetarits, W. J., & Holt, R. D. (2024). The evolution of
passive dispersal versus habitat selection have differing emergent
consequences in metacommunities. *Philosophical Transactions of the
Royal Society B*, 379, 20230126.
<https://doi.org/10.1098/rstb.2023.0126>
