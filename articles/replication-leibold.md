# Replicating Leibold et al. (2019)

Leibold et al. (2019) proposed that neutrality at the regional scale can
emerge from local, niche-based adaptation. In their individual-based
model, two species compete in a landscape of two patch types subject to
patch extinction. Early colonists of empty patches can adapt to local
conditions fast enough to keep out a species that was pre-adapted to
them. Repeated over the landscape, these evolution-mediated priority
effects make both species adapt to both patch types, so that patch type
no longer predicts species composition, while each patch remains
dominated by one species. We asked whether the quantitative-genetic
engine of comdynamite reproduces these results, and where it departs
from them. This article is part of the [nesting
map](https://provetelab.org/comdynamite/articles/nesting-map.md) of the
package, which lists the settings that approximate each published model
and the mechanisms that are missing.

Most of this article was written with a translation of their dispersal
that we later found to be wrong: their N_m = 10 gives about 0.5
immigrants per patch and generation, not 10. The section [Realised
dispersal in their model](#realised-dispersal-in-their-model) describes
the error and shows that, with their demography and dispersal, our
individual-based prototype reproduces their local dominance. The
sections in between test mechanisms at our higher dispersal, and are
kept as a record of what does not explain the departure. The section
[The individual-based engine](#the-individual-based-engine) runs their
model with
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
the function of the package that grew out of that prototype.

## Translation of the model

The script `data-raw/replication_leibold2019.R` follows the parameters
of the main results in Table S2 of their SI Appendix, with the
environment and the traits multiplied by 100:

- a 10 x 10 grid of patches with two patch types (environment 40 or 60),
  placed at random, half each; a Gaussian niche of width 20 and a
  non-genetic phenotypic variance of 4;
- two species, each pre-adapted to one patch type, and every patch
  filled at the start with its pre-adapted species;
- Beverton-Holt growth with r\_{max} = 5 and equal competition within
  and between species (\alpha = 0.01), so that a patch holds about 400
  individuals, as their carrying capacity;
- one step per generation, with about N_m = 1, 10 or 100 dispersing
  offspring per patch and generation (`dispersal = Nm / 400`) and the
  exponential kernel of their model with \rho = 2;
- patch extinction with probability 0.01 per generation, through the
  argument `disturbance` of
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
  added for this replication;
- evolution of the optimum by Lande’s equation with a constant additive
  genetic variance G, drift with N_e / N = 0.5 and founder sampling; G =
  0 is the run without evolution;
- 10 replicates of 10,000 generations for each combination of G and N_m,
  and a control with a single patch type (50) and two identical species
  (their Fig. S2).

The translation of N_m took their definition at face value, as the
number of offspring that disperse per patch and generation. In their
model, however, births depend on density, so that near equilibrium a
patch receives about 20 times fewer immigrants than N_m (see [Realised
dispersal in their model](#realised-dispersal-in-their-model)). Our N_m
= 1 is therefore closer to their main setting than our N_m = 10.

Their model has 10 diploid loci with mutation and no genetic variance at
the start, sexual reproduction, overlapping generations and microsite
variation within patches. None of these is translated. With a constant
G, the speed of adaptation is a parameter rather than an outcome: a
population moves a fraction G / (\sigma^2 + G + V_E) of its distance to
the optimum each generation, which is 5%, 11%, 20%, 33% and 50% for G =
20, 50, 100, 200 and 400. We therefore treat G as an axis of the
comparison. We did not try to match the speed of adaptation of their
model, which depends on mutation and on the build-up of variance.

We recorded, every 100 generations, the proportion of each species in
the metacommunity, the mean genetic optimum of each species in each
patch type, and the difference in mean growth rate between the species
within each patch type, the counterpart of their fitness difference. As
in their variation partitioning, we regressed Hellinger-transformed
composition and the community mean optimum on patch type and on PCNM
spatial variables
([`vegan::varpart()`](https://vegandevs.github.io/vegan/reference/varpart.html)),
with the edge patches left out. We report the adjusted R^2 of patch type
alone, since the pure fraction exceeds 1 when the adjusted R^2 of space
is negative. At generation 5000, patches were classified as dominated
(90% or more of the individuals) by their pre-adapted species, by the
other species (“switched”), or shared. The script
`data-raw/figures_leibold2019.R` makes the figures and the numbers of
this article.

## Regional neutrality

Without evolution, the run stayed in species sorting. Each species had a
growth rate about 2 units higher in its own patch type, patch type
explained 96% of the variation in composition over generations 4000 to
5000 (N_m = 10), and 94% of the patches kept their pre-adapted species.
With G = 20, adaptation was partial: the fitness difference fell to
1.36, and composition still followed patch type (R^2 = 0.94).

With faster adaptation, the results of Leibold et al. (2019) appeared.
With G \geq 100 and N_m = 10, the fitness difference within patch types
fell to about 0.01 in the first 200 generations, both species evolved
optima close to each patch type, and patch type explained 11% or less of
the variation in composition (3.5% with G = 400). The community mean
optimum still followed patch type (R^2 between 0.92 and 0.95), so that
traits, unlike species, remained sorted by environment, as in their Fig.
6C. In runs that kept both species, these values held until generation
10,000 (for example, R^2 of composition 0.025 and of the mean optimum
0.94 over generations 4000 to 5000 with G = 200).

![Difference in mean growth rate between the species within each patch
type, and adjusted R^2 of patch type for composition and for the
community mean optimum, with N_m = 10. Means over the runs that still
had both species; lines end when no run had
them.](leibold_signatures.png)

Difference in mean growth rate between the species within each patch
type, and adjusted R^2 of patch type for composition and for the
community mean optimum, with N_m = 10. Means over the runs that still
had both species; lines end when no run had them.

![Mean genetic optimum of each species in each patch type, with N_m =
10. Notice that with evolution both species evolve to both patch types,
so their lines overlap.](leibold_optima.png)

Mean genetic optimum of each species in each patch type, with N_m = 10.
Notice that with evolution both species evolve to both patch types, so
their lines overlap.

## Local dominance

Evolution-mediated priority effects depended on dispersal, as in their
Fig. 5. Among runs with both species at generation 5000, the share of
switched patches with evolution was 40 to 45% with N_m = 1, and only 6
to 20% of the patches were shared, so most patches were dominated by one
species, half of them by the species that was not pre-adapted.
Interestingly, at this low dispersal even G = 20, which left the species
distinct at N_m = 10, gave 40% of switched patches. With N_m = 10,
shared patches made up 29 to 38% with G of 200 and 400 (only 4 and 2
runs still had both species), and with N_m = 100 nearly all patches were
shared, with and without evolution, so mass effects replaced local
dominance. Local dominance was thus weaker than in their model, in which
local co-occurrence was rare at N_m = 10. We test several explanations
below. As we found later, our N_m = 10 is about 20 times the realised
dispersal of their N_m = 10, and the pattern of our N_m = 1, with many
switched and few shared patches, is the one they reported.

![Classes of occupied patches at generation 5000, in the runs that still
had both species (n of 10 above each bar).](leibold_classes.png)

Classes of occupied patches at generation 5000, in the runs that still
had both species (n of 10 above each bar).

## Regional drift

The main departure from their results is the persistence of the two
species. Without evolution, or with G = 20 at N_m of 10 and 100, both
species persisted in all runs for 10,000 generations. Once regional
neutrality emerged, one species was lost by drift in most runs: with N_m
= 10, in all runs by generation 5000 with G of 50 and 100, and in 8 of
10 by generation 10,000 with G of 200 and 400, after a median of 1550 to
2150 generations. Drift was slowest at N_m = 1 and fastest at N_m = 100.
Leibold et al. (2019) also found that regional neutrality increases
drift in the proportions of the species, which grew with lower
dispersal, higher extinction and smaller metacommunities (their Figs. 3C
and S1), but in our runs drift seems to be faster, and it increased with
dispersal rather than decreasing. We did not extract the proportions of
their Fig. S1, so we cannot say by how much drift differs.

![Runs that still had both species, out of 10, for each G and
N_m.](leibold_persistence.png)

Runs that still had both species, out of 10, for each G and N_m.

The control with a single patch type points to a second difference. With
two identical species and no evolution, both persisted in all 10 runs;
with G = 200, one was lost in 9 runs, after a median of 1300
generations, so evolution accelerated the loss of a species even where
the species are equivalent (see the next section). In their Fig. S2, a
single patch type gave drift through local neutrality both with and
without evolution, and drift was stronger under local than under
regional neutrality; without evolution, our identical species drifted
too slowly to lose one in 10 runs of 10,000 generations (6% of 500 runs
lost one; see below).

![Proportion of species 1 in the metacommunity in each run, with N_m =
10, for two patch types or one, with and without evolution (G =
200).](leibold_drift.png)

Proportion of species 1 in the metacommunity in each run, with N_m = 10,
for two patch types or one, with and without evolution (G = 200).

## Two explanations tested

We first suspected that both departures come from following populations
rather than individuals: comdynamite merges immigrants into the mean of
the resident population before selection, whereas an individual-based
model removes maladapted immigrants one by one. A second possibility,
suggested by the control with a single patch type, is that drift of the
population means and founder sampling move populations away from their
optimum, which creates fitness differences between species that
selection then amplifies. The script `data-raw/mechanism_leibold2019.R`
crossed both factors with the same seeds as above (G of 50 to 400, N_m
of 1, 10 and 100, 10 replicates). Immigrant selection was turned on with
`evolution_control(immigrant_selection = TRUE)`, added for this test,
which lets the immigrants of each source arrive in proportion to the
fitness of their phenotype in the site they reach, so that the
immigrants that join a population are the survivors of this filter.
Drift of the means was turned off with `ne_ratio = Inf`, and a last set
of runs (G = 200, N_m = 10) also turned founder sampling off
(`founder = FALSE`). `data-raw/figures_mechanism_leibold2019.R` makes
the table behind the numbers below.

Immigrant selection did not explain either departure. In runs that kept
both species at generation 5000 (N_m = 10, drift on), 27 to 39% of the
patches were shared with it, against 29 to 38% without it. With N_m = 10
it delayed the loss of a species modestly (median 2300 to 3250
generations, against 1550 to 2150), but with N_m of 1 and 100 the
medians moved in both directions, by up to 850 generations. We therefore
found no evidence that merging immigrants before selection causes the
departures.

Drift explained most of the faster loss. Without drift of the means, the
median time to the loss of a species rose from 1550 to 2150 generations
to 3950 to 6250 generations with N_m = 10, and from 1000 to 4100 to 4400
to 8200 generations with N_m = 100. In the control with a single patch
type and G = 200, both species persisted to generation 5000 in 8 of 10
runs without drift, against 1 of 10 with it. Without drift and without
founder sampling, both species persisted to generation 10,000 in 9 of 10
runs of the control, as without evolution, and to generation 5000 in 9
of 10 runs with two patch types, although a species was still lost by
generation 10,000 in 9 of these 10 runs (median 8500 generations). Thus,
in our model, evolution speeds up regional drift mainly through drift
and founder sampling of the population means, and the drift that remains
under regional neutrality is the one that Leibold et al. (2019)
described. A constant G seems to make this effect larger than in their
model, since drift of the mean has a variance G / N_e per generation
whatever the size of the population, whereas in an individual-based
model a small population also holds less genetic variance.

Neither factor restored local dominance. Without drift and founder
sampling, 62% of the patches were shared at generation 5000 with two
patch types (G = 200, N_m = 10), more than with them.

## Genetic variance that depends on population size

A third explanation for the weak local dominance was the constant G
itself: a few immigrants of the other species found a population that
adapts as fast as the resident, so the resident keeps no evolutionary
head start, whereas in an individual-based model a population founded by
a few individuals holds little genetic variance and adapts slowly. To
test it, we added `mutation_var` to
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).
Each population then carries its own genetic variance, which loses a
fraction 1 / (2 N_e) and gains the mutational variance V_m each
generation, so that it approaches 2 N_e V_m (Lynch & Hill 1986);
founders keep the variance of their sources less 1 / (2k) for k
founders, and gene flow averages the variances of residents and
immigrants. Selection does not act on the variance, so the variance
between the means of residents and immigrants is not added; a first
version that added it let gene flow between patch types inflate the
variance to more than twice its equilibrium. We set V_m = G / 400, so
that a full patch (N_e = 200) has an equilibrium near G, and reran the
factorial design with drift, with and without immigrant selection.

The genetic variance did depend on population size: at generation 10,000
(G = 200, N_m = 1), populations that made up less than 10% of their
patch held a mean variance of 17, against 46 in the others. It did not
restore local dominance, however; it removed it. With N_m = 10 and G
\geq 100, 90 to 99% of the patches were shared at generation 5000, and
even with N_m = 1 the share of shared patches grew with G, from 19 to
57%. At the same time, no species was lost in any of the 260 runs,
including the control with a single patch type, whereas regional
neutrality still emerged: without immigrant selection and with G \geq
100, the fitness difference within patch types was 0.05 or less, and
patch type explained 17% or less of the variation in composition (2% or
less with G \geq 200). Immigrant selection changed little, except with
N_m = 100 and G = 100, where patch type still explained 56% of the
variation in composition.

![Runs with both species at generation 10,000, and shared patches at
generation 5000 in the runs that kept both species, with a constant G
and with a genetic variance that depends on population size (no
immigrant selection).](leibold_variance.png)

Runs with both species at generation 10,000, and shared patches at
generation 5000 in the runs that kept both species, with a constant G
and with a genetic variance that depends on population size (no
immigrant selection).

Taken together, these runs suggest that, in comdynamite, local dominance
and the fast loss of species have the same source. With a constant G,
drift of the population means has a variance of G / N_e per generation,
which creates fitness differences between the species in a patch that
selection then amplifies until one excludes the other; repeated over the
landscape, the same fitness noise drives one species extinct. When the
variance is held by the populations and shrinks in small ones, this
noise is smaller, and two species adapted to the same patch type coexist
locally as neutral competitors, refreshed by immigration. At the
dispersal we used, local dominance in the model of Leibold et al. (2019)
therefore seemed to come from mechanisms that our model does not have;
the last section shows that it comes instead from their lower realised
dispersal. Lottery recruitment into vacated microsites, overlapping
generations and the build-up of variance from new mutations are
candidates, tested in the next section.

## Three missing mechanisms

Their model has three features that the engine lacked: recruitment into
the microsites vacated by mortality, overlapping generations (“one
generation equals 10 iterations of mortality, reproduction, and
dispersal”), and loci that start without standing variation, so that the
genetic variance is built by mutation. We added
`recruitment = "lottery"`, in which adults survive with probability
`1 - mortality`, offspring are produced in proportion to fitness and the
vacant microsites (400 per patch, the carrying capacity) are filled by a
multivariate hypergeometric draw from the offspring present after
dispersal, and `variance_selection = TRUE` in
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
which removes each generation the Bulmer (1971) reduction of the
variance by stabilising selection, G^2/(\sigma^2 + G + V_E). We crossed
three recruitment settings (Beverton-Holt growth, a lottery with
discrete generations, and a lottery with mortality 0.1 per step, so 10
steps per generation) with five genetic settings at N_m = 10: no
evolution, a constant G = 200, mutation and drift from G = 200 (V_m =
0.5), mutation and drift from no variance, and the same with erosion by
selection (`data-raw/mechanisms_leibold2019_recruitment.R`; 10 runs of
10,000 generations each, patch extinction 0.01 per generation). Erosion
is taken as permanent, which holds for asexual reproduction; their
default is sexual, where recombination restores most of it, so this
setting is an upper bound on erosion.

![Classes of occupied patches at generation 5000 for each recruitment
setting (panels) and genetic setting, in the runs that kept both species
(n of 10 above each bar). Notice that recruitment changes little, and
that switched patches appear only with a constant genetic
variance.](mechanisms_leibold_classes.png)

Classes of occupied patches at generation 5000 for each recruitment
setting (panels) and genetic setting, in the runs that kept both species
(n of 10 above each bar). Notice that recruitment changes little, and
that switched patches appear only with a constant genetic variance.

None of the three mechanisms produced local dominance. The recruitment
setting changed little within each genetic setting; the outcome was set
by the genetic variance. With a constant G, one species was lost by
generation 5000 in 8, 10 and 9 of the 10 runs (Beverton-Holt, discrete
lottery, overlapping lottery), and in the three runs that kept both
species 24–30% of the patches were held by the species not preadapted to
them. With mutation and drift from G = 200, the mean variance fell to
49–91 by generation 10,000, both species persisted in all runs, fitness
differences within patch types were 0.02 or less, and 98–100% of the
patches were shared: regional neutrality without local dominance, as
with the size-dependent variance above. Starting from no variance, the
variance reached 73–138 by generation 10,000, but too slowly to adapt
the species to the other patch type: patch type explained about 95% of
the variation in composition at generations 4000–5000, the mean fitness
difference within patch types fell only from 1.95 to 1.54–1.71, and
92–95% of the patches were held by the preadapted species, as without
evolution. Erosion by selection kept the variance near 12 and gave the
same result.

Taken together, lottery recruitment and overlapping generations seem not
to be the source of the local dominance of Leibold et al. (2019), and
building the variance from new mutations moves the outcome towards
species sorting rather than towards local dominance, at least with V_m =
0.5. In comdynamite, switched patches appear only with a constant G,
together with a fast loss of species. The rate of mutation was not
matched to their loci, so a higher V_m could reach the variance needed
for adaptation within the 5000 generations; the sweep below explores it.

## Erosion under sexual reproduction

The erosion above took the Bulmer reduction as permanent, which holds
for clonal inheritance. Their default reproduction is sexual, and under
free recombination the reduction is linkage disequilibrium, which
recombination halves each generation, so that the variance recovers when
selection relaxes (Bulmer 1971). We added
`variance_selection = "sexual"` to
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
in which the genic variance follows mutation and drift and the
disequilibrium d gains half of the Bulmer reduction each generation and
loses half of itself, settling near -G^2/(\sigma^2 + G + V_E). We
repeated the three recruitment settings with mutation and drift from G =
200 and from no variance, V_m = 0.5, at N_m = 10
(`data-raw/bulmer_leibold2019.R`; 10 runs of 10,000 generations each).

Sexual erosion behaved almost like no erosion. All 60 runs kept both
species at generation 5000. From G = 200, the variance at generation
10,000 was 45–78, against 48–91 without erosion and about 12 with clonal
erosion, and the disequilibrium removed only 4–13 of it; 97–100% of the
patches were shared and at most 1.5% were switched. From no variance,
the variance reached 63–112, patch type explained 95–97% of the
variation in composition at generations 4000–5000, and 92–95% of the
patches were held by the preadapted species, as without erosion. The
transient reduction of sexual reproduction therefore seems too small to
change the outcome, and a variance that follows mutation, drift and
selection within the infinitesimal model does not produce the local
dominance of their model. If this mechanism lies in the genetic
architecture, it seems to need loci of large effect, whose variance can
change faster than the infinitesimal model allows; we test this in the
next section.

## Loci of large effect

Their model has 10 diploid loci with two alleles of additive effect,
each copy worth 0.05 of a trait that runs from 0 to 1, no standing
variation at the start, mutation that changes an allele into the other,
and free recombination. We added `loci` to
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md):
each population carries the frequency of one allele at each locus, its
genetic mean and variance follow from them under Hardy-Weinberg
proportions and linkage equilibrium, and selection changes each
frequency by the formula of Wright (1937) with the mean fitness of the
Gaussian growth rate. This formula has two terms: one moves the mean
towards the optimum, as in Lande’s equation, and the other removes
variance near the optimum, pushing loci towards fixation until mutation
balances it (Barton 1986). Drift, gene flow and founders act on the
frequencies. With the trait multiplied by 100, as above, each copy is
worth 5, and a species starts with 4 (at 40) or 6 (at 60) of its 10 loci
fixed for the allele that raises the trait. We crossed the three
recruitment settings with 10 loci at mutation rates of 10^{-4} (their
rate per allele), 10^{-3} and 10^{-2}, and with a single locus worth 10
per copy at 10^{-3}, at N_m = 10 (`data-raw/loci_leibold2019.R`; 10 runs
of 10,000 generations each).

Loci of large effect did not produce local dominance either: at most 4%
of the patches of a run were switched. Both species persisted to
generation 10,000 in all 120 runs, and the recruitment setting changed
little. At their mutation rate, selection near the optimum removed
almost all the variance (G of 1.5–1.8 at generation 10,000), each
species stayed at its own optimum, and 94% of the patches were held by
the preadapted species, as without evolution. With 10^{-3}, G reached
19–20 and the species adapted only partly to the other patch type
(86–90% preadapted). Only with 10^{-2} did mutation outweigh the removal
of variance (G of 107–114), and both species then shared 99% of the
patches, the regional neutrality of their model without its local
dominance. A single locus at 10^{-3} gave stronger sorting (93–95%
preadapted, G of 3–4). Taken together, neither the transient reduction
of sexual reproduction nor a few loci of large effect gave local
dominance in our engine, and at their mutation rate the removal of
variance by stabilising selection seems to prevent the adaptation to the
other patch type that regional neutrality requires.

## Stronger selection

In their model selection acts only on survival: at each time step an
individual survives with probability (1 - d) f, where d = 0.1 and f is a
Gaussian function of the distance between phenotype and environment with
width \omega_e, while the number of offspring of a patch depends only on
its density (Leibold et al. 2019, SI Appendix, Table S2). With the trait
multiplied by 100, \omega_e = 20, and an individual at distance x from
its optimum lives on average 1 / (1 - (1 - d) f(x)) time steps, so its
fitness per generation relative to a perfectly adapted individual is
W(x) = d / (1 - (1 - d) f(x)). This function is narrower than a Gaussian
of width 20. We bracketed it with two niche widths: 6.7, which gives the
same curvature at the optimum (\omega_e \sqrt{d / (1 - d)}), and 11.5,
which gives the same fitness, 0.22, at the optimum of the other patch
type, 20 units away, where a width of 20 gives 0.61. For each width we
repeated the main design with a constant G (0 to 400, N_m of 1, 10 and
100, Beverton-Holt recruitment) and the 10 loci at their mutation rate,
with Beverton-Holt and with lottery recruitment, at the same three
dispersal levels (`data-raw/sigma_leibold2019.R`; 10 runs of 10,000
generations per setting, 480 runs).

Stronger selection did not produce local dominance. With loci, both
species persisted to generation 5000 in all 120 runs, but the removal of
variance became stronger: G at generation 10,000 fell to 0.15–0.20 with
a width of 6.7 and to 0.40–0.66 with 11.5, against 1.5–1.8 with 20. With
N_m of 1 and 10, 98 to 100% of the patches were held by the preadapted
species and at most 1% were switched, so the outcome was species
sorting, as without evolution, whereas with N_m = 100 65 to 80% of the
patches were shared, through mass effects, also as without evolution.
With a constant G, the narrower niches changed little. With N_m = 1 and
G \geq 20, 43 to 52% of the patches were switched, against 40 to 45%
with a width of 20, and with N_m = 10 and G \geq 50 only 1 to 3 of 10
runs kept both species (shared patches 10 to 38% in those runs). Taken
together, stronger selection makes the loci of their model even less
able to adapt to the other patch type, so the difference in selection
strength seems not to explain the local dominance of their model.

## More replicates and parameter sweeps

The scripts in `data-raw/blockB/` reran the main design with 500
replicates per setting and swept patch extinction and the mutational
variance (100 runs per setting; the numbers are in
`data-raw/blockB/README.md`). The seeds of the first 10 replicates are
those above, so they reproduce the numbers of this article exactly.

With 500 replicates, the qualitative results held. With G \geq 50, the
fitness difference within patch types at generation 5000 was 0.01 to
0.07 and patch type explained less than 2% of the variation in
composition, while it explained 70 to 95% of the variation in the
community mean optimum. With N_m = 1, 42 to 45% of the patches were
switched with G \geq 20, and with N_m = 10, 33 to 42% were shared with G
\geq 50, against 29 to 38% in the first 10 runs. The loss of a species
was slightly faster than estimated from 10 replicates: with N_m = 10,
both species persisted to generation 10,000 in 7% and 12% of the runs
with G of 200 and 400 (2 of 10 above), and in 6% of the control with a
single patch type and G = 200. Interestingly, the control without
evolution also lost a species by generation 10,000 in 6% of the 500
runs, so identical species do drift to extinction in our model, only
more slowly than with evolution.

Patch extinction (0 to 0.05 per generation, N_m of 1 to 100) did not
change these conclusions. With G \geq 50, patch type explained at most
7% of the variation in composition at every extinction rate, including
none, and at every dispersal level at which both species persisted. The
fast loss of a species did not depend on extinction either: without it,
both species persisted to generation 10,000 in 11 to 33% of the runs
with N_m = 10 and in none with N_m = 30, and the loss became faster as
extinction increased. Shared patches at N_m = 10 made up 29 to 40%
across extinction rates. With G = 20 and N_m = 1, however, regional
neutrality appeared from p\_{ext} = 0.001 upwards but not without
extinction (R^2 of composition 0.92), so at low dispersal it is patch
extinction that lets slow adaptation erase species sorting, through
recolonisation of empty patches.

The sweep of V_m (0.01 to 1, from no variance, N_m of 1 to 100) answers
the question left open above. With V_m \leq 0.1, the variance built too
slowly, and the runs stayed close to species sorting (R^2 of composition
0.52 to 0.96 at generation 5000). With V_m of 0.5 and 1, regional
neutrality emerged (fitness differences 0.01 to 0.03, R^2 of composition
below 0.01), and no species was lost in any run, but local dominance did
not: 46 to 56% of the patches were shared with N_m = 1, and 80 to 100%
with N_m \geq 3. A variance built faster by mutation therefore gives the
same outcome as the size-dependent variance above, regional neutrality
without local dominance.

## Realised dispersal in their model

All the tests above kept our translation of N_m. Their SI Appendix and
the Java code of their model (Vanoverbeke 2018) show that it overstates
their dispersal. Each adult of a patch j with N_j individuals
contributes 1 - N_j / K to reproduction (nothing when N_j \geq K), and a
patch p receives b \sum_j N_j (1 - N_j / K) P(j \to p) offspring per
time step, with b = 2, K = 400, P(p \to p) = 1 - m and the arrivals from
all other patches summing to m; offspring settle in the empty microsites
of the patch, 600 in all, and selection acts only on survival, (1 - d) f
with d = 0.1. Their N_m is b K m / d, so m = 1.25 \times 10^{-3} for N_m
= 10, but this assumes that every adult contributes 1, which holds only
in an empty patch. Near the equilibrium of about 380 individuals each
adult contributes about 0.05, and a patch receives about 0.5 immigrants
per generation (our calculation), whereas our translation gave 10. The
printed formula for the offspring of a patch in their SI Appendix omits
N_j; the code includes it.

We tested this with an individual-based prototype that follows their
demography: survival (1 - d) f at each step, logistic births as above
with the number of offspring of a patch rounded to an integer, 600
microsites with a microsite environment of standard deviation 2, their
10 diploid loci with mutation 10^{-4} and no standing variation, sexual
reproduction with free recombination, patch extinction 0.01 per
generation, distances on a torus as in their code, and 10 replicates of
10,000 generations (`data-raw/ibm_demography.R`, written from their
description and not from their code). With criteria fixed before
running, local dominance required fewer than 10% of shared patches and
at least 25% of switched patches at generation 5000 with m = 1.25 \times
10^{-3}. Both were met: in the 9 runs that kept both species, 50.5% of
the occupied patches were held by the pre-adapted species, 43.2% were
switched and 6.3% were shared, with similar shares at generation 10,000,
and a patch received 0.58 immigrant recruits per generation. With m =
1.25 \times 10^{-2} (5.8 immigrants per generation), 97.9% of the
patches were held by the pre-adapted species, as in our earlier runs at
high dispersal, and with m = 1.25 \times 10^{-4} half the patches were
switched, but one species was lost in 9 of 10 runs by generation 10,000.

The local dominance of their model therefore seems to come from its low
realised dispersal, under which an empty patch is recolonised by one
founder at a time whose offspring fill it before another species
arrives, rather than from a mechanism that our engines lacked. This run
changed several features at once (births, realised dispersal, the number
of microsites, microsite variation and the torus), so the role of each
is not isolated, although the sweep of m points to dispersal. The same
prototype with lottery recruitment and our higher dispersal, with
selection on fecundity or on survival and with or without their loci,
gave species sorting or shared patches (`data-raw/ibm_validation.R`,
`data-raw/ibm_loci.R` and `data-raw/ibm_survival.R`), as the population
engine did above.

### The population engine at their realised dispersal

We then ran the population engine, with the translation above and a
constant G, at N_m = 0.5, the realised dispersal of their main setting,
and at 0.25 and 1, with 50 replicates of 10,000 generations for each G,
and with immigrants drawn by the default Poisson draw or by the
multinomial draw (`data-raw/leibold_realised_dispersal.R`). Three
criteria were fixed before running, for G \geq 100 at N_m = 0.5 with the
Poisson draw: local dominance as in the prototype (under 10% of shared
and at least 25% of switched patches at generation 5000), persistence of
both species to generation 10,000 in at least 80% of runs, as in the
prototype (9 of 10), and regional neutrality (adjusted R^2 of patch type
under 0.2 for composition and above 0.8 for the community mean optimum
over generations 4000 to 5000).

Local dominance and regional neutrality were reproduced. With G of 100
to 400, 45.5% to 47.2% of the occupied patches were switched and 5.3% to
7.0% shared, patch type explained 0.1% or less of composition and 86% to
91% of the mean optimum. Without evolution, 91.5% of the patches kept
their pre-adapted species. The multinomial draw and N_m = 0.25 gave the
same classes (2.2% to 6.9% shared), and N_m = 1 gave more shared patches
(7.6% to 13.4%).

Regional drift was not. With G of 100 to 400, both species persisted to
generation 10,000 in only 9 to 19 of 50 runs (18% to 38%), against 50 of
50 without evolution, and the multinomial draw and the other dispersal
rates gave a similar range (8 to 23 of 50). The faster regional drift of
the population engine therefore does not come from our translation of
dispersal. One difference that may contribute, which we did not test, is
the size of populations: with a constant G of 100 to 400 the phenotypic
variance lowers growth, and an patch held 228 to 316 individuals on
average at the end (empty patches included), against 360 without
evolution and about 370 adults per occupied patch in the prototype,
where the genetic variance at the end was 1.2 to 5.1.

## The individual-based engine

The prototype became the individual-based engine of the package,
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
which reproduces it seed by seed. We therefore ran their model with the
function of the package, with 30 replicates instead of 10, a control
without evolution and sweeps of dispersal and patch extinction
(`data-raw/ibm_leibold_study.R`). The settings were those of the
prototype:
`individual_control(selection = "survival", inheritance = "sexual", microsites = 600, capacity = 400, birth = 2, mortality = 0.1, microsite_sd = 2)`,
their 10 diploid loci with mutation 10^{-4} through
`evolution_control(loci = ...)`, founders homozygous for the optimum of
their patch type, a 10 \times 10 torus with the kernel \exp(-2d), and
runs of 10,000 generations. The main setting had m = 1.25 \times 10^{-3}
(N_m = 10) and patch extinction 0.01 per generation; the control had no
mutation; the sweeps covered N_m of 1, 3, 30 and 100 and patch
extinction of 0, 0.001 and 0.05 per generation. Five criteria were fixed
before running, on the main setting unless stated: local dominance
(under 10% of shared patches at generation 5000), evolution-mediated
priority effects (at least 25% of switched patches), regional neutrality
(adjusted R^2 of patch type under 0.2 for composition and above 0.8 for
the community mean breeding value over generations 4000 to 5000),
persistence of both species to generation 10,000 in at least 24 of 30
runs, and, in the control, at least 80% of the patches held by the
pre-adapted species. The sweeps were descriptive.

All five criteria were met. In the 28 runs that kept both species at
generation 5000, 50.0% of the occupied patches were held by the
pre-adapted species, 44.0% were switched and 6.0% were shared, and both
species persisted to generation 10,000 in 28 of 30 runs. Patch type
explained 2.3% of composition and 94% of the community mean breeding
value, whereas without evolution the pre-adapted species held 97.6% of
the patches and patch type explained 91% of composition (Figures 1 and
2). A patch received 0.58 immigrant recruits per generation and held 418
individuals on average. The switched share rose over the first 2000
generations and then stayed between 44% and 47% to generation 10,000 (a
post hoc description, not among the criteria).

![Figure 1. Patch classes at generation 5000 in the individual-based
engine, pooled over the runs that keep both species, along the sweeps of
dispersal (left, patch extinction 0.01 per generation) and patch
extinction (right, Nm = 10). A patch is held by its pre-adapted species
or switched when one species has 90% or more of its individuals, and
shared otherwise. Notice that switched patches need both patch
extinction and low dispersal, and that they disappear without evolution.
With patch extinction of 0.05 no run kept both species to generation
5000, so the setting is not shown.](ibm_leibold_classes.png)

Figure 1. Patch classes at generation 5000 in the individual-based
engine, pooled over the runs that keep both species, along the sweeps of
dispersal (left, patch extinction 0.01 per generation) and patch
extinction (right, Nm = 10). A patch is held by its pre-adapted species
or switched when one species has 90% or more of its individuals, and
shared otherwise. Notice that switched patches need both patch
extinction and low dispersal, and that they disappear without evolution.
With patch extinction of 0.05 no run kept both species to generation
5000, so the setting is not shown.

![Figure 2. Adjusted R² of patch type for composition and for the
community mean breeding value over time in the main setting (Nm = 10,
patch extinction 0.01), with and without evolution, as means over the
runs that keep both species. Without evolution the two lines overlap,
because species and trait are the same thing. With evolution patch type
stops predicting composition within about 1000 generations, while it
still predicts the trait.](ibm_leibold_neutrality.png)

Figure 2. Adjusted R² of patch type for composition and for the
community mean breeding value over time in the main setting (Nm = 10,
patch extinction 0.01), with and without evolution, as means over the
runs that keep both species. Without evolution the two lines overlap,
because species and trait are the same thing. With evolution patch type
stops predicting composition within about 1000 generations, while it
still predicts the trait.

The sweeps show where local dominance and persistence hold together
(Figures 1 and 3). With N_m of 30, 12.0% of the patches were shared and
patch type explained 34% of composition, and with N_m of 100 (5.8
immigrants per generation) the pre-adapted species held 98.7% of the
patches, so mass effects restored species sorting. With N_m of 1 and 3,
about half the patches were switched and almost none were shared, but
one species was lost by generation 10,000 in 26 and 18 of 30 runs,
respectively. Without patch extinction no patch was switched, because
priority effects need empty patches to be recolonised, and with an
extinction of 0.001 per generation 24.2% of the patches were switched
and 9.7% shared. With an extinction of 0.05, one species was lost in all
30 runs, at a median of generation 1250. Both species therefore
persisted with local dominance only in a band of intermediate dispersal
and extinction around their main setting.

![Figure 3. Share of the 30 runs that keep both species over time in the
individual-based engine. The runs without evolution and with Nm = 30 or
100 kept both species to generation 10,000 and lie under the line at
100%. Notice that species are lost at low dispersal and at high patch
extinction, where recolonisation by single founders is frequent and the
identity of the species that holds each patch
drifts.](ibm_leibold_persistence.png)

Figure 3. Share of the 30 runs that keep both species over time in the
individual-based engine. The runs without evolution and with Nm = 30 or
100 kept both species to generation 10,000 and lie under the line at
100%. Notice that species are lost at low dispersal and at high patch
extinction, where recolonisation by single founders is frequent and the
identity of the species that holds each patch drifts.

The individual-based engine thus reproduces both results that the
population engine reproduced only in part: local dominance with regional
neutrality, and the persistence of both species. With a constant G, the
population engine kept both species in 18% to 38% of the runs at the
same realised dispersal, against 93% here. The loss of species at low
dispersal and high extinction seems to follow from the same process as
local dominance: when most patches are founded by one colonist, the
species that holds each patch changes by chance, and with few immigrants
nothing returns a species that becomes rare. We did not test which
feature of the population engine makes this regional drift faster,
although its smaller populations at the end (above) are one candidate.

## Summary

The quantitative-genetic engine reproduces the qualitative result of
Leibold et al. (2019): when local adaptation is fast relative to
competitive displacement, both species adapt to both patch types,
fitness differences vanish within patch types, and patch type stops
predicting composition while it still predicts traits. At first it
seemed to depart from their model in two ways: local dominance was
weaker at intermediate and high dispersal, and regional drift removed
one species faster, more so with higher dispersal and with evolution.
Filtering maladapted immigrants before they join a population changed
neither. Drift and founder sampling of the population means explained
most of the faster loss of species. With a genetic variance that depends
on population size, regional neutrality emerged without any loss of
species, but local dominance disappeared at intermediate and high
dispersal. Lottery recruitment into vacated microsites, overlapping
generations and a variance built from new mutations, at low or high
mutation rates and with or without erosion by selection, did not produce
local dominance either, nor did erosion with the transient Bulmer
reduction of sexual reproduction or a few loci of large effect, which at
their mutation rate gave species sorting rather than regional
neutrality, also with the stronger selection per generation implied by
their survival-based fitness. These conclusions held with 500 replicates
per setting and across patch extinction rates from 0 to 0.05.

All these runs, however, used about 20 times the realised dispersal of
their main setting. At their realised dispersal of about 0.5 immigrants
per generation, both an individual-based prototype with their demography
and the population engine with a constant G reproduced their local
dominance, so the weak local dominance was a product of our translation
rather than a missing mechanism. The faster regional drift, by contrast,
remained at their realised dispersal: with G \geq 100, the population
engine lost one species by generation 10,000 in 62% to 82% of the runs.
This departure seems to come from how the population engine represents
genetic variance and drift, not from dispersal. With
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
the individual-based engine of the package, their model reproduced all
three results with criteria fixed before running: 6.0% of shared and
44.0% of switched patches, an adjusted R^2 of patch type of 0.02 for
composition and 0.94 for the community mean breeding value, and both
species to generation 10,000 in 28 of 30 runs. Local dominance and
persistence held together only in a band of intermediate dispersal and
patch extinction around their main setting.

## References

Barton, N. H. (1986). The maintenance of polygenic variation through a
balance between mutation and stabilizing selection. *Genetical
Research*, 47, 209–216. <https://doi.org/10.1017/S0016672300023156>

Bulmer, M. G. (1971). The effect of selection on genetic variability.
*The American Naturalist*, 105, 201–211.
<https://doi.org/10.1086/282718>

Lynch, M., & Hill, W. G. (1986). Phenotypic evolution by neutral
mutation. *Evolution*, 40, 915–935.
<https://doi.org/10.1111/j.1558-5646.1986.tb00561.x>

Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., &
Vanoverbeke, J. (2019). Regional neutrality evolves through local
adaptive niche evolution. *Proceedings of the National Academy of
Sciences*, 116, 2612–2617. <https://doi.org/10.1073/pnas.1808615116>

Vanoverbeke, J. (2018). evolving-metacommunity (Version 1.0.0)
\[Computer software\]. Zenodo. <https://doi.org/10.5281/zenodo.2280982>

Wright, S. (1937). The distribution of gene frequencies in populations.
*Proceedings of the National Academy of Sciences*, 23, 307–320.
<https://doi.org/10.1073/pnas.23.6.307>
