# Technical appendix: validation and replication

This appendix gives the details behind the article [Validation and
replication of published
models](https://provetelab.org/comdynamite/articles/replication.md).
Each section describes how a published model was translated into the
package, which criteria were fixed before running, what the results were
against each criterion, and where the package departs from the original.
Investigations made after the results are summarised in one paragraph
each, as conclusions only, and are identified as post hoc. The original
articles, with every intermediate test, are kept in the repository under
[`dev/replications/`](https://github.com/diogoprov/comdynamite/tree/main/dev/replications),
and all scripts are in
[`data-raw/`](https://github.com/diogoprov/comdynamite/tree/main/data-raw).

## Thompson et al. (2020)

The quantitative-genetic engine was written from the published equations
of Thompson et al. (2020): Beverton-Holt growth with Lotka-Volterra
competition, a Gaussian niche on one environmental variable that varies
in space and time, binomial emigration with an exponential dispersal
kernel, and stochastic extirpation of populations. Their model is
therefore a special case of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
without evolution, and no translation was needed. No criteria were
registered for this validation. We checked the engine instead in three
ways: (i) against analytical results; (ii) against mcomsimr, the R
implementation by the same authors; and (iii) against the patterns in
the article.

For the first check, `tests/testthat/test-analytic.R` compares
simulations with results derived by hand: single-species and
multispecies equilibria, competitive exclusion, source-sink dynamics,
flow through the dispersal kernel, and the survival of isolated
populations under extirpation. For the second, `validation_mcomsimr.R`
gives both implementations the same environment, traits, competition,
and dispersal, with 25 sites, 12 species, and 200 replicates in each of
32 scenarios, and compares the distributions of five statistics. None of
the 160 comparisons was significant (Kolmogorov-Smirnov tests, false
discovery rate of 5%). Without extirpation, mean differences in alpha,
gamma, and total abundance stayed below 1%. With extirpation, the
largest difference was 8%, in alpha on a grid with dispersal of 0.001.
`validation_mcomsimr_time.R` repeats the comparison with an environment
that changes in space and time, from
[`env_space_time()`](https://provetelab.org/comdynamite/reference/env_space_time.md),
and again none of the 160 comparisons was significant.

The largest difference from mcomsimr seems to come from the immigration
step. comdynamite draws immigrants from a Poisson distribution, as does
the authors’ Julia code, so that a few emigrants may produce no
immigrant, whereas mcomsimr conserves dispersers. In the scenario with
the largest difference, alpha was 1.75 with Poisson immigrants, 1.85
with multinomial immigrants, and 1.85 in mcomsimr (600 runs each,
standard error 0.015). The Poisson draw mattered more with an
environment that changes in time: at dispersal of 0.001 on the grid,
alpha was 16% lower than in mcomsimr without extirpation and 26% lower
with it, and with `immigration = "multinomial"` these differences fell
to 6% or less, of either sign. The Poisson draw remains the default,
since it is what the authors’ code does, but
`immigration = "multinomial"` is the better choice for low dispersal,
for an environment that changes in time, and for studies of long-term
persistence.

The third check showed that the article and the code archived with it
([Meta_com_framework v1.0](https://doi.org/10.5281/zenodo.3708350))
differ in several points. We list them here because they change results,
and anyone reimplementing the model from the text alone will not
reproduce the figures. We cannot tell whether this is exactly the code
that produced every figure, but the values in their Figure 3 agree with
the code in the first row of the table.

| Item | Article | Archived code |
|----|----|----|
| Spatial and temporal beta | gamma - alpha, Table 1 | gamma / alpha |
| Empty patches and time points | Not mentioned | Left out of alpha and gamma |
| Environment | Between 0 and 1, mean and variance of 0.5 | Field rescaled, then converted to ranks over all patches and steps, so it is uniform on \[0, 1\] |
| Lowest dispersal | 0.0001 in the text, 0.00001 on the axes of Figures 3 and 4 | 0.00001 |
| Seeding | Every 10 steps up to step 100 | Every 20 steps up to step 100 |
| Emigrants | Binomial | Poisson |
| Sampling | Every 20 steps after step 1000 | Every 22 steps, from about step 1040 |
| Replicate landscapes | 30 in the text, 15 in the captions of Figures S1 and S2 | The scripts loop over 15 |
| Competition-colonisation: immigrants | Not mentioned | Halved in this scenario only |
| Competition-colonisation: dominants | Dominant effects from U(1, 1.5) | The same, but only on species later in the order, so dominants form a hierarchy |

The conversion to ranks matters most. Without it, the standard deviation
of the environment among sites was 0.11, against 0.29 with ranks, which
made niches effectively broader, and the peak of spatial beta at
intermediate niche breadths under stabilising competition did not
appear. As of November 2026 we found no report of these differences in
the issue trackers of either repository, no correction registered for
the article in Crossref, and nothing in a web search. This does not show
that nobody has noticed them.

`validation_thompson.R` follows the archived code, with 100 patches, 50
species, 15 dispersal rates, 30 landscapes, three types of competition,
and 6 of the 13 niche breadths. One difference remains: emigrants are
binomial, as in the article. Their hypotheses H1, H2, H3, H5, and H6
appear. H4 states that spatial and temporal beta are promoted by narrow
niches or strong competition. The part on competition holds: at the
lowest dispersal and a niche breadth of 0.5, spatial beta is 37.9 with
equal competition, 21.2 with mixed competition, and 9.3 with stabilising
competition. The part on niches depends on the scenario. Under
stabilising competition, spatial beta peaks at a niche breadth of 0.215
(11.1, against 6.9 at 10). Under equal competition and low dispersal,
beta increases with niche breadth (13.8, 37.9, and 42.7 at 0.215, 0.5,
and 10), because drift fixes a different species in each patch. Figure 4
of the article shows the same pattern, so the difference lies between
that figure and the wording of H4. The competition-colonisation
scenario, in `validation_thompson_cc.R`, agrees with their Figure 3g and
h by eye.

![Median spatial and temporal beta across dispersal, niche breadth, and
competition. Blank cells are combinations in which species persisted in
fewer than 10 of 30 landscapes. Notice that spatial beta is highest at
low dispersal under equal competition with broad niches, whereas under
stabilising competition it peaks at a niche breadth of
0.215.](thompson_beta.png)

Median spatial and temporal beta across dispersal, niche breadth, and
competition. Blank cells are combinations in which species persisted in
fewer than 10 of 30 landscapes. Notice that spatial beta is highest at
low dispersal under equal competition with broad niches, whereas under
stabilising competition it peaks at a niche breadth of 0.215.

Scripts: `validation_mcomsimr.R`, `validation_mcomsimr_time.R`,
`validation_thompson.R`, and `validation_thompson_cc.R`.

## Hajian-Forooshani & Chase (2026)

Hajian-Forooshani & Chase (2026) added a single pulse disturbance to the
model of Thompson et al. (2020): for 100 time steps, the environment of
a random set of patches falls below the optima of all species, and then
returns to its previous value. Disturbance thus acts on growth rates
through the niche, not by removing individuals. Their central result is
that dispersal sets the direction of the change in beta diversity, which
increases in dispersal-limited metacommunities (differentiation) and
decreases with a dispersal surplus (homogenisation). Their model is a
special case of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
and the replication needed no change to the engine, only
[`env_pulse()`](https://provetelab.org/comdynamite/reference/env_pulse.md)
to write the pulse.

The script `replication_hajian2026.R` follows the code archived with the
article (Figshare, <doi:10.6084/m9.figshare.30620603.v1>), which fills
in parameters that the text does not give. The landscape has 100 patches
on a 10 × 10 grid wrapped as a torus, with the dispersal kernel
\exp(-0.1\\d), and the environment of each patch is drawn from U(0.5, 1)
without spatial autocorrelation. The 30 species have optima drawn from
U(0.5, 1), r\_{max} = 5, and a niche breadth n shared by all species;
since their code computes growth as r\_{max}\exp(-((z - e)/(2n))^2),
\sigma = \sqrt{2}\\n in
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md).
At step 500, a random 1 or 5% to 100% of patches are set to an
environment of 0.1 for steps 500 to 600. The landscape is closed, with
no seeding after the start and no extirpation, so regional richness can
only fall. Changes are log ratios relative to step 499, and \Delta\beta
= \Delta\gamma - \Delta\alpha. We ran 100 replicates for each
combination of niche breadth (0.2, 0.25, 0.3, 0.4), dispersal (10^{-5},
10^{-4}, 10^{-3}), and extent (21 values). Two differences from their
implementation remain. Their code pools all emigrants of a species over
the landscape, whereas `immigration = "multinomial"` distributes the
emigrants of each patch among the other patches; the kernel is nearly
flat, so the difference should be small. The text also calls n the
standard deviation of the niche and gives the disturbed environment only
as below 0.5, and we followed the code in both.

No criteria were registered. Because their simulations are archived with
the code, the replication was compared with them setting by setting
(`compare_hajian2026.R`), over the 2268 combinations of niche breadth,
dispersal, extent, and step shared with our runs. The mean changes
agreed closely. The correlations between their means and ours were 0.999
for \Delta\alpha and 0.998 for \Delta\gamma and \Delta\beta, the mean
absolute differences were 0.008, 0.011, and 0.014, without bias (mean
differences below 0.001), and 94%, 96%, and 95% of the differences lay
within their 95% confidence interval, as expected if both
implementations sample the same model.

![Mean changes from step 499 in comdynamite against those of the
simulations archived by Hajian-Forooshani & Chase (2026), for the 2268
combinations of niche breadth (0.2, 0.25, 0.3, 0.4), dispersal, extent,
and step (601 to 1000) that both share. Grey line: identity. Notice that
the points of the three changes fall along the identity
line.](hajian_comparison.png)

Mean changes from step 499 in comdynamite against those of the
simulations archived by Hajian-Forooshani & Chase (2026), for the 2268
combinations of niche breadth (0.2, 0.25, 0.3, 0.4), dispersal, extent,
and step (601 to 1000) that both share. Grey line: identity. Notice that
the points of the three changes fall along the identity line.

The replication also reproduced their three figures qualitatively. With
n = 0.25, 100 steps after the end of the pulse, beta diversity increased
at every extent in dispersal-limited metacommunities (d = 10^{-5}), from
\Delta\beta = 0.007 with one disturbed patch to 0.60 with 80% of the
landscape disturbed. With a dispersal surplus (d = 10^{-3}), it
decreased at every extent, from -0.07 to -0.88 with the whole landscape
disturbed. At intermediate dispersal (d = 10^{-4}), the direction
depended on the extent, as in the article. Over the recovery phase
(their Fig. 3), niche breadth changed the outcome at intermediate
dispersal: at step 700, with half of the landscape disturbed, beta
diversity increased with narrow niches (n = 0.2, \Delta\beta = 0.18),
less with intermediate ones (0.07 for n = 0.3), and not with broad ones
(-0.01 for n = 0.4). The split of regional extinctions into those during
and after the pulse (their Fig. 4) also agreed with their simulations.

![Changes in local (\Delta\alpha) and regional (\Delta\gamma) richness
and in beta diversity (\Delta\beta) between step 499 and step 700,
against the percentage of the landscape disturbed, for niche breadth n =
0.25. Means and 95% confidence intervals of 100 replicates. Dashed
lines: the same changes in metacommunities without disturbance. Notice
that with intermediate and high dispersal the undisturbed
metacommunities also homogenise.](hajian_fig2.png)

Changes in local (\Delta\alpha) and regional (\Delta\gamma) richness and
in beta diversity (\Delta\beta) between step 499 and step 700, against
the percentage of the landscape disturbed, for niche breadth n = 0.25.
Means and 95% confidence intervals of 100 replicates. Dashed lines: the
same changes in metacommunities without disturbance. Notice that with
intermediate and high dispersal the undisturbed metacommunities also
homogenise.

The main departure is not in the results, but in what they mean. The
smallest extent in the article is one patch of 100, so it has no control
without disturbance. We added one (100 replicates per setting), and it
shows that the metacommunities are not at equilibrium at step 499 when
dispersal is intermediate or high. Without any disturbance, regional
richness kept falling through competitive exclusion while local richness
did not, so that beta diversity decreased by itself: with n = 0.25,
\Delta\beta = -0.05 at step 700 and -0.12 at step 1000 with d = 10^{-4},
and -0.07 and -0.14 with d = 10^{-3}. Relative to this control, at
intermediate dispersal the disturbance increases beta diversity at every
extent from one patch to 95% of the landscape (by 0.009 to 0.26), and
decreases it only when the whole landscape is disturbed (-0.27). The
homogenisation at small extents is therefore background, and so are most
of the regional extinctions after the pulse. Conversely, the
differentiation under dispersal limitation, the losses during the pulse,
and the homogenisation and extinctions after extensive disturbance with
a dispersal surplus are effects of the disturbance itself. The archived
simulations have no control, but they match ours so closely that the
same background decline is very likely present in them.

Two further sets of runs, in `data-raw/blockB/`, were made after these
results. With 500 replicates per setting, the pattern and the
conclusions about the control held, and the extent without change at
intermediate dispersal was 15% rather than 15 to 20%. A sweep of the
duration (10 to 400 steps) and severity of the pulse showed that
dispersal sets the direction of the change whatever the pulse, except at
intermediate dispersal, where short and severe pulses increased beta
diversity and long and mild ones decreased it. This seems to follow from
the background decline, which a long pulse leaves more time to
accumulate before the measurement.

Scripts: `replication_hajian2026.R`, `compare_hajian2026.R`,
`figures_hajian2026.R`, and `data-raw/blockB/`.

## Urban & De Meester (2009)

Urban & De Meester (2009) proposed that local adaptation can strengthen
priority effects. In their individual-based model, two initially
equivalent species start in two source patches and colonise a third,
vacant patch whose environment differs from that of the sources. The
first species to arrive adapts to the new patch and then keeps the later
species out, a process they called community monopolization. When
dispersal is high, gene flow from the sources prevents adaptation, and
the outcome turns on dispersal instead. Their model follows individuals
with 20 haploid loci, clonal inheritance, lottery recruitment into 1000
microsites per patch, and a baseline mortality of 0.1 per time step.

We translated the model twice. With the quantitative-genetic engine
(`replication_urban2009.R`), three sites have environment 40, 40, and
60, a Gaussian niche with \sigma = 35.4, and Beverton-Holt growth with
r\_{max} = 5, so that a site holds about 1000 individuals. One step is a
generation, taken as 10 of their time steps, the new site is opened to
each species at its introduction time through `pool_from`, and each
population holds a genetic variance with mutation and drift
(`mutation_var`, Lynch & Hill 1986). None of their loci, lottery
recruitment, overlapping generations, or microsite variation is
translated. With the individual-based engine (`ibm_urban.R` and
`ibm_urban_study.R`),
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
follows their demography directly: three sites of 1000 microsites,
survival (1 - 0.1)\exp(-((z - e)/50)^2) each time step on the scale of
the package, 0.5 offspring per adult and time step, empty microsites
filled up to the size of the pool, 20 haploid loci copied clonally with
a mutation rate of 10^{-4} per allele, and standing variation drawn with
an allele frequency of 0.4. The realised immigration agreed with their
model: 26.0 immigrant recruits per source and generation (25.6
expected).

For the individual-based engine, the design, seven hypotheses, and their
thresholds were committed before the runs: 50 runs per cell for the
colonisation delay, 20 per cell of the 11 \times 11 dispersal grid, and
40 runs of 20,000 steps for the gene flow into the sources. The runs
with the quantitative-genetic engine had no criteria fixed in advance.

Five of the seven hypotheses were supported. A species that evolved, by
mutation or from standing variation, against one that did not held 97%
of the new site whatever the order of arrival, even arriving 50 steps
late (H-U1). When both species evolved, the first arrival held most of
the site, and more so with standing variation than with mutation (H-U4).
With standing variation it held 77.8% of the site at a lead of 10 steps,
17.2 percentage points above the runs without evolution (H-U3). With
mutation it held 74.7%, which falls short of the threshold of 75% and of
the difference of 15 points (14.1) fixed for H-U2. With a lead of 20
steps or more, the first arrival held 87 to 98% of the site in both
genetic settings, against 51 to 61% without evolution, which is the
strong order-of-arrival effect of their Fig. 2.

![Mean share of the new site held by species 1 against the delay between
the introductions, over 50 runs, with the individual-based engine.
Notice that when both species evolve the first arrival keeps the site
once its lead reaches 20 time steps, while without evolution the order
of arrival matters little.](ibm_urban_delay.png)

Mean share of the new site held by species 1 against the delay between
the introductions, over 50 runs, with the individual-based engine.
Notice that when both species evolve the first arrival keeps the site
once its lead reaches 20 time steps, while without evolution the order
of arrival matters little.

The dispersal grid reproduced both regions of their Fig. 4. Over the
cells off the diagonal in which both rates were 0.05 or lower, the
better disperser held on average 0.39 more of the site than the poorer
one (H-U5, the monopolization region), and over the cells in which the
better disperser had 0.2 or more and the poorer 0.05 or less, it held
0.33 less (H-U6, the region of gene-flow-induced maladaptation).

![Relative dominance of species 1 in the new site after 5000 time steps
over the grid of dispersal rates, mean of 20 runs, when both species
evolve by mutation. Notice the region where the better disperser wins at
low rates and the loss of the species that disperses at
0.5.](ibm_urban_dispersal.png)

Relative dominance of species 1 in the new site after 5000 time steps
over the grid of dispersal rates, mean of 20 runs, when both species
evolve by mutation. Notice the region where the better disperser wins at
low rates and the loss of the species that disperses at 0.5.

The loss of the source at high dispersal (their Fig. 3) was not
reproduced (H-U7). At step 20,200 the winner of the new site held less
than half of its own source in 60% of the runs at a dispersal of 0.01,
45% at 0.05, and 48% at 0.10, so the loss was, if anything, more
frequent at low dispersal. The following interpretation was made after
the results and is post hoc. By step 2000 the two sources were mixed
close to half and half at every rate. Both sources have the same
environment, in which the two species are equivalent, so their
composition seems to be set by ecological drift rather than by gene flow
from the new site. The shortfall of H-U2 may also owe part of its size
to noise in the runs without evolution, with 50 runs whose outcome is
nearly all or nothing. Neither interpretation changes the verdicts
above.

The quantitative-genetic engine reproduced two of their results: a
species that evolves by mutation wins a new site against one that does
not, whatever the order of arrival (88% of the final abundance when it
arrived 10 generations late), and evolution in both species makes the
new site more often dominated by a single species (more than 90% of the
site in 34% of the runs, against 10% without evolution). It departed
from their model in three ways. With mutation, the first arrival was not
more likely to win than without evolution. With standing variation, the
priority effect was reversed, which seems to come from the variance load
of `mutation_var`, since selection does not erode that variance. Over
the dispersal grid, evolution made the poorer disperser win, and no
region favoured the better disperser. Gene flow from the new site also
replaced a source population, but at low rather than high dispersal.

Three mechanisms missing from that engine were then added as options and
crossed (`mechanisms_urban2009.R`): lottery recruitment
(`recruitment = "lottery"`), overlapping generations (`mortality < 1`),
and the erosion of the variance by selection (`variance_selection`,
after Bulmer 1971). Erosion by selection restored the priority effect of
standing variation, and overlapping generations restored the advantage
of the better disperser when both species evolve; lottery recruitment
alone changed nothing. The weak priority effect with mutation and the
loss of the source at low rather than high dispersal remained
unexplained. These results held with 500 replicates per setting
(`data-raw/blockB/`), and a sweep showed that the reversal with standing
variation appears only when the new site differs from the sources by 10
to 20 units. Taken together, the differences between the two engines
seem to come from how the quantitative-genetic engine represents their
demography and genetics, not from its translation of dispersal into full
sites.

Scripts: `replication_urban2009.R`, `mechanisms_urban2009.R`,
`ibm_urban.R`, `ibm_urban_study.R`, `figures_urban2009.R`,
`figures_ibm_urban.R`, and `data-raw/blockB/`.

## Leibold et al. (2019)

Leibold et al. (2019) proposed that neutrality at the regional scale can
emerge from local, niche-based adaptation. In their individual-based
model, two species compete in a landscape of two patch types subject to
patch extinction. Early colonists of empty patches can adapt to local
conditions fast enough to keep out a species that was pre-adapted to
them. Repeated over the landscape, these evolution-mediated priority
effects make both species adapt to both patch types, so that patch type
no longer predicts species composition, while each patch remains
dominated by one species. Their model has 10 diploid loci with mutation
and no genetic variance at the start, sexual reproduction, overlapping
generations, and microsite variation within patches.

The first translation used the quantitative-genetic engine
(`replication_leibold2019.R`), following Table S2 of their SI Appendix:
a 10 x 10 grid with two patch types (environment 40 or 60) placed at
random, a Gaussian niche of width 20, two species each pre-adapted to
one patch type, Beverton-Holt growth with r\_{max} = 5, so that a patch
holds about 400 individuals, patch extinction with probability 0.01 per
generation (`disturbance`), and evolution of the optimum by Lande’s
equation with a constant additive genetic variance G. None of their
loci, sexual reproduction, or overlapping generations was translated, so
G is an axis of the comparison: the speed of adaptation is a parameter
rather than an outcome. Dispersal was set as N_m = 1, 10, or 100
dispersing offspring per patch and generation, taking their definition
at face value. This was wrong. In their model births depend on density,
so that near equilibrium a patch receives about 20 times fewer
immigrants than N_m: their N_m = 10 gives about 0.5 immigrants per patch
and generation (our calculation), not 10. Their SI Appendix and the Java
code of their model (Vanoverbeke 2018) show it, and the printed formula
for the offspring of a patch in their SI Appendix omits N_j, which the
code includes.

At the dispersal we first used, the quantitative-genetic engine
reproduced their main result. With G \geq 100 and N_m = 10, the fitness
difference within patch types fell to about 0.01 in the first 200
generations, both species evolved optima close to each patch type, and
patch type explained 11% or less of the variation in composition (3.5%
with G = 400), while the community mean optimum still followed patch
type (R^2 between 0.92 and 0.95). Traits, unlike species, remained
sorted by environment, as in their Fig. 6C. Two departures appeared.
Local dominance was weaker than in their model: with N_m = 10, shared
patches made up 29 to 38% with G of 200 and 400, whereas in their model
local co-occurrence was rare. Regional drift was also faster: once
regional neutrality emerged, one species was lost in most runs, with N_m
= 10 in all runs by generation 5000 with G of 50 and 100, and in 8 of 10
by generation 10,000 with G of 200 and 400.

A long chain of post hoc tests, all at that higher dispersal, looked for
a mechanism missing from the engine. Filtering maladapted immigrants
before they join a population (`immigrant_selection`) changed neither
departure. Drift and founder sampling of the population means explained
most of the faster loss of species. With a genetic variance that depends
on population size (`mutation_var`, Lynch & Hill 1986), regional
neutrality emerged without any loss of species in 260 runs, but local
dominance disappeared. Lottery recruitment into vacated microsites,
overlapping generations, and a variance built from new mutations did not
produce local dominance either, with or without erosion of the variance
by selection (Bulmer 1971), in its clonal or its sexual form. Nor did
loci of large effect with selection after Wright (1937) and Barton
(1986), which at their mutation rate gave species sorting rather than
regional neutrality, also with the stronger selection per generation
implied by their survival-based fitness. These conclusions held with 500
replicates per setting and across patch extinction rates from 0 to 0.05.
In the quantitative-genetic engine, the outcome seems to be set by the
regime of genetic variance rather than by recruitment: a constant
variance led to the loss of one species, a variance maintained by
mutation to shared patches, and a variance built from zero to species
sorting.

The departure in local dominance seems to come from our translation
instead. An individual-based prototype that follows their demography
(`ibm_demography.R`, written from their description and not from their
code) was run with criteria fixed before running: local dominance
required fewer than 10% of shared patches and at least 25% of switched
patches at generation 5000 with m = 1.25 \times 10^{-3}. Both were met:
in the 9 runs that kept both species, 50.5% of the occupied patches were
held by the pre-adapted species, 43.2% were switched, and 6.3% were
shared, and a patch received 0.58 immigrant recruits per generation. The
local dominance of their model therefore seems to come from its low
realised dispersal, under which an empty patch is recolonised by one
founder at a time whose offspring fill it before another species
arrives. This run changed several features at once, so the role of each
is not isolated, although the sweep of m points to dispersal.

We then ran the quantitative-genetic engine with a constant G at N_m =
0.5, the realised dispersal of their main setting, with 50 replicates of
10,000 generations (`leibold_realised_dispersal.R`). Three criteria were
fixed before running, for G \geq 100: local dominance as in the
prototype, persistence of both species to generation 10,000 in at least
80% of runs, and regional neutrality (adjusted R^2 of patch type under
0.2 for composition and above 0.8 for the community mean optimum over
generations 4000 to 5000). Local dominance and regional neutrality were
reproduced: 45.5% to 47.2% of the occupied patches were switched and
5.3% to 7.0% shared, and patch type explained 0.1% or less of
composition and 86% to 91% of the mean optimum. Regional drift was not:
both species persisted to generation 10,000 in only 9 to 19 of 50 runs
(18% to 38%), against 50 of 50 without evolution. The faster regional
drift of this engine therefore does not come from our translation of
dispersal. One difference that may contribute, which we did not test, is
the size of populations, since with a constant G of 100 to 400 the
phenotypic variance lowers growth.

The prototype became the individual-based engine of the package,
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
which reproduces it seed by seed. We ran their model with it
(`ibm_leibold_study.R`), with 30 replicates, a control without
evolution, and sweeps of dispersal and patch extinction: their 10
diploid loci with mutation 10^{-4}, sexual inheritance, selection on
survival, 600 microsites with a capacity of 400, a 10 \times 10 torus
with the kernel \exp(-2d), and runs of 10,000 generations. The main
setting had m = 1.25 \times 10^{-3} (N_m = 10) and patch extinction 0.01
per generation. Five criteria were fixed before running: (i) local
dominance (under 10% of shared patches at generation 5000); (ii)
evolution-mediated priority effects (at least 25% of switched patches);
(iii) regional neutrality (adjusted R^2 of patch type under 0.2 for
composition and above 0.8 for the community mean breeding value over
generations 4000 to 5000); (iv) persistence of both species to
generation 10,000 in at least 24 of 30 runs; and (v) in the control, at
least 80% of the patches held by the pre-adapted species. The sweeps
were descriptive.

All five criteria were met. In the 28 runs that kept both species at
generation 5000, 50.0% of the occupied patches were held by the
pre-adapted species, 44.0% were switched, and 6.0% were shared, and both
species persisted to generation 10,000 in 28 of 30 runs. Patch type
explained 2.3% of composition and 94% of the community mean breeding
value, whereas without evolution the pre-adapted species held 97.6% of
the patches and patch type explained 91% of composition.

![Patch classes at generation 5000 in the individual-based engine,
pooled over the runs that keep both species, along the sweeps of
dispersal (left, patch extinction 0.01 per generation) and patch
extinction (right, Nm = 10). A patch is held by its pre-adapted species
or switched when one species has 90% or more of its individuals, and
shared otherwise. Notice that switched patches need both patch
extinction and low dispersal, and that they disappear without evolution.
With patch extinction of 0.05 no run kept both species to generation
5000, so the setting is not shown.](ibm_leibold_classes.png)

Patch classes at generation 5000 in the individual-based engine, pooled
over the runs that keep both species, along the sweeps of dispersal
(left, patch extinction 0.01 per generation) and patch extinction
(right, Nm = 10). A patch is held by its pre-adapted species or switched
when one species has 90% or more of its individuals, and shared
otherwise. Notice that switched patches need both patch extinction and
low dispersal, and that they disappear without evolution. With patch
extinction of 0.05 no run kept both species to generation 5000, so the
setting is not shown.

![Adjusted R² of patch type for composition and for the community mean
breeding value over time in the main setting (Nm = 10, patch extinction
0.01), with and without evolution, as means over the runs that keep both
species. Without evolution the two lines overlap, because species and
trait are the same thing. Notice that with evolution patch type stops
predicting composition within about 1000 generations, while it still
predicts the trait.](ibm_leibold_neutrality.png)

Adjusted R² of patch type for composition and for the community mean
breeding value over time in the main setting (Nm = 10, patch extinction
0.01), with and without evolution, as means over the runs that keep both
species. Without evolution the two lines overlap, because species and
trait are the same thing. Notice that with evolution patch type stops
predicting composition within about 1000 generations, while it still
predicts the trait.

The sweeps show where local dominance and persistence hold together.
With N_m of 100 (5.8 immigrants per generation) the pre-adapted species
held 98.7% of the patches, so mass effects restored species sorting.
With N_m of 1 and 3, about half the patches were switched and almost
none were shared, but one species was lost by generation 10,000 in 26
and 18 of 30 runs, respectively. Without patch extinction no patch was
switched, because priority effects need empty patches to be recolonised,
and with an extinction of 0.05 one species was lost in all 30 runs. Both
species therefore persisted with local dominance only in a band of
intermediate dispersal and extinction around their main setting. The
loss of species at low dispersal and high extinction seems to follow
from the same process as local dominance: when most patches are founded
by one colonist, the species that holds each patch changes by chance,
and with few immigrants nothing returns a species that becomes rare.

In summary, the individual-based engine reproduces both results that the
quantitative-genetic engine reproduced only in part. With a constant G,
the quantitative-genetic engine kept both species in 18% to 38% of the
runs at the same realised dispersal, against 93% with the
individual-based engine. We did not test which feature of the
quantitative-genetic engine makes its regional drift faster.

Scripts: `replication_leibold2019.R`, `figures_leibold2019.R`,
`mechanism_leibold2019.R`, `mechanisms_leibold2019_recruitment.R`,
`bulmer_leibold2019.R`, `loci_leibold2019.R`, `sigma_leibold2019.R`,
`ibm_demography.R`, `leibold_realised_dispersal.R`,
`ibm_leibold_study.R`, and `data-raw/blockB/`.

## Livingston et al. (2017)

Livingston et al. (2017) assembled landscapes of 100 microcosms on a 10
× 10 grid, with two ciliate prey (*Paramecium* and *Colpidium*), a
predator that eats mostly *Paramecium* (*Didinium*), half of the patches
enriched with a seed, and 0, 15, or 30 patches emptied each week.
Variation partitioning of the prey counts showed that the presence of
the predator explained more of the prey composition than resource or
space, that its share fell with disturbance, and that, when the predator
was left out of the model, the variation it explained went to the
residuals instead of to space. The last result is the less obvious one,
since a predator that moves among neighbouring patches would be expected
to leave a spatial signature that Moran eigenvector maps (MEMs) could
absorb. The data of the experiment are in the package as
`livingston2017`. We asked two questions: whether the partition can be
reproduced exactly from those data, and whether the trophic module of
the engine
([`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md))
reproduces it qualitatively.

The first answer is yes. As in the supplementary script of the article,
the counts of each landscape were Hellinger-transformed and partitioned
with
[`vegan::varpart()`](https://vegandevs.github.io/vegan/reference/varpart.html)
among resource, the presence of *Didinium*, and broad and fine MEMs
(Dray et al. 2006; Peres-Neto et al. 2006). With the MEMs archived by
the authors, every fraction of the 30 landscapes with *Didinium* matched
to the last digit. Over weeks 4–6, *Didinium* explained 28.9% of the
variation without disturbance, against 4.4% for resource and 10.0% for
space, and its share fell to 13.5% and 7.4% with intermediate and high
disturbance.

For the second question, two prey and a predator grow on a 10 × 10 grid
without edges joined, with half of the patches seeded at random.
*Paramecium* grows in both types of patch and *Colpidium* mostly in
seeded ones; both compete, and *Didinium* eats *Paramecium* fast and
*Colpidium* slowly, with a Holling type II response. One step is a day:
disturbance empties the chosen patches on the first day of each week,
dispersal to the four neighbours happens on the second, and the
landscape is sampled on the seventh. The simulated counts were
partitioned exactly as the observed ones. Three criteria were fixed
before the simulations (weeks 4–6, mean over 50 landscapes per level of
disturbance): C1, without disturbance, the unique fraction of *Didinium*
exceeds those of resource and space; C2, the unique fraction of
*Didinium* decreases from no to intermediate to high disturbance; and
C3, leaving *Didinium* out lowers the variation explained, and the
fractions of resource and space change by less than half of that loss.
The observed data pass all three, C3 only narrowly.

The replication failed. The parameters of the predator were first fitted
to the occupancies of the experiment, and then, after that set failed,
to a second, post hoc set of targets. Neither round passed. With the
best set of the second round, *Didinium* explained only 9.1% of the
variation without disturbance, and leaving it out of the model sent most
of its variation to space, which rose from 15.8% to 40.7%. Adding
resting cysts with
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)
raised the share of the predator to 18.4% but did not rescue C3.

![Variation partitioning of the prey counts without disturbance (weeks
4–6, mean over landscapes), with the presence of Didinium in the model
(full) and without it (partial). Notice that in the observed landscapes
and with a low dispersal of the predator the variation of Didinium is
lost when it is left out, whereas with the dispersal of round 2 it is
taken up by space.](livingston_partition.png)

Variation partitioning of the prey counts without disturbance (weeks
4–6, mean over landscapes), with the presence of *Didinium* in the model
(full) and without it (partial). Notice that in the observed landscapes
and with a low dispersal of the predator the variation of *Didinium* is
lost when it is left out, whereas with the dispersal of round 2 it is
taken up by space.

The analysis of the cause is post hoc and has no value as a replication.
In the experiment, a patch next to an occupied one gained the predator
in 6.4% of the cases, against 26% in the simulation of round 2. The
simulated predator therefore advanced in fronts from the patches where
it was introduced, and its presence became clustered (Moran’s I of 0.30
at weeks 4–6, against 0.08 observed), so the MEMs could describe it and
its variation was relabelled as space. When the weekly dispersal of the
predator was lowered from 0.1 to 0.02 (prey kept at 0.1), the
colonisation of neighbouring patches fell to 6.4%, Moran’s I to 0.13,
and the simulation passed C1, C2, and C3, with or without cysts. The
departure thus seems to be driven by a predator that dispersed as easily
as its prey, whereas the observed predator barely moved between
neighbouring patches.

Because that analysis fitted the predator on every target, it could not
test why the replication failed. We then ran three predictive tests with
criteria fixed before running, in which the parameters were calibrated
only on the dynamics of the landscapes without disturbance, and the
partition and the disturbed landscapes were predicted without refitting.
The main criterion was that the unique fraction of *Didinium* fell
within two standard errors of the observed one at each level of
disturbance. None of the tests met it: neither the mechanisms that could
lower the effective dispersal of the predator, nor the fresh resources
and cysts described in the Methods of the experiment, nor the scale of
the counts and of dispersal of the protocol. At the scale of the
protocol, the fraction of *Didinium* fell with disturbance by 75–80%, as
observed, but it was too low at every level (12.4%, 6.7%, and 2.9%) and
that of space too high (22–31%, against 6–12%). By the rule fixed before
the third test, the replication is closed as partial: the qualitative
criteria C1–C3 can be met, but no version of the model reproduced the
partition quantitatively together with the dynamics of the experiment.
Unfortunately, we cannot assign the remaining difference to a single
mechanism. One interpretation, which we did not test, is that the prey
recolonised emptied dishes faster than the transfers and the growth
rates of the model allow, while the predator moved little, a combination
that a single dispersal rate for the three species cannot produce.

Scripts: `replication_livingston2017.R`, `livingston_predictive.R`,
`livingston_disturbance.R`, and `livingston_scale.R`.

## McPeek et al. (2024)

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
strategies.

The model runs in discrete time, and the fitness of a species in a patch
depends on the total abundances there. In the diamond module, a resource
R grows as \exp(c - d R - a\_{11}N_1 - a\_{12}N_2), two consumers N_i as
\exp(b_i a\_{1i} R - m\_{i1} P - f_i), and a predator P as
\exp(n(m\_{11}N_1 + m\_{21}N_2) - x). Each species is split into clonal
lineages that differ only in their propensity to disperse, and evolution
is the change in the frequencies of these lineages. Four pieces of the
package build this model: (i) `trophic_control(basal = "ricker")`, for a
basal species whose growth falls exponentially with competition; (ii) a
matrix of sites x species, or a function of the time step that returns
one, in the `mortality` of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md);
(iii) `dispersal_rule = "habitat_selection"` and `disperser_survival` in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
and
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md);
and (iv)
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
which splits each species into lineages with given propensities, so that
the lineages of a species share its fitness. The model disperses and
then regulates, whereas the engine reproduces and then disperses, so
only the point of the census differs. Habitat selection works on
expected flows, so it needs `trophic_control(deterministic = TRUE)`.

``` r

lin <- dispersal_lineages(c("R", "N"), propensity = seq(0, 1, by = 0.25),
                          alpha = matrix(c(0.2, 0, 0, 0), 2, 2),
                          attack = matrix(c(0, 0.5, 0, 0), 2, 2))
troph <- trophic_control(lin$attack, efficiency = 0.1, mortality = 0.2, step_length = 1,
                         deterministic = TRUE, basal = "ricker")
```

The first criterion was equivalence. We transcribed the dynamics of the
authors’ Java code (CC BY 4.0) into plain R loops, independent of the
engine, and compared both in 30 cases that cross the modules, the two
strategies with their extents, and a survival of dispersers of 1 and
0.9. After 500 generations, the abundances of every patch and lineage
differed by at most 6 \times 10^{-14} in relative value, against a
threshold of 10^{-8} fixed in advance. With noise in c, f_1, or x in the
diamond and both strategies (criterion R0, 6 cases with the same draws),
the largest relative difference was 8.4 \times 10^{-14}, against the
same threshold.

The replication (`replication_mcpeek2024.R`) follows the design of the
article and the defaults of the authors’ code. Sixteen patches share the
same mean parameters, dispersers go to every other patch with equal
probability and no cost, and each species has 21 lineages with
propensities from 0 to 1 by 0.05. In each run one parameter is drawn
independently for each patch and generation. The 13 combinations of
module and source of variation of their tables were run with each
strategy, in 100 replicates of 50000 generations, with paired seeds
between strategies. The distortion of a species is the ratio of its mean
abundance to that of the same module without noise (their Table 2), and
the mean propensity is weighted by the abundance of each lineage at the
last generation (their Table 1). Four criteria were fixed and committed
before any run. R1 required the mean propensity to be within 0.1 of
Table 1 in at least 80% of the cells of a strategy. R2a required at
least 80% of the numeric cells of Table 2 to fall in the same category
(inflated, above 1.02; depressed, below 0.98; or unchanged), R2b at
least 80% within 0.1 of the ratio of the table, and R2c every extinction
to match. R3 required the mean of \|\text{ratio} - 1\| and the number of
cells outside \[0.98, 1.02\] to be larger with habitat selection than
with passive dispersal.

All criteria passed with both strategies:

| Criterion                 | Passive dispersal    | Habitat selection |
|---------------------------|----------------------|-------------------|
| R1, propensity within 0.1 | 31 of 37 cells (84%) | 39 of 39          |
| R2a, same category        | 35 of 36             | 36 of 36          |
| R2b, ratio within 0.1     | 36 of 36             | 36 of 36          |
| R2c, extinctions          | 3 of 3               | 3 of 3            |

The largest difference between our ratios and those of Table 2 was
0.016. R3 also passed, with values close to those of the article: the
mean of \|\text{ratio} - 1\| was 0.102 with passive dispersal and 0.308
with habitat selection (article: 0.104 and 0.308), and 16 and 30 cells
fell outside \[0.98, 1.02\] (article: 17 and 30).

Seven cells disagreed. With passive dispersal, six cells marked as “no
selection” in Table 1 had mean propensities away from 0.5 (0.25 to
0.63). The frequencies of the types in these cells were spread over the
whole range, which suggests weak selection rather than its absence; the
article does not report the test behind “no selection”, so we cannot
tell whether these cells would differ from its own runs. One ratio fell
in a different category: N_2 in the diamond with noise in x, 1.005
against 1.021. Without a criterion, the frequencies of the types also
reproduced most polymorphisms of Table 1 under habitat selection, with
one exception: with noise in c in the module with N_2 and a predator,
the means over replicates placed all of the predator at the propensity
1, whereas the article reports a polymorphism of 0 and 1.

Before the full text was available, an earlier test
(`validation_mcpeek2024.R`) checked the three claims of the abstract
with criteria built from it. One passed and two failed, one of them in
the direction opposite to the claim. The full text showed that its
scenarios differed from those of the article in design: they had two
types of patch, no temporal variation, and, in half of the scenarios, a
cost of dispersal. Those criteria therefore do not test the results of
the article. Without temporal variation, dispersal carries no benefit,
which seems to explain why the propensity fell under both strategies.

Scripts: `replication_mcpeek2024.R` and `validation_mcpeek2024.R`.

## Durães et al. (2016)

Durães et al. (2016) simulated stream insects whose adults fly along the
channel and whose larvae drift with the current, on a dendritic network
of 30 patches with an environmental gradient from the headwaters to the
outlet. In each step, adults disperse, each lays 10 offspring and dies,
the offspring drift, the 100 microsites of a patch are filled by a
lottery weighted by the Gaussian fitness of each species times its
number of arriving offspring, and each recruit then survives with a
probability equal to its fitness times 1 - K. They compared dispersal
assembly (flat fitness, K = 0.8) with niche assembly (narrow fitness, K
= 0), with optima across the whole gradient or in the headwaters, each
with weak and strong adult dispersal. They found that local richness
increased with closeness centrality under dispersal assembly with weak
dispersal, that this effect weakened with strong dispersal, and that
headwater specialists reversed the relationship.

Three options of
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
were added to build this cycle:
`stage_kernels = list(adult, offspring)`, with one kernel for the adults
before they reproduce and another for their offspring;
`recruit_survival` and `recruit_mortality` in
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
for the survival after the microsites are filled; and
`fecundity_draw = "fixed"`, which gives each adult its expected number
of offspring instead of a Poisson number. With
`recruitment = "soft_viability"`, clonal inheritance, and `r_max = 10`,
these give the cycle of the article. In this first run, the microsites
were filled by drawing among the arriving offspring without replacement;
the comparison with their code below led to a fourth option,
`microsite_draw = "with_replacement"`. The equations and Table 1 of the
article disagree in the signs and directions of the kernel constants, so
we read them as rates of an exponential kernel of the distance travelled
downstream and upstream, with rows normalised.

Their network is shown only in a figure, so the first replication
(`validation_duraes2016.R`) is qualitative. It used a network of 30
sites from
[`river_network()`](https://provetelab.org/comdynamite/reference/river_network.md),
with an environment that rises from the headwaters to the outlet and has
a larger variance at confluences, 10 species, 10 steps, and 200
replicates per scenario (theirs: 1000). Local richness at the last step
was regressed on standardised closeness with a quasi-Poisson GLM. The
criteria were fixed and committed before any run. D1 required the mean
number of survivors after recruitment to match its expectation within
three Monte Carlo standard errors, and D2 required the destinations of
offspring to follow the product of the two kernels. D3 tested six
qualitative results of their Figs. 5 and 6.

D1 passed in 9 of 9 cases, and D2 in 3 of 3 (p = 0.47 to 0.96). D3
passed in three of six criteria:

| Scenario | Slope with weak dispersal | Slope with strong dispersal | Mean richness, weak and strong |
|----|----|----|----|
| Dispersal assembly | 0.115 \[0.110, 0.121\] | 0.031 \[0.027, 0.035\] | 6.56 and 7.66 |
| Niche assembly, whole gradient | 0.092 \[0.083, 0.100\] | -0.001 \[-0.006, 0.005\] | 4.98 and 6.69 |
| Niche assembly, headwaters | -0.152 \[-0.168, -0.136\] | -0.077 \[-0.086, -0.069\] | 4.86 and 4.67 |

| Criterion | Outcome |
|----|----|
| \(a\) Dispersal assembly, weak dispersal: slope \> 0 | Passed |
| \(b\) Dispersal assembly: slope weaker with strong dispersal | Passed, interaction 0.085 \[0.078, 0.091\] |
| \(c\) Dispersal assembly, strong dispersal: \|slope\| \< 0.25 of the slope with weak dispersal | Failed narrowly, 0.031 against 0.029 |
| \(d\) Niche assembly, whole gradient: slope \> 0 with both dispersal levels | Failed: flat with strong dispersal |
| \(e\) Headwater optima: slope lower than with whole-gradient optima | Passed with both dispersal levels |
| \(f\) Richness higher with strong dispersal in all three assembly types | Failed in the headwater scenario only |

The results of the article appear under dispersal assembly and under
niche assembly with weak dispersal: richness increased with
connectivity, and the effect weakened with strong dispersal. With strong
dispersal, adults reach nearly every site, which seems to erase the
effect of connectivity under niche assembly as well, and seems to send
the offspring of headwater specialists to unsuitable sites downstream,
so that their richness fell slightly. Criterion (d) asked more than the
article supports, because its claim for niche assembly does not separate
the two dispersal levels, but it is reported as a failure. Our network
has only five confluences, and we cannot tell how much of the remaining
difference comes from the network.

The code of the model was later found in the Supporting Information of
Valente-Neto et al. (2018), who used it with an observed network. The
file has no license, so it was read and run from a local copy and is not
distributed with the package. It holds the hypothetical network of the
article, with four headwaters and three confluences, the environment of
its nodes, and kernels unlike our reading: adults move with \exp(-a d)
in both directions, with a = 0.01, 0.1, or 0.5, and larvae with \exp(-10
d) downstream and \exp(-d) upstream and to other branches, so that
almost no larvae drift downstream (from a node near the outlet, 42% stay
and 58% go upstream). Its lottery draws the recruits of a site with
replacement, by species, when more larvae arrive than there are
microsites.

We first tested equivalence with their code
(`equivalence_duraes2016.R`), with criteria fixed before the run. In
their three assembly scenarios crossed with their three levels of adult
dispersal, with 1000 replicates per cell and implementation, the mean
local richness (R0a) and abundance (R0b) of each site had to agree
within three standard errors of the difference in at least 95% of the
270 cell-sites, with no more than three sites outside in any cell, and
the regional richness (R0c) in every cell. With our draw without
replacement, R0 failed: only 45.9% of the cell-sites agreed in richness,
which was higher than theirs by 0.07 to 0.35 species in every cell,
whereas abundance agreed in 94.4%. Two post hoc runs, declared before
they ran, located the cause. With only the lottery of their code changed
to a draw without replacement, all criteria passed (99.6%, 99.6%, and 9
of 9 cells). With their code unchanged and
`microsite_draw = "with_replacement"` in ours, all criteria passed as
well (100%, 99.6%, and 9 of 9), with differences of at most 0.13 species
and 0.57 individuals. The draw without replacement gives each larva at
most one microsite and spreads the recruits more evenly among species,
which seems to matter here because about two larvae reach each
microsite.

We then reran D3 on their network, with their environment, adult kernels
(0.5 as weak and 0.01 as strong dispersal), larval kernel, and draw, the
criteria unchanged; this run was declared post hoc. Optima were drawn on
the range of their environment, or on its lowest 30% for the headwater
scenario. With the niche breadth of the article (0.3), four of six
criteria passed; with the breadth of their code (0.7), five of six:

| Criterion | Our network | Their network, breadth 0.3 | Their network, breadth 0.7 |
|----|----|----|----|
| \(a\) | Passed | Passed, 0.036 \[0.032, 0.041\] | Passed, 0.036 \[0.031, 0.040\] |
| \(b\) | Passed | Passed, interaction 0.023 | Passed, interaction 0.027 |
| \(c\) | Failed narrowly | Failed, 0.014 against 0.009 | Passed, 0.008 against 0.009 |
| \(d\) | Failed | Passed, 0.229 and 0.200 | Passed, 0.128 and 0.030 |
| \(e\) | Passed | Passed | Passed |
| \(f\) | Failed in the headwater scenario | Failed: whole gradient 5.177 against 5.180, headwaters 7.09 against 7.33 | Failed: whole gradient 6.98 against 8.19 |

The failure of (d) on our network seems to come from our reading of the
kernels, whose strong dispersal was nearly flat. Criterion (f) failed
with their own network and kernels, so the higher local richness under
strong dispersal does not seem to hold in every niche scenario of the
model as coded. Whether the larval kernel, which sends larvae upstream
rather than downstream, was intended, we cannot tell from the code or
the article.

Scripts: `validation_duraes2016.R` and `equivalence_duraes2016.R`.

## Wisnoski & Shoemaker (2022)

Wisnoski & Shoemaker (2022) added a local seed bank to the model of
Thompson et al. (2020). In each step, individuals germinate with
probability g, those that do not germinate survive in the bank with
probability s, and only the germinated grow, compete, and disperse;
dormant seeds do not disperse. With equal intra- and interspecific
competition (their Figure 2), a bank with high survival and low
germination increased local and regional diversity at high dispersal,
decreased regional diversity slightly at low dispersal, and, with lower
survival, imposed a minimum dispersal rate for any species to persist.
Their code (metacom-seedbank, GPL-3) was read and not copied. We ran the
model with
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
and
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md):
100 patches at random on a 100 \times 100 plane, 40 species, niche
breadth 0.5, r\_{max} = 5, competition 0.05 for every pair, an
exponential dispersal kernel, the environment of Thompson et al. (2020),
seeding every 10 steps up to step 100, 3000 steps, and richness at the
last step, with \alpha the mean number of species per patch, \gamma the
number in the metacommunity, and \beta = \gamma / \alpha.

The first run used 5 landscapes, 12 dispersal rates from 10^{-5} to 1, g
in {0.1, 0.5, 1} and s in {0.5, 0.99}, with five criteria fixed before
it. W1 required g = 1 to give the same result as no bank (a test of the
package). W2 required, without a bank, \alpha to peak at an intermediate
dispersal rate and \beta and \gamma to decline with dispersal. W3
required, with s = 0.99 and g = 0.1 at dispersal above 10^{-2}, \alpha
at least twice and \gamma at least three times their values without a
bank. W4 required \gamma to be lower with that bank at dispersal below
10^{-4}, and W5 required that no species persist with s = 0.5 and g =
0.1 below 10^{-3} while some persist above. W1 to W3 passed: with the
bank, \alpha was about 6 times and \gamma about 10 times their values
without one (about 4 and 10 times in the article). W4 failed, with 29
species with and without the bank. W5 could not pass: with g = 0.1 and s
= 0.5, the largest per-capita change of a population at its optimum
without competitors is g\\r\_{max} + (1 - g)\\s = 0.95, below 1, so no
species can persist at any dispersal rate.

Reading their code, after the first run, showed four differences. Their
dormant seeds survive with probability s(1 - g), not s as in their
equation 4 (the package follows the equation; see the Conventions of
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md));
their optima are evenly spaced on \[0, 1\], not drawn at random; their
initial abundances are Poisson(0.5) + 1, not 1; and the seeds of the
first 100 steps go to the bank as well as to the active individuals.
With their survival, W5 still cannot pass, since g\\r\_{max} + (1 -
g)\\s(1 - g) = 0.905. The article calls the effect at low dispersal
slight, and its threshold of “low dispersal” was not legible to us; in
the first run, the sign of W4 appeared only at the lowest rate (29.2
species with a bank against 34.2 without), which we saw after the run.

A second run therefore tested two new criteria on 10 new landscapes,
fixed and committed before it. It took the evenly spaced optima and the
initial abundances of their code (seeding the bank is not possible in
our engine), 20 dispersal rates from 10^{-5} to 1, g in {0.1, 0.2, 0.3,
0.5, 1}, s in {0.5, 0.99}, and both conventions of survival. The
criteria use the convention of the article, and that of the code is
reported beside it. W4^\prime required, with s = 0.99 and g = 0.1 and
paired by landscape, the mean difference in \gamma between the runs with
and without a bank to be negative at 10^{-5} and positive over the rates
of 10^{-2} and above. W5^\prime(a) required, with s = 0.5, at the lowest
g at which some species persists at dispersal 1, no species to persist
at 10^{-5} in any landscape, and W5^\prime(b) required no species to
persist with g = 0.1 and s = 0.5 at any rate.

| Criterion | Survival s (article, package) | Survival s(1 - g) (their code) |
|----|----|----|
| W4^\prime: \gamma with a bank minus without, at 10^{-5} and at 10^{-2} and above | Passed, -3.9 and +20.5 species | Failed, 0.0 and +7.3 species |
| W5^\prime(a): no species at 10^{-5} at the lowest g that persists | Failed: g = 0.2, no species in 1 of 10 landscapes (mean \gamma 2.6) | Passed: g = 0.2, no species in 10 of 10 landscapes up to about 10^{-3} |
| W5^\prime(b): no species with g = 0.1 and s = 0.5 | Passed | Passed |

Under the convention of the article, the bank lowered \gamma by 3.9,
4.3, and 2.1 species at the three lowest rates, the sign reversed near 6
\times 10^{-5}, and the gain exceeded 20 species at high dispersal. The
failure of W4 in the first run thus seems to come from our choice of
10^{-4} as the limit of low dispersal, which included rates at which the
bank already increased \gamma. The minimum dispersal rate for
persistence appeared only with the survival of their code: with s = 0.5
and g = 0.2, no species persisted in any landscape below about 10^{-3},
whereas with the survival of their equation \gamma fell to 2.6 species
but rarely to zero. This threshold seems to depend on the extra
mortality of the bank in their code rather than on the published
equation, but we did not test other values of g between 0.1 and 0.2.

Script: `replication_wisnoski2022.R` (first run and, with the argument
`round2`, the second).

## Adaptive dynamics: Dieckmann & Doebeli (1999) and Guariento et al. (2026)

[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md)
classifies the singular strategies of an invasion fitness W(y, x) of a
rare mutant y in a resident x (Geritz et al. 1998). We validated it
against two models, each with criteria fixed before the run.

The first is the model of competition along a resource axis with
Gaussian competition and carrying capacity of Dieckmann & Doebeli
(1999), in which a resident sits at K(x) = K_0 \exp(-x^2 / 2\sigma_K^2)
and W(y, x) = 1 - \alpha(y - x) K(x) / K(y), with \alpha(d) = \exp(-d^2
/ 2\sigma\_\alpha^2). Its only singular strategy is x^\* = 0, always
convergence stable, with curvature 1/\sigma\_\alpha^2 - 1/\sigma_K^2: a
branching point when \sigma\_\alpha \< \sigma_K and a continuously
stable strategy (CSS) otherwise. With \sigma_K = 1, eleven ratios
\sigma\_\alpha / \sigma_K from 0.25 to 4 and two grids (with 0 on the
grid and off it), B1 to B5 required a single singular strategy within
10^{-4} of 0, convergence stability with the derivative of the gradient
within 10^{-4} of -1/\sigma_K^2, a branching point at ratios up to 0.95
and a CSS from 1.05, the class “degenerate” at ratio 1, and the
curvature within 10^{-3} of its formula. B6 required the same classes at
ratios 0.5, 0.9, 1.1 and 2 with the fitness computed by the engine,
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
in its deterministic mode, instead of the formula. All six passed: x^\*
was within 10^{-12} of 0, and the curvature and the derivative of the
gradient matched their formulas. A unit test had already run the
analytical model at ratios 0.5, 1 and 2 on another grid before these
criteria were fixed, so B1 to B5 were not entirely blind; B6 and the
other ratios were.

The second is the defence-competition trade-off of Guariento et
al. (2026), a diamond web with a logistic resource, a prey whose
allocation x sets its consumption (g x) and its vulnerability (f
x^{\alpha}), and one predator, with the parameters of their Table S1 and
the fitness computed by the engine with
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md).
In a first run, criterion A1 (with \alpha = 2, a single CSS within 0.01
of their singular strategy at K = 5, 10, 20 and 50) failed: the engine
placed x^\* about 0.015 too high, because the resource grew by a
Beverton-Holt step that approximates the logistic only for small \lambda
K \Delta t. A2 (no interior singular strategy with \alpha = 0.5 and 1)
passed. With the exact one-step solution of the logistic, A1 passed, but
only post hoc. A second run, with criteria fixed before it, used only
the exact step and carrying capacities not used before (7.5, 15, 30 and
40). A1^\prime required a single CSS within 0.005 of x^\* = 3.7 / K, our
closed form of their singular strategy, which agrees with their values
at the first four K up to their rounding; A2^\prime repeated A2. Both
passed.

| K   | x^\* found | 3.7 / K | Difference | Class |
|-----|------------|---------|------------|-------|
| 7.5 | 0.4974     | 0.4933  | +0.0041    | CSS   |
| 15  | 0.2508     | 0.2467  | +0.0041    | CSS   |
| 30  | 0.1276     | 0.1233  | +0.0043    | CSS   |
| 40  | 0.0968     | 0.0925  | +0.0043    | CSS   |

The singular strategy from the engine was about 0.004 above the
analytical one at every K, within the tolerance but a consistent bias
rather than noise. In 11 of the 12 runs,
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md)
warned that the fitness of a mutant equal to the resident was not zero
(largest values between 10^{-4} and 0.058), which shows that some
residents had not reached equilibrium in 500 time units; by the
criteria, these warnings were recorded and did not count as failures.
The bias seems to come from the residents being away from equilibrium,
or from the time step of the engine, rather than from the
classification, which the first model tests without the engine; we did
not test which.

Scripts: `validation_adaptive_branching.R` and
`validation_adaptive_dynamics.R` (first run and, with the argument
`round2`, the second).

## Consumers: Haegeman & Loreau (2014), Guariento et al. (2026) and the type II response

[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
turns species into consumers in an engine of discrete steps, whereas
most models of food webs are differential equations. With short steps
and `deterministic = TRUE` the engine should approach them. We tested
this in three parts, each with criteria fixed before the run.

The first is the consumer-resource metacommunity of Haegeman & Loreau
(2014), with two patches, two specialists and a generalist with linear
responses, and dispersal of consumers and of the resource over several
orders of magnitude. We first solved their equations with deSolve, and
the ten criteria taken from the text and Fig. 2 of the article passed.
We then ran the engine with steps of 0.05 on 806 combinations of the two
rates of dispersal in each of the four panels of their figure. The
criterion was that the consumers that persist were the same as in the
equations in at least 95% of the combinations of each panel; they were
the same in 99.5%, 98.3%, 98.8% and 98.6%. The median relative
difference in the biomass of the consumers that persist, reported
without a criterion, was 2% to 4%.

The second is the evolution of defence in the model of Guariento et
al. (2026), with `trait_attack` and
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).
The trait of the prey had to end within 0.03 of the value of the article
at four carrying capacities, from two starts, when the cost of defence
is accelerating (\alpha = 2), and above 0.97 when \alpha is 0.5 or 1.
All 24 runs passed, with a constant excess of 0.002 to 0.003 over the
values of the article whose cause we did not investigate.

These two, and the model of McPeek et al. (2024) above, have linear
responses. The third part tested the type II response and interference
against the same equations solved with `deSolve::lsoda()`, in one site.
The equilibrium of one consumer with handling time h on a logistic
resource loses stability when the carrying capacity exceeds (e + m h) /
(a h (e - m h)), the paradox of enrichment (Rosenzweig 1971). We derived
this threshold from the equations and did not compare our results with
figures of that article.

| Criterion | Result |
|----|----|
| F1, trajectories of three food webs within 2% of the equations with steps of 0.005, and an error that halves with the step (factor 1.7 to 2.3) | 0.3%, 0.3% and 0.7%; factors of 2.0 |
| F2, loss of stability within 2% of the threshold with steps of 0.01, and a distance that halves with the step, in three sets of parameters | 0.05%, 0.4% and 0.02%; factors of 2.0 |
| F3, equilibrium at 0.8 times the threshold, and cycles at 1.3 times it with extremes within 5% of those of the equations | equilibrium reached; extremes within 0.7% |
| F4, interference that removes the cycles within 5% of that of the equations | 0.105 against 0.106 (0.9%) |

All four passed. In the first run F1 and F3 failed because the script
read the output of the engine with species and steps exchanged; only
that reading was corrected, as the script records. One replication with
consumers did not reach its criteria: that of [Livingston et
al. (2017)](#livingston2017), an experiment rather than a model, whose
partition of variation was reproduced only in part.

Scripts: `replication_haegeman2014.R`, `trophic_validation.R`,
`validation_guariento2026.R` and `validation_trophic_type2.R`.

## Methods of Leibold et al. (2010) and Peres-Neto et al. (2012)

The functions
[`phylo_vector()`](https://provetelab.org/comdynamite/reference/phylo_vector.md),
[`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md),
and
[`node_test()`](https://provetelab.org/comdynamite/reference/node_test.md)
implement the methods of Leibold et al. (2010) and Peres-Neto et
al. (2012). Up to version 0.19.0 they were translations of the MATLAB
code in the supplements; the present ones were rewritten and give the
same results. No criteria were registered for them. We checked them in
three ways: (i) against the original code; (ii) against the type I error
and power reported in the articles; and (iii) against the daphniid data
of the first article. Each help page lists the differences between the
text of the article and the code.

We ran the MATLAB code in Octave on the numerical example of Appendix A
of Peres-Neto et al. (2012) and on simulated data. Weighted coordinates,
correlations, Moran’s eigenvector maps, and the raw and adjusted
fractions agreed to within 1e-13. Correlations also agreed with
[`ade4::fourthcorner()`](https://adeverse.github.io/ade4/reference/fourthcorner.html).

The script `validation_gradient.R` follows the simulations of the
article, with 1000 data sets and 999 permutations (100 sites and 50
species, one environmental variable). Rates near 0.05 are expected for a
true null hypothesis, with a standard error near 0.007. The article
stacks the two null distributions and uses alpha / 2 (“stacked”); the
package reports the larger p-value of the permutations of sites and of
species.

| Case | Tolerance | Stacked, article | Stacked, here | Larger p, here |
|----|----|----|----|----|
| Random environment (Table 1) | 1 | 0.028 | 0.039 | 0.051 |
| Random phylogeny (Table 2) | 1 | 0.042 | 0.040 | 0.040 |
| Power (Table 3) | 1 | 0.880 | 0.875 | 0.877 |
| Power (Table 3) | 20 | 0.948 | 0.934 | 0.936 |
| Power (Table 3) | 60 | 0.948 | 0.940 | 0.941 |

The global test of
[`phylo_vector()`](https://provetelab.org/comdynamite/reference/phylo_vector.md)
therefore holds its level and has the power of the article. With
tolerances of 20 and 60, which the article does not report for its
Tables 1 and 2, the larger p-value gave rates from 0.037 to 0.055. The
rates for the correlation of trait and environment (their Table 4) were
also close to those of the article. One difference between text and code
matters here: the text weights the eigenvectors by their correlations
and the code by their absolute values. Absolute values give about what
the article reports for the correlation between the vector and the trait
that generated the data (0.455 to 0.480 here, against 0.508 to 0.526 in
their Table 3), whereas with signs it is 0.685 to 0.740, which matches
that of the Brownian vectors. The gain of the Brownian vectors reported
in the article may therefore come from this difference, but this is our
interpretation.

For the partition (their Table 5, `validation_table5.R`), the appendix
of the article leaves out the intercepts and the scale of the slopes, so
we took them from the simulation code of Ives & Helmus (2011). The
pattern among scenarios is the same, and scenarios I, III, and IV are
the closest. Three parts remain different: the share of the
compositional component is near 0.62 in all scenarios, whereas the
article gives 0.39 to 0.94; scenario VII has a larger `b` than the zero
of the article; and the rejection of \[E, S\] is 0.71 to 0.91, against
0.77 to 0.84. The first one must depend on something that the appendix
does not describe.

The tests of the fractions depart from the original code on purpose. The
code of the authors compares fractions `a` and `c` themselves with their
null values. The fraction is not a pivotal statistic, so the test loses
its power when the other set explains much: in the simulations of
`validation_fractions.R`, the old test never rejected `a` when space
acted and the environment did not, nor `c` in the mirror case.
[`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md)
now tests `a` and `c` with the share of the component that the other set
leaves unexplained, under the same permutations (Anderson & Legendre
1999), and in the tuning run it gave the same rates as permutation of
the residuals of the reduced model (Freedman & Lane 1983). The shared
fraction `b` is tested following
[`adespatial::envspace.test()`](http://adeverse.github.io/adespatial/reference/envspace.test.md)
(Bauman et al. 2019), with surrogates of the environment built by Moran
spectral randomisation (Wagner & Dray 2015), which held the level
(0.056) where free permutations of the environment rejected in 48% of
the data sets. Two limits remain. When the environment has spatial
structure at scales that `space` does not hold, the free permutation of
sites rejects `a` too often (0.114), and when a strong, spatially
structured environment acts alone, it rejects `c` in 10% of the data
sets. In both cases the larger p-value holds the level, so `p_max`, not
the p-value of sites alone, is the one to be interpreted. With moves of
a grid
([`torus_permutations()`](https://provetelab.org/comdynamite/reference/torus_permutations.md)),
moving `env` alone for `a` holds the level in every null scenario of
both generators, and moving `space` alone for `c` holds it where free
permutations and moves of both sets together do not
(`validation_fractions_null.R`).

For
[`node_test()`](https://provetelab.org/comdynamite/reference/node_test.md),
the data set `daphniids` rebuilds the data of Leibold et al. (2010) from
the public survey. The article permutes rows and columns together, which
[`node_test()`](https://provetelab.org/comdynamite/reference/node_test.md)
gives as `p_joint`. In simulations (`validation_node.R`), this joint
test rejected at 0.050 when neither environment nor phylogeny acted, but
at 0.764 with the environment alone, where the permutation of sites
rejected at 0.777. It is therefore valid only when neither acts, and it
does not separate an effect of the environment from an association
between environment and phylogeny. With the larger p-value, no predictor
is significant at any node of the daphniids, as species permutations
have little power with 13 species. With sites alone, at a level of 0.05
without correction and 999 permutations, the environmental results were
identical to their Figure 3a at the nodes of *retrocurva*, *parvula*,
and *catawba* (COND, NTL), of the same species plus *pulicaria* and
*pulex* (AV_DEP, PHEQ), and of *longispina*, *galeata*, and *rosea*
(AV_DEP, ELEV). Nodes with rare species differ most, since *D. laevis*
and *D. rosea* occur in one and two lakes of the rebuilt set.
Biogeographic results differ more, which we expected, because the
article does not give the area of each lake and we approximated rivers
by longitude.

Scripts: `validation_gradient.R`, `validation_table5.R`,
`validation_fractions.R`, `validation_fractions_check.R`,
`validation_fractions_null.R`, and `validation_node.R`.

## References

Anderson, M. J., & Legendre, P. (1999). An empirical comparison of
permutation methods for tests of partial regression coefficients in a
linear model. *Journal of Statistical Computation and Simulation*, 62,
271–303. <https://doi.org/10.1080/00949659908811936>

Barton, N. H. (1986). The maintenance of polygenic variation through a
balance between mutation and stabilizing selection. *Genetical
Research*, 47, 209–216. <https://doi.org/10.1017/S0016672300023156>

Bauman, D., Vleminckx, J., Hardy, O. J., & Drouet, T. (2019). Testing
and interpreting the shared space-environment fraction in variation
partitioning analyses of ecological data. *Oikos*, 128, 274–285.
<https://doi.org/10.1111/oik.05496>

Bulmer, M. G. (1971). The effect of selection on genetic variability.
*The American Naturalist*, 105, 201–211.
<https://doi.org/10.1086/282718>

Dieckmann, U., & Doebeli, M. (1999). On the origin of species by
sympatric speciation. *Nature*, 400, 354–357.
<https://doi.org/10.1038/22521>

Dray, S., Legendre, P., & Peres-Neto, P. R. (2006). Spatial modelling: a
comprehensive framework for principal coordinate analysis of neighbour
matrices (PCNM). *Ecological Modelling*, 196, 483–493.
<https://doi.org/10.1016/j.ecolmodel.2006.02.015>

Durães, L., Roque, F. O., Siqueira, T., Santos, A. M., Borges, M. A., &
Rezende, R. S. (2016). Simulating the role of connectivity in shaping
stream insect metacommunities under colonization cycle dynamics.
*Ecological Modelling*, 334, 19–26.
<https://doi.org/10.1016/j.ecolmodel.2016.04.020>

Freedman, D., & Lane, D. (1983). A nonstochastic interpretation of
reported significance levels. *Journal of Business & Economic
Statistics*, 1, 292–298.
<https://doi.org/10.1080/07350015.1983.10509354>

Geritz, S. A. H., Kisdi, E., Meszéna, G., & Metz, J. A. J. (1998).
Evolutionarily singular strategies and the adaptive growth and branching
of the evolutionary tree. *Evolutionary Ecology*, 12, 35–57.
<https://doi.org/10.1023/A:1006554906681>

Guariento, R. D., Meirelles-Pereira, F., da Rocha Gripp, A., Santangelo,
J. M., Carneiro, L. S., & Caliman, A. (2026). Defense-competition
trade-offs shape prey eco-evolutionary dynamics across environmental
gradients. *Ecology*, 107, e70518. <https://doi.org/10.1002/ecy.70518>

Haegeman, B., & Loreau, M. (2014). General relationships between
consumer dispersal, resource dispersal and metacommunity diversity.
*Ecology Letters*, 17, 175–184. <https://doi.org/10.1111/ele.12214>

Hajian-Forooshani, Z., & Chase, J. M. (2026). Disturbance interacts with
dispersal and niche breadth to shape scale-dependent diversity change in
metacommunities. *The American Naturalist*, 207, 838–850.
<https://doi.org/10.1086/739955>

Ives, A. R., & Helmus, M. R. (2011). Generalized linear mixed models for
phylogenetic analyses of community structure. *Ecological Monographs*,
81, 511–525. <https://doi.org/10.1890/10-1264.1>

Leibold, M. A., Economo, E. P., & Peres-Neto, P. (2010). Metacommunity
phylogenetics: separating the roles of environmental filters and
historical biogeography. *Ecology Letters*, 13, 1290–1299.
<https://doi.org/10.1111/j.1461-0248.2010.01523.x>

Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., &
Vanoverbeke, J. (2019). Regional neutrality evolves through local
adaptive niche evolution. *Proceedings of the National Academy of
Sciences*, 116, 2612–2617. <https://doi.org/10.1073/pnas.1808615116>

Livingston, G., Fukumori, K., Provete, D. B., Kawachi, M., Takamura, N.,
& Leibold, M. A. (2017). Predators regulate prey species sorting and
spatial distribution in microbial landscapes. *Journal of Animal
Ecology*, 86, 501–510. <https://doi.org/10.1111/1365-2656.12639>

Lynch, M., & Hill, W. G. (1986). Phenotypic evolution by neutral
mutation. *Evolution*, 40, 915–935.
<https://doi.org/10.1111/j.1558-5646.1986.tb00561.x>

McPeek, M. A., Resetarits, W. J., & Holt, R. D. (2024). The evolution of
passive dispersal versus habitat selection have differing emergent
consequences in metacommunities. *Philosophical Transactions of the
Royal Society B*, 379, 20230126.
<https://doi.org/10.1098/rstb.2023.0126>

Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006).
Variation partitioning of species data matrices: estimation and
comparison of fractions. *Ecology*, 87, 2614–2625.
<https://doi.org/10.1890/0012-9658(2006)87%5B2614:VPOSDM%5D2.0.CO;2>

Peres-Neto, P. R., Leibold, M. A., & Dray, S. (2012). Assessing the
effects of spatial contingency and environmental filtering on
metacommunity phylogenetics. *Ecology*, 93, S14–S30.
<https://doi.org/10.1890/11-0494.1>

Rosenzweig, M. L. (1971). Paradox of enrichment: destabilization of
exploitation ecosystems in ecological time. *Science*, 171, 385–387.
<https://doi.org/10.1126/science.171.3969.385>

Thompson, P. L., Guzman, L. M., De Meester, L., Horváth, Z., Ptacnik,
R., Vanschoenwinkel, B., Viana, D. S., & Chase, J. M. (2020). A
process-based metacommunity framework linking local and regional scale
community ecology. *Ecology Letters*, 23, 1314–1329.
<https://doi.org/10.1111/ele.13568>

Urban, M. C., & De Meester, L. (2009). Community monopolization: local
adaptation enhances priority effects in an evolving metacommunity.
*Proceedings of the Royal Society B*, 276, 4129–4138.
<https://doi.org/10.1098/rspb.2009.1382>

Valente-Neto, F., Durães, L., Siqueira, T., & Roque, F. O. (2018).
Metacommunity detectives: Confronting models based on niche and
stochastic assembly scenarios with empirical data from a tropical stream
network. *Freshwater Biology*, 63, 86–99.
<https://doi.org/10.1111/fwb.13050>

Vanoverbeke, J. (2018). evolving-metacommunity (Version 1.0.0)
\[Computer software\]. Zenodo. <https://doi.org/10.5281/zenodo.2280982>

Wagner, H. H., & Dray, S. (2015). Generating spatially constrained null
models for irregularly spaced data using Moran spectral randomization
methods. *Methods in Ecology and Evolution*, 6, 1169–1178.
<https://doi.org/10.1111/2041-210X.12407>

Wisnoski, N. I., & Shoemaker, L. G. (2022). Seed banks alter
metacommunity diversity: the interactive effects of competition,
dispersal and dormancy. *Ecology Letters*, 25, 740–753.
<https://doi.org/10.1111/ele.13944>

Wright, S. (1937). The distribution of gene frequencies in populations.
*Proceedings of the National Academy of Sciences*, 23, 307–320.
<https://doi.org/10.1073/pnas.23.6.307>
