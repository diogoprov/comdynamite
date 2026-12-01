# Replicating Livingston et al. (2017)

Livingston et al. (2017) assembled landscapes of 100 microcosms on a 10
× 10 grid, with two ciliate prey (*Paramecium* and *Colpidium*), a
predator that eats mostly *Paramecium* (*Didinium*), half of the patches
enriched with a seed, and 0, 15 or 30 patches emptied each week.
Variation partitioning of the prey counts showed that the presence of
the predator explained more of the prey composition than resource or
space, that its share fell with disturbance, and that, when the predator
was left out of the model, the variation it explained went to the
residuals instead of to space. The last result is the less obvious one:
a predator that moves among neighbouring patches would be expected to
leave a spatial signature that Moran eigenvector maps (MEMs) could
absorb. The data of the experiment are in the package as
`livingston2017`. We asked two questions: whether the partition can be
reproduced exactly from those data, and whether the trophic module of
the engine
([trophic_control()](https://provetelab.org/comdynamite/reference/trophic_control.md))
reproduces it qualitatively. The script is
`data-raw/replication_livingston2017.R`.

## The empirical partition

As in the supplementary script of the article, the counts of each
landscape (replicate × disturbance × week) were Hellinger-transformed
and partitioned with
[`vegan::varpart()`](https://vegandevs.github.io/vegan/reference/varpart.html)
among resource, the presence of *Didinium*, and broad and fine MEMs
(Dray et al. 2006; Peres-Neto et al. 2006). The MEMs come from a rook
network on the grid with the edges joined, and the 38 of positive and
significant Moran’s I are the first 38 of the 44 of positive eigenvalue.
With the MEMs archived by the authors, every fraction of the 30
landscapes with *Didinium* matched to the last digit. Over weeks 4–6,
*Didinium* explained 28.9% of the variation without disturbance, against
4.4% for resource and 10.0% for space, and its share fell to 13.5% and
7.4% with intermediate and high disturbance. Without disturbance,
leaving *Didinium* out of the model lowered the variation explained from
47.4% to 18.5%, while resource and space together gained only 5
percentage points.

## Translation into the engine

Two prey and a predator grow on a 10 × 10 grid without edges joined,
with half of the patches seeded at random. *Paramecium* grows in both
types of patch and *Colpidium* mostly in seeded ones; both compete, and
*Didinium* eats *Paramecium* fast and *Colpidium* slowly, with a Holling
type II response. One step is a day: disturbance empties the chosen
patches on the first day of each week and dispersal to the four
neighbours happens on the second, and the landscape is sampled on the
seventh. Each prey is introduced in a third of the patches, and
*Didinium* (one individual) in a random third at week 2. The simulated
counts were then partitioned exactly as the observed ones.

Three criteria were fixed before the simulations (weeks 4–6, mean over
50 landscapes per level of disturbance):

- C1, without disturbance, the unique fraction of *Didinium* exceeds
  those of resource and space;
- C2, the unique fraction of *Didinium* decreases from no to
  intermediate to high disturbance;
- C3, leaving *Didinium* out lowers the variation explained, and the
  fractions of resource and space change by less than half of that loss.

The observed data pass all three, C3 only narrowly.

## The replication failed

The parameters of the predator were first fitted to the occupancies of
the experiment, and then, after that set failed, to a second, post hoc
set of targets that added the occupancy of *Colpidium* and the spatial
autocorrelation of *Didinium* (Moran’s I of its presence). Neither round
passed. With the best set of the second round, *Didinium* explained only
9.1% of the variation without disturbance, and leaving it out of the
model sent most of its variation to space, which rose from 15.8% to
40.7% (Fig. 1). Adding resting cysts with
[dormancy_control()](https://provetelab.org/comdynamite/reference/dormancy_control.md),
since cysts of *Didinium* were counted as presences in the experiment,
raised the share of the predator to 18.4% but did not rescue C3. We
recorded this as a failed replication.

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

## Why: the predator spread too easily

The following analysis is post hoc, run after the failure, and has no
value as a replication. We compared how the presence of *Didinium*
changed from one week to the next. In the experiment, a patch next to an
occupied one gained the predator in 6.4% of the cases, and the predator
persisted from one week to the next in 91% of the occupied patches. In
the simulation of round 2, a patch next to an occupied one gained the
predator in 26% of the cases. The simulated predator therefore advanced
in fronts from the patches where it was introduced, and its presence
became clustered (Moran’s I of 0.30 at weeks 4–6, against 0.08
observed). In the partial model, the MEMs could describe that clustered
pattern, so the variation of the predator was simply relabelled as
space.

When the weekly dispersal of the predator was lowered from 0.1 to 0.02
(prey kept at 0.1), the colonisation of neighbouring patches fell to
6.4%, Moran’s I to 0.13, and the simulation passed C1, C2 and C3, with
or without cysts (Fig. 2). With a dispersal of 0.01, Moran’s I was 0.07.
In this regime, the predator stays roughly where it was introduced, its
presence is close to a random set of patches, and no combination of
broad or fine MEMs can stand in for it; when it is left out of the
model, its variation goes to the residuals, as in the experiment. An
imperfect detection of *Didinium* in the sample did not help: it
reproduced the few colonisations of isolated patches seen in the data
(3%), but diluted the fraction of the predator, and with a detection
probability of 0.7 the simulation failed C1.

![Presence of Didinium on the grid from week 3 to week 6 without
disturbance, in one observed landscape and in one simulated landscape
with the dispersal of the predator of round 2 (0.1) and of the post hoc
analysis (0.02). Notice that with the higher dispersal the predator
fills blocks of neighbouring patches, whereas in the observed landscape
and with the lower dispersal it stays scattered.](livingston_spread.gif)

Presence of *Didinium* on the grid from week 3 to week 6 without
disturbance, in one observed landscape and in one simulated landscape
with the dispersal of the predator of round 2 (0.1) and of the post hoc
analysis (0.02). Notice that with the higher dispersal the predator
fills blocks of neighbouring patches, whereas in the observed landscape
and with the lower dispersal it stays scattered.

The engine assumed that a weekly transfer of medium moves the same
fraction of every species. A plausible reading of the result, which we
did not test, is that *Didinium* was rare within each patch, so that a
transfer seldom carried a live individual, and its effective dispersal
was much lower than that of its prey.

## Predictive tests

The post hoc analysis above fitted the predator on every target,
including its spatial pattern, and therefore it could not test why the
replication failed. We then ran three tests with criteria fixed before
running, in which the parameters were calibrated only on the dynamics of
the landscapes without disturbance (occupancies, weekly transitions and
Moran’s I of *Didinium*), and the variation partitioning and the
disturbed landscapes were predicted without refitting. The scripts, with
their designs, criteria and results, are
`data-raw/livingston_predictive.R`, `data-raw/livingston_disturbance.R`
and `data-raw/livingston_scale.R`. The main criterion was that the
unique fraction of *Didinium* fell within two standard errors of the
observed one at each level of disturbance (28.9%, 13.5% and 7.4%).

In the first test, none of the mechanisms that could lower the effective
dispersal of the predator was supported: low emigration, rarity, failed
establishment of migrants, contamination of the transfers, a detection
that depends on density, emigration that falls with the density of prey,
or interference among predators (the `interference` argument of
[trophic_control()](https://provetelab.org/comdynamite/reference/trophic_control.md)).
In every model the unique fraction of *Didinium* stayed at 30–40% at
every level of disturbance. The second test added three features of the
experiment described in its Methods: the weekly renewal of 10% of the
medium, the fresh resources of a dish replaced after a disturbance, and
the cysts of *Didinium*, which were counted as presences. With the
renewal the fraction of the predator began to fall with disturbance, but
it started too high (43–51% without disturbance) and fell by a quarter
instead of three quarters, and neither fresh resources nor cysts passed
the criteria.

A review of the pipeline then confirmed that the partition itself is
faithful, and found instead a difference of scale: a count in the
experiment is the number of individuals in a 100 µL sample of a 12 mL
dish, and dispersal moved 3 µL to each neighbour, about 0.1% of the dish
per week, whereas the engine had used the abundance of the whole patch
as the count and moved 1–10% per week. The third test therefore modelled
individuals per dish, sampled 1/120 of each dish, let dishes differ in
quality, and fixed dispersal at the value of the protocol. At this scale
the fraction of *Didinium* fell with disturbance by 75–80%, as observed,
and the fraction of resource reached the observed order (6.0% without
disturbance, against 4.4%), but the fraction of the predator was too low
at every level (12.4%, 6.7% and 2.9%) and that of space too high
(22–31%, against 6–12%). With so little dispersal, emptied dishes stayed
empty for weeks, which gave the prey a spatial structure that the
microcosms did not have.

By the rule fixed before the third test, the replication is closed as
partial: the qualitative criteria C1–C3 can be met, but no version of
the model reproduced the partition quantitatively together with the
dynamics of the experiment. One reading of the three tests, which we did
not test, is that the prey recolonised emptied dishes faster than 3 µL
transfers and the growth rates of the model allow, while the predator
moved little, a combination that a single dispersal rate for the three
species cannot produce.

## Summary

The partition of Livingston et al. (2017) is reproduced exactly from the
data in the package. Its qualitative replication with the trophic module
failed with the pre-registered criteria, in both rounds of calibration
and with resting cysts. The post hoc analysis points to a single cause:
the simulated predator dispersed as easily as its prey and spread in
fronts, so the MEMs absorbed it, whereas the observed predator barely
moved between neighbouring patches. With a dispersal of the predator
five to ten times lower than that of the prey, all three criteria pass.
The engine still explains more of the variation than the microcosms (61%
against 47% without disturbance), so it carries less noise than the
experiment. Three later tests, with criteria fixed before running and
the partition predicted rather than fitted, did not reproduce the
partition quantitatively: neither mechanisms of low dispersal of the
predator, nor fresh resources and cysts, nor the scale of the counts and
of dispersal of the protocol. The replication is therefore partial.

## References

Dray, S., Legendre, P., & Peres-Neto, P. R. (2006). Spatial modelling: a
comprehensive framework for principal coordinate analysis of neighbour
matrices (PCNM). *Ecological Modelling*, 196, 483–493.
<https://doi.org/10.1016/j.ecolmodel.2006.02.015>

Livingston, G., Fukumori, K., Provete, D. B., Kawachi, M., Takamura, N.,
& Leibold, M. A. (2017). Predators regulate prey species sorting and
spatial distribution in microbial landscapes. *Journal of Animal
Ecology*, 86, 501–510. <https://doi.org/10.1111/1365-2656.12639>

Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006).
Variation partitioning of species data matrices: estimation and
comparison of fractions. *Ecology*, 87, 2614–2625.
<https://doi.org/10.1890/0012-9658(2006)87%5B2614:VPOSDM%5D2.0.CO;2>
