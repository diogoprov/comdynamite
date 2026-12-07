# Evolution along a gradient of urbanisation

Urban ponds differ from rural ones in more than the amount of built area
around them. They tend to be isolated by roads and buildings, and their
environment can be more stable from one year to the next, as in
permanent, managed water bodies. Two predictions are often made for the
communities of such ponds: that trait variation is homogenised, and that
isolation reduces gene flow, so that populations lose genetic variance,
fix alleles faster, become maladapted and go extinct locally. Here we
asked whether lower connectivity and lower temporal variance of the
environment, alone, produce these outcomes in a metacommunity in which
the species evolve. The landscape is that of the dataset `anurans`, 40
ponds in two Brazilian cities, with the urban cover around each pond as
the environment. We used only the coordinates, the urban cover and the
counts of the dataset, and the simulations say nothing about the real
communities. The script is `data-raw/urban_gradient.R`.

## The model

Each pond is a site of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
linked to the others of its city by an exponential kernel with a scale
of 3 km. The 44 species observed in the ponds compete according to the
phylogeny of the dataset, with a niche breadth of 20 and a maximum
growth rate of 4. The optimum of each species is the mean urban cover of
the ponds where it occurs, weighted by its counts. This is a realised
optimum, the only one that the public data give, so species that occur
only in rural ponds start with an optimum near zero. The optimum
evolves, with a genetic variance G = 10
([`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)).

Urbanisation advances in time through `env_time`. For 300 steps every
pond has half of its observed urban cover, the cover then rises linearly
to the observed value over 100 steps, and the run continues for 100
steps at that value. Each step adds noise with a standard deviation of
10. We crossed two factors:

- **Connectivity:** the emigration of each pond is multiplied by 1 -
  0.8\\u/100, where u is its urban cover, and the reduction grows with
  the ramp (`dispersal_site`); or emigration is unchanged.
- **Variance:** the noise of each pond is multiplied by the same factor,
  or is unchanged.

For each pond we measured, over the last 100 steps, the variance of the
genetic means among species weighted by abundance (trait variation), the
mean lag load of
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md),
and the share of the populations present before the ramp that were
absent at the end (extirpation). A further set of runs used a genetic
architecture of 10 loci (`loci` in
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)),
in which genetic variance can be lost as alleles fix. Each run gave the
slope of each response on urban cover, and each setting had 100
replicates with the same random numbers. Four criteria were fixed before
the runs, each on the difference between the slope of a treatment and
that of its control:

- U1, lower variance makes the slope of trait variation lower;
- U2, lower connectivity makes the slope of the lag load higher;
- U3, lower connectivity makes the slope of extirpation higher;
- U4, with loci, lower connectivity makes the slope of genetic variance
  lower.

U1, U3 and U4 passed, and U2 failed in the opposite direction (Fig. 1).

![Change in the slope of each response on urban cover caused by the
treatment, relative to the slope of the control, with 95% intervals over
100 replicates. Notice that lower connectivity reduced, rather than
increased, the rise of the lag load with urban
cover.](urban_criteria.png)

Change in the slope of each response on urban cover caused by the
treatment, relative to the slope of the control, with 95% intervals over
100 replicates. Notice that lower connectivity reduced, rather than
increased, the rise of the lag load with urban cover.

## Trait variation and genetic variance rise with urban cover

The criteria compare slopes, and the slopes themselves tell a different
story from the prediction of homogenisation (Fig. 2). In every setting,
trait variation among the species of a pond increased with urban cover,
from 26 in ponds with at most 10% of urban cover to 310 in those with
more than half. Lower variance of the environment made this rise 12%
smaller, which is why U1 passed, but it did not reverse it. A possible
reason, which we did not test, is that urban ponds hold the few species
whose optimum lies at high urban cover together with rural species that
persist as sink populations, so that the species of a pond span a wider
range of optima than in rural ponds, where most species share an optimum
near zero. The same happened with genetic variance under the
architecture of loci: it was higher in urban ponds (56 against 22 in
rural ones), and isolation lowered it everywhere by about 12%, slightly
more in urban ponds, so U4 passed as a relative effect of 7% of the
slope.

![Responses of each pond against its urban cover, averaged over 100
replicates, for the four combinations of connectivity and variance of
the environment. Lines are linear fits.](urban_responses.png)

Responses of each pond against its urban cover, averaged over 100
replicates, for the four combinations of connectivity and variance of
the environment. Lines are linear fits.

## Isolation lowers maladaptation and raises extirpation

The lag load rose with urban cover in every setting, from about 0.10 in
rural ponds to about 0.30 in the most urban ones, since the environment
of urban ponds moved furthest from the optima during the ramp. Contrary
to U2, lower connectivity reduced this load: in ponds with more than
half of urban cover it fell from 0.32 to 0.29. This seems to reflect the
migration load. Most immigrants into an urban pond come from less urban
neighbours, so their genes pull the resident populations away from the
local optimum, and isolation removes part of that pull faster than it
removes the supply of genetic variance. The header of the script had
noted this possibility before the runs.

Isolation still raised extirpation (U3): in the most urban ponds, the
share of populations lost during urbanisation rose from 0.37 to 0.41.
The two results are compatible, since the populations that remain in an
isolated pond are better adapted, but fewer immigrants also rescue fewer
populations that decline. The maps show the lag load of each pond in one
replicate, before, during and after the ramp.

![Lag load of each pond (colour) in one replicate, before the ramp of
urbanisation, halfway through it, at its end, and at the end of the run,
with emigration unchanged or reduced in urban ponds. Point size is the
urban cover of the pond. Notice that the load rises during the ramp in
the most urban ponds.](urban_ponds.png)

Lag load of each pond (colour) in one replicate, before the ramp of
urbanisation, halfway through it, at its end, and at the end of the run,
with emigration unchanged or reduced in urban ponds. Point size is the
urban cover of the pond. Notice that the load rises during the ramp in
the most urban ponds.

## How fast does the trait evolve?

We compared the rates of evolution of the model with those of PROCEED
v6.2 (Gotanda & Gorné 2022; Gorné et al. 2025), a database of phenotypic
rates of change measured in natural populations (script
`data-raw/proceed_calibration.R`). Rates in haldanes, the change of the
mean in phenotypic standard deviations per generation, fall with the
length of the interval over which they are measured, and the records
with 100 to 1000 generations had a median of 0.0036. Over the ramp of
100 steps the populations of the model changed at a median of 0.020
haldanes, the 95th percentile of those records, so urbanisation in the
model is fast for the trait it moves. We therefore ran the design again,
with criteria fixed before the run, with a ramp of 500 steps, which gave
a median of 0.0059 haldanes (67th percentile). The conclusions did not
change: lower variance again made the rise of trait variation with urban
cover smaller (by twice as much as before), lower connectivity again
raised extirpation and lowered genetic variance in urban ponds, and it
again lowered their maladaptation, although the load itself was about
ten times smaller with the slower ramp.

## Summary

In this model, lower connectivity of urban ponds made populations more
likely to be lost and reduced their genetic variance, as predicted, but
it made the surviving populations less, not more, maladapted. Lower
temporal variance made the rise of trait variation with urban cover
smaller, but trait variation and genetic variance were highest in urban
ponds in every setting, so neither factor produced homogenisation in
absolute terms. These results come from one landscape, realised optima
taken from the current distribution of the species, one choice of
genetic variance, niche breadth and dispersal, and deterministic
reductions of connectivity and variance proportional to urban cover.
They are a test of what the two mechanisms do on their own, not a
description of the communities of the dataset.

## References

Gorné, L. D., Hendry, A. P., Pelletier, F., Sanderson, S., Correa, C.,
Arias, M. B., et al. (2025). PROCEED v6.1: Phenotypic rates of change
evolutionary and ecological database. *Ecology*, 106, e70009.
<https://doi.org/10.1002/ecy.70009>

Gotanda, K. M., & Gorné, L. D. (2022). Phenotypic Rates of Change
Evolutionary and Ecological Database (version 6.2) \[Data set\].
Borealis. <https://doi.org/10.5683/SP3/NXSL3Q>
