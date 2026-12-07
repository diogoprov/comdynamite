# Evolution in ecological time

In the basic model of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
every population of a species has the niche optimum of its species,
fixed for the whole simulation. With `evolution`, each population
instead carries its own genetic mean of the optimum. That mean responds
to selection by the environment of its site, drifts at a rate set by
population size, mixes with the means of immigrants, and is drawn anew
when a population is founded by a few individuals. Species sorting, mass
effects and priority effects then act on populations that can adapt, and
the outcome can differ sharply from that of fixed niches.

This article covers the two engines of comdynamite in which traits
evolve during the dynamics. The first part shows what the population
engine does with
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
and
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md)
in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md):
local adaptation and migration load, evolutionary rescue, genetic
constraints, and evolving priority effects. The second part describes
the settings of the individual-based engine,
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
with
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
and the checks of those settings against quantitative-genetic
expectations and against the population engine.

The first part uses animations and maps of single runs. Each panel is
one run on one landscape, so the figures illustrate the mechanisms
rather than estimate their size; comparisons that matter need
replicates, as in
[`vignette("evaluating-methods")`](https://provetelab.org/comdynamite/articles/evaluating-methods.md).
The complete script, which uses ggplot2, gganimate, and gifski, is
[`data-raw/animation_quantgen.R`](https://github.com/diogoprov/comdynamite/blob/main/data-raw/animation_quantgen.R),
and it takes about a minute.

## The model in brief

[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
sets the quantitative genetics. Each population has a genetic mean \bar
z of its optimum and an additive genetic variance G; its phenotype adds
a linear reaction norm, \bar p = \bar z + b\\(E - E_0), and individuals
vary around \bar p with phenotypic variance P = G + V_E. Under the
Gaussian niche of breadth \sigma, the response to selection in a
generation follows Lande (1976),

\Delta \bar z = \frac{G}{\sigma^2 + P}\\(E - \bar p) + \epsilon, \qquad
\epsilon \sim N\\\left(0, \frac{G}{N_e}\right),

where N_e is the effective size, a fraction `ne_ratio` of the census
size. Immigrants bring the means of their sources, weighted by their
numbers, and k founders draw their mean around that of their sources
with variance (G + V_B)/k, where V_B is the variance among the sources;
seeds and initial populations are founded the same way. With G = 0, V_E
= 0 and b = 0 the abundances are those of the model without evolution
for the same seed.

With a niche of several environmental axes, one trait evolves per axis
and G and E become covariance matrices. The response is the multivariate
equation of Lande (1979), \Delta \bar{\mathbf z} = \mathbf G
(\boldsymbol\Omega + \mathbf P)^{-1} \mathbf d, in which
\boldsymbol\Omega holds the squared niche breadths and \mathbf d the
difference between the environment and the phenotype on each axis. A
trait can therefore change although it is not selected at all, through
its genetic covariance with traits that are; an axis with `sigma = Inf`
carries such a trait.
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md)
builds G and E for each species in three families, with G proportional
to a common phenotypic matrix, with no common structure, or sharing its
principal components.

``` r

library(comdynamite)
ev <- evolution_control(genetic_var = 4, env_var = 2, ne_ratio = 1)

# several traits: one covariance matrix per species
m <- genetic_matrices(c("sp1", "sp2"), n_traits = 2, family = "shared",
                      correlation = 0.6, heritability = 0.4)
ev2 <- evolution_control(genetic_var = m$genetic_var, env_var = m$env_var)
```

## Measuring maladaptation

[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md)
returns, for every population present, the deviation of its mean
phenotype from the environment of its site and the share of growth lost
to that deviation, the lag load

L = 1 - \exp\\\left(-\frac{(E - \bar p)^2}{2(\sigma^2 + P)}\right),

which is 0 when the mean phenotype matches the site and approaches 1 as
it moves away. With several traits, the squared distance becomes the
Mahalanobis distance \mathbf d^\top(\boldsymbol\Omega + \mathbf
P)^{-1}\mathbf d, so that a deviation along a direction of large
phenotypic variance costs less than the same deviation along a direction
of small variance. The load does not depend on `r_max`, and it leaves
out the cost of the variance itself.

``` r

sim <- simulate_metacommunity(land, traits, alpha, dispersal = 0.05, n_steps = 300,
                              record_steps = seq(10, 300, 10), evolution = ev)
m <- maladaptation(sim, step = seq(10, 300, 10))
head(m)
```

## Local adaptation and migration load

We start with one species on a 20 x 20 grid whose environment runs from
0 to 100, with a niche breadth of 12 and the ancestral optimum at the
regional mean. Populations colonise the grid and adapt to their sites,
and the three panels differ only in the emigration probability. The
first panel shows the environment.

![Maps of the lag load of each population over 300 steps, for three
emigration probabilities. With little dispersal every population adapts
to its site; with more dispersal the sites at the upper end of the
gradient keep a load near 1.](quantgen_gradient.gif)

Maps of the lag load of each population over 300 steps, for three
emigration probabilities. With little dispersal every population adapts
to its site; with more dispersal the sites at the upper end of the
gradient keep a load near 1.

With an emigration probability of 0.001, nearly every population adapts
to its site, and the mean load at step 300 is 0.002. With more
dispersal, gene flow keeps populations away from their local optima, and
the mean load rises to 0.51 with dispersal 0.05 and to 0.66 with 0.3,
against 0.67 and 0.72 for a species that does not evolve (G = 0) at the
same dispersal. The load is not symmetric around the regional mean
environment (48), however. The abundance-weighted mean phenotype of the
species settled at 35 with dispersal 0.05 and at 40 with 0.3, and the
sites above the regional mean carried most of the load (0.80 against
0.26 below it, with dispersal 0.05). In this run, most individuals lived
in the lower half of the gradient, so most emigrants came from there;
gene flow thus seems to pull populations towards the phenotype of the
most productive part of the range rather than towards the centre of the
gradient, and the populations of the upper end, with loads near 1,
presumably persist as sinks fed by immigrants. Evolution also widened
the range: with dispersal 0.05, 386 of the 400 sites were occupied with
evolution and 336 without it.

![Lag load against the environment of each site at step 300. The dashed
line marks the regional mean environment and the solid line the
abundance-weighted mean phenotype of the
species.](quantgen_gradient.png)

Lag load against the environment of each site at step 300. The dashed
line marks the regional mean environment and the solid line the
abundance-weighted mean phenotype of the species.

## Evolutionary rescue in a warming environment

Next, the environment of every site rises by 0.15 per step from step
100, passed to the simulation through `env_time`. A population can
follow the change by evolving in place or the species can follow it by
shifting its range; the panels differ only in the additive genetic
variance.

![Maps of the lag load from step 90 to 500 for four genetic variances.
Without enough genetic variance the range collapses into the sites that
remain suitable; with more, populations adapt in
place.](quantgen_rescue.gif)

Maps of the lag load from step 90 to 500 for four genetic variances.
Without enough genetic variance the range collapses into the sites that
remain suitable; with more, populations adapt in place.

![Share of sites occupied and mean lag load over time. The dashed line
marks the start of warming.](quantgen_rescue.png)

Share of sites occupied and mean lag load over time. The dashed line
marks the start of warming.

Before warming, at step 90, the species occupied 72%, 81%, 94% and 100%
of the sites with G = 0, 1, 4 and 16, with mean loads of 0.61, 0.58,
0.38 and 0.02; part of the load is the migration load of the previous
section. With G = 0 or G = 1, warming shrank the range to 17% and 23% of
the sites by step 500, and the load of the remaining populations rose to
0.70. With G = 4, occupancy fell to 82% around step 265 and then
recovered to 98% by step 500, with a load of 0.32, lower than before
warming: the trajectory of evolutionary rescue, in which adaptation
catches up with the change before the range collapses. With G = 16, the
species kept all sites and its load stayed near 0.02.

## Genetic constraints: the orientation of G

With two traits, the speed of adaptation depends on how much genetic
variance lies in the direction that selection pulls. Here the
environment has two axes that covary across sites (correlation 0.90),
each matched by one trait with a niche breadth of 8. All sites start
with 50 individuals at the ancestral optimum, without founder sampling
or drift (`founder = FALSE`, `ne_ratio = Inf`), so the paths are the
deterministic response to selection, and dispersal is low (0.001). The
three panels use genetic matrices with the same variances but with a
genetic correlation of 0.9 (aligned with the environmental covariation),
0, or -0.9 (opposed to it), built with
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md).
Crosses are the environments of the sites, points are the genetic means
of the populations, and the ellipse is G, drawn at two standard
deviations.

``` r

m <- genetic_matrices("sp1", P = 4 * matrix(c(1, -0.9, -0.9, 1), 2), heritability = 0.5)
ev <- evolution_control(m$genetic_var, env_var = m$env_var)
```

![Genetic means of the populations in the space of the two traits over
400 steps, for three orientations of G. Populations with G aligned to
the environmental covariation reach their sites first; with G opposed to
it, they first move along the long axis of G.](quantgen_constraints.gif)

Genetic means of the populations in the space of the two traits over 400
steps, for three orientations of G. Populations with G aligned to the
environmental covariation reach their sites first; with G opposed to it,
they first move along the long axis of G.

![Mean lag load over time for the three orientations of
G.](quantgen_constraints.png)

Mean lag load over time for the three orientations of G.

With G opposed to the environmental covariation, populations first move
along the long axis of G, the direction of greatest genetic variance,
and only slowly turn towards their sites. At step 50 the mean load was
0.03 with aligned G, 0.04 with uncorrelated traits and 0.28 with opposed
G, and at step 400 it was still 0.11 with opposed G. The aligned matrix
was not the fastest throughout, though: from about step 100 its load
stayed above that of uncorrelated traits (0.006 against 0.0002 at step
400). Our interpretation is that the scatter of the environments around
their main axis lies in the direction in which the aligned G has little
variance, so the last part of adaptation is slow. Maladaptation can thus
persist with almost no gene flow, only because selection points where
genetic variance is scarce.

## Evolving priority effects and regional neutrality

Urban & De Meester (2009) showed, with an individual-based simulation,
that early colonists can adapt to local conditions and reduce the
establishment of an initially equivalent competitor, and that local
adaptation combined with stochastic colonisation can obscure the
relationship between species distributions and environmental gradients.
Leibold et al. (2019) studied a landscape of patches subject to
disturbance, in which early colonists of empty patches adapt fast enough
to keep out species that were better adapted to begin with; repeated
over the landscape, these local priority effects led to niche
convergence of species at the regional scale and to neutral
co-occurrence at the landscape level, while species still tended to
monopolise local patches.

The extended model shows the first part of this. Five species with
ancestral optima from 15 to 85 compete with equal coefficients on a 15 x
15 grid, with extirpation (0.02 per population and step) as disturbance
and little dispersal (0.002). Without evolution, the dominant species of
69% of the occupied sites at step 5000 was the one whose ancestral
optimum was closest to the site; with G = 16, it was 21%, about what
five species would give by chance.

![Maps of the dominant species in each site at four steps, without
evolution (G = 0) and with it (G = 16). The map on the left shows, for
each site, the species whose ancestral optimum is closest to its
environment. Notice that without evolution the map keeps the pattern of
the best ancestral match, whereas with evolution the dominant species of
each site no longer follows the environment and changes from one step to
the next.](quantgen_monopolization_maps.png)

Maps of the dominant species in each site at four steps, without
evolution (G = 0) and with it (G = 16). The map on the left shows, for
each site, the species whose ancestral optimum is closest to its
environment. Notice that without evolution the map keeps the pattern of
the best ancestral match, whereas with evolution the dominant species of
each site no longer follows the environment and changes from one step to
the next.

![Correlation across sites between the environment and the ancestral
optimum of the dominant species, between the environment and the evolved
optimum of the populations present, and standard deviation of the
regional mean optima of the five species.](quantgen_monopolization.png)

Correlation across sites between the environment and the ancestral
optimum of the dominant species, between the environment and the evolved
optimum of the populations present, and standard deviation of the
regional mean optima of the five species.

Over the last 1000 steps, the correlation between the environment and
the ancestral optimum of the local community averaged 0.92 without
evolution and 0.15 with it, whereas the correlation between the
environment and the evolved optimum averaged 0.97, and the most abundant
species made up about 95% of the individuals of a site in both runs. All
five species persisted. Local adaptation combined with stochastic
colonisation thus obscured the relationship between species and the
environment, as in Urban & De Meester (2009), while each site remained
dominated by one species adapted to it. The regional convergence of
niches was only partial: the standard deviation of the regional mean
optima of the species fell from 27.7 to an average of 18 over the last
1000 steps, fluctuating between 12 and 23 as populations were lost and
replaced, so the species remained regionally distinct. The run moves in
the direction described by Leibold et al. (2019), but we did not measure
neutrality, and we did not try to match the structure or the parameters
of their model. These are single runs. The [technical appendix on
Leibold et
al. (2019)](https://provetelab.org/comdynamite/articles/replication-appendix.html#leibold2019)
follows their model and measures regional neutrality.

## Potential and realised ranges

Mechanistic models of biodiversity distinguish the potential
distribution of a species, set by its environmental requirements, from
the distribution it realises under demography, dispersal and
competition. In the plant model of Cabral & Kreft (2012), 53% of the
species did not fill their climatically determined potential range, and
11% reached their highest local abundances in suboptimal conditions
rather than in the most suitable habitat. With evolution, the potential
range itself is no longer fixed. In the run of the previous section, the
species occupied on average 38% of the sites where their ancestral
optimum could grow (between 30% and 50%) without evolution, a deficit
due to competition, disturbance and dispersal limitation, and 3% of
their sites lay outside that potential range. These potential ranges are
wide (127 to 199 of the 225 sites, from growth above 1 after
extirpation, ignoring competition). With G = 16, 33% of the sites they
occupied lay outside their ancestral potential range, because local
adaptation turned unsuitable sites into suitable ones. A potential range
estimated from the ancestral niche can thus misjudge both where a
species should be and where it is.

The design of these examples, switching one process off and comparing,
is the one Cabral, Wiegand & Kreft (2019) used to weigh the processes of
their eco-evolutionary island model, BioGEEM, a stochastic, grid-based
model that combines metabolic constraints, demography, dispersal,
competition, mutation, speciation and geo-climatic dynamics. Cabral,
Valente & Hartig (2017) argued that mechanistic models in macroecology
should be flexible and modular so that different theories can be
expressed and contrasted. The approaches differ in grain, however. The
model of Cabral & Kreft (2012) simulates stage-structured populations on
a grid, with demographic rates and carrying capacity following metabolic
constraints. comdynamite follows the means and variances of populations
in discrete time with a quantitative-genetic approximation (constant G,
Gaussian phenotypes), which makes analytical expectations available,
such as the drift of the means at G/N_e per generation, and keeps the
runs fast enough for replicated designs.

## Limitations of the population engine

The genetic variance is constant: G does not evolve, is not eroded by
drift or selection, and is not restored by mutation, so the model does
not capture changes in evolvability. Phenotypes are Gaussian around the
population mean, and populations of the same species do not differ in G.
With several traits, environments are static and speciation is not yet
available;
[`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)
takes a single trait. The patterns above come from single runs and
should be interpreted as illustrations of mechanisms.

## The individual-based engine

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
are not proportional to the phenotypic ones. This section describes the
settings and reports their validation, with criteria fixed before
running (`data-raw/validation_individuals_mv.R`). All data are
simulated.

### The settings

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

### Criteria and results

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

### A difference between the engines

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

### Using the settings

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

## References

Cabral, J. S., & Kreft, H. (2012). Linking ecological niche, community
ecology and biogeography: insights from a mechanistic niche model.
*Journal of Biogeography*, 39, 2212–2224.
<https://doi.org/10.1111/jbi.12010>

Cabral, J. S., Valente, L., & Hartig, F. (2017). Mechanistic simulation
models in macroecology and biogeography: state-of-art and prospects.
*Ecography*, 40, 267–280. <https://doi.org/10.1111/ecog.02480>

Cabral, J. S., Wiegand, K., & Kreft, H. (2019). Interactions between
ecological, evolutionary and environmental processes unveil complex
dynamics of insular plant diversity. *Journal of Biogeography*, 46,
1582–1597. <https://doi.org/10.1111/jbi.13606>

Lande, R. (1976). Natural selection and random genetic drift in
phenotypic evolution. *Evolution*, 30, 314–334.
<https://doi.org/10.1111/j.1558-5646.1976.tb00911.x>

Lande, R. (1979). Quantitative genetic analysis of multivariate
evolution, applied to brain:body size allometry. *Evolution*, 33,
402–416. <https://doi.org/10.1111/j.1558-5646.1979.tb04694.x>

Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., &
Vanoverbeke, J. (2019). Regional neutrality evolves through local
adaptive niche evolution. *Proceedings of the National Academy of
Sciences*, 116, 2612–2617. <https://doi.org/10.1073/pnas.1808615116>

Urban, M. C., & De Meester, L. (2009). Community monopolization: local
adaptation enhances priority effects in an evolving metacommunity.
*Proceedings of the Royal Society B*, 276, 4129–4138.
<https://doi.org/10.1098/rspb.2009.1382>
