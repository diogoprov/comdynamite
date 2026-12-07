# Sampling individuals: selection and the wright

Several questions about trait variation can only be answered with
measured individuals, and a simulation in which the adaptive landscape,
the dispersal kernel, and the genetic means are known shows what those
measurements can recover. This article covers three studies of
individuals drawn from simulated populations with
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md).
The first asks whether the selection gradients of Lande & Arnold (1983)
recover the fitness function of the simulation and how many individuals
that takes. The second asks whether the wright of Richardson et
al. (2014), computed with
[`wright()`](https://provetelab.org/comdynamite/reference/wright.md) and
[`kernel_sigma()`](https://provetelab.org/comdynamite/reference/kernel_sigma.md),
identifies the process behind a divergence. The third uses
[`population_stats()`](https://provetelab.org/comdynamite/reference/population_stats.md)
and
[`abc_recovery()`](https://provetelab.org/comdynamite/reference/abc_recovery.md)
to ask which sampling designs make the genetic parameters of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
recoverable, as a starting point to plan a field study.

## Measuring selection on simulated individuals

Lande & Arnold (1983) showed how to estimate the strength of selection
from measurements of individuals: the linear gradient \beta is the slope
of relative fitness on a standardised trait, and the quadratic gradient
\gamma is twice the coefficient of the squared trait in the same
regression. In comdynamite, the adaptive landscape of a simulation is
known: the fitness of an individual with phenotype z in a site with
environment E follows the Gaussian niche of
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md),
r\_{max} \exp(-(E - z)^2 / 2\sigma^2). We asked whether the gradients
can be recovered from individuals sampled from simulated populations,
and how many individuals per population that takes. The script is
`data-raw/selection_gradients.R`.

### The design

We ran 20 simulations with one evolving trait on a grid of 36 sites with
eight species, in an environment that warms by 0.1 per step for 200
steps, so that populations lag behind their optimum. The niche breadth
was \sigma = 15, the genetic variance G = 4 and the environmental
variance V_E = 1, so the phenotypic variance was P = 5. From each
population, `sample_individuals(source = "evolution")` drew n
individuals (25, 50, 100, 200 or 400), keeping only populations with at
least n individuals, and each individual left a Poisson number of
offspring with mean equal to its growth rate. For a normal phenotype
under Gaussian selection, the true gradients in units of phenotypic
standard deviations are \beta = \frac{E - \bar z}{\sigma^2 + P}\sqrt{P},
\qquad \gamma = \left(\frac{(E - \bar z)^2}{(\sigma^2 + P)^2} -
\frac{1}{\sigma^2 + P}\right) P, where \bar z is the mean phenotype of
the population. Populations deep in a sink, with an expected mean
fitness below 0.5, were left out by a rule based on these true values
(412 of 15904). Three criteria were fixed before the runs:

- L1, with at least 100 individuals, the mean error of \beta is within
  10% of its mean absolute value;
- L2, with at least 100 individuals, the 95% interval of \beta covers
  the true value in 90% to 98% of the populations;
- L3, for n = 400, the same for \gamma, with a tolerance of 20% for the
  error.

All three passed, and each was met already with 25 individuals per
population. The mean error of \beta was below 0.001, against a mean
absolute value of 0.06 to 0.08, the mean error of \gamma was below
0.004, and the intervals covered the true values in 94.6% to 96.5% of
the populations. The regression of Lande & Arnold is therefore unbiased
and well calibrated for these populations, as expected for normal
phenotypes.

![Estimated against true gradients for 600 populations, for each number
of individuals measured per population (columns). Notice that the cloud
around the 1:1 line narrows for the linear gradient, whereas the
quadratic one remains dominated by noise.](selection_recovery.png)

Estimated against true gradients for 600 populations, for each number of
individuals measured per population (columns). Notice that the cloud
around the 1:1 line narrows for the linear gradient, whereas the
quadratic one remains dominated by noise.

### How many individuals to measure

Unbiased estimates can still be too imprecise to be useful, so after the
criteria we computed the power to detect each gradient, a post hoc
analysis (Fig. 1). Selection in these populations was weak, with a
median \|\beta\| of 0.06, and \beta differed from zero in 10% of the
populations with 25 individuals and in 56% with 400. For populations
under stronger selection (\|\beta\| \> 0.1), the power rose from 18% to
98%, and reached 0.8 with about 200 individuals. The quadratic gradient
was detected in 5% to 7% of the populations at every n, the rate of
false positives. Here the true \gamma was about -0.02, because the niche
is much wider than the phenotypic variation (\sigma^2 = 225 against P =
5), and the curvature of fitness over the range of phenotypes of a
population is slight. In populations far from their optimum, \gamma even
becomes positive, since the population sits on the convex tail of the
Gaussian, which shows that a positive quadratic gradient need not mean
disruptive selection.

![Share of populations in which each gradient differed from zero,
against the number of individuals measured per population (post hoc).
The linear gradient is shown for all populations and for those under
stronger selection.](selection_power.png)

Share of populations in which each gradient differed from zero, against
the number of individuals measured per population (post hoc). The linear
gradient is shown for all populations and for those under stronger
selection.

### Many populations or many individuals?

Field studies of selection along a gradient, such as one of
urbanisation, ask how \beta changes along the gradient rather than
whether it differs from zero in each population. We compared designs
with the same budget of 2000 individuals whose fitness is measured,
split into 80 populations of 25 individuals, 40 of 50, 20 of 100, 10 of
200 or 5 of 400 (script `data-raw/selection_design.R`). One species
occupied a grid of 100 sites whose environment warmed faster towards one
end of a gradient, with a random component per site, so that \beta rose
along the gradient (a slope of about 0.13) but also varied for other
reasons. The slope was estimated in two stages, by regressing the \beta
estimated in each population on its position along the gradient. Three
criteria were fixed before the runs: no design biased by more than 10%,
power falling from many to few populations, and intervals with 90% to
98% coverage. All three passed.

The power to detect the slope fell from 93% with 80 populations of 25
individuals to 82% with 20 of 100 and 32% with 5 of 400 (Fig. 2), and
its error rose accordingly. The estimates of single populations with 25
individuals were rarely different from zero, as shown above, but their
noise averages out in the regression across populations, whereas few
populations leave the variation of \beta unrelated to the gradient
poorly averaged and few degrees of freedom. In this comparison a
population cost no more than its individuals; when visiting a population
has a fixed cost of its own, as is usual in the field, the best design
moves towards fewer populations, and the script can be changed to
include that cost.

![Power to detect the slope of the linear selection gradient along an
environmental gradient, and the error of its estimate, for five ways of
splitting 2000 individuals among populations.](selection_design.png)

Power to detect the slope of the linear selection gradient along an
environmental gradient, and the error of its estimate, for five ways of
splitting 2000 individuals among populations.

### Rates of evolution and the strength of selection

The median \|\beta\| of these populations, 0.06, is close to the mean of
0.090 (95% interval 0.076 to 0.108) that Morrissey (2016) estimated for
directional selection gradients in natural populations. The rate of
evolution that the warming asks for is not: 0.1 per step is 0.045
haldanes, above the 99th percentile of the rates of PROCEED v6.2
measured over 100 to 1000 generations, whose median is 0.0036 (Gotanda &
Gorné 2022; Gorné et al. 2025; script `data-raw/proceed_calibration.R`).
Under an optimum that moves at a steady rate, the breeder’s equation
sets the lag at which the standardised \beta equals the rate in haldanes
divided by the heritability, here 0.8, so a realistic rate should give
much weaker selection. We ran both analyses again with the environment
warming at 0.0085 per step (0.0038 haldanes), with criteria fixed before
the runs.

The gradients were again recovered without bias and with nominal
coverage, now from 25 individuals for \beta and 50 for \gamma. The
median \|\beta\| fell to 0.027, not to the 0.005 that warming alone
would give, which suggests that most of the remaining selection comes
from dispersal into sites far from the optimum of a species. Along the
gradient, the slope of \beta fell to 0.014 and was detected in only 6%
to 8% of the samplings in every design, close to the rate of false
positives, so the advantage of many populations disappeared together
with the signal. Read the other way, the median rate of PROCEED combined
with the mean \|\beta\| of Morrissey (2016) would require a heritability
near 0.04 if selection kept its direction for hundreds of generations;
that typical selection does not translate into the evolution it predicts
seems more likely than such low heritabilities, but this comparison
cannot tell why.

### Realised fitness in the individual-based engine

In the analyses above we drew the offspring of each measured individual
ourselves, from the niche of the model, so their recovery of \beta
tested the regression rather than the simulation. In the
individual-based engine,
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
each individual survives or dies and leaves offspring within the
simulation itself, and its snapshots record, for every individual, an
identifier, the environment of its microsite and its realised fitness
over the next time step: survival and offspring with selection on
survival, offspring and recruits with selection on fecundity. We
therefore asked whether the gradient estimated from this realised
fitness recovers the gradient of the fitness function of the engine, and
whether the analytic gradient above, which uses only the mean and
variance of the phenotypes, holds for populations of individuals (script
`data-raw/ibm_selection_gradients.R`).

One species was simulated on a grid of 36 sites whose environment rises
from 20 to 80 across the columns, with founders at its optimum of 50,
\sigma = 20, G = 4 and V_E = 4, so that the populations at the edges
start 30 units from their environment and then adapt. With selection on
survival, under the demography of Leibold et al. (2019) with an
environmental standard deviation of 2 among microsites, fitness was
survival over the next step, recorded at steps 10 to 500; with selection
on fecundity, under a lottery for the microsites, it was the number of
offspring, recorded at generations 1 to 50. From each recorded
population we drew 25, 50, 100 or 200 individuals, in 20 replicate
simulations per mode. The target was the same regression fitted to the
expected fitness of every individual in the population, given its
phenotype and, with selection on survival, its microsite; the analytic
gradient added the variance among microsites to \sigma^2 + P. Five
criteria, analogous to L1 to L3, were fixed before the runs: recovery
and coverage of \beta with at least 100 individuals in each mode, and a
mean difference between the analytic and the conditional gradient within
10% of the mean absolute gradient.

All five criteria were met, each from 25 individuals. With selection on
survival the mean error of \beta was at most 0.0013, against a mean
absolute gradient of 0.051, and the intervals covered the target in 91%
to 93% of the populations; with selection on fecundity the error was at
most 0.0022, against 0.110, with a coverage of 95% to 96%. The analytic
gradient matched the conditional one closely (correlations of 0.997 and
0.99997, mean differences below 0.0001), so the formulas of the
preceding sections describe these populations of individuals as well.
Survival over a single step, however, carried much less information than
a count of offspring. The power to detect \beta with 200 individuals was
25% with selection on survival and 67% with selection on fecundity, and,
in a comparison made after the results, 53% against 91% for populations
with \|\beta\| \> 0.1 (84% in the analysis above). The coverage slightly
below 95% with survival seems to come from fitting ordinary least
squares to a binary response. Selection weakened as the populations
adapted: the mean \|\beta\| fell from 0.109 at step 10 to 0.009 at step
500 with selection on survival, and from 0.123 to 0.088 over 50
generations with selection on fecundity.

![Gradients estimated from the realised fitness of 25 or 200 individuals
against the gradient of the fitness function of the engine, for 3600
populations per mode. Notice that the cloud narrows around the 1:1 line
much more with selection on fecundity, in which each individual
contributes a count of offspring rather than a single
survival.](ibm_selection_recovery.png)

Gradients estimated from the realised fitness of 25 or 200 individuals
against the gradient of the fitness function of the engine, for 3600
populations per mode. Notice that the cloud narrows around the 1:1 line
much more with selection on fecundity, in which each individual
contributes a count of offspring rather than a single survival.

The quadratic gradient was not tested. Its intervals covered the target
in 91% to 94% of the samples with selection on survival and 95% to 96%
with selection on fecundity, and it differed from zero in at most 14%.
Post hoc, the analytic \gamma was 12% more negative than the conditional
one with selection on survival, against 5% with selection on fecundity.
This seems to come from the covariance between phenotype and microsite
that survival builds among older adults, since the analytic formula
assumes that the optimum varies independently of the phenotype; we did
not test this explanation.

### Summary of the selection study

Selection gradients estimated from individuals sampled from comdynamite
simulations recover the adaptive landscape of the simulation without
bias, with intervals of the nominal coverage, from 25 individuals per
population. Detecting directional selection of the strength typical of
these populations takes about 200 individuals, and stabilising selection
from a wide niche was not detected with up to 400. To learn how
selection changes along a gradient, many populations with few
individuals each gave more power than few populations measured
intensively. These results come from one niche breadth, one phenotypic
variance and normal phenotypes with fitness that depends only on the
trait; a narrower niche would give a larger \gamma, and real data add
measurement error and fitness components that the regression does not
see. With rates of environmental change like the median of PROCEED,
selection along a gradient was too weak to be detected with 2000
individuals. In the individual-based engine, gradients estimated from
the fitness that individuals realise within the simulation recovered the
fitness function of the engine and matched the analytic gradient,
although a single episode of survival detected selection about half as
often as a count of offspring.

## What the wright can and cannot tell

Richardson et al. (2014) proposed the wright to compare the spatial
scale of divergence among species with different dispersal. It is the
difference between the mean traits of two populations, in pooled
standard deviations, divided by the distance between them in dispersal
neighbourhoods, whose radius is twice the axial standard deviation
\sigma of dispersal distances for a normal kernel. Divergence between
populations closer than one neighbourhood radius is called
microgeographic. In the field, \sigma is rarely known, and the trait is
usually a phenotype rather than its genetic part, so a large wright
could come from local selection, from plasticity or from drift. In a
simulation, \sigma and the genetic means are known exactly. Here we
asked whether the phenotypic wright, with \sigma known, identifies the
process behind the divergence. The functions are
[`wright()`](https://provetelab.org/comdynamite/reference/wright.md) and
[`kernel_sigma()`](https://provetelab.org/comdynamite/reference/kernel_sigma.md),
and the scripts are `data-raw/wright_identifiability.R` and
`data-raw/wright_gene_flow.R`.

### The simulations

One species evolved for 300 steps in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
with
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
on a torus of 7 x 7 sites, and 20 individuals per population were
sampled with `sample_individuals(source = "evolution")`. We compared
four processes: no divergence; local selection along the environment
(genetic variance 20, niche width 20); plasticity without genetic
variance; and drift with founder effects, without selection. These were
crossed with the scale of the dispersal kernel (0.5, 1 and 2 cells), its
shape (exponential or Gaussian) and the landscape (a smooth environment
or one that changes from site to site), with 100 replicates of each of
the 48 cells. \sigma came from the kernel with
[`kernel_sigma()`](https://provetelab.org/comdynamite/reference/kernel_sigma.md).
A pilot set the strength of drift (`ne_ratio` 0.01) and the slope of the
reaction norm (0.15) so that the mean divergence, averaged over cells,
was similar to that under selection. For each replicate we computed, for
the phenotypes and for their genetic part, the median wright over the
1176 pairs of sites, the share of microgeographic pairs, and the partial
correlation between the divergence of each pair and its environmental
difference, given distance (the environmental association).

Four criteria were fixed before the full run:

- W1, without divergence, at most 5% of pairs are microgeographic in at
  least 95% of the replicates of every cell;
- W2, under selection, the wright exceeds the 95th percentile of the
  null in every cell, and more than 20% of pairs are microgeographic
  when the kernel scale is 1 cell or more;
- W3, the phenotypic wright does not separate selection from plasticity
  (AUC below 0.7), whereas the genetic wright does (AUC above 0.9), in
  every cell;
- W4, the phenotypic wright does not separate drift from selection (AUC
  below 0.7), whereas the wright and the environmental association
  together do (AUC of at least 0.8), in every cell.

W1 passed, and W2, W3 and W4 failed.

### The size of the wright depends on dispersal, not only on the process

No replicate without divergence had a microgeographic pair, and under
selection the wright exceeded the null in every replicate. W2 failed
only because, with a Gaussian kernel of scale 1, 11% to 12% of pairs
were microgeographic, below the threshold. W3 and W4 failed for a more
instructive reason (Fig. 1). Under selection, the median wright stayed
between 0.8 and 1.0 at every scale of the kernel. Under plasticity and
drift, it rose from 0.6 to 0.9 with the narrowest kernels to 1.3 to 1.4
with the widest. The phenotypic wright therefore separated the processes
in most cells, but in a direction that changed with dispersal:
plasticity gave the larger values with wide kernels and the smaller ones
with a narrow Gaussian kernel. The calibration matched the processes on
average, not within each cell, and a field study does not know where it
stands on this axis. A large wright alone thus says little about the
process. The genetic wright, which is not available in the field,
separated selection from plasticity perfectly in every cell.

![Median phenotypic wright of each replicate against the scale of the
dispersal kernel (median and interquartile range over 200 replicates,
both landscapes). Notice that which process gives the larger wright
depends on the kernel.](wright_magnitude.png)

Median phenotypic wright of each replicate against the scale of the
dispersal kernel (median and interquartile range over 200 replicates,
both landscapes). Notice that which process gives the larger wright
depends on the kernel.

The environmental association did separate the processes (Fig. 2). It
was near 0 under drift, 0.24 to 0.27 under selection and 0.91 under
plasticity (medians). Together with the wright, it separated drift from
selection in every cell (AUC 0.97 to 1), as W4 predicted. That it also
separated selection from plasticity (AUC 0.84 to 1) was not among the
criteria, and is reported as a post hoc result.

![Median phenotypic wright against the environmental association, one
point per replicate. Notice that the processes overlap on the vertical
axis but not on the horizontal one.](wright_association.png)

Median phenotypic wright against the environmental association, one
point per replicate. Notice that the processes overlap on the vertical
axis but not on the horizontal one.

### Why selection tracks the environment less than plasticity

After this run, we proposed that gene flow from sites with other
environments pulls locally adapted populations away from their optima,
whereas a plastic phenotype responds to its own site and pays no such
cost. We tested this with a second set of simulations and new criteria
fixed before running: selection with three niche widths (10, 20 and 40,
from strong to weak selection) and plasticity, at four rates of
emigration (0.001 to 0.3 per step), with the kernels and landscapes
above (50 replicates per cell). Besides the environmental association,
we computed from the true genetic means the slope of the genetic mean on
the environment, which is 1 for complete local adaptation. The criteria
were that, under selection, both the association and the slope fall at
each increase of emigration (H1); that the association under plasticity
varies by less than 0.1 across emigration (H2); that with almost no
dispersal and strong selection the association is at least 0.8 (H3); and
that at emigration 0.1 it rises with the strength of selection (H4).

H2 and H3 passed, and H1 and H4 failed (Fig. 3). The slope of the
genetic means fell at each increase of emigration in all 18
combinations, from 0.72 to 0.99 at 0.001 to 0.02 to 0.06 at 0.3, and the
association fell at every step above 0.01. Plasticity kept an
association of 0.90 to 0.92 at every rate. With almost no dispersal and
strong selection, the association under selection was 0.97, higher than
under plasticity. H1 failed because, with weak selection, the
association was lower at emigration 0.001 than at 0.01 in 7 of the 18
combinations; there, adaptation was incomplete (slope 0.71 to 0.84) and
fewer sites were occupied. H4 failed in the opposite direction to the
prediction: at emigration 0.1, the association was highest with the
weakest selection (0.45 to 0.79 with niche width 40, against 0.03 to
0.30 with 10), although the slopes were similar. We did not test why.
The hypothesis is thus supported in its main part: gene flow erodes the
match between local adaptation and the environment, and plasticity does
not pay this cost. The same erosion explains Fig. 1, since divergence
under selection fell from about 4 to 5 standard deviations to 0.3 to 0.9
as emigration rose, whereas under plasticity it stayed near 1.2.

![Environmental association and slope of the genetic means on the
environment against emigration, medians over replicates of all kernels
and landscapes. Notice that plasticity keeps its association at every
rate of emigration, whereas local adaptation loses
it.](wright_gene_flow.png)

Environmental association and slope of the genetic means on the
environment against emigration, medians over replicates of all kernels
and landscapes. Notice that plasticity keeps its association at every
rate of emigration, whereas local adaptation loses it.

![Mean phenotype of each site under local selection and under plasticity
for six rates of emigration (columns), on a landscape whose environment
changes from site to site (kernel scale 1). Values are standardised
within each panel, and the environment is shown on the left. Notice that
the selected phenotype stops mirroring the environment at high
emigration, whereas the plastic one does not.](wright_maps.png)

Mean phenotype of each site under local selection and under plasticity
for six rates of emigration (columns), on a landscape whose environment
changes from site to site (kernel scale 1). Values are standardised
within each panel, and the environment is shown on the left. Notice that
the selected phenotype stops mirroring the environment at high
emigration, whereas the plastic one does not.

### Summary of the wright study

With \sigma known exactly, the phenotypic wright detected divergence
well, but its size did not identify the process, because the ranking of
local selection, plasticity and drift changed with the scale and shape
of dispersal. The association between divergence and environmental
difference, given distance, separated drift from selection, and in these
simulations it also separated plasticity from selection, since gene flow
kept locally adapted populations from matching their environments while
plastic phenotypes matched them at any rate of dispersal. For field
data, these results suggest reporting the wright together with the
environmental association, and treating a large wright as evidence of
divergence at the scale of dispersal, not of adaptation. They come from
one species, a small torus that truncates the widest kernels,
deterministic selection without drift in the selection runs and a single
reaction norm, so the thresholds should not be interpreted as general.

## Planning a field study of trait variation

Incidence and abundances say little about the genetic parameters of the
evolutionary engine
([`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)),
so a study that wants to estimate them needs measured individuals. A
simulation study in
[`data-raw/abc_identifiability.R`](https://github.com/diogoprov/comdynamite/blob/main/data-raw/abc_identifiability.R)
asked which statistics of individuals, and which sampling designs, make
the genetic variance G, the ratio of effective to census size Ne/N and
the environmental variance V_E recoverable by
[`abc_recovery()`](https://provetelab.org/comdynamite/reference/abc_recovery.md),
with the same criterion as in
[`vignette("abc")`](https://provetelab.org/comdynamite/articles/abc.md)
(R² of at least 0.5 and coverage of the 90% interval of at least 0.85).
It used eight species on a 10 x 10 grid and 10,000 simulations per case,
in eight cases: a static or a warming environment; one G for every
population, or G of each population set by mutation, drift and selection
(`mutation_var`); and ancestral optima the same in every run, or drawn
from priors as they would be unknown for real species. The individuals
of each design were summarised with
[`population_stats()`](https://provetelab.org/comdynamite/reference/population_stats.md),
which takes the output of
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md)
or field measurements:

``` r

ind <- sample_individuals(sim, n = 10, source = "evolution", step = c(350, 400))
population_stats(ind, abundance = "abundance", step = "step", coords = coords)
```

With the means of the populations alone (their regression on the
environment), G was well recovered (R² 0.89 to 0.92), but V_E (0.15 to
0.45) and Ne/N (0.08 to 0.33) were not. The variance within populations
is what separates G from V_E: with it, V_E reached R² 0.72 to 0.78 with
one G and 0.94 to 0.96 with mutation, and the mutational variance, when
it was the parameter, rose from 0.64 to 0.71 to 0.82 to 0.91. Ne/N
stayed the hardest parameter. With the QST-like divergence beyond the
environment (Spitze 1993), the semivariance of neighbouring populations,
the relation of the residuals to population size and, with two surveys,
the change of the means between them (the basis of the temporal method,
Waples 1989), its R² rose to 0.34 to 0.61, and it met the criterion in
four of the eight cases with the richest design; it fell short under
warming with mutation in particular. Unknown optima did not lower the
recovery of G or Ne/N; their centre was recovered with R² 0.40 to 0.76
and their spread with 0.23 to 0.35 (one G) or 0.67 to 0.73 (mutation).

Among the designs, the number of populations mattered more than the
number of individuals in each. With 10 individuals at 20 of the 100
sites instead of at every occupied site, the R² of Ne/N fell from 0.29
to 0.52 to 0.18 to 0.38, and that of the mutational variance by 0.07 to
0.13; with 5 or 30 individuals per population instead of 10, the R²
changed by at most 0.08. A second survey 50 steps before the last raised
the R² of Ne/N by 0.10 and 0.11 in the static environment with one G,
and by 0.03 or less in the other cases.

Two further studies qualify the role of a second survey. When the
parameters were G and the strength of drift, G / (Ne/N), instead of G
and Ne/N
([`data-raw/abc_g_ne.R`](https://github.com/diogoprov/comdynamite/blob/main/data-raw/abc_g_ne.R)),
the strength of drift was recovered with R² 0.92 to 0.96 in every case,
but Ne/N computed from the two estimates was never better than its own
forest. Ten consecutive surveys, summarised by the change of population
means per generation (`temporal_step` in
[`population_stats()`](https://provetelab.org/comdynamite/reference/population_stats.md);
[`data-raw/abc_temporal_drift.R`](https://github.com/diogoprov/comdynamite/blob/main/data-raw/abc_temporal_drift.R)),
raised the R² of Ne/N by 0.07 at most over two surveys 50 steps apart.
Since drift per generation is proportional to G / Ne (Lande 1976), trait
means, even repeated in time, seem to inform the strength of drift
rather than Ne itself, which would need independent information on G,
such as a heritability estimated in a common garden.

With 200 pseudo-observations, differences of about 0.05 in R² are close
to the sampling error, so these are tendencies rather than rules, and
they hold for this simulator and these priors. A field study can use
them as a starting point: measure about ten individuals in as many
populations as possible along the environmental gradient, survey more
than once if the strength of drift matters, and run
[`abc_recovery()`](https://provetelab.org/comdynamite/reference/abc_recovery.md)
with its own simulator and design before going to the field.

## References

Gorné, L. D., Hendry, A. P., Pelletier, F., Sanderson, S., Correa, C.,
Arias, M. B., et al. (2025). PROCEED v6.1: Phenotypic rates of change
evolutionary and ecological database. *Ecology*, 106, e70009.
<https://doi.org/10.1002/ecy.70009>

Gotanda, K. M., & Gorné, L. D. (2022). Phenotypic Rates of Change
Evolutionary and Ecological Database (version 6.2) \[Data set\].
Borealis. <https://doi.org/10.5683/SP3/NXSL3Q>

Lande, R. (1976). Natural selection and random genetic drift in
phenotypic evolution. *Evolution*, 30, 314–334.
<https://doi.org/10.1111/j.1558-5646.1976.tb00911.x>

Lande, R., & Arnold, S. J. (1983). The measurement of selection on
correlated characters. *Evolution*, 37, 1210–1226.
<https://doi.org/10.1111/j.1558-5646.1983.tb00236.x>

Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., &
Vanoverbeke, J. (2019). Regional neutrality evolves through local
adaptive niche evolution. *Proceedings of the National Academy of
Sciences*, 116, 2612–2617. <https://doi.org/10.1073/pnas.1808615116>

Morrissey, M. B. (2016). Meta-analysis of magnitudes, differences and
variation in evolutionary parameters. *Journal of Evolutionary Biology*,
29, 1882–1904. <https://doi.org/10.1111/jeb.12950>

Richardson, J. L., Urban, M. C., Bolnick, D. I., & Skelly, D. K. (2014).
Microgeographic adaptation and the spatial scale of evolution. *Trends
in Ecology & Evolution*, 29, 165–176.
<https://doi.org/10.1016/j.tree.2014.01.002>

Spitze, K. (1993). Population structure in *Daphnia obtusa*:
quantitative genetic and allozymic variation. *Genetics*, 135, 367–374.
<https://doi.org/10.1093/genetics/135.2.367>

Waples, R. S. (1989). A generalized approach for estimating effective
population size from temporal changes in allele frequency. *Genetics*,
121, 379–391. <https://doi.org/10.1093/genetics/121.2.379>
