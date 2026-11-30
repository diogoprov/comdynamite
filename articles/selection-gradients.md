# Measuring selection on simulated individuals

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

## The design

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
of individuals measured per population. Notice that the cloud around the
1:1 line narrows for the linear gradient, whereas the quadratic one
remains dominated by noise.](selection_recovery.gif)

Estimated against true gradients for 600 populations, for each number of
individuals measured per population. Notice that the cloud around the
1:1 line narrows for the linear gradient, whereas the quadratic one
remains dominated by noise.

## How many individuals to measure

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

## Many populations or many individuals?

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

## Rates of evolution and the strength of selection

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

## Summary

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
individuals.

## References

Gorné, L. D., Hendry, A. P., Pelletier, F., Sanderson, S., Correa, C.,
Arias, M. B., et al. (2025). PROCEED v6.1: Phenotypic rates of change
evolutionary and ecological database. *Ecology*, 106, e70009.
<https://doi.org/10.1002/ecy.70009>

Gotanda, K. M., & Gorné, L. D. (2022). Phenotypic Rates of Change
Evolutionary and Ecological Database (version 6.2) \[Data set\].
Borealis. <https://doi.org/10.5683/SP3/NXSL3Q>

Lande, R., & Arnold, S. J. (1983). The measurement of selection on
correlated characters. *Evolution*, 37, 1210–1226.
<https://doi.org/10.1111/j.1558-5646.1983.tb00236.x>

Morrissey, M. B. (2016). Meta-analysis of magnitudes, differences and
variation in evolutionary parameters. *Journal of Evolutionary Biology*,
29, 1882–1904. <https://doi.org/10.1111/jeb.12950>
