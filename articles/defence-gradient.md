# Defence along a gradient of resource supply

Guariento et al. (2026) modelled a prey that allocates a fraction x of
its effort to consuming a resource and the rest to defence against a
predator. A prey with allocation x eats the resource at rate g x and is
eaten at rate f x^\alpha. When the trade-off is weak (\alpha \> 1),
evolution leads to a single continuously stable strategy x^\*, which
becomes more defended as the carrying capacity of the resource K
increases, and evolution removes the coexistence among phenotypes that
ecology alone would allow. Their model has a single patch. Here we asked
whether dispersal along a gradient of resource supply keeps the
variation in defence that evolution removes within each patch. The
ingredients are
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
with `trait_attack`, which lets attack rates depend on an evolving
trait, and
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md).
Both reproduce the singular strategies of the article in a single patch
(scripts `data-raw/validation_guariento2026.R` and
`data-raw/validation_adaptive_dynamics.R`). The script of this article
is `data-raw/spatial_guariento2026.R`.

## The model

Ten patches form a chain, with K rising from 5 to 50 on a log scale.
Each patch holds the diamond web of the article, with the parameters of
their Table S1 and \alpha = 2: a logistic resource, the prey and one
predator, with linear responses. The resource does not move. The prey
disperses to the neighbouring patches at rate d_N, and the predator
either at the same rate (d_P = d_N) or not at all (d_P = 0). Without
dispersal, the allocation that evolution reaches in each patch is the
local singular strategy, from 0.75 at K = 5 to 0.08 at K = 50. We used
two versions of the prey:

- **Quantitative genetics:** one population per patch, whose mean
  allocation evolves by selection along the gradient of the per capita
  growth rate, with a constant genetic variance.
- **Clones:** 25 fixed phenotypes, from x = 0.04 to 1, present in every
  patch and replenished by a very small rain of individuals. The
  variance of x among the clones, weighted by biomass, measures the
  variation in defence within a patch (local) and over the whole chain
  (regional).

Prey dispersal ranged from 0 to 0.2 per unit of time. Four criteria were
fixed before the runs:

- D1, without dispersal, the evolved allocation is within 0.03 of the
  local singular strategy in every patch;
- D2, the variance of the allocation among patches falls, and its mean
  distance from the local singular strategy rises, as dispersal
  increases;
- D3, without dispersal, the local variance among clones is below 0.001;
- D4, at an intermediate dispersal (0.001 to 0.01 per unit of time), the
  local variance exceeds 0.01 in at least half of the patches, and the
  regional variance is lower at the highest dispersal than at the
  intermediate one.

D1 and D3 passed, and D2 and D4 failed. After seeing the results, we
extended the grid to a dispersal of 2 per unit of time. This extension
is post hoc and is reported as such below.

## Gene flow and local adaptation

Without dispersal, each population evolved to its local singular
strategy, within 0.002 on average (Fig. 1). As dispersal increased, the
variance of the allocation among patches fell monotonically, from 0.049
without dispersal to 0.021 at d_N = 0.2 and 0.0004 at d_N = 2 when the
predator also dispersed. The mean distance from the local singular
strategy rose from 0.003 at d_N = 0.01 to 0.069 at d_N = 0.2. D2 failed
only because that distance fell slightly at the lowest rates (0.0020
without dispersal and 0.0016 at d_N = 0.001), a difference that seems
too small to matter. The populations did not converge on the mean of the
local optima. At high dispersal, the whole chain became as defended as
the most productive patches, with x near 0.15 everywhere. Productive
patches hold most of the prey, so gene flow seems to run mostly from
them into the poor patches, and the poor patches end up more defended
than their own optimum. The patch at K = 50, at the end of the chain,
became less defended than its optimum, since it receives genes from only
one, poorer, neighbour.

![Evolved allocation to consumption along the gradient of carrying
capacity, for four rates of prey dispersal. Notice that with high
dispersal the poor patches become as defended as the productive ones,
rather than converging on the mean of the local optima. Rates of 2 per
unit of time are post hoc.](defence_qg.png)

Evolved allocation to consumption along the gradient of carrying
capacity, for four rates of prey dispersal. Notice that with high
dispersal the poor patches become as defended as the productive ones,
rather than converging on the mean of the local optima. Rates of 2 per
unit of time are post hoc.

## Variation in defence within patches

Without dispersal, a single clone dominated each patch, the one closest
to the local singular strategy, and the local variance was 0.0002 (Fig.
2). Dispersal increased the local variance, because each patch received
clones adapted to other levels of resource supply and kept them as sink
populations. Over the range fixed in advance, however, the local
variance only rose: it was 0.004 at d_N = 0.01, below the threshold of
D4, and 0.014 to 0.019 at d_N = 0.2. The regional variance did not fall,
so D4 failed. In the post hoc extension, the local variance peaked at
d_N = 0.2 when the predator also dispersed and at d_N = 0.5 when it did
not, and then declined. The relationship has the expected hump shape,
but the peak lies at a dispersal about 20 times higher than we
anticipated.

After D4 failed, we proposed an explanation and tested it with new
criteria fixed before running (script
`data-raw/spatial_guariento2026_d5.R`). With clones, a patch keeps the
phenotypes of other patches as sink populations, at a share that should
depend on the ratio between dispersal and the deficit in growth rate of
an immigrant phenotype. On the chain of 10 patches, the optimal
phenotype of a neighbour grows about 0.019 per unit of time more slowly
than the local one, which would place the peak of local variance near
the rates we observed. With 20 patches over the same range of K, that
deficit falls to about a quarter, so the peak should move to lower
dispersal. We predicted (D5a) that the peak would fall by a factor of 2
to 8, and (D5b) that with 20 patches the regional variance would
collapse at high dispersal only when the predator dispersed. D5b passed:
the regional variance fell from 0.008 to 0.003 when the predator
dispersed and did not fall when it stayed put. D5a failed, and in the
opposite direction: with 20 patches the peak moved to higher dispersal,
from 0.2 to 0.5 when the predator dispersed and from 0.75 to the end of
the grid (2) when it did not. The explanation by the deficit of a
neighbouring phenotype alone is therefore refuted. A possible reason,
which we did not test, is that with more patches the same dispersal rate
per patch moves genes over a shorter stretch of the gradient, so that
homogenising the chain requires more dispersal. In agreement with this,
the local variance at each low rate of dispersal was about half as large
with 20 patches as with 10 (0.0018 against 0.0036 at d_N = 0.01).

We then tested this reason, again with criteria fixed before running
(script `data-raw/spatial_guariento2026_scale.R`), on chains of 10, 20
and 40 patches over the same range of K. If the spatial scale of
dispersal alone explains the shift, the curves should coincide among
chains once dispersal is expressed per unit of the gradient, as
d\\(\Delta/\Delta\_{10})^p, where \Delta is the step between
neighbouring patches. We compared a linear scaling (p = 1, gene flow
across a fixed stretch of the gradient) with a diffusive one (p = 2, the
diffusion coefficient of a stepping-stone chain). For a scaling to be
supported, the rescaled peak of the local variance (S1) and the rescaled
dispersal at which the regional variance falls to half (S2) had to agree
within a factor of 1.5 between every pair of chains. The chain of 40
patches had not been run before the criteria were written. Neither
scaling passed both criteria, so the explanation is rejected. The
regional variance, however, followed the diffusive scaling closely: its
half-point was at d_N = 0.41, 1.66 and 6.96 with 10, 20 and 40 patches,
which corresponds to exponents of 1.87 to 1.99, and S2 passed with p =
2. The peak of the local variance did not: with p = 2 the pairs
including 40 patches agreed, but the pair of 10 and 20 patches differed
by a factor of 1.6 to 1.7, and the exponents fitted to the peaks ranged
from 1.3 to 2.6. The height of the peak also fell with the number of
patches when the predator dispersed (0.014, 0.011 and 0.009), so the
local variance does not approach a limit that is independent of the
spacing of patches. When the predator stayed put, the local variance had
a broad plateau rather than a sharp peak, which leaves the position of
the peak poorly determined. Our interpretation, which we did not test,
is that the regional variance depends on the diffusive scale of
dispersal, whereas the local variance also depends on the difference
between the phenotypes of neighbouring patches, which shrinks as the
patches become closer.

![Variance of the allocation among clones, weighted by biomass, within
patches (mean over patches) and over the whole chain, against prey
dispersal. Notice that the regional variance collapses at high dispersal
only when the predator also disperses. Rates above 0.2 per unit of time
are post hoc.](defence_variance.png)

Variance of the allocation among clones, weighted by biomass, within
patches (mean over patches) and over the whole chain, against prey
dispersal. Notice that the regional variance collapses at high dispersal
only when the predator also disperses. Rates above 0.2 per unit of time
are post hoc.

The movement of the predator decided what happened at the scale of the
whole chain. When the predator dispersed as fast as the prey, high
dispersal homogenised the chain, and the regional variance fell from
0.008 to 0.0003. When the predator stayed put, the regional variance did
not fall even at d_N = 2, and the local variance remained high. Our
interpretation, which we did not test, is that a sedentary predator
keeps densities that differ among patches, so the selection on defence
keeps differing as well, whereas a mobile predator spreads its pressure
evenly and removes the gradient of selection. McPeek et al. (2024)
showed, in simple food webs, that dispersal shifts local abundances away
from those favoured by local conditions, and that the size of these
shifts depends on how each interacting species disperses, which is
consistent with the decisive role of predator movement here.

![Share of prey biomass held by each clone along the gradient, over the
first 1500 units of time, without dispersal and with a prey dispersal of
0.2 per unit of time, with and without dispersal of the predator.
Crosses mark the singular strategy of an isolated
patch.](defence_clones.gif)

Share of prey biomass held by each clone along the gradient, over the
first 1500 units of time, without dispersal and with a prey dispersal of
0.2 per unit of time, with and without dispersal of the predator.
Crosses mark the singular strategy of an isolated patch.

## Summary

Along a gradient of resource supply, dispersal maintained variation in
defence that evolution removes within a patch, but only at rates of
dispersal far higher than we expected. Gene flow also made poor patches
more defended than their local optimum, since it came mostly from the
productive patches. Whether variation in defence survives at the scale
of the region depends on the predator: it was lost when the predator
moved as fast as the prey, and kept when the predator stayed put. The
position of the peak of local variation depended on the number of
patches in a way our first explanation did not predict. The regional
variance followed a diffusive scaling of dispersal with the spacing of
patches, but the local variance did not follow any single scaling. These
results come from chains of ten to forty patches, one trade-off shape
(\alpha = 2) and deterministic dynamics, and they extend the
single-patch model of Guariento et al. (2026), which did not consider
space.

## References

Guariento, R. D., Meirelles-Pereira, F., da Rocha Gripp, A., Santangelo,
J. M., Carneiro, L. S., & Caliman, A. (2026). Defense-competition
trade-offs shape prey eco-evolutionary dynamics across environmental
gradients. *Ecology*, 107, e70518. <https://doi.org/10.1002/ecy.70518>

McPeek, M. A., Resetarits, W. J., & Holt, R. D. (2024). The evolution of
passive dispersal versus habitat selection have differing emergent
consequences in metacommunities. *Philosophical Transactions of the
Royal Society B*, 379, 20230126.
<https://doi.org/10.1098/rstb.2023.0126>
