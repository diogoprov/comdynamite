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

After D4 failed, we tested two explanations for the position of the
peak, each with criteria fixed before running (scripts
`data-raw/spatial_guariento2026_d5.R` and
`data-raw/spatial_guariento2026_scale.R`). The first held that the share
of sink phenotypes in a patch depends on the deficit in growth rate of a
neighbouring phenotype, so that a chain of 20 patches should move the
peak to lower dispersal. The peak moved to higher dispersal instead,
from 0.2 to 0.5 when the predator dispersed, and this explanation was
refuted, although its second prediction passed: with 20 patches the
regional variance collapsed at high dispersal only when the predator
dispersed. The second explanation held that the shift reflects only the
spatial scale of dispersal, so that curves from chains of 10, 20 and 40
patches should coincide once dispersal is rescaled by the spacing of
patches. It was also rejected. However, the regional variance followed a
diffusive scaling closely, with its half-point at d_N = 0.41, 1.66 and
6.96 for 10, 20 and 40 patches, whereas the peak of the local variance
followed no single scaling. Our interpretation, which we did not test,
is that the regional variance depends on the diffusive scale of
dispersal, whereas the local variance also seems to depend on the
difference between the phenotypes of neighbouring patches. The full
account of both tests is kept in the repository, in
`dev/articles-archive/defence-gradient-full.Rmd`.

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

![Share of prey biomass held by each clone along the gradient at four
times, without dispersal (top row) and with a prey dispersal of 0.2 per
unit of time, with and without dispersal of the predator. Crosses mark
the singular strategy of an isolated patch. Notice that without
dispersal a single clone near the cross takes over each patch by time
1500, whereas with dispersal each patch keeps clones adapted to other
patches, and that most of the change happens before time
400.](defence_clones.png)

Share of prey biomass held by each clone along the gradient at four
times, without dispersal (top row) and with a prey dispersal of 0.2 per
unit of time, with and without dispersal of the predator. Crosses mark
the singular strategy of an isolated patch. Notice that without
dispersal a single clone near the cross takes over each patch by time
1500, whereas with dispersal each patch keeps clones adapted to other
patches, and that most of the change happens before time 400.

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
