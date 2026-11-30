# What the wright can and cannot tell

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

## The simulations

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

## The size of the wright depends on dispersal, not only on the process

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

## Why selection tracks the environment less than plasticity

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
as emigration rises, on a landscape whose environment changes from site
to site (kernel scale 1). Values are standardised within each panel.
Notice that the selected phenotype stops mirroring the environment at
high emigration, whereas the plastic one does not.](wright_maps.gif)

Mean phenotype of each site under local selection and under plasticity
as emigration rises, on a landscape whose environment changes from site
to site (kernel scale 1). Values are standardised within each panel.
Notice that the selected phenotype stops mirroring the environment at
high emigration, whereas the plastic one does not.

## Summary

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
reaction norm, so the thresholds should not be read as general.

## References

Richardson, J. L., Urban, M. C., Bolnick, D. I., & Skelly, D. K. (2014).
Microgeographic adaptation and the spatial scale of evolution. *Trends
in Ecology & Evolution*, 29, 165–176.
<https://doi.org/10.1016/j.tree.2014.01.002>
