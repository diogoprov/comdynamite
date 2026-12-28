# Imperfect detection of a community

Turns the true abundances of a simulation into what a survey would
record. Each individual is detected in each of `visits` visits with
probability `detection`, independently, so the count of a species at a
site in a visit is binomial and a species with more individuals is more
likely to be found, as in the models of Royle & Nichols (2003) and Royle
(2004). The record keeps the largest count over visits, or only whether
the species was detected. The same applies to every step of `series`,
with new visits at each step. Use it inside `simulate` in
[`abc_table()`](https://provetelab.org/comdynamite/reference/abc_table.md),
with `detection` drawn from a prior, so that the reference table carries
the same observation error as the data.

## Usage

``` r
observe_detection(
  x,
  detection,
  visits = 3,
  record = c("counts", "presence", "visits"),
  availability = 1,
  step_availability = 1
)
```

## Arguments

- x:

  An `mc_sim` object or an
  [`mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
  object with true abundances.

- detection:

  Probability that an individual is detected in a visit, between 0 and
  1: one number, or one per species, named by species.

- visits:

  Number of visits to each site, 1 or more: one whole number for every
  site and step; a vector with one value per recorded step (the third
  dimension of `series`), for surveys of unequal effort; or a matrix of
  sites x recorded steps. Sites and steps are matched by name when both
  have names. `comm`, the community at the end, is surveyed with the
  visits of the last recorded step. A site that was not surveyed at a
  step is not a site where nothing was found: set its record to `NA`
  afterwards rather than giving it 0 visits.

- record:

  `"counts"` for the largest count over visits, `"presence"` for
  detected at least once (1) or not (0), or `"visits"` for the largest
  count and, in addition, the count of each visit.

- availability:

  Probability that a species present in a site is available (for example
  calling or active) in a visit, between 0 and 1: one number, or one per
  species, named by species. 1, the default, for always available.

- step_availability:

  Probability that a species present in a site is available in a step,
  for all its visits, between 0 and 1: one number, one per species named
  by species, or a matrix of sites x species (columns named by species,
  or in their order). 1, the default, for always available.

## Value

An
[`mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
object with the recorded `comm` and `series`, and the attribute
`detection`, a list with `detection`, `visits`, `record`, `availability`
and `step_availability`. With `record = "visits"`, it also has
`comm_visits`, an array of sites x species x visits, and, when there is
a `series`, `series_visits`, an array of sites x species x recorded
steps x visits, with as many visits as the largest number in `visits`
and `NA` for the visits beyond the number of a site at a step.
Subsetting with `[` keeps them.

## Details

With per-individual detection alone, a population of tens of individuals
is found in almost every visit. Many taxa surveyed by calling or
activity, such as anurans, are missed mostly because the species is not
active on a given night. `availability` adds that step: in each visit,
each species present in a site is available with probability
`availability`, independently among sites, species and visits, and only
then are its individuals detected, as in models that separate
availability from detection (e.g. Chandler et al. 2011). With \\N\\
individuals, detection \\p\\, availability \\a\\ and \\V\\ visits, a
species is recorded with probability \\1 - (1 - a (1 - (1 - p)^N))^V\\.
With `availability = 1`, the default, no random number is drawn for it,
and results are as before for a seed.

`step_availability` is availability shared by all the visits of a step,
such as a population that does not breed at a pond in a season
(temporary emigration in robust-design occupancy models, e.g. Kendall et
al. 1997). In each surveyed step, each species of each site is available
with probability \\\phi\\ = `step_availability`, once for all the
visits, independently among sites, species and steps, and recorded as 0
when it is not. A species is then recorded in a step with probability
\\\phi \[1 - (1 - a (1 - (1 - p)^N))^V\]\\. These absences are
reversible and observational: the true abundances are not changed, so
they do not feed back into the dynamics, unlike the extinctions of a
simulation. With `step_availability = 1`, the default, no random number
is drawn for it.

With a vector or a matrix of `visits`, visits are drawn for all sites up
to the largest number of the step, and those beyond the number of a site
are dropped, so the same number everywhere gives the run of one whole
number.

With `record = "visits"`, `comm` and `series` are the largest counts, as
with `"counts"` and the same for a seed, and the counts of each visit
are kept as well, for statistics that need them, such as the fraction of
visits in which a species recorded at a site was detected.
`step_availability` is still drawn once per site, species and step and
shared by all the visits of the step, which repeated calls with
`visits = 1` would not do.

## References

Royle, J. A., & Nichols, J. D. (2003). Estimating abundance from
repeated presence–absence data or point counts. *Ecology*, 84, 777–790.
[doi:10.1890/0012-9658(2003)084\[0777:EAFRPA\]2.0.CO;2](https://doi.org/10.1890/0012-9658%282003%29084%5B0777%3AEAFRPA%5D2.0.CO%3B2)

Chandler, R. B., Royle, J. A., & King, D. I. (2011). Inference about
density and temporary emigration in unmarked populations. *Ecology*, 92,
1429–1435. [doi:10.1890/10-2433.1](https://doi.org/10.1890/10-2433.1)

Kendall, W. L., Nichols, J. D., & Hines, J. E. (1997). Estimating
temporary emigration using capture–recapture data with Pollock's robust
design. *Ecology*, 78, 563–578.
[doi:10.1890/0012-9658(1997)078\[0563:ETEUCR\]2.0.CO;2](https://doi.org/10.1890/0012-9658%281997%29078%5B0563%3AETEUCR%5D2.0.CO%3B2)

Royle, J. A. (2004). N-mixture models for estimating population size
from spatially replicated counts. *Biometrics*, 60, 108–115.
[doi:10.1111/j.0006-341X.2004.00142.x](https://doi.org/10.1111/j.0006-341X.2004.00142.x)

## See also

Other inference:
[`abc_calibrate()`](https://provetelab.org/comdynamite/reference/abc_calibrate.md),
[`abc_choose()`](https://provetelab.org/comdynamite/reference/abc_choose.md),
[`abc_cv()`](https://provetelab.org/comdynamite/reference/abc_cv.md),
[`abc_diagnose()`](https://provetelab.org/comdynamite/reference/abc_diagnose.md),
[`abc_fit()`](https://provetelab.org/comdynamite/reference/abc_fit.md),
[`abc_ppc()`](https://provetelab.org/comdynamite/reference/abc_ppc.md),
[`abc_recovery()`](https://provetelab.org/comdynamite/reference/abc_recovery.md),
[`abc_sequential()`](https://provetelab.org/comdynamite/reference/abc_sequential.md),
[`abc_table()`](https://provetelab.org/comdynamite/reference/abc_table.md),
[`fold_summarise()`](https://provetelab.org/comdynamite/reference/fold_summarise.md),
[`nobs.mc_node_test()`](https://provetelab.org/comdynamite/reference/nobs.mc_node_test.md),
[`phylo_probabilities()`](https://provetelab.org/comdynamite/reference/phylo_probabilities.md),
[`plot.mc_abc_choice()`](https://provetelab.org/comdynamite/reference/plot.mc_abc_choice.md),
[`plot.mc_abc_fit()`](https://provetelab.org/comdynamite/reference/plot.mc_abc_fit.md),
[`spatial_folds()`](https://provetelab.org/comdynamite/reference/spatial_folds.md)

## Examples

``` r
tree <- treeshapesim::sim_tree_shape(8)
sim <- simulate_metacommunity(landscape_grid(side = 4), species_traits(tree, 0.5),
                              competition_matrix(tree, "none"), dispersal = 0.05,
                              n_steps = 40)
seen <- observe_detection(sim, detection = 0.1, visits = 3)
c(true = sum(sim$abundance > 0), recorded = sum(seen$comm > 0))
#>     true recorded 
#>       84       59 
# the fraction of visits with a detection, where the species was recorded
seen <- observe_detection(sim, detection = 0.1, visits = 3, record = "visits")
found <- apply(seen$comm_visits > 0, 1:2, mean)
mean(found[seen$comm > 0])
#> [1] 0.7916667
```
