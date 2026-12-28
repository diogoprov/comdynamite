# Clonal lineages that differ in dispersal propensity

Splits each species into clonal lineages that differ only in the
fraction of individuals that emigrate at each step, as in the model of
the evolution of dispersal of McPeek et al. (2024). There is no
mutation: the propensity of a species evolves by the change in the
frequencies of its lineages. The inputs of the engine are expanded into
blocks, so that the lineages of a species have the same growth rates,
compete with and eat the same species at the same rates, and so share
the per capita growth rate of the species in each site. The result goes
to
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
(`r`, `alpha`, `dispersal`, `species`, `initial`, `seed_mean`) and
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
(`attack`, `handling`, `efficiency`, `mortality`, `interference`), with
`dispersal_rule` for passive dispersal or habitat selection;
[`summary()`](https://rdrr.io/r/base/summary.html) gives the frequencies
of the propensities in the abundances of a run. The lineages cannot be
combined with `evolution` (see Limits).

## Usage

``` r
dispersal_lineages(
  species,
  propensity = seq(0, 1, 0.05),
  alpha = NULL,
  attack = NULL,
  handling = NULL,
  efficiency = NULL,
  mortality = NULL,
  interference = NULL,
  r = NULL,
  initial = NULL,
  traits = NULL,
  seed_mean = NULL
)
```

## Arguments

- species:

  Names of the species, without repeats.

- propensity:

  Dispersal propensities of the lineages, between 0 and 1 and without
  repeats: a vector for the same lineages in every species, or a list
  named by species with one vector for each. Two propensities of a
  species must differ in their first 10 significant digits.

- alpha:

  Optional competition matrix (species x species), 0 or more and without
  `NA`, named by species or in the order of `species`; a single value is
  returned as it is.

- attack:

  Optional attack rates, as in
  [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md):
  a matrix (species x species) or an array with one matrix per site, 0
  or more.

- handling, efficiency:

  Optional matrices like `attack`, 0 or more; single values are returned
  as they are.

- mortality, interference:

  Optional rates with one value per species, 0 or more, or, for
  `mortality`, a matrix of sites x species; single values are returned
  as they are.

- r:

  Optional matrix (sites x species) of growth rates, 0 or more.

- initial:

  Optional matrix (sites x species) of abundances at the start, 0 or
  more: the total of each species, divided equally among its lineages
  (see Conventions).

- traits:

  Optional data frame with one row per species, with all the species as
  row names or without row names, in the order of `species`. A tree in
  the attribute `tree` is rebuilt for the lineages (see Limits).

- seed_mean:

  Optional mean number of seeds of each species in each site, 0 or more:
  one value, or one per species (named by species or in their order). It
  is returned divided by the number of lineages of the species, for
  `seed_mean` of the engine (see Conventions).

## Value

A list of class `dispersal_lineages` with `lineages` (a data frame with
the `lineage`, its `species` and its `propensity`), `species` (the names
of the lineages, the species of the engine), `dispersal` (their
propensities) and each of the other arguments given, expanded to the
lineages.

## Details

With species \\s = 1, \dots, S\\, each split into \\L_s\\ lineages, the
engine receives \\\sum_s L_s\\ "species". Writing \\s(l)\\ for the
species of lineage \\l\\, every input is expanded in blocks:
\$\$\alpha'\_{lm} = \alpha\_{s(l)\\s(m)}, \quad a'\_{lm} =
a\_{s(l)\\s(m)}, \quad r'\_{il} = r\_{i\\s(l)}, \quad f'\_{il} =
f\_{i\\s(l)},\$\$ for the competition coefficients \\\alpha\\, the
attack rates \\a\\ (and likewise `handling` and `efficiency`), the
growth rates \\r\\ in site \\i\\ and the mortality \\f\\. The
coefficient of `interference` is expanded in the same way, \\c'\_l =
c\_{s(l)}\\, and the engine multiplies it by the abundance of the
species, not of the lineage: the interference term of lineage \\l\\ in
site \\i\\ is \\c\_{s(l)} \sum\_{m: s(m) = s(l)} N\_{im}\\, with \\m\\
over the lineages of its species. The lineages of a species therefore
compete with each other as individuals of one species do
(\\\alpha'\_{lm} = \alpha\_{ss}\\ when \\s(l) = s(m) = s\\), and the
block of `attack` among them is its diagonal value, which
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
requires to be 0. Since every term of the per capita growth rate depends
on the lineage only through its species, the lineages of a species have
the same per capita growth rate \\w\_{is}\\ in each site, whatever their
frequencies. The abundances at the start are \\N'\_{il}(0) =
N\_{i\\s(l)}(0) / L\_{s(l)}\\, and the mean number of seeds of a lineage
is that of its species divided in the same way.

The inputs returned carry the species of each lineage (see Limits), and
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
uses it wherever the species, not the lineage, is the unit: the
interference above; the losses of `extirpation`, of `disturbance` with a
`disturbance_sensitivity` below 1 and of the bank with
`bank_disturbance` of
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md),
which take one random draw per species and site, so that the lineages of
a species in a site are lost together; and the `threshold` of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
below which a population is set to 0, which is compared with the
abundance of the species in the site (all its lineages there are
removed, or none).

The lineages differ only in the propensity \\d_l\\, the `dispersal` of
the engine: at each step, lineage \\l\\ sends \\N\_{il} d_l\\ emigrants
out of site \\i\\ (their expected number; drawn at random in runs with
random draws, see `immigration` in
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)),
which survive with probability `disperser_survival` and settle according
to `dispersal_rule` (see
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)).
The frequency of lineage \\l\\ in its species changes because lineages
with different propensities end up distributed differently over sites
with different \\w\_{is}\\; there is no mutation and no new propensity
appears.

[`summary()`](https://rdrr.io/r/base/summary.html) gives, for a set of
sites \\A\\ (all of them, or one of the `groups`), the frequency \\p_l =
\sum\_{i \in A} N\_{il} / \sum\_{m: s(m) = s(l)} \sum\_{i \in A}
N\_{im}\\ (\\m\\ over the lineages of the species of \\l\\), the mean
propensity \\\bar d_s = \sum_l p_l d_l\\ and its variance \\\sum_l p_l
(d_l - \bar d_s)^2\\, with the sums over the lineages of species \\s\\.

**Assumptions.** Reproduction is clonal and the propensity is inherited
without error; the propensity has no cost other than
`disperser_survival` and does not depend on the site, the density or the
step; the lineages of a species are identical in everything else. The
other arguments are not checked here beyond their dimensions and names:
their admissible ranges are those of the function that receives them,
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
for `attack`, `handling`, `efficiency`, `mortality` and `interference`
(all 0 or more) and
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
for `r` (0 or more) and `initial` (0 or more; whole numbers in runs with
random draws, see Limits).

**Limits.** (i) `dispersal_rule = "habitat_selection"` works on expected
flows and needs `trophic` with `deterministic = TRUE`. (ii) The lineages
are the species of the engine, so every output counts lineages:
richness, diversity and the columns of the abundances refer to lineages,
and the abundances of a species are the sum of those of its lineages
(use [`summary()`](https://rdrr.io/r/base/summary.html)). (iii) In runs
with random draws each lineage is a separate population, so the
frequencies also change by drift among lineages, and a start that is not
a whole number per lineage is not valid there: give `initial` as a
multiple of the number of lineages. (iv) There is no evolution of other
traits: the engines
([`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
and
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md))
stop when `evolution` is given together with lineages. This is a design
decision: with `evolution` each "species" of the engine, here each
lineage, evolves its own genetic mean, so the lineages of a species
would diverge in their trait, stop sharing their per capita growth rate
and no longer be types of one species that differ only in dispersal.
Habitat selection itself works with `evolution` (see
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)):
each population then compares the sites by its own prospects, so that
lineages would be separate populations that no longer share the rate of
their species once their traits differ. The engines recognise the
lineages by the attribute `"dispersal_lineages"` of `dispersal`,
`alpha`, `traits` and `seed_mean`, which holds the species of each
lineage: give these inputs to the engine as they are returned (an
operation that drops the attributes, such as
[`as.numeric()`](https://rdrr.io/r/base/numeric.html), hides the
lineages from the engine, which then treats them as separate species).
(v) A tree in `traits` (from
[`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md))
is rebuilt with the lineages of each species as a polytomy with branches
of length 0 at the tip of the species; the attribute `nodes`, if any, is
dropped, since the nodes are renumbered. (vi)
[`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)
stops when it is given lineages, with or without `evolution`. This is a
design decision: competition in that engine comes from the separation
times of the species, not from `alpha`, so the lineages of a species
would not compete as one species, and they would speciate as separate
species. (vii) The combinations that the engine refuses without lineages
are refused with them: habitat selection without `deterministic = TRUE`,
and `dormancy` with `recruitment = "lottery"` (see
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)).
(viii) An argument of the engine with one value or one column per
species that is not among those of this function (`pool`, `pool_from`,
`extirpation`, `disturbance_sensitivity`, `disperser_survival`,
`kernel_group`) must be expanded to the lineages by hand, with the value
of the species in each of its lineages (`x[, lin$lineages$species]` for
a matrix with columns named by species); with different values of
`extirpation` or `disturbance_sensitivity` among the lineages of a
species, the draw is still shared and the lineage with the larger
probability is lost whenever the other is. (ix) With habitat selection
and a lottery, sites whose microsites are all taken offer a consumer the
same food when they have the same number of microsites; its rates in
them are then equal and the strict comparison is decided by rounding, as
with equal starts (see Conventions), so that a run with lineages and one
without them may then differ.

## Conventions

*Abundances at the start.* `initial` is the total of each species in
each site, divided equally among its lineages. The Java code of McPeek
et al. (2024) gives the starting value of the species to each of its
lineages instead; to reproduce it, leave `initial` out and give the
engine a matrix of sites x lineages with that value in every column (or
multiply `initial` by the number of lineages).

*Seeds.* `seed_mean` here is the mean number of seeds of each species in
each site (at the steps of `seed_steps` of the engine and, without
`initial`, at the start). The value returned, for `seed_mean` of the
engine, is that of the species divided by the number of its lineages, so
that the species receives its seeds once, shared equally among its
lineages.
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
and
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
stop when they are given lineages and seeds with a `seed_mean` that does
not come from this function, since every lineage would then receive the
seeds of its species; without seeds (`initial` given and
`seed_steps = numeric(0)`) `seed_mean` is not needed.

*Losses and threshold.* With lineages, `extirpation`,
`disturbance_sensitivity`, the `bank_disturbance` of
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)
and the `threshold` of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
act on the species in each site, as described in Details: a species with
lineages is lost from a site with the probability of a species without
them, and is set to 0 when its abundance in the site, summed over its
lineages, is below the threshold.

*Propensities.* The default, `seq(0, 1, 0.05)`, is the 21 types of their
article.

*Summary.* [`summary()`](https://rdrr.io/r/base/summary.html) weights
each lineage by its abundance, so the mean and the variance are those
among the individuals of the species, and the variance is that of the
population (divisor \\N\\, not \\N - 1\\).

*Names.* A lineage is named `<species>_d<propensity>`, with the
propensity formatted to 10 significant digits (`R_d0.05`); propensities
that differ by less than that are refused, since their names would be
the same.

*Order of events and census.* The engine reproduces and then disperses,
and returns the abundances after dispersal; McPeek et al. (2024)
disperse and then regulate, and count after regulation. The sequence of
events is the same and only the census differs (see `dispersal_rule` in
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)).

*Equal starts with habitat selection.* An emigrant settles only where
the per capita growth rate is strictly greater. When sites of the same
type start with the same abundances they stay equal, and the strict
comparison between them then depends on the rounding of floating-point
sums, here as in the code of the authors; start from abundances that
differ among sites when the result must not depend on it.

## References

McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The
evolution of passive dispersal versus habitat selection have differing
emergent consequences in metacommunities. *Philosophical Transactions of
the Royal Society B*, 379(1907), 20230126.
[doi:10.1098/rstb.2023.0126](https://doi.org/10.1098/rstb.2023.0126)

## See also

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`coexistence_mechanisms()`](https://provetelab.org/comdynamite/reference/coexistence_mechanisms.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md),
[`critical_rate()`](https://provetelab.org/comdynamite/reference/critical_rate.md),
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md),
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md),
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md),
[`incipient_rates()`](https://provetelab.org/comdynamite/reference/incipient_rates.md),
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
[`loci_effects_for_G()`](https://provetelab.org/comdynamite/reference/loci_effects_for_G.md),
[`logistic_gradients()`](https://provetelab.org/comdynamite/reference/logistic_gradients.md),
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md),
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md),
[`persistence()`](https://provetelab.org/comdynamite/reference/persistence.md),
[`range_history()`](https://provetelab.org/comdynamite/reference/range_history.md),
[`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md),
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
[`simulate_logistic()`](https://provetelab.org/comdynamite/reference/simulate_logistic.md),
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
[`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md),
[`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md),
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md),
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md),
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)

## Examples

``` r
# a resource and its consumer in four patches, two of them poor for the resource; each
# species has three lineages, and dispersers settle only where their fitness is higher
sp <- c("R", "N")
a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
alpha <- matrix(c(0.2, 0, 0, 0), 2, dimnames = list(sp, sp))
r <- cbind(R = exp(c(2, 2, 1, 1)), N = 1)
lin <- dispersal_lineages(sp, c(0, 0.1, 0.5), alpha = alpha, attack = a, r = r,
                          initial = matrix(3, 4, 2, dimnames = list(NULL, sp)))
#> dispersal_lineages() implements the method of:
#>   McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The evolution of passive dispersal versus habitat selection have differing emergent consequences in metacommunities. Philosophical Transactions of the Royal Society B, 379, 20230126. https://doi.org/10.1098/rstb.2023.0126
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
# the lineages carry their species to the engine
attr(lin$dispersal, "dispersal_lineages")
#>   R_d0 R_d0.1 R_d0.5   N_d0 N_d0.1 N_d0.5 
#>    "R"    "R"    "R"    "N"    "N"    "N" 
troph <- trophic_control(lin$attack, efficiency = 0.1, mortality = 0.2, basal = "ricker",
                         deterministic = TRUE, threshold = 0)
#> trophic_control() implements the method of:
#>   Haegeman, B., & Loreau, M. (2014). General relationships between consumer dispersal, resource dispersal and metacommunity diversity. Ecology Letters, 17, 175-184. https://doi.org/10.1111/ele.12214
#>   Beddington, J. R. (1975). Mutual interference between parasites or predators and its effect on searching efficiency. Journal of Animal Ecology, 44, 331-340. https://doi.org/10.2307/3866
#>   DeAngelis, D. L., Goldstein, R. A., & O'Neill, R. V. (1975). A model for trophic interaction. Ecology, 56, 881-892. https://doi.org/10.2307/1936298
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
out <- mc_dynamics(lin$r, lin$alpha, dispersal = lin$dispersal, n_steps = 500,
                   seed_steps = numeric(0), initial = lin$initial, species = lin$species,
                   trophic = troph, dispersal_rule = "habitat_selection",
                   disperser_survival = 0.9)
summary(lin, out, groups = c("rich", "rich", "poor", "poor"))$mean
#>   species group abundance mean_propensity var_propensity
#> 1       R   all 16.004992    1.649963e-03   1.622739e-04
#> 2       N   all  5.596707    8.727946e-04   8.651769e-05
#> 3       R  poor  8.000783    3.300633e-03   3.191691e-04
#> 4       N  poor  0.798370    1.743710e-17   1.743710e-18
#> 5       R  rich  8.004209    2.235181e-17   2.235181e-18
#> 6       N  rich  4.798337    1.018014e-03   1.007651e-04
```
