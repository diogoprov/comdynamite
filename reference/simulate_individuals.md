# Individual-based metacommunity with evolution

Simulates a metacommunity in which every individual is followed: it
lives in a microsite of a site, belongs to a species and carries a
breeding value for the niche optimum and the phenotype that selection
sees. Competition is for the microsites of a site, shared by all
species. It is the individual-based counterpart of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
which follows the abundance and the mean of each population: here drift,
founder effects, the loss of genetic variance and the removal of
maladapted immigrants one by one arise from the fate of the individuals
rather than from equations for the mean. The output has the class
`mc_sim`, so that the functions for simulations of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
apply.

## Usage

``` r
simulate_individuals(
  landscape,
  traits,
  initial,
  dispersal = 0.01,
  n_steps = 1000,
  record_steps = NULL,
  disturbance = 0,
  evolution = NULL,
  control = individual_control(),
  pool_from = NULL,
  env = NULL,
  env_time = NULL,
  omega_scale = NULL,
  env_var_scale = NULL,
  canalization = NULL,
  stage_kernels = NULL
)
```

## Arguments

- landscape:

  An `mc_landscape` object, from
  [`landscape_implicit()`](https://provetelab.org/comdynamite/reference/landscape_implicit.md),
  [`landscape_grid()`](https://provetelab.org/comdynamite/reference/landscape_grid.md),
  [`landscape_points()`](https://provetelab.org/comdynamite/reference/landscape_points.md)
  or
  [`landscape_matrix()`](https://provetelab.org/comdynamite/reference/landscape_matrix.md).
  Its `env` is the environment of each site, constant through time
  unless `env_time` is given, and its `dispersal` the kernel among
  sites.

- traits:

  Data frame of species traits from
  [`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md),
  with the columns `optimum`, `sigma` and `r_max` and one row per
  species. `r_max` is used with `selection = "fecundity"` only. For a
  niche of several axes, a list with one such data frame per axis, also
  from
  [`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md)
  (see the section Several traits).

- initial:

  Matrix (sites x species) with the whole number of individuals of each
  species in each site at the start, with species names in its columns;
  no site may hold more individuals than its `microsites` at the first
  step. There are no seeds from outside: species absent from `initial`
  never appear.

- dispersal:

  Probability that an offspring is born or settles in a site other than
  that of its mother (\\m\\ above): one number between 0 and 1, or one
  per species in the order of `traits` or named with the species. Not
  used for the offspring with an `offspring` kernel in `stage_kernels`.

- n_steps:

  Number of time steps, one whole number, 1 or more.

- record_steps:

  Optional steps at which the populations are recorded, a numeric vector
  without `NA`; steps outside 1 to `n_steps` are dropped.

- disturbance:

  Probability that a site loses all its individuals at each time step:
  one value between 0 and 1 (0, the default, for none), or a matrix of
  sites x steps, as in
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md).

- evolution:

  Genetic settings from
  [`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md):
  `genetic_var`, `env_var`, `plasticity`, `mutation_var` and `loci` are
  used (see the sections Inheritance, Plasticity and Several traits).
  `NULL` (the default) is `evolution_control(genetic_var = 0)`: no
  genetic or environmental variance. It stops with lineages from
  [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
  which must share the trait of their species.

- control:

  Settings of the individuals and of their life cycle, from
  [`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md).

- pool_from:

  Optional matrix (sites x species) with the first step at which each
  species can recruit in each site (1 for the start), as in
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md);
  `NULL` (the default) for no restriction. Until that step the site is
  not a destination for the offspring of the species, which stay in the
  site of their mother, and `initial` must have no individuals of the
  species there.

- env:

  Optional environment of the sites, as in
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md):
  a data frame or matrix with one row per site and one column per axis
  of the niche. `NULL` (the default) for the `env` of the landscape;
  needed with a list of `traits`, unless the landscape carries the axes.

- env_time:

  Optional environment through time, as in
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md):
  a numeric matrix with one row per site and at least `n_steps` columns
  or, with several axes, a list with one such matrix per column of `env`
  (or an array of sites x steps x axes). `NULL` (the default) for an
  environment constant in time. See the section Environment in time.

- omega_scale:

  Optional factors on the width of the fitness function by site and
  step: a numeric matrix with one row per site and at least `n_steps`
  columns, of finite numbers greater than 0, which multiply `sigma` (or
  `omega`) at that site and step. With several axes, one matrix for
  every axis, or a list with one matrix per axis, named with the axes
  (or an array of sites x steps x axes). `NULL` (the default) for none.
  See the section Selection, environmental variance and microsites by
  site and step.

- env_var_scale:

  Optional factors on the standard deviation of the environmental
  deviation by site and step: a numeric matrix with one row per site and
  at least `n_steps` columns, of finite numbers greater than 0. An
  individual that settles in a site at a step has the environmental
  variance `env_var` times the square of the factor. `NULL` (the
  default) for none. See the same section.

- canalization:

  Optional canalization of the phenotype by site and step (\\\kappa\\):
  a numeric matrix with one row per site and at least `n_steps` columns,
  of numbers from 0 and less than 1, the share of the deviation of the
  phenotype from the environment of the site that development removes.
  With several axes, one matrix for every axis, or a list with one
  matrix per axis, named with the axes (or an array of sites x steps x
  axes). `NULL` (the default) for none. See the section Canalization.

- stage_kernels:

  With `selection = "fecundity"`, optional kernels of the stages of the
  life cycle: `NULL` (the default) for none, or a list with `adult`,
  `offspring` or both, each a numeric matrix of sites x sites, finite
  and without negative values, whose rows sum to 1 (within 1e-8); the
  diagonal is the probability of staying. With `adult`, every adult
  draws its site from the row of the site it is in before it reproduces;
  with `offspring`, every offspring draws its site from the row of the
  site of its mother, in place of `dispersal` and of the kernel of the
  landscape. See the section Stage kernels and survival after
  recruitment.

## Value

An `mc_sim` object, as from
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md):
a list with `abundance` (sites x species at the last step), `history`
(sites x species x recorded steps, or `NULL` without `record_steps`),
`record_steps`, `n_steps`, the `landscape`, `traits`, `dispersal`,
`disturbance` and `control` used, the `microsites` as given,
`omega_scale`, `env_var_scale`, `canalization` and `stage_kernels` when
they were given, `tree` when the traits carry one, and

- `evolution`: a list with the mean breeding value of each population at
  the last step (`genetic`) and at `record_steps` (`history`), the
  variance of the breeding values among its individuals (\\n - 1\\ in
  the denominator; `genetic_variance` and `variance_history`; `NA` for
  fewer than two individuals), the mean phenotype (`phenotype`; with
  `canalization`, the canalized one), the mean plastic part (`plastic`,
  zero without plasticity; with it, also `plastic_history` at
  `record_steps`), with `canalization` the mean canalization offset
  (`canalized`, and `canalized_history` at `record_steps`, with the
  dimensions of `plastic` and `plastic_history`) and the mean of \\(1 -
  \kappa)^2\\ of the individuals of each population (`canalized_keep2`
  and `canalized_keep2_history`; see the section Canalization; these
  four elements are absent from a run without `canalization`), the
  environment (`environment`, `environment_history` and `since_change`,
  which follow `env_time`, and `reference`, which with plasticity is
  \\E_0\\) and the `settings`; with `loci`, also `allele_frequency`, an
  array of sites x species x loci with the frequency of allele 1 in each
  population at the last step. `NA` where a population is absent;

- `demography`: a matrix with one row per recorded step and the sums,
  over the steps since the previous record, of the number of `steps`,
  the `individuals` and the `occupied` sites at the end of each step,
  the `adults` that could reproduce, the `recruits`, the `immigrants`
  (recruits whose mother was in another site) and the `extinctions`
  (sites disturbed, occupied or not); with selection on survival, also
  `occupied_adults` (sites with survivors) and `deaths` (without those
  of disturbance); with selection on fecundity, also `offspring`, with
  an `adult` kernel in `stage_kernels` `adults_moved`, and with survival
  after recruitment `recruit_deaths`. `NULL` without `record_steps`;

- `individuals`: with `snapshots = TRUE`, a list with one data frame per
  recorded step, one row per individual, with its `id` (an integer that
  no other individual of the run takes), `site`, `species`,
  `breeding_value`, `phenotype` (with `canalization`, the canalized
  phenotype, which selection sees) and `microsite_env` (the environment
  of its microsite; with selection on fecundity, that of its site), with
  plasticity also `plastic` (its plastic part), and its realised fitness
  over the next time step: with selection on survival, `survived`
  (`TRUE` if it is alive after the survival of that step) and
  `offspring` (the offspring of which it is the mother that settle in
  that step); with selection on fecundity, `offspring` (its Poisson
  number of offspring) and `recruits` (those of them that win a
  microsite, before disturbance; with `recruitment = "viability"`, those
  that survive and win one; with `"soft_viability"`, those drawn for
  one; with survival after recruitment, those that also survive it). The
  fitness is `NA` at the last step. The last column, `natal_site`, is
  the site in which the individual was born: that of its mother (with
  selection on survival, of her microsite; with selection on fecundity,
  hers at reproduction, before the dispersal of the offspring), and its
  own for a founder, so that the recruits with `natal_site` different
  from `site` are the `immigrants` of `demography`. Without `snapshots`,
  `NULL`. The relative fitness of these columns is the one of the
  selection gradients of Lande and Arnold (1983).

[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md),
[`persistence()`](https://provetelab.org/comdynamite/reference/persistence.md),
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md),
[`trait_change()`](https://provetelab.org/comdynamite/reference/trait_change.md)
and
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md)
take the object as they take one of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md);
they read the means and variances of the populations, not the snapshots,
except
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md)
with `source = "snapshot"`, which draws the individuals of the
snapshots.

## Details

The breeding value \\a\\ of an individual is inherited (see the section
Inheritance) and its phenotype is \\z = a + b (e - E_0) + \epsilon\\,
with \\\epsilon \sim N(0, V_E)\\ drawn once, when the individual takes
its microsite (`env_var` of `evolution`), and a plastic part that is
zero by default (see the section Plasticity). The fitness of a phenotype
in the environment \\E\\ is the Gaussian response of
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md),
\$\$f(z, E) = \exp\left(-\frac{(z - E)^2}{2 \sigma^2}\right),\$\$ with
the niche breadth \\\sigma\\ of the species in `traits`, or the width
\\\omega\\ given as `omega` in
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
which then replaces `sigma` in the `traits` of the output so that
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md)
and
[`trait_change()`](https://provetelab.org/comdynamite/reference/trait_change.md)
read the same width. Two life cycles are available, chosen by
`selection` in
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md).

## Selection on survival (the default)

The demography of the model of Leibold et al. (2019), with overlapping
generations. At each time step, in this order:

1.  **Disturbance.** Each site loses all its individuals with
    probability `disturbance`.

2.  **Survival.** Each individual survives with probability \\(1 - d)
    f(z, e)\\, where \\d\\ is `mortality` and \\e\\ the environment of
    its own microsite: that of the site plus a deviation drawn once, at
    the start, from \\N(0, s^2)\\ with \\s\\ the `microsite_sd`. In an
    environment that is constant in time, the phenotype and the
    microsite of an individual do not change, so neither does its
    survival probability; with `env_time`, the environment of a
    microsite is that of its site at the step plus its deviation, and
    the survival probability of every individual is computed again at
    each step.

3.  **Births.** With \\N_j\\ survivors of all species in site \\j\\,
    each of them contributes \\1 - N_j / K\\ (0 when \\N_j \ge K\\),
    where \\K\\ is `capacity`. The offspring assigned to site \\p\\
    number \$\$x_p = b \sum_j N_j \left(1 - \frac{N_j}{K}\right) P(j \to
    p),\$\$ with \\b\\ the `birth` rate, \\P(p \to p) = 1 - m\\ and
    \\P(j \to p) = m k\_{jp}\\ for the other sites, where \\m\\ is
    `dispersal` and \\k\_{jp}\\ the kernel of the landscape
    (`landscape$dispersal`: the probability that an emigrant from \\j\\
    reaches \\p\\; uniform on spatially implicit landscapes). \\x_p\\ is
    rounded to the nearest whole number, and a value below 1 becomes 1
    with that probability. With `capacity = Inf` the contribution of
    each survivor is 1: a constant birth rate, as in Urban and De
    Meester (2009), and the microsites alone limit a site.

4.  **Settlement.** The offspring of a site take empty microsites drawn
    at random, up to the number of empty microsites (`microsites` minus
    the survivors), and the others are lost. The mother of each
    offspring is drawn in two steps: the site \\j\\ with probability
    proportional to \\N_j (1 - N_j / K) P(j \to p)\\, then one of its
    survivors, of any species, with equal probabilities. The offspring
    has the species of its mother. With sexual inheritance, the father
    is drawn with equal probabilities among the survivors of the species
    of the mother in her site, the mother included. Recruits do not
    reproduce in the step in which they are born.

With one `dispersal` per species, or with `pool_from`, \\P(j \to p)\\ is
that of each species: the sum of step 3 runs over the survivors of each
species in each site, with \\m\\ of that species, and the mother is
drawn first by the site and species (with probability proportional to
its term in the sum), then with equal probabilities among those
survivors. A site that `pool_from` has not yet opened to a species is
not a destination for it: \\P(j \to p) = 0\\ there, and that share is
added to \\P(j \to j)\\, so that the offspring that would go there stay
in the site of their mother. With one `dispersal` and no `pool_from` the
two ways of drawing the mother have the same distribution; the first is
kept so that a seed gives the same run as before.

Fecundity does not depend on the phenotype: selection acts through
survival alone, at every step of the life of an individual. A generation
lasts about \\1 / d\\ steps. Because births fall as a site fills, a site
near its equilibrium exports few offspring: the immigrants that recruit
per generation are far fewer than \\b K m / d\\, the value for sites far
below `capacity`. On a torus
([`landscape_grid()`](https://provetelab.org/comdynamite/reference/landscape_grid.md)
with `torus = TRUE`), where the kernel is symmetric, every site draws
the share \\m\\ of its parental weights from the other sites, as in the
model of Leibold et al. (2019); elsewhere the kernel is normalised by
source, as in the rest of the package, and sites at the edge receive
less.

## Selection on fecundity

With `selection = "fecundity"`, generations do not overlap and
recruitment is a lottery, as in `recruitment = "lottery"` of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
with `mortality = 1`. At each time step, which is one generation (with
`recruitment = "lottery"` of
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
the default):

1.  **Reproduction.** Each individual leaves a Poisson number of
    offspring with mean \\r\_{max} f(z, E)\\, with \\r\_{max}\\ of its
    species in `traits` and \\E\\ the environment of its site at that
    step.

2.  **Dispersal.** Each offspring leaves its site with probability
    `dispersal` (that of its species when one per species is given) and
    reaches another one drawn from the kernel of the landscape; one
    drawn to a site that `pool_from` has not yet opened to its species
    stays in the site of its mother.

3.  **Lottery.** In each site, the `microsites` are filled by a draw
    without replacement among the offspring present, local and
    immigrant; if they are fewer than the microsites, all recruit. All
    adults die.

4.  **Disturbance.** Each site loses all its recruits with probability
    `disturbance`.

The mother of an offspring is the individual that produced it. With
sexual inheritance, the father is drawn among the adults of the species
of the mother in her site, before dispersal, with probability
proportional to the fitness of their phenotypes, so that selection acts
equally through both parents; the mother can be drawn. `capacity`,
`birth`, `mortality` and `microsite_sd` of
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md)
are not used. Without genetic or environmental variance, this is the
lottery of the population engine, with which it agrees in distribution
(a test of the package).

**Viability selection at recruitment.** In the life cycle above
selection acts on the fecundity of the adults, so that the recruits of a
generation, which are the individuals of a snapshot and of
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md),
have not been selected themselves: the variance of their phenotypes is
the one before selection. With `recruitment = "viability"` in
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
selection acts on the survival of the offspring instead, with the same
fitness function:

1.  **Reproduction.** Each individual leaves a Poisson number of
    offspring with mean \\r\_{max}\\, whatever its phenotype.

2.  **Dispersal.** As above.

3.  **Viability.** Each offspring develops in the site \\j\\ it reached:
    it gets its breeding value (and its genotype, with `loci`), its
    environmental deviation and, with plasticity, the plastic part of
    that site at that step, and survives with probability \\f(z, E_j)\\,
    independently of the others.

4.  **Lottery.** In each site, the `microsites` are filled by a draw
    without replacement, with equal probabilities, among the survivors;
    if they are fewer than the microsites, all recruit. All adults die.
    The recruits keep the phenotype with which they survived.

5.  **Disturbance.** As above.

With sexual inheritance, the father is drawn with equal probabilities
among the adults of the species of the mother in her site, the mother
included, since fecundity does not depend on the phenotype. The founders
are not selected; the individuals recorded from step 1 on are survivors.
Over a generation, selection is the same Gaussian function as in the
lottery, moved from the parents to their offspring, so that the
equilibrium of the genetic variance under stabilizing selection is that
of the lottery (Bulmer 1971), while the phenotypic variance of the
individuals recorded is the one after selection: with a variance \\P\\
among the offspring and a width \\\omega\\, about \\P \omega^2 / (P +
\omega^2)\\. With `env_time`, an offspring is selected in the
environment of the step in which it recruits, where in the lottery it is
selected, as an adult, in that of the next step.

Survival followed by a lottery with equal probabilities is used, rather
than a lottery weighted by \\f\\, because a weighted draw without
replacement of the recruits among the offspring gives the distribution
weighted by \\f\\ only when the recruits are a small share of the
offspring, and weaker selection otherwise: the strength of selection
would depend on `r_max` and on the number of microsites. Since survival
is independent of the lottery, the recruits are here distributed as the
offspring weighted by \\f\\ whatever that share. Selection is hard, as
selection on fecundity is: an adult expects \\r\_{max}\\ times the mean
fitness of its offspring in survivors, and a site in which few offspring
survive is not filled. In the snapshots, `offspring` is then the Poisson
number of offspring of an individual and `recruits` those that survive
and win a microsite. Since survival does not depend on the order of the
offspring, the offspring of a site are made in a uniformly random order,
in batches, until its microsites are full: this is the same lottery
among all the survivors, and spares making offspring that could not
recruit. A site that is not filled makes all its offspring, so that a
run takes longer than with the lottery when few offspring survive.

**Soft viability selection.** With `recruitment = "soft_viability"`,
reproduction, dispersal and the development of the offspring are those
of `"viability"`, but no offspring dies before the lottery: the
`microsites` of a site are filled by a draw without replacement among
all the offspring that reached it, each draw taking one of those left
with probability proportional to its fitness \\f(z, E_j)\\. A site
therefore recruits the smaller of its number of offspring and its
microsites, whatever their phenotypes, and selection only changes who
recruits: selection is soft, and a maladapted site stays full. This is
the weighted lottery set aside above: the recruits are distributed as
the offspring weighted by \\f\\ when there are many offspring for each
microsite, and selection weakens as that number falls, down to none when
all the offspring recruit, so that its strength depends on `r_max` and
on the microsites. All the offspring are made, in one draw of ranks: an
offspring with fitness \\f\\ has the key \\X / f\\, with \\X\\ a
standard exponential deviate, and the offspring with the smallest keys
of a site recruit, which is that weighted draw without replacement
(Efraimidis & Spirakis 2006). An offspring whose fitness is 0 (a
phenotype so far from the optimum that \\f\\ underflows) recruits only
when the offspring of positive fitness do not fill the site, those of
fitness 0 being then taken with equal probabilities, so that the count
of recruits holds. The fathers, the snapshots and the factors by site
and step are those of `"viability"`; in the snapshots, `recruits` are
the offspring of an individual that were drawn for a microsite.

## Stage kernels and survival after recruitment

With `selection = "fecundity"`, three settings add stages to the life
cycle above, so that it can be that of organisms whose adults and
offspring move in different ways, such as the stream insects of Durães
et al. (2016), in which adults fly along the channel, lay a fixed number
of eggs and die, the larvae drift, compete for the microsites of the
patch they reach, and the recruits then pass an environmental filter and
a mortality that does not depend on the species.

**Stage kernels.** `stage_kernels` is a list with the matrices `adult`,
`offspring` or both, of sites x sites, in which row \\i\\ holds the
probabilities that an individual of site \\i\\ goes to each site. Unlike
the kernel of the landscape, whose diagonal is zero, the diagonal is the
probability of staying, so that an asymmetric kernel that includes the
site of origin can be given as it is.

- `adult`: at the start of each step, before reproduction, every adult
  draws its site from the row of the site it is in. It reproduces there:
  its fecundity (with `recruitment = "lottery"`) follows its phenotype
  in the environment of the site it reached, all its offspring start
  from that site, which is their `natal_site`, and with sexual
  inheritance mating follows the move, the father being drawn among the
  adults of the species that are in that site after the move. An adult
  keeps the environmental deviation, the plastic part and the
  canalization with which it developed; with `plasticity = "labile"` the
  last two follow the site it reached. Adults are not limited by the
  `microsites`, which limit the recruits only, so that a site can hold
  more adults than microsites between the move and reproduction. The
  site of an individual in a snapshot is the one in which it recruited,
  before this move.

- `offspring`: every offspring draws its site from the row of the site
  of its mother, in place of step 2 above: `dispersal` and the kernel of
  the landscape are then not used for the offspring. The `immigrants` of
  `demography` are still the recruits whose mother reproduced in another
  site.

As with `dispersal`, an individual drawn to a site that `pool_from` has
not yet opened to its species stays where it is. With `adult`,
`demography` has the column `adults_moved`, the adults that changed
site.

**Fixed fecundity.** With `fecundity_draw = "fixed"` in
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
an adult with an expected number of offspring \\w\\ leaves the whole
part of \\w\\, plus one with probability equal to its fractional part,
in place of a Poisson number. With `recruitment = "viability"` or
`"soft_viability"`, \\w\\ is `r_max`, so that a whole `r_max` gives
every adult exactly that number of offspring. With
`recruitment = "lottery"`, \\w = r\_{max} f(z, E)\\ is seldom whole, and
the rule keeps its mean with the least variance that whole numbers
allow.

**Survival after recruitment.** With `recruit_survival = TRUE` or
`recruit_mortality` above 0 in
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
once the microsites of a site are filled each recruit survives,
independently of the others, with probability \\f(z, E_j) (1 - K)\\,
with \\f(z, E_j)\\ the fitness of its phenotype in its site at that step
(1 without `recruit_survival`) and \\K\\ the `recruit_mortality`. The
two are one draw, so that neither comes first. The microsites of those
that die stay empty until the next step (hard selection after
recruitment) and the survivors are the adults of the next step. This
comes after the lottery and before disturbance, with any `recruitment`:
after `"soft_viability"` it is the competition for space weighted by
fitness followed by the environmental filter of Durães et al. (2016);
after `"lottery"` selection acts on the fecundity of the parents and on
the survival of their offspring; after `"viability"` an offspring is
selected twice with the same function. With genetic variance this
survival is viability selection on the recruits, so that the individuals
recorded have been selected in their own generation, as with
`recruitment = "viability"`. In `demography`, `recruits` and
`immigrants` then count the survivors, and the column `recruit_deaths`
those that won a microsite and died; in the snapshots, `recruits` are
the offspring of an individual that won a microsite and survived.

The cycle of Durães et al. (2016) is `stage_kernels` with both kernels,
`inheritance = "clonal"`, `fecundity_draw = "fixed"` with `r_max` = 10,
`recruitment = "soft_viability"`, `recruit_survival = TRUE` and their
\\K\\ as `recruit_mortality`, without genetic or environmental variance,
and `microsite_draw = "with_replacement"`. Their microsites are filled
by a multinomial draw with the probabilities \\f n / \sum f n\\ of the
species, which is an independent draw for each microsite among the
offspring that arrived, weighted by \\f\\; a site with no more offspring
than microsites keeps them all. The default draw without replacement
gives each offspring at most one microsite, which spreads the recruits
more evenly among species when there are few offspring for each
microsite (with about two per microsite, local richness rose by up to a
third of a species in the comparison with their code). With genetic
variance, an offspring drawn more than once leaves identical recruits.

With `selection = "survival"` these settings stop: its life cycle has no
separate stages.

## Inheritance

The genetic settings come from
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).
Without `loci`, the model is infinitesimal: founders have the optimum of
their species plus a deviation from \\N(0, G)\\, with \\G\\ the
`genetic_var`. With `inheritance = "sexual"` in
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
an offspring has the mean of the breeding values of its parents plus a
segregation deviation from \\N(0, G / 2)\\, of constant variance (Bulmer
1971); with `"clonal"`, it has the breeding value of its mother. With
`mutation_var`, a deviation from \\N(0, V_m)\\ is added to every
offspring. With \\G = 0\\ and no mutation, every individual keeps the
optimum of its species and there is no evolution.

With `loci`, each individual carries `n` diploid loci with two alleles
and its breeding value is `origin` plus `effect` times its number of
copies of allele 1. Founders have genotypes drawn from the allele
frequencies that give the optimum of their species (the first loci fixed
for allele 1, as in
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)),
so that they have no variance when the optimum is a whole number of
alleles. Each parent passes one of its two copies of each locus,
independently among loci (free recombination), and each copy passed
changes into the other allele with probability `mutation`. With
`frequency` in `loci`, each of the `2 * n` genes of a founder is allele
1 with that probability instead, independently among genes and founders
(standing variation), and the optima in `traits` are not used for the
genotypes of the founders.

With `loci` and clonal inheritance, an offspring copies the whole
genotype of its mother, and each of its `2 * n` genes changes into the
other allele with probability `mutation`. `mutation` may be one value or
one per species: a species with `mutation` 0 and founders without
variation does not evolve next to one that does. Without segregation,
`n` diploid loci copied in this way are exactly `2 * n` haploid loci:
the 20 haploid loci of the asexual species of Urban and De Meester
(2009), whose phenotype is the mean of the alleles and whose environment
runs from 0 to 1, are `loci = list(n = 10, effect = 5, mutation = 1e-4)`
on a scale of 0 to 100 (each allele 1 adds 100 / 20 = 5). In the output,
the `allele_frequency` of locus \\l\\ is then the mean of the
frequencies of the haploid loci \\l\\ and \\l + n\\.

The other settings of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
describe the dynamics of population means and have no place here:
`ne_ratio`, `steps_per_generation`, `founder`, `immigrant_selection` and
`variance_selection` must keep their defaults; the function stops
otherwise. Drift, founder effects, the loss of variance to selection and
the selection of immigrants follow from the individuals.

## Environment in time

By default the environment of each site is that of the `landscape`,
constant in time. As in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
`env_time` gives it at every step, as a matrix of sites x steps, and
`env` gives the environment of the sites in place of that of the
landscape, with one column per axis of the niche. With `env_time`, the
environment of step 1 is its first column. In the output, `environment`,
`environment_history` and `since_change` of `evolution` follow the
environment of each step.

## Selection, environmental variance and microsites by site and step

By default the width of the fitness function, the environmental variance
and the number of microsites are the same in every site and step. Three
settings let them depend on the habitat, each as a matrix with one row
per site and at least `n_steps` columns, as `env_time` and
`disturbance`.

`omega_scale` multiplies the width of the fitness function: at site
\\j\\ and step \\t\\ the width is \\\sigma s\_{jt}\\, with \\\sigma\\ of
the species (or `omega` of
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md)).
With several traits, one matrix applies to every axis, and a list with
one matrix per axis, named with the axes (or an array of sites x steps x
axes), gives each axis its factors; with
[`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md),
the factors multiply the breadths \\D\\ of \\\Omega = D R D\\. An axis
with `sigma = Inf` stays without selection whatever its factor. The
factor is that of the site and step in which the fitness is evaluated:
the survival of a step with selection on survival, the fecundity of the
adults of a step with the lottery, and the survival of the offspring in
the site they reached with `recruitment = "viability"` (their weight in
the draw for the microsites with `"soft_viability"`). A constant factor
\\s\\ gives the run of `sigma` times \\s\\ in `traits`, to the last bit.
The `traits` of the output keep `sigma` as given, so that
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md)
and
[`trait_change()`](https://provetelab.org/comdynamite/reference/trait_change.md)
do not read the factors.

`env_var_scale` multiplies the standard deviation of the environmental
deviation \\\epsilon\\: an individual that settles in site \\j\\ at step
\\t\\ has \\\epsilon \sim N(0, s\_{jt}^2 V_E)\\ (with several traits,
the whole matrix \\E\\ is multiplied by \\s\_{jt}^2\\). The deviation is
drawn once, with the factor of the site and step of settlement, and kept
for life: the microsite an offspring takes with selection on survival,
the site in which it recruits with selection on fecundity (with
`recruitment = "viability"` or `"soft_viability"`, the site in which it
develops, before it is selected). The founders have the factors of
step 1. The random draws are those of the run without the factors: with
the same seed and no selection, the breeding values are the same.

`microsites` of
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md)
takes one number, one per site, or a matrix of sites x steps. With
selection on fecundity, the lottery of step \\t\\ fills the microsites
of each site at that step. With selection on survival, the microsites of
a step are those open to settlement in it; when those of a site fall
below the number of its residents, the residents in excess are removed
at the start of the step, before disturbance and survival, drawn at
random whatever their phenotype, and counted in the `deaths` of
`demography`. The microsites that close are then empty ones, drawn at
random, and those that open when the number rises again are drawn among
the closed ones, each with the environment it had (`microsite_sd`).
`capacity`, at which births stop, is given in the same three ways, as
numbers greater than 0: the contribution of the survivors of site \\j\\
to the births of a step is \\1 - N_j / K\\ with the capacity of that
site at that step. A capacity by site or step is kept in `capacity` of
the output. `initial` is checked against the microsites of step 1.

## Plasticity

With `plasticity` in
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
the phenotype has a plastic part \\b (e - E_0)\\: a linear reaction norm
with slope \\b\\ (one value or one per species) around the reference
environment \\E_0\\, the mean environment of the sites at the first
step, as in the population engine. The environment \\e\\ is that of the
microsite of the individual with selection on survival (the microsite
deviations included) and that of its site with selection on fecundity.
`plasticity` in
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md)
sets when it acts:

- `"developmental"` (the default): \\e\\ is the environment at the step
  in which the individual settles (the first step for the founders), and
  its plastic part is fixed for life. After a change of the environment,
  the individuals that were already there keep the phenotype of the
  environment in which they developed. With selection on fecundity, a
  recruit develops in the environment of the step of its lottery and
  reproduces in that of the next step; with `recruitment = "viability"`,
  it survives or not with the phenotype of that development, which with
  `"soft_viability"` gives its weight in the draw for the microsites.

- `"labile"`: the plastic part is computed again at each step from the
  environment of that step, as in the population engine, where the
  plastic response is immediate and reversible.

- `"natal"`: the plastic part is set when the individual is born, before
  dispersal, from the environment of its mother at that step, and is
  fixed for life, as in organisms whose larvae develop in the natal site
  and disperse as juveniles: \\e\\ is the environment of the site of the
  mother at the step of reproduction with selection on fecundity, and
  that of the microsite of the mother at the step of the birth with
  selection on survival. An immigrant then carries the plastic phenotype
  of its origin. With `recruitment = "viability"` or `"soft_viability"`,
  an offspring is selected in the site it reached with the plastic part
  of its natal site. The founders have the plastic part of their own
  site (microsite) at the first step, as with `"developmental"`. No
  random draw is added or moved: for a seed, the run differs from that
  of `"developmental"` only through the plastic parts of the immigrants
  (with selection on survival, also through the differences among the
  microsites of a site), and the two are the same run without dispersal
  and with `microsite_sd = 0`.

The plastic part is not inherited. In an environment constant in time
`"developmental"` and `"labile"` give the same run. With
`"developmental"` and `"labile"`, migration does not dilute the plastic
divergence among sites, since an immigrant takes the plastic part of the
site in which it settles. With `"natal"` it is diluted by the share of
immigrants among the recruits of the last generation, without
accumulating, since each generation develops anew in its natal site:
with a share \\m\\ of immigrants from a site of environment \\e_2\\, the
mean plastic part in a site of environment \\e_1\\ is \\(1 - m) b (e_1 -
E_0) + m b (e_2 - E_0)\\. Statistics that read the plastic divergence
among sites, such as the interaction between connectivity and
environment, therefore differ between the settings.

In the output, `genetic`, `plastic` and `phenotype` of `evolution` are
the means of the breeding values, of the plastic parts and of the
phenotypes of the individuals of each population, and `plastic_history`
keeps the mean plastic part at the recorded steps, which
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md)
and
[`trait_change()`](https://provetelab.org/comdynamite/reference/trait_change.md)
read.

## Canalization

Plasticity moves the mean phenotype of a site but leaves the variation
that is expressed as it is. With `canalization`, development is
buffered: the phenotype of an individual that develops in site \\j\\ at
step \\t\\ is pulled towards the target \\\theta\_{jt}\\, the
environment of the site on that axis (the optimum of the fitness
function there), \$\$z = \theta\_{jt} + (1 - \kappa\_{jt}) (a + b (e -
E_0) + \epsilon - \theta\_{jt}),\$\$ with \\\kappa\_{jt}\\ from 0 (none,
the model without it) to less than 1, given by site and step as
`omega_scale` is. This \\z\\ is the phenotype that selection sees in
every life cycle (survival, fecundity and the weights of the fathers,
viability of the offspring) and the one recorded in the snapshots and in
`phenotype` of `evolution`. The deviations from the target, genetic and
environmental, shrink by \\1 - \kappa\\: the phenotypic variance
expressed within a site is \\(1 - \kappa)^2 (V_A + V_E)\\, and a
displacement of the mean from the target shrinks by the same factor. The
breeding value is not changed, so that the response to selection falls
because less genetic variance is expressed: for individuals canalized
towards their mean breeding value and then selected by a Gaussian
fitness of width \\\omega\\ whose optimum is at a distance \\D\\ from
it, the mean breeding value changes by \\(1 - \kappa) G D / (\omega^2 +
(1 - \kappa)^2 P)\\ in a generation, with \\P = G + V_E\\.

The site and step \\j, t\\ are those of development, which follow
`plasticity` of
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md),
and the target and \\\kappa\\ are then kept for life except with
`"labile"`: with `"developmental"`, and without plasticity, the site in
which the individual settles at the step in which it settles (the first
step for the founders; with `recruitment = "viability"` or
`"soft_viability"`, the site the offspring reached, where it is selected
with that phenotype); with `"natal"`, the site of its mother at the step
of its birth; with `"labile"`, its site at each step, so that the
phenotype follows the environment and \\\kappa\\ of the step. With
selection on survival the target is the environment of the site, without
the deviation of the microsite (`microsite_sd`), which the plastic part
does follow. After a change of the environment, an individual canalized
during development keeps the target of the environment in which it
developed, which is then not the optimum.

With several traits, one matrix applies to every axis, and a list with
one matrix per axis, named with the axes (or an array of sites x steps x
axes), gives each axis its \\\kappa\\; each trait is pulled towards the
environment of its axis. No random draw is added or moved: with the same
seed and no selection, the breeding values are those of the run without
`canalization`, and a matrix of zeros gives that run to the last bit. In
the snapshots, `plastic` remains the plastic part \\b (e - E_0)\\ before
canalization, as do `plastic` and `plastic_history` of `evolution`.

The functions that read the means of the populations see the
canalization as a non-heritable part of the phenotype, next to the
plastic part. Without the environmental deviation, the canalized
phenotype of an individual is its breeding value, plus its plastic part,
plus the canalization offset \\\kappa (\theta - a - b (e - E_0))\\, with
\\\kappa\\ and \\\theta\\ those of the site and step in which it
developed. `canalized` of `evolution` is the mean of this offset over
the individuals of each population, so that the mean genetic value plus
the mean plastic part plus `canalized` is the mean of \\(1 - \kappa)
(a + b (e - E_0)) + \kappa \theta\\, and `canalized_keep2` is the mean
of \\(1 - \kappa)^2\\, the share of the variance around the mean that is
expressed.
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md)
takes the phenotype as the sum of the three parts and its phenotypic
variance times `canalized_keep2`;
[`trait_change()`](https://provetelab.org/comdynamite/reference/trait_change.md)
counts the offset in its plastic (non-heritable) part; and
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md)
from the means of the populations draws the individuals around the
canalized mean with the expressed variance. With several traits the
offset and the share are those of each axis, and the covariance between
two traits is multiplied by the square root of the product of their
shares. The share is exact for the variance among individuals with the
same \\\kappa\\ and target; in a population whose individuals developed
in different sites or steps, the variance of the offsets among them is
not counted. The individual phenotypes, with their environmental
deviations, are in the snapshots (`source = "snapshot"` of
[`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md))
and their mean in `phenotype` of `evolution`.

## Several traits

With a niche of several axes (a list of `traits`, one per axis, and an
`env` with one column per axis, as in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)),
every individual has one trait per axis: its optimum on that axis.
`genetic_var` and `env_var` of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
are then covariance matrices \\G\\ and \\E\\ (or one per species), which
need not be proportional, and `plasticity` takes one value, one per
trait or a matrix of species x traits. The fitness of a vector of
phenotypes \\z\\ in the environment \\e\\ is the multivariate Gaussian
\$\$f(z, e) = \exp\left(-\frac{1}{2} d^\top \Omega^{-1} d\right), \quad
d = z - e,\$\$ over the axes with a finite niche breadth, with
\\\Omega\\ the diagonal matrix of the squared niche breadths or, with
[`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md),
\\\Omega = D R D\\ as in
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).
An axis with `sigma = Inf` exerts no selection: its trait changes by
drift and through its genetic covariance with the selected traits. With
selection on fecundity, \\r\_{max}\\ is the product over the axes.
Founders have the optima of their species plus a deviation from \\N(0,
G)\\; with sexual inheritance an offspring has the midparent values plus
a segregation deviation from \\N(0, G / 2)\\, and with clonal
inheritance the values of its mother. The environmental deviation of the
phenotype is from \\N(0, E)\\. `mutation_var` is not available with
several traits, and neither is `omega` of
[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md):
the widths are the `sigma` of each axis. `microsite_sd` applies to every
axis, with independent deviations. `env_time` is a list with one matrix
(sites x steps) per axis, or an array of sites x steps x axes.

With `loci`, `effect` is a matrix of loci x traits, the effect of one
copy of allele 1 of each locus on each trait, of any sign (pleiotropy).
The founders are drawn from `frequency`, which is needed, and the origin
of each species is set so that the expected breeding values of its
founders are its optima on every axis (`origin` of `loci` is not used).
The breeding values are the origin plus the effects of the copies of
allele 1, so that under Hardy-Weinberg proportions and linkage
equilibrium \\G = 2 \sum_l p_l (1 - p_l) e_l e_l^\top\\, with \\e_l\\
the row of `effect` of locus \\l\\; recombination and mutation are as
with one trait.

The `evolution` of the output is then as that of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
with several traits: `genetic`, `plastic` and `phenotype` are arrays of
sites x species x traits, `history` of sites x species x traits x
recorded steps, `environment` a matrix of sites x axes, and
`genetic_var`, `env_var` and `plasticity` are those of each species
(with `loci`, `genetic_var` is the matrix that the frequencies of the
founders give). `genetic_variance` has the variance of the breeding
values of each population on each trait and `genetic_covariance` their
covariance matrix (sites x species x traits x traits) at the last step.
In the snapshots, the breeding value, the phenotype, the plastic part
and the environment have one column per axis, named with the axis.

## References

Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., &
Vanoverbeke, J. (2019). Regional neutrality evolves through local
adaptive niche evolution. *Proceedings of the National Academy of
Sciences*, 116, 2612–2617.
[doi:10.1073/pnas.1808615116](https://doi.org/10.1073/pnas.1808615116)

Urban, M. C., & De Meester, L. (2009). Community monopolization: local
adaptation enhances priority effects in an evolving metacommunity.
*Proceedings of the Royal Society B*, 276, 4129–4138.
[doi:10.1098/rspb.2009.1382](https://doi.org/10.1098/rspb.2009.1382)

Bulmer, M. G. (1971). The effect of selection on genetic variability.
*The American Naturalist*, 105, 201–211.
[doi:10.1086/282718](https://doi.org/10.1086/282718)

Efraimidis, P. S., & Spirakis, P. G. (2006). Weighted random sampling
with a reservoir. *Information Processing Letters*, 97, 181–185.
[doi:10.1016/j.ipl.2005.11.003](https://doi.org/10.1016/j.ipl.2005.11.003)

Lande, R., & Arnold, S. J. (1983). The measurement of selection on
correlated characters. *Evolution*, 37, 1210–1226.
[doi:10.1111/j.1558-5646.1983.tb00236.x](https://doi.org/10.1111/j.1558-5646.1983.tb00236.x)

Durães, L., Roque, F. O., Siqueira, T., Santos, A. M., Borges, M. A., &
Rezende, R. S. (2016). Simulating the role of connectivity in shaping
stream insect metacommunities under colonization cycle dynamics.
*Ecological Modelling*, 334, 19–26.
[doi:10.1016/j.ecolmodel.2016.04.020](https://doi.org/10.1016/j.ecolmodel.2016.04.020)

## See also

[`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md)
for the life cycle and
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
for the genetic settings.

Other simulate metacommunities:
[`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md),
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`coexistence_mechanisms()`](https://provetelab.org/comdynamite/reference/coexistence_mechanisms.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md),
[`critical_rate()`](https://provetelab.org/comdynamite/reference/critical_rate.md),
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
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
set.seed(1)
# two kinds of sites on a 4 x 4 torus, each filled by the species adapted to it
ls <- landscape_grid(side = 4, disp_scale = 0.5)
ls$env <- rep(c(40, 60), 8)
traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5,
                     row.names = c("sp1", "sp2"))
initial <- cbind(sp1 = (ls$env == 40) * 40, sp2 = (ls$env == 60) * 40)
# ten loci of effect 5, as in Leibold et al. (2019), with selection on survival
sim <- simulate_individuals(
  ls, traits, initial, dispersal = 0.01, n_steps = 200, record_steps = c(100, 200),
  evolution = evolution_control(env_var = 4,
                                loci = list(n = 10, effect = 5, mutation = 1e-3)),
  control = individual_control(microsites = 60, capacity = 40, microsite_sd = 2))
sim
#> <mc_sim> 16 sites x 2 species
#> species persisting: 2 of 2 
#> mean local richness: 1.06 
#> recorded steps: 2 
sim$demography
#>         steps individuals occupied adults occupied_adults deaths recruits
#> step100   100       67637     1600  60083            1600   7508     7554
#> step200   100       67648     1600  60076            1600   7584     7572
#>         immigrants extinctions
#> step100         84           0
#> step200         91           0
head(maladaptation(sim))
#>    site species abundance env phenotype  deviation since_change    distance
#> 1 site1     sp1        43  40  39.88372  0.1162791          200 0.005772455
#> 2 site2     sp2        41  60  59.51220  0.4878049          200 0.024201718
#> 3 site3     sp1        44  40  39.88636  0.1136364          200 0.005641547
#> 4 site4     sp2        40  60  60.12500 -0.1250000          200 0.006214178
#> 5 site5     sp1        45  40  40.11111 -0.1111111          200 0.005516445
#> 6 site6     sp2        43  60  57.55814  2.4418605          200 0.120536792
#>           load
#> 1 1.666048e-05
#> 2 2.928187e-04
#> 3 1.591340e-05
#> 4 1.930781e-05
#> 5 1.521547e-05
#> 6 7.238236e-03
# selection on fecundity with a lottery, infinitesimal model
sim2 <- simulate_individuals(
  ls, traits, initial, dispersal = 0.05, n_steps = 50, record_steps = 50,
  evolution = evolution_control(genetic_var = 4, env_var = 4),
  control = individual_control(selection = "fecundity", microsites = 40))
round(sim2$evolution$genetic_variance, 1)
#>        sp1 sp2
#> site1  4.6  NA
#> site2  2.0 3.6
#> site3  3.3  NA
#> site4  0.1 3.0
#> site5  3.6  NA
#> site6  1.2 2.3
#> site7  3.1 0.6
#> site8  8.7 5.9
#> site9  4.7 3.7
#> site10  NA 3.1
#> site11 3.1  NA
#> site12  NA 5.6
#> site13 5.4 2.3
#> site14 0.6 6.7
#> site15 2.9 4.3
#> site16 4.1 1.7
# two traits with a genetic correlation, plasticity on the first and an environment that
# changes on the first axis at step 11; the second axis exerts no selection
niche <- list(axis1 = traits,
              axis2 = data.frame(optimum = c(0, 0), sigma = Inf, r_max = 1,
                                 row.names = c("sp1", "sp2")))
env <- data.frame(axis1 = ls$env, axis2 = 0)
env_time <- list(axis1 = cbind(matrix(ls$env, 16, 10), matrix(ls$env + 10, 16, 20)),
                 axis2 = matrix(0, 16, 30))
sim3 <- simulate_individuals(
  ls, niche, initial, dispersal = 0.05, n_steps = 30, record_steps = c(10, 30),
  env = env, env_time = env_time,
  evolution = evolution_control(genetic_var = matrix(c(4, 2, 2, 4), 2), env_var = 1,
                                plasticity = c(0.3, 0)),
  control = individual_control(selection = "fecundity", microsites = 40,
                               plasticity = "labile"))
round(sim3$evolution$genetic["site1", "sp1", ], 1)
#> axis1 axis2 
#>  46.1  -1.6 
# stages with their own kernels on a line of four sites: adults go up one site with
# probability 0.5, offspring go down one site with probability 0.3; every adult leaves
# exactly 5 offspring, and a recruit survives with probability 0.8 f(z, E)
line <- landscape_matrix(1 - diag(4), env = c(40, 45, 55, 60))
up <- diag(4) * 0.5
up[cbind(2:4, 1:3)] <- 0.5
up[1, 1] <- 1
down <- diag(4) * 0.7
down[cbind(1:3, 2:4)] <- 0.3
down[4, 4] <- 1
start <- cbind(sp1 = c(20, 20, 0, 0), sp2 = c(0, 0, 20, 20))
sim4 <- simulate_individuals(
  line, traits, start, n_steps = 30, record_steps = 30,
  stage_kernels = list(adult = up, offspring = down),
  control = individual_control(selection = "fecundity", inheritance = "clonal",
                               microsites = 40, recruitment = "soft_viability",
                               fecundity_draw = "fixed", recruit_survival = TRUE,
                               recruit_mortality = 0.2))
sim4$abundance
#>       sp1 sp2
#> site1  28   2
#> site2  22   9
#> site3   3  24
#> site4   0  25
sim4$demography
#>        steps individuals occupied adults offspring recruits immigrants
#> step30    30        3658      120   3625     18125     3658       1009
#>        extinctions adults_moved recruit_deaths
#> step30           0         1393           1142
```
