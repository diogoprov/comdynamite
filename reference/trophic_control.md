# Settings for consumers in a metacommunity

Turns some species of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
or
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
into consumers of others. Species with prey in `attack` are consumers;
the others are basal and grow, as without `trophic`, by Beverton-Holt
competition among themselves. At each step, consumer \\i\\ eats prey
\\j\\ at the type II rate \$\$f\_{ij} = \frac{a\_{ij} N_j}{1 + \sum_l
a\_{il} h\_{il} N_l},\$\$ with attack rates \\a\\ and handling times
\\h\\ (a linear response with `handling = 0`), from the abundances at
the start of the step. With `interference`, consumers of the same
species interfere with each other, and the denominator gains the term
\\c_i N_i\\ (Beddington 1975; DeAngelis et al. 1975), so that the intake
of each consumer falls as its population grows. The expected abundance
after the step is \$\$N_i \exp\\(\sum_j e\_{ij} f\_{ij} - m_i -
p_i)\\\Delta t\\\$\$ for a consumer, with conversion efficiencies \\e\\,
mortality \\m\\ and the per capita rate \\p_i = \sum_c f\_{ci} N_c /
N_i\\ at which its own consumers eat it, and \$\$\frac{r N_j}{1 + \sum_l
\alpha\_{jl} N_l} \exp(-p_j \Delta t)\$\$ for a basal species, where the
sum runs over basal species only. With `basal = "ricker"`, the growth of
basal species is of the Ricker type instead, \$\$r N_j \exp(-\sum_l
\alpha\_{jl} N_l) \exp(-p_j \Delta t),\$\$ so that, with
`step_length = 1` and `handling = 0`, every species changes by the
exponential of a linear function of the abundances, as in the
discrete-time food webs of McPeek et al. (2024): \\r = e^c\\ for an
intrinsic rate \\c\\ and \\\alpha\_{jj} = d\\ for the strength \\d\\ of
density dependence. The growth rates and the competition coefficients
are per step, as with Beverton-Holt growth. Abundances are then drawn
from a Poisson distribution with that mean, as for basal species without
consumers. Growth rates and competition coefficients of consumers are
not used. Each trophic level, or each species, disperses with its own
probability through `dispersal` and is lost from a site with its own
probability through `extirpation`, which both take one value per
species, and can follow its own routes of dispersal through `kernels`
and `kernel_group` (for example, predators that move farther than their
prey).
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md)
assigns species to levels and
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)
gives the statistics of
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md)
for each level.

[`food_web_dynamics()`](https://provetelab.org/comdynamite/reference/food_web_dynamics.md)
is a separate model, after McPeek (2017): one patch, a resource, a
consumer and a predator in continuous time, with coevolving traits. It
is not a special case of this engine, whose basal species grow by
Beverton-Holt competition in discrete steps; use it to study coevolution
within a site, and this engine for food webs in space.

The rates are per unit of time and \\\Delta t\\ is `step_length`: the
update is exact for each process alone, and with a short step the model
approaches the continuous one of Haegeman & Loreau (2014) for a basal
growth rate \\r = 1 + b B \Delta t\\ and \\\alpha = b \Delta t\\, i.e.
logistic growth with intrinsic rate \\bB\\ and carrying capacity \\B\\.
With `deterministic = TRUE`, abundances are expected values instead of
draws: emigrants are the expected fraction of each population,
immigrants the expected flow, seeds their mean, and populations below
`threshold` are lost. The losses of populations by `extirpation` and
`disturbance` of the engines are still random draws. This mode is meant
for comparison with differential equations, not for inference.

Without `trophic`, or with an `attack` matrix of zeros and the defaults
of `deterministic` and `basal`, results are those of the engine without
consumers, for the same seed.

## Usage

``` r
trophic_control(
  attack,
  handling = 0,
  efficiency = 1,
  mortality = 0,
  step_length = 1,
  deterministic = FALSE,
  threshold = 1e-06,
  trait_attack = NULL,
  interference = 0,
  basal = c("beverton_holt", "ricker")
)
```

## Arguments

- attack:

  Matrix of attack rates with species on rows (consumers) and columns
  (prey), 0 or more, named by species: all the species of the
  simulation, in any order. A species with a positive value in its row
  is a consumer, one without is basal. A species cannot eat itself. For
  rates that differ among sites, as in Haegeman & Loreau (2014), an
  array of species x species x sites, with the sites named, each once,
  or in their order; a species with prey in any site is a consumer in
  all of them. Values must be finite.

- handling:

  Handling times, finite and 0 or more, in the unit of time of the
  rates: one value or a matrix like `attack`, with the species on named
  rows and columns, in any order, or without names, in the order of
  `attack`. The same in every site.

- efficiency:

  Conversion efficiencies, finite and 0 or more: one value or a matrix,
  as `handling`. The number of consumers made per prey eaten, which is
  not limited to 1 (prey and consumers may be counted in different
  units).

- mortality:

  Mortality rate of consumers per unit of time, finite and 0 or more:
  one value or one per species, named or in the order of `attack`; the
  values of basal species are not used. For rates that differ among
  sites, a matrix of sites x species, with the species on named columns
  or in the order of `attack`, and the sites on named rows, each once,
  or in their order. For rates that also change in time, a function of
  the time step that returns such a matrix, as `r` of
  [`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md);
  with `dispersal_rule = "habitat_selection"`, the emigrants compare the
  sites with the mortality of the next step, as they do with the growth
  rates.

- step_length:

  Length of a step in the units of the rates, a finite number above 0.

- deterministic:

  `TRUE` or `FALSE` (the default): whether abundances are expected
  values instead of random draws; see the description for what stays
  random.

- threshold:

  With `deterministic = TRUE`, the abundance below which a population is
  lost at the end of a step, a finite number, 0 or more (with 0, none is
  lost); not used with random draws. With lineages from
  [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
  the abundance compared is that of the species in the site, summed over
  its lineages.

- trait_attack:

  Optional: a list named by species, each element a list with
  `consumption`, `vulnerability` or both, functions of the trait that
  return multipliers, 0 or more, of the attack rates of the species on
  its prey and of its consumers on it, and optionally `range`, the two
  limits of the trait (0 and 1 by default). The functions take a vector
  of traits and return one value for each, finite and 0 or more, at
  every trait inside `range`. A `consumption` of a species without prey
  and a `vulnerability` of a species that nothing eats have no effect.
  With several traits in `evolution`, an optional `trait` gives the
  trait that the functions read: the name or the number of one axis of
  the niche (the first by default), or one for each function, as in
  `trait = c(consumption = "forage", vulnerability = "defence")`;
  `range` may then be a list with the limits of each, named in the same
  way. Needs `evolution`; see the section on rates that depend on an
  evolving trait.

- interference:

  Interference among consumers of the same species (the coefficient
  \\c\\ of a Beddington-DeAngelis functional response), finite and 0 or
  more, per individual of the species: one value or one per species, as
  `mortality`; the values of basal species are not used. With 0, the
  default, the response is the type II one above. With lineages from
  [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
  the consumers that interfere are those of the whole species, not of
  the lineage.

- basal:

  How basal species grow: `"beverton_holt"` (the default), as without
  `trophic`, or `"ricker"`, the growth rate times the exponential of
  minus the competition they experience (see the description).
  `"ricker"` does not work with `recruitment = "lottery"`.

## Value

A list of class `trophic_control` with the settings.

## Assumptions and limits

- Every population is well mixed within a site, and links, handling
  times, efficiencies and interference are constant in time. Attack
  rates can differ among sites and, through `trait_attack`, with an
  evolving trait; mortality can differ among sites and steps; handling
  times and efficiencies are the same in every site.

- Consumers do not choose their prey: there is no switching, and nothing
  but interference and the shortage of prey limits the density of a
  consumer.

- The environment does not act on the growth of consumers directly. They
  respond to it through their prey, or through attack rates and
  mortality given by site.

- Consumers of different species compete for prey but do not interfere
  with each other, and no species eats itself.

- A consumer without food only pays its mortality and what its own
  consumers eat: where its prey are absent, and once they are all
  extinct, its expected abundance is \\N_i \exp\\-(m_i + p_i) \Delta
  t\\\\. With the default `mortality` of 0 it does not decline, so
  consumers need a positive `mortality` to starve.

- `step_length` scales the trophic rates only (attack rates and
  mortality; handling times are in the same unit of time). The growth
  rates and the competition coefficients of basal species are per step:
  with another `step_length`, they must be given for a step of that
  length, as in the Conventions below.

- `threshold` acts only with `deterministic = TRUE`. With random draws a
  population is lost when its draw is 0, and `threshold` is not used.

- With long steps the intake is not limited by the prey available: a
  consumer gains \\e f \Delta t\\, whereas its prey lose the fraction
  \\1 - \exp(-p \Delta t)\\, which is smaller than \\p \Delta t\\. The
  two agree when \\p \Delta t\\ is small, so with rates per unit of time
  `step_length` should be short enough that halving it does not change
  the results of interest.

## Conventions

The sources leave these choices open, or differ in them. The engine
follows one of each; where an argument or a change of the inputs gives
the alternative, the item says how.

- **Functional response.** The type II response is the disc equation of
  Holling (1959) with several prey, in which the handling of every prey
  adds to one denominator per consumer; `handling = 0` gives the linear
  response of Haegeman & Loreau (2014), Guariento et al. (2026) and
  McPeek et al. (2024). There is no type III response.

- **Discrete steps.** Every rate is taken at the abundances of the start
  of the step, for all species at once, and dispersal comes after
  reproduction and consumption. The models of Haegeman & Loreau (2014)
  and Guariento et al. (2026) are in continuous time, and the engine
  approaches them with an error proportional to `step_length`. The
  growth rate \\r = \exp(b B \Delta t)\\ with \\\alpha = (r - 1) / B\\
  gives the exact step of the logistic, and is more accurate than the
  short form \\r = 1 + b B \Delta t\\ of the description.

- **Exponential step.** With the rates held at their values of the start
  of the step, each population is multiplied by the exponential of its
  per capita rate times \\\Delta t\\, the exact solution for constant
  rates, and not increased by the rate times \\\Delta t\\ (an Euler
  step). The two agree to the first order of \\\Delta t\\; the
  exponential keeps abundances positive with steps of any length and,
  with `step_length = 1`, is the model in discrete time of McPeek et al.
  (2024). The engine does not offer the Euler step.

- **Competition among basal species only.** The competition coefficients
  (`alpha` of the engines) act among basal species: consumers do not
  crowd basal species or each other through them, and the coefficients
  and growth rates given for consumers are ignored. The density of a
  consumer is limited by its food, its mortality, its own consumers and,
  with `interference`, its own density. Direct competition among
  consumers other than interference within a species is not available.

- **Which species are consumers.** A species with a positive attack rate
  on any prey is a consumer, and with attack rates by site, in any site:
  it is then a consumer in every site, and declines where it has no
  prey.

- **Random draws.** One Poisson draw per population takes reproduction,
  consumption and mortality together, with the expected abundance above
  as its mean, as the engine does for basal species without consumers.
  Deaths are not drawn apart from births.

- **Order of events.** Seeds from the regional pool, if any, arrive
  first and count in the abundances of the start of the step; then
  germination, with `dormancy`; reproduction and consumption; selection,
  with `evolution`; dispersal; recruitment, with a lottery; the losses
  by `extirpation` and `disturbance`; and, with `deterministic = TRUE`,
  the loss of the populations below `threshold`. The abundances recorded
  are those of the end of the step. The code of McPeek et al. (2024)
  disperses and then regulates; here reproduction comes first, so that
  only the point of the census differs.

- **Dispersal.** `dispersal` is the probability of leaving in a step,
  not a rate. Between two sites, a rate \\d\\ towards the mean of the
  sites, as in Haegeman & Loreau (2014), is the probability \\(1 -
  \exp(-d \Delta t)) / 2\\.

- **Interference** adds to the denominator of the response, beside the
  handling of prey (Beddington 1975; DeAngelis et al. 1975), and acts
  within a species only. It counts all the consumers of the species in
  the site, \\N_i\\, including the one that eats. To count only the
  others, \\N_i - 1\\, with a coefficient \\c \< 1\\, give
  `interference` \\c / (1 - c)\\ and divide the attack rates of that
  consumer by \\1 - c\\: the response is the same.

- **Efficiency** multiplies the intake, and not the attack rate, so that
  prey are lost at the full rate. In a model with a single coefficient
  for the gain of the consumer, `efficiency` is that coefficient divided
  by the attack rate.

The engine was checked against the equations of Haegeman & Loreau (2014)
and Guariento et al. (2026) and the code of McPeek et al. (2024), all
with linear responses, and against the equations with a type II response
and interference, including the loss of stability by enrichment
(Rosenzweig 1971); see `data-raw/trophic_validation.R`,
`data-raw/validation_guariento2026.R`,
`data-raw/replication_mcpeek2024.R` and
`data-raw/validation_trophic_type2.R` in the source of the package.

## Recruitment by lottery

With `recruitment = "lottery"` of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
or
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md),
the microsites are the limiting resource of basal species only:
consumers stay outside the microsites and are limited by their food, as
without a lottery. The lottery takes the place of the competition among
basal species (`alpha`) and of nothing else. This is a choice of this
package, by analogy with its Beverton-Holt engine, in which competition
also acts among basal species only; it does not follow a published
model. With \\p_j\\ the per capita rate at which basal species \\j\\ is
eaten, at the abundances of the start of the step:

- a basal adult survives the step with probability \\(1 -
  \mathrm{mortality}) \exp(-p_j \Delta t)\\, with `mortality` that of
  the lottery, so that consumption frees microsites;

- basal offspring are Poisson with mean \\r N_j \exp(-p_j \Delta t)\\;

- the microsites left by the basal survivors of a site are filled by a
  draw among the basal offspring there, and `initial` must fit in the
  microsites counting basal species only;

- consumers are Poisson with the mean given above for a consumer; none
  survives as an adult of the lottery (their mortality is that of
  `trophic_control()`) and all of them recruit, without a draw.

While the basal offspring fill the vacant microsites, consumption
changes the composition of the basal species and not their total, which
falls only when the offspring that escape the consumers no longer fill
the microsites. With `evolution`, being eaten selects the adults too:
the survivors and the offspring both receive the trophic response (\\G
\beta \Delta t\\, see the next section), the offspring also the response
to the environment, and drift and the dynamics of the genetic variance
of a consumer are those of a population that is renewed at each step.
With `deterministic = TRUE` the lottery takes expected values (a mean
field): the survivors are \\N_j (1 - \mathrm{mortality}) \exp(-p_j
\Delta t)\\, each basal species recruits its offspring times \\\min(1, V
/ \sum_l O_l)\\, with \\V\\ the vacant microsites and \\O\\ the basal
offspring of the site, and the immigrants among the recruits are in the
proportion of the immigrants among the offspring. `basal = "ricker"` is
an error with a lottery, since both are forms of the competition among
basal species, and so is `dormancy` (see
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)).

## Habitat selection

`dispersal_rule = "habitat_selection"` of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
or
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
(McPeek et al. 2024) works on expected flows, so it needs
`deterministic = TRUE`, by design; this is also why it does not run with
a lottery with random draws. The emigrants that head from site \\i\\ to
site \\j\\ settle there only if their rate in \\j\\ is strictly greater
than at home, and otherwise return; all of them pay
`disperser_survival`. The rate is the expected per capita change at the
next step, at the abundances after reproduction and before dispersal.

- **`pool_from`.** A site closed to a species is not a destination: the
  emigrants that would head there do not leave, and do not pay
  `disperser_survival`. An empty site that opens has a rate without
  competitors and is colonised at that step if the rate is greater than
  at home.

- **`evolution`.** An emigrant compares its own prospects, not those of
  the residents: the rate of species \\s\\ from \\i\\ in \\j\\ is that
  of an individual with the genetic state of the population of \\i\\
  (its mean or vector of means, its genetic variance or allele
  frequencies), with the phenotype it would express in \\j\\, at the
  abundances of \\j\\ and against the trophic background that the mean
  phenotypes of the residents of \\j\\ set (the sums \\I\\, \\H\\ and
  \\Q\\ of the next section). For \\i = j\\ this is the rate of the
  population itself. The emigrants that settle carry the genetic state
  of their source, and gene flow mixes them with the residents by their
  numbers, as with passive dispersal, through the flows that settled:
  gene flow is directional, towards the sites where the genotypes of the
  source do better than at home. All individuals of a population decide
  alike, since the variance within populations does not enter the rates,
  so habitat selection does not sort genotypes within a population.
  `immigrant_selection = TRUE` then filters the settlers by their
  fitness in the site, and `"two_class"` takes them as the immigrant
  class. With a bank (`dormancy`), the genetic state compared is that of
  the active individuals.

- **`recruitment = "lottery"`** (mean field). The dispersers of a basal
  species are its offspring, before recruitment. With \\S\\ the basal
  survivors, \\O\\ the basal offspring and \\C\\ the consumers of a site
  after reproduction and before dispersal, \\q = \min(1, V / \sum O)\\
  the share of the offspring that would recruit in the \\V\\ vacant
  microsites and \\N^\* = S + q O\\ the basal abundances that the site
  would have without dispersal, the rate is the expected number of
  individuals at the end of the next step per disperser that settles,
  \$\$q\\ \bigl((1 - \mathrm{mortality}) + r' q'\bigr) \exp(-p' \Delta
  t)\$\$ for a basal species and \\\exp((\mathrm{gain}' - m' - p')
  \Delta t)\\ for a consumer, where \\r'\\, the gain, the mortality
  \\m'\\ and the rate of being eaten \\p'\\ are those of the next step
  at \\(N^\*, C)\\, and \\q'\\ is the share of the offspring that would
  recruit then. With `evolution`, \\r'\\ and the attack rates are those
  of the disperser, \\q\\ and \\q'\\ those of the site, and the
  residents of the next step have the mean of survivors and recruits
  weighted by their numbers. This rate is a choice of this package,
  without a published model behind it. Since \\q\\ is larger where
  consumers leave fewer offspring, the offspring of a prey can prefer
  the site with its predator, as they do in the validation below.

With `evolution`, the lineages of
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md)
would be separate populations that no longer share the rate of their
species once their traits differ; the engines stop when both are given.

## Rates that depend on an evolving trait

With `evolution` (from
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)),
`trait_attack` makes the attack rates depend on the trait of each
population, so that the trait evolves through consumption. For a species
\\i\\ with trait \\x_i\\ in a site, the attack rates of that site become
\$\$a\_{ij}\\ c_i(x_i)\\ v_j(x_j),\$\$ where \\c_i\\ (`consumption`)
multiplies the rates at which the species eats and \\v_j\\
(`vulnerability`) those at which it is eaten; both are 1 for species
without them. The trait is the phenotype of `evolution` (the genetic
mean plus the plastic part, if any), kept inside `range`, and the
optimum of the species in `traits` is the trait of the regional pool and
of the populations at the start. The rates are those of the mean trait
of each population: the variance among individuals within a population
does not enter them.

Selection follows the gradient of the per capita growth rate \\w_i\\ of
an individual with respect to its own trait, at the mean of its
population (Lande 1976; Iwasa et al. 1991), with the functional
responses of its consumers held at that mean: \$\$\Delta \bar x_i = G\\
\frac{\partial w_i}{\partial x}\\ \Delta t, \qquad \frac{\partial
w_i}{\partial x} = c_i'(x) \frac{(1 + q_i N_i) \sum_j e\_{ij} a\_{ij}
v_j N_j}{(1 + c_i \sum_l a\_{il} h\_{il} v_l N_l + q_i N_i)^2} - v_i'(x)
\sum_c \frac{a\_{ci} c_c N_c}{1 + c_c \sum_l a\_{cl} h\_{cl} v_l N_l +
q_c N_c},\$\$ where \\q\\ is `interference` (0 without it), which does
not depend on the trait of the focal individual, with \\G\\ the
`genetic_var` of `evolution`, the abundances at the start of the step
and the derivatives \\c'\\ and \\v'\\ taken numerically (central
differences inside `range`). The change is per unit of time, so
`steps_per_generation` does not scale it. The genetic mean is then kept
inside `range`. Drift (`ne_ratio`), the sampling of founders
(`founder`), gene flow, seeds and the mutation-drift dynamics of the
variance (`mutation_var`) act as in
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).

With `trophic`, consumers are not selected toward the environment, since
their growth does not depend on it: without `trait_attack` their trait
changes by drift and gene flow alone (and by mutation, with `loci`).
This holds for every option of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md):
the environment does not change the mean, the genetic variance, the
allele frequencies, the fitness of immigrants or the weights of the
classes of a consumer. Basal species are selected toward the environment
as without `trophic`, and also through their `vulnerability`, if they
have one. For a run without random draws, use `deterministic = TRUE`
with `ne_ratio = Inf` and `founder = FALSE`.

The other options of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
work with `trophic` as follows.

- **Several traits.** Each element of `trait_attack` may name the trait
  that each multiplier reads (`trait`), so that consumption and
  vulnerability can depend on two traits and trade off through their
  genetic covariance. The gradient \\\beta\\ is then a vector with each
  of the two terms above on its trait (0 on the traits that no
  multiplier reads), and the response is that of Lande (1979),
  \$\$\Delta \bar z = G \beta \\ \Delta t,\$\$ added to the response to
  the environment of basal species. Traits that are not read change
  through their genetic covariances with those that are. Only the traits
  that are read are kept inside their `range`.

- **`loci`.** Since the rates are those of the mean trait, the mean
  fitness is \\\ln \bar W = w(\bar x) \Delta t\\, and the formula of
  Wright (1937) gives, for a locus with effect \\a\\ and frequency
  \\p_l\\, \$\$\Delta p_l = p_l (1 - p_l)\\ a\\ \frac{\partial
  w}{\partial x}\\ \Delta t,\$\$ added to the change by the environment
  in basal species. Summed over loci, the mean changes by \\G\\ \partial
  w / \partial x\\ \Delta t\\ with \\G = 2 a^2 \sum_l p_l (1 - p_l)\\.
  The genetic mean cannot be kept inside `range` without distorting the
  frequencies, so `range` must contain every mean that the loci can
  give, from `origin` to `origin + 2 * effect * n`.

- **`variance_selection`.** Trophic selection is directional only: the
  genetic variance and, with `"sexual"`, the linkage disequilibrium
  respond to the environment (in basal species), to mutation and to
  drift, and never to the trophic gradient. The curvature of \\w\\ is
  left out because the demography ignores the variance among individuals
  too, so that selection and growth come from the same function.

- **`immigrant_selection = TRUE`.** The filter on arrival is the
  Gaussian fitness of the niche: trophic fitness does not filter
  immigrants, and consumers pass unfiltered. Consumption acts on the
  immigrants in the next step, as part of their population. With
  `deterministic = TRUE`, the immigrants are the expected numbers after
  the filter.

- **`immigrant_selection = "two_class"`.** Each class (residents,
  immigrants) with trait \\x\\ has its own trophic growth rate and
  gradient, against the background set by the mean phenotypes of the
  populations, i.e. the sums of the equation above, \\I = \sum_j e\_{ij}
  a\_{ij} v_j N_j\\, \\H = \sum_l a\_{il} h\_{il} v_l N_l\\ and \\Q\\,
  the sum over its consumers: \$\$w(x) = \frac{c(x)\\ I}{1 + c(x)\\ H +
  q N} - v(x)\\ Q, \qquad \beta(x) = \frac{c'(x)\\ I\\ (1 + q N)}{(1 +
  c(x)\\ H + q N)^2} - v'(x)\\ Q.\$\$ The weight of a class is its
  number times its Gaussian fitness in the site (1 for consumers) times
  \\\exp(w(x) \Delta t)\\, and the mean of the offspring is the weighted
  mean of the classes, each shifted by its response to the environment
  and by \\G \beta(x) \Delta t\\. The attack rates of the population
  stay those of its merged mean, an approximation: the classes differ
  within a population, and the variance within populations does not
  enter the rates.

These combinations, the lottery with consumers and habitat selection
with `evolution`, `pool_from` and a lottery follow recursions and hand
calculations written apart from the engine
(`data-raw/validation_trophic_e3.R`).

The example of Guariento et al. (2026) is a prey that allocates \\x\\
between competition and defence: it eats the resource at the rate \\g
x\\ and is eaten by the predator at the rate \\f x^\alpha\\, i.e.
`attack` holds \\g\\ and \\f\\ and
`trait_attack = list(prey = list(consumption = function(x) x, vulnerability = function(x) x^alpha))`.

## References

Beddington, J. R. (1975). Mutual interference between parasites or
predators and its effect on searching efficiency. *Journal of Animal
Ecology*, 44, 331–340. [doi:10.2307/3866](https://doi.org/10.2307/3866)

DeAngelis, D. L., Goldstein, R. A., & O'Neill, R. V. (1975). A model for
trophic interaction. *Ecology*, 56, 881–892.
[doi:10.2307/1936298](https://doi.org/10.2307/1936298)

Guariento, R. D., Meirelles-Pereira, F., da Rocha Gripp, A., Santangelo,
J. M., Carneiro, L. S., & Caliman, A. (2026). Defense-competition
trade-offs shape prey eco-evolutionary dynamics across environmental
gradients. *Ecology*, 107(9), e70518.
[doi:10.1002/ecy.70518](https://doi.org/10.1002/ecy.70518)

Haegeman, B., & Loreau, M. (2014). General relationships between
consumer dispersal, resource dispersal and metacommunity diversity.
*Ecology Letters*, 17, 175–184.
[doi:10.1111/ele.12214](https://doi.org/10.1111/ele.12214)

Holling, C. S. (1959). Some characteristics of simple types of predation
and parasitism. *The Canadian Entomologist*, 91, 385–398.
[doi:10.4039/Ent91385-7](https://doi.org/10.4039/Ent91385-7)

Iwasa, Y., Pomiankowski, A., & Nee, S. (1991). The evolution of costly
mate preferences II. The "handicap" principle. *Evolution*, 45,
1431–1442.
[doi:10.1111/j.1558-5646.1991.tb02646.x](https://doi.org/10.1111/j.1558-5646.1991.tb02646.x)

Lande, R. (1976). Natural selection and random genetic drift in
phenotypic evolution. *Evolution*, 30, 314–334.
[doi:10.1111/j.1558-5646.1976.tb00911.x](https://doi.org/10.1111/j.1558-5646.1976.tb00911.x)

Lande, R. (1979). Quantitative genetic analysis of multivariate
evolution, applied to brain:body size allometry. *Evolution*, 33,
402–416.
[doi:10.1111/j.1558-5646.1979.tb04694.x](https://doi.org/10.1111/j.1558-5646.1979.tb04694.x)

McPeek, M. A. (2017). *Evolutionary Community Ecology*. Princeton
University Press.
[doi:10.23943/princeton/9780691088778.001.0001](https://doi.org/10.23943/princeton/9780691088778.001.0001)

McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The
evolution of passive dispersal versus habitat selection have differing
emergent consequences in metacommunities. *Philosophical Transactions of
the Royal Society B*, 379, 20230126.
[doi:10.1098/rstb.2023.0126](https://doi.org/10.1098/rstb.2023.0126)

Rosenzweig, M. L. (1971). Paradox of enrichment: destabilization of
exploitation ecosystems in ecological time. *Science*, 171, 385–387.
[doi:10.1126/science.171.3969.385](https://doi.org/10.1126/science.171.3969.385)

Wright, S. (1937). The distribution of gene frequencies in populations.
*Proceedings of the National Academy of Sciences*, 23, 307–320.
[doi:10.1073/pnas.23.6.307](https://doi.org/10.1073/pnas.23.6.307)

## See also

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
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
[`simulate_logistic()`](https://provetelab.org/comdynamite/reference/simulate_logistic.md),
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
[`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md),
[`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md),
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md),
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md),
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)

## Examples

``` r
# one resource and one consumer in two sites, as in Haegeman & Loreau (2014)
a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(c("R", "C"), c("R", "C")))
dt <- 0.05
troph <- trophic_control(a, mortality = 1, step_length = dt, deterministic = TRUE)
start <- matrix(c(1, 1, 0.1, 0.1), 2, dimnames = list(NULL, c("R", "C")))
out <- mc_dynamics(matrix(c(1 + dt, 1), 2, 2, byrow = TRUE), diag(c(dt, 0)),
                   dispersal = c(0.01, 0.01), n_steps = 2000, seed_steps = numeric(0),
                   initial = start, species = c("R", "C"), trophic = troph)
out$abundance
#>         R         C
#> site1 0.5 0.2409755
#> site2 0.5 0.2409755

# a prey that evolves its allocation between competition and defence (Guariento et al.
# 2026): it eats the resource at the rate 5 x and is eaten at the rate 4 x^2
sp <- c("R", "N", "P")
a <- matrix(0, 3, 3, dimnames = list(sp, sp))
a["N", "R"] <- 5
a["P", "N"] <- 4
dt <- 0.01
troph <- trophic_control(a, efficiency = 0.1, mortality = c(R = 0, N = 0.3, P = 0.2),
                         step_length = dt, deterministic = TRUE,
                         trait_attack = list(N = list(consumption = function(x) x,
                                                      vulnerability = function(x) x^2)))
# the optimum of the prey is its allocation at the start; the resource grows logistically
tr <- data.frame(optimum = c(0, 0.5, 0), sigma = 1, r_max = c(exp(5 * dt), 1, 1),
                 row.names = sp)
evo <- evolution_control(genetic_var = c(0, 0.05, 0), ne_ratio = Inf, founder = FALSE,
                         env = 0, traits = tr)
out <- mc_dynamics(matrix(1, 1, 3), diag(c((exp(5 * dt) - 1) / 5, 0, 0)), dispersal = 0,
                   n_steps = 2000, seed_steps = numeric(0), species = sp, evolution = evo,
                   trophic = troph,
                   initial = matrix(c(5, 0.5, 0.2), 1, dimnames = list(NULL, sp)))
out$evolution$genetic
#>       R         N P
#> site1 0 0.7065511 0
```
