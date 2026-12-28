# Assessment of the functions that were experimental

Until version 0.19.0, five groups of functions of comdynamite were
marked **Experimental** in their documentation and in what they print.
The label was removed in version 1.0.0. This article states the criteria
fixed on 2026-12-12 to assess them, before any function was assessed,
and records which ones each function met and which ones were still open
when the label was removed.

The label did not come off by the rule of this article, which asked for
all six criteria. It was removed because 1.0.0 is the first version on
CRAN and its interface is stable from then on, so the waiting period of
E6 lost its purpose: a function or argument renamed after 1.0.0 will
keep working for some time with a deprecation warning. All of the
functions meet the other five criteria.

## Criteria

These were the six criteria for a function to stop being experimental.
Each is checked against the code, the tests and the documentation as
they are on the main branch, and the assessment is recorded in this
article and in `NEWS.md`.

**E1. Documentation.** The help page gives the equations of what the
function does, the meaning and admissible range of every argument, the
assumptions of the model, and the limits of the implementation. Every
reference has been checked against its digital object identifier.

**E2. Unit tests.** The tests cover every line of the function’s code,
check every input error the function can raise, and include at least one
exact result: an equivalence with the engine when the feature is
switched off, an analytical value, or a value from independent software.

**E3. Interoperability.** The function works with every option of the
engines it plugs into (for instance `evolution`, the lottery, `trophic`
and `dispersal_rule` in
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)),
or each combination it refuses is a documented design decision with its
reason, not a limitation marked “not yet”. A combination that is refused
must stop with an informative error, never run silently.

**E4. Validation.** At least one published result has been reproduced
with criteria of success fixed before running the simulations, as in
[Validation and replication of published
models](https://provetelab.org/comdynamite/articles/replication.md), and
the replication is registered in the [technical
appendix](https://provetelab.org/comdynamite/articles/replication-appendix.md).
Every criterion passes, or each failure is traced to a difference
between the implementation and the source that is verified and
documented; a criterion that turns out to be badly specified does not
count as passed and must be replaced by a new criterion fixed before a
new run. A function that implements a method without a published model
to reproduce (a statistic, a plot) meets E4 with tests against an
analytical result or independent software instead.

**E5. Conventions.** Where the published article and the authors’ code
disagree, or where the source leaves a choice open, the function either
offers the alternatives as an argument or documents which one it follows
and why.

**E6. Stable interface.** The names and defaults of the arguments and
the structure of the output have not changed for one minor release after
E1 to E5 were met. Changes that only add an argument with a default that
keeps the previous behaviour do not restart this period.

## Status when the label was removed

| Function | Assessed | Criteria open at 1.0.0 |
|----|----|----|
| [`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md) | 2026-12-12, E5 2026-12-13, E3 2026-12-19, E4 2026-12-20 | E6 |
| [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md), including `trait_attack` | E3 2026-12-20, E1, E2, E4 and E5 2026-12-25 | E6 |
| [`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md) | 2026-12-20 | E6 |
| [`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md) and [`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md) | 2026-12-20 | E6 |
| [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md) | 2026-12-20, E3 2026-12-21 | E6 |

### `dormancy_control()`

Assessed on 2026-12-12, against the main branch after version 0.18.0; E5
reassessed on 2026-12-13 and E3 on 2026-12-19.

**E1, met.** The help page gives the binomial transitions of germination
and survival, the food-dependent germination of consumers, the
germination cued by the environment (`env_cue`, added on 2026-12-12 for
issue \#284), the effect of disturbance on the bank, and what the bank
does not do (it neither disperses nor counts in the abundances). The
references were checked against their digital object identifiers.

**E2, met.** The tests of `tests/testthat/test-dormancy.R` cover every
line of `R/dormancy.R`, check each input error, and include exact
results: with `germination = 1` the results are identical to those
without `dormancy`, and with `env_cue` and `germination_min` equal to
`germination` they are identical to those of constant germination, for
the same seed; the cued probabilities are also compared with their
formula.

**E3, met.** `dormancy` works with every other option of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
and
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
(checked on 2026-12-13: multinomial immigration, disturbance,
extirpation, `dispersal_time`, `dispersal_site`, `disperser_survival`,
`env_time`, `pool_from` and `trophic`, with random draws and with the
Ricker form), and since 2026-12-13 with habitat selection, in which
emigrants compare sites by their expected per capita change including
germination and survival in the bank. Two combinations are refused by
design, with the reason on the help page and in the error: the lottery,
where the bank would free the microsites of adults and where surviving
adults already store recruitment, and the environmental cue in
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
called directly, which receives growth rates rather than niches. The
individual-based engine,
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
does not take `dormancy` at all; a bank there would be a new feature of
that engine rather than a combination this function refuses. With
`evolution`, a bank that keeps old genotypes is a genetic memory of the
population, and since 2026-12-19 `dormancy` works with every option of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md).
In a first phase, for one evolving trait with a fixed genetic variance,
the bank carries its own genetic mean
(`data-raw/validation_dormancy_evolution.R`). In a second phase it also
carries its own genetic variance (`mutation_var`, with or without
`variance_selection`), allele frequencies (`loci`) and means of several
traits, and `immigrant_selection` is taken in both forms
(`data-raw/validation_dormancy_evolution_2.R`, with criteria fixed
before the run: all five pass, two of them with a departure from the
design fixed beforehand that the script records, because the
deterministic transitions are not available with several traits and the
mean drifts whenever the effective size is finite). What `dormancy`
still refuses is refused by design: the lottery and the environmental
cue in
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md),
above. Two limits that were marked “not yet” belonged to other options
and held with or without a bank: habitat selection did not work with
`evolution`, and `trophic` did not work with several traits, `loci`,
`immigrant_selection` or `variance_selection` in `evolution`. Both were
lifted on 2026-12-20 with E3 of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
(below).

**E4, met on 2026-12-20.** The replication of Wisnoski & Shoemaker
(2022), in `data-raw/replication_wisnoski2022.R`, is registered in the
[technical
appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#wisnoski2022).
In the first run, with criteria fixed before it, three of five criteria
passed (W1 to W3: the relationships between dispersal and local,
between-site and regional diversity without a bank, and the gain of
local and regional diversity with a persistent bank at high dispersal);
W4 failed, and W5 could not pass, because with germination 0.1 and
survival 0.5 no population grows even at its optimum. A second run on
new landscapes tested two criteria fixed before it. W4′ passed: a bank
lowered regional diversity by 3.9 species at the lowest dispersal rate
and raised it by 20.5 at high dispersal, so the failure of W4 seems to
come from our limit of low dispersal. W5′(b) passed, and W5′(a), a
minimum dispersal rate for any species to persist, failed with the
survival of the article and passed with that of their code, s(1 - g)
(see E5). The failure is explained by that difference, which is
documented in the Conventions of the help page.

**E5, met.** The survival of dormant individuals is s in equation 4 of
Wisnoski & Shoemaker (2022) and s(1 - g) in their code. The function
follows the article, and the section Conventions of its help page now
states the alternative and how to reproduce it (with constant
germination, `survival` set to s(1 - g) gives the transitions of their
code), as well as the difference in how seeds enter the bank. The food
cue for consumers (`cue_half`) and the environmental cue (`env_cue`)
have no published counterpart against which their forms were chosen; the
same section states that their forms are choices of the package, and
that the environmental cue reuses the niche response of growth. The
environmental cue has been checked against a model of cued germination:
in `data-raw/validation_dormancy_storage_effect.R`, with criteria fixed
before the run, one site with deterministic transitions follows the
annual plant model with a seed bank of Chesson (1994) to a relative
difference of about 1e-15, and two species with different optima coexist
by the storage effect (Chesson 2000), measured by permuting competition
in time (Ellner et al. 2016). The effect is 0 without a bank or with
constant germination, and it grows with the survival of the bank and
with the difference between optima; all six criteria pass. The
measurement is now in the package as
[`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md),
validated in `data-raw/validation_storage_effect_helper.R`.

**E6, not completed.** E1 to E5 were met on 2026-12-20, but the label
was removed without a minor release in which the interface stayed the
same.

### `trophic_control()`

E3 was assessed on 2026-12-20, against the main branch after version
0.19.0, and E1, E2, E4 and E5 on 2026-12-25, before version 1.0.0.

**E1, met on 2026-12-25.** The help page gives the functional response,
the growth of consumers and of basal species, the lottery, habitat
selection and the selection gradient of `trait_attack`, with the
admissible range of every argument. The assessment added a section of
assumptions and limits, which the page did not have; the main one is
that with long steps a consumer can gain more than its prey lose. It
also removed a sentence that announced a change of the interface. The
references were checked against their digital object identifiers.

**E2, met on 2026-12-25.** The tests cover every line of `R/trophic.R`
and check the input errors. The exact results are one step calculated by
hand with handling and with interference, and results identical to those
without `trophic` when no species is a consumer. The assessment found
and fixed two errors in the checks: a matrix in `handling` or
`efficiency` named by other species stopped with an uninformative
message, or, with names on the columns only, was used with those names
ignored; and a species repeated in `attack` was accepted. A second
audit, on 2026-12-27, compared every equation of the help page with one
step of the engine and found an error in the engine: a consumer whose
prey were all extinct stopped paying its mortality and grew as a basal
species. It was corrected, and the validations of E3 of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
and
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md)
were run again, with the same verdicts. The consumer that remained in
the post hoc version of T1 (b), registered below, had done so because of
this error; with the correction the comparison still passes, but its
prey go extinct before the end, so no run of T1 (b) covers a consumer
that persists on its prey with two traits. A new criterion, T1 (b’), was
fixed for that case and run on 2026-12-28: a consumer of five species
was in 24 of the 25 sites at the last step, with prey in 21 of them, and
constant multipliers gave results identical to those without
`trait_attack`. It is one configuration with one seed.

**E3, met on 2026-12-20.** Until then `trophic` stopped with “does not
yet work” for the lottery (`recruitment = "lottery"`), for several
traits, `loci`, `immigrant_selection` (`TRUE` and `"two_class"`) and
`variance_selection` in `evolution`, and habitat selection
(`dispersal_rule = "habitat_selection"`), which exists only with
`trophic`, stopped in the same way with `evolution`, `pool_from` and a
lottery. All these combinations now work. The model of each and the
criteria it had to meet were fixed and committed before the
implementation, in `data-raw/validation_trophic_e3.R`, and the work came
in three parts. (i) With `evolution`, consumers are not selected by the
environment; several traits respond to the trophic gradient through G
\beta\\ \Delta t (Lande 1979), and each entry of `trait_attack` may name
the axis it reads; allele frequencies change by p (1 - p)\\ a \beta\\
\Delta t; trophic selection is directional only, so the genetic variance
does not respond to it; with `immigrant_selection = TRUE` the filter on
arrival is the fitness of the niche alone. (ii) With a lottery, the
microsites limit basal species only and consumers stay outside them,
limited by their food, as without a lottery; with `deterministic = TRUE`
the lottery takes expected values. (iii) With habitat selection and
`evolution`, an emigrant compares its own prospects, given the genetic
state of its source and the phenotype it would express at the
destination, and gene flow follows the emigrants that settle; with
`pool_from`, a closed site is not a destination; with a lottery, the
rate compared projects the lottery of the step and of the next. The rule
of consumers under a lottery and the rate of habitat selection under a
lottery are choices of this package, without a published model behind
them. Of the 42 parts of the criteria, 41 passed in the first run, each
exact result within a tolerance of 10^{-10} over 200 steps or 10^{-12}
in one step, and with the combinations switched off the results were
identical to those without them. The criterion that failed, T10 (e), was
an ecological expectation, not a test of the implementation: with the
predator in one of two sites, the prey was expected to settle in the
other, and it settled in the site of the predator instead, because the
predator leaves fewer survivors and offspring there, so that a larger
share of the offspring recruits into the microsites. The engine and a
calculation by hand agree on the rates. Four departures from the design,
all recorded in the script, were accepted before registration: a wrapper
error in the first run of T2, corrected without changing the criterion;
a post hoc version of T1 (b) with a lower mortality of the consumer; T1
(b) with a lottery formed only with evolution, since `trait_attack`
requires it; and, in T6 (d) and T10 (f), runs set up differently from
the design where the design could not be formed. The script also
declares where the coverage is weak, as in T8 (f), where habitat
selection settles emigrants only at the first step. What `trophic` still
refuses is refused by design, with the reason on the help page and in
the error: habitat selection without `deterministic = TRUE` (it works on
expected flows), hence with a lottery with random draws;
`basal = "ricker"` with a lottery, since both are forms of the
competition among basal species; `dormancy` with a lottery (see
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)
above); and `evolution` with the lineages of
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md).
Two limits of
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
itself hold with or without `trophic`: `mutation_var` and `loci` are not
available with several traits.

**E4, met on 2026-12-25.** Three published models with consumers are
registered in the technical appendix, each with criteria fixed before
running and all of them passed: [Haegeman & Loreau (2014) and Guariento
et
al. (2026)](https://provetelab.org/comdynamite/articles/replication-appendix.html#consumers),
run on 2026-11-29 and registered now, and [McPeek et
al. (2024)](https://provetelab.org/comdynamite/articles/replication-appendix.html#mcpeek2024).
Since the three have linear responses, a new validation compared the
type II response and interference with the differential equations solved
by independent software (`data-raw/validation_trophic_type2.R`), and its
four criteria passed. The replication of the experiment of [Livingston
et
al. (2017)](https://provetelab.org/comdynamite/articles/replication-appendix.html#livingston2017),
which also uses consumers, remains partial, and its difference was not
traced to a single cause; E4 does not rest on it. The lottery with
consumers and habitat selection with a lottery have no published model
to reproduce, and were checked only against the calculations of E3.

**E5, met on 2026-12-25.** A new section Conventions of the help page
states the choices of the engine: rates taken at the start of the step,
dispersal as a probability and how to obtain it from a rate, the order
of events against that of the code of McPeek et al. (2024), interference
that counts the consumer itself and how to count only the others, and
the place of the efficiency. The rules of the lottery and of habitat
selection that follow no published model are identified as choices of
the package in their own sections.

**E6, not completed.** E1 to E5 were met on 2026-12-25, in the version
that removed the label.

### `adaptive_dynamics()`

Assessed on 2026-12-20, against the main branch after version 0.19.0.

**E1, met.** The help page gives the central differences behind the
selection gradient, the second derivative of the invasion fitness and
the derivative of the gradient, how singular strategies are located, the
admissible range of every argument, the assumptions (one scalar trait,
clonal inheritance, a monomorphic resident at a point equilibrium, a
rare mutant and small mutations) and the limits (numerical derivatives
with a fixed step; singular strategies found by a change of sign on the
grid, so that a zero without a change of sign is missed; no analysis
after branching). The references were checked against their digital
object identifiers.

**E2, met.** The tests of `tests/testthat/test-adaptive.R` cover every
line of `R/adaptive.R`, check each input error and the warning, and
include analytical results: the four kinds of singular strategy of
quadratic fitness functions, the singular strategies of Guariento et
al. (2026) and their class, and the branching threshold of Gaussian
competition, with the second derivatives compared with their formulas.
The assessment found and fixed two errors: a singular strategy on the
first or last inner value of the grid was missed, and a strategy with a
second derivative of zero was classified by rounding noise; it is now
reported as degenerate.

**E3, met.** The function is standalone by design: it takes an invasion
fitness as an R function and plugs into no engine, so no option of the
engines applies to it. The help page states this and how the engine can
supply the fitness, through
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
with `deterministic = TRUE` and
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md).

**E4, met on 2026-12-20.** Two validations with criteria fixed before
running are registered in the [technical
appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#adaptive).
The branching threshold of Gaussian competition (Dieckmann & Doebeli
1999) was reproduced at eleven ratios of the widths of competition and
carrying capacity, with the fitness written analytically and computed by
the engine (B1 to B6 pass). The singular strategies of Guariento et
al. (2026), whose first validation had passed only post hoc, were
reproduced at four new carrying capacities with the exact step of the
logistic (A1^\prime and A2^\prime pass), with a consistent bias of about
0.004 in the singular strategy from the engine, within the tolerance.

**E5, met.** The section Conventions of the help page states the choices
the source leaves open: invasion requires a strictly positive fitness;
evolutionary and convergence stability are strict inequalities with a
tolerance relative to the largest second derivative, and a derivative
within it gives a strategy reported as degenerate; convergence stability
comes from the numerical derivative of the gradient; the analysis is
deterministic, without the dynamics of the canonical equation; the
fitness is given by the user, with `NA` for residents that cannot
persist, and is checked to be zero for a mutant equal to the resident;
the step is relative to the width of the range; and the direction of
selection is `NA` when the gradient changes sign without a singular
strategy being detected.

**E6, not completed.** E1 to E5 were met on 2026-12-20, but the label
was removed without a minor release in which the interface stayed the
same.

### `trophic_levels()` and `trophic_stats()`

Assessed on 2026-12-20, against the main branch after version 0.19.0.

**E1, met.** The help page of
[`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md)
gives the equation of the levels (1 for a basal species, otherwise one
plus the lowest level among the prey) and its equivalence with the
shortest path to a basal species, the admissible values of the attack
rates, and the limits: with `trait_attack` the levels come from the base
rates alone, with rates per site a link counts if present in any site,
and the list returned by
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
carries no settings. The help page of
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)
states that each statistic is the one of
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md)
on the species of a level, defines `species` and `persisting`, and gives
the admissible values of `x` and `levels`. The references (Guzman et
al. 2019; Williams & Martinez 2004) were checked against their digital
object identifiers.

**E2, met.** The tests of `tests/testthat/test-trophic-stats.R` cover
every line of `R/trophic_stats.R` and check each input error, including
those raised through the shared check of the abundances (missing,
infinite, negative and non-numeric values). The exact results are the
levels of a web with an omnivore and a loop without basal species,
written by hand, and the identity between each row of
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)
and
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md)
on the species of that level.

**E3, met.** Both functions read the settings of an `mc_sim` from
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
with `trophic`, including `trait_attack` with `evolution` and attack
rates per site, both tested.
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)
also takes `mc_data` objects, matrices, data frames and arrays. Two
inputs are refused by design, with the reason on the help page and in
the error: the result of
[`food_web_dynamics()`](https://provetelab.org/comdynamite/reference/food_web_dynamics.md),
which has one site and one population per level, so that there is no
diversity within a level to summarise, and the list returned by
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md),
which has neither species names nor settings; its `history` is taken
with the species named and `levels`. The abundances of
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
are taken as a matrix or array with `levels`.

**E4, met.** The functions implement a statistic, without a published
model to reproduce, so the criterion is met with independent software:
on 200 random food webs of 2 to 15 species, with loops and chains of
four or more levels, the levels are identical to one plus the shortest
path to a basal species computed by igraph
([`igraph::distances()`](https://r.igraph.org/reference/distances.html),
with edges from consumer to prey), and the direction of the edges is
itself tested on a chain. The statistics by level are those of
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md),
tested for identity.

**E5, met.** Trophic level has competing definitions that differ with
omnivory (Williams & Martinez 2004). The help page states the choice of
the package, the shortest chain, and its reason (whole levels that can
group species, and no need for diet proportions), and
[`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)
takes any other levels in `levels`, so the alternatives are available
without an argument. The other conventions are documented: links are
binary (a rate above 0), cannibalism is refused as in
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md),
a species without links counts as basal, species without a level are
left out, `species` counts extinct species, and `persisting` is judged
on the last step alone.

**E6, not completed.** E1 to E5 were met on 2026-12-20, but the label
was removed without a minor release in which the interface stayed the
same.

### `dispersal_lineages()`

Assessed on 2026-12-20, against the main branch after version 0.19.0; E3
on 2026-12-21.

**E1, met.** The help page gives the expansion of every input in blocks,
so that the lineages of a species share its growth rates, its
competition coefficients, its attack rates and its mortality, and the
term of interference computed with the abundance of the species; the
admissible range of every argument; the assumptions (clonal
reproduction, a propensity inherited without error and without mutation,
lineages that differ only in dispersal); and the limits, among them that
every output counts lineages and that the engines refuse `evolution`
with lineages. The reference was checked against its digital object
identifier. The assessment of E3 found that the sentence on interference
described what the code did not yet do; the code was corrected to match
it.

**E2, met.** The tests of `tests/testthat/test-habitat-selection.R` and
`tests/testthat/test-lineages-e3.R` cover every line of
`R/dispersal_lineages.R`, check each input error and each refusal, and
include exact results: the sum of the lineages of a species with equal
propensities equals the run of the species without lineages, and one
step with different propensities equals the run of the species at their
mean.

**E3, met on 2026-12-21.** An audit of every option of the four engines
found that the lineages of a species already acted as the species in
most of them, and that five cases ran without an error and were wrong:
interference used the abundance of the lineage; extirpation and
disturbance with a sensitivity below 1 removed the lineages of a species
in a site one by one; each lineage received the seeds of its species;
the `threshold` of
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
was applied to each lineage; and in
[`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)
the lineages of a species competed less than its individuals and could
speciate. Criteria were fixed and committed before any change, in
`data-raw/validation_lineages_e3.R`. The inputs now carry the species of
each lineage to the engine, which sums the lineages of a species where
the species acts as one (a sixth case, the loss of the bank of
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)
under disturbance, was found and corrected in the same way);
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md)
divides the seeds of a species among its lineages; and the evolving
engine refuses lineages, since its competition comes from the separation
times of the tree. All twelve criteria passed in the first run: with
equal propensities the summed lineages equal the whole species within a
relative difference of 1.6 \times 10^{-14} (tolerance 10^{-10}) across
the options of the engines, habitat selection and the mean-field
lottery, and in distribution with random draws (largest \|z\| 2.87,
limit 3); the lineages of a species in a site are lost together in every
event; and the frequencies of the lineages stay constant when nothing
favours one of them. The design of the lottery in one criterion was
chosen from probes before the criteria were fixed, because sites with
the same number of microsites, all taken, make habitat selection decide
a tie by rounding, with or without lineages; the script records this,
the weak coverage and the checks added after the criteria. What the
function still refuses is refused by design, with the reason on the help
page and in the error: `evolution` in the four engines, since the
lineages of a species would diverge in their trait and stop being types
of one species that differ only in dispersal; the evolving engine;
habitat selection without `deterministic = TRUE` in
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md);
and a start that is not a whole number per lineage in runs with random
draws.

**E4, met.** The replication of McPeek et al. (2024), with criteria
fixed before running, is registered in the [technical
appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#mcpeek2024).
A transcription of the dynamics of the authors’ code in plain R loops
agreed with the engine within a relative difference of 8.4 \times
10^{-14} with noise (threshold 10^{-8}), unchanged after the corrections
of E3. The full replication reproduced the evolved propensities of their
Table 1 within 0.1 in 31 of 37 cells with passive dispersal (84%,
against a criterion of 80%) and 39 of 39 with habitat selection; the
category of the distortion of abundances relative to the module without
noise (inflated, depressed or unchanged) in 35 of 36 and 36 of 36 cells
of their Table 2; and the mean of \|\text{ratio} - 1\|, 0.102 with
passive dispersal and 0.308 with habitat selection, against 0.104 and
0.308 in the article. An earlier test whose scenarios were not the
design of the article was replaced, as E4 requires, before a new run.

**E5, met.** The help page documents each choice the source leaves open
or where the package departs from the code of the authors: the start
divided among the lineages (their code gives the start of the species to
each lineage, and the help says how to reproduce it), the seeds shared
among the lineages, losses and the threshold acting on the species, the
default propensities (the 21 types of the article), the weighting of
[`summary()`](https://rdrr.io/r/base/summary.html), the names of the
lineages, the census after dispersal rather than after regulation, and
the dependence of habitat selection on rounding when sites start equal.

**E6, not completed.** E1 to E5 were met on 2026-12-21, but the label
was removed without a minor release in which the interface stayed the
same.

## References

Chesson, P. (1994). Multispecies competition in variable environments.
*Theoretical Population Biology*, 45, 227–276.
<https://doi.org/10.1006/tpbi.1994.1013>

Chesson, P. (2000). Mechanisms of maintenance of species diversity.
*Annual Review of Ecology and Systematics*, 31, 343–366.
<https://doi.org/10.1146/annurev.ecolsys.31.1.343>

Dieckmann, U., & Doebeli, M. (1999). On the origin of species by
sympatric speciation. *Nature*, 400, 354–357.
<https://doi.org/10.1038/22521>

Ellner, S. P., Snyder, R. E., & Adler, P. B. (2016). How to quantify the
temporal storage effect using simulations instead of math. *Ecology
Letters*, 19, 1333–1342. <https://doi.org/10.1111/ele.12672>

Guariento, R. D., Meirelles-Pereira, F., da Rocha Gripp, A., Santangelo,
J. M., Carneiro, L. S., & Caliman, A. (2026). Defense-competition
trade-offs shape prey eco-evolutionary dynamics across environmental
gradients. *Ecology*, 107, e70518. <https://doi.org/10.1002/ecy.70518>

Guzman, L. M., Germain, R. M., Forbes, C., Straus, S., O’Connor, M. I.,
Gravel, D., Srivastava, D. S., & Thompson, P. L. (2019). Towards a
multi-trophic extension of metacommunity ecology. *Ecology Letters*, 22,
19–33. <https://doi.org/10.1111/ele.13162>

Lande, R. (1979). Quantitative genetic analysis of multivariate
evolution, applied to brain:body size allometry. *Evolution*, 33,
402–416. <https://doi.org/10.1111/j.1558-5646.1979.tb04694.x>

McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The
evolution of passive dispersal versus habitat selection have differing
emergent consequences in metacommunities. *Philosophical Transactions of
the Royal Society B*, 379, 20230126.
<https://doi.org/10.1098/rstb.2023.0126>

Williams, R. J., & Martinez, N. D. (2004). Limits to trophic levels and
omnivory in complex food webs: theory and data. *The American
Naturalist*, 163, 458–468. <https://doi.org/10.1086/381964>

Wisnoski, N. I., & Shoemaker, L. G. (2022). Seed banks alter
metacommunity diversity: the interactive effects of competition,
dispersal and dormancy. *Ecology Letters*, 25, 740–753.
<https://doi.org/10.1111/ele.13944>
