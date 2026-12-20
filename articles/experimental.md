# Experimental functions and how they become stable

Some functions of comdynamite are marked **Experimental** in their
documentation and in what they print. The label means that the function
runs and has unit tests, but that we do not yet consider its results
ready to be relied on without checking them: it may not work with every
option of the engines it plugs into, its validation against published
results may be partial, or its interface may still change. This article
states the criteria a function must meet to lose the label, and records
where each experimental function stands. The criteria were fixed on
2026-12-12, before any function was assessed against them.

The package as a whole is still in the experimental stage of the
lifecycle of r-lib (<https://lifecycle.r-lib.org/articles/stages.html>),
so a function without the label is not a promise that its interface will
never change before version 1.0.0. It is a statement that the function
meets the criteria below, and renamed functions or arguments keep
working with a deprecation warning until 1.0.0.

## Criteria

A function stops being experimental when it meets all six criteria. Each
is checked against the code, the tests and the documentation as they are
on the main branch, and the assessment is recorded in this article and
in `NEWS.md`.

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

When a function meets the six criteria, the label is removed from its
help page, its print method and the help pages of the functions that
mention it, and `NEWS.md` records the change and points to this article.

## Status of the experimental functions

| Function | Assessed | Criteria not yet met |
|----|----|----|
| [`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md) | 2026-12-12, E5 2026-12-13, E3 2026-12-19, E4 2026-12-20 | E6 (see below) |
| [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md), including `trait_attack` | not yet |  |
| [`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md) and [`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md) | not yet |  |
| [`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md) | not yet |  |
| [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md) | not yet |  |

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
above. Two limits that are marked “not yet” belong to other options and
hold with or without a bank: habitat selection does not work with
`evolution`, and `trophic` does not work with several traits, `loci`,
`immigrant_selection` or `variance_selection` in `evolution`.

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

**E6, in its waiting period.** E1 to E5 were met on 2026-12-20, so the
period started then. E6 is met if the names and defaults of the
arguments of
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)
and the structure of its output do not change until the next minor
release after 0.19.0; the label is then removed.

## References

Chesson, P. (1994). Multispecies competition in variable environments.
*Theoretical Population Biology*, 45, 227–276.
<https://doi.org/10.1006/tpbi.1994.1013>

Chesson, P. (2000). Mechanisms of maintenance of species diversity.
*Annual Review of Ecology and Systematics*, 31, 343–366.
<https://doi.org/10.1146/annurev.ecolsys.31.1.343>

Ellner, S. P., Snyder, R. E., & Adler, P. B. (2016). How to quantify the
temporal storage effect using simulations instead of math. *Ecology
Letters*, 19, 1333–1342. <https://doi.org/10.1111/ele.12672>

Wisnoski, N. I., & Shoemaker, L. G. (2022). Seed banks alter
metacommunity diversity: the interactive effects of competition,
dispersal and dormancy. *Ecology Letters*, 25, 740–753.
<https://doi.org/10.1111/ele.13944>
