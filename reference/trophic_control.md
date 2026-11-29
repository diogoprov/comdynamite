# Settings for consumers in a metacommunity

**Experimental.** Turns some species of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
or
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
into consumers of others. Species with prey in `attack` are consumers;
the others are basal and grow, as without `trophic`, by Beverton-Holt
competition among themselves. At each step, consumer \\i\\ eats prey
\\j\\ at the type II rate \$\$f\_{ij} = \frac{a\_{ij} N_j}{1 + \sum_l
a\_{il} h\_{il} N_l},\$\$ with attack rates \\a\\ and handling times
\\h\\ (a linear response with `handling = 0`), from the abundances at
the start of the step. The expected abundance after the step is \$\$N_i
\exp\\(\sum_j e\_{ij} f\_{ij} - m_i - p_i)\\\Delta t\\\$\$ for a
consumer, with conversion efficiencies \\e\\, mortality \\m\\ and the
per capita rate \\p_i = \sum_c f\_{ci} N_c / N_i\\ at which its own
consumers eat it, and \$\$\frac{r N_j}{1 + \sum_l \alpha\_{jl} N_l}
\exp(-p_j \Delta t)\$\$ for a basal species, where the sum runs over
basal species only. Abundances are then drawn from a Poisson
distribution with that mean, as for basal species without consumers.
Growth rates and competition coefficients of consumers are not used.
Each trophic level, or each species, disperses with its own probability
through `dispersal`, which takes one value per species.

The rates are per unit of time and \\\Delta t\\ is `step_length`: the
update is exact for each process alone, and with a short step the model
approaches the continuous one of Haegeman & Loreau (2014) for a basal
growth rate \\r = 1 + b B \Delta t\\ and \\\alpha = b \Delta t\\, i.e.
logistic growth with intrinsic rate \\bB\\ and carrying capacity \\B\\.
With `deterministic = TRUE`, abundances are expected values instead of
draws: emigrants are the expected fraction of each population,
immigrants the expected flow, seeds their mean, and populations below
`threshold` are lost. This mode is meant for comparison with
differential equations, not for inference.

Without `trophic`, or with an `attack` matrix of zeros, results are the
same as before it existed, for the same seed. The interface will change
when the engine gets a general description of food webs (block A of the
roadmap).

## Usage

``` r
trophic_control(
  attack,
  handling = 0,
  efficiency = 1,
  mortality = 0,
  step_length = 1,
  deterministic = FALSE,
  threshold = 1e-06
)
```

## Arguments

- attack:

  Matrix of attack rates with species on rows (consumers) and columns
  (prey), 0 or more, named by species: all the species of the
  simulation, in any order. A species with a positive value in its row
  is a consumer, one without is basal. A species cannot eat itself. For
  rates that differ among sites, as in Haegeman & Loreau (2014), an
  array of species x species x sites, with the sites named or in their
  order.

- handling:

  Handling times, 0 or more: one value or a matrix like `attack`.

- efficiency:

  Conversion efficiencies, 0 or more: one value or a matrix like
  `attack`.

- mortality:

  Mortality rate of consumers, 0 or more: one value or one per species,
  named or in the order of `attack`; the values of basal species are not
  used.

- step_length:

  Length of a step in the units of the rates, a positive number.

- deterministic:

  Whether abundances are expected values instead of random draws.

- threshold:

  With `deterministic = TRUE`, the abundance below which a population is
  lost, 0 or more.

## Value

A list of class `trophic_control` with the settings.

## References

Haegeman, B., & Loreau, M. (2014). General relationships between
consumer dispersal, resource dispersal and metacommunity diversity.
*Ecology Letters*, 17, 175–184.
[doi:10.1111/ele.12214](https://doi.org/10.1111/ele.12214)

## See also

Other simulate metacommunities:
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md),
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md),
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md),
[`logistic_gradients()`](https://provetelab.org/comdynamite/reference/logistic_gradients.md),
[`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md),
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md),
[`persistence()`](https://provetelab.org/comdynamite/reference/persistence.md),
[`range_history()`](https://provetelab.org/comdynamite/reference/range_history.md),
[`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md),
[`simulate_logistic()`](https://provetelab.org/comdynamite/reference/simulate_logistic.md),
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
[`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md),
[`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md)

## Examples

``` r
# one resource and one consumer in two sites, as in Haegeman & Loreau (2014)
a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(c("R", "C"), c("R", "C")))
dt <- 0.05
troph <- trophic_control(a, mortality = 1, step_length = dt, deterministic = TRUE)
#> trophic_control() implements the method of:
#>   Haegeman, B., & Loreau, M. (2014). General relationships between consumer dispersal, resource dispersal and metacommunity diversity. Ecology Letters, 17, 175-184. https://doi.org/10.1111/ele.12214
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
start <- matrix(c(1, 1, 0.1, 0.1), 2, dimnames = list(NULL, c("R", "C")))
out <- mc_dynamics(matrix(c(1 + dt, 1), 2, 2, byrow = TRUE), diag(c(dt, 0)),
                   dispersal = c(0.01, 0.01), n_steps = 2000, seed_steps = numeric(0),
                   initial = start, species = c("R", "C"), trophic = troph)
out$abundance
#>         R         C
#> site1 0.5 0.2409755
#> site2 0.5 0.2409755
```
