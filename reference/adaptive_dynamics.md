# Adaptive dynamics of a single trait

**Experimental.** Analyses the evolution of a continuous trait by small
mutations with the tools of adaptive dynamics (Geritz et al. 1998), from
an invasion fitness given by the user: the per-capita growth rate of a
rare mutant with trait \\y\\ in a population of residents with trait
\\x\\ at their ecological equilibrium, \\W(y, x)\\, with \\W(x, x) =
0\\. The function computes the pairwise invasibility plot (PIP), the
selection gradient \\D(x) = \partial W(y, x) / \partial y\\ at \\y =
x\\, and the singular strategies \\x^\*\\ where \\D(x^\*) = 0\\. Each
singular strategy is classified by two conditions: evolutionary
stability (ES, no nearby mutant can invade, so \\\partial^2 W / \partial
y^2 \< 0\\) and convergence stability (CS, nearby residents evolve
towards it, so \\dD / dx \< 0\\). A strategy that is both is a
continuously stable strategy (CSS), the end point of evolution; CS
without ES is a branching point, where the population splits into two;
ES without CS is a "Garden of Eden" that cannot be reached; and neither
is a repeller. Without an interior singular strategy, selection is
directional and the trait evolves to a limit of `range`.

## Usage

``` r
adaptive_dynamics(fitness, range = c(0, 1), n = 101, h = 1e-04)
```

## Arguments

- fitness:

  A function of the trait of the mutant (`invader`, a number) and of the
  residents (`resident`, a number), in that order, returning the
  invasion fitness. It should return `NA` where the resident population
  cannot persist.

- range:

  The range of the trait, two numbers.

- n:

  The number of trait values on the grid of the PIP and of the selection
  gradient.

- h:

  The step of the numerical derivatives, as a fraction of the width of
  `range`.

## Value

A list of class `adaptive_dynamics` with `pip` (a data frame with
`resident`, `invader` and `fitness`), `gradient` (a data frame with
`resident` and `gradient`), `singular` (a data frame with the singular
strategies `x`, the logical columns `es` and `cs` and their `type`),
`direction` (where selection leads without an interior singular
strategy: `"upper"`, `"lower"` or `NA`) and `range`. Its
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method draws
the PIP with ggplot2: shaded where the mutant invades, with the singular
strategies marked.

## References

Geritz, S. A. H., Kisdi, E., Meszena, G., & Metz, J. A. J. (1998).
Evolutionarily singular strategies and the adaptive growth and branching
of the evolutionary tree. *Evolutionary Ecology*, 12, 35–57.
[doi:10.1023/A:1006554906681](https://doi.org/10.1023/A%3A1006554906681)

Guariento, R. D., Meirelles-Pereira, F., da Rocha Gripp, A., Santangelo,
J. M., Carneiro, L. S., & Caliman, A. (2026). Defense-competition
trade-offs shape prey eco-evolutionary dynamics across environmental
gradients. *Ecology*, 107, e70518.
[doi:10.1002/ecy.70518](https://doi.org/10.1002/ecy.70518)

## See also

Other simulate metacommunities:
[`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md),
[`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md),
[`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md),
[`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md),
[`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md),
[`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md),
[`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md),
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
# A prey that allocates x between consumption of a resource (g x) and defence against a
# predator (vulnerability f x^2), as in Guariento et al. (2026): the invasion fitness of a
# mutant y in the equilibrium of a resident x with the resource and, where it persists, the
# predator
p <- list(dN = 0.3, dP = 0.2, f = 4, g = 5, eN = 0.1, eP = 0.1, lambda = 1, K = 10, a = 2)
fitness <- function(invader, resident) {
  with(p, {
    N <- dP / (eP * f * resident^a)
    R <- K - g * resident * N / lambda
    P <- (eN * g * resident * R - dN) / (f * resident^a)
    if (R <= 0 || P <= 0) {
      R <- dN / (eN * g * resident)
      P <- 0
    }
    if (R >= K) return(NA)
    eN * g * invader * R - f * invader^a * P - dN
  })
}
ad <- adaptive_dynamics(fitness, range = c(0.05, 1))
#> adaptive_dynamics() implements the method of:
#>   Geritz, S. A. H., Kisdi, E., Meszena, G., & Metz, J. A. J. (1998). Evolutionarily singular strategies and the adaptive growth and branching of the evolutionary tree. Evolutionary Ecology, 12, 35-57. https://doi.org/10.1023/A:1006554906681
#>   Guariento, R. D., Meirelles-Pereira, F., da Rocha Gripp, A., Santangelo, J. M., Carneiro, L. S., & Caliman, A. (2026). Defense-competition trade-offs shape prey eco-evolutionary dynamics across environmental gradients. Ecology, 107, e70518. https://doi.org/10.1002/ecy.70518
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
ad
#> Adaptive dynamics (experimental) on 0.05 to 1.00 
#> singular strategy x* = 0.37: CSS (ES TRUE, CS TRUE)
plot(ad)
```
