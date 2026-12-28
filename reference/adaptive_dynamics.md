# Adaptive dynamics of a single trait

Analyses the evolution of a continuous trait by small mutations with the
tools of adaptive dynamics (Geritz et al. 1998), from an invasion
fitness given by the user: the per-capita growth rate of a rare mutant
with trait \\y\\ in a population of residents with trait \\x\\ at their
ecological equilibrium, \\W(y, x)\\, with \\W(x, x) = 0\\. The function
computes the pairwise invasibility plot (PIP), the selection gradient
\\D(x) = \partial W(y, x) / \partial y\\ at \\y = x\\, and the singular
strategies \\x^\*\\ where \\D(x^\*) = 0\\. Each singular strategy is
classified by two conditions: evolutionary stability (ES, no nearby
mutant can invade, so \\\partial^2 W / \partial y^2 \< 0\\) and
convergence stability (CS, nearby residents evolve towards it, so \\dD /
dx \< 0\\). A strategy that is both is a continuously stable strategy
(CSS), the end point of evolution; CS without ES is a branching point,
where the population splits into two; ES without CS is a "Garden of
Eden" that cannot be reached; and neither is a repeller. When one of the
two derivatives is zero the strategy is reported as degenerate (see
Conventions). Without an interior singular strategy, selection is
directional and the trait evolves to a limit of `range`.

## Usage

``` r
adaptive_dynamics(fitness, range = c(0, 1), n = 101, h = 1e-04, tol = 1e-06)
```

## Arguments

- fitness:

  A function of the trait of the mutant (`invader`, a number) and of the
  residents (`resident`, a number), in that order, returning the
  invasion fitness, one number. It must take two arguments, be zero when
  the two are equal, and return `NA` where the resident population
  cannot persist.

- range:

  The range of the trait: two finite, increasing numbers.

- n:

  The number of trait values on the grid of the PIP and of the selection
  gradient: a whole number of at least 5. The PIP takes `n^2`
  evaluations of `fitness`.

- h:

  The step of the numerical derivatives, as a fraction of the width of
  `range`: above 0, below 0.1 and below `1 / (2 * (n - 1))`.

- tol:

  The relative tolerance below which a second derivative, or \\W(x,
  x)\\, counts as zero (see Conventions): at least 0 and below 1.

## Value

A list of class `adaptive_dynamics` with `pip` (a data frame with
`resident`, `invader` and `fitness`), `gradient` (a data frame with
`resident` and `gradient`, on the inner values of the grid), `singular`
(a data frame with the singular strategies `x`, the logical columns `es`
and `cs`, `NA` when the derivative is zero within the tolerance, their
`type`, one of `"CSS"`, `"branching point"`, `"Garden of Eden"`,
`"repeller"` or `"degenerate"`, and the derivatives `curvature`, \\E\\,
and `convergence`, \\C\\), `direction` (where selection leads without an
interior singular strategy: `"upper"`, `"lower"` or `NA`) and `range`.
Its [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
draws the PIP with ggplot2: shaded where the mutant invades, with the
singular strategies marked.

## Details

**Equations.** With \\W(y, x)\\ the invasion fitness and \\s\\ the step
of the derivatives (`h` times the width of `range`), the function
computes by central differences \$\$D(x) = \frac{W(x + s, x) - W(x - s,
x)}{2 s}, \quad E(x) = \frac{W(x + s, x) - 2 W(x, x) + W(x - s,
x)}{s^2}, \quad C(x) = \frac{D(x + s) - D(x - s)}{2 s},\$\$ the
estimates of the selection gradient, of \\\partial^2 W / \partial y^2\\
at \\y = x\\, and of \\dD / dx\\. The gradient is computed on the
`n - 2` inner values of the grid. A singular strategy is located where
\\D\\ changes sign between two neighbouring grid values (and refined
with [`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) to a
precision of \\10^{-4} s\\), or where \\D\\ is exactly zero on a grid
value and has opposite signs half a grid interval to each side. It is ES
when \\E(x^\*) \< 0\\ and CS when \\C(x^\*) \< 0\\.

**Assumptions.** These are those of adaptive dynamics (Geritz et al.
1998): one scalar trait; clonal inheritance; a monomorphic resident
population at a point equilibrium of its ecological dynamics (not a
cycle); a mutant that is rare, so that its growth depends only on the
resident; and mutations of small effect, so that the local derivatives
of \\W\\ decide the outcome. `fitness` must satisfy \\W(x, x) = 0\\.

**Limits.** The derivatives are numerical, with a fixed step, so
`fitness` must be smooth at that scale. Singular strategies are found by
a change of sign of \\D\\ on the grid: one where \\D\\ touches zero
without changing sign, or two closer than a grid interval, are missed,
and so is one on the limits of `range`, where the gradient is not
computed. The classification is local. The function does not follow the
population after a branching point (no dimorphic analysis), and it does
not simulate the dynamics of the trait.

**Relation to the engines.** The function is standalone by design: it
takes any invasion fitness as an R function and does not call the
simulation engines, so none of their options applies to it. The engine
can supply \\W\\: with
[`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
and `deterministic = TRUE`,
[`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
runs the resident to its equilibrium, and the fitness of a mutant added
at a very low density is the log of its change over one step, divided by
the step length (`data-raw/validation_adaptive_dynamics.R` in the source
of the package).

## Conventions

Where Geritz et al. (1998) leave a choice open, or a numerical choice
had to be made, the function follows these conventions.

- A mutant invades when \\W \> 0\\, strictly; \\W = 0\\ is drawn as
  failure in the PIP.

- ES and CS are strict inequalities with a tolerance. With \\m =
  \max(\|E\|, \|C\|, \|C - E\|)\\ at the singular strategy (\\C - E\\ is
  the mixed derivative \\\partial^2 W / \partial x \partial y\\), a
  derivative within `tol` times \\m\\ of zero has no sign: `es` or `cs`
  is then `NA` and the `type` is `"degenerate"`, because the second
  derivatives do not decide the case and the classification of Geritz et
  al. (1998) does not apply. Otherwise ES is \\E \< 0\\ and CS is \\C \<
  0\\. `tol = 0` treats only exact zeros as degenerate. With `h` much
  smaller than its default, rounding errors of the order of \\10^{-16}
  \max\|W\| / s^2\\ in \\E\\ can exceed the tolerance.

- CS is taken from the numerical derivative of \\D\\ along the trait,
  not from the sum of \\\partial^2 W / \partial y^2\\ and the mixed
  derivative; the two are equal for a smooth \\W\\.

- The analysis is deterministic and static: it gives the direction of
  selection and the kind of each singular strategy, not the speed of
  evolution, which in the canonical equation of adaptive dynamics also
  depends on mutation and population size.

- `fitness` is given by the user, and `NA` means that the resident
  cannot persist at that trait value. Such values are left out of the
  gradient and drawn apart in the PIP.

- \\W(x, x) = 0\\ is checked on the grid: the function warns, and
  continues, when \\\|W(x, x)\|\\ exceeds `tol` times the largest
  \\\|W\|\\ of the PIP, since a fitness obtained by simulation is zero
  only approximately.

- `h` is relative to the width of `range`, so that the same value suits
  traits on any scale. All evaluations stay inside `range`, which
  requires `h` below `1 / (2 * (n - 1))`.

- `direction` is `"upper"` or `"lower"` only when the gradient has one
  sign on the whole grid where it is defined. It is `NA` when a singular
  strategy was found, and also when the gradient changes sign or is zero
  somewhere without a singular strategy being detected (for instance
  across a gap of `NA`).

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
#> Adaptive dynamics on 0.05 to 1.00 
#> singular strategy x* = 0.37: CSS (ES TRUE, CS TRUE)
if (requireNamespace("ggplot2", quietly = TRUE)) plot(ad)
```
