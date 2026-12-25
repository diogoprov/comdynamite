# Partitioning rescue: definition and known cases

When the environment changes, a population can persist because it
adapts, because individuals of its species keep arriving, because those
immigrants carry genes that help it adapt, or because the species moves
to sites that become suitable.
[`rescue_partition()`](https://provetelab.org/comdynamite/reference/rescue_partition.md)
divides the persistence that these mechanisms give into four parts. This
article states the definition and checks it on six cases whose answers
are known before running them. The cases were fixed before the code was
checked against them, as phase 0 of the plan for question 27 of
`dev/perguntas-em-aberto.md` asks.

``` r

library(comdynamite)
options(comdynamite.cite = FALSE)
```

## Definition

The change starts at step `step`, t₀. From then on, each mechanism can
be switched off with
[`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md):

| Mechanism | Switched off |
|----|----|
| **A**, local adaptation | genetic means frozen; the genetic variance stays in the phenotypic variance |
| **D**, immigration | no individual arrives in a cell (site × species) that was occupied at t₀, recolonisation after a local extinction included (the rescue effect of Brown & Kodric-Brown 1977) |
| **F**, gene flow | the immigrants of D arrive with the genetic mean of the population that receives them, or with its mean at t₀ if it is gone |
| **T**, colonisation | no individual arrives in a cell that was empty at t₀ |

Blocked individuals emigrate and die, so the sources are the same in
every scenario. Gene flow needs immigrants, so 12 of the 16 combinations
of switches can be run. Let v(S) be the mean outcome over replicates
with only the mechanisms in S on. The whole effect is R = v({A, D, F,
T}) − v(∅), and each mechanism gets the average of its marginal effects
over a set of orders of arrival, φ_A + φ_D + φ_F + φ_T = R.

**Which orders.** Immigrants and their genes form one union in the sense
of Owen (1977), in which D comes first. The orders are the 6 in which F
comes right after D. With pure games, in which v is 1 when a given set
of mechanisms is on and 0 otherwise, the choice matters:

| v is 1 when on | 6 orders (Owen) | 12 orders with D before F |
|----------------|-----------------|---------------------------|
| D and T        | D ½, T ½        | D ⅓, T ⅔                  |
| A and D        | A ½, D ½        | A ⅔, D ⅓                  |
| A and T        | A ½, T ½        | A ½, T ½                  |
| D and F        | F 1             | F 1                       |
| D              | D 1             | D 1                       |

Over the 12 orders in which D merely comes before F, D arrives early
more often than A and T, and gets one third of its interactions with
them. A first version of the function and of the plan used those orders,
and this table is why they were replaced. The Shapley value over all 24
orders, with v(S ∪ {F}) = v(S) when D is off, treats D and T alike but
splits the last row but one in halves between D and F, although the
effect there comes from the genes.

**Outcomes**, `horizon` steps after t₀, relative to the cells occupied
at t₀:

1.  `"population"`: share of the occupied cells that still are;
2.  `"species"`: share of the species that persist in some site;
3.  `"community"`: mean richness per site relative to that at t₀.

A replicate with no occupied cell at t₀ has nothing to rescue. It is
left out of the outcome with a warning, and `n_rep` in `total` gives the
replicates used.

## Known cases

The first three cases use one small run in an implicit landscape, in
which the environment starts to rise at step 16.

``` r

run <- function(cf, dispersal = 0.1, genetic_var = 10, initial = NULL) {
  ls <- landscape_implicit(6)
  tr <- species_traits(4)
  env <- env_over_time(ls$env, 30, sd = 0, trend = 3, start = 16)
  simulate_metacommunity(ls, tr, competition_matrix(4, "none"), dispersal = dispersal,
                         n_steps = 30, seed_steps = if (is.null(initial)) 1:5 else integer(0),
                         initial = initial, env_time = env,
                         evolution = evolution_control(genetic_var = genetic_var),
                         counterfactual = cf)
}
phi <- function(rp) {
  x <- xtabs(phi ~ outcome + mechanism, rp$shapley)
  round(x[c("population", "species", "community"), ], 3)
}
```

**1. No dispersal.** Nothing arrives anywhere, so D, F and T change
nothing.

``` r

phi(rescue_partition(function(cf) run(cf, dispersal = 0), step = 16, horizon = 15,
                     n_rep = 2, n_boot = 0))
#>             mechanism
#> outcome          A     D     F     T
#>   population 0.375 0.000 0.000 0.000
#>   species    0.333 0.000 0.000 0.000
#>   community  0.375 0.000 0.000 0.000
```

**2. No genetic variance.** With G = 0 the means do not change, so A
changes nothing.

``` r

phi(rescue_partition(function(cf) run(cf, genetic_var = 0), step = 16, horizon = 15,
                     n_rep = 2, n_boot = 0))
#>             mechanism
#> outcome          A     D     F     T
#>   population 0.000 0.389 0.000 0.000
#>   species    0.000 0.167 0.000 0.000
#>   community  0.000 0.389 0.000 0.000
```

**3. Every cell occupied at t₀.** There is no empty cell to colonise, so
T changes nothing.

``` r

full <- matrix(30L, 6, 4, dimnames = list(NULL, paste0("sp", 1:4)))
phi(rescue_partition(function(cf) run(cf, initial = full), step = 1, horizon = 30,
                     n_rep = 2, n_boot = 0))
#>             mechanism
#> outcome           A      D      F      T
#>   population  0.052  0.385 -0.062  0.000
#>   species     0.062  0.188 -0.125  0.000
#>   community   0.052  0.385 -0.062  0.000
```

**4. A source and a sink.** One species, two sites, no adaptation. The
sink is 15 units from the optimum, and its population persists only
while immigrants arrive, so all of R is D. This is the sense of Box 6 of
Uecker et al. (2026), in which rescue is adaptation enough to persist
“were immigration cut off”.

``` r

sink <- function(cf) {
  ls <- landscape_implicit(2)
  ls$env <- c(50, 65)
  simulate_metacommunity(ls, data.frame(optimum = 50, sigma = 5, r_max = 3, row.names = "sp1"),
                         matrix(0.01, 1, 1), dispersal = 0.2, n_steps = 60,
                         seed_steps = integer(0),
                         initial = matrix(100L, 2, 1, dimnames = list(NULL, "sp1")),
                         counterfactual = cf)
}
rp <- rescue_partition(sink, step = 20, horizon = 41, n_rep = 3, outcome = "population",
                       n_boot = 0)
rp$shapley[, c("mechanism", "phi")]
#>   mechanism phi
#> 1         A 0.0
#> 2         D 0.5
#> 3         F 0.0
#> 4         T 0.0
```

**5. The same environment everywhere.** If every population of a species
has the same genetic mean, immigrants bring nothing new, and F should be
zero. Here all six sites have the same environment, every cell is
occupied from the start, and there is no drift (`ne_ratio = Inf`) and no
founder effect.

``` r

tr4 <- data.frame(optimum = c(44, 48, 52, 56), sigma = 10, r_max = 3,
                  row.names = paste0("sp", 1:4))
uniform <- function(cf, evolution = evolution_control(10, ne_ratio = Inf, founder = FALSE),
                    trend = 1.5) {
  ls <- landscape_implicit(6)
  ls$env[] <- 50
  env <- env_over_time(ls$env, 30, sd = 0, trend = trend, start = 16)
  simulate_metacommunity(ls, tr4, competition_matrix(4, "none"), dispersal = 0.1,
                         n_steps = 30, seed_steps = integer(0),
                         initial = matrix(30L, 6, 4, dimnames = list(NULL, rownames(tr4))),
                         env_time = env, evolution = evolution, counterfactual = cf)
}
phi(rescue_partition(uniform, step = 16, horizon = 15, n_rep = 4, n_boot = 0))
#>             mechanism
#> outcome          A     D     F     T
#>   population 0.927 0.010 0.000 0.000
#>   species    0.750 0.000 0.000 0.000
#>   community  0.927 0.010 0.000 0.000
```

The case says when F is zero, and the plan said less than that. Two
things make it differ from zero in the same landscape. With drift, the
means of the populations drift apart:

``` r

drift <- rescue_partition(function(cf) uniform(cf, evolution_control(10, ne_ratio = 0.5)),
                          step = 16, horizon = 15, n_rep = 4, n_boot = 0,
                          outcome = "population")
drift$shapley[, c("mechanism", "phi")]
#>   mechanism          phi
#> 1         A  0.817708333
#> 2         D  0.104166667
#> 3         F -0.005208333
#> 4         T  0.000000000
```

And with a faster change, some populations are lost and recolonised.
Without gene flow, the recolonisers carry the mean that the lost
population had at t₀, while their sources kept adapting:

``` r

lost <- rescue_partition(function(cf) uniform(cf, trend = 2), step = 16, horizon = 15,
                         n_rep = 4, n_boot = 0, outcome = "population")
lost$shapley[, c("mechanism", "phi")]
#>   mechanism        phi
#> 1         A 0.53125000
#> 2         D 0.11458333
#> 3         F 0.01041667
#> 4         T 0.00000000
```

**6. One species that must move.** Twelve sites on a line, with
dispersal between neighbours. The species starts in site 10, whose
environment is near its optimum, and the environment rises everywhere
from step 21, so the suitable sites move down the line.

``` r

shift <- function(cf) {
  ls <- landscape_points(cbind(x = 1:12, y = 0), env = seq(0, 110, by = 10),
                         disp_scale = 0.7)
  init <- matrix(0L, 12, 1, dimnames = list(NULL, "sp1"))
  init[10, 1] <- 50L
  env <- env_over_time(ls$env, 50, sd = 0, trend = 2, start = 21)
  simulate_metacommunity(ls, data.frame(optimum = 95, sigma = 6, r_max = 3, row.names = "sp1"),
                         matrix(0.01, 1, 1, dimnames = list("sp1", "sp1")), dispersal = 0.2,
                         n_steps = 50, seed_steps = integer(0), initial = init,
                         env_time = env, counterfactual = cf)
}
rp <- rescue_partition(shift, step = 21, horizon = 30, n_rep = 4, n_boot = 0)
phi(rp)
#>             mechanism
#> outcome          A     D     F     T
#>   population 0.000 0.117 0.000 0.117
#>   species    0.000 0.375 0.000 0.625
#>   community  0.000 0.492 0.000 0.792
```

For the species, most of the rescue is T: it persists by following its
environment, the shift of its range. For the populations present at t₀
the plan expected T to be zero, because a species alone brings no
competitors. T alone does change nothing for them, as the values of the
combinations show:

``` r

v <- rp$values[rp$values$outcome == "population", ]
stats::setNames(round(v$value, 3), v$combination)
#>  none     A     D    AD    DF   ADF     T    AT    DT   ADT   DFT  ADFT 
#> 0.000 0.000 0.000 0.000 0.000 0.000 0.000 0.000 0.233 0.233 0.233 0.233
```

But the new populations send immigrants back to the cells occupied at
t₀, so T acts through its interaction with D, and gets half of it:

``` r

rp$interactions[rp$interactions$outcome == "population", c("pair", "value")]
#>   pair     value
#> 1  AxD 0.0000000
#> 2  AxF 0.0000000
#> 3  AxT 0.0000000
#> 4  DxT 0.2333333
#> 5  FxT 0.0000000
```

## What changed in the plan

Phase 0 changed three things in `dev/plano-pergunta-27.md`. The
contributions are averaged over the 6 orders of the union of D and F,
not over the 12 orders with D before F. F is zero only without drift and
without loss and recolonisation, not whenever the environment is the
same everywhere. And with one species, T acts on the populations present
at t₀ through the immigrants of the new populations.

## References

Brown, J. H., & Kodric-Brown, A. (1977). Turnover rates in insular
biogeography: effect of immigration on extinction. *Ecology*, 58,
445–449. [doi:10.2307/1935620](https://doi.org/10.2307/1935620)

Owen, G. (1977). Values of games with a priori unions. In *Mathematical
Economics and Game Theory: Essays in Honor of Oskar Morgenstern*
(pp. 76–88). Lecture Notes in Economics and Mathematical Systems.
Springer.
[doi:10.1007/978-3-642-45494-3_7](https://doi.org/10.1007/978-3-642-45494-3_7)

Uecker, H. et al. (2026). Modeling evolutionary rescue. *EcoEvoRxiv*
(preprint). [doi:10.32942/x25d4t](https://doi.org/10.32942/x25d4t)
