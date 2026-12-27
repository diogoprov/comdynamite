# Partition rescue among adaptation, immigration, gene flow and colonisation

Runs a simulation under every admissible combination of the switches of
[`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md)
and divides the persistence that they give, between the onset of a
change (`step`) and `horizon` steps later, among four mechanisms: local
adaptation (**A**), the arrival of individuals in the cells that their
species occupied at `step` (**D**, demographic rescue), the genes those
immigrants carry (**F**, gene flow), and the arrival of species in cells
where they were absent (**T**, colonisation: range shifts and turnover).

## Usage

``` r
rescue_partition(
  simulate,
  step,
  horizon,
  n_rep = 10,
  outcome = c("population", "species", "community"),
  seed = 1,
  n_boot = 999,
  level = 0.95,
  without_adaptation = c("freeze", "no_variance"),
  blocked = c("die", "stay")
)
```

## Arguments

- simulate:

  Function of one argument, an object from
  [`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md),
  that runs a simulation with it (as `counterfactual` of
  [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md))
  and returns the `mc_sim`. Its last step must be `step + horizon - 1`,
  or that step must be among its `record_steps`.

- step:

  The step at which the mechanisms are switched off, the onset of the
  change: one whole number, 1 or more.

- horizon:

  Number of steps over which persistence is measured: one whole number,
  1 or more.

- n_rep:

  Number of replicates. One whole number, 1 or more.

- outcome:

  The outcomes: any of `"population"`, `"species"` and `"community"`, or
  a named list of functions of `start`, the cells (sites x species)
  occupied at `step`, and `end`, the abundances at the end, that each
  give one number.

- seed:

  Integer that sets the seeds of the replicates. One finite whole
  number.

- n_boot:

  Number of bootstrap resamples of the replicates for the intervals; 0
  for none. One whole number.

- level:

  Level of the intervals. One number between 0 and 1.

- without_adaptation, blocked:

  What switching a mechanism off means, passed to
  [`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md):
  `"freeze"` or `"no_variance"` for adaptation, and `"die"` or `"stay"`
  for the individuals that would reach a closed cell. The defaults are
  those of
  [`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md);
  the others measure how much the partition depends on these choices.

## Value

A `rescue_partition` object, a list with:

- `shapley`: one row per outcome and mechanism, with `phi`, `share` and
  the interval (`lower`, `upper`);

- `total`: one row per outcome, with `n_rep`, the replicates used, `all`
  (\\v(\\A, D, F, T\\)\\), `none` (\\v(\emptyset)\\), `total`, their
  difference, which the values of `shapley` add up to, and its interval.
  A replicate whose outcome is `NA`, as the built-in ones are when no
  cell is occupied at `step`, has nothing to rescue: it is left out of
  that outcome, with a warning;

- `interactions`: one row per outcome and pair of mechanisms;

- `values`: \\v(S)\\ for each outcome and combination, with the switches
  and the standard deviation over replicates, to redo the calculation;

- `replicates`: the outcome of each replicate and combination;

- `settings`: the arguments. The session's random number generator is
  left as it was.

## Details

**The game.** Let \\v(S)\\ be the mean outcome over replicates when only
the mechanisms in \\S\\ act from `step` on. Gene flow needs immigrants,
so the admissible sets are those in which F comes with D: 12 of the 16
subsets. Immigrants and their genes form one union in the sense of Owen
(1977), in which D comes first: the contribution of each mechanism is
the average of its marginal effects over the 6 orders in which F comes
right after D, \$\$\phi_j = \frac{1}{6} \sum\_{\pi} \[v(P_j^\pi \cup
\\j\\) - v(P_j^\pi)\],\$\$ where \\P_j^\pi\\ are the mechanisms before
\\j\\ in the order \\\pi\\. An interaction between A or T and
immigration is thus split in halves, as between A and T, and an effect
that needs the genes of the immigrants goes all to F. (The Shapley value
over the 12 orders in which D merely comes before F would give D one
third of its interactions with A and with T.) The four values add up to
the whole effect of the mechanisms, \\v(\\A, D, F, T\\) -
v(\emptyset)\\: with a binary outcome, the excess probability of
persistence that they give. `share` is \\\phi_j / \sum \|\phi\|\\. The
interaction of two mechanisms is the factorial contrast \\v(B + i + j) -
v(B + i) - v(B + j) + v(B)\\, averaged over the admissible sets \\B\\ of
the other mechanisms; D and F have none.

**Outcomes**, at the end of step `step + horizon - 1`, relative to the
cells occupied at the start of `step`:

- `"population"`: the share of the occupied cells (sites x species) that
  still are;

- `"species"`: the share of the species present at `step` that persist
  in some site;

- `"community"`: the mean number of species per site, relative to that
  at `step`.

The same mechanism can act differently on each one. Colonisation cannot
keep a population, and the immigrants it brings compete with the
residents, so \\\phi_T\\ tends to be negative for `"population"`. For
`"species"` it includes the shift of the range of a species that follows
its environment, and for `"community"` the turnover of species, so it
can be positive there. The difference measures how much of the richness
kept comes from species other than those that were there.

**Pairing.** Each replicate runs the 12 combinations from the same seed,
so they are the same until `step` and the differences come from the
switches. `simulate` must draw its random numbers from the generator of
the session (as the functions of this package do); the function stops if
the cells occupied at `step` differ among the combinations of a
replicate. Intervals come from resampling replicates, with the 12
combinations of each kept together. Combinations run in parallel under a
plan of the future package, if you choose one.

## References

Shapley, L. S. (1953). A value for n-person games. In *Contributions to
the Theory of Games II* (pp. 307–318). Princeton University Press.
[doi:10.1515/9781400881970-018](https://doi.org/10.1515/9781400881970-018)

Owen, G. (1977). Values of games with a priori unions. In *Mathematical
Economics and Game Theory: Essays in Honor of Oskar Morgenstern* (pp.
76–88). Lecture Notes in Economics and Mathematical Systems. Springer.
[doi:10.1007/978-3-642-45494-3_7](https://doi.org/10.1007/978-3-642-45494-3_7)

Hufbauer, R. A., Szűcs, M., Kasyon, E., Youngberg, C., Koontz, M. J.,
Richards, C. M., Tuff, T., & Melbourne, B. A. (2015). Three types of
rescue can avert extinction in a changing environment. *Proceedings of
the National Academy of Sciences*, 112, 10557–10562.
[doi:10.1073/pnas.1504732112](https://doi.org/10.1073/pnas.1504732112)

## See also

Other simulation studies:
[`as.data.frame.mc_sim()`](https://provetelab.org/comdynamite/reference/as.data.frame.mc_sim.md),
[`equilibrium_check()`](https://provetelab.org/comdynamite/reference/equilibrium_check.md),
[`run_scenarios()`](https://provetelab.org/comdynamite/reference/run_scenarios.md),
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md)

## Examples

``` r
ls <- landscape_implicit(6)
tr <- species_traits(4)
run <- function(cf) {
  env <- env_over_time(ls$env, n_steps = 40, sd = 0, trend = 3, start = 21)
  simulate_metacommunity(ls, tr, competition_matrix(4, "none"), dispersal = 0.1,
                         n_steps = 40, seed_steps = 1:5, env_time = env,
                         evolution = evolution_control(genetic_var = 10),
                         counterfactual = cf)
}
rp <- rescue_partition(run, step = 21, horizon = 20, n_rep = 3, n_boot = 0)
rp
#> <rescue_partition> mechanisms off from step 21, outcomes after 20 steps, 3 replicates
#> A adaptation, D immigration, F gene flow, T colonisation
#> 
#> population: v(ADFT) = 0.429, v(none) = 0.0337, total = 0.396
#>  mechanism     phi   share lower upper
#>          A  0.0522  0.1197    NA    NA
#>          D  0.3485  0.7992    NA    NA
#>          F -0.0202 -0.0463    NA    NA
#>          T  0.0152  0.0347    NA    NA
#> 
#> species: v(ADFT) = 0.611, v(none) = 0.194, total = 0.417
#>  mechanism       phi     share lower upper
#>          A  0.00e+00  0.00e+00    NA    NA
#>          D  3.61e-01  8.67e-01    NA    NA
#>          F  5.56e-02  1.33e-01    NA    NA
#>          T -9.25e-18 -2.22e-17    NA    NA
#> 
#> community: v(ADFT) = 0.429, v(none) = 0.0337, total = 0.396
#>  mechanism     phi   share lower upper
#>          A  0.0522  0.1197    NA    NA
#>          D  0.3485  0.7992    NA    NA
#>          F -0.0202 -0.0463    NA    NA
#>          T  0.0152  0.0347    NA    NA
#> 
```
