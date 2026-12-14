# comdynamite

Methods that link traits, phylogenies, biogeography and metacommunities
in R, to analyse data and to simulate it.

The simulations work at the level of populations in ecological time:
abundances in every site grow, compete and disperse, and, when asked,
each population carries the genetic means of one or more traits that
evolve by selection and drift under quantitative genetics (Lande 1979),
with a covariance matrix *G* per species. Lineages can split into new
species inside the metacommunity, so the same run gives communities,
trait distributions of individuals and the true phylogeny. Because the
truth is known, the analysis functions of the package can be tested on
these simulations before they are applied to field data.

comdynamite is a modular framework rather than a model that contains the
others: processes are switched on as options (evolution, speciation,
disturbance, lottery recruitment, overlapping generations), in the
spirit of the flexible mechanistic models called for by Cabral, Valente
& Hartig (2017). The [nesting
map](https://provetelab.org/comdynamite/articles/replication.html) shows
which settings approximate six published models, which of their
mechanisms are missing, and what happened when we tried to reproduce the
results of Urban & De Meester (2009) and Leibold et al. (2019).

The package is written for community ecologists, biogeographers and
evolutionary biologists who analyse species composition, traits and
phylogenies across sites, and for methodologists who want to check, by
simulation, whether a method recovers a known process. It assumes
familiarity with R and with the methods it implements, whose original
papers each help page cites.

## What do you want to do?

**Analyse data**

| Question | Functions | Article |
|----|----|----|
| Which clades respond to the environment or to biogeographic events? | [`node_contrasts()`](https://provetelab.org/comdynamite/reference/node_contrasts.md), [`biogeography_matrix()`](https://provetelab.org/comdynamite/reference/biogeography_matrix.md), [`node_test()`](https://provetelab.org/comdynamite/reference/node_test.md) | [Analysing clades](https://provetelab.org/comdynamite/articles/analysing-clades.html) |
| Does phylogenetic composition follow the environment across the whole tree? | [`pcc_test()`](https://provetelab.org/comdynamite/reference/pcc_test.md), [`pcps_test()`](https://provetelab.org/comdynamite/reference/pcps_test.md), [`phylo_beta_test()`](https://provetelab.org/comdynamite/reference/phylo_beta_test.md) | [Testing the whole tree](https://provetelab.org/comdynamite/articles/whole-tree.html) |
| Which phylogenetic axis relates to a predictor? | [`phylo_vector()`](https://provetelab.org/comdynamite/reference/phylo_vector.md) | [Analysing clades](https://provetelab.org/comdynamite/articles/analysing-clades.html) |
| How much of trait or phylogenetic variation is due to environment and space? | [`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md), [`plot_trait_partition()`](https://provetelab.org/comdynamite/reference/plot_trait_partition.md) | [Analysing clades](https://provetelab.org/comdynamite/articles/analysing-clades.html) |
| My sites are neighbours: which null model? | [`torus_permutations()`](https://provetelab.org/comdynamite/reference/torus_permutations.md), [`rigid_permutations()`](https://provetelab.org/comdynamite/reference/rigid_permutations.md), [`patch_permutations()`](https://provetelab.org/comdynamite/reference/patch_permutations.md) | [Analysing clades](https://provetelab.org/comdynamite/articles/analysing-clades.html) |
| How do I format my own data? |  | [Preparing your data](https://provetelab.org/comdynamite/articles/preparing-data.html) |

**Simulate data**

| Question | Functions | Article |
|----|----|----|
| Dynamics with growth, competition and dispersal, as in Thompson et al. (2020) | [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md) | [Get started](https://provetelab.org/comdynamite/articles/comdynamite.html) |
| Static communities along gradients | [`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md), [`simulate_logistic()`](https://provetelab.org/comdynamite/reference/simulate_logistic.md) | [Testing the whole tree](https://provetelab.org/comdynamite/articles/whole-tree.html) |
| Assembly by rules, without dynamics, as in Kraft et al. (2007) | [`assemble_community()`](https://provetelab.org/comdynamite/reference/assemble_community.md) | [Landscapes, dispersal and time](https://provetelab.org/comdynamite/articles/landscapes-time.html#watching-assembly) |
| Traits with phylogenetic signal or under Ornstein-Uhlenbeck regimes | [`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md), [`trait_ou()`](https://provetelab.org/comdynamite/reference/trait_ou.md) | [Get started](https://provetelab.org/comdynamite/articles/comdynamite.html) |
| Local adaptation, migration load and evolutionary rescue, with one or several traits | [`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md), [`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md), [`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md) | [Evolution in ecological time](https://provetelab.org/comdynamite/articles/evolution-ecological-time.html) |
| Speciation inside the metacommunity, with the full and reconstructed trees | [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md), [`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md) |  |
| Individuals sampled from simulated populations, and tests of drift | [`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md), [`drift_test()`](https://provetelab.org/comdynamite/reference/drift_test.md) |  |
| Does a method work? Type I error and power by simulation | all of the above | [Evaluating methods](https://provetelab.org/comdynamite/articles/evaluating-methods.html) |

In R,
[`?comdynamite`](https://provetelab.org/comdynamite/reference/comdynamite-package.md)
gives the same map.

## Installation

``` r

install.packages("comdynamite", repos = c("https://diogoprov.r-universe.dev",
                                          "https://cloud.r-project.org"))
# or
remotes::install_github("diogoprov/comdynamite")
```

The examples and articles draw trees with
[treeshapesim](https://github.com/diogoprov/treeshapesim), which
installs from the same r-universe repository.
[`trait_gradient_bayes()`](https://provetelab.org/comdynamite/reference/trait_gradient_bayes.md)
fits its model in Stan through
[cmdstanr](https://mc-stan.org/cmdstanr/), which is not on CRAN and also
needs CmdStan:

``` r

install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
                                       "https://cloud.r-project.org"))
cmdstanr::install_cmdstan()
```

## Priors

Two functions are Bayesian, and both take their priors as arguments.
[`abc_table()`](https://provetelab.org/comdynamite/reference/abc_table.md)
draws the parameters of each simulation from uniform priors given in
`prior`, a named list with the lower and upper limit of each parameter,
for example `prior = list(log_dispersal = c(-3, -1), lambda = c(0, 1))`;
[`abc_fit()`](https://provetelab.org/comdynamite/reference/abc_fit.md)
then estimates the posterior from that reference table.
[`trait_gradient_bayes()`](https://provetelab.org/comdynamite/reference/trait_gradient_bayes.md)
puts a beta prior on the phylogenetic share (lambda) of each quantity,
with shape parameters `lambda_prior` (`c(1, 1)`, uniform, by default);
its help page lists the fixed priors of the other parameters, which are
set on the standardised scale of the trait.

## Large analyses

The permutations of
[`pcc_test()`](https://provetelab.org/comdynamite/reference/pcc_test.md),
[`pcps_test()`](https://provetelab.org/comdynamite/reference/pcps_test.md),
[`phylo_beta_test()`](https://provetelab.org/comdynamite/reference/phylo_beta_test.md)
and
[`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md)
run in parallel when you choose a plan with the future package, and
results can be reproduced with
[`set.seed()`](https://rdrr.io/r/base/Random.html) for any number of
workers.
[`node_test()`](https://provetelab.org/comdynamite/reference/node_test.md)
has its own `cores` argument: it took about 4 minutes with 600 species,
100 sites and 999 permutations on one core.

``` r

future::plan(future::multisession, workers = 4)
```

Computing time grows as a power of the number of sites, species and
permutations. The table gives the exponents of a regression of log time
on the logs of the three, fitted to 24 combinations of 25 to 200 sites,
25 to 100 species and 99 or 499 permutations of simulated incidence
data, and the time with 200 sites, 100 species and 499 permutations, on
one core of a laptop with R version 4.6.1 (script in
`data-raw/benchmark_regression.R`). An exponent of 1 means that time
doubles when that size doubles, and 0 that it does not change. Exponents
of permutations are a little below 1 because part of the time does not
depend on them. For
[`pcps_test()`](https://provetelab.org/comdynamite/reference/pcps_test.md)
the effect of sites grows with sites: time rose about fourfold from 100
to 200 sites. The time of
[`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md)
hardly depended on sites or species in this range.

| Function | Sites | Species | Permutations | Seconds |
|----|----|----|----|----|
| [`node_test()`](https://provetelab.org/comdynamite/reference/node_test.md) | 0.08 | 0.76 | 0.80 | 19.2 |
| [`pcc_test()`](https://provetelab.org/comdynamite/reference/pcc_test.md) | 0.43 | 0.84 | 0.86 | 0.97 |
| [`pcps_test()`](https://provetelab.org/comdynamite/reference/pcps_test.md) | 1.62 | 0.03 | 0.84 | 4.9 |
| [`phylo_beta_test()`](https://provetelab.org/comdynamite/reference/phylo_beta_test.md) | 1.16 | 0.44 | 0.84 | 1.3 |
| [`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md) | 0.01 | -0.29 | 0.78 | 0.45 |

Inputs can be tibbles of numeric columns, and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) or
[`tibble::as_tibble()`](https://tibble.tidyverse.org/reference/as_tibble.html)
turn results into tables.

## Example

``` r

library(comdynamite)
set.seed(1)
tr <- treeshapesim::sim_tree_shape(40)
sim <- simulate_metacommunity(
  landscape  = landscape_implicit(50),
  traits     = species_traits(tr, lambda = 1),
  alpha      = competition_matrix(tr, type = "phylo"),
  dispersal  = 0.01,
  n_steps    = 1000
)
sim$abundance  # sites x species
```

The [website](https://provetelab.org/comdynamite/) has the articles and
the function reference. To read the vignettes in R, install with
`build_vignettes = TRUE`.

## Related packages

- **[mcomsimr](https://github.com/plthompson/mcomsimr)**, by Patrick
  Thompson, is the original R implementation of the model of Thompson et
  al. (2020). comdynamite was written independently from the published
  equations. It differs in its conventions (`sigma` is the standard
  deviation of the Gaussian response, so it equals `sqrt(2)` times the
  niche breadth of Thompson et al.; `alpha[j, k]` is the effect of
  species k on species j) and adds phylogenetic traits and competition,
  grid landscapes on a torus with their restricted permutations, and
  abundances recorded over time.

- **[gen3sis](https://github.com/project-gen3sis/R-package)** (Hagen et
  al.

  2021. is a general engine for eco-evolutionary simulations on
        landscapes that change over geological time. Speciation,
        extinction, dispersal and trait evolution are simulated, so the
        **phylogeny is an outcome** of the simulation, and the
        ecological rules are functions that the user writes. comdynamite
        works in ecological time, at the level of populations and their
        quantitative genetics. In
        [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
        the **phylogeny is an input**: the tree is fixed and traits are
        placed on it with a chosen phylogenetic signal, which is what
        simulation studies of methods need, because tree shape and
        phylogenetic signal can be set independently and replicates can
        be paired by tree across scenarios. In
        [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)
        lineages also split inside the metacommunity, but over
        ecological rather than geological time and on a static set of
        sites. The two engines are complementary, and a phylogeny
        produced by gen3sis can be used as the regional pool of a
        comdynamite simulation.

- **[treeshapesim](https://github.com/diogoprov/treeshapesim)**
  simulates trees with separately controlled imbalance and branching
  times, to use as regional pools in comdynamite. Tree shape can then be
  a factor in the design of a simulation study:

  ``` r

  tr <- treeshapesim::sim_tree_shape(40, beta = -1, c = -0.5)
  sim <- simulate_metacommunity(landscape_implicit(20), species_traits(tr, lambda = 1),
                                competition_matrix(tr, type = "phylo"),
                                dispersal = 0.01, n_steps = 1000)
  ```

## Citation

Provete, D. B. (2026). comdynamite: Linking traits, phylogenies and
biogeography in metacommunities. R package.
<https://doi.org/10.5281/zenodo.23993533>

This DOI always points to the latest version; each release also has its
own DOI on Zenodo. In R, `citation("comdynamite")` gives the entry with
the installed version.

The article that describes the package is available as a preprint, not
yet peer reviewed:

Provete, D. B. (2026). comdynamite: an R package to simulate and infer
eco-evolutionary metacommunity dynamics, from populations to
biogeographic regions. EcoEvoRxiv. <https://doi.org/10.32942/X2PH68>

Many functions implement methods published by other authors. Please cite
those original papers too: each such function shows them the first time
it runs in a session,
[`method_references()`](https://provetelab.org/comdynamite/reference/method_references.md)
lists them by function, and `citation("comdynamite")` includes them.
`options(comdynamite.cite = FALSE)` turns the message off.

## Contributing

Bug reports, questions and suggestions are welcome as
[issues](https://github.com/diogoprov/comdynamite/issues); see the
[contributing
guide](https://provetelab.org/comdynamite/CONTRIBUTING.html). Please
note that the comdynamite project is released with a [Contributor Code
of Conduct](https://provetelab.org/comdynamite/CODE_OF_CONDUCT.html). By
contributing to this project, you agree to abide by its terms.

## References

Cabral, J. S., Valente, L., & Hartig, F. (2017). Mechanistic simulation
models in macroecology and biogeography: state-of-art and prospects.
*Ecography*, 40, 267–280. <https://doi.org/10.1111/ecog.02480>

Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., &
Vanoverbeke, J. (2019). Regional neutrality evolves through local
adaptive niche evolution. *Proceedings of the National Academy of
Sciences*, 116, 2612–2617. <https://doi.org/10.1073/pnas.1808615116>

Urban, M. C., & De Meester, L. (2009). Community monopolization: local
adaptation enhances priority effects in an evolving metacommunity.
*Proceedings of the Royal Society B*, 276, 4129–4138.
<https://doi.org/10.1098/rspb.2009.1382>

Lande, R. (1979). Quantitative genetic analysis of multivariate
evolution, applied to brain:body size allometry. *Evolution*, 33,
402–416. <https://doi.org/10.1111/j.1558-5646.1979.tb04694.x>

Thompson, P. L., Guzman, L. M., De Meester, L., Horváth, Z., Ptacnik,
R., Vanschoenwinkel, B., Viana, D. S., & Chase, J. M. (2020). A
process-based metacommunity framework linking local and regional scale
community ecology. *Ecology Letters*, 23, 1314–1329.
<https://doi.org/10.1111/ele.13568>

Hagen, O., Flück, B., Fopp, F., Cabral, J. S., Hartig, F., Pontarp, M.,
Rangel, T. F., & Pellissier, L. (2021). gen3sis: A general engine for
eco-evolutionary simulations of the processes that shape Earth’s
biodiversity. *PLoS Biology*, 19, e3001340.
<https://doi.org/10.1371/journal.pbio.3001340>

Colwell, R. K., & Winkler, D. W. (1984). A null model for null models in
biogeography. In D. R. Strong, D. Simberloff, L. G. Abele, & A. B.
Thistle (Eds.), *Ecological Communities: Conceptual Issues and the
Evidence* (pp. 344–359). Princeton University Press.
<https://doi.org/10.1515/9781400857081.344>

Kraft, N. J. B., Cornwell, W. K., Webb, C. O., & Ackerly, D. D. (2007).
Trait evolution, community assembly, and the phylogenetic structure of
ecological communities. *The American Naturalist*, 170, 271–283.
<https://doi.org/10.1086/519400>
