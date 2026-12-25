# Trait evolution along the tree

Species differ in several traits at once, those traits rarely evolve
independently, and their rates of evolution seem to vary among lineages.
This article covers how comdynamite simulates traits along a tree with
the truth kept for later comparison. The first part shows several
correlated traits under selective regimes
([`rate_matrix()`](https://provetelab.org/comdynamite/reference/rate_matrix.md),
[`trait_mk()`](https://provetelab.org/comdynamite/reference/trait_mk.md),
[`trait_ou()`](https://provetelab.org/comdynamite/reference/trait_ou.md),
[`plot_traits()`](https://provetelab.org/comdynamite/reference/plot_traits.md))
and community assembly in a space of several traits
([`assemble_community()`](https://provetelab.org/comdynamite/reference/assemble_community.md),
[`plot_assembly()`](https://provetelab.org/comdynamite/reference/plot_assembly.md)).
The second part shows rates of evolution that vary among branches
([`trait_rates()`](https://provetelab.org/comdynamite/reference/trait_rates.md),
[`history_rates()`](https://provetelab.org/comdynamite/reference/history_rates.md),
[`turnover_rates()`](https://provetelab.org/comdynamite/reference/turnover_rates.md),
[`food_web_rates()`](https://provetelab.org/comdynamite/reference/food_web_rates.md),
[`plot_rates()`](https://provetelab.org/comdynamite/reference/plot_rates.md))
and how well two estimators recover them. The third part builds a known
biogeographic history for Herodotools
([`region_pool()`](https://provetelab.org/comdynamite/reference/region_pool.md),
[`as_herodotools()`](https://provetelab.org/comdynamite/reference/as_herodotools.md),
[`arrival_ages()`](https://provetelab.org/comdynamite/reference/arrival_ages.md),
[`tip_history_metrics()`](https://provetelab.org/comdynamite/reference/tip_history_metrics.md)).

``` r

library(comdynamite)
```

## Correlated traits and assembly in trait space

``` r

set.seed(4)
tree <- treeshapesim::sim_tree_shape(60)
```

### Evolutionary rate matrices

Under multivariate Brownian motion, the changes of the traits per unit
time have a covariance matrix, the evolutionary rate matrix: its
diagonal holds the rate of each trait and its off-diagonal elements the
evolutionary covariances.
[`rate_matrix()`](https://provetelab.org/comdynamite/reference/rate_matrix.md)
builds it with the structures that mvMORPH fits (Clavel et al. 2015).
With one matrix for the whole tree:

``` r

rate_matrix(c(1, 0.5), correlation = 0.8)
#> <rate_matrix> default structure, 2 traits
#>           trait1    trait2
#> trait1 1.0000000 0.5656854
#> trait2 0.5656854 0.5000000
rate_matrix(1, correlation = 0.3, constraint = "equal", n_traits = 3)
#> <rate_matrix> equal structure, 3 traits
#>        trait1 trait2 trait3
#> trait1    1.0    0.3    0.3
#> trait2    0.3    1.0    0.3
#> trait3    0.3    0.3    1.0
```

With selective regimes, each regime can have its own matrix, constrained
in the ways of `mvMORPH::mvBM()`: proportional matrices, shared
eigenvectors, the same variances or the same correlations. Each matrix
is drawn as the ellipse of the changes of two traits in one unit of
time.

``` r

prop <- rate_matrix(c(1, 2), correlation = 0.6, constraint = "proportional",
                    scale = c(forest = 1, open = 3))
plot(prop) + ggplot2::ggtitle("proportional")
```

![](traits-tree_files/figure-html/unnamed-chunk-5-1.png)

``` r

flip <- rate_matrix(c(1, 1), correlation = list(forest = 0.8, open = -0.8),
                    constraint = "variance")
plot(flip) + ggplot2::ggtitle("equal variances")
```

![](traits-tree_files/figure-html/unnamed-chunk-5-2.png)

### Traits on a history of habitats

[`trait_mk()`](https://provetelab.org/comdynamite/reference/trait_mk.md)
simulates a discrete character on the tree, here the habitat of each
lineage, with changes inside branches.
[`trait_ou()`](https://provetelab.org/comdynamite/reference/trait_ou.md)
takes that mapped history as `regimes`, so that the rates (and, with
`alpha > 0`, the optima) change at the moment the habitat changes.
[`plot_traits()`](https://provetelab.org/comdynamite/reference/plot_traits.md)
draws the result as a phylomorphospace, with the branches coloured by
habitat, or, for one trait, as a traitgram.

``` r

habitat <- trait_mk(tree, q = 0.4, states = c("forest", "open"))
x <- trait_ou(habitat, sigma2 = flip, regimes = habitat)
plot_traits(x, habitat, regimes = habitat)
```

![](traits-tree_files/figure-html/unnamed-chunk-6-1.png)

``` r

plot_traits(x, habitat, traits = 1, regimes = habitat)
```

![](traits-tree_files/figure-html/unnamed-chunk-6-2.png)

Optima can also differ between traits. With a matrix `theta`, one row
per regime and one column per trait, the open habitat below moves the
optimum of the first trait only.

``` r

theta <- rbind(forest = c(0, 0), open = c(4, 0))
y <- trait_ou(habitat, alpha = 2, sigma2 = rate_matrix(c(1, 1), correlation = 0.5),
               theta = theta, regimes = habitat)
plot_traits(y, habitat, regimes = habitat)
```

![](traits-tree_files/figure-html/unnamed-chunk-7-1.png)

### Assembly in a space of several traits

[`assemble_community()`](https://provetelab.org/comdynamite/reference/assemble_community.md)
removes species by their distances in trait space. With correlated
traits, Euclidean distances count the shared direction of variation more
than once; the Mahalanobis distance treats each independent direction as
one axis, and `"standardized"` divides each trait by its standard
deviation in the pool. The help of
[`assemble_community()`](https://provetelab.org/comdynamite/reference/assemble_community.md)
discusses which to choose.
[`plot_assembly()`](https://provetelab.org/comdynamite/reference/plot_assembly.md)
shows the result in the metric of the assembly: for filtering, the
boundary of the filter around the optimum.

``` r

z <- trait_ou(tree, sigma2 = rate_matrix(c(1, 4), correlation = 0.9))
plot_assembly(assemble_community(z, 20, rule = "filtering", optimum = c(0, 0))) +
  ggplot2::ggtitle("Euclidean")
```

![](traits-tree_files/figure-html/unnamed-chunk-8-1.png)

``` r

plot_assembly(assemble_community(z, 20, rule = "filtering", optimum = c(0, 0),
                                 distance = "mahalanobis")) +
  ggplot2::ggtitle("Mahalanobis")
```

![](traits-tree_files/figure-html/unnamed-chunk-8-2.png)

Under limiting similarity, the contours have half the smallest distance
between the species kept, so that they touch but do not overlap.

``` r

plot_assembly(assemble_community(z, 20)) + ggplot2::ggtitle("Euclidean")
```

![](traits-tree_files/figure-html/unnamed-chunk-9-1.png)

``` r

plot_assembly(assemble_community(z, 20, distance = "mahalanobis")) +
  ggplot2::ggtitle("Mahalanobis")
```

![](traits-tree_files/figure-html/unnamed-chunk-9-2.png)

### A niche with several environmental axes

In the dynamic model,
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
takes one set of traits per environmental axis and a matrix `env` with
one column per axis; the growth rate of a species is the product of its
responses to each axis.
[`as_mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
keeps every axis, and
[`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md)
uses the first unless given another.

``` r

land <- landscape_grid(side = 6)
temperature <- species_traits(tree)
moisture <- species_traits(tree, rmax_range = c(1, 1))
env <- cbind(temperature = land$env, moisture = rev(land$env))
sim <- simulate_metacommunity(land, list(temperature = temperature, moisture = moisture),
                              competition_matrix(tree, "phylo"), n_steps = 200, env = env)
#> simulate_metacommunity() implements the method of:
#>   Thompson, P. L., Guzman, L. M., De Meester, L., Horváth, Z., Ptacnik, R., Vanschoenwinkel, B., Viana, D. S., & Chase, J. M. (2020). A process-based metacommunity framework linking local and regional scale community ecology. Ecology Letters, 23, 1314-1329. https://doi.org/10.1111/ele.13568
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
sim
#> <mc_sim> 36 sites x 60 species
#> species persisting: 44 of 60 
#> mean local richness: 6.08
head(as_mc_data(sim)$traits)
#>    optimum_temperature optimum_moisture
#> t1           14.297495         64.01584
#> t2            3.754062         40.16451
#> t3           37.814580         36.49067
#> t4           38.411454         39.94681
#> t5            9.640216         37.70469
#> t6           14.992236         34.72507
```

### Validation against mvMORPH

[`data-raw/validation_mvtraits.R`](https://github.com/diogoprov/comdynamite/blob/main/data-raw/validation_mvtraits.R)
compares
[`trait_ou()`](https://provetelab.org/comdynamite/reference/trait_ou.md)
with mvMORPH (version 1.2.3). Over 20000 simulations with two regimes
that change within branches, the covariances of the tips stayed within
2.9 Monte Carlo standard errors of their expected value, \sum_k R_k
\otimes C_k (mvMORPH’s `mvSIM()`: 2.8), and under an Ornstein-Uhlenbeck
process within 3.1 standard errors of the covariance of Hansen (1997).
Fitting `mvBM()` with the same constraint to simulated traits of 100
tips recovered each structure, with the median of 30 fits within 9% of
each element of the true matrices.

## Rates of trait evolution that vary among branches

Methods that estimate a rate of trait evolution for each branch of a
tree are increasingly used to ask where and why evolution sped up or
slowed down. Whether they can answer such questions depends on how well
they recover rates that are known, and that requires data simulated with
known rates. This section shows the three ways comdynamite generates
rates that vary among branches, and how well two estimators recover
them:

1.  rates as a statistical model of their own, with
    [`trait_rates()`](https://provetelab.org/comdynamite/reference/trait_rates.md);
2.  rates that follow the history of a discrete character along the
    tree, such as habitat or region, with
    [`trait_mk()`](https://provetelab.org/comdynamite/reference/trait_mk.md)
    and
    [`history_rates()`](https://provetelab.org/comdynamite/reference/history_rates.md);
3.  rates that follow ecological dynamics, the turnover of partners in a
    simulated metacommunity
    ([`turnover_rates()`](https://provetelab.org/comdynamite/reference/turnover_rates.md))
    or the trophic level in a food web
    ([`food_web_rates()`](https://provetelab.org/comdynamite/reference/food_web_rates.md)).

All of them give one rate per branch, which `trait_rates(edge_rates = )`
turns into trait values at the tips and nodes. The estimates in the last
part were computed in advance with
[`data-raw/vignette_rates.R`](https://github.com/diogoprov/comdynamite/blob/main/data-raw/vignette_rates.R),
which needs RRphylo and mvMORPH; the rest runs here.

``` r

set.seed(7)
tree <- treeshapesim::sim_tree_shape(40)
```

[`plot_rates()`](https://provetelab.org/comdynamite/reference/plot_rates.md)
colours each branch by its rate, on a logarithmic scale, from slow
(dark) to fast (light).

### Rates as a model

[`trait_rates()`](https://provetelab.org/comdynamite/reference/trait_rates.md)
draws the rate of each branch from one of three models: discrete shifts
that multiply the rate and pass to the descendants (`"shift"`), a rate
that drifts as geometric Brownian motion along the tree (`"gbm"`), or
rates drawn independently for each branch (`"iid"`). The trait then
evolves by Brownian motion with that rate on each branch.

``` r

shift <- trait_rates(tree, "shift", shifts = 2, shift_size = c(8, 1 / 8))
gbm <- trait_rates(tree, "gbm", rate_sd = 0.8)
iid <- trait_rates(tree, "iid", rate_sd = 0.8)
plot_rates(shift, title = "shift")
```

![](traits-tree_files/figure-html/models-1.png)

``` r

plot_rates(gbm, title = "gbm")
```

![](traits-tree_files/figure-html/models-2.png)

``` r

plot_rates(iid, title = "iid")
```

![](traits-tree_files/figure-html/models-3.png)

Each result keeps the rates (`edge_rates`), the trait values at the tips
(`tips`) and nodes (`nodes`), and the shifts, so the truth is available
for any comparison.

### Rates from a history along the tree

Ecological hypotheses about rates are often about the history of
lineages: evolution faster in one habitat than another, a burst after
colonising a new region, or a slowdown as lineages accumulate in the
same region.
[`trait_mk()`](https://provetelab.org/comdynamite/reference/trait_mk.md)
simulates the history of a discrete character along the tree, and
[`history_rates()`](https://provetelab.org/comdynamite/reference/history_rates.md)
turns it into the rate of each branch, the mean over the branch of a
rate that depends on the history at each moment.

``` r

habitat <- trait_mk(tree, q = 0.5, states = c("forest", "open"))
state <- history_rates(habitat, "state", state_rates = c(forest = 1, open = 5))
burst <- history_rates(habitat, "burst", burst = 9, decay = 0.1)
sympatry <- history_rates(habitat, "sympatry", r = -0.1)
summary(cbind(state, burst, sympatry))
#>      state           burst          sympatry      
#>  Min.   :1.000   Min.   :1.000   Min.   :0.03020  
#>  1st Qu.:1.000   1st Qu.:1.000   1st Qu.:0.04575  
#>  Median :1.000   Median :1.000   Median :0.09235  
#>  Mean   :1.127   Mean   :1.175   Mean   :0.19150  
#>  3rd Qu.:1.000   3rd Qu.:1.000   3rd Qu.:0.22900  
#>  Max.   :4.621   Max.   :6.911   Max.   :0.81873
```

With `"state"`, each habitat has its own rate, as in Brownian motion
with several regimes (O’Meara et al. 2006). With `"burst"`, each change
of habitat multiplies the rate, and the excess decays with time, along
the descending branches too, following the expectation that selection is
strongest when a lineage first adapts to a new community (McPeek 2017).
With `"sympatry"`, the rate falls as more lineages share the same state,
the diversity-dependent model with biogeography of Drury et al. (2016);
`data-raw/validation_sympatry.R` checks it against RPANDA.

``` r

plot_rates(tree, state, title = "state")
```

![](traits-tree_files/figure-html/history-plot-1.png)

``` r

plot_rates(tree, burst, title = "burst")
```

![](traits-tree_files/figure-html/history-plot-2.png)

``` r

plot_rates(tree, sympatry, title = "sympatry")
```

![](traits-tree_files/figure-html/history-plot-3.png)

``` r

x <- trait_rates(habitat, edge_rates = state)
head(x$tips)
#>         t1         t2         t3         t4         t5         t6 
#> -0.9494369 -0.3051386 -0.5780631 -0.6126907  0.4633037  0.9653968
```

### Rates from ecological dynamics

The metacommunity of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
runs in ecological time among the species at the tips, so it cannot
inform internal branches.
[`turnover_rates()`](https://provetelab.org/comdynamite/reference/turnover_rates.md)
uses it for the tip branches:
[`partner_turnover()`](https://provetelab.org/comdynamite/reference/partner_turnover.md)
counts how often other species enter or leave the sites where each
species lives, and over the last `window` units of time of each tip
branch the rate is `sigma2 * (1 + k * turnover)`. How much branch time
the ecological dynamics represent is a choice, set by `window`; by
default it is the whole tip branch.

``` r

sim <- simulate_metacommunity(landscape_implicit(20), species_traits(tree),
                              competition_matrix(tree, "none"), n_steps = 400,
                              record_steps = seq(200, 400, 10), extirpation = 0.02)
rates <- turnover_rates(sim, k = 100)
summary(attr(rates, "turnover"))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.0000  0.4494  0.3121  0.4746  0.6667
x <- trait_rates(tree, edge_rates = rates)
```

[`food_web_rates()`](https://provetelab.org/comdynamite/reference/food_web_rates.md)
does the same with the food web of
[`food_web_dynamics()`](https://provetelab.org/comdynamite/reference/food_web_dynamics.md):
each tip belongs to a trophic level, and its tip branch evolves faster
the faster the mean trait of its level changed. These speeds are
directional changes under selection, not Brownian variances, so they set
relative rates among levels, scaled by `k`.

``` r

web <- food_web_dynamics(seq(0, 4000, by = 20), init = c(R = 50, N = 0.1, P = 0.1),
                         traits = c(R = 10, N = 4, P = 6), introductions = c(P = 2000),
                         dt = 0.5)
#> food_web_dynamics() implements the method of:
#>   McPeek, M. A. (2017). Evolutionary Community Ecology. Princeton University Press. https://doi.org/10.23943/princeton/9780691088778.001.0001
#>   McPeek, M. A. (2017). The ecological dynamics of natural selection: traits and the coevolution of community structure. The American Naturalist, 189, E91-E117. https://doi.org/10.1086/691101
#> Please cite these papers together with comdynamite (citation("comdynamite")).
#> This message is shown once per session; options(comdynamite.cite = FALSE) turns it off.
levels <- sample(c("R", "N", "P"), ape::Ntip(tree), replace = TRUE)
rates <- food_web_rates(web, tree, levels, k = 500)
attr(rates, "speed")
#>           R           N           P 
#> 0.001989566 0.002973562 0.000143305
```

### Recovering the rates

``` r

res <- readRDS("branch-rates.rds")
```

**RRphylo under the three models.** RRphylo (Castiglione et al. 2018)
estimates a rate per branch by phylogenetic ridge regression. Over 30
trees of 60 species per model, the mean Spearman correlations were:

``` r

aggregate(cbind(with_change, estimated, ceiling) ~ model, res$models,
          function(v) round(mean(v), 2))
#>   model with_change estimated ceiling
#> 1   gbm        0.36      0.08    0.29
#> 2   iid        0.37      0.06    0.35
#> 3 shift        0.35      0.08    0.24
```

`with_change` is the correlation between the rate RRphylo estimates and
the change that actually happened on each branch, per unit length;
`estimated`, between its absolute value and the true rate; and
`ceiling`, between the true rate and the realised change, scaled by the
square root of the branch length. The ceiling is the most any method can
achieve from one realisation of the process per branch, since a fast
branch can still change little by chance, and it is low. RRphylo follows
the change that happened, but its rates say little about the rate that
generated it.

**Regimes.** When the history is known, the rate of each state can be
estimated by Brownian motion with several regimes (O’Meara et al. 2006),
here with `mvMORPH::mvBM(model = "BMM")` (Clavel et al. 2015) on the
true history, over 30 trees of 60 species per true ratio:

``` r

aggregate(estimated ~ ratio, res$regimes, function(v) round(stats::median(v), 2))
#>   ratio estimated
#> 1     1      1.02
#> 2     2      2.12
#> 3     5      5.46
boxplot(estimated ~ ratio, res$regimes, log = "y", xlab = "True ratio (open / forest)",
        ylab = "Estimated ratio", col = "grey90")
points(1:3, c(1, 2, 5), pch = 4, col = "red", cex = 1.5, lwd = 2)
```

![](traits-tree_files/figure-html/results-regimes-1.png)

Pooling the branches of each regime gives much better estimates than
rates per branch, and the medians are close to the true ratios (red
crosses), with a wide spread among trees.

**Turnover of partners.** With rates from
[`turnover_rates()`](https://provetelab.org/comdynamite/reference/turnover_rates.md),
the Spearman correlation between the absolute rate RRphylo estimates on
each tip branch and the turnover of partners of the species, over 30
metacommunities on trees of 40 species:

``` r

round(summary(res$turnover$rho), 2)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   -0.27    0.06    0.10    0.13    0.24    0.56
```

The correlation is weak and varies among metacommunities: the turnover
changes the rates of tip branches only, and the same limit of one
realisation per branch applies, so a signature of assembly in the rates
of single branches is hard to detect even when it is there by
construction.

### Limits

- Each branch carries one realisation of the process, which caps how
  well any estimator can recover the rate of a single branch; pooling
  branches, as in models with regimes, helps.
- The ecological dynamics of
  [`turnover_rates()`](https://provetelab.org/comdynamite/reference/turnover_rates.md)
  and
  [`food_web_rates()`](https://provetelab.org/comdynamite/reference/food_web_rates.md)
  inform only the tip branches, and the match between ecological time
  and branch length (`window`) is a choice, not a result of the
  simulation.
- The speeds of
  [`food_web_rates()`](https://provetelab.org/comdynamite/reference/food_web_rates.md)
  are directional changes of the mean trait, so `k` sets relative rates,
  not an equivalence with Brownian variances.

### Does assembly leave a trace in branch rates?

A longer simulation study asked whether metacommunity assembly leaves a
trace in branch rates, and at which scale that trace can be recovered.
With one realisation of the process per branch, the correlation between
the true change and the true rate had medians below 0.4 under the three
models of
[`trait_rates()`](https://provetelab.org/comdynamite/reference/trait_rates.md),
so RRphylo (Castiglione et al. 2018) followed the realised change but
hardly the rate that generated it. Accordingly, a signal of partner
turnover planted in the tip rates with
[`turnover_rates()`](https://provetelab.org/comdynamite/reference/turnover_rates.md)
was only weakly recovered among species on trees of 30 tips. Conversely,
the same metacommunities left a clear signal in trait variation among
populations:
[`population_shifts()`](https://provetelab.org/comdynamite/reference/population_shifts.md)
recovered local adaptation in every design, and character displacement
with less power when the competition kernel was narrow relative to the
spread of population means within sites (below 0.2 with a kernel one
fifth of that spread). The study also found that, with fully sampled
clades, a PGLS of tip speciation rates (DR) on metapopulation
persistence, as in Januario et al. (2025), has no power even under a
strong causal link. These signals were planted, not generated by the
dynamics, so the study is about recovery, not causation. The full study,
with its figures, tables, and scripts, is kept in the repository under
[`dev/articles-archive/rates-assembly.Rmd`](https://github.com/diogoprov/comdynamite/blob/main/dev/articles-archive/rates-assembly.Rmd).

## Known biogeographic histories for Herodotools

Herodotools (Nakamura et al. 2024) estimates how assemblages were built
over evolutionary time: when lineages arrived in each region, from
where, and how traits changed along the tree. Its inputs are a tree, the
occurrence of species in sites, the region of each site and the area of
each ancestor. A simulation can give all of these with the history
known, so the estimates can be compared with the truth. This section
shows the steps and summarises `data-raw/validation_herodotools.R`.
Herodotools is not on CRAN, so its calls are shown but not run here;
install it from GitHub (`GabrielNakamura/Herodotools`) to run them.

### A history of areas and a metacommunity that follows it

The areas evolve along the tree as a discrete trait, with
[`trait_mk()`](https://provetelab.org/comdynamite/reference/trait_mk.md),
whose states are the regions. The result keeps every change, in the
`simmap` format of phytools.

``` r

set.seed(4)
tree <- treeshapesim::sim_tree_shape(30)
areas <- trait_mk(tree, q = 1, states = c("A", "B"))
table(areas$states)
#> 
#>  A  B 
#> 13 17
```

Each species can then occur only in the sites of its region, through
[`region_pool()`](https://provetelab.org/comdynamite/reference/region_pool.md)
and the `pool` argument of
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md).
Here 20 sites are split between the two regions.

``` r

regions <- rep(c("A", "B"), each = 10)
sim <- simulate_metacommunity(landscape_implicit(20), species_traits(tree, lambda = 1),
                              competition_matrix(tree, "phylo"), n_steps = 300,
                              pool = region_pool(areas, regions))
input <- as_herodotools(sim, regions, history = areas)
str(input, max.level = 1)
#> List of 4
#>  $ W             : num [1:20, 1:30] 0 0 0 0 0 0 0 0 0 0 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ tree          :List of 4
#>   ..- attr(*, "class")= chr "phylo"
#>  $ biogeo        :'data.frame':  20 obs. of  1 variable:
#>  $ ancestral.area:'data.frame':  29 obs. of  1 variable:
```

[`as_herodotools()`](https://provetelab.org/comdynamite/reference/as_herodotools.md)
names its parts as the arguments of Herodotools, and `ancestral.area`
holds the true area of each node.

``` r

library(Herodotools)
arrival <- do.call(calc_age_arrival, input)
dispersal <- do.call(calc_dispersal_from, input)
insitu <- do.call(calc_insitu_diversification, input)
```

The true ages at which each lineage arrived in the region of each site
come from the history:

``` r

true_age <- arrival_ages(areas, sim, regions)
round(true_age[c(1, 11), 1:8], 2)
#>          t1 t2   t3  t4   t5   t6 t7 t8
#> site1    NA NA   NA 0.2 0.18 0.18 NA NA
#> site11 0.85 NA 0.85  NA   NA   NA NA NA
```

Herodotools dates an arrival by the age of the oldest ancestor node in
the region, so it can only see arrivals at nodes.

### Tip-based metrics of trait evolution

`calc_tip_based_trait_evo()` computes the metrics of Luza et al. (2021)
from stochastic character maps estimated from the tips.
[`tip_history_metrics()`](https://provetelab.org/comdynamite/reference/tip_history_metrics.md)
computes them from the true history, and adds the number of changes
along the path to each tip, which includes changes that the nodes do not
show.

``` r

truth <- tip_history_metrics(areas)
head(truth)
#>    transitions total_nodes prop_transitions last_transition_time stasis_time
#> t1           1           4        0.2500000            1.0000000   0.3810036
#> t2           1           4        0.2500000            1.0000000   0.3810036
#> t3           1           3        0.3333333            1.0000000   0.3976755
#> t4           2           3        0.6666667            0.2484184   0.4023181
#> t5           2           5        0.4000000            0.2484184   0.4023181
#> t6           2           5        0.4000000            0.2484184   0.4023181
#>    changes time_since_change
#> t1       1         0.8512062
#> t2       1         0.8512062
#> t3       1         0.8512062
#> t4       2         0.1991536
#> t5       2         0.1828201
#> t6       2         0.1828201
```

``` r

estimate <- calc_tip_based_trait_evo(tree, areas$states, nsim = 20)
```

### Validation against the true history

**Same definitions.** We ran `calc_tip_based_trait_evo()` with the true
history in place of its stochastic maps, on 30 histories (25 species,
three states). Transitions, number of nodes, last transition time and
stasis time were identical to
[`tip_history_metrics()`](https://provetelab.org/comdynamite/reference/tip_history_metrics.md)
for every tip (Herodotools 2.0.1).

**Recovery from the tips.** Trees of 40 species with height 1, two
states, 20 histories per rate of change, 20 stochastic maps averaged per
tip (symmetric model, rates by MCMC, as in
`calc_tip_based_trait_evo()`). Spearman correlation between the estimate
and the truth, and mean bias:

| Changes per tree height | Transitions  | Last transition time | Stasis time  |
|-------------------------|--------------|----------------------|--------------|
| 0.3                     | 0.68 (+0.09) | 0.72 (-0.01)         | 0.97 (-0.00) |
| 1                       | 0.45 (+0.09) | 0.67 (-0.04)         | 0.87 (-0.00) |
| 3                       | 0.38 (-0.48) | 0.44 (+0.06)         | 0.69 (+0.02) |

Even with the true history, transitions counted at nodes miss changes
inside branches: per tip, 0.28 against 0.31 changes at the lowest rate,
0.77 against 0.91 at the middle one and 1.81 against 3.01 at the
highest.

**Age of arrival.** The same histories, with the metacommunity simulated
as above (20 sites, 10 per region). `calc_age_arrival()` was given the
true ancestral areas or areas reconstructed by maximum likelihood
([`ape::ace()`](https://rdrr.io/pkg/ape/man/ace.html), equal rates, most
likely state at each node). Spearman correlation with the true age of
arrival, over species and sites, and mean bias:

| Changes per tree height | Nodes reconstructed correctly | True areas | Reconstructed areas |
|----|----|----|----|
| 0.3 | 99% | 0.88 (-0.03) | 0.58 (-0.02) |
| 1 | 91% | 0.89 (-0.07) | 0.53 (+0.03) |
| 3 | 69% | 0.70 (-0.02) | 0.24 (+0.22) |

With true areas, the loss comes from dating arrivals at nodes. With
reconstructed areas, one wrong node deep in the tree changes the age of
arrival of a whole clade in every site: in one history with 97% of the
nodes right, 99% of the ages changed. Mean ages of arrival were 0.86,
0.64 and 0.31.

These numbers depend on the size of the tree, the number of regions and
the method of reconstruction; the script can be changed to test others,
such as BioGeoBEARS.

## References

Castiglione, S., Tesone, G., Piccolo, M., Melchionna, M., Mondanaro, A.,
Serio, C., Di Febbraro, M., & Raia, P. (2018). A new method for testing
evolutionary rate variation and shifts in phenotypic evolution. *Methods
in Ecology and Evolution*, 9, 974–983.
<https://doi.org/10.1111/2041-210X.12954>

Clavel, J., Escarguel, G., & Merceron, G. (2015). mvMORPH: An R package
for fitting multivariate evolutionary models to morphometric data.
*Methods in Ecology and Evolution*, 6, 1311–1319.
<https://doi.org/10.1111/2041-210X.12420>

Drury, J., Clavel, J., Manceau, M., & Morlon, H. (2016). Estimating the
effect of competition on trait evolution using maximum likelihood
inference. *Systematic Biology*, 65, 700–710.
<https://doi.org/10.1093/sysbio/syw020>

Hansen, T. F. (1997). Stabilizing selection and the comparative analysis
of adaptation. *Evolution*, 51, 1341–1351.
<https://doi.org/10.1111/j.1558-5646.1997.tb01457.x>

Januario, M., Pinsky, M. L., & Rabosky, D. L. (2025). The metapopulation
bridge to macroevolutionary speciation rates: a conceptual framework and
empirical test. *Ecology Letters*, 28, e70021.
<https://doi.org/10.1111/ele.70021>

Luza, A. L., Maestri, R., Debastiani, V. J., Patterson, B. D., Hartz, S.
M., & Duarte, L. D. S. (2021). Is evolution faster at ecotones? A test
using rates and tempo of diet transitions in Neotropical Sigmodontinae
(Rodentia, Cricetidae). *Ecology and Evolution*, 11, 18676–18690.
<https://doi.org/10.1002/ece3.8476>

McPeek, M. A. (2017). *Evolutionary Community Ecology*. Princeton
University Press.
<https://doi.org/10.23943/princeton/9780691088778.001.0001>

Nakamura, G., Rodrigues, A. V., Luza, A. L., Maestri, R., Debastiani, V.
J., & Duarte, L. D. S. (2024). Herodotools: An R package to integrate
macroevolution, biogeography and community ecology. *Journal of
Biogeography*, 51, 533–543. <https://doi.org/10.1111/jbi.14610>

O’Meara, B. C., Ané, C., Sanderson, M. J., & Wainwright, P. C. (2006).
Testing for different rates of continuous trait evolution using
likelihood. *Evolution*, 60, 922–933.
<https://doi.org/10.1111/j.0014-3820.2006.tb01171.x>
