# Package index

## Data

Community, tree, traits, environment and coordinates in one object.

- [`mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
  [`as_mc_data()`](https://provetelab.org/comdynamite/reference/mc_data.md)
  [`print(`*`<mc_data>`*`)`](https://provetelab.org/comdynamite/reference/mc_data.md)
  [`` `[`( ``*`<mc_data>`*`)`](https://provetelab.org/comdynamite/reference/mc_data.md)
  [`summary(`*`<mc_data>`*`)`](https://provetelab.org/comdynamite/reference/mc_data.md)
  [`as.data.frame(`*`<mc_data>`*`)`](https://provetelab.org/comdynamite/reference/mc_data.md)
  : Metacommunity data in one object

## Simulate metacommunities

The process-based model, from landscape and traits to abundances.

- [`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md)
  : Simulate a metacommunity
- [`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md)
  : Individual-based metacommunity with evolution
- [`individual_control()`](https://provetelab.org/comdynamite/reference/individual_control.md)
  : Life cycle of an individual-based simulation
- [`simulate_static()`](https://provetelab.org/comdynamite/reference/simulate_static.md)
  : Simulate a static metacommunity
- [`simulate_logistic()`](https://provetelab.org/comdynamite/reference/simulate_logistic.md)
  : Simulate presences and absences from logistic responses
- [`logistic_gradients()`](https://provetelab.org/comdynamite/reference/logistic_gradients.md)
  : Gradients of the seven scenarios of Peres-Neto et al. (2012)
- [`mc_dynamics()`](https://provetelab.org/comdynamite/reference/mc_dynamics.md)
  : Metacommunity dynamics from growth rates
- [`evolution_control()`](https://provetelab.org/comdynamite/reference/evolution_control.md)
  : Evolution of local populations
- [`counterfactual_control()`](https://provetelab.org/comdynamite/reference/counterfactual_control.md)
  : Switch off mechanisms of persistence from a step on
- [`critical_rate()`](https://provetelab.org/comdynamite/reference/critical_rate.md)
  : Critical rate of environmental change
- [`loci_effects_for_G()`](https://provetelab.org/comdynamite/reference/loci_effects_for_G.md)
  : Effects of loci that give a genetic covariance matrix
- [`trophic_control()`](https://provetelab.org/comdynamite/reference/trophic_control.md)
  : Settings for consumers in a metacommunity
- [`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md)
  : Settings for a dormant bank in a metacommunity
- [`storage_effect()`](https://provetelab.org/comdynamite/reference/storage_effect.md)
  [`print(`*`<storage_effect>`*`)`](https://provetelab.org/comdynamite/reference/storage_effect.md)
  : Environment-competition covariance and the temporal storage effect
  of a simulation
- [`coexistence_mechanisms()`](https://provetelab.org/comdynamite/reference/coexistence_mechanisms.md)
  [`print(`*`<coexistence_mechanisms>`*`)`](https://provetelab.org/comdynamite/reference/coexistence_mechanisms.md)
  : Coexistence mechanisms of a simulation
- [`dispersal_lineages()`](https://provetelab.org/comdynamite/reference/dispersal_lineages.md)
  : Clonal lineages that differ in dispersal propensity
- [`summary(`*`<dispersal_lineages>`*`)`](https://provetelab.org/comdynamite/reference/summary.dispersal_lineages.md)
  : Frequencies of the dispersal propensities of each species
- [`adaptive_dynamics()`](https://provetelab.org/comdynamite/reference/adaptive_dynamics.md)
  : Adaptive dynamics of a single trait
- [`trophic_levels()`](https://provetelab.org/comdynamite/reference/trophic_levels.md)
  : Trophic level of each species
- [`trophic_stats()`](https://provetelab.org/comdynamite/reference/trophic_stats.md)
  : Statistics of a metacommunity by trophic level
- [`genetic_matrices()`](https://provetelab.org/comdynamite/reference/genetic_matrices.md)
  : Genetic and environmental covariance matrices for several traits
- [`maladaptation()`](https://provetelab.org/comdynamite/reference/maladaptation.md)
  : Maladaptation of populations in a simulation with evolution
- [`simulate_evolving_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_evolving_metacommunity.md)
  : Simulate a metacommunity with speciation
- [`speciation_control()`](https://provetelab.org/comdynamite/reference/speciation_control.md)
  : Speciation settings
- [`as_metacommunity()`](https://provetelab.org/comdynamite/reference/as_metacommunity.md)
  : Convert to a simulated metacommunity
- [`persistence()`](https://provetelab.org/comdynamite/reference/persistence.md)
  : Metapopulation persistence
- [`incipient_rates()`](https://provetelab.org/comdynamite/reference/incipient_rates.md)
  : Rates of initiation and extinction of good and incipient lineages
- [`range_history()`](https://provetelab.org/comdynamite/reference/range_history.md)
  : History of the geographic ranges of lineages, as a stochastic map
- [`colonisation_history()`](https://provetelab.org/comdynamite/reference/colonisation_history.md)
  : Colonisation history of a simulated metacommunity
- [`growth_rates()`](https://provetelab.org/comdynamite/reference/growth_rates.md)
  : Growth rates of each species at each site

## Landscapes

Spatially implicit and grid landscapes, dispersal and environment.

- [`landscape_points()`](https://provetelab.org/comdynamite/reference/landscape_points.md)
  : Landscape from site coordinates
- [`landscape_matrix()`](https://provetelab.org/comdynamite/reference/landscape_matrix.md)
  : Landscape from a dispersal matrix
- [`landscape_river()`](https://provetelab.org/comdynamite/reference/landscape_river.md)
  : Landscape on a river network
- [`river_network()`](https://provetelab.org/comdynamite/reference/river_network.md)
  : Random dendritic river network
- [`river_covariance()`](https://provetelab.org/comdynamite/reference/river_covariance.md)
  : Covariance of the environment along a river network
- [`env_river()`](https://provetelab.org/comdynamite/reference/env_river.md)
  : Environment along a river network
- [`river_floods()`](https://provetelab.org/comdynamite/reference/river_floods.md)
  : Seasonal floods along a river network
- [`env_seasonal()`](https://provetelab.org/comdynamite/reference/env_seasonal.md)
  : Seasonal cycle of the environment
- [`landscape_implicit()`](https://provetelab.org/comdynamite/reference/landscape_implicit.md)
  : Spatially implicit landscape
- [`landscape_grid()`](https://provetelab.org/comdynamite/reference/landscape_grid.md)
  : Spatially explicit landscape on a square grid
- [`dispersal_kernel()`](https://provetelab.org/comdynamite/reference/dispersal_kernel.md)
  : Dispersal kernel
- [`env_over_time()`](https://provetelab.org/comdynamite/reference/env_over_time.md)
  : Environment that changes over time
- [`env_space_time()`](https://provetelab.org/comdynamite/reference/env_space_time.md)
  : Environment autocorrelated in space and time
- [`env_pulse()`](https://provetelab.org/comdynamite/reference/env_pulse.md)
  : Pulse disturbance of the environment

## Species traits

Traits with phylogenetic signal and evolutionary regimes.

- [`species_traits()`](https://provetelab.org/comdynamite/reference/species_traits.md)
  : Species traits, with or without phylogenetic signal
- [`draw_trait_means()`](https://provetelab.org/comdynamite/reference/draw_trait_means.md)
  : Draw species trait values from their means and standard errors
- [`niche_correlation()`](https://provetelab.org/comdynamite/reference/niche_correlation.md)
  : Correlation between the axes of a niche
- [`trait_bm()`](https://provetelab.org/comdynamite/reference/trait_bm.md)
  : Trait evolution by Brownian motion with Pagel's lambda
- [`trait_ou()`](https://provetelab.org/comdynamite/reference/trait_ou.md)
  : Traits evolving by an Ornstein-Uhlenbeck process with one or several
  optima
- [`rate_matrix()`](https://provetelab.org/comdynamite/reference/rate_matrix.md)
  [`print(`*`<rate_matrix>`*`)`](https://provetelab.org/comdynamite/reference/rate_matrix.md)
  : Evolutionary rate matrices with restricted structures
- [`plot(`*`<rate_matrix>`*`)`](https://provetelab.org/comdynamite/reference/plot.rate_matrix.md)
  : Plot evolutionary rate matrices as ellipses
- [`plot_traits()`](https://provetelab.org/comdynamite/reference/plot_traits.md)
  : Plot traits on the tree: phylomorphospace or traitgram
- [`trait_mk()`](https://provetelab.org/comdynamite/reference/trait_mk.md)
  : A discrete trait evolving along a tree, with its whole history
- [`trait_rates()`](https://provetelab.org/comdynamite/reference/trait_rates.md)
  : A continuous trait whose rate of evolution varies among branches
- [`history_rates()`](https://provetelab.org/comdynamite/reference/history_rates.md)
  : Rates of trait evolution from a history along the tree
- [`partner_turnover()`](https://provetelab.org/comdynamite/reference/partner_turnover.md)
  : Turnover of interaction partners in a simulated metacommunity
- [`turnover_rates()`](https://provetelab.org/comdynamite/reference/turnover_rates.md)
  : Rates of trait evolution from the turnover of partners in a
  metacommunity
- [`food_web_rates()`](https://provetelab.org/comdynamite/reference/food_web_rates.md)
  : Rates of trait evolution from the trophic level of each lineage in a
  food web
- [`plot_rates()`](https://provetelab.org/comdynamite/reference/plot_rates.md)
  : Plot rates that vary among branches
- [`tip_history_metrics()`](https://provetelab.org/comdynamite/reference/tip_history_metrics.md)
  : Tip-based metrics of a known trait history
- [`as_herodotools()`](https://provetelab.org/comdynamite/reference/as_herodotools.md)
  : Simulations as input for Herodotools, with the known history
- [`region_pool()`](https://provetelab.org/comdynamite/reference/region_pool.md)
  : Sites where each species can occur, from its region
- [`arrival_ages()`](https://provetelab.org/comdynamite/reference/arrival_ages.md)
  : True ages at which lineages arrived in each region
- [`paint_regimes()`](https://provetelab.org/comdynamite/reference/paint_regimes.md)
  : Assign selective regimes to clades

## Coevolution in food webs

Abundances and mean traits of a resource, a consumer and a predator.

- [`food_web_dynamics()`](https://provetelab.org/comdynamite/reference/food_web_dynamics.md)
  : Coevolution of a resource, a consumer and a predator
- [`food_web_params()`](https://provetelab.org/comdynamite/reference/food_web_params.md)
  : Parameters of the three-trophic-level eco-evolutionary model
- [`plot(`*`<food_web>`*`)`](https://provetelab.org/comdynamite/reference/plot.food_web.md)
  : Plot the dynamics of a food web
- [`animate_food_web()`](https://provetelab.org/comdynamite/reference/animate_food_web.md)
  : Animate the dynamics of a food web

## Competition

Interspecific competition, optionally structured by relatedness or by
niche overlap.

- [`competition_matrix()`](https://provetelab.org/comdynamite/reference/competition_matrix.md)
  : Competition matrix

## Clades and biogeography

Which clades respond to the environment or to biogeographic events?

- [`node_contrasts()`](https://provetelab.org/comdynamite/reference/node_contrasts.md)
  : Node contrasts of a phylogeny
- [`biogeography_matrix()`](https://provetelab.org/comdynamite/reference/biogeography_matrix.md)
  : Matrix of biogeographic events
- [`node_test()`](https://provetelab.org/comdynamite/reference/node_test.md)
  : Test clades against the environment, node by node
- [`nobs(`*`<mc_node_test>`*`)`](https://provetelab.org/comdynamite/reference/nobs.mc_node_test.md)
  [`nobs(`*`<mc_abc_fit>`*`)`](https://provetelab.org/comdynamite/reference/nobs.mc_node_test.md)
  : Numbers of observations of the node test and of ABC
- [`plot_node_test()`](https://provetelab.org/comdynamite/reference/plot_node_test.md)
  : Plot the results of a node test on the phylogeny
- [`plot_node_heatmap()`](https://provetelab.org/comdynamite/reference/plot_node_heatmap.md)
  : Plot the semipartial correlations of a node test

## The whole tree

Does phylogenetic composition follow the environment?

- [`pcc_test()`](https://provetelab.org/comdynamite/reference/pcc_test.md)
  : Test phylogenetic community composition against the environment
- [`plot(`*`<mc_pcc>`*`)`](https://provetelab.org/comdynamite/reference/plot.mc_pcc.md)
  : Plot a test of phylogenetic community composition
- [`pcps_test()`](https://provetelab.org/comdynamite/reference/pcps_test.md)
  : Principal coordinates of phylogenetic structure
- [`plot(`*`<mc_pcps>`*`)`](https://provetelab.org/comdynamite/reference/plot.mc_pcps.md)
  : Plot the principal coordinates of phylogenetic structure
- [`phylo_eigenvectors()`](https://provetelab.org/comdynamite/reference/phylo_eigenvectors.md)
  : Phylogenetic eigenvectors
- [`phylo_beta_test()`](https://provetelab.org/comdynamite/reference/phylo_beta_test.md)
  : Test phylogenetic beta diversity against the environment
- [`phylo_beta()`](https://provetelab.org/comdynamite/reference/phylo_beta.md)
  : Phylogenetic beta diversity between communities
- [`plot_phylo_beta()`](https://provetelab.org/comdynamite/reference/plot_phylo_beta.md)
  : Community matrix ordered by phylogenetic beta diversity

## Environment and space

Phylogenetic vectors, the partition of trait variation, and spatial
autocorrelation of abundances.

- [`phylo_vector()`](https://provetelab.org/comdynamite/reference/phylo_vector.md)
  : Represent a phylogeny by one vector related to a predictor
- [`plot(`*`<mc_phylo_vector>`*`)`](https://provetelab.org/comdynamite/reference/plot.mc_phylo_vector.md)
  : Plot the phylogenetic eigenvectors related to a predictor
- [`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md)
  : Partition trait or phylogenetic variation between environment and
  space
- [`plot_trait_partition()`](https://provetelab.org/comdynamite/reference/plot_trait_partition.md)
  : Plot the fractions of a trait partition
- [`neutral_correlograms()`](https://provetelab.org/comdynamite/reference/neutral_correlograms.md)
  : Spatial autocorrelation test of neutral and niche patterns in
  species abundances
- [`summary(`*`<neutral_correlograms>`*`)`](https://provetelab.org/comdynamite/reference/summary.neutral_correlograms.md)
  : Per-species diagnostics of neutral_correlograms()
- [`plot_neutral_correlograms()`](https://provetelab.org/comdynamite/reference/plot_neutral_correlograms.md)
  : Plot the correlograms of neutral_correlograms()

## Restricted null models

Permutations and surrogates for sites that are neighbours, and for
series in time.

- [`torus_permutations()`](https://provetelab.org/comdynamite/reference/torus_permutations.md)
  : Site permutations that keep the structure of a torus
- [`rigid_permutations()`](https://provetelab.org/comdynamite/reference/rigid_permutations.md)
  : Permutations that move biogeographic events as rigid bodies
- [`patch_permutations()`](https://provetelab.org/comdynamite/reference/patch_permutations.md)
  : Permutations that move the patches of biogeographic events
- [`env_surrogates()`](https://provetelab.org/comdynamite/reference/env_surrogates.md)
  : Spatial surrogates of predictors
- [`temporal_null()`](https://provetelab.org/comdynamite/reference/temporal_null.md)
  : Null models for the temporal change in composition

## Simulation studies

Grids of scenarios, summaries and checks.

- [`run_scenarios()`](https://provetelab.org/comdynamite/reference/run_scenarios.md)
  : Run a grid of simulation scenarios
- [`rescue_partition()`](https://provetelab.org/comdynamite/reference/rescue_partition.md)
  : Partition rescue among adaptation, immigration, gene flow and
  colonisation
- [`summary_stats()`](https://provetelab.org/comdynamite/reference/summary_stats.md)
  : Summary statistics of a metacommunity
- [`equilibrium_check()`](https://provetelab.org/comdynamite/reference/equilibrium_check.md)
  : Check whether a simulation has settled
- [`as.data.frame(`*`<mc_sim>`*`)`](https://provetelab.org/comdynamite/reference/as.data.frame.mc_sim.md)
  : Simulation results as a long table

## Inference by ABC

Reference tables, estimation with random forests and recovery of known
parameters.

- [`abc_table()`](https://provetelab.org/comdynamite/reference/abc_table.md)
  : Reference table for approximate Bayesian computation
- [`observe_detection()`](https://provetelab.org/comdynamite/reference/observe_detection.md)
  : Imperfect detection of a community
- [`phylo_probabilities()`](https://provetelab.org/comdynamite/reference/phylo_probabilities.md)
  : Probabilities per species with phylogenetic signal
- [`abc_fit()`](https://provetelab.org/comdynamite/reference/abc_fit.md)
  [`predict(`*`<mc_abc_fit>`*`)`](https://provetelab.org/comdynamite/reference/abc_fit.md)
  [`abc_importance()`](https://provetelab.org/comdynamite/reference/abc_fit.md)
  : Estimate parameters by ABC with random forests
- [`plot(`*`<mc_abc_fit>`*`)`](https://provetelab.org/comdynamite/reference/plot.mc_abc_fit.md)
  : Plot the posterior of an ABC fit against the prior
- [`abc_recovery()`](https://provetelab.org/comdynamite/reference/abc_recovery.md)
  : Can the parameters be recovered by ABC?
- [`abc_calibrate()`](https://provetelab.org/comdynamite/reference/abc_calibrate.md)
  : Recalibrate the credible intervals of ABC with random forests
- [`abc_sequential()`](https://provetelab.org/comdynamite/reference/abc_sequential.md)
  [`predict(`*`<mc_abc_sequential>`*`)`](https://provetelab.org/comdynamite/reference/abc_sequential.md)
  [`plot(`*`<mc_abc_sequential>`*`)`](https://provetelab.org/comdynamite/reference/abc_sequential.md)
  : Sequential ABC with random forests
- [`abc_choose()`](https://provetelab.org/comdynamite/reference/abc_choose.md)
  [`predict(`*`<mc_abc_choice>`*`)`](https://provetelab.org/comdynamite/reference/abc_choose.md)
  : Choose among models by ABC with random forests
- [`plot(`*`<mc_abc_choice>`*`)`](https://provetelab.org/comdynamite/reference/plot.mc_abc_choice.md)
  : Plot an ABC model choice
- [`abc_ppc()`](https://provetelab.org/comdynamite/reference/abc_ppc.md)
  : Posterior predictive check after ABC
- [`abc_diagnose()`](https://provetelab.org/comdynamite/reference/abc_diagnose.md)
  : How many simulations does an ABC posterior rest on?
- [`spatial_folds()`](https://provetelab.org/comdynamite/reference/spatial_folds.md)
  : Folds of sites for cross-validation
- [`fold_summarise()`](https://provetelab.org/comdynamite/reference/fold_summarise.md)
  : Statistics by fold of sites
- [`abc_cv()`](https://provetelab.org/comdynamite/reference/abc_cv.md) :
  Cross-validation of an ABC model across sites

## Trait variation among individuals

Individuals sampled from simulations, T-statistics, trait-gradient
analysis, community trait indices and decompositions of trait variation.

- [`sample_individuals()`](https://provetelab.org/comdynamite/reference/sample_individuals.md)
  : Individuals from a simulated metacommunity
- [`population_stats()`](https://provetelab.org/comdynamite/reference/population_stats.md)
  : Statistics of trait variation within and among populations
- [`drift_test()`](https://provetelab.org/comdynamite/reference/drift_test.md)
  : Test whether divergence among groups is proportional to variation
  within them
- [`coef(`*`<drift_test>`*`)`](https://provetelab.org/comdynamite/reference/coef.drift_test.md)
  [`confint(`*`<drift_test>`*`)`](https://provetelab.org/comdynamite/reference/coef.drift_test.md)
  [`vcov(`*`<drift_test>`*`)`](https://provetelab.org/comdynamite/reference/coef.drift_test.md)
  [`nobs(`*`<drift_test>`*`)`](https://provetelab.org/comdynamite/reference/coef.drift_test.md)
  [`fitted(`*`<drift_test>`*`)`](https://provetelab.org/comdynamite/reference/coef.drift_test.md)
  [`residuals(`*`<drift_test>`*`)`](https://provetelab.org/comdynamite/reference/coef.drift_test.md)
  : Coefficients, intervals and fitted values of the test of drift
- [`tstats()`](https://provetelab.org/comdynamite/reference/tstats.md) :
  T-statistics of intraspecific trait variation
- [`tstats_summary()`](https://provetelab.org/comdynamite/reference/tstats_summary.md)
  : Summary of the null-model tests of T-statistics
- [`population_shifts()`](https://provetelab.org/comdynamite/reference/population_shifts.md)
  : Local adaptation and character displacement from population means
- [`plot(`*`<population_shifts>`*`)`](https://provetelab.org/comdynamite/reference/plot.population_shifts.md)
  : Plot the profile of a fit of population shifts
- [`coef(`*`<population_shifts>`*`)`](https://provetelab.org/comdynamite/reference/coef.population_shifts.md)
  [`confint(`*`<population_shifts>`*`)`](https://provetelab.org/comdynamite/reference/coef.population_shifts.md)
  [`vcov(`*`<population_shifts>`*`)`](https://provetelab.org/comdynamite/reference/coef.population_shifts.md)
  [`nobs(`*`<population_shifts>`*`)`](https://provetelab.org/comdynamite/reference/coef.population_shifts.md)
  [`fitted(`*`<population_shifts>`*`)`](https://provetelab.org/comdynamite/reference/coef.population_shifts.md)
  [`residuals(`*`<population_shifts>`*`)`](https://provetelab.org/comdynamite/reference/coef.population_shifts.md)
  : Coefficients, intervals and fitted values of population shifts
- [`wright()`](https://provetelab.org/comdynamite/reference/wright.md) :
  Divergence between populations in units of dispersal neighbourhoods
- [`kernel_sigma()`](https://provetelab.org/comdynamite/reference/kernel_sigma.md)
  : Axial standard deviation of a dispersal kernel
- [`trait_gradient()`](https://provetelab.org/comdynamite/reference/trait_gradient.md)
  : Trait-gradient analysis
- [`trait_gradient_weights()`](https://provetelab.org/comdynamite/reference/trait_gradient_weights.md)
  : Trait-gradient analysis with the two choices of weights
- [`trait_gradient_test()`](https://provetelab.org/comdynamite/reference/trait_gradient_test.md)
  : Null models of the trait-gradient analysis
- [`trait_gradient_phylo()`](https://provetelab.org/comdynamite/reference/trait_gradient_phylo.md)
  : Phylogenetic models of beta and alpha, with their sampling error
- [`plot(`*`<mc_trait_gradient_phylo>`*`)`](https://provetelab.org/comdynamite/reference/plot.mc_trait_gradient_phylo.md)
  : Plot the phylogenetic models of a trait-gradient analysis
- [`trait_gradient_bayes()`](https://provetelab.org/comdynamite/reference/trait_gradient_bayes.md)
  : Bayesian phylogenetic model of the trait gradient, with latent beta
- [`pp_check(`*`<mc_trait_gradient_bayes>`*`)`](https://provetelab.org/comdynamite/reference/pp_check.mc_trait_gradient_bayes.md)
  : Posterior predictive check of the trait-gradient model
- [`plot(`*`<mc_trait_gradient_bayes>`*`)`](https://provetelab.org/comdynamite/reference/plot.mc_trait_gradient_bayes.md)
  : Plot the Bayesian model of the trait gradient
- [`plot(`*`<mc_trait_gradient>`*`)`](https://provetelab.org/comdynamite/reference/plot.mc_trait_gradient.md)
  [`plot(`*`<mc_trait_gradient_test>`*`)`](https://provetelab.org/comdynamite/reference/plot.mc_trait_gradient.md)
  : Plot a trait-gradient analysis
- [`coef(`*`<mc_trait_gradient>`*`)`](https://provetelab.org/comdynamite/reference/coef.mc_trait_gradient.md)
  [`nobs(`*`<mc_trait_gradient>`*`)`](https://provetelab.org/comdynamite/reference/coef.mc_trait_gradient.md)
  [`coef(`*`<mc_trait_gradient_phylo>`*`)`](https://provetelab.org/comdynamite/reference/coef.mc_trait_gradient.md)
  [`nobs(`*`<mc_trait_gradient_phylo>`*`)`](https://provetelab.org/comdynamite/reference/coef.mc_trait_gradient.md)
  : Coefficients and numbers of observations of the trait-gradient
  analysis
- [`community_index()`](https://provetelab.org/comdynamite/reference/community_index.md)
  : Trait indices of communities against null models
- [`trait_flex()`](https://provetelab.org/comdynamite/reference/trait_flex.md)
  : Intraspecific variability and species turnover in community trait
  means
- [`plot(`*`<trait_flex>`*`)`](https://provetelab.org/comdynamite/reference/plot.trait_flex.md)
  : Plot the decomposition of community trait means
- [`print(`*`<trait_flex>`*`)`](https://provetelab.org/comdynamite/reference/print.trait_flex.md)
  [`formula(`*`<trait_flex>`*`)`](https://provetelab.org/comdynamite/reference/print.trait_flex.md)
  [`fitted(`*`<trait_flex>`*`)`](https://provetelab.org/comdynamite/reference/print.trait_flex.md)
  [`residuals(`*`<trait_flex>`*`)`](https://provetelab.org/comdynamite/reference/print.trait_flex.md)
  [`nobs(`*`<trait_flex>`*`)`](https://provetelab.org/comdynamite/reference/print.trait_flex.md)
  : Model, fitted values and residuals of the decomposition of community
  trait means
- [`trait_change()`](https://provetelab.org/comdynamite/reference/trait_change.md)
  : Eco-evolutionary partition of trait change over time
- [`summary(`*`<trait_change>`*`)`](https://provetelab.org/comdynamite/reference/summary.trait_change.md)
  : Summarise an eco-evolutionary partition of trait change
- [`plot(`*`<trait_change>`*`)`](https://provetelab.org/comdynamite/reference/plot.trait_change.md)
  : Plot an eco-evolutionary partition of trait change
- [`function_change()`](https://provetelab.org/comdynamite/reference/function_change.md)
  : Extended Price partition of the change in a summed function
- [`nested_variance()`](https://provetelab.org/comdynamite/reference/nested_variance.md)
  : Variance components of traits across nested or crossed levels
- [`plot(`*`<nested_variance>`*`)`](https://provetelab.org/comdynamite/reference/plot.nested_variance.md)
  : Plot the shares of variance across nested levels
- [`null_intervals()`](https://provetelab.org/comdynamite/reference/null_intervals.md)
  : Null intervals of the tests of each site
- [`plot(`*`<tstats>`*`)`](https://provetelab.org/comdynamite/reference/plot.tstats.md)
  [`plot(`*`<community_index>`*`)`](https://provetelab.org/comdynamite/reference/plot.tstats.md)
  : Plot the null-model tests of each site
- [`trait_densities()`](https://provetelab.org/comdynamite/reference/trait_densities.md)
  : Trait probability densities of populations and communities
- [`plot_population_traits()`](https://provetelab.org/comdynamite/reference/plot_population_traits.md)
  : Plot the trait distributions of populations within communities
- [`nn_distances()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`mnnd()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`sdnnd()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`cvnnd()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`min_nnd()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`max_nnd()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`mnd()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`sdnd()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`cvnd()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`mst_length()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`mst_ratio()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`trait_range()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  [`trait_kurtosis()`](https://provetelab.org/comdynamite/reference/neighbour_metrics.md)
  : Classic metrics of trait spacing and spread
- [`subsample_individuals()`](https://provetelab.org/comdynamite/reference/subsample_individuals.md)
  : Subsamples of individuals
- [`trait_rarefaction()`](https://provetelab.org/comdynamite/reference/trait_rarefaction.md)
  : Rarefaction of a statistic over sampling effort
- [`plot(`*`<trait_rarefaction>`*`)`](https://provetelab.org/comdynamite/reference/plot.trait_rarefaction.md)
  : Plot a rarefaction of a statistic

## Results

Tables, summaries and plots of results.

- [`as.data.frame(`*`<mc_node_test>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`summary(`*`<mc_node_test>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`plot(`*`<mc_node_test>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`as.data.frame(`*`<mc_pcc>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`summary(`*`<mc_pcc>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`as.data.frame(`*`<mc_pcps>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`summary(`*`<mc_pcps>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`as.data.frame(`*`<mc_phylo_beta>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`summary(`*`<mc_phylo_beta>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`plot(`*`<mc_phylo_beta>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`as.data.frame(`*`<mc_phylo_vector>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`summary(`*`<mc_phylo_vector>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`as.data.frame(`*`<mc_trait_partition>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`summary(`*`<mc_trait_partition>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  [`plot(`*`<mc_trait_partition>`*`)`](https://provetelab.org/comdynamite/reference/result-methods.md)
  : Results as data frames, summaries and plots

## Citation

Original papers of the methods implemented in the package.

- [`method_references()`](https://provetelab.org/comdynamite/reference/method_references.md)
  : Original references of the methods in comdynamite

## Example data

- [`anurans`](https://provetelab.org/comdynamite/reference/anurans.md) :
  Anurans of urban ponds in two Brazilian cities
- [`livingston2017`](https://provetelab.org/comdynamite/reference/livingston2017.md)
  : Protists in microcosm landscapes with a predator
- [`daphniids`](https://provetelab.org/comdynamite/reference/daphniids.md)
  : Daphniids of the northeastern United States

## Rule-based assembly

Community assembly without population dynamics.

- [`assemble_community()`](https://provetelab.org/comdynamite/reference/assemble_community.md)
  [`print(`*`<mc_assembly>`*`)`](https://provetelab.org/comdynamite/reference/assemble_community.md)
  : Assemble a local community from a regional pool by rules
- [`plot_assembly()`](https://provetelab.org/comdynamite/reference/plot_assembly.md)
  : Plot a community assembled by rules in trait space

## Dynamic null model

Colonisation and local extinction along the tree (DAMOCLES).

- [`simulate_damocles()`](https://provetelab.org/comdynamite/reference/simulate_damocles.md)
  : Local presence along a tree: the dynamic null model of DAMOCLES
- [`damocles_loglik()`](https://provetelab.org/comdynamite/reference/damocles_loglik.md)
  [`damocles_fit()`](https://provetelab.org/comdynamite/reference/damocles_loglik.md)
  : Likelihood of local presences under the DAMOCLES model
- [`damocles_test()`](https://provetelab.org/comdynamite/reference/damocles_test.md)
  : Phylogenetic community structure against the dynamic null model of
  DAMOCLES
- [`damocles_lrt()`](https://provetelab.org/comdynamite/reference/damocles_lrt.md)
  : Likelihood-ratio test between nested DAMOCLES fits
- [`confint(`*`<mc_damocles_fit>`*`)`](https://provetelab.org/comdynamite/reference/confint.mc_damocles_fit.md)
  : Profile-likelihood intervals of DAMOCLES parameters
- [`clade_regimes()`](https://provetelab.org/comdynamite/reference/clade_regimes.md)
  : Regimes of the edges of a tree from a list of clades
- [`damocles_samples()`](https://provetelab.org/comdynamite/reference/damocles_samples.md)
  [`summary(`*`<mc_damocles_samples>`*`)`](https://provetelab.org/comdynamite/reference/damocles_samples.md)
  : DAMOCLES fits over many configurations of regimes or covariates
- [`damocles_partition_test()`](https://provetelab.org/comdynamite/reference/damocles_partition_test.md)
  : Test a partition of the tree against random partitions
- [`random_regimes()`](https://provetelab.org/comdynamite/reference/random_regimes.md)
  : Random partitions of a tree like a given one
- [`dr_rates()`](https://provetelab.org/comdynamite/reference/dr_rates.md)
  : Tip diversification rates (DR) of Jetz et al. (2012)
