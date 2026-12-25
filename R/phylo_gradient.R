#' Represent a phylogeny by one vector related to a predictor
#'
#' The phylogenetic representation of Peres-Neto et al. (2012). Eigenvectors of the
#' phylogenetic distances are extracted with species weights. A global test relates all
#' of them to the predictor. Only if it is significant, eigenvectors enter in the order of
#' their correlations until the first that is not significant, and they are summed with
#' their correlations as weights (`pev`). Brownian vectors are then added to `pev`, and the
#' sum with the largest correlation is kept (`pev_brown`).
#'
#' The correlations are fourth-corner correlations, and the p-value to report is the
#' larger of the tests that permute sites and species (ter Braak et al. 2012). For a test
#' between a trait and the environment, see `ade4::fourthcorner()`. The two vectors are
#' chosen to fit the predictor, so a further test of them is not valid on its own. They
#' are meant for [trait_partition()] after a significant global test.
#'
#' Species are matched to the tips of `tree` by name, in any order, and those in only one
#' of the two are dropped with a warning. Species without individuals have no weight and
#' are left out.
#'
#' @param comm Matrix with one row per site and one column per species. Every site needs
#'   at least one individual.
#'   Or an [mc_data()] object, whose parts fill the arguments left out.
#' @param tree A `phylo` object.
#' @param predictor Deprecated, use `env`.
#' @param env Numeric vector with the value of each site. The authors estimate one vector for
#'   each predictor. Columns must be numeric or logical: factors and character columns stop
#'   with an error, so code a factor as dummy variables first, for example with
#'   [stats::model.matrix()].
#' @param level Significance level of the global test and of the selection. One number
#'   between 0 and 1, both excluded.
#' @param alpha Deprecated, use `level`.
#' @param n_sim Number of Brownian vectors. One whole number, 1 or more.
#' @param n_perm Number of permutations of sites and of species. One whole number, 1 or more.
#' @param site_permutations Optional matrix of site indices with one permutation per
#'   row, for example from [torus_permutations()], to use instead of free permutations.
#'   Empty sites are then allowed: they leave the analysis but their values can reach
#'   occupied sites.
#' @return List of class `mc_phylo_vector` with `correlation`, the correlations of `pev`
#'   and `pev_brown`; `p_site`, `p_species` and `p_max` of the global test; `selected`, the
#'   columns of `eigenvectors` retained; `pev` and `pev_brown`, named vectors or `NULL`
#'   when the global test is not significant or no eigenvector is retained;
#'   `eigenvectors`, each with its largest absolute value positive (the sign of an
#'   eigenvector is arbitrary, and this fixes it across platforms); `eigenvalues`;
#'   `eigenvector_correlation`, whose signs follow those of `eigenvectors`; and
#'   `permutations`. Check
#'   `pev` before combining gradients with `cbind()`, which drops a `NULL` without warning.
#' @note Written from Appendices A and B of Peres-Neto et al. (2012). Up to version 0.19.0 this
#'   was a translation of the MATLAB functions of their supplement.
#' @section Article and original code:
#' The functions `TraitEnvCor`, `ModelSelectionStochastic` and `PCoAWeigthed` and the
#' script `ScriptDemo` of the supplement differ from the article and its appendices in the
#' points below. Here we
#' follow the text, except in the addition of Brownian vectors and where noted.
#' \itemize{
#'   \item Weights of the eigenvectors: the text uses the correlations and the code their
#'     absolute values, so eigenvectors with opposite signs cancel.
#'   \item Brownian vectors: the text multiplies each one by `pev` and the code adds them.
#'     We follow the code, as the product of a random vector with mean zero would not
#'     keep the structure of `pev`.
#'   \item Number of Brownian vectors: 1000 in the text and 100 in the code.
#'   \item Distances: the text uses the square root of the path length, and the script
#'     one minus the covariance.
#'   \item Centring: `Q` in the text only centres if the weights sum to one, and the script
#'     passes the sums of the species. `PCoAWeigthed` also does not divide the coordinates
#'     by the square root of the weights. `DoubleCenterWeigth`, which the script does not
#'     call, does both and agrees with this function.
#'   \item Global test: the text regresses each eigenvector on all predictors, and the
#'     code accepts one. With one predictor both are the same statistic. We also take one
#'     predictor.
#'   \item Forward selection: the text tests each eigenvector given the remaining
#'     predictors, and the code tests its simple correlation. We follow the code.
#'   \item Significance level: Appendix B uses 0.05, and the code uses alpha / 2 for every
#'     permutation strategy, although Appendix A gives alpha / 2 only for the stacked
#'     test. Here the larger p-value is compared with `level`.
#'   \item p-value of the global test with row permutations: the code divides by twice the
#'     number of permutations, which halves it.
#'   \item No significant result: the code returns random normal vectors, which can then
#'     enter later analyses. Here `pev` and `pev_brown` are `NULL`.
#'   \item Choice of vector: the article recommends the one with the highest R2, and the
#'     script always takes the Brownian vector. Here both are returned.
#'   \item Combination of permutations: Appendix A stacks the two null distributions, adds
#'     one to the count and uses alpha / 2, and `TraitEnvCor` adds two. The stacked p-value
#'     is close to the mean of the two p-values, so any test that it rejects at alpha / 2
#'     is also rejected by the larger p-value at alpha, which we use.
#'   \item Permuted variables: Appendix A recalculates the statistic, and `TraitEnvCor`
#'     keeps the observed mean and standard deviation, so a permuted variable no longer
#'     has weighted mean zero. Here it is standardised again, as in the code of the
#'     partition.
#'   \item The code runs `n_perm` - 1 permutations in each null distribution.
#'   \item The supplement calls `eigen`, which it does not include, and the example 2 of
#'     `ScriptDemo` removes rows of `PhyloDistance` before creating it.
#' }
#' @references
#' Peres-Neto, P. R., Leibold, M. A., & Dray, S. (2012). Assessing the effects of spatial
#' contingency and environmental filtering on metacommunity phylogenetics. *Ecology*,
#' 93, S14--S30. \doi{10.1890/11-0494.1}
#'
#' ter Braak, C. J. F., Cormont, A., & Dray, S. (2012). Improved testing of species
#' traits--environment relationships in the fourth-corner problem. *Ecology*, 93,
#' 1525--1526. \doi{10.1890/12-0126.1}
#' @family environment and space
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' set.seed(1)
#' tree <- treeshapesim::sim_tree_shape(20)
#' traits <- species_traits(tree, lambda = 1, optima_range = c(0, 100),
#'                          rmax_range = c(0, 30))
#' env <- runif(50, 0, 100)
#' comm <- simulate_static(traits, env, incidence = TRUE)$abundance
#' keep <- rowSums(comm) > 0
#' phylo_vector(comm[keep, ], tree, env[keep], n_perm = 99, n_sim = 100)
#' @export
phylo_vector <- function(comm, tree, env = NULL, n_perm = 999, level = 0.05, n_sim = 1000,
                         site_permutations = NULL, alpha = NULL, predictor = NULL) {
  cite_method("phylo_vector")
  if (inherits(comm, "mc_data")) {
    if (missing(tree)) tree <- data_part(comm, "tree")
    if (missing(env)) env <- one_column(comm$env, "env")
    comm <- comm$comm
  }
  level <- deprecated_level(level, alpha)
  if (!is.null(predictor)) {
    warning("`predictor` is deprecated, use `env`", call. = FALSE)
    env <- predictor
  }
  check_count(n_perm, "n_perm")
  check_count(n_sim, "n_sim")
  check_number(level, "level", lower = 0, upper = 1, open = TRUE)
  matched <- present_species(check_phylo_comm(comm, tree, !is.null(site_permutations)))
  comm <- matched$comm
  tree <- matched$tree
  landscape_env <- check_env(env, comm)
  if (ncol(landscape_env) != 1) stop("`env` must be a single variable", call. = FALSE)
  check_permutations(site_permutations, comm)
  draws <- site_draws(comm, n_perm, site_permutations)
  comm <- comm[draws$occupied, , drop = FALSE]
  env <- check_env(landscape_env[draws$occupied, , drop = FALSE], comm)

  # Appendix B: the distance is the square root of the path length, so D^2 / 2 is half the path
  species <- colnames(comm)
  half_path <- ape::cophenetic.phylo(tree)[species, species] / 2
  axes <- weighted_pcoa(half_path, colSums(comm))
  observed <- as.vector(corner_correlation(comm, axes$vectors, env))
  nulls <- corner_nulls(comm, axes$vectors, env, landscape_env, draws$rows, n_perm)

  # global test: R2 of each eigenvector times its eigenvalue, summed
  global <- function(r) drop(r^2 %*% axes$values)
  p_site <- permutation_p(global(nulls$site), global(rbind(observed)))
  p_species <- permutation_p(global(nulls$taxa), global(rbind(observed)))
  p_max <- max(p_site, p_species)
  selected <- if (p_max <= level) selected_vectors(observed, nulls, level) else integer(0)
  estimates <- if (length(selected) > 0) {
    vector_estimates(comm, tree, env, axes$vectors, observed, selected, n_sim)
  } else {
    list(correlation = c(pev = NA_real_, pev_brown = NA_real_))
  }
  structure(list(correlation = estimates$correlation, p_site = p_site, p_species = p_species,
                 p_max = p_max, selected = selected, pev = estimates$pev,
                 pev_brown = estimates[["pev_brown"]], eigenvectors = axes$vectors,
                 eigenvalues = axes$values, eigenvector_correlation = observed,
                 permutations = permutation_record(n_perm, site_permutations)),
            class = "mc_phylo_vector")
}

#' the eigenvectors that enter the estimate of `phylo_vector()`: taken from the strongest
#' correlation with the predictor down, until one is not significant at `level`
#' @noRd
selected_vectors <- function(observed, nulls, level) {
  strength <- abs(observed)
  entry <- order(-strength)
  significant <- vapply(entry, function(k) {
    max(permutation_p(abs(nulls$site[, k]), strength[k]),
        permutation_p(abs(nulls$taxa[, k]), strength[k])) <= level
  }, logical(1))
  entry[cumsum(!significant) == 0]
}

#' the estimates of `phylo_vector()` from the `selected` eigenvectors: `pev`, `pev_brown`, the
#' best of `n_sim` candidates with Brownian variation added, and the `correlation` of each
#' with the predictor
#' @noRd
vector_estimates <- function(comm, tree, env, vectors, observed, selected, n_sim) {
  species <- colnames(comm)
  pev <- drop(vectors[, selected, drop = FALSE] %*% observed[selected])
  names(pev) <- species
  candidates <- pev + brownian_vectors(ape::vcv(tree)[species, species], n_sim)
  strength <- as.vector(corner_correlation(comm, candidates, env))
  best <- which.max(abs(strength))
  list(pev = pev, pev_brown = stats::setNames(candidates[, best], species),
       correlation = c(pev = as.vector(corner_correlation(comm, cbind(pev), env)),
                       pev_brown = strength[best]))
}

#' @export
print.mc_phylo_vector <- function(x, digits = 3, ...) {
  check_count(digits, "digits")
  cat("<mc_phylo_vector>", ncol(x$eigenvectors), "eigenvectors,", length(x$selected), "retained\n")
  permutation_line(x$permutations)
  cat("global test: p (sites):", format(x$p_site, digits = digits), " p (species):",
      format(x$p_species, digits = digits), " p (max):", format(x$p_max, digits = digits), "\n")
  if (length(x$selected) == 0) {
    cat("no vector retained: `pev` and `pev_brown` are NULL, so this gradient cannot enter",
        "`trait_partition()`\n")
  }
  if (length(x$selected) > 0) {
    cat("correlation: PEV", format(x$correlation[["pev"]], digits = digits), " PEV-B",
        format(x$correlation[["pev_brown"]], digits = digits), "\n")
  }
  invisible(x)
}

#' Plot the phylogenetic eigenvectors related to a predictor
#'
#' Draws the fourth-corner correlation of each phylogenetic eigenvector with the predictor,
#' in the order of the eigenvalues, as computed by [phylo_vector()]. The eigenvectors summed
#' into `pev` are drawn in `colour` and the others in grey; the subtitle gives the largest
#' p-value of the global test and the correlations of `pev` and `pev_brown`.
#'
#' @param x Result of [phylo_vector()].
#' @param colour Colour of the retained eigenvectors.
#' @param ... Not used.
#' @return A ggplot object.
#' @seealso [phylo_vector()]
#' @family environment and space
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)
#' set.seed(1)
#' tree <- treeshapesim::sim_tree_shape(20)
#' traits <- species_traits(tree, lambda = 1, optima_range = c(0, 100),
#'                          rmax_range = c(0, 30))
#' env <- runif(50, 0, 100)
#' comm <- simulate_static(traits, env, incidence = TRUE)$abundance
#' keep <- rowSums(comm) > 0
#' plot(phylo_vector(comm[keep, ], tree, env[keep], n_perm = 99, n_sim = 100))
#' @export
plot.mc_phylo_vector <- function(x, colour = "#0072B2", ...) {
  need_ggplot("plot() of phylo_vector()")
  check_colours(colour, 1)
  .data <- ggplot2::.data
  n <- length(x$eigenvector_correlation)
  d <- data.frame(eigenvector = seq_len(n), correlation = x$eigenvector_correlation,
                  retained = factor(ifelse(seq_len(n) %in% x$selected, "yes", "no"),
                                    c("yes", "no")))
  subtitle <- sprintf("Global test: p (max) %.3g", x$p_max)
  if (length(x$selected) > 0) {
    subtitle <- sprintf("%s; correlation of PEV %.2f, of PEV-B %.2f", subtitle,
                        x$correlation[["pev"]], x$correlation[["pev_brown"]])
  }
  ggplot2::ggplot(d, ggplot2::aes(x = .data$eigenvector, y = .data$correlation,
                                  fill = .data$retained)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_col() +
    ggplot2::scale_fill_manual(values = c(yes = colour, no = "grey70"), drop = FALSE) +
    ggplot2::labs(x = "Phylogenetic eigenvector", y = "Correlation with the predictor",
                  fill = "Retained", subtitle = subtitle) +
    ggplot2::theme_minimal()
}

#' Partition trait or phylogenetic variation between environment and space
#'
#' The phylogenetic gradient analysis of Peres-Neto et al. (2012). Trait values are
#' standardised with species weights, which gives each site a mean and a standard
#' deviation. The chosen component is related to `env` and `space` with site weights, and
#' the variation is split into the fractions of Peres-Neto et al. (2006): `a`, environment
#' alone; `b`, shared; `c`, space alone; and `d`, unexplained.
#'
#' The total variation includes both the mean and the dispersion within sites, so `r2`
#' answers how much of all the variation each fraction holds, and `r2_component` how much
#' of the component. Each fraction is tested by permutations of sites, which move the
#' predictors of all sites together, and by permutations of the trait values among species,
#' and `p_max` is the larger p-value, as in [phylo_vector()]. The statistic of `a` and `c` is
#' the share of the component that the other set leaves unexplained, \eqn{a / (a + d)} within
#' the
#' component, which is a monotone function of the partial F statistic of the set given the
#' other (Anderson & Legendre 1999). The fraction itself, which the original code tests, is
#' not, and its test loses most of its power when the other set explains much: see the
#' section on simulations. `d` cannot be tested.
#'
#' With `site_permutations`, the moves keep the spatial structure of what they move, so each
#' set is moved alone while the response and the other set stay in place: `env` for `ab`, `a`
#' and the semipartials of its predictors, and `space` for `bc`, `c` and the semipartials of
#' its predictors; `abc` moves both. Moving both sets together, as free permutations do,
#' tests `c` against an environment that no longer explains the response, and on a grid that
#' test was liberal when the environment was strong and had no power when it was spatially
#' structured (see the simulations). The result records this in `permutations$moved`.
#'
#' The shared fraction `b` has no test by these permutations, because a permutation of sites
#' breaks the relation between environment and space, and is tested with `shared_null` by the
#' scheme of `adespatial::envspace.test()` (Bauman et al. 2019): the response and `space`
#' stay fixed, `env` is replaced by surrogates that keep its spatial autocorrelation, and `b`
#' is computed again. Moran spectral randomisation (Wagner & Dray 2015) builds them from
#' `coords` for any design, and `site_permutations` from [torus_permutations()] move the
#' whole map of `env` on a complete grid. The p-value of species comes from the same
#' permutations of species as the other fractions. A positive `b` can arise from two
#' spatially structured variables without relation, which free permutations do not take
#' into account (Clappe et al. 2018). The test asks whether `b` is larger than expected, so
#' a negative `b` is never significant. It is only meaningful when `env` holds some of the
#' structure in `space`, so `env` is first tested against `space` with free permutations of
#' sites, and when that test is not significant at `level`, `b` is left untested and
#' `shared$tested` is `FALSE`.
#'
#' @section Simulations:
#' `data-raw/validation_fractions.R` and the article on validation measure the tests on a
#' grid of 8 by 8 sites, with 500 data sets per scenario and 199 permutations, at the 5%
#' level. Where space acted and the environment did not, the fraction `a` itself was never
#' rejected, and the share left by space was rejected in 5.6% to 5.8% of data sets with
#' free permutations of sites and in 4.2% to 4.4% with the larger p-value; where the
#' environment had a weak effect beside space, the fraction was rejected in 15% and the
#' share in 100%. Two limits: with an environment structured at scales that `space` does
#' not hold, free permutations rejected `a` in 11.4% (moves of the map with
#' [torus_permutations()]: 1.4%, larger p-value: 4.0%); and with a strong, spatially
#' structured environment and no effect of space, free permutations rejected `c` in 10%
#' (larger p-value: 2.4%), where the residuals of the linear fit of the environment keep
#' spatial structure. Up to version 0.6.1, `site_permutations` moved both sets together in
#' every test, and that test of `c` rejected 19% with a strong environment without structure
#' and never with a structured one.
#'
#' `data-raw/validation_fractions_null.R` chose what the moves of `site_permutations` should
#' move, with [torus_permutations()], on the first generator (300 data sets) and checked the
#' choice on the second (200 data sets). For `a`, moving `env` alone held the level wherever
#' the environment had no effect, in both generators (3.7% to 5.7% and 4.5% to 7.1% with the
#' p-value of sites, standard errors of 0.011 to 0.018), including an environment structured at
#' scales outside `space`, where free permutations rejected 9.7% and 20%, and its power was the
#' same. When the environment acted on a trait other than the one analysed, the p-value of
#' sites rejected 45% and 75%, as with free permutations, and `p_max` 2% and 4%. For
#' `c`, moving `space` alone held the level (3.0% to 7.0% and 3.5% to 8.0%; larger p-value at
#' most 3%) where free permutations rejected 8.0% and 24% with a strong, structured
#' environment acting alone, and moving both sets together rejected 22% with a strong
#' environment without structure. Its power depends on the question: it was complete when
#' the species followed a field in the span of `space`, and 25% to 28% when they followed a
#' field of exponential covariance that `space` holds only in part (free permutations: 98%),
#' because the maps moved around the grid explain such a field about as well as the maps in
#' place. The restricted test of `c` asks whether the maps in `space` explain more than the
#' same maps elsewhere on the grid, not whether the remainder has any spatial structure. For
#' that question, use free permutations and read `p_max`.
#'
#' These limits were larger with a second generator (`data-raw/validation_fractions_check.R`:
#' counts, a grid of 10 by 10 sites, 8 Moran's eigenvector maps, 200 data sets) where a hidden
#' field that `space` holds only in part drove the species: free permutations rejected `a` in
#' 21% (larger p-value: 2%), and with a structured environment acting alone they rejected `c`
#' in 25% (larger p-value: 7.5%). The p-value of sites alone should not be read when residuals
#' can keep spatial structure; `p_max` should. Without effects, the rates there were 4.5% to
#' 6.1% with free permutations, and Moran spectral randomisation rejected `b` in 5% to 6%.
#'
#' For `b`, with an environment that was spatially structured but had no effect, free
#' permutations of `env` rejected 48% of data sets, Moran spectral randomisation 5.6% and
#' moves of the map 11%. With a trait unrelated to the composition, the randomisation alone
#' rejected 54% and the larger p-value 4.8%: the permutation of species is needed, as for the
#' other fractions. Power was 100% when the environment alone acted, 43% when space also
#' acted on its own, and 28% with a weak environment beside space.
#'
#' @param comm Matrix with one row per site and one column per species. Every site needs
#'   at least one individual.
#'   Or an [mc_data()] object, whose parts fill the arguments left out.
#' @param traits Numeric vector or matrix with one row per species, which can hold traits
#'   or the vectors of [phylo_vector()]. Species are matched to `comm` by name, in any
#'   order, and those in only one of the two are dropped with a warning.
#' @param env,space Numeric vector, or matrix or data frame, with one row per site. For
#'   `space`, the article uses Moran's eigenvector maps, which `adespatial::dbmem()` gives.
#'   Columns must be numeric or logical: factors and character columns stop with an error, so
#'   code a factor as dummy variables first, for example with [stats::model.matrix()].
#' @param component `"mean"` for the composition of sites or `"variance"` for their
#'   dispersion.
#' @param n_perm Number of permutations of sites and of species. One whole number, 1 or more.
#' @param site_permutations Optional matrix of site indices with one permutation per row, for
#'   example from [torus_permutations()], to use instead of free permutations of sites. Each
#'   set of predictors is then moved alone in its tests (see Details). Empty sites are
#'   allowed: they leave the analysis but their predictors can reach occupied sites.
#' @param shared_null Null model of the test of the shared fraction `b`: `"none"` leaves it
#'   untested, `"msr"` replaces `env` by Moran spectral randomisations built from `coords`
#'   with `adespatial::msr()`, and `"sites"` moves `env` alone with `site_permutations`, for a
#'   complete grid. `"msr"` needs the package adespatial.
#' @param coords Matrix of site coordinates with one row per site of `comm`, without missing or
#'   infinite values, for `shared_null = "msr"`. The spatial weights are those of
#'   `adespatial::dbmem()`.
#' @param level Significance level of the test of `env` against `space` that decides whether
#'   `b` is tested. One number between 0 and 1, both excluded.
#' @seealso [plot_trait_partition()]
#' @return List of class `mc_trait_partition` with `fractions`, a data frame with one row
#'   for each of `abc`, `ab`, `bc`, `a`, `b`, `c` and `d`, and the columns `r2`,
#'   `r2_adjusted`, `r2_component`, `statistic`, the value tested, `p_site`, `p_species` and
#'   `p_max`, which are `NA` for `d`, for `b` without `shared_null`, and for a fraction
#'   that cannot be estimated, as when a set of predictors has as many columns as sites;
#'   `component`; `component_share`, the share of the total variation in the component;
#'   `semipartial`, a matrix of predictors by traits; `p_partial_max`, `p_partial_site` and
#'   `p_partial_species`, with the larger p-value and those of sites and of species, all
#'   `NA` if predictors are collinear; `shared`, with `null`, `draws`, `p_env_space`, the
#'   p-value of `env` against `space`, and `tested`; and `permutations`, whose `moved` is
#'   `"together"` with free permutations and `"each set alone"` with `site_permutations`.
#' @note Written from Appendix A of Peres-Neto et al. (2012). Up to version 0.19.0 this was a
#'   translation of the MATLAB function of their supplement.
#' @section Article and original code:
#' Raw and adjusted fractions of the total for the mean component agree with
#' `PartitionRDATwoDataMatricesPhylogeny` of the supplement, checked in Octave. The code
#' departs from Appendix A in these points, where we follow the text:
#' \itemize{
#'   \item Fractions relative to the component: `Meana` and `Meanc` subtract the fractions
#'     of the total from the fraction of the component.
#'   \item Adjusted values relative to the component use the number of predictors of both
#'     sets in the models of one set, and the result can exceed one.
#'   \item Total variation: Appendix A multiplies it by the number of traits, and the code
#'     does not.
#'   \item Several vectors: the article analyses the vectors of environment and space
#'     together in a redundancy analysis, and the script passes only the first.
#'   \item Variance component: the explained sum of squares contains the intercept, so
#'     `b` absorbs the mean dispersion. Appendix A asks for the intercept in the models.
#'     Here it is removed, and `r2` is the variation around the weighted mean.
#'   \item Permutations of the variance component: the code takes the square root twice,
#'     sets small values to zero in the observed matrix instead of the permuted one, and
#'     rescales the permuted values to the observed mean and standard deviation, which the
#'     text does not mention. It also calls `WeightedMeanVar`, which the supplement does
#'     not include. None of this is done here.
#'   \item The code runs `n_perm` - 1 permutations in each null distribution.
#'   \item The text stacks two null distributions, and here we report the larger of the
#'     two p-values, as in [phylo_vector()].
#'   \item Tests of `a` and `c`: the code permutes environment and space with the same
#'     order of sites, as here, and compares the fractions themselves, which depend on how
#'     much the other set explains. It computes the partial F statistics but does not use
#'     them. Here the statistic is the share of the component left by the other set, which
#'     is monotone in that F.
#' }
#' Moran's eigenvector maps of the function `MEM` of the supplement are the same as those
#' of `adespatial::dbmem()`, checked in Octave. Appendix A recommends centring them with
#' site weights and the code does not, but orthogonality is not needed to partition
#' variation, and here all predictors are standardised with site weights.
#'
#' Semipartial correlations follow Appendix A: the square root of the loss of R2 when a
#' predictor leaves the model of all predictors, with the sign of its slope when it is
#' alone. The supplement has no code for them, so they were checked against separate
#' regressions and not in Octave. Appendix A calculates the model without the predictor
#' with the slopes of the full model, which it had just fitted again without it, and here
#' we use the second slopes. With several traits it gives no rule, so here each trait has its own
#' value, relative to the variation of that trait. They are tested as `a` and `c` are, with
#' the loss of R2 relative to what the model of all predictors leaves unexplained in that
#' trait as the statistic, and with many predictors they need a correction.
#'
#' This function partitions variation and does not test each trait against each
#' predictor. For that test, ter Braak (2019) proposed multilevel and weighted averaging
#' regressions combined by the max test, in the package
#' [TraitEnvMLMWA](https://github.com/CajoterBraak/TraitEnvMLMWA).
#' @references
#' Anderson, M. J., & Legendre, P. (1999). An empirical comparison of permutation methods
#' for tests of partial regression coefficients in a linear model. *Journal of Statistical
#' Computation and Simulation*, 62, 271--303. \doi{10.1080/00949659908811936}
#'
#' Bauman, D., Vleminckx, J., Hardy, O. J., & Drouet, T. (2019). Testing and interpreting
#' the shared space-environment fraction in variation partitioning analyses of ecological
#' data. *Oikos*, 128, 274--285. \doi{10.1111/oik.05496}
#'
#' Clappe, S., Dray, S., & Peres-Neto, P. R. (2018). Beyond neutrality: disentangling the
#' effects of species sorting and spurious correlations in community analysis. *Ecology*,
#' 99, 1737--1747. \doi{10.1002/ecy.2376}
#'
#' Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006). Variation partitioning
#' of species data matrices: estimation and comparison of fractions. *Ecology*, 87,
#' 2614--2625. \doi{10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2}
#'
#' Peres-Neto, P. R., Leibold, M. A., & Dray, S. (2012). Assessing the effects of spatial
#' contingency and environmental filtering on metacommunity phylogenetics. *Ecology*,
#' 93, S14--S30. \doi{10.1890/11-0494.1}
#'
#' ter Braak, C. J. F. (2019). New robust weighted averaging- and model-based methods for
#' assessing trait-environment relationships. *Methods in Ecology and Evolution*, 10,
#' 1962--1971. \doi{10.1111/2041-210X.13278}
#'
#' Wagner, H. H., & Dray, S. (2015). Generating spatially constrained null models for
#' irregularly spaced data using Moran spectral randomization methods. *Methods in Ecology
#' and Evolution*, 6, 1169--1178. \doi{10.1111/2041-210X.12407}
#' @family environment and space
#' @examplesIf requireNamespace("adespatial", quietly = TRUE)
#' set.seed(1)
#' coords <- cbind(1:40)
#' env <- runif(40, 0, 100)
#' space <- as.matrix(adespatial::dbmem(coords, silent = TRUE))[, 1:3]
#' trait <- setNames(runif(15, 0, 100), paste0("sp", 1:15))
#' comm <- outer(env, trait, function(e, t) exp(-(e - t)^2 / 800))
#' colnames(comm) <- names(trait)
#' out <- trait_partition(comm, trait, env, space, n_perm = 49)
#' out
#' plot_trait_partition(out)
#' # the shared fraction, with an environment that follows the transect
#' env <- 50 + 30 * sin(1:40 / 6) + rnorm(40, 0, 5)
#' comm <- outer(env, trait, function(e, t) exp(-(e - t)^2 / 800))
#' colnames(comm) <- names(trait)
#' trait_partition(comm, trait, env, space, n_perm = 49, shared_null = "msr", coords = coords)
#' @export
trait_partition <- function(comm, traits, env, space, component = c("mean", "variance"),
                            n_perm = 999, site_permutations = NULL,
                            shared_null = c("none", "msr", "sites"), coords = NULL,
                            level = 0.05) {
  cite_method("trait_partition")
  if (inherits(comm, "mc_data")) {
    if (missing(traits)) traits <- data_part(comm, "traits")
    if (missing(env)) env <- data_part(comm, "env")
    comm <- comm$comm
  }
  component <- match.arg(component)
  shared_null <- match.arg(shared_null)
  traits <- partition_traits(traits)
  check_count(n_perm, "n_perm")
  check_number(level, "level", lower = 0, upper = 1, open = TRUE)
  if (!is.null(coords)) check_coords(coords)
  restricted <- !is.null(site_permutations)
  present <- partition_species(comm, traits, restricted)
  env <- check_env(env, present$comm, collinear = TRUE)
  space <- check_env(space, present$comm, "`space`", collinear = TRUE)
  check_permutations(site_permutations, present$comm)
  draws <- site_draws(present$comm, n_perm, site_permutations)
  shared_env <- shared_nulls(shared_null, env, coords, site_permutations, n_perm)

  m <- partition_model(present$comm, present$traits, env, space, draws$occupied, component)
  ss <- partition_ss(m$response, m$env, m$space, m$site_weights)
  observed <- partition_statistics(m, m$response, m$env, m$space)
  site_null <- partition_site_null(m, draws$rows, draws$rows, "Sites")
  species_null <- partition_species_null(m, n_perm)
  p_site <- partition_p(site_null, observed, names(observed))
  p_species <- partition_p(species_null, observed, names(observed))
  if (restricted) p_site <- sets_alone_p(p_site, m, draws, observed)

  # permutations of sites break the relation of env and space, so `b` has its own null model
  shared <- shared_status(shared_null, shared_env, m, n_perm, level)
  p_site["b"] <- if (shared$tested) {
    permutation_p(shared_draws(shared_env, m, draws$occupied, ss[["bc"]]), observed[["b"]])
  } else NA_real_
  if (!shared$tested) p_species["b"] <- NA_real_
  moved <- if (restricted) "each set alone" else "together"
  partition_result(m, ss, observed, p_site, p_species, shared,
                   c(permutation_record(n_perm, site_permutations), list(moved = moved)))
}

#' the traits of `trait_partition()` as a numeric matrix without infinite values
#' @noRd
partition_traits <- function(traits) {
  if (is.null(traits)) stop("`traits` is NULL", call. = FALSE)
  traits <- as.matrix(traits)
  if (!is.numeric(traits)) stop("`traits` is not numeric", call. = FALSE)
  if (any(is.infinite(traits))) stop("trait_partition(): `traits` has infinite values",
                                     call. = FALSE)
  traits
}

#' the community and the traits of `trait_partition()` for the species with individuals, in the
#' same order; a list with `comm` and `traits`
#' @noRd
partition_species <- function(comm, traits, allow_empty) {
  comm <- check_species_comm(comm, rownames(traits), "`traits`", allow_empty)
  comm <- comm[, colSums(comm) > 0, drop = FALSE]
  traits <- traits[colnames(comm), , drop = FALSE]
  if (anyNA(traits)) stop("trait_partition(): `traits` has missing values", call. = FALSE)
  if (any(no_variance(traits))) {
    stop("traits without variance among the species with individuals", call. = FALSE)
  }
  list(comm = comm, traits = traits)
}

#' the data of the models of `trait_partition()`: the community, predictors and weights of the
#' `occupied` sites, the predictors of all sites of the landscape (`landscape_env` and
#' `landscape_space`), the total variation and the response
#' @noRd
partition_model <- function(comm, traits, env, space, occupied, component) {
  local <- comm[occupied, , drop = FALSE]
  list(comm = local, traits = traits,
       env = check_env(env[occupied, , drop = FALSE], local, collinear = TRUE),
       space = check_env(space[occupied, , drop = FALSE], local, "`space`", collinear = TRUE),
       landscape_env = env, landscape_space = space, site_weights = rowSums(local),
       # each standardised trait has the sum of the community as its sum of squares
       total = ncol(traits) * sum(local), component = component,
       response = trait_response(local, traits, component))
}

#' sums of squares of the response explained by both sets of predictors (`abc`), by the
#' environment (`ab`) and by space (`bc`)
#' @noRd
partition_ss <- function(response, env, space, site_weights) {
  partition_models(response, env, space, site_weights)$ss
}

#' the three weighted regressions of Appendix A: `ss`, the sums of squares of
#' `partition_ss()`, and `full`, the model of both sets from `full_model()`
#' @noRd
partition_models <- function(response, env, space, site_weights) {
  env <- weighted_standardise(env, site_weights)
  space <- weighted_standardise(space, site_weights)
  full <- full_model(cbind(env, space), response, site_weights)
  list(ss = c(abc = sum(full$fitted), ab = explained_ss(env, response, site_weights),
              bc = explained_ss(space, response, site_weights)),
       full = full)
}

#' statistics of the tests: fractions of the total for the whole models and `b`, and for
#' `a` and `c` the share of the component that the other set leaves unexplained, which is
#' monotone in the partial F statistic; the raw fraction is not, and its test is
#' conservative when the other set explains much
#' @noRd
partition_tested <- function(ss, component_ss, total) {
  whole <- ss / total
  alone <- function(without) {
    share_left(ss[["abc"]] - without, component_ss - without, component_ss)
  }
  c(whole, b = whole[["ab"]] + whole[["bc"]] - whole[["abc"]],
    a = alone(ss[["bc"]]), c = alone(ss[["ab"]]))
}

#' the statistics of `partition_tested()` with, for each predictor and trait, the loss of R2
#' when the predictor leaves the model of all predictors, relative to what that model leaves
#' unexplained; `m` comes from `partition_model()`
#' @noRd
partition_statistics <- function(m, response, env, space) {
  models <- partition_models(response, env, space, m$site_weights)
  trait_ss <- column_ss(response, m$site_weights)
  loss <- models$full$loss
  per_trait <- function(x) rep(x, each = nrow(loss))
  unexplained <- loss + per_trait(trait_ss - models$full$fitted)
  partial <- as.vector(share_left(loss, unexplained, per_trait(trait_ss)))
  names(partial) <- paste0("loss", seq_along(partial))
  c(partition_tested(models$ss, sum(trait_ss), m$total), partial)
}

#' statistics of the draws of sites, one column per draw: row r of `env_rows` and of
#' `space_rows` gives the rows of the landscape that env and space take in draw r
#' @noRd
partition_site_null <- function(m, env_rows, space_rows, name) {
  do.call(cbind, progress_map(seq_len(nrow(env_rows)), function(r) {
    partition_statistics(m, m$response, m$landscape_env[env_rows[r, ], , drop = FALSE],
                         m$landscape_space[space_rows[r, ], , drop = FALSE])
  }, name))
}

#' statistics with the traits permuted among the species, one column per permutation
#' @noRd
partition_species_null <- function(m, n_perm) {
  do.call(cbind, progress_map(seq_len(n_perm), function(r) {
    shuffled <- m$traits[sample.int(nrow(m$traits)), , drop = FALSE]
    partition_statistics(m, trait_response(m$comm, shuffled, m$component), m$env, m$space)
  }, "Species"))
}

#' p-values of the `tests` named, from the rows of `null` and the `observed` statistics
#' @noRd
partition_p <- function(null, observed, tests) {
  vapply(tests, function(test) permutation_p(null[test, ], observed[[test]]), numeric(1))
}

#' p-values of sites with restricted permutations, which keep the structure of what they
#' move, so each set moves alone against the response and the other set, which stays where it
#' is: `env` for `ab`, `a` and the semipartials of its predictors, `space` for `bc`, `c` and its
#' predictors. Moving both together tests `c` against an environment that no longer explains
#' anything, and that test was liberal with a strong environment (see the simulations). `abc`
#' still moves both
#' @noRd
sets_alone_p <- function(p_site, m, draws, observed) {
  in_place <- matrix(which(draws$occupied), nrow(draws$rows), ncol(draws$rows), byrow = TRUE)
  is_env <- rep(rep(c(TRUE, FALSE), c(ncol(m$env), ncol(m$space))), ncol(m$traits))
  losses <- paste0("loss", seq_along(is_env))
  env_tests <- c("ab", "a", losses[is_env])
  space_tests <- c("bc", "c", losses[!is_env])
  env_null <- partition_site_null(m, draws$rows, in_place, "Sites (env)")
  p_site[env_tests] <- partition_p(env_null, observed, env_tests)
  space_null <- partition_site_null(m, in_place, draws$rows, "Sites (space)")
  p_site[space_tests] <- partition_p(space_null, observed, space_tests)
  p_site
}

#' whether the shared fraction is tested: its null model, the number of draws, the p-value of
#' `env` against `space` and `tested`, TRUE when that p-value is at most `level`
#' @noRd
shared_status <- function(shared_null, shared_env, m, n_perm, level) {
  shared <- list(null = shared_null, draws = length(shared_env), p_env_space = NA_real_,
                 tested = FALSE)
  if (shared_null != "none") {
    shared$p_env_space <- spatial_structure_p(m$env, m$space, m$site_weights, n_perm)
    shared$tested <- shared$p_env_space <= level
  }
  shared
}

#' the shared fraction `b` with each null environment of `shared_env` in the place of `env`;
#' `ss_bc` is the sum of squares explained by space
#' @noRd
shared_draws <- function(shared_env, m, occupied, ss_bc) {
  space_std <- weighted_standardise(m$space, m$site_weights)
  vapply(shared_env, function(e) {
    e <- weighted_standardise(e[occupied, , drop = FALSE], m$site_weights)
    (explained_ss(e, m$response, m$site_weights) + ss_bc -
       explained_ss(cbind(e, space_std), m$response, m$site_weights)) / m$total
  }, numeric(1))
}

#' the result of `trait_partition()`: the table of fractions and, for each predictor and
#' trait, the semipartial correlation and its p-values
#' @noRd
partition_result <- function(m, ss, observed, p_site, p_species, shared, permutations) {
  w <- m$site_weights
  x <- weighted_standardise(cbind(m$env, m$space), w)
  labels <- list(c(colnames(m$env) %||% paste0("env", seq_len(ncol(m$env))),
                   colnames(m$space) %||% paste0("space", seq_len(ncol(m$space)))),
                 colnames(m$traits) %||% paste0("trait", seq_len(ncol(m$traits))))
  by_predictor <- function(values) matrix(values, ncol(x), ncol(m$traits), dimnames = labels)
  loss <- full_model(x, m$response, w)$loss
  # each trait has the sum of the weights as its total variation
  semipartial <- sign(crossprod(x, w * m$response)) * sqrt(loss / sum(w))
  losses <- paste0("loss", seq_along(loss))
  structure(list(fractions = partition_table(ss, m$total, sum(column_ss(m$response, w)),
                                             c(abc = ncol(x), ab = ncol(m$env),
                                               bc = ncol(m$space)),
                                             nrow(m$comm), observed, p_site, p_species),
                 component = m$component,
                 component_share = sum(w * m$response^2) / m$total,
                 semipartial = by_predictor(semipartial),
                 p_partial_max = by_predictor(pmax(p_site[losses], p_species[losses])),
                 p_partial_site = by_predictor(p_site[losses]),
                 p_partial_species = by_predictor(p_species[losses]),
                 shared = shared, permutations = permutations),
            class = "mc_trait_partition")
}

#' @export
print.mc_trait_partition <- function(x, digits = 3, ...) {
  check_count(digits, "digits")
  cat("<mc_trait_partition>", x$component, "component,", format(x$component_share, digits = digits),
      "of the total variation\n")
  permutation_line(x$permutations)
  if (x$permutations$moved == "each set alone") {
    cat("sites move env alone for ab, a and its semipartials, space alone for bc, c and its",
        "semipartials, both for abc\n")
  }
  if (x$shared$null != "none") {
    cat("shared fraction b: ",
        if (x$shared$tested) {
          paste0(x$shared$draws, if (x$shared$null == "msr") {
            " Moran spectral randomisations of env"
          } else " moves of env alone with `site_permutations`")
        } else "not tested, env is unrelated to space",
        " (env against space: p = ", format(x$shared$p_env_space, digits = digits), ")\n", sep = "")
  }
  print(format(x$fractions, digits = digits), quote = FALSE)
  invisible(x)
}

#' null environments for the shared fraction, with one row per site of the landscape: Moran
#' spectral randomisations keep the autocorrelation of each variable (Wagner & Dray 2015), and
#' restricted permutations of a complete grid move the whole map
#' @noRd
shared_nulls <- function(shared_null, env, coords, site_permutations, n_perm) {
  if (shared_null == "none") return(list())
  if (shared_null == "sites") {
    if (is.null(site_permutations)) {
      stop("`shared_null = \"sites\"` needs `site_permutations`, for example from ",
           "`torus_permutations()`; use `shared_null = \"msr\"` with `coords` otherwise",
           call. = FALSE)
    }
    return(lapply(seq_len(nrow(site_permutations)), function(r) {
      env[site_permutations[r, ], , drop = FALSE]
    }))
  }
  if (!has_adespatial()) {
    stop("`shared_null = \"msr\"` needs the package adespatial", call. = FALSE)
  }
  if (is.null(coords)) stop("`shared_null = \"msr\"` needs `coords`", call. = FALSE)
  coords <- as.matrix(coords)
  if (!is.numeric(coords) || nrow(coords) != nrow(env)) {
    stop("`coords` needs one numeric row per site (", nrow(env), ")", call. = FALSE)
  }
  # all eigenvectors of the spatial weights of `dbmem()`, which `msr()` takes as a basis
  basis <- NULL
  utils::capture.output({
    basis <- adespatial::dbmem(coords, MEM.autocor = "all", silent = TRUE)
  })
  adespatial::msr(env, basis, nrepet = n_perm, method = "singleton", simplify = FALSE)
}

has_adespatial <- function() requireNamespace("adespatial", quietly = TRUE)

#' p-value of the weighted R2 of `env` on `space`, with free permutations of the sites of
#' `env`: the shared fraction has no meaning when `env` has no structure that `space` holds
#' @noRd
spatial_structure_p <- function(env, space, site_weights, n_perm) {
  space <- weighted_standardise(space, site_weights)
  r2 <- function(e) explained_ss(space, e, site_weights) / sum(column_ss(e, site_weights))
  null <- vapply(seq_len(n_perm), function(r) r2(env[sample.int(nrow(env)), , drop = FALSE]),
                 numeric(1))
  permutation_p(null, r2(env))
}

#' weighted correlations between the columns of env and the site means of the columns of
#' traits; species without individuals have no weight
#' @noRd
corner_correlation <- function(comm, traits, env) {
  site_correlation(trait_response(comm, traits, "mean"), env, rowSums(comm))
}

#' weighted correlations of the columns of `env` with site means of standardised traits, over
#' the total variation of the traits (section 7 of Appendix A)
#' @noRd
site_correlation <- function(means, env, site_weights) {
  crossprod(site_weights * weighted_standardise(env, site_weights), means) / sum(site_weights)
}

#' one row per permutation and one column per column of traits
#' @noRd
corner_nulls <- function(comm, traits, env, landscape_env, rows, n_perm) {
  w <- rowSums(comm)
  env <- env[, 1, drop = FALSE]
  as_draws <- function(draws) {
    matrix(unlist(draws), length(draws), ncol(traits), byrow = TRUE,
           dimnames = list(NULL, colnames(traits)))
  }
  means <- trait_response(comm, traits, "mean")
  site <- lapply(seq_len(nrow(rows)), function(r) {
    site_correlation(means, landscape_env[rows[r, ], 1, drop = FALSE], w)
  })
  taxa <- progress_map(seq_len(n_perm), function(r) {
    corner_correlation(comm, traits[sample.int(nrow(traits)), , drop = FALSE], env)
  }, "Species")
  list(site = as_draws(site), taxa = as_draws(taxa))
}

#' a permutation can leave a variable without variance, and then it does not count; if
#' none counts, or the statistic itself cannot be estimated, there is no test
#' @noRd
permutation_p <- function(null, observed) {
  valid <- null[!is.na(null)]
  if (is.na(observed) || length(valid) == 0) return(NA_real_)
  (sum(valid >= observed) + 1) / (length(valid) + 1)
}

#' principal coordinates with species weights (Appendix B of Peres-Neto et al. 2012);
#' half_squared holds D^2 / 2. The coordinates have weighted mean zero and are orthogonal
#' under the weights
#' @noRd
weighted_pcoa <- function(half_squared, weights) {
  q <- weights / sum(weights)
  # taking the weighted means out of rows and columns is the product with the projector Q
  row_means <- drop(half_squared %*% q)
  centred <- outer(row_means, row_means, "+") - half_squared - sum(q * row_means)
  decomposition <- eigen(centred * tcrossprod(sqrt(q)), symmetric = TRUE)
  values <- decomposition$values
  kept <- values > sqrt(.Machine$double.eps) * max(values)
  vectors <- decomposition$vectors[, kept, drop = FALSE] / sqrt(q)
  vectors <- vectors * rep(sqrt(values[kept]), each = length(q))
  list(vectors = orient_vectors(unname(vectors)), values = values[kept])
}

#' eigenvectors have no sign: flip each column so that its largest absolute value is positive,
#' taking the first row among values tied up to rounding, so that results do not depend on
#' the platform's linear algebra
#' @noRd
orient_vectors <- function(vectors) {
  if (ncol(vectors) == 0) return(vectors)
  signs <- apply(vectors, 2, function(v) {
    size <- abs(v)
    lead <- which(size >= max(size) * (1 - 1e-6))[1]
    if (v[lead] < 0) -1 else 1
  })
  sweep(vectors, 2, signs, "*")
}

#' one Brownian vector per column
#' @noRd
brownian_vectors <- function(covariance, n_sim) {
  n <- nrow(covariance)
  root <- eigen(covariance, symmetric = TRUE)
  independent <- matrix(stats::rnorm(n * n_sim), n, n_sim)
  root$vectors %*% (sqrt(pmax(root$values, 0)) * independent)
}

#' site means or standard deviations of the standardised traits (Appendix A)
#' @noRd
trait_response <- function(comm, traits, component) {
  site_weights <- rowSums(comm)
  z <- weighted_standardise(traits, colSums(comm))
  means <- comm %*% z / site_weights
  if (component == "mean") return(means)
  sqrt(pmax(comm %*% z^2 / site_weights - means^2, 0))
}

#' share of what a model leaves (`left`) that another gains (`gain`); not estimable when
#' nothing is left, as when the model has as many predictors as sites
#' @noRd
share_left <- function(gain, left, scale) {
  estimable <- !is.na(left) & left > sqrt(.Machine$double.eps) * scale
  share <- gain / left
  share[!estimable] <- NA_real_
  share
}

#' weighted sums of squares of each column around its weighted mean
#' @noRd
column_ss <- function(response, site_weights) {
  colSums(site_weights * weighted_centre(response, site_weights)^2)
}

#' the columns of `x` minus their weighted means
#' @noRd
weighted_centre <- function(x, w) {
  x - rep(colSums(w * x) / sum(w), each = nrow(x))
}

#' weighted sum of squares explained by centred predictors, around the weighted mean
#' @noRd
explained_ss <- function(predictors, response, site_weights) {
  sum(weighted_projection(predictors, response, site_weights)$explained)
}

#' the weighted regression of the centred `response` on `predictors`: `qr`, the decomposition of
#' the predictors, `effects`, the response rotated by it, and `explained`, the explained sum of
#' squares of each column
#' @noRd
weighted_projection <- function(predictors, response, site_weights) {
  decomposition <- qr(sqrt(site_weights) * predictors)
  effects <- qr.qty(decomposition,
                    sqrt(site_weights) * weighted_centre(response, site_weights))
  explained <- colSums(effects[seq_len(decomposition$rank), , drop = FALSE]^2)
  names(explained) <- colnames(response)
  list(qr = decomposition, effects = effects, explained = explained)
}

#' the model of all predictors: `fitted`, the explained sum of squares of each column of the
#' response, and `loss`, the loss of that sum when each predictor leaves the model, for each
#' column; beta^2 / the diagonal of the inverse of X'WX gives it without fitting one model
#' per predictor, and it is NA when predictors are collinear
#' @noRd
full_model <- function(predictors, response, site_weights) {
  fit <- weighted_projection(predictors, response, site_weights)
  k <- ncol(predictors)
  if (fit$qr$rank < k) {
    loss <- matrix(NA_real_, k, ncol(response))
  } else {
    inverse <- backsolve(qr.R(fit$qr), diag(k))
    slopes <- inverse %*% fit$effects[seq_len(k), , drop = FALSE]
    loss <- slopes^2 / rowSums(inverse^2)
    dimnames(loss) <- list(colnames(predictors), colnames(response))
  }
  list(fitted = fit$explained, loss = loss)
}

#' the seven fractions of Peres-Neto et al. (2006) with their tests, one per row
#' @noRd
partition_table <- function(ss, total, component_ss, sizes, n, observed, p_site, p_species) {
  fractions <- function(r2) {
    abc <- r2[["abc"]]
    ab <- r2[["ab"]]
    bc <- r2[["bc"]]
    c(abc, ab, bc, a = abc - bc, b = ab + bc - abc, c = abc - ab, d = 1 - abc)
  }
  models <- names(sizes)
  names <- c("abc", "ab", "bc", "a", "b", "c", "d")
  r2 <- ss[models] / total
  # the residual fraction has no test
  tested <- function(x) unname(x[names])
  table <- data.frame(fraction = names, r2 = unname(fractions(r2)),
                      r2_adjusted = unname(fractions(1 - (n - 1) / (n - sizes - 1) * (1 - r2))),
                      r2_component = unname(fractions(ss[models] / component_ss)),
                      statistic = tested(observed), p_site = tested(p_site),
                      p_species = tested(p_species))
  table$p_max <- pmax(table$p_site, table$p_species)
  table
}
