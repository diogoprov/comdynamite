#' Summary statistics of a metacommunity
#'
#' The same statistics for simulated and observed data, so that they can be compared or used
#' for inference. Each statistic that lacks its inputs is `NA`, so the result always has the
#' same names and results can be bound by rows.
#'
#' `alpha`, `gamma` and `beta` are the mean number of species per site, the number of species
#' in all sites and \eqn{\gamma / \alpha}{gamma / alpha}. `occupancy` and `occupancy_sd` are the
#' mean and the
#' standard deviation of the share of sites each species occupies, over the species present.
#' `abundance` is the mean number of individuals per site, `evenness` the mean Pielou
#' evenness of sites with two or more species, `evenness_regional` the same for all sites
#' together and `sad_sd` the standard deviation of the logarithm of regional abundances, which
#' describes the species abundance distribution. With 0/1 data, these last four describe
#' frequencies of occurrence.
#'
#' `ses_mpd` and `ses_mntd` need `tree`. They are the standardised effect sizes of the mean
#' pairwise distance and of the mean nearest taxon distance, from presences, averaged over sites
#' with two or more species. The null model shuffles species across the tips, as
#' `null.model = "taxa.labels"` of `picante::ses.mpd()`, so the pool is all the species shared
#' by `x` and `tree`, including those without individuals. Compare results only between data
#' with the same pool. This is the only part that uses random numbers.
#'
#' `decay` needs `coords`. It is the correlation between Bray-Curtis dissimilarity and distance
#' among occupied sites. `trait_env` needs `trait` and `env`: the correlation between the mean
#' trait of each site, weighted by abundance, and the environment. `trait_sd` is the standard
#' deviation of the trait among all individuals. `trait_k` needs `trait` and `tree`: Blomberg's
#' K (Blomberg et al. 2003) of the trait over all the species shared by `trait` and `tree`,
#' including those without individuals, as `picante::Kcalc()` gives it. For a simulation the
#' trait is the optimum, which is not observed in the field; the K of a measured trait carries
#' less of the signal of the optima.
#'
#' `niche_k` and `niche_dist_cor` need `env` and `tree`, and use only what can be observed. The
#' realised niche position of each species present is the mean environment of the sites it
#' occupies, weighted by its abundance. `niche_k` is Blomberg's K of these positions, and
#' `niche_dist_cor` the correlation between the phylogenetic distance of pairs of species and the
#' absolute difference of their positions: the statistic of a Mantel test, without the test,
#' which has little power as a test of phylogenetic signal (Harmon & Glor 2010) but may still
#' carry information as a summary.
#'
#' The temporal statistics need at least two steps, from `history` or an array. `cv_population`,
#' `cv_site` and `cv_regional` are mean coefficients of variation over time: of each species
#' in each site, of the individuals of each site, and of each species in all sites, leaving out
#' those that are always absent. `turnover` is the mean Bray-Curtis dissimilarity of a site
#' between consecutive steps. Guzman et al. (2022) found that temporal statistics added
#' explanatory power, and that dispersal depended on them.
#'
#' Three groups of temporal statistics from incidences are off by default and are added to
#' the end of the vector when asked for. They turn abundances into presences (more than
#' zero) and use the dissimilarity of `temporal_index`: Sørensen,
#' \eqn{1 - 2a / (r_1 + r_2)}{1 - 2a / (r1 + r2)}, or Jaccard,
#' \eqn{1 - a / (r_1 + r_2 - a)}{1 - a / (r1 + r2 - a)}, with \eqn{a} the number of species
#' shared and \eqn{r_1}{r1} and \eqn{r_2}{r2} the richness of the two samples. Their prefix
#' is `sor` or `jac`. The dissimilarity between two samples without species is undefined
#' (0 / 0): it is `NA` and left out of every mean, never counted as 0 or 1, and the share of
#' comparisons left out is itself a statistic. A sample without species against one with
#' species has dissimilarity 1.
#'
#' With `temporal_pairs`, `sor_<a>_<b>` is the mean over sites of the dissimilarity of each
#' site between steps `a` and `b`, one statistic per pair, which suits surveys that are not
#' evenly spaced. The steps are named by the third `dimnames` of the series when present, and
#' by their position otherwise. `sor_undefined` is the share of the comparisons (sites x
#' pairs) left out.
#'
#' With `baseline`, a second and independent observation of the same sites, species and
#' steps, such as another call of [observe_detection()] on the same simulation or a second
#' visit, `sor_within` is the mean over sites and steps of the dissimilarity between the two
#' observations of the same site and step: the change expected from detection alone, against
#' which the change between steps can be read. `sor_within_undefined` is the share of the
#' comparisons (sites x steps) left out.
#'
#' With `trajectory = TRUE`, each site is a trajectory among its steps in the space of the
#' dissimilarity, as in community trajectory analysis (De Cáceres et al. 2019). `traj_length`
#' is the mean over sites of the path length, the sum of the dissimilarities between
#' consecutive steps; `traj_net` that of the net change, the dissimilarity between the first
#' and the last step; and `traj_directionality` that of the directionality, which needs three
#' steps or more. The three follow the definitions of the R package ecotraj
#' (`trajectoryLengths()` and `trajectoryDirectionality()` with `add = TRUE`), against which
#' they are compared in `data-raw/validation_temporal_incidence.R`. For every triplet of steps
#' \eqn{i < j < k} of a site, with \eqn{a = d_{ij}}{a = d_ij}, \eqn{b = d_{jk}}{b = d_jk} and
#' \eqn{c = d_{ik}}{c = d_ik}, the angle between the two segments is
#' \eqn{\theta = 180 - \arccos((a^2 + b^2 - c^2) / 2ab)}{theta = 180 - acos((a^2 + b^2 - c^2) / (2ab))}
#' degrees, and the directionality is the mean of \eqn{(180 - \theta) / 180}{(180 - theta) / 180}
#' weighted by \eqn{a + b}: 1 for a straight path and lower for one that turns back. When a
#' triplet fails the triangle inequality, which the Sørensen dissimilarity allows and the
#' Jaccard does not, the smallest constant that restores it is added to its three
#' dissimilarities before the angle is computed; the directionality of ecotraj then differs
#' in one case, a triplet in which one of the two segments is longer than the sum of the
#' other two sides, where the path turns back fully: here it always counts as an angle of 180
#' degrees, while ecotraj 1.2.2 leaves it out when rounding makes its angle undefined. As in
#' ecotraj, a triplet in which a
#' dissimilarity is zero has no angle and is left out, including one that returns to the
#' composition of its first step; a site whose triplets are all left out, such as one that
#' never changes, has no directionality and is left out of that mean only. A site without
#' species in two or more steps has undefined dissimilarities and is left out of the three
#' means; `traj_undefined` is the share of such sites.
#'
#' With `internal = TRUE`, statistics of the internal structure of the metacommunity, which the
#' means above hide (Leibold et al. 2022), are added at the end, with the prefix `int`. They come
#' from the last step and summarise the differences among sites and among species, so their
#' names do not depend on the sites or species. The contribution of each site (LCBD) and of each
#' species (SCBD) to beta diversity follows Legendre & De Cáceres (2013): the variance of the
#' Hellinger-transformed abundances of the sites with individuals, split by site and by species.
#' Among sites: `int_alpha_sd`, the standard deviation of richness; `int_lcbd_cv`, the
#' coefficient of variation of LCBD; `int_lcbd_alpha`, the correlation between LCBD and
#' richness; and the correlations of richness and of LCBD with the environmental
#' distinctiveness of the site, the absolute difference between its environment and the mean
#' (`int_alpha_env`, `int_lcbd_env`, which need `env`), and with its isolation, the mean
#' distance to the other sites (`int_alpha_isolation`, `int_lcbd_isolation`, which need
#' `coords`). Among the species present: `int_scbd_cv`, the coefficient of variation of SCBD,
#' and the correlations with occupancy, the share of sites occupied, of SCBD
#' (`int_scbd_occupancy`), of the logarithm of the mean abundance where present
#' (`int_abundance_occupancy`, the abundance-occupancy relationship of Gaston et al. 2000,
#' undefined with 0/1 data), and, with `env`, of the breadth of the realised niche, the
#' standard deviation of the environment of the sites weighted by abundance
#' (`int_breadth_occupancy`), and of its marginality, the absolute difference between the
#' realised niche position and the mean environment (`int_marginality_occupancy`). All are
#' Pearson correlations, `NA` with fewer than three values or without variance.
#'
#' With these options the names depend only on the arguments and on the steps of `x`, never on
#' the values, so results with the same design can still be bound by rows.
#'
#' @param x An [mc_data()] object, an `mc_sim` object, a matrix with one row per site and one column per species, or
#'   an array of sites x species x steps. In an array, the last step gives the statistics that
#'   are not temporal. From an `mc_sim`, these come from `abundance` and the temporal ones
#'   from `history`, and `env`, `coords` and `trait` default to those of the simulation, the
#'   trait being the environmental optimum. From an `mc_data` object, they default to its
#'   parts: the trait is the column `optimum`, or the only numeric column of `traits`, and
#'   `env` the only numeric column of `env`.
#' @param tree Optional `phylo` object, matched to species by name.
#' @param trait Optional numeric vector with one value per species, named by species. For a
#'   simulation, the optimum of each species by default; with a niche of several axes, the
#'   optimum on the first axis.
#' @param env Optional numeric vector with one value per site, matched to the sites of `x` by
#'   name when both have names. For a simulation, the environment that set growth by default;
#'   with a niche of several axes, the first axis.
#' @param coords Optional matrix or data frame with one row per site and the coordinates in
#'   columns, matched by name in the same way.
#' @param n_null Number of shuffles of species for `ses_mpd` and `ses_mntd`. One whole number,
#'   2 or more.
#' @param temporal_pairs Pairs of steps for the incidence dissimilarity between steps.
#'   `NULL` (the default) for none, `"consecutive"`, `"all"`, or a matrix with one row per
#'   pair and two columns, with the positions of the steps (whole numbers) or their names in
#'   the third `dimnames` of the series (character).
#' @param temporal_index `"sorensen"` (the default) or `"jaccard"`, the incidence
#'   dissimilarity of `temporal_pairs`, `baseline` and `trajectory`.
#' @param baseline Optional second observation of the same sites, species and steps as `x`,
#'   in the same order or with the same names: an array of sites x species x steps, a matrix when `x` has one step,
#'   an [mc_data()] object or an `mc_sim`. `NULL` (the default) for none.
#' @param trajectory Add the trajectory statistics of each site (`TRUE` or `FALSE`, the
#'   default)?
#' @param internal Add the statistics of the internal structure, among sites and among species
#'   (`TRUE` or `FALSE`, the default)?
#' @return Named numeric vector. Without `temporal_pairs`, `baseline` and `trajectory`, it has
#'   the same names whatever the inputs; `internal` adds the same names whatever the inputs.
#' @references Blomberg, S. P., Garland, T., & Ives, A. R. (2003). Testing for phylogenetic
#'   signal in comparative data: behavioral traits are more labile. *Evolution*, 57, 717--745.
#'   \doi{10.1111/j.0014-3820.2003.tb00285.x}
#'
#'   De Cáceres, M., Coll, L., Legendre, P., Allen, R. B., Wiser, S. K., Fortin, M.-J.,
#'   Condit, R., & Hubbell, S. (2019). Trajectory analysis in community ecology. *Ecological
#'   Monographs*, 89, e01350. \doi{10.1002/ecm.1350}
#'
#'   Harmon, L. J., & Glor, R. E. (2010). Poor statistical performance of the Mantel test in
#'   phylogenetic comparative analyses. *Evolution*, 64, 2173--2178.
#'   \doi{10.1111/j.1558-5646.2010.00973.x}
#'
#'   Gaston, K. J., Blackburn, T. M., Greenwood, J. J. D., Gregory, R. D., Quinn, R. M., &
#'   Lawton, J. H. (2000). Abundance-occupancy relationships. *Journal of Applied Ecology*, 37(S1),
#'   39--59. \doi{10.1046/j.1365-2664.2000.00485.x}
#'
#'   Guzman, L. M., Thompson, P. L., Viana, D. S., Vanschoenwinkel, B., Horváth, Z.,
#'   Ptacnik, R., Jeliazkov, A., Gascón, S., Lemmens, P., Anton-Pardo, M., Langenheder, S., De
#'   Meester, L., & Chase, J. M. (2022). Accounting for temporal change in multiple
#'   biodiversity patterns improves the inference of metacommunity processes. *Ecology*, 103,
#'   e3683. \doi{10.1002/ecy.3683}
#'
#'   Legendre, P., & De Cáceres, M. (2013). Beta diversity as the variance of community data:
#'   dissimilarity coefficients and partitioning. *Ecology Letters*, 16, 951--963.
#'   \doi{10.1111/ele.12141}
#'
#'   Leibold, M. A., Rudolph, F. J., Blanchet, F. G., De Meester, L., Gravel, D., Hartig, F.,
#'   Peres-Neto, P., Shoemaker, L., & Chase, J. M. (2022). The internal structure of
#'   metacommunities. *Oikos*, 2022(1). \doi{10.1111/oik.08618}
#' @family simulation studies
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' set.seed(1)
#' tree <- treeshapesim::sim_tree_shape(15)
#' sim <- simulate_metacommunity(landscape_grid(side = 5), species_traits(tree),
#'                               competition_matrix(tree, "phylo"), n_steps = 60,
#'                               seed_steps = 1:5, record_steps = seq(40, 60, by = 5))
#' round(summary_stats(sim, tree, n_null = 19), 3)
#' # incidence between chosen steps, a baseline from two observations and trajectories
#' first <- observe_detection(sim, detection = 0.3)
#' second <- observe_detection(sim, detection = 0.3)
#' out <- summary_stats(first, temporal_pairs = rbind(c(1, 3), c(3, 5)), baseline = second,
#'                      trajectory = TRUE)
#' round(out[!names(out) %in% names(summary_stats(first))], 3)
#' # the internal structure, among sites and among species
#' inner <- summary_stats(sim, internal = TRUE, n_null = 19)
#' round(inner[startsWith(names(inner), "int_")], 3)
#' @export
summary_stats <- function(x, tree = NULL, trait = NULL, env = NULL, coords = NULL, n_null = 99,
                          temporal_pairs = NULL, temporal_index = c("sorensen", "jaccard"),
                          baseline = NULL, trajectory = FALSE, internal = FALSE) {
  check_count(n_null, "n_null", min = 2)
  temporal_index <- match.arg(temporal_index)
  check_flag(trajectory, "trajectory")
  check_flag(internal, "internal")
  series <- NULL
  if (inherits(x, "mc_data")) {
    tree <- tree %||% x$tree
    trait <- trait %||% one_column(x$traits, "traits", prefer = "optimum")
    env <- env %||% one_column(x$env, "env")
    coords <- coords %||% x$coords
    series <- x$series
    x <- x$comm
  }
  if (inherits(x, "mc_sim")) {
    comm <- x$abundance
    series <- x$history
    niche <- sim_niche(x)  # the first axis of a niche with several
    env <- env %||% niche$env
    coords <- coords %||% x$landscape$coords
    if (is.null(trait) && !is.null(niche$traits)) {
      trait <- stats::setNames(niche$traits$optimum, rownames(niche$traits))
    }
  } else if (length(dim(x)) == 3) {
    series <- x
    # matrix() keeps the shape with a single site or species
    comm <- matrix(x[, , dim(x)[3]], dim(x)[1], dim(x)[2], dimnames = dimnames(x)[1:2])
  } else {
    comm <- x
  }
  comm <- check_comm(comm)
  if (!is.null(tree)) check_tree(tree)
  if (!is.null(env) && (!is.numeric(env) || length(env) != nrow(comm))) {
    stop("`env` needs one number per site", call. = FALSE)
  }
  if (!is.null(coords) && nrow(coords) != nrow(comm)) {
    stop("`coords` needs one row per site", call. = FALSE)
  }
  # sites by name when both have names, as in the tests
  if (!is.null(env)) env <- drop(check_sites(as.matrix(env), comm, "`env`"))
  if (!is.null(coords)) coords <- check_sites(as.matrix(coords), comm, "`coords`")
  c(community_stats(comm), phylo_stats(comm, tree, n_null), decay = decay_stat(comm, coords),
    trait_stats(comm, trait, env), trait_k = blomberg_k(trait, tree),
    niche_stats(comm, env, tree), temporal_stats(series),
    incidence_stats(series %||% array(comm, c(dim(comm), 1), c(dimnames(comm), list(NULL))), temporal_pairs, temporal_index,
                    baseline, trajectory),
    if (internal) internal_stats(comm, env, coords))
}

community_stats <- function(comm) {
  present <- comm > 0
  richness <- rowSums(present)
  regional <- colSums(comm)
  regional <- regional[regional > 0]
  occupancy <- colMeans(present)[colSums(present) > 0]
  alpha <- mean(richness)
  gamma <- length(regional)
  c(alpha = alpha, gamma = gamma, beta = if (alpha > 0) gamma / alpha else NA_real_,
    occupancy = if (gamma > 0) mean(occupancy) else NA_real_,
    occupancy_sd = if (gamma > 1) stats::sd(occupancy) else NA_real_,
    abundance = mean(rowSums(comm)),
    evenness = mean_or_na(apply(comm, 1, pielou)), evenness_regional = pielou(regional),
    sad_sd = if (gamma > 1) stats::sd(log(regional)) else NA_real_)
}

pielou <- function(abundance) {
  abundance <- abundance[abundance > 0]
  if (length(abundance) < 2) return(NA_real_)
  p <- abundance / sum(abundance)
  -sum(p * log(p)) / log(length(p))
}

mean_or_na <- function(values) {
  values <- values[is.finite(values)]
  if (length(values)) mean(values) else NA_real_
}

phylo_stats <- function(comm, tree, n_null) {
  if (is.null(tree)) return(c(ses_mpd = NA_real_, ses_mntd = NA_real_))
  matched <- check_phylo_comm(comm, tree, allow_empty = TRUE)
  presence <- (matched$comm > 0) * 1
  distances <- ape::cophenetic.phylo(matched$tree)[colnames(presence), colnames(presence)]
  # only the species present somewhere enter the statistics, so each draw of the null keeps
  # the shuffle of the whole pool, distances[moved, moved], but only its rows and columns
  # for those species
  used <- which(colSums(presence) > 0)
  observed <- presence[, used, drop = FALSE]
  null <- lapply(seq_len(n_null), function(r) {
    moved <- sample.int(ncol(presence))[used]
    shuffled <- distances[moved, moved, drop = FALSE]
    list(mpd = mean_pairwise(observed, shuffled), mntd = mean_nearest(observed, shuffled))
  })
  effect <- function(value, statistic) {
    values <- matrix(vapply(null, `[[`, numeric(nrow(presence)), statistic), nrow(presence))
    centre <- rowMeans(values)
    spread <- apply(values, 1, stats::sd)
    # a null that cannot vary, as in a site with every species of the pool, has no effect
    # size; summed in another order, its values differ only by rounding errors
    spread[which(spread <= sqrt(.Machine$double.eps) * abs(centre))] <- NA
    mean_or_na((value - centre) / spread)
  }
  kept <- distances[used, used, drop = FALSE]
  c(ses_mpd = effect(mean_pairwise(observed, kept), "mpd"),
    ses_mntd = effect(mean_nearest(observed, kept), "mntd"))
}

#' per site, from presences; NA with fewer than two species
#' @noRd
mean_pairwise <- function(presence, distances) {
  richness <- rowSums(presence)
  total <- rowSums((presence %*% distances) * presence)
  ifelse(richness > 1, total / (richness * (richness - 1)), NA_real_)
}

#' every species present in a site with at least one other is a row of a matrix that holds
#' its distances to the other species present and Inf elsewhere, and its nearest is the row
#' minimum; rows are taken in chunks of about `chunk` values
#' @noRd
mean_nearest <- function(presence, distances, chunk = 2e6) {
  diag(distances) <- Inf
  present <- presence > 0
  richness <- rowSums(present)
  out <- stats::setNames(rep(NA_real_, nrow(presence)), rownames(presence))
  pairs <- which(present & richness > 1, arr.ind = TRUE)
  if (nrow(pairs) == 0) return(out)
  nearest <- numeric(nrow(pairs))
  size <- max(1, floor(chunk / ncol(presence)))
  for (start in seq(1, nrow(pairs), by = size)) {
    rows <- start:min(start + size - 1, nrow(pairs))
    masked <- distances[pairs[rows, 2], , drop = FALSE]
    masked[!present[pairs[rows, 1], , drop = FALSE]] <- Inf
    nearest[rows] <- masked[cbind(seq_along(rows), max.col(-masked, ties.method = "first"))]
  }
  sites <- sort(unique(pairs[, 1]))
  out[sites] <- rowsum(nearest, pairs[, 1], reorder = TRUE)[, 1] / richness[sites]
  out
}

decay_stat <- function(comm, coords) {
  if (is.null(coords)) return(NA_real_)
  occupied <- rowSums(comm) > 0
  if (sum(occupied) < 3) return(NA_real_)
  dissimilarity <- bray_curtis(comm[occupied, , drop = FALSE])
  safe_cor(dissimilarity, as.vector(stats::dist(coords[occupied, , drop = FALSE])))
}

#' lower triangle, as in stats::dist()
#' @noRd
bray_curtis <- function(comm) {
  sums <- rowSums(comm)
  full <- as.matrix(stats::dist(comm, method = "manhattan")) / outer(sums, sums, "+")
  full[lower.tri(full)]
}

safe_cor <- function(a, b) {
  usable <- is.finite(a) & is.finite(b)
  if (sum(usable) < 3 || no_variance(a[usable]) || no_variance(b[usable])) return(NA_real_)
  stats::cor(a[usable], b[usable])
}

trait_stats <- function(comm, trait, env) {
  if (is.null(trait)) return(c(trait_env = NA_real_, trait_sd = NA_real_))
  if (!is.numeric(trait) || is.null(names(trait))) {
    stop("`trait` needs one number per species, named by species", call. = FALSE)
  }
  values <- trait[colnames(comm)]
  if (anyNA(values)) stop("`trait` has no value for some species of `x`", call. = FALSE)
  sums <- rowSums(comm)
  regional <- colSums(comm) / sum(comm)
  centre <- sum(regional * values)
  c(trait_env = if (is.null(env)) NA_real_ else {
    safe_cor(drop(comm %*% values)[sums > 0] / sums[sums > 0], env[sums > 0])
  }, trait_sd = if (sum(comm) > 0) sqrt(sum(regional * (values - centre)^2)) else NA_real_)
}

#' Blomberg's K over the species shared by the trait and the tree
#' @noRd
blomberg_k <- function(trait, tree) {
  if (is.null(trait) || is.null(tree)) return(NA_real_)
  shared <- intersect(tree$tip.label, names(trait))
  if (length(shared) < 3) return(NA_real_)
  tree <- ape::keep.tip(tree, shared)
  x <- trait[tree$tip.label]
  if (no_variance(x)) return(NA_real_)
  covariance <- ape::vcv(tree)
  # K is not defined with species at distance 0, whose covariance has no inverse
  inverse <- tryCatch(solve(covariance), error = function(e) NULL)
  if (is.null(inverse)) return(NA_real_)
  n <- length(x)
  centre <- sum(inverse %*% x) / sum(inverse)
  deviation <- x - centre
  observed <- sum(deviation^2) / drop(t(deviation) %*% inverse %*% deviation)
  expected <- (sum(diag(covariance)) - n / sum(inverse)) / (n - 1)
  observed / expected
}

#' Phylogenetic signal of the realised niche positions of the species present
#' @noRd
niche_stats <- function(comm, env, tree) {
  none <- c(niche_k = NA_real_, niche_dist_cor = NA_real_)
  if (is.null(env) || is.null(tree)) return(none)
  totals <- colSums(comm)
  present <- intersect(tree$tip.label, colnames(comm)[totals > 0])
  if (length(present) < 3) return(none)
  position <- drop(env %*% comm[, present, drop = FALSE]) / totals[present]
  distances <- ape::cophenetic.phylo(tree)[present, present]
  lower <- lower.tri(distances)
  c(niche_k = blomberg_k(position, tree),
    niche_dist_cor = safe_cor(distances[lower], abs(outer(position, position, "-"))[lower]))
}

temporal_stats <- function(series) {
  if (is.null(series) || dim(series)[3] < 2) {
    return(c(cv_population = NA_real_, cv_site = NA_real_, cv_regional = NA_real_,
             turnover = NA_real_))
  }
  steps <- dim(series)[3]
  cv <- function(values) {
    means <- rowMeans(values)
    mean_or_na(apply(values, 1, stats::sd)[means > 0] / means[means > 0])
  }
  turnover <- vapply(seq_len(steps - 1), function(t) {
    now <- matrix(series[, , t], dim(series)[1])
    after <- matrix(series[, , t + 1], dim(series)[1])
    rowSums(abs(now - after)) / (rowSums(now) + rowSums(after))
  }, numeric(dim(series)[1]))
  c(cv_population = cv(matrix(series, ncol = steps)), cv_site = cv(apply(series, c(1, 3), sum)),
    cv_regional = cv(apply(series, c(2, 3), sum)), turnover = mean_or_na(turnover))
}

#' The incidence-based temporal statistics of summary_stats(): dissimilarity between pairs
#' of steps, baseline between two observations and trajectories. `series` is an array of
#' sites x species x steps; the result has length zero when nothing is asked for
#' @noRd
incidence_stats <- function(series, pairs = NULL, index = "sorensen", baseline = NULL,
                            trajectory = FALSE) {
  prefix <- c(sorensen = "sor", jaccard = "jac")[[index]]
  out <- numeric()
  among <- if (!is.null(pairs) || trajectory) step_dissimilarity(series, index)
  if (!is.null(pairs)) {
    labels <- dimnames(series)[[3]] %||% seq_len(dim(series)[3])
    pairs <- step_pairs(pairs, labels)
    values <- matrix(among[cbind(rep(seq_len(dim(among)[1]), nrow(pairs)),
                                 rep(pairs[, 1], each = dim(among)[1]),
                                 rep(pairs[, 2], each = dim(among)[1]))], dim(among)[1])
    between <- stats::setNames(apply(values, 2, mean_or_na),
                               paste(rep(prefix, nrow(pairs)), labels[pairs[, 1]],
                                     labels[pairs[, 2]], sep = "_"))
    out <- c(out, between, stats::setNames(if (length(values)) mean(is.na(values)) else NA_real_,
                                           paste0(prefix, "_undefined")))
  }
  if (!is.null(baseline)) {
    within <- paired_dissimilarity(series, baseline_series(baseline, dim(series), dimnames(series)), index)
    out <- c(out, stats::setNames(c(mean_or_na(within), mean(is.na(within))),
                                  paste0(prefix, c("_within", "_within_undefined"))))
  }
  if (trajectory) {
    sites <- trajectory_sites(among)
    out <- c(out, traj_length = mean_or_na(sites[, "length"]), traj_net = mean_or_na(sites[, "net"]),
             traj_directionality = mean_or_na(sites[, "directionality"]),
             traj_undefined = if (dim(among)[2] > 1) mean(is.na(sites[, "length"])) else NA_real_)
  }
  out
}

#' Sorensen or Jaccard dissimilarity from the number of species shared and the sum of the two
#' richnesses; NA where both samples are empty
#' @noRd
incidence_index <- function(shared, total, index) {
  out <- if (index == "sorensen") 1 - 2 * shared / total else 1 - shared / (total - shared)
  out[total == 0] <- NA_real_
  out
}

#' Incidence dissimilarity among the steps of each site: array of sites x steps x steps, with
#' 0 in the diagonal and NA where the site has no species in both steps
#' @noRd
step_dissimilarity <- function(series, index) {
  sites <- dim(series)[1]
  steps <- dim(series)[3]
  present <- array(aperm(series > 0, c(2, 1, 3)) * 1, dim(series)[c(2, 1, 3)])
  shared <- array(0, c(sites, steps, steps))
  for (t in seq_len(steps)) {
    shared[, t, ] <- colSums(array(present[, , t], dim(present)) * present)
  }
  richness <- array(colSums(present), c(sites, steps, steps))
  out <- incidence_index(shared, richness + aperm(richness, c(1, 3, 2)), index)
  out[cbind(rep(seq_len(sites), steps), rep(seq_len(steps), each = sites),
            rep(seq_len(steps), each = sites))] <- 0
  out
}

#' Incidence dissimilarity between two observations of the same sites and steps: matrix of
#' sites x steps, NA where the site has no species in both
#' @noRd
paired_dissimilarity <- function(first, second, index) {
  first <- first > 0
  second <- second > 0
  incidence_index(apply(first & second, c(1, 3), sum),
                  apply(first, c(1, 3), sum) + apply(second, c(1, 3), sum), index)
}

#' The series of a second observation, as an array with the dimensions `dims`, in the
#' order of the dimnames `names` when it has the same names
#' @noRd
baseline_series <- function(baseline, dims, names = NULL) {
  if (inherits(baseline, "mc_data")) baseline <- baseline$series %||% baseline$comm
  if (inherits(baseline, "mc_sim")) baseline <- baseline$history %||% baseline$abundance
  if (is.data.frame(baseline)) baseline <- as.matrix(baseline)
  if (length(dim(baseline)) == 2) {
    baseline <- array(baseline, c(dim(baseline), 1),
                      if (!is.null(dimnames(baseline))) c(dimnames(baseline), list(NULL)))
  }
  if (!(is.numeric(baseline) || is.logical(baseline)) || !identical(dim(baseline), dims) ||
        anyNA(baseline)) {
    stop("`baseline` needs the sites, species and steps of `x` (", paste(dims, collapse = " x "),
         "), without missing values", call. = FALSE)
  }
  at <- lapply(1:3, function(k) same_names_order(dimnames(baseline)[[k]], names[[k]]))
  baseline[at[[1]], at[[2]], at[[3]], drop = FALSE]
}

#' Pairs of steps as a matrix of positions with two columns, from "consecutive", "all" or a
#' matrix of positions or of labels; `name` is the argument named in the errors
#' @noRd
step_pairs <- function(pairs, labels, name = "temporal_pairs") {
  steps <- length(labels)
  if (is.character(pairs) && length(pairs) == 1 && is.null(dim(pairs))) {
    if (!pairs %in% c("consecutive", "all")) {
      stop("`", name, "` must be \"consecutive\", \"all\" or a matrix with two columns",
           call. = FALSE)
    }
    if (steps < 2) return(matrix(integer(), 0, 2))
    if (pairs == "consecutive") return(cbind(seq_len(steps - 1), seq_len(steps)[-1]))
    return(t(utils::combn(steps, 2)))
  }
  if (is.data.frame(pairs)) pairs <- as.matrix(pairs)
  if (!is.matrix(pairs) || ncol(pairs) != 2 || !nrow(pairs) || anyNA(pairs)) {
    stop("`", name, "` must be \"consecutive\", \"all\" or a matrix with two columns",
         call. = FALSE)
  }
  at <- if (is.character(pairs)) match(pairs, as.character(labels)) else pairs
  if (!is.numeric(at) || anyNA(at) || any(at != round(at)) || any(at < 1) || any(at > steps)) {
    stop("`", name, "` has steps that `x` does not have", call. = FALSE)
  }
  at <- matrix(as.integer(at), ncol = 2)
  if (any(at[, 1] == at[, 2])) stop("`", name, "` needs two different steps in each pair",
                                    call. = FALSE)
  if (anyDuplicated(at)) stop("`", name, "` has the same pair twice", call. = FALSE)
  at
}

#' Path length, net change and directionality of each site, from the dissimilarities among
#' its steps (sites x steps x steps). NA for the sites with an undefined dissimilarity
#' @noRd
trajectory_sites <- function(among) {
  sites <- dim(among)[1]
  steps <- dim(among)[2]
  out <- matrix(NA_real_, sites, 3, dimnames = list(NULL, c("length", "net", "directionality")))
  if (steps < 2) return(out)
  flat <- matrix(among, sites)  # d[, t, u] is the column (u - 1) * steps + t
  defined <- !rowSums(is.na(flat))
  out[, "length"] <- rowSums(flat[, seq_len(steps - 1) * (steps + 1), drop = FALSE])
  out[, "net"] <- flat[, (steps - 1) * steps + 1]
  out[, "directionality"] <- site_directionality(flat, steps)
  out[!defined, ] <- NA_real_
  out
}

#' Directionality of each site as trajectoryDirectionality(add = TRUE) of ecotraj defines it,
#' from the matrix of sites x (steps x steps) of trajectory_sites()
#' @noRd
site_directionality <- function(flat, steps) {
  if (steps < 3) return(rep(NA_real_, nrow(flat)))
  triplets <- utils::combn(steps, 3)
  ab <- flat[, (triplets[2, ] - 1) * steps + triplets[1, ], drop = FALSE]
  bc <- flat[, (triplets[3, ] - 1) * steps + triplets[2, ], drop = FALSE]
  ac <- flat[, (triplets[3, ] - 1) * steps + triplets[1, ], drop = FALSE]
  # the smallest constant that restores the triangle inequality, added to the three sides
  short <- pmax(ac - (ab + bc), ab - (bc + ac), bc - (ab + ac), 0)
  first <- ab + short
  second <- bc + short
  cosine <- (first^2 + second^2 - (ac + short)^2) / (2 * first * second)
  straight <- acos(pmin(pmax(cosine, -1), 1)) / pi  # (180 - angle) / 180
  straight[first == 0 | second == 0 | ac + short == 0] <- NA_real_
  weight <- ab + bc
  weight[is.na(straight)] <- NA_real_
  out <- rowSums(weight * straight, na.rm = TRUE) / rowSums(weight, na.rm = TRUE)
  out[!is.finite(out)] <- NA_real_
  out
}
