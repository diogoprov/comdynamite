#' Trophic level of each species
#'
#' **Experimental.** Assigns each species of a food web to a trophic level from the links in
#' `attack` of [trophic_control()]: basal species, which eat no other species, are level 1, and
#' a consumer is one level above the lowest of its prey, so that its level is the length of
#' the shortest food chain from it to a basal species, counted in species. With an array of
#' attack rates (one matrix per site), a link counts if its rate is positive in any site. A
#' consumer that reaches no basal species through its prey, for example one of two consumers
#' that eat only each other, gets `NA`.
#'
#' With \eqn{a_{ij}} the rate at which consumer \eqn{i} attacks prey \eqn{j}, the level of
#' species \eqn{i} is
#' \deqn{TL_i = 1 \quad \textrm{if } a_{ij} = 0 \textrm{ for every } j, \qquad
#'   TL_i = 1 + \min_{j:\, a_{ij} > 0} TL_j \quad \textrm{otherwise,}}
#' solved from the basal species upwards. The result is the same as one plus the shortest
#' path, in links, from the species to any basal species in the directed graph with one edge
#' from each consumer to each of its prey.
#'
#' @section Conventions:
#' Trophic level has competing definitions, which agree in a food chain and differ with
#' omnivory (Williams & Martinez 2004): the shortest chain to a basal species, used here; the
#' prey-averaged level, one plus the mean level of the prey; and the short-weighted level, the
#' mean of the two. The shortest chain is the choice of the package because it gives whole
#' levels, which can group species for [trophic_stats()], and needs no diet proportions. For
#' fractional levels, compute them elsewhere and give them to `levels` of [trophic_stats()].
#' The other conventions follow from this choice:
#' * links are binary and unweighted: a link exists when its attack rate is above 0, whatever
#'   its size, and handling times, efficiencies and abundances are not used;
#' * cannibalism is refused: the diagonal of the attack rates must be 0, as in
#'   [trophic_control()];
#' * a species that neither eats nor is eaten counts as basal (level 1);
#' * the levels describe the links that are possible, not those realised: an extinct prey
#'   still counts for the level of its consumers.
#'
#' @section Limits:
#' * With `trait_attack` in [trophic_control()], the levels come from the base rates in
#'   `attack` alone. The functions of `trait_attack` scale these rates and can bring a rate to
#'   0 as a trait evolves, but they cannot create a link whose base rate is 0, so the levels
#'   are those of the links that the settings allow.
#' * With an array of attack rates, one set of levels is returned for the whole metacommunity,
#'   from the links present in any site; the levels within one site may be higher, or `NA`,
#'   where some links are absent.
#' * [mc_dynamics()] returns a plain list without its settings: give the attack rates or the
#'   `trophic_control` object used, not its result.
#'
#' @param x A `trophic_control` object, an `mc_sim` object simulated with `trophic`, or a
#'   square matrix of attack rates with consumers on rows and prey on columns, or an array of
#'   such matrices (consumers x prey x sites). The rates must be finite numbers, 0 or more,
#'   without missing values and with a diagonal of 0; rows and columns must carry the same
#'   species names in the same order, each name once.
#' @return An integer vector of levels (1 or more, or `NA`), named by species.
#' @references Williams, R. J., & Martinez, N. D. (2004). Limits to trophic levels and omnivory
#'   in complex food webs: Theory and data. *The American Naturalist*, 163, 458--468.
#'   \doi{10.1086/381964}
#' @family simulate metacommunities
#' @examples
#' sp <- c("R1", "R2", "N", "P", "O")
#' a <- matrix(0, 5, 5, dimnames = list(sp, sp))
#' a["N", c("R1", "R2")] <- 0.1
#' a["P", "N"] <- 0.1
#' a["O", c("R1", "P")] <- 0.1 # an omnivore
#' trophic_levels(trophic_control(a))
#' @export
trophic_levels <- function(x) {
  if (inherits(x, "mc_sim")) {
    if (is.null(x$trophic)) stop("`x` was simulated without `trophic`", call. = FALSE)
    x <- x$trophic
  }
  attack <- if (inherits(x, "trophic_control")) x$attack else x
  if (!is.numeric(attack) || !length(dim(attack)) %in% 2:3 ||
      dim(attack)[1] != dim(attack)[2]) {
    stop("`x` must be a `trophic_control` object, an `mc_sim` object with `trophic` or a ",
         "square matrix (or array) of attack rates", call. = FALSE)
  }
  species <- rownames(attack)
  if (is.null(species) || !identical(species, colnames(attack))) {
    stop("the attack rates must name the same species, in the same order, on rows and columns",
         call. = FALSE)
  }
  if (anyDuplicated(species)) {
    stop("the attack rates have repeated species names: ",
         toString(utils::head(unique(species[duplicated(species)]), 3)), call. = FALSE)
  }
  if (anyNA(attack)) stop("the attack rates have missing values", call. = FALSE)
  if (any(!is.finite(attack)) || any(attack < 0)) {
    stop("the attack rates must be finite numbers, 0 or more", call. = FALSE)
  }
  self <- if (length(dim(attack)) == 3) apply(attack, 3, diag) else diag(attack)
  if (any(self > 0)) {
    stop("a species cannot eat itself: the diagonal of the attack rates must be 0",
         call. = FALSE)
  }
  eats <- if (length(dim(attack)) == 3) apply(attack > 0, c(1, 2), any) else attack > 0
  level <- ifelse(rowSums(eats) == 0, 1L, NA_integer_)
  repeat {
    known <- !is.na(level)
    lowest <- apply(eats, 1, function(prey) {
      prey <- prey & known
      if (any(prey)) min(level[prey]) else NA_integer_
    })
    new <- ifelse(is.na(level) & !is.na(lowest), lowest + 1L, level)
    if (identical(new, level)) break
    level <- new
  }
  stats::setNames(as.integer(level), species)
}

#' Statistics of a metacommunity by trophic level
#'
#' **Experimental.** The community and temporal statistics of [summary_stats()], computed
#' separately for the species of each trophic level, so that diversity and its variation in
#' space and time can be compared among levels of a food web, as in the multitrophic
#' metacommunity framework of Guzman et al. (2019). For each level, `species` is the number of
#' species assigned to it and `persisting` the share of them with individuals at the end (in
#' `abundance`, or in the last step of an array). The other columns have the meanings given in
#' [summary_stats()]: `alpha`, `gamma`, `beta`, `occupancy`, `occupancy_sd`, `abundance`,
#' `evenness`, `evenness_regional` and `sad_sd`, and, with two or more steps, `cv_population`,
#' `cv_site`, `cv_regional` and `turnover`. A level without individuals has `alpha` and
#' `gamma` 0 and `NA` for the statistics that need individuals.
#'
#' The function only splits the species: for the species \eqn{S_g} of level \eqn{g}, each
#' statistic is the one [summary_stats()] gives for the columns \eqn{S_g} of `x`, and
#' `persisting` is the share of \eqn{S_g} whose abundance summed over the sites is above 0.
#'
#' @section Conventions:
#' * The levels are those of [trophic_levels()] unless given: the shortest chain to a basal
#'   species, from binary links. This is one of several definitions (see the Conventions of
#'   [trophic_levels()]); prey-averaged or other fractional levels can be given in `levels`,
#'   and then each distinct value is one group, so round or bin them first.
#' * `persisting` is judged on the last step alone (`abundance` of an `mc_sim` or `mc_data`,
#'   the last step of an array): a species that went extinct and recolonised counts as
#'   persisting, and one absent at the last step does not, whatever its history.
#' * `species` counts the species assigned to the level, extinct ones included, so that
#'   `persisting` has the same denominator in every run of the same food web.
#' * Species whose level is `NA` (consumers that reach no basal species, or species the user
#'   leaves without a level) are left out of every row instead of forming a group.
#'
#' @section Limits:
#' * From an `mc_sim` simulated with `trait_attack`, or with attack rates per site, the
#'   default levels are those of the base rates, with a link counted if present in any site
#'   (see the Limits of [trophic_levels()]).
#' * [mc_dynamics()] returns a plain list without species names or settings, which is
#'   refused: give its `history` (or `abundance`) with the species named, and `levels`.
#' * The result of [food_web_dynamics()] is refused by design: that model has one site and
#'   one population per level, so there is no diversity within a level to summarise; its
#'   abundances by level are already the columns `R`, `N` and `P`.
#' * The individual-based engine is not covered: give the abundances of
#'   [simulate_individuals()] as a matrix or array, with `levels`.
#'
#' @param x An `mc_sim` object, an `mc_data` object (its `comm` and, if present, `series`), a
#'   matrix or data frame with one row per site and one column per species, or an array of
#'   sites x species x steps. The columns must be named by species, and the abundances must
#'   be numbers, 0 or more, without missing or infinite values. From an `mc_sim`, the
#'   statistics that are not temporal come from `abundance` and the temporal ones from
#'   `history`.
#' @param levels The trophic level of each species: a numeric or character vector (finite
#'   numbers or labels) with unique species names, holding at least every species of `x`, or
#'   a `trophic_control` object, from which [trophic_levels()] takes them. For an `mc_sim`
#'   simulated with `trophic`, the levels of its settings by default; otherwise required.
#'   Species without a level (`NA`) are left out, and it is an error if no species of `x` has
#'   a level.
#' @return A data frame with one row per level, in increasing order: `level`, `species`,
#'   `persisting` and the statistics above.
#' @references Guzman, L. M., Germain, R. M., Forbes, C., Straus, S., O'Connor, M. I., Gravel,
#'   D., Srivastava, D. S., & Thompson, P. L. (2019). Towards a multi-trophic extension of
#'   metacommunity ecology. *Ecology Letters*, 22, 19--33. \doi{10.1111/ele.13162}
#' @family simulate metacommunities
#' @examples
#' set.seed(1)
#' sp <- c("R1", "R2", "R3", "C")
#' traits <- data.frame(optimum = c(30, 50, 70, 50), sigma = 20, r_max = c(3, 3, 3, 1),
#'                      row.names = sp)
#' a <- matrix(0, 4, 4, dimnames = list(sp, sp))
#' a["C", c("R1", "R2", "R3")] <- 0.05
#' sim <- simulate_metacommunity(landscape_grid(4), traits, diag(0.05, 4), n_steps = 100,
#'                               dispersal = c(0.05, 0.05, 0.05, 0.2),
#'                               trophic = trophic_control(a, efficiency = 0.5,
#'                                                         mortality = 0.5),
#'                               record_steps = seq(60, 100, by = 10))
#' trophic_stats(sim)
#' @export
trophic_stats <- function(x, levels = NULL) {
  series <- NULL
  if (inherits(x, "food_web")) {
    stop("`x` is the result of food_web_dynamics(), which has one site and one population per ",
         "level: there is no diversity within a level to summarise", call. = FALSE)
  }
  if (inherits(x, "mc_data")) {
    comm <- x$comm
    series <- x$series
  } else if (inherits(x, "mc_sim")) {
    if (is.null(levels) && !is.null(x$trophic)) levels <- x$trophic
    comm <- x$abundance
    series <- x$history
  } else if (length(dim(x)) == 3) {
    series <- x
    comm <- x[, , dim(x)[3]]
    if (is.null(dim(comm))) comm <- matrix(comm, dim(x)[1], dimnames = dimnames(x)[1:2])
  } else if (is.list(x) && !is.data.frame(x)) {
    stop("`x` must be an `mc_sim` or `mc_data` object, a matrix or an array; from the list of ",
         "mc_dynamics(), give `history` or `abundance` with the species named, and `levels`",
         call. = FALSE)
  } else {
    comm <- x
  }
  if (is.null(levels)) {
    stop("`levels` is needed unless `x` was simulated with `trophic`", call. = FALSE)
  }
  if (inherits(levels, "trophic_control")) levels <- trophic_levels(levels)
  if (is.logical(levels) && all(is.na(levels))) storage.mode(levels) <- "integer"
  if (!is.null(dim(levels)) || !(is.numeric(levels) || is.character(levels)) ||
      any(is.infinite(levels)) || any(is.nan(levels))) {
    stop("`levels` must be a `trophic_control` object or a vector of finite numbers or of ",
         "labels (character), named by species", call. = FALSE)
  }
  comm <- check_comm(comm)
  species <- colnames(comm)
  if (is.null(species) || is.null(names(levels))) {
    stop("`x` and `levels` must name the species", call. = FALSE)
  }
  if (anyDuplicated(species) || anyDuplicated(names(levels))) {
    stop("`x` and `levels` must name each species once", call. = FALSE)
  }
  if (!all(species %in% names(levels))) {
    stop("`levels` lacks species of `x`: ",
         paste(utils::head(setdiff(species, names(levels)), 3), collapse = ", "), call. = FALSE)
  }
  levels <- levels[species]
  if (!is.null(series) && !identical(dimnames(series)[[2]], species)) {
    if (is.null(dimnames(series)[[2]]) && dim(series)[2] == length(species)) {
      dimnames(series)[[2]] <- species
    } else {
      stop("the steps of `x` must have the species of its abundances", call. = FALSE)
    }
  }
  if (!is.null(series) && (!is.numeric(series) || anyNA(series) || any(is.infinite(series)) ||
                           any(series < 0))) {
    stop("the steps of `x` must hold numbers, 0 or more, without missing or infinite values",
         call. = FALSE)
  }
  if (all(is.na(levels))) stop("no species of `x` has a trophic level", call. = FALSE)
  groups <- sort(unique(levels[!is.na(levels)]))
  rows <- lapply(groups, function(g) {
    members <- species[!is.na(levels) & levels == g]
    sub <- comm[, members, drop = FALSE]
    temporal <- temporal_stats(if (is.null(series)) NULL else series[, members, , drop = FALSE])
    data.frame(level = g, species = length(members),
               persisting = mean(colSums(sub) > 0),
               t(community_stats(sub)), t(temporal), row.names = NULL)
  })
  do.call(rbind, rows)
}
