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
#' The shortest chain gives whole levels, which can group species for [trophic_stats()]. With
#' omnivory, other definitions place a consumer between levels (for example, one plus the
#' mean level of its prey); give such levels directly to [trophic_stats()] if needed.
#'
#' @param x A `trophic_control` object, an `mc_sim` object simulated with `trophic`, or a matrix
#'   (or array) of attack rates with consumers on rows and prey on columns, named by species.
#' @return An integer vector of levels, named by species.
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
  if (anyNA(attack)) stop("the attack rates have missing values", call. = FALSE)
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
#' @param x An `mc_sim` object, a matrix with one row per site and one column per species, or
#'   an array of sites x species x steps. From an `mc_sim`, the statistics that are not
#'   temporal come from `abundance` and the temporal ones from `history`.
#' @param levels The trophic level of each species: a vector named by species (numbers or
#'   labels), or a `trophic_control` object, from which [trophic_levels()] takes them. For an
#'   `mc_sim` simulated with `trophic`, the levels of its settings by default. Species without
#'   a level (`NA`) are left out.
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
  if (inherits(x, "mc_sim")) {
    if (is.null(levels) && !is.null(x$trophic)) levels <- x$trophic
    comm <- x$abundance
    series <- x$history
  } else if (length(dim(x)) == 3) {
    series <- x
    comm <- x[, , dim(x)[3]]
    if (is.null(dim(comm))) comm <- matrix(comm, dim(x)[1], dimnames = dimnames(x)[1:2])
  } else {
    comm <- x
  }
  if (is.null(levels)) {
    stop("`levels` is needed unless `x` was simulated with `trophic`", call. = FALSE)
  }
  if (inherits(levels, "trophic_control")) levels <- trophic_levels(levels)
  comm <- check_comm(comm)
  species <- colnames(comm)
  if (is.null(species) || is.null(names(levels))) {
    stop("`x` and `levels` must name the species", call. = FALSE)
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
