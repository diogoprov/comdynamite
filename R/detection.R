#' Imperfect detection of a community
#'
#' Turns the true abundances of a simulation into what a survey would record. Each individual
#' is detected in each of `visits` visits with probability `detection`, independently, so the
#' count of a species at a site in a visit is binomial and a species with more individuals is
#' more likely to be found, as in the models of Royle & Nichols (2003) and Royle (2004). The
#' record keeps the largest count over visits, or only whether the species was detected. The
#' same applies to every step of `series`, with new visits at each step. Use it inside
#' `simulate` in [abc_table()], with `detection` drawn from a prior, so that the reference table
#' carries the same observation error as the data.
#'
#' With per-individual detection alone, a population of tens of individuals is found in almost
#' every visit. Many taxa surveyed by calling or activity, such as anurans, are missed mostly
#' because the species is not active on a given night. `availability` adds that step: in each
#' visit, each species present in a site is available with probability `availability`,
#' independently among sites, species and visits, and only then are its individuals detected,
#' as in models that separate availability from detection (e.g. Chandler et al. 2011). With
#' \eqn{N}{N} individuals, detection \eqn{p}{p}, availability \eqn{a}{a} and \eqn{V}{V} visits,
#' a species is recorded with probability
#' \eqn{1 - (1 - a (1 - (1 - p)^N))^V}{1 - (1 - a (1 - (1 - p)^N))^V}. With `availability = 1`,
#' the default, no random number is drawn for it, and results are as before for a seed.
#'
#' `step_availability` is availability shared by all the visits of a step, such as a population
#' that does not breed at a pond in a season (temporary emigration in robust-design occupancy
#' models, e.g. Kendall et al. 1997). In each surveyed step, each species of each site is
#' available with probability \eqn{\phi}{phi} = `step_availability`, once for all the visits,
#' independently among sites, species and steps, and recorded as 0 when it is not. A species is
#' then recorded in a step with probability
#' \eqn{\phi [1 - (1 - a (1 - (1 - p)^N))^V]}{phi [1 - (1 - a (1 - (1 - p)^N))^V]}. These
#' absences are reversible and observational: the true abundances are not changed, so they do
#' not feed back into the dynamics, unlike the extinctions of a simulation. With
#' `step_availability = 1`, the default, no random number is drawn for it.
#'
#' With a vector or a matrix of `visits`, visits are drawn for all sites up to the largest
#' number of the step, and those beyond the number of a site are dropped, so the same number
#' everywhere gives the run of one whole number.
#'
#' With `record = "visits"`, `comm` and `series` are the largest counts, as with `"counts"`
#' and the same for a seed, and the counts of each visit are kept as well, for statistics
#' that need them, such as the fraction of visits in which a species recorded at a site was
#' detected. `step_availability` is still drawn once per site, species and step and shared by
#' all the visits of the step, which repeated calls with `visits = 1` would not do.
#'
#' @param x An `mc_sim` object or an [mc_data()] object with true abundances.
#' @param detection Probability that an individual is detected in a visit, between 0 and 1:
#'   one number, or one per species, named by species.
#' @param visits Number of visits to each site, 1 or more: one whole number for every site and
#'   step; a vector with one value per recorded step (the third dimension of `series`), for
#'   surveys of unequal effort; or a matrix of sites x recorded steps. Sites and steps
#'   are matched by name when both have names. `comm`, the community at
#'   the end, is surveyed with the visits of the last recorded step. A site that was not
#'   surveyed at a step is not a site where nothing was found: set its record to `NA`
#'   afterwards rather than giving it 0 visits.
#' @param availability Probability that a species present in a site is available (for
#'   example calling or active) in a visit, between 0 and 1: one number, or one per species,
#'   named by species. 1, the default, for always available.
#' @param step_availability Probability that a species present in a site is available in a
#'   step, for all its visits, between 0 and 1: one number, one per species named by species,
#'   or a matrix of sites x species (columns named by species, or in their order). 1, the
#'   default, for always available.
#' @param record `"counts"` for the largest count over visits, `"presence"` for detected at
#'   least once (1) or not (0), or `"visits"` for the largest count and, in addition, the
#'   count of each visit.
#' @return An [mc_data()] object with the recorded `comm` and `series`, and the attribute
#'   `detection`, a list with `detection`, `visits`, `record`, `availability` and
#'   `step_availability`. With `record = "visits"`, it also has `comm_visits`, an array of
#'   sites x species x visits, and, when there is a `series`, `series_visits`, an array of
#'   sites x species x recorded steps x visits, with as many visits as the largest number in
#'   `visits` and `NA` for the visits beyond the number of a site at a step. Subsetting with
#'   `[` keeps them.
#' @references
#' Royle, J. A., & Nichols, J. D. (2003). Estimating abundance from repeated presence–absence
#' data or point counts. *Ecology*, 84, 777–790. \doi{10.1890/0012-9658(2003)084[0777:EAFRPA]2.0.CO;2}
#'
#' Chandler, R. B., Royle, J. A., & King, D. I. (2011). Inference about density and temporary
#' emigration in unmarked populations. *Ecology*, 92, 1429–1435. \doi{10.1890/10-2433.1}
#'
#' Kendall, W. L., Nichols, J. D., & Hines, J. E. (1997). Estimating temporary emigration using
#' capture–recapture data with Pollock's robust design. *Ecology*, 78, 563–578.
#' \doi{10.1890/0012-9658(1997)078[0563:ETEUCR]2.0.CO;2}
#'
#' Royle, J. A. (2004). N-mixture models for estimating population size from spatially
#' replicated counts. *Biometrics*, 60, 108–115. \doi{10.1111/j.0006-341X.2004.00142.x}
#' @family inference
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' tree <- treeshapesim::sim_tree_shape(8)
#' sim <- simulate_metacommunity(landscape_grid(side = 4), species_traits(tree, 0.5),
#'                               competition_matrix(tree, "none"), dispersal = 0.05,
#'                               n_steps = 40)
#' seen <- observe_detection(sim, detection = 0.1, visits = 3)
#' c(true = sum(sim$abundance > 0), recorded = sum(seen$comm > 0))
#' # the fraction of visits with a detection, where the species was recorded
#' seen <- observe_detection(sim, detection = 0.1, visits = 3, record = "visits")
#' found <- apply(seen$comm_visits > 0, 1:2, mean)
#' mean(found[seen$comm > 0])
#' @export
observe_detection <- function(x, detection, visits = 3,
                              record = c("counts", "presence", "visits"),
                              availability = 1, step_availability = 1) {
  record <- match.arg(record)
  check_probabilities(detection, "detection")
  check_probabilities(availability, "availability")
  data <- if (inherits(x, "mc_data")) x else as_mc_data(x)
  effort <- detection_visits(visits, data)
  detection <- detection_by_species(detection, colnames(data$comm))
  availability <- detection_by_species(availability, colnames(data$comm), "availability")
  step_availability <- step_availability_matrix(step_availability, data$comm)
  if (any(data$comm != round(data$comm) | data$comm < 0)) {
    stop("Detection needs abundances as counts of individuals.", call. = FALSE)
  }
  keep <- record == "visits"
  survey <- detection_survey(data$comm, detection, effort[, ncol(effort)], record,
                             availability, step_availability, keep_visits = keep)
  data$comm <- if (keep) survey$best else survey
  if (keep) {
    n_visits <- max(effort)
    data$comm_visits <- visit_array(survey$visits, n_visits, dimnames(data$comm))
  }
  if (!is.null(data$series)) {
    dims <- dim(data$series)
    if (keep) {
      data$series_visits <- array(NA_real_, c(dims, n_visits),
                                  dimnames = c(dimnames(data$series), list(NULL)))
    }
    for (t in seq_len(dims[3])) {
      # kept as a matrix, so that one site or one species is not dropped to a vector
      step <- matrix(data$series[, , t], dims[1], dims[2],
                     dimnames = dimnames(data$series)[1:2])
      survey <- detection_survey(step, detection, effort[, t], record, availability,
                                 step_availability, keep_visits = keep)
      if (keep) {
        data$series[, , t] <- survey$best
        data$series_visits[, , t, ] <- visit_array(survey$visits, n_visits)
      } else {
        data$series[, , t] <- survey
      }
    }
  }
  attr(data, "detection") <- list(detection = detection, visits = visits, record = record,
                                  availability = availability,
                                  step_availability = step_availability)
  data
}

#' the counts of each visit from [detection_survey()] as an array of sites x species x
#' `n_visits`, `NA` for the visits that were not drawn because no site of the step had that many
#' @noRd
visit_array <- function(visits, n_visits, dimnames = NULL) {
  out <- array(NA_real_, c(nrow(visits[[1]]), ncol(visits[[1]]), n_visits),
               dimnames = if (!is.null(dimnames)) c(dimnames, list(NULL)))
  for (v in seq_along(visits)) out[, , v] <- visits[[v]]
  out
}

#' the visits of each site (rows) at each recorded step (columns) from `visits`: one number, one
#' per step of `series` or a matrix of sites x steps; without `series`, one column
#' @noRd
detection_visits <- function(visits, data) {
  n_sites <- nrow(data$comm)
  n_steps <- if (is.null(data$series)) 1L else dim(data$series)[3]
  whole <- is.numeric(visits) && length(visits) > 0 && !anyNA(visits) &&
    all(is.finite(visits)) && all(visits == round(visits)) && all(visits >= 1)
  if (!whole) stop("`visits` must hold whole numbers, 1 or more", call. = FALSE)
  if (is.matrix(visits)) {
    if (!identical(dim(visits), c(n_sites, n_steps))) {
      stop("A matrix of `visits` needs one row per site and one column per recorded step (",
           n_sites, " x ", n_steps, ")", call. = FALSE)
    }
    rows <- site_order(rownames(visits), rownames(data$comm), "`visits`", "the community")
    return(visits[rows, step_order(colnames(visits), data$series), drop = FALSE])
  }
  if (length(visits) == 1) return(matrix(visits, n_sites, n_steps))
  if (is.null(data$series) || length(visits) != n_steps) {
    stop("A vector of `visits` needs one value per recorded step of `series`", call. = FALSE)
  }
  matrix(visits[step_order(names(visits), data$series)], n_sites, n_steps, byrow = TRUE)
}

#' the positions in `names` of the recorded steps of `series`: by name when the names are those of
#' the steps, in the order given otherwise
#' @noRd
step_order <- function(names, series) {
  steps <- dimnames(series)[[3]]
  if (!is.null(names) && !is.null(steps) && !anyDuplicated(names) && setequal(names, steps)) {
    return(match(steps, names))
  }
  seq_len(if (is.null(series)) 1L else dim(series)[3])
}

#' `step_availability` as a matrix of sites x species like `comm`: one number, one per species
#' named by species, or a matrix of sites x species, its columns matched by name when named
#' @noRd
step_availability_matrix <- function(step_availability, comm) {
  check_probabilities(step_availability, "step_availability")
  species <- colnames(comm)
  if (!is.matrix(step_availability)) {
    by_species <- detection_by_species(step_availability, species, "step_availability")
    return(matrix(by_species, nrow(comm), ncol(comm), byrow = TRUE, dimnames = dimnames(comm)))
  }
  if (!identical(dim(step_availability), dim(comm))) {
    stop("A matrix of `step_availability` needs one row per site and one column per species (",
         nrow(comm), " x ", ncol(comm), ")", call. = FALSE)
  }
  if (!is.null(colnames(step_availability))) {
    if (!setequal(colnames(step_availability), species)) {
      stop("The columns of `step_availability` must be named by the species", call. = FALSE)
    }
    step_availability <- step_availability[, species, drop = FALSE]
  }
  dimnames(step_availability) <- dimnames(comm)
  step_availability
}

#' stops unless `value` holds probabilities between 0 and 1
#' @noRd
check_probabilities <- function(value, name) {
  bad <- !is.numeric(value) || length(value) == 0
  if (bad || anyNA(value) || any(value < 0 | value > 1)) {
    stop("`", name, "` must hold probabilities between 0 and 1", call. = FALSE)
  }
}

#' detection probabilities in the order of `species`: one value for all, or one per species
#' matched by name; returns a named vector
#' @noRd
detection_by_species <- function(detection, species, name = "detection") {
  if (length(detection) == 1 && is.null(names(detection))) {
    return(stats::setNames(rep(detection, length(species)), species))
  }
  if (is.null(names(detection)) || !all(species %in% names(detection))) {
    stop("`", name, "` needs one value per species, named by species.", call. = FALSE)
  }
  detection[species]
}

#' the largest count over `visits` binomial surveys of `abundance` (sites x species), or the
#' presences with `record = "presence"`; `visits` has one value per site, and the visits of
#' all sites are drawn up to the largest, those beyond the number of a site being dropped; in
#' each visit a species is available in a site with probability `availability` (by species),
#' and counted 0 otherwise; before the visits, each species of each site is available in the
#' step with probability `step_availability` (sites x species), and counted 0 in every visit
#' otherwise; returns a matrix like `abundance`, or with `keep_visits`, a list with `best`,
#' that matrix with the largest counts, and `visits`, a list with the matrix of counts of each
#' visit, `NA` in the sites with fewer visits
#' @noRd
detection_survey <- function(abundance, detection, visits, record, availability,
                             step_availability = 1, keep_visits = FALSE) {
  # one draw for all the visits of the step, and none when every species is always available,
  # so that the run is that of the code before the option
  phi <- as.vector(step_availability)
  if (any(phi < 1)) abundance[stats::runif(length(abundance)) >= phi] <- 0
  p <- matrix(detection, nrow(abundance), ncol(abundance), byrow = TRUE)
  a <- as.vector(matrix(availability, nrow(abundance), ncol(abundance), byrow = TRUE))
  # with every species always available, no random number is drawn for availability, so
  # that the run is that of the code before the option
  partial <- any(a < 1)
  best <- matrix(0, nrow(abundance), ncol(abundance), dimnames = dimnames(abundance))
  kept <- vector("list", if (keep_visits) max(visits) else 0)
  for (v in seq_len(max(visits))) {
    counts <- stats::rbinom(length(abundance), as.vector(abundance), as.vector(p))
    if (partial) counts[stats::runif(length(abundance)) >= a] <- 0
    counts <- matrix(counts, nrow(abundance))
    if (keep_visits) {
      kept[[v]] <- counts
      kept[[v]][visits < v, ] <- NA
    }
    counts[visits < v, ] <- 0
    best <- pmax(best, counts)
  }
  if (record == "presence") best <- (best > 0) * 1
  if (keep_visits) return(list(best = best, visits = kept))
  best
}
