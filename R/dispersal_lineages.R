#' Clonal lineages that differ in dispersal propensity
#'
#' @description
#' **Experimental.** Splits each species into clonal lineages that differ only in the
#' fraction of individuals that emigrate at each step, as in the model of the evolution of
#' dispersal of McPeek et al. (2024). There is no mutation: the propensity of a species
#' evolves by the change in the frequencies of its lineages. The inputs of the engine are
#' expanded into blocks, so that the lineages of a species have the same growth rates,
#' compete with and eat the same species at the same rates, and so share the per capita
#' growth rate of the species in each site. The result goes to [mc_dynamics()] (`r`, `alpha`,
#' `dispersal`, `species`, `initial`) and [trophic_control()] (`attack`, `handling`,
#' `efficiency`, `mortality`, `interference`), with `dispersal_rule` for passive dispersal or
#' habitat selection; `summary()` gives the frequencies of the propensities in the
#' abundances of a run.
#'
#' @param species Names of the species, without repeats.
#' @param propensity Dispersal propensities of the lineages, between 0 and 1 and without
#'   repeats: a vector for the same lineages in every species, or a list named by species
#'   with one vector for each.
#' @param alpha Optional competition matrix (species x species), named by species or in the
#'   order of `species`.
#' @param attack Optional attack rates, as in [trophic_control()]: a matrix (species x
#'   species) or an array with one matrix per site.
#' @param handling,efficiency Optional matrices like `attack`; single values are returned as
#'   they are.
#' @param mortality,interference Optional rates with one value per species, or, for
#'   `mortality`, a matrix of sites x species; single values are returned as they are.
#' @param r Optional matrix (sites x species) of growth rates.
#' @param initial Optional matrix (sites x species) of abundances at the start, divided
#'   equally among the lineages of each species.
#' @param traits Optional data frame with one row per species, named by species or in the
#'   order of `species`.
#' @return A list of class `dispersal_lineages` with `lineages` (a data frame with the
#'   `lineage`, its `species` and its `propensity`), `species` (the names of the lineages,
#'   the species of the engine), `dispersal` (their propensities) and each of the other
#'   arguments given, expanded to the lineages.
#' @references McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The evolution of
#'   passive dispersal versus habitat selection have differing emergent consequences in
#'   metacommunities. *Philosophical Transactions of the Royal Society B*, 379, 20230126.
#'   \doi{10.1098/rstb.2023.0126}
#' @family simulate metacommunities
#' @examples
#' # a resource and its consumer in four patches, two of them poor for the resource; each
#' # species has three lineages, and dispersers settle only where their fitness is higher
#' sp <- c("R", "N")
#' a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
#' alpha <- matrix(c(0.2, 0, 0, 0), 2, dimnames = list(sp, sp))
#' r <- cbind(R = exp(c(2, 2, 1, 1)), N = 1)
#' lin <- dispersal_lineages(sp, c(0, 0.1, 0.5), alpha = alpha, attack = a, r = r,
#'                           initial = matrix(3, 4, 2, dimnames = list(NULL, sp)))
#' troph <- trophic_control(lin$attack, efficiency = 0.1, mortality = 0.2, basal = "ricker",
#'                          deterministic = TRUE, threshold = 0)
#' out <- mc_dynamics(lin$r, lin$alpha, dispersal = lin$dispersal, n_steps = 500,
#'                    seed_steps = numeric(0), initial = lin$initial, species = lin$species,
#'                    trophic = troph, dispersal_rule = "habitat_selection",
#'                    disperser_survival = 0.9)
#' summary(lin, out, groups = c("rich", "rich", "poor", "poor"))$mean
#' @export
dispersal_lineages <- function(species, propensity = seq(0, 1, 0.05), alpha = NULL,
                               attack = NULL, handling = NULL, efficiency = NULL,
                               mortality = NULL, interference = NULL, r = NULL,
                               initial = NULL, traits = NULL) {
  cite_method("dispersal_lineages")
  if (!is.character(species) || !length(species) || anyNA(species) ||
        anyDuplicated(species)) {
    stop("`species` must hold the names of the species, without repeats", call. = FALSE)
  }
  prop <- lineage_propensities(propensity, species)
  idx <- rep(seq_along(species), lengths(prop))
  p <- unlist(prop, use.names = FALSE)
  lin <- paste0(species[idx], "_d", vapply(p, format, character(1), digits = 10))
  out <- list(lineages = data.frame(lineage = lin, species = species[idx], propensity = p),
              species = lin, dispersal = stats::setNames(p, lin))
  out$alpha <- lineage_square(alpha, "alpha", species, idx, lin)
  out$attack <- lineage_square(attack, "attack", species, idx, lin)
  out$handling <- lineage_square(handling, "handling", species, idx, lin)
  out$efficiency <- lineage_square(efficiency, "efficiency", species, idx, lin)
  out$mortality <- lineage_columns(mortality, "mortality", species, idx, lin)
  out$interference <- lineage_columns(interference, "interference", species, idx, lin)
  out$r <- lineage_columns(r, "r", species, idx, lin)
  if (!is.null(initial)) {
    if (!is.matrix(initial)) stop("`initial` must be a matrix of sites x species", call. = FALSE)
    out$initial <- sweep(lineage_columns(initial, "initial", species, idx, lin), 2,
                         lengths(prop)[idx], "/")
  }
  if (!is.null(traits)) {
    if (!is.data.frame(traits) || nrow(traits) != length(species)) {
      stop("`traits` must be a data frame with one row per species", call. = FALSE)
    }
    named <- all(species %in% rownames(traits))
    out$traits <- traits[if (named) species[idx] else idx, , drop = FALSE]
    rownames(out$traits) <- lin
  }
  structure(out, class = "dispersal_lineages")
}

#' the propensities of the lineages of each species, as a list named by species
#' @noRd
lineage_propensities <- function(propensity, species) {
  if (is.list(propensity)) {
    if (!setequal(names(propensity), species) || length(propensity) != length(species)) {
      stop("a list `propensity` must be named by the species, each one once", call. = FALSE)
    }
    propensity <- propensity[species]
  } else {
    propensity <- stats::setNames(rep(list(propensity), length(species)), species)
  }
  for (x in propensity) {
    if (!is.numeric(x) || !length(x) || anyNA(x) || any(x < 0 | x > 1) || anyDuplicated(x)) {
      stop("`propensity` must hold probabilities between 0 and 1, without repeats",
           call. = FALSE)
    }
  }
  propensity
}

#' a square matrix of species x species (or an array with one per site) expanded to the
#' lineages; a single value or NULL as it is
#' @noRd
lineage_square <- function(x, name, species, idx, lin) {
  if (is.null(x) || (is.null(dim(x)) && length(x) == 1)) return(x)
  d <- dim(x)
  k <- length(species)
  if (!is.numeric(x) || !length(d) %in% 2:3 || d[1] != k || d[2] != k) {
    stop("`", name, "` must be a numeric matrix with one row and one column per species",
         call. = FALSE)
  }
  o <- lineage_order(rownames(x), name, species)
  if (!identical(o, lineage_order(colnames(x), name, species))) {
    stop("`", name, "` must have the same species on rows and columns", call. = FALSE)
  }
  if (length(d) == 3) {
    x <- x[o[idx], o[idx], , drop = FALSE]
    dimnames(x)[1:2] <- list(lin, lin)
  } else {
    x <- x[o[idx], o[idx], drop = FALSE]
    dimnames(x) <- list(lin, lin)
  }
  x
}

#' one value per species (a vector, or the columns of a matrix of sites x species) expanded
#' to the lineages; a single value or NULL as it is
#' @noRd
lineage_columns <- function(x, name, species, idx, lin) {
  if (is.null(x) || (is.null(dim(x)) && length(x) == 1)) return(x)
  if (!is.numeric(x) || (if (is.matrix(x)) ncol(x) else length(x)) != length(species)) {
    stop("`", name, "` must hold one value, or one column, per species", call. = FALSE)
  }
  if (is.matrix(x)) {
    x <- x[, lineage_order(colnames(x), name, species)[idx], drop = FALSE]
    colnames(x) <- lin
    return(x)
  }
  stats::setNames(x[lineage_order(names(x), name, species)[idx]], lin)
}

#' the positions of `species` in the names `nm` of an argument, or their order without names
#' @noRd
lineage_order <- function(nm, name, species) {
  if (is.null(nm)) return(seq_along(species))
  if (!setequal(nm, species)) {
    stop("the names of `", name, "` must be those of `species`", call. = FALSE)
  }
  match(species, nm)
}

#' @export
print.dispersal_lineages <- function(x, ...) {
  count <- table(factor(x$lineages$species, unique(x$lineages$species)))
  cat("Dispersal lineages (experimental):", nrow(x$lineages), "lineages of", length(count),
      "species\n")
  for (sp in names(count)) {
    p <- x$lineages$propensity[x$lineages$species == sp]
    cat(" ", sp, ":", count[[sp]], "lineages, propensity from", min(p), "to", max(p), "\n")
  }
  invisible(x)
}

#' Frequencies of the dispersal propensities of each species
#'
#' @param object Lineages from [dispersal_lineages()].
#' @param abundance Abundances of the lineages (sites x lineages, named by lineage or in
#'   their order), or the result of [mc_dynamics()] or [simulate_metacommunity()] run with
#'   them.
#' @param groups Optional group of each site (for example the type of patch), one value per
#'   site; the summary is given for all the sites (`"all"`) and for each group.
#' @param ... Not used.
#' @return A list with two data frames. `frequency` has, for each `species`, `group` of sites
#'   and `propensity`, the summed `abundance` of the lineage and its `frequency` in the
#'   species (`NA` where the species is absent). `mean` has, for each `species` and `group`,
#'   the `abundance` of the species and the mean and variance of the propensity among its
#'   individuals (`mean_propensity`, `var_propensity`).
#' @examples
#' lin <- dispersal_lineages(c("a", "b"), c(0, 0.5, 1))
#' n <- matrix(1:12, 2, 6, dimnames = list(NULL, lin$species))
#' summary(lin, n, groups = c("good", "bad"))
#' @export
summary.dispersal_lineages <- function(object, abundance, groups = NULL, ...) {
  if (is.list(abundance) && !is.null(abundance$abundance)) abundance <- abundance$abundance
  lin <- object$lineages
  if (!is.matrix(abundance) || !is.numeric(abundance) || anyNA(abundance) ||
        ncol(abundance) != nrow(lin)) {
    stop("`abundance` must be a matrix of sites x lineages without NA, or a run with one",
         call. = FALSE)
  }
  abundance <- abundance[, lineage_order(colnames(abundance), "abundance", lin$lineage),
                         drop = FALSE]
  sets <- list(all = seq_len(nrow(abundance)))
  if (!is.null(groups)) {
    if (length(groups) != nrow(abundance) || anyNA(groups)) {
      stop("`groups` must hold one group per site, without NA", call. = FALSE)
    }
    sets <- c(sets, split(seq_along(groups), as.character(groups)))
  }
  freq <- do.call(rbind, lapply(names(sets), function(g) {
    total <- unname(colSums(abundance[sets[[g]], , drop = FALSE]))
    whole <- stats::ave(total, lin$species, FUN = sum)
    data.frame(species = lin$species, group = g, propensity = lin$propensity,
               abundance = total, frequency = ifelse(whole > 0, total / whole, NA_real_))
  }))
  cells <- unique(freq[c("species", "group")])
  stat <- vapply(seq_len(nrow(cells)), function(i) {
    x <- freq[freq$species == cells$species[i] & freq$group == cells$group[i], ]
    mu <- sum(x$frequency * x$propensity)
    c(sum(x$abundance), mu, sum(x$frequency * (x$propensity - mu)^2))
  }, numeric(3))
  list(frequency = freq,
       mean = data.frame(cells, abundance = stat[1, ], mean_propensity = stat[2, ],
                         var_propensity = stat[3, ], row.names = NULL))
}
