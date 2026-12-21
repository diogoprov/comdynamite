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
#' `dispersal`, `species`, `initial`, `seed_mean`) and [trophic_control()] (`attack`, `handling`,
#' `efficiency`, `mortality`, `interference`), with `dispersal_rule` for passive dispersal or
#' habitat selection; `summary()` gives the frequencies of the propensities in the
#' abundances of a run. The lineages cannot be combined with `evolution` (see Limits).
#'
#' @details
#' With species \eqn{s = 1, \dots, S}, each split into \eqn{L_s} lineages, the engine receives
#' \eqn{\sum_s L_s}{sum(L_s)} "species". Writing \eqn{s(l)} for the species of lineage \eqn{l},
#' every input is expanded in blocks:
#' \deqn{\alpha'_{lm} = \alpha_{s(l)\,s(m)}, \quad a'_{lm} = a_{s(l)\,s(m)}, \quad
#'   r'_{il} = r_{i\,s(l)}, \quad f'_{il} = f_{i\,s(l)},}{alpha'[l, m] = alpha[s(l), s(m)],
#'   a'[l, m] = a[s(l), s(m)], r'[i, l] = r[i, s(l)], f'[i, l] = f[i, s(l)],}
#' for the competition coefficients \eqn{\alpha}, the attack rates \eqn{a} (and likewise
#' `handling` and `efficiency`), the growth rates \eqn{r} in site \eqn{i} and the mortality
#' \eqn{f}. The coefficient of `interference` is expanded in the same way,
#' \eqn{c'_l = c_{s(l)}}{c'[l] = c[s(l)]}, and the engine multiplies it by the abundance of
#' the species, not of the lineage: the interference term of lineage \eqn{l} in site \eqn{i}
#' is \eqn{c_{s(l)} \sum_{m: s(m) = s(l)} N_{im}}{c[s(l)] sum_m N[i, m]}, with \eqn{m} over
#' the lineages of its species. The lineages of a species therefore compete with
#' each other as individuals of one species do (\eqn{\alpha'_{lm} = \alpha_{ss}}{alpha'[l, m]
#' = alpha[s, s]} when \eqn{s(l) = s(m) = s}), and the block of `attack` among them is its
#' diagonal value, which [trophic_control()] requires to be 0. Since every term of the per
#' capita growth rate depends on the lineage only through its species, the lineages of a
#' species have the same per capita growth rate \eqn{w_{is}}{w[i, s]} in each site, whatever
#' their frequencies. The abundances at the start are
#' \eqn{N'_{il}(0) = N_{i\,s(l)}(0) / L_{s(l)}}{N'[i, l](0) = N[i, s(l)](0) / L[s(l)]}, and
#' the mean number of seeds of a lineage is that of its species divided in the same way.
#'
#' The inputs returned carry the species of each lineage (see Limits), and [mc_dynamics()]
#' uses it wherever the species, not the lineage, is the unit: the interference above; the
#' losses of `extirpation`, of `disturbance` with a `disturbance_sensitivity` below 1 and of
#' the bank with `bank_disturbance` of [dormancy_control()], which take one random draw per
#' species and site, so that the lineages of a species in a site are lost together; and
#' the `threshold` of [trophic_control()], below which a population is set to 0, which is
#' compared with the abundance of the species in the site (all its lineages there are
#' removed, or none).
#'
#' The lineages differ only in the propensity \eqn{d_l}, the `dispersal` of the engine: at
#' each step, lineage \eqn{l} sends \eqn{N_{il} d_l}{N[i, l] d[l]} emigrants out of site
#' \eqn{i} (their expected number; drawn at random in runs with random draws, see
#' `immigration` in [mc_dynamics()]), which survive with probability `disperser_survival` and settle according to `dispersal_rule` (see
#' [mc_dynamics()]). The frequency of lineage \eqn{l} in its species changes because
#' lineages with different propensities end up distributed differently over sites with
#' different \eqn{w_{is}}{w[i, s]}; there is no mutation and no new propensity appears.
#'
#' `summary()` gives, for a set of sites \eqn{A} (all of them, or one of the `groups`), the
#' frequency \eqn{p_l = \sum_{i \in A} N_{il} / \sum_{m: s(m) = s(l)} \sum_{i \in A}
#' N_{im}}{p[l] = sum_i N[i, l] / sum_m sum_i N[i, m]} (\eqn{m} over the lineages of the
#' species of \eqn{l}), the mean propensity \eqn{\bar d_s = \sum_l p_l d_l}{mean(d) =
#' sum(p[l] d[l])} and its variance \eqn{\sum_l p_l (d_l - \bar d_s)^2}{sum(p[l] (d[l] -
#' mean(d))^2)}, with the sums over the lineages of species \eqn{s}.
#'
#' **Assumptions.** Reproduction is clonal and the propensity is inherited without error;
#' the propensity has no cost other than `disperser_survival` and does not depend on the
#' site, the density or the step; the lineages of a species are identical in everything
#' else. The other arguments are not checked here beyond their dimensions and names: their
#' admissible ranges are those of the function that receives them, [trophic_control()] for
#' `attack`, `handling`, `efficiency`, `mortality` and `interference` (all 0 or more) and
#' [mc_dynamics()] for `r` (0 or more) and `initial` (0 or more; whole numbers in runs with
#' random draws, see Limits).
#'
#' **Limits.** (i) `dispersal_rule = "habitat_selection"` works on expected flows and needs
#' `trophic` with `deterministic = TRUE`. (ii) The lineages are the species of the engine, so
#' every output counts lineages: richness, diversity and the columns of the abundances refer
#' to lineages, and the abundances of a species are the sum of those of its lineages (use
#' `summary()`). (iii) In runs with random draws each lineage is a separate population, so
#' the frequencies also change by drift among lineages, and a start that is not a whole
#' number per lineage is not valid there: give `initial` as a multiple of the number of
#' lineages. (iv) There is no evolution of other traits: the engines
#' ([simulate_metacommunity()], [mc_dynamics()] and [simulate_individuals()]) stop when
#' `evolution` is given together with lineages. This is a design decision: with
#' `evolution` each "species" of the engine, here each lineage, evolves its own genetic mean, so the lineages of a species would diverge
#' in their trait, stop sharing their per capita growth rate and no longer be types of one
#' species that differ only in dispersal. Habitat selection itself works with `evolution`
#' (see [trophic_control()]): each population then compares the sites by its own prospects,
#' so that lineages would be separate populations that no longer share the rate of their
#' species once their traits differ. The engines recognise the lineages by the
#' attribute `"dispersal_lineages"` of `dispersal`, `alpha`, `traits` and `seed_mean`, which
#' holds the species of each lineage: give these inputs to the engine as they are returned
#' (an operation that drops the attributes, such as `as.numeric()`, hides the lineages from
#' the engine, which then treats them as separate species). (v) A tree in
#' `traits` (from [species_traits()]) is rebuilt with the lineages of each species as a
#' polytomy with branches of length 0 at the tip of the species; the attribute `nodes`, if
#' any, is dropped, since the nodes are renumbered. (vi) [simulate_evolving_metacommunity()]
#' stops when it is given lineages, with or without `evolution`. This is a design decision:
#' competition in that engine comes from the separation times of the species, not from
#' `alpha`, so the lineages of a species would not compete as one species, and they would
#' speciate as separate species. (vii) The combinations that the engine refuses without
#' lineages are refused with them: habitat selection without `deterministic = TRUE`, and
#' `dormancy` with `recruitment = "lottery"` (see [dormancy_control()]). (viii) An argument
#' of the engine with one value or one column per species that is not among those of this
#' function (`pool`, `pool_from`, `extirpation`, `disturbance_sensitivity`,
#' `disperser_survival`, `kernel_group`) must be expanded to the lineages by hand, with the
#' value of the species in each of its lineages (`x[, lin$lineages$species]` for a matrix
#' with columns named by species); with different values of `extirpation` or
#' `disturbance_sensitivity` among the lineages of a species, the draw is still shared and
#' the lineage with the larger probability is lost whenever the other is. (ix) With habitat
#' selection and a lottery, sites whose microsites are all taken offer a consumer the same
#' food when they have the same number of microsites; its rates in them are then equal and
#' the strict comparison is decided by rounding, as with equal starts (see Conventions), so
#' that a run with lineages and one without them may then differ.
#'
#' @section Conventions:
#' *Abundances at the start.* `initial` is the total of each species in each site, divided
#' equally among its lineages. The Java code of McPeek et al. (2024) gives the starting
#' value of the species to each of its lineages instead; to reproduce it, leave `initial`
#' out and give the engine a matrix of sites x lineages with that value in every column
#' (or multiply `initial` by the number of lineages).
#'
#' *Seeds.* `seed_mean` here is the mean number of seeds of each species in each site
#' (at the steps of `seed_steps` of the engine and, without `initial`, at the start). The
#' value returned, for `seed_mean` of the engine, is that of the species divided by the
#' number of its lineages, so that the species receives its seeds once, shared equally
#' among its lineages. [mc_dynamics()] and [simulate_metacommunity()] stop when they are
#' given lineages and seeds with a `seed_mean` that does not come from this function,
#' since every lineage would then receive the seeds of its species; without seeds
#' (`initial` given and `seed_steps = numeric(0)`) `seed_mean` is not needed.
#'
#' *Losses and threshold.* With lineages, `extirpation`, `disturbance_sensitivity`, the
#' `bank_disturbance` of [dormancy_control()] and the `threshold` of [trophic_control()] act
#' on the species in each site, as described in
#' Details: a species with lineages is lost from a site with the probability of a species
#' without them, and is set to 0 when its abundance in the site, summed over its lineages,
#' is below the threshold.
#'
#' *Propensities.* The default, `seq(0, 1, 0.05)`, is the 21 types of their article.
#'
#' *Summary.* `summary()` weights each lineage by its abundance, so the mean and the
#' variance are those among the individuals of the species, and the variance is that of the
#' population (divisor \eqn{N}, not \eqn{N - 1}).
#'
#' *Names.* A lineage is named `<species>_d<propensity>`, with the propensity formatted
#' to 10 significant digits (`R_d0.05`); propensities that differ by less than that are
#' refused, since their names would be the same.
#'
#' *Order of events and census.* The engine reproduces and then disperses, and returns the
#' abundances after dispersal; McPeek et al. (2024) disperse and then regulate, and count
#' after regulation. The sequence of events is the same and only the census differs (see
#' `dispersal_rule` in [mc_dynamics()]).
#'
#' *Equal starts with habitat selection.* An emigrant settles only where the per capita
#' growth rate is strictly greater. When sites of the same type start with the same
#' abundances they stay equal, and the strict comparison between them then depends on the
#' rounding of floating-point sums, here as in the code of the authors; start from
#' abundances that differ among sites when the result must not depend on it.
#'
#' @param species Names of the species, without repeats.
#' @param propensity Dispersal propensities of the lineages, between 0 and 1 and without
#'   repeats: a vector for the same lineages in every species, or a list named by species
#'   with one vector for each. Two propensities of a species must differ in their first 10
#'   significant digits.
#' @param alpha Optional competition matrix (species x species), 0 or more and without `NA`,
#'   named by species or in the order of `species`; a single value is returned as it is.
#' @param attack Optional attack rates, as in [trophic_control()]: a matrix (species x
#'   species) or an array with one matrix per site, 0 or more.
#' @param handling,efficiency Optional matrices like `attack`, 0 or more; single values are
#'   returned as they are.
#' @param mortality,interference Optional rates with one value per species, 0 or more, or,
#'   for `mortality`, a matrix of sites x species; single values are returned as they are.
#' @param r Optional matrix (sites x species) of growth rates, 0 or more.
#' @param initial Optional matrix (sites x species) of abundances at the start, 0 or more:
#'   the total of each species, divided equally among its lineages (see Conventions).
#' @param traits Optional data frame with one row per species, with all the species as row
#'   names or without row names, in the order of `species`. A tree in the attribute `tree`
#'   is rebuilt for the lineages (see Limits).
#' @param seed_mean Optional mean number of seeds of each species in each site, 0 or more:
#'   one value, or one per species (named by species or in their order). It is returned
#'   divided by the number of lineages of the species, for `seed_mean` of the engine (see
#'   Conventions).
#' @return A list of class `dispersal_lineages` with `lineages` (a data frame with the
#'   `lineage`, its `species` and its `propensity`), `species` (the names of the lineages,
#'   the species of the engine), `dispersal` (their propensities) and each of the other
#'   arguments given, expanded to the lineages.
#' @references McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The evolution of
#'   passive dispersal versus habitat selection have differing emergent consequences in
#'   metacommunities. *Philosophical Transactions of the Royal Society B*, 379(1907),
#'   20230126.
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
#' # the lineages carry their species to the engine
#' attr(lin$dispersal, "dispersal_lineages")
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
                               initial = NULL, traits = NULL, seed_mean = NULL) {
  cite_method("dispersal_lineages")
  if (!is.character(species) || !length(species) || anyNA(species) ||
        anyDuplicated(species)) {
    stop("`species` must hold the names of the species, without repeats", call. = FALSE)
  }
  prop <- lineage_propensities(propensity, species)
  idx <- rep(seq_along(species), lengths(prop))
  p <- unlist(prop, use.names = FALSE)
  lin <- paste0(species[idx], "_d", vapply(p, format, character(1), digits = 10))
  if (anyDuplicated(lin)) {
    stop("two propensities of a species are equal in their first 10 significant digits, so ",
         "their lineages would have the same name (", lin[anyDuplicated(lin)], ")",
         call. = FALSE)
  }
  if (!is.null(alpha) && (!is.numeric(alpha) || anyNA(alpha) || any(alpha < 0))) {
    stop("`alpha` must be numeric, 0 or more and without NA", call. = FALSE)
  }
  # the species of each lineage, which the inputs below carry to the engines
  map <- stats::setNames(species[idx], lin)
  out <- list(lineages = data.frame(lineage = lin, species = species[idx], propensity = p),
              species = lin, dispersal = lineage_mark(stats::setNames(p, lin), map))
  out$alpha <- lineage_mark(lineage_square(alpha, "alpha", species, idx, lin), map)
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
    # automatic row names (1, 2, ...) are no names: the rows are then in the order of `species`
    named <- .row_names_info(traits) > 0
    if (named && !setequal(rownames(traits), species)) {
      stop("the row names of `traits` must be those of `species`, all of them, or be left ",
           "out", call. = FALSE)
    }
    out$traits <- traits[if (named) species[idx] else idx, , drop = FALSE]
    rownames(out$traits) <- lin
    attr(out$traits, "tree") <- lineage_tree(attr(traits, "tree"), species, idx, lin)
    attr(out$traits, "nodes") <- NULL
    out$traits <- lineage_mark(out$traits, map)
  }
  if (!is.null(seed_mean)) {
    if (!is.numeric(seed_mean) || !length(seed_mean) %in% c(1, length(species)) ||
          !all(is.finite(seed_mean)) || any(seed_mean < 0)) {
      stop("`seed_mean` must be one finite number, 0 or more, or one per species",
           call. = FALSE)
    }
    if (length(seed_mean) == 1) seed_mean <- rep(seed_mean, length(species))
    # the seeds of a species, divided equally among its lineages
    out$seed_mean <- lineage_mark(lineage_columns(seed_mean, "seed_mean", species, idx, lin) /
                                    lengths(prop)[idx], map)
  }
  structure(out, class = "dispersal_lineages")
}

#' marks an input of the engines as expanded to lineages, with the species of each lineage
#' (`map`, named by lineage), so that the engines can refuse `evolution` and treat the lineages
#' of a species as one species in everything but dispersal
#' @noRd
lineage_mark <- function(x, map) {
  if (!is.null(x)) attr(x, "dispersal_lineages") <- map
  x
}

#' the mark of lineage_mark() in the first of the inputs `...` (or of the elements of a list
#' among them) that has one; NULL without lineages
#' @noRd
lineage_map <- function(...) {
  for (x in list(...)) {
    map <- attr(x, "dispersal_lineages")
    if (is.null(map) && is.list(x) && !is.data.frame(x)) map <- do.call(lineage_map, unname(x))
    if (!is.null(map)) return(map)
  }
  NULL
}

#' the species of each of the `k` species of the engine as an integer (lineages of one species
#' have the same value), from the mark `map` of lineage_map(); NULL without lineages. The
#' lineages are found by the names in `species` or, without them, by their order
#' @noRd
lineage_groups <- function(map, species, k) {
  if (is.null(map)) return(NULL)
  if (!is.character(map)) {
    stop("the lineages come from an older version of `dispersal_lineages()`: build them ",
         "again", call. = FALSE)
  }
  if (!is.null(species) && all(species %in% names(map))) {
    map <- map[species]
  } else if (length(map) != k) {
    stop("the lineages of `dispersal_lineages()` are not the species of the simulation: ",
         "give `species`, `alpha` and `dispersal` as it returns them", call. = FALSE)
  }
  match(map, unique(map))
}

#' the abundances `n` (sites x species of the engine) summed over the lineages of each
#' species, with the sum repeated in the column of each lineage; `n` itself without lineages
#' (`group` NULL, from lineage_groups())
#' @noRd
lineage_total <- function(n, group) {
  if (is.null(group)) return(n)
  n %*% (outer(group, group, "==") + 0)
}

#' uniform draws for `rows` sites and the species of the engine, one draw per site and
#' species shared by its lineages (`group`, from lineage_groups())
#' @noRd
lineage_draws <- function(rows, group) {
  first <- unique(group)
  matrix(stats::runif(rows * length(first)), rows)[, match(group, first), drop = FALSE]
}

#' stops mc_dynamics() when it is given lineages (`group` not NULL) and seeds (no `initial`,
#' or steps of `seed_steps` in the run) with a `seed_mean` that is not that of
#' dispersal_lineages(): every lineage would receive the seeds of its species
#' @noRd
check_lineages_seeds <- function(group, seed_mean, seed_steps, initial, n_steps) {
  if (is.null(group) || !is.null(attr(seed_mean, "dispersal_lineages"))) {
    return(invisible(TRUE))
  }
  if (is.null(initial) || any(seed_steps %in% seq_len(n_steps))) {
    stop("with lineages from `dispersal_lineages()`, seeds (`seed_steps`, or a start without ",
         "`initial`) need `seed_mean` from `dispersal_lineages(seed_mean = )`, which divides ",
         "the seeds of each species among its lineages; otherwise every lineage would ",
         "receive the seeds of its species", call. = FALSE)
  }
  invisible(TRUE)
}

#' stops simulate_evolving_metacommunity() when its inputs (`...`) come from
#' dispersal_lineages(), with or without `evolution`
#' @noRd
check_lineages_evolving <- function(...) {
  if (!is.null(lineage_map(...))) {
    stop("simulate_evolving_metacommunity(): lineages from `dispersal_lineages()` cannot be ",
         "used, with or without `evolution`: competition in this engine comes from the ",
         "separation times of the species, so the lineages of a species would not compete ",
         "as one species, and they would speciate", call. = FALSE)
  }
  invisible(TRUE)
}

#' stops an engine (`engine`, its name) that was given `evolution` and inputs (`...`: traits or
#' a list of them, alpha, dispersal) that come from dispersal_lineages()
#' @noRd
check_lineages_evolution <- function(evolution, engine, ...) {
  if (is.null(evolution)) return(invisible(TRUE))
  if (!is.null(lineage_map(...))) {
    stop(engine, "(): `evolution` cannot be used with lineages from `dispersal_lineages()`: ",
         "each lineage would evolve its own trait, and the lineages of a species must share ",
         "it and differ only in dispersal", call. = FALSE)
  }
  invisible(TRUE)
}

#' the tree of the species with the lineages of each one as a polytomy of branches of length
#' 0 at its tip; NULL without a tree whose tips are the species
#' @noRd
lineage_tree <- function(tree, species, idx, lin) {
  if (!inherits(tree, "phylo") || !setequal(tree$tip.label, species)) return(NULL)
  for (i in seq_along(species)) {
    mine <- lin[idx == i]
    tip <- match(species[i], tree$tip.label)
    if (length(mine) == 1) {
      tree$tip.label[tip] <- mine
      next
    }
    star <- ape::stree(length(mine), tip.label = mine)
    if (!is.null(tree$edge.length)) star$edge.length <- rep(0, length(mine))
    tree <- ape::bind.tree(tree, star, where = tip)
  }
  tree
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
