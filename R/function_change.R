#' Extended Price partition of the change in a summed function
#'
#' Splits the change between two steps in a function that is the sum of the contributions of
#' the species of a site, such as their total abundance or biomass, into the effects of species
#' loss, species gain and the change in the contribution of the species present at both steps,
#' with the extended Price equation partition of Fox & Kerr (2012).
#'
#' @details
#' At a baseline step, the site has \eqn{s}{s} species with contributions \eqn{z_i}{z_i}, total
#' \eqn{T = \sum z_i}{T = sum z_i} and mean \eqn{\bar z = T / s}{zbar = T / s}; at the comparison
#' step it has \eqn{s'}{s'} species with contributions \eqn{z'_j}{z'_j}, total \eqn{T'}{T'} and
#' mean \eqn{\bar z'}{zbar'}; \eqn{s_c}{s_c} species are present at both, with mean
#' contributions \eqn{\bar z_c}{zbar_c} and \eqn{\bar z'_c}{zbar'_c}. Fox & Kerr (2012, eqns 1
#' and 2) split \eqn{\Delta T = T' - T}{dT = T' - T} without residual into
#' * `sre_loss`: \eqn{(s_c - s) \bar z}{(s_c - s) zbar}, the species richness effect of species
#'   loss, the change expected if the lost species were a random draw of the baseline;
#' * `sre_gain`: \eqn{(s' - s_c) \bar z'}{(s' - s_c) zbar'}, the species richness effect of
#'   species gain;
#' * `sce_loss`: \eqn{s_c (\bar z_c - \bar z)}{s_c (zbar_c - zbar)}, the species composition
#'   effect of loss, positive when the lost species contributed less than the average species
#'   of the baseline (non-random loss, the analogue of selection);
#' * `sce_gain`: \eqn{-s_c (\bar z'_c - \bar z')}{-s_c (zbar'_c - zbar')}, the species
#'   composition effect of gain, positive when the gained species contribute more than the
#'   average species of the comparison step (non-random gain, the analogue of immigration);
#' * `cde`: \eqn{s_c (\bar z'_c - \bar z_c)}{s_c (zbar'_c - zbar_c)}, the context dependence
#'   effect, the change in the contributions of the species present at both steps.
#'
#' A species is present where its contribution is above 0. Fox & Kerr (2012) assume that the
#' two steps share at least one species; where they share none, or where a step has no species,
#' the components are `NA` and only `total` is given. They compare two sites; here each site is
#' compared with itself between steps, which is the same partition with the earlier step as the
#' baseline.
#'
#' @param x The contributions of the species: a simulation with recorded steps (its abundances,
#'   from `history`), an [mc_data()] object with `series` (such as the output of
#'   [observe_detection()]), an array of sites x species x steps with the steps in its third
#'   dimnames (such as `step10`), or a data frame with one row per site, species and step and
#'   the columns named by `site`, `species`, `step` and `value`. In a data frame, several rows
#'   for a site, species and step (individuals, as from [sample_individuals()]) must share their
#'   `value`, such as the abundance of the population.
#' @param steps The steps to compare, in increasing order. At least two. `NULL` (the default)
#'   takes all the steps of `x`.
#' @param baseline `"previous"` (the default) compares each step with the one before it;
#'   `"first"` compares each step with the first.
#' @param value,site,species,step For a data frame, the names of its columns with the
#'   contribution of each species (by default `"abundance"`), the site, the species and the
#'   step (numbers). One character string each.
#' @return A data frame of class `function_change` with one row per site and pair of steps:
#'   `site`, `from`, `to`, the numbers of species `s_from`, `s_to` and `shared`, the totals
#'   `total_from` and `total_to`, `total` (their difference), and the five components, which add
#'   up to `total`.
#' @references Fox, J. W., & Kerr, B. (2012). Analyzing the effects of species gain and loss on
#'   ecosystem function using the extended Price equation partition. *Oikos*, 121, 290--298.
#'   \doi{10.1111/j.1600-0706.2011.19656.x}
#'
#'   Price, G. R. (1970). Selection and covariance. *Nature*, 227, 520--521.
#'   \doi{10.1038/227520a0}
#' @seealso [trait_change()] for the change of the community-weighted mean trait.
#' @family trait variation among individuals
#' @examples
#' # one site, two years: species c is lost and species d gained
#' d <- data.frame(site = "a", species = c("a", "b", "c", "a", "b", "d"),
#'                 step = rep(1:2, each = 3), abundance = c(10, 5, 1, 12, 5, 8))
#' res <- function_change(d)
#' res
#' rowSums(res[c("sre_loss", "sre_gain", "sce_loss", "sce_gain", "cde")])
#'
#' # the total abundance of a simulated metacommunity
#' set.seed(2)
#' sim <- simulate_metacommunity(landscape_grid(3), species_traits(5),
#'                               competition_matrix(5, "none"), n_steps = 30,
#'                               record_steps = c(10, 20, 30), extirpation = 0.05)
#' summary(function_change(sim)[c("sre_loss", "sre_gain", "sce_loss", "sce_gain", "cde")])
#' @export
function_change <- function(x, steps = NULL, baseline = c("previous", "first"),
                            value = "abundance", site = "site", species = "species",
                            step = "step") {
  cite_method("function_change")
  baseline <- match.arg(baseline)
  series <- function_series(x, value, site, species, step)
  recorded <- as.numeric(sub("^step", "", dimnames(series)[[3]]))
  steps <- change_steps(steps, recorded)
  at <- function(s) {
    m <- series[, , match(s, recorded)]
    matrix(m, dim(series)[1], dimnames = dimnames(series)[1:2])
  }
  from <- if (baseline == "previous") steps[-length(steps)] else rep(steps[1], length(steps) - 1)
  out <- do.call(rbind, Map(function(f, t) function_partition(at(f), at(t), f, t),
                            from, steps[-1]))
  rownames(out) <- NULL
  class(out) <- c("function_change", "data.frame")
  out
}

#' the contributions of x as an array of sites x species x steps, with the steps in the third
#' dimnames as "step<n>"
#' @noRd
function_series <- function(x, value, site, species, step) {
  if (is.data.frame(x)) return(function_data_series(x, value, site, species, step))
  s <- function_source(x)
  function_named_steps(s)
}

#' the array `s` with valid contributions and with sites, species and steps named
#' @noRd
function_named_steps <- function(s) {
  labels <- dimnames(s)[[3]]
  if (is.null(labels) || anyNA(suppressWarnings(as.numeric(sub("^step", "", labels))))) {
    stop("the steps of `x` must be named in its third dimension, such as `step10`",
         call. = FALSE)
  }
  if (!is.numeric(s) || !all(is.finite(s) & s >= 0)) {
    stop("the contributions in `x` must be finite non-negative numbers", call. = FALSE)
  }
  dn <- dimnames(s)
  if (is.null(dn[[1]])) dn[[1]] <- paste0("site", seq_len(dim(s)[1]))
  if (is.null(dn[[2]])) dn[[2]] <- paste0("sp", seq_len(dim(s)[2]))
  dn[[3]] <- step_label(as.numeric(sub("^step", "", labels)))
  dimnames(s) <- dn
  s
}

#' the array of sites x species x steps held by a simulation, an mc_data object or given
#' @noRd
function_source <- function(x) {
  if (inherits(x, "mc_data")) {
    if (is.null(x$series)) stop("`x` has no `series` of steps", call. = FALSE)
    return(x$series)
  }
  if (is.array(x) && length(dim(x)) == 3) return(x)
  if (is.list(x) && !is.null(x$history)) return(x$history)
  stop("`x` must be a simulation with `record_steps`, an `mc_data` object with `series`, ",
       "an array of sites x species x steps or a data frame", call. = FALSE)
}

#' function_series() for a long data frame
#' @noRd
function_data_series <- function(x, value, site, species, step) {
  for (arg in list(list(value, "value"), list(site, "site"), list(species, "species"),
                   list(step, "step"))) {
    check_string(arg[[1]], arg[[2]])
  }
  check_data_columns(x, c(site, species, step, value), name = "x")
  check_step_value_columns(x, step, value)
  v <- x[[value]]
  keys <- paste(x[[site]], x[[species]], x[[step]], sep = "\r")
  if (anyDuplicated(keys)) x <- change_population_means(x, keys, v, character(0), value)
  sites <- unique(as.character(x[[site]]))
  spp <- unique(as.character(x[[species]]))
  steps <- sort(unique(x[[step]]))
  out <- array(0, c(length(sites), length(spp), length(steps)),
               list(sites, spp, step_label(steps)))
  out[cbind(match(as.character(x[[site]]), sites), match(as.character(x[[species]]), spp),
            match(x[[step]], steps))] <- x[[value]]
  out
}

#' the partition of Fox & Kerr (2012) between the contributions z0 (baseline) and z1, one row
#' per site
#' @noRd
function_partition <- function(z0, z1, from, to) {
  in0 <- z0 > 0
  in1 <- z1 > 0
  both <- in0 & in1
  s <- rowSums(in0)
  s1 <- rowSums(in1)
  sc <- rowSums(both)
  t0 <- rowSums(z0)
  t1 <- rowSums(z1)
  mean0 <- t0 / s
  mean1 <- t1 / s1
  shared0 <- rowSums(z0 * both) / sc
  shared1 <- rowSums(z1 * both) / sc
  out <- data.frame(site = rownames(z0), from = from, to = to, s_from = s, s_to = s1,
                    shared = sc, total_from = t0, total_to = t1, total = t1 - t0,
                    sre_loss = (sc - s) * mean0, sre_gain = (s1 - sc) * mean1,
                    sce_loss = sc * (shared0 - mean0), sce_gain = -sc * (shared1 - mean1),
                    cde = sc * (shared1 - shared0))
  out[sc == 0, c("sre_loss", "sre_gain", "sce_loss", "sce_gain", "cde")] <- NA_real_
  out
}

#' the steps of a long data frame must be numbers and its values finite and non-negative
#' @noRd
check_step_value_columns <- function(x, step, value) {
  if (!is.numeric(x[[step]]) || anyNA(x[[step]])) {
    stop("column `", step, "` must be numbers without missing values", call. = FALSE)
  }
  v <- x[[value]]
  if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)) || any(v < 0)) {
    stop("column `", value, "` must be finite non-negative numbers", call. = FALSE)
  }
}
