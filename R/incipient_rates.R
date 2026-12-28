#' Rates of initiation and extinction of good and incipient lineages
#'
#' Estimates, from a run of [simulate_evolving_metacommunity()], the rate at which good and
#' incipient lineages give rise to new lineages and the rate at which they go extinct. These
#' are the four rates of the protracted birth-death model (Etienne & Rosindell 2012) when the
#' two states may differ: \eqn{b_G}{b_G}, \eqn{b_I}{b_I}, \eqn{\mu_G}{mu_G} and
#' \eqn{\mu_I}{mu_I}. In that model they are parameters; here they result from the dynamics,
#' since completion only changes what is recognised as a species (see [speciation_control()]).
#'
#' A lineage is incipient from its birth and good from the first generation at or after its
#' time of `completion`; the species at the start are good. Each rate is the number of events
#' over the exposure, the generations that the lineages went through in that state, summed over
#' all lineages, extinct ones included. A lineage is exposed from the generation after its birth
#' to the one of its end, and each generation counts for the state the lineage has in it, so an
#' event and the generation in which it happens always go to the same state. A new lineage
#' counts as an initiation of the state of its parent at that time, so a budding that forms
#' several lineages at once counts once for each, and an extinction counts for the state of the
#' lineage at its end. The rates are the maximum likelihood estimates when they are constant in
#' time and equal among the lineages in the same state, and an average otherwise.
#'
#' @section Shape of the trees:
#' The shape of the trees is measured by the package treeshapesim: `treeshapesim::tree_shape()`
#' gives the \eqn{\gamma}{gamma} statistic and the Colless index normalised by the Yule
#' expectation, and `treeshapesim::fit_shape()` the \eqn{\beta}{beta} of Aldous. The tree of the
#' good species is `x$tree`. That of the extant lineages is `x$tree_full` without the extinct
#' ones, as in the example. Both functions need at least three tips.
#'
#' @param x An `mc_evolving` object, from [simulate_evolving_metacommunity()].
#' @return A data frame with one row per `state`, `"good"` and `"incipient"`, the `exposure` in
#'   lineage-generations, the number of `initiations` and `extinctions`, and the
#'   `initiation_rate` and `extinction_rate` per lineage and generation. The rates are `NA`
#'   without exposure, as for incipient lineages when `completion` is 0.
#' @references Etienne, R. S., & Rosindell, J. (2012). Prolonging the past counteracts the pull
#'   of the present: protracted speciation can explain observed slowdowns in diversification.
#'   *Systematic Biology*, 61, 204--213. \doi{10.1093/sysbio/syr091}
#' @family simulate metacommunities
#' @examples
#' set.seed(1)
#' ls <- landscape_grid(5, disp_scale = 0.5)
#' ancestor <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
#' sim <- simulate_evolving_metacommunity(
#'   ls, ancestor, dispersal = 0.01, extirpation = 0.02, n_steps = 200,
#'   speciation = speciation_control("fission", rate = 0.02, completion = 30))
#' incipient_rates(sim)
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' # the shape of the tree of species and of the tree of extant lineages
#' lineages <- ape::keep.tip(sim$tree_full, names(sim$lineage_species))
#' rbind(species = treeshapesim::tree_shape(sim$tree),
#'       lineages = treeshapesim::tree_shape(lineages))
#' @export
incipient_rates <- function(x) {
  if (!inherits(x, "mc_evolving")) {
    stop("`x` must come from simulate_evolving_metacommunity()", call. = FALSE)
  }
  sp <- x$species
  states <- c("good", "incipient")
  # generations in which each lineage was good, out of those after its birth up to its end;
  # completion times drawn from an exponential are not whole numbers
  total <- sp$end - sp$birth
  good <- pmin(total, pmax(0, sp$end - pmax(sp$birth, ceiling(sp$completion) - 1)))
  exposure <- c(sum(good), sum(total - good))
  count <- function(is_good) c(sum(is_good), sum(!is_good))
  born <- !is.na(sp$parent)
  parent <- match(sp$parent[born], sp$species)
  initiations <- count(sp$completion[parent] <= sp$birth[born])
  # a species with no individuals at the start ends at generation 0 and was never at risk
  lost <- sp$fate == "extinct" & total > 0
  extinctions <- count(sp$completion[lost] <= sp$end[lost])
  rate <- function(events) ifelse(exposure > 0, events / exposure, NA_real_)
  data.frame(state = states, exposure = exposure, initiations = initiations,
             extinctions = extinctions, initiation_rate = rate(initiations),
             extinction_rate = rate(extinctions))
}
