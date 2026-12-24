#' Probabilities per species with phylogenetic signal
#'
#' Draws one probability per species, such as the detection or availability of
#' [observe_detection()], from a trait that evolves on the tree, so that close relatives have
#' similar probabilities. This is the case in which imperfect detection can be confused with
#' community assembly: when whole clades are hard to detect, the recorded communities lack
#' them, as they would under environmental filtering (Si et al. 2018).
#'
#' A latent trait \eqn{z}{z} is drawn by Brownian motion with Pagel's lambda ([trait_bm()]),
#' or given as `latent`, and standardised to mean 0 and standard deviation 1 over the species.
#' The probability of species \eqn{j} is then
#' \deqn{p_j = \mathrm{logit}^{-1}(b + s z_j),}{p_j = plogis(b + s z_j),}
#' with \eqn{s}{s} = `sd`, the standard deviation on the logit scale, and the intercept
#' \eqn{b}{b} chosen so that the mean of \eqn{p}{p} over the species equals `mean` exactly.
#' With `lambda = 1` the trait has the signal of Brownian motion; with `lambda = 0` the values
#' of the species are independent and have the same distribution, which makes a control
#' without signal for the same `mean` and `sd`. Other models of evolution, such as
#' [trait_ou()], enter through `latent`.
#'
#' @param tree A `phylo` tree with branch lengths. The probabilities are named by its tips.
#' @param mean Mean probability over the species, strictly between 0 and 1.
#' @param sd Standard deviation of the probabilities on the logit scale, 0 or more. 0 gives
#'   every species `mean`.
#' @param lambda Pagel's lambda of the latent trait, between 0 and 1. Ignored with `latent`.
#' @param latent Optional latent trait to use instead of the Brownian draw: a numeric vector
#'   named by the tips of `tree`, or a one-column matrix with them as row names (as from
#'   [trait_ou()]). Only its ranks and relative spacing matter, since it is standardised.
#' @return A numeric vector of probabilities named by the tips of `tree`, ready for
#'   `detection`, `availability` or `step_availability` of [observe_detection()]. The
#'   attribute `latent` holds the standardised latent trait and `intercept` the intercept
#'   \eqn{b}{b} on the logit scale.
#' @references
#' Si, X., Cadotte, M. W., Zhao, Y., Zhou, H., Zeng, D., Li, J., Jin, T., Ren, P., Wang, Y.,
#' Ding, P., & Tingley, M. W. (2018). The importance of accounting for imperfect detection
#' when estimating functional and phylogenetic community structure. *Ecology*, 99,
#' 2103--2112. \doi{10.1002/ecy.2438}
#' @family inference
#' @seealso [observe_detection()], [trait_bm()], [trait_ou()].
#' @examples
#' set.seed(1)
#' tree <- ape::rcoal(10)
#' p <- phylo_probabilities(tree, mean = 0.3, sd = 1.5)
#' round(p, 2)
#' mean(p)
#' # without signal, for comparison
#' p0 <- phylo_probabilities(tree, mean = 0.3, sd = 1.5, lambda = 0)
#' # with an Ornstein-Uhlenbeck trait
#' z <- trait_ou(tree, alpha = 2)
#' phylo_probabilities(tree, mean = 0.3, latent = z)
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' tree <- treeshapesim::sim_tree_shape(8)
#' sim <- simulate_metacommunity(landscape_grid(side = 4), species_traits(tree, 0.5),
#'                               competition_matrix(tree, "none"), dispersal = 0.05,
#'                               n_steps = 40)
#' seen <- observe_detection(sim, detection = phylo_probabilities(tree, 0.1, sd = 2),
#'                           visits = 3, record = "presence")
#' @export
phylo_probabilities <- function(tree, mean, sd = 1, lambda = 1, latent = NULL) {
  check_tree(tree)
  check_number(mean, "mean", 0, 1, open = TRUE)
  check_number(sd, "sd", 0)
  tips <- tree$tip.label
  z <- if (is.null(latent)) trait_bm(tree, lambda) else phylo_latent(latent, tips)
  z <- z[tips]
  spread <- stats::sd(z)
  if (length(z) < 2 || sd == 0 || !is.finite(spread) || spread == 0) {
    z[] <- 0
    p <- stats::setNames(rep(mean, length(tips)), tips)
    attr(p, "latent") <- z
    attr(p, "intercept") <- stats::qlogis(mean)
    return(p)
  }
  z <- (z - base::mean(z)) / spread
  centre <- stats::qlogis(mean)
  reach <- sd * max(abs(z)) + 1
  gap <- function(b) base::mean(stats::plogis(b + sd * z)) - mean
  b <- stats::uniroot(gap, c(centre - reach, centre + reach), tol = 1e-12)$root
  p <- stats::setNames(stats::plogis(b + sd * z), tips)
  attr(p, "latent") <- z
  attr(p, "intercept") <- b
  p
}

#' the latent trait `latent` (a named vector or a one-column matrix with row names) as a
#' vector named by `tips`; stops unless it is finite and covers every tip
#' @noRd
phylo_latent <- function(latent, tips) {
  if (is.matrix(latent)) {
    if (ncol(latent) != 1) {
      stop("`latent` must have one column, not ", ncol(latent), call. = FALSE)
    }
    latent <- stats::setNames(latent[, 1], rownames(latent))
  }
  if (!is.numeric(latent) || is.null(names(latent)) || !all(tips %in% names(latent))) {
    stop("`latent` must be numeric and named by every tip of `tree`", call. = FALSE)
  }
  latent <- latent[tips]
  if (!all(is.finite(latent))) stop("`latent` must be finite", call. = FALSE)
  latent
}
