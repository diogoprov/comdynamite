#' Simulate a static metacommunity
#'
#' Draws species abundances directly from unimodal responses to an
#' environmental gradient, without population dynamics, competition or
#' dispersal. The expected abundance of species \eqn{j} at site \eqn{i} is
#' \eqn{r_j \exp(-(E_i - \theta_j)^2 / (2 \sigma_j^2))}{r_max[j] * exp(-(env[i] -
#' optimum[j])^2 / (2 * sigma[j]^2))}, with \eqn{r_j} = `r_max`, \eqn{\theta_j}{theta_j} =
#' `optimum`, \eqn{\sigma_j}{sigma_j} = `sigma` and \eqn{E_i} the environment, the Gaussian
#' response of Dray & Legendre (2008), also used by Peres-Neto et al. (2012). By
#' default, observed abundances are Poisson counts with that mean, as in
#' Peres-Neto & Kembel (2015) and Duarte et al. (2016), where `r_max` lies between
#' 0 and 30. In the two earlier studies `r_max` lies between 0.5 and 1, abundances
#' are the expected values (`sampling = "expected"`), and Dray & Legendre (2008)
#' draw presences from a binomial distribution with the expected value as the
#' probability (`sampling = "binomial"`). Because nothing but the
#' gradient structures the data, this is a baseline for
#' [simulate_metacommunity()] and a fast generator for evaluating methods.
#'
#' With several gradients, for example an environmental and a spatial one, each
#' species has its own response to each gradient and the expected abundance is
#' the product of the responses, as in Peres-Neto et al. (2012).
#'
#' @param traits Data frame from [species_traits()], or any data frame with
#'   columns `optimum`, `sigma` and `r_max`, or a list of them, one per
#'   gradient, with the same species. Here `r_max` is the maximum expected
#'   abundance, not a growth rate, so set `rmax_range` accordingly. With several
#'   gradients the maxima multiply, so a range such as `c(1, 1)` in all but one
#'   of them keeps abundances on the scale of the first.
#' @param env Value of the gradient at each site, or a list or data frame with
#'   one gradient per element, in the order of `traits`.
#' @param incidence Return presences and absences instead of Poisson counts (`TRUE` or
#'   `FALSE`)? A
#'   species is present where its count is positive. Only for
#'   `sampling = "poisson"`.
#' @param sampling How to obtain the data from the expected values: `"poisson"`
#'   draws counts, `"binomial"` draws presences and absences, which needs
#'   expected values of at most 1, and `"expected"` returns the expected values.
#' @return List of class `mc_sim` with `abundance`, a matrix with one row per
#'   site and one column per species, plus `env`, `traits` and, when the traits came from
#'   [species_traits()] with a tree, `tree`. Sites and species with no individuals are kept,
#'   so remove them if a method requires it.
#' @references
#' Dray, S., & Legendre, P. (2008). Testing the species traits-environment
#' relationships: the fourth-corner problem revisited. *Ecology*, 89,
#' 3400--3412. \doi{10.1890/08-0349.1}
#'
#' Duarte, L. D. S., et al. (2016). Dissecting phylogenetic fuzzy weighting:
#' theory and application in metacommunity phylogenetics. *Methods in Ecology
#' and Evolution*, 7, 937--946. \doi{10.1111/2041-210X.12547}
#'
#' Peres-Neto, P. R., & Kembel, S. W. (2015). Phylogenetic gradient analysis:
#' environmental drivers of phylogenetic variation across ecological
#' communities. *Plant Ecology*, 216, 709--724. \doi{10.1007/s11258-014-0405-0}
#'
#' Peres-Neto, P. R., Leibold, M. A., & Dray, S. (2012). Assessing the effects
#' of spatial contingency and environmental filtering on metacommunity
#' phylogenetics. *Ecology*, 93, S14--S30. \doi{10.1890/11-0494.1}
#' @family simulate metacommunities
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' set.seed(1)
#' tr <- treeshapesim::sim_tree_shape(20)
#' traits <- species_traits(tr, lambda = 1, optima_range = c(-1, 101),
#'                          rmax_range = c(0, 30))
#' sim <- simulate_static(traits, env = runif(100, 0, 100))
#' sim
#'
#' # an environmental and a spatial gradient
#' space <- species_traits(tr, lambda = 1, optima_range = c(-1, 101),
#'                         rmax_range = c(1, 1))
#' gradients <- data.frame(env = runif(100, 0, 100), space = 1:100)
#' simulate_static(list(traits, space), gradients)
#' @export
simulate_static <- function(traits, env, incidence = FALSE,
                            sampling = c("poisson", "binomial", "expected")) {
  sampling <- match.arg(sampling)
  check_flag(incidence, "incidence")
  if (incidence && sampling != "poisson") {
    stop("`incidence = TRUE` needs `sampling = \"poisson\"`", call. = FALSE)
  }
  trait_list <- if (is.list(traits) && !is.data.frame(traits)) traits else list(traits)
  trait_list <- lapply(trait_list, as_traits)
  env_list <- if (is.list(env)) as.list(env) else list(env)
  check_gradients(env_list, "env")
  if (!is.data.frame(env)) env_list <- gradients_by_site(env_list)
  if (length(trait_list) != length(env_list)) {
    stop("`traits` needs one set of traits per gradient of `env` (", length(env_list), ")",
         call. = FALSE)
  }
  if (!all(vapply(trait_list, function(x) all(x$r_max >= 0), logical(1)))) {
    stop("`traits` must have `r_max` of 0 or more", call. = FALSE)
  }
  species <- rownames(trait_list[[1]])
  if (!all(vapply(trait_list, function(x) setequal(rownames(x), species), logical(1)))) {
    stop("sets of `traits` (one per gradient) have different species", call. = FALSE)
  }
  trait_list <- lapply(trait_list, function(x) x[species, , drop = FALSE])
  expected <- Reduce(`*`, Map(growth_rates, unname(env_list), trait_list))
  if (sampling == "binomial" && any(expected > 1)) {
    stop("binomial sampling needs expected values of at most 1, so set r_max accordingly",
         call. = FALSE)
  }
  n <- length(expected)
  drawn <- switch(sampling, poisson = stats::rpois(n, expected),
                  binomial = stats::rbinom(n, 1, expected), expected = expected)
  abundance <- matrix(drawn, nrow(expected), ncol(expected), dimnames = list(
                        rownames(expected) %||% paste0("site", seq_along(env_list[[1]])),
                        rownames(trait_list[[1]])))
  if (incidence) abundance[] <- (abundance > 0) * 1L
  structure(list(abundance = abundance, history = NULL, env = env, traits = traits,
                 tree = attr(traits, "tree")), class = "mc_sim")
}

#' Simulate presences and absences from logistic responses
#'
#' The two-gradient simulation of Appendix C of Peres-Neto et al. (2012), after
#' Ives & Helmus (2011). The probability that species \eqn{j} occurs at site \eqn{t} along
#' gradient \eqn{x} is \eqn{\mathrm{logit}^{-1}(a_j + b_j x_t)}{plogis(a[j] + b[j] * x[t])},
#' where \eqn{a} is a normal deviate and the slope \eqn{b} evolves on the tree. With several
#' gradients, each with its own \eqn{a} and \eqn{b}, the probabilities multiply. A value drawn
#' for each site from
#' `reduction` then reduces them, which adds noise.
#'
#' Appendix C says that a species is present when a normally generated value is
#' smaller than its probability. Taken literally, a species with a probability
#' near zero is present half of the time, so the default is a uniform value
#' (a Bernoulli draw), and `draw = "normal"` follows the text.
#'
#' @param tree A `phylo` tree with branch lengths. Appendix C uses a fully
#'   balanced tree with 32 species.
#' @param gradients Value of the gradient at each site, or a list or data frame
#'   with one gradient per element, such as [logistic_gradients()]. Gradients are
#'   centred.
#' @param intercept_mean,intercept_sd Mean and standard deviation of `a`, each one finite
#'   number (the standard deviation 0 or more). Appendix C does
#'   not give these values, and the defaults are those of the code of Ives & Helmus (2011).
#' @param slope_sd Standard deviation of the slopes `b` among the species of the tree, one
#'   finite number, 0 or more, as in
#'   the code of Ives & Helmus (2011). Appendix C does not give this value. The slopes are
#'   rescaled to this sample standard deviation in each simulation, so with `lambda > 0` the
#'   variance of the Brownian process behind them is larger than `slope_sd^2`; a model that
#'   estimates that variance, such as a phylogenetic GLMM, should be compared with it and not
#'   with `slope_sd^2` (see `data-raw/validation_pglmm.R`).
#' @param lambda Pagel's lambda of the slopes, one number between 0 and 1.
#' @param reduction Range of the uniform distribution of the site reduction, two increasing
#'   numbers between 0 and 1.
#' @param draw Distribution of the value compared with each probability.
#' @return List of class `mc_sim` with `abundance`, a 0/1 matrix with one row per
#'   site and one column per species; `probability`, the matrix of probabilities;
#'   `env`, the gradients; and `traits`, a list with the matrices `intercept`
#'   and `slope`, with one row per species and one column per gradient; and `tree`.
#' @references
#' Ives, A. R., & Helmus, M. R. (2011). Generalized linear mixed models for
#' phylogenetic analyses of community structure. *Ecological Monographs*, 81,
#' 511--525. \doi{10.1890/10-1264.1}
#'
#' Peres-Neto, P. R., Leibold, M. A., & Dray, S. (2012). Assessing the effects
#' of spatial contingency and environmental filtering on metacommunity
#' phylogenetics. *Ecology*, 93, S14--S30. \doi{10.1890/11-0494.1}
#' @family simulate metacommunities
#' @examples
#' set.seed(1)
#' tr <- ape::compute.brlen(ape::stree(32, "balanced"), method = "Grafen")
#' simulate_logistic(tr, logistic_gradients(1)[c("x", "y")])
#' @export
simulate_logistic <- function(tree, gradients, intercept_mean = 0, intercept_sd = 0.5,
                              slope_sd = 1, lambda = 1, reduction = c(0.5, 1),
                              draw = c("uniform", "normal")) {
  draw <- match.arg(draw)
  check_tree(tree)
  check_number(intercept_mean, "intercept_mean")
  check_number(intercept_sd, "intercept_sd", lower = 0)
  check_number(slope_sd, "slope_sd", lower = 0)
  check_number(lambda, "lambda", lower = 0, upper = 1)
  check_reduction(reduction)
  grads <- if (is.list(gradients)) as.list(gradients) else list(gradients)
  check_gradients(grads, "gradients")
  sp <- tree$tip.label
  k <- length(sp)
  n <- length(grads[[1]])
  a <- vapply(grads, function(g) stats::rnorm(k, intercept_mean, intercept_sd), numeric(k))
  b <- vapply(grads, function(g) slope_sd * drop(scale(trait_bm(tree, lambda))), numeric(k))
  a <- matrix(a, k, dimnames = list(sp, names(grads)))
  b <- matrix(b, k, dimnames = list(sp, names(grads)))
  probability <- logistic_probability(grads, a, b)
  probability <- probability * stats::runif(n, reduction[1], reduction[2])
  value <- if (draw == "uniform") stats::runif(n * k) else stats::rnorm(n * k)
  abundance <- (value < probability) * 1L
  structure(list(abundance = abundance, history = NULL, probability = probability,
                 env = gradients, traits = list(intercept = a, slope = b), tree = tree),
            class = "mc_sim")
}

#' stops unless `reduction` holds two increasing numbers between 0 and 1
#' @noRd
check_reduction <- function(reduction) {
  bad <- !is.numeric(reduction) || length(reduction) != 2 || anyNA(reduction)
  bad <- bad || reduction[1] < 0 || reduction[2] > 1
  if (bad || reduction[1] > reduction[2]) {
    stop("`reduction` must be two increasing numbers between 0 and 1", call. = FALSE)
  }
  invisible(reduction)
}

#' probabilities of occurrence (sites x species): the product over the gradients of the logistic
#' responses with intercepts `a` and slopes `b` (species x gradients)
#' @noRd
logistic_probability <- function(grads, a, b) {
  n <- length(grads[[1]])
  sp <- rownames(a)
  probability <- matrix(1, n, nrow(a), dimnames = list(paste0("site", seq_len(n)), sp))
  for (g in seq_along(grads)) {
    x <- grads[[g]] - mean(grads[[g]])
    probability <- probability * stats::plogis(sweep(outer(x, b[, g]), 2, a[, g], "+"))
  }
  probability
}

#' Gradients of the seven scenarios of Peres-Neto et al. (2012)
#'
#' Two gradients on a transect, as in Appendix C of Peres-Neto et al. (2012).
#' Unless stated, `x` is evenly spaced on \[-15, 15\] and `y` is `x` in random
#' order, so that the two are independent.
#'
#' 1. The two gradients are equally important and independent.
#' 2. They are equally important and correlated: `y` is `x` plus a N(0, 1) error.
#' 3. They are independent, and `y` is less important: data come from `y`, and
#'    `y_test` is `y` with unit variance plus a N(0, 1) error. On the scale of `y` this
#'    error would have no effect, and with unit variance the results agree with Table 5.
#' 4. Neither is important: data come from scenario 1, and `x_test` and `y_test`
#'    are N(0, 1) deviates, to estimate the type I error.
#' 5. `y` has a broad spatial scale, the first Moran's eigenvector map (MEM), and `x` is
#'    in random order along the transect.
#' 6. `y` has an intermediate spatial scale, the third MEM, and `x` is as in scenario 5.
#' 7. `x` is the first MEM and `y` the third.
#'
#' MEMs are rescaled to \[-15, 15\].
#'
#' @param scenario Number of the scenario, one whole number from 1 to 7.
#' @param n_sites Number of sites, one whole number, at least 4 (8 for scenarios 5 to 7).
#' @return Data frame with one row per site: `x` and `y`, the gradients that
#'   generate the data, and `x_test` and `y_test`, the ones to analyse.
#' @references
#' Peres-Neto, P. R., Leibold, M. A., & Dray, S. (2012). Assessing the effects
#' of spatial contingency and environmental filtering on metacommunity
#' phylogenetics. *Ecology*, 93, S14--S30. \doi{10.1890/11-0494.1}
#' @family simulate metacommunities
#' @examples
#' set.seed(1)
#' head(logistic_gradients(6))
#' @export
logistic_gradients <- function(scenario, n_sites = 31) {
  check_count(scenario, "scenario", min = 1, max = 7)
  check_count(n_sites, "n_sites")
  minimum <- if (scenario >= 5) 8 else 4
  if (n_sites < minimum) {
    stop("scenario ", scenario, " needs at least ", minimum, " sites", call. = FALSE)
  }
  x <- seq(-15, 15, length.out = n_sites)
  y <- sample(x)
  to_range <- function(v) rescale(v, c(-15, 15))
  mem <- if (scenario >= 5) transect_mem(n_sites)
  switch(as.character(scenario),
    "2" = {
      y <- x + stats::rnorm(n_sites)
    },
    "5" = {
      x <- sample(x)
      y <- to_range(mem[, 1])
    },
    "6" = {
      x <- sample(x)
      y <- to_range(mem[, 3])
    },
    "7" = {
      x <- to_range(mem[, 1])
      y <- to_range(mem[, 3])
    }
  )
  test <- switch(as.character(scenario),
    "3" = list(x, drop(scale(y)) + stats::rnorm(n_sites)),
    "4" = list(stats::rnorm(n_sites), stats::rnorm(n_sites)),
    list(x, y)
  )
  data.frame(x = x, y = y, x_test = test[[1]], y_test = test[[2]])
}

#' stops unless the gradients in the list `x` are numeric, finite and of the same length
#' @noRd
check_gradients <- function(x, name) {
  ok <- length(x) >= 1 &&
    all(vapply(x, function(g) is.numeric(g) && length(g) >= 1 && all(is.finite(g)),
               logical(1)))
  if (!ok) {
    stop("`", name, "` must hold numeric gradients without missing or infinite values",
         call. = FALSE)
  }
  if (length(unique(lengths(x))) != 1) {
    stop("gradients of `", name, "` must have one value per site each", call. = FALSE)
  }
  invisible(x)
}

#' Moran's eigenvector maps of a regular transect, from the broadest scale: the
#' eigenvectors with positive eigenvalues of the doubly centred similarity
#' matrix, with distances above one step truncated to four steps
#' @noRd
transect_mem <- function(n) {
  d <- as.matrix(stats::dist(seq_len(n)))
  d[d > 1] <- 4
  s <- 1 - d^2 / max(d)^2
  diag(s) <- 0
  centring <- diag(n) - 1 / n
  e <- eigen(centring %*% s %*% centring, symmetric = TRUE)
  e$vectors[, e$values > 1e-8, drop = FALSE]
}
