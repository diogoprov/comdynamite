#' Divergence between populations in units of dispersal neighbourhoods
#'
#' Computes the wright of Richardson et al. (2014, Box 2), a measure of the divergence of a
#' trait between two populations relative to the dispersal of the organism, for every pair of
#' populations:
#' \deqn{w = \frac{|\bar x_1 - \bar x_2|}{d\, s_p},}{w = |xbar_1 - xbar_2| / (d s_p),}
#' where \eqn{\bar x_1}{xbar_1} and \eqn{\bar x_2}{xbar_2} are the mean traits of the two
#' populations, \eqn{s_p}{s_p} the pooled standard deviation within populations and \eqn{d}
#' the distance between them in dispersal neighbourhoods. The units of the wright are trait
#' standard deviations per neighbourhood.
#'
#' Wright's dispersal neighbourhood is a circle whose area is \eqn{k \pi \sigma^2}{k pi
#' sigma^2}, where \eqn{\sigma}{sigma} is the axial standard deviation of dispersal distances
#' and \eqn{k = 4} for a normal kernel, with lower values for leptokurtic kernels (equation I
#' of Richardson et al. 2014). Its radius is therefore \eqn{\sigma \sqrt k}{sigma sqrt(k)}, or
#' \eqn{2\sigma}{2 sigma} for a normal kernel, and the distance in neighbourhoods is taken here
#' as \eqn{d = D / (\sigma \sqrt k)}{d = D / (sigma sqrt(k))}, with \eqn{D} the distance
#' between the populations. This reading of Box 2 counts neighbourhoods by their radius, so
#' that \eqn{d < 1} means that the populations are closer than one neighbourhood radius,
#' which is the condition of microgeographic divergence given there; the article does not
#' write the formula for \eqn{d} explicitly. `microgeographic` marks the pairs with
#' \eqn{d < 1} and a significant difference of means.
#'
#' Richardson et al. (2014) defined the wright for genetically determined traits, and asked
#' also that the divergence be shown to be adaptive. With traits measured in the field, or
#' with the phenotypes of [sample_individuals()], which include plasticity, the result is a
#' phenotypic wright, and a significant difference is not evidence of adaptation by itself.
#' The value of \eqn{\sigma}{sigma} is rarely known for natural populations: giving several
#' values shows how the conclusion depends on it. In a simulation it can be computed from the
#' dispersal kernel with [kernel_sigma()]. In simulations with known dispersal (article "What
#' the wright can and cannot tell"), the size of the phenotypic wright did not identify
#' whether divergence came from local selection, plasticity or drift, since their ranking
#' changed with the dispersal kernel; the association between divergence and environmental
#' difference, given distance, separated them better.
#'
#' @param x Numeric vector with the trait of each individual, without missing values.
#' @param group Population of each individual, a vector of the same length as `x` (converted
#'   to character), in the same order or with the same names. Each population needs a row and a column of `dist` with its name.
#' @param dist Distances among populations: a square symmetric matrix with row and column names, or a
#'   `dist` object with labels, in the units of `sigma`.
#' @param sigma Axial standard deviation of dispersal distances, one or more positive numbers.
#'   With several, the result has one row per pair and value.
#' @param k Correction for the kurtosis of the kernel in the area of the neighbourhood, one
#'   positive number: 4 for a normal kernel, lower for leptokurtic ones.
#' @param pooling Which populations enter \eqn{s_p}{s_p}: `"pair"` (the default), the two
#'   populations of each pair, as in the haldane, or `"all"`, all the populations given.
#' @param test `"welch"` (the default) for a Welch two-sample t test of the difference of means
#'   of each pair, or `"none"`.
#' @param p_adjust Method of [stats::p.adjust()] for the p-values of all pairs, one string.
#' @param level Level at which an adjusted p-value counts as significant for
#'   `microgeographic`, one number between 0 and 1.
#' @return A data frame with one row per pair of populations (and value of `sigma`):
#'   `population_1`, `population_2`, `n_1` and `n_2` (individuals), `distance`, `difference`
#'   (the absolute difference of means), `s_p`, `difference_sd` (the difference in units of
#'   `s_p`), `sigma`, `d` (distance in neighbourhood radii), `w` (the wright), `p`,
#'   `p_adjusted` and `microgeographic`. The test needs two or more individuals in each
#'   population of the pair, with some variance in at least one, and gives `NA` otherwise or
#'   with `test = "none"`; `w` is `Inf`
#'   for populations at the same place that differ.
#' @references Richardson, J. L., Urban, M. C., Bolnick, D. I., & Skelly, D. K. (2014).
#'   Microgeographic adaptation and the spatial scale of evolution. *Trends in Ecology &
#'   Evolution*, 29, 165--176. \doi{10.1016/j.tree.2014.01.002}
#' @seealso [kernel_sigma()] for the \eqn{\sigma}{sigma} of a dispersal kernel.
#' @family trait variation among individuals
#' @examples
#' set.seed(1)
#' coords <- cbind(x = c(0, 0.5, 3), y = 0)
#' rownames(coords) <- c("A", "B", "C")
#' trait <- c(stats::rnorm(20, 10), stats::rnorm(20, 10.2), stats::rnorm(20, 12))
#' pond <- rep(rownames(coords), each = 20)
#' wright(trait, pond, stats::dist(coords), sigma = c(0.25, 1))
#' @export
wright <- function(x, group, dist, sigma, k = 4, pooling = c("pair", "all"),
                   test = c("welch", "none"), p_adjust = "BH", level = 0.05) {
  cite_method("wright")
  pooling <- match.arg(pooling)
  test <- match.arg(test)
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x))) {
    stop("`x` must be numeric, without missing or infinite values", call. = FALSE)
  }
  if (length(group) != length(x) || anyNA(group)) {
    stop("`group` needs one population per value of `x`, without missing values",
         call. = FALSE)
  }
  if (!is.numeric(sigma) || !length(sigma) || anyNA(sigma) || any(sigma <= 0) ||
      any(!is.finite(sigma))) {
    stop("`sigma` must be one or more positive numbers", call. = FALSE)
  }
  check_number(k, "k", lower = 0, open = TRUE)
  check_number(level, "level", lower = 0, upper = 1, open = TRUE)
  if (!is.character(p_adjust) || length(p_adjust) != 1 ||
      !p_adjust %in% stats::p.adjust.methods) {
    stop("`p_adjust` must be one of: ", toString(stats::p.adjust.methods), call. = FALSE)
  }
  if (inherits(dist, "dist")) dist <- as.matrix(dist)
  if (!is.matrix(dist) || !is.numeric(dist) || nrow(dist) != ncol(dist) ||
      is.null(rownames(dist)) || !identical(rownames(dist), colnames(dist))) {
    stop("`dist` must be a square numeric matrix, or a `dist` object, with the names of the ",
         "populations", call. = FALSE)
  }
  group <- as.character(group)[same_names_order(names(group), names(x))]
  pops <- unique(group)
  if (length(pops) < 2) stop("`group` needs two or more populations", call. = FALSE)
  if (!all(pops %in% rownames(dist))) {
    stop("`dist` lacks populations of `group`: ",
         toString(utils::head(setdiff(pops, rownames(dist)), 3)), call. = FALSE)
  }
  dist <- dist[pops, pops, drop = FALSE]
  if (anyNA(dist) || any(dist < 0)) {
    stop("`dist` must have no missing or negative distances", call. = FALSE)
  }
  if (!isSymmetric(dist)) stop("`dist` must be symmetric", call. = FALSE)
  values <- split(x, factor(group, pops))
  n <- lengths(values)
  means <- vapply(values, mean, numeric(1))
  ss <- vapply(values, function(v) sum((v - mean(v))^2), numeric(1))
  pooled_all <- sqrt(sum(ss) / sum(n - 1))
  pairs <- utils::combn(length(pops), 2)
  i <- pairs[1, ]
  j <- pairs[2, ]
  s_p <- if (pooling == "all") rep(pooled_all, length(i)) else sqrt((ss[i] + ss[j]) / (n[i] + n[j] - 2))
  p <- rep(NA_real_, length(i))
  if (test == "welch") {
    p <- vapply(seq_along(i), function(r) {
      a <- values[[i[r]]]
      b <- values[[j[r]]]
      if (length(a) < 2 || length(b) < 2 || (stats::var(a) == 0 && stats::var(b) == 0)) {
        return(NA_real_)
      }
      stats::t.test(a, b)$p.value
    }, numeric(1))
  }
  base <- data.frame(population_1 = pops[i], population_2 = pops[j],
                     n_1 = unname(n[i]), n_2 = unname(n[j]),
                     distance = dist[cbind(i, j)], difference = unname(abs(means[i] - means[j])),
                     s_p = unname(s_p), p = p,
                     p_adjusted = stats::p.adjust(p, p_adjust), stringsAsFactors = FALSE)
  base$difference_sd <- base$difference / base$s_p
  out <- do.call(rbind, lapply(sigma, function(s) {
    b <- base
    b$sigma <- s
    b$d <- b$distance / (s * sqrt(k))
    b$w <- ifelse(b$difference_sd == 0, 0, b$difference_sd / b$d)
    b
  }))
  out$microgeographic <- out$d < 1 & !is.na(out$p_adjusted) & out$p_adjusted < level
  cols <- c("population_1", "population_2", "n_1", "n_2", "distance", "difference", "s_p",
            "difference_sd", "sigma", "d", "w", "p", "p_adjusted", "microgeographic")
  out <- out[, cols]
  rownames(out) <- NULL
  out
}

#' Axial standard deviation of a dispersal kernel
#'
#' The axial standard deviation \eqn{\sigma}{sigma} of the dispersal distances of a kernel on
#' discrete sites, as used for Wright's dispersal neighbourhood in [wright()]. For emigrants
#' from site \eqn{s}, with probability \eqn{p_{st}}{p_st} of reaching site \eqn{t} at distance
#' \eqn{D_{st}}{D_st},
#' \deqn{\sigma_s = \sqrt{\frac{1}{n} \sum_t p_{st} D_{st}^2},}{sigma_s = sqrt(sum_t p_st
#' D_st^2 / n),}
#' with \eqn{n} the number of dimensions of the landscape: the mean squared distance of an
#' isotropic kernel in two dimensions is the sum of the variances along its two axes. For a
#' continuous isotropic kernel in two dimensions whose density falls as
#' \eqn{\exp(-r/a)}{exp(-r/a)} with distance \eqn{r}, \eqn{\sigma = \sqrt 3\, a}{sigma =
#' sqrt(3) a}, and for a Gaussian kernel with standard deviation \eqn{a} on each axis,
#' \eqn{\sigma = a}{sigma = a}. On a finite set of sites, emigrants from sites near an edge
#' cannot go beyond it, so their \eqn{\sigma}{sigma} is smaller, and a coarse grid does not
#' represent the kernel well near its centre; the value of interior sites of a fine grid
#' approaches the continuous one.
#'
#' @param kernel Square matrix of dispersal probabilities with source sites on rows, such as
#'   the result of [dispersal_kernel()]; rows are rescaled to sum to 1 and the diagonal is
#'   ignored, since emigrants leave their site.
#' @param dist Square matrix of distances among the same sites, or a `dist` object. Sites are
#'   matched by name when `kernel` and `dist` have names.
#' @param dimensions Number of dimensions of the landscape, 1 or 2.
#' @return A numeric vector with \eqn{\sigma}{sigma} for emigrants from each site, named as the
#'   rows of `kernel`.
#' @references Richardson, J. L., Urban, M. C., Bolnick, D. I., & Skelly, D. K. (2014).
#'   Microgeographic adaptation and the spatial scale of evolution. *Trends in Ecology &
#'   Evolution*, 29, 165--176. \doi{10.1016/j.tree.2014.01.002}
#' @family trait variation among individuals
#' @examples
#' grid <- expand.grid(x = seq(-10, 10, by = 0.5), y = seq(-10, 10, by = 0.5))
#' d <- as.matrix(stats::dist(grid))
#' centre <- which(grid$x == 0 & grid$y == 0)
#' # close to sqrt(3) for an exponential kernel with scale 1
#' kernel_sigma(dispersal_kernel(d, scale = 1), d)[centre]
#' @export
kernel_sigma <- function(kernel, dist, dimensions = 2) {
  if (inherits(dist, "dist")) dist <- as.matrix(dist)
  ok <- function(m) is.matrix(m) && is.numeric(m) && nrow(m) == ncol(m) && nrow(m) >= 2
  if (!ok(kernel) || !ok(dist) || nrow(kernel) != nrow(dist)) {
    stop("`kernel` and `dist` must be square numeric matrices for the same sites",
         call. = FALSE)
  }
  if (anyNA(kernel) || any(kernel < 0) || anyNA(dist) || any(dist < 0)) {
    stop("`kernel` and `dist` must have no missing or negative values", call. = FALSE)
  }
  if (!identical(dimensions, 1) && !identical(dimensions, 2) &&
      !identical(dimensions, 1L) && !identical(dimensions, 2L)) {
    stop("`dimensions` must be 1 or 2", call. = FALSE)
  }
  kernel <- square_by_site(kernel, rownames(kernel), "`kernel`", "the rows of `kernel`")
  dist <- square_by_site(dist, rownames(kernel), "`dist`", "`kernel`")
  diag(kernel) <- 0
  total <- rowSums(kernel)
  if (any(total == 0)) stop("every row of `kernel` needs a positive probability",
                            call. = FALSE)
  kernel <- kernel / total
  stats::setNames(sqrt(rowSums(kernel * dist^2) / dimensions), rownames(kernel))
}
