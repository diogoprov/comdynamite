#' Draw species trait values from their means and standard errors
#'
#' Traits such as body size are usually measured on a few individuals per species, some on one,
#' so a species mean carries measurement error. Drawing the value of each species from its mean
#' and standard error in each simulation propagates that error into a reference table of
#' [abc_table()], instead of treating the means as known. Use it inside `simulate`, for example
#' to give the emigration probability of each species from its body size by an allometric
#' relation, or the `optima`, `sigma` or `r_max` of [species_traits()].
#'
#' On the `"identity"` scale each value is drawn from a normal distribution with the mean and
#' the standard error of the species. On the `"log"` scale, for positive traits such as body
#' size, it is drawn from a lognormal distribution with the same mean and standard deviation:
#' \eqn{\log X \sim N(\mu, s^2)}{log X ~ N(mu, s^2)} with
#' \eqn{s^2 = \log(1 + (SE / m)^2)}{s^2 = log(1 + (SE / m)^2)} and
#' \eqn{\mu = \log m - s^2 / 2}{mu = log m - s^2 / 2}, so that the values stay positive and
#' their mean and standard deviation are the mean \eqn{m}{m} and the standard error.
#'
#' A species measured on one individual has no standard error. Its `se` is then `NA`, which
#' stops unless `se_missing` gives the value to use instead, such as the standard error of a
#' species with the median sample size, or 0 to keep its mean. These species are listed in the
#' attribute `"se_missing"` of the result.
#'
#' @param mean Numeric vector of species means, named by species. On the `"log"` scale every
#'   mean must be above 0.
#' @param se Numeric vector of standard errors, 0 or more, in the order of `mean` or named by
#'   species as `mean` is; `NA` for a species without one.
#' @param scale `"identity"` for normal draws or `"log"` for lognormal draws with the same mean
#'   and standard deviation.
#' @param se_missing Optional standard error, 0 or more, for the species whose `se` is `NA`.
#'   `NULL`, the default, stops if any `se` is `NA`.
#' @return Named numeric vector with one drawn value per species, in the order of `mean`, with
#'   the attribute `"se_missing"`: the names of the species whose standard error was
#'   `se_missing` (empty when none).
#' @family species traits
#' @examples
#' svl <- c(sp1 = 32.1, sp2 = 45.0, sp3 = 21.4)
#' svl_se <- c(sp1 = 0.8, sp2 = 2.5, sp3 = NA)  # sp3 was measured on one individual
#' set.seed(1)
#' size <- draw_trait_means(svl, svl_se, scale = "log", se_missing = 1.5)
#' size
#' # an allometric emigration probability, one per species, for simulate_metacommunity()
#' dispersal <- pmin(0.01 * (size / 30)^1.5, 1)
#' @export
draw_trait_means <- function(mean, se, scale = c("identity", "log"), se_missing = NULL) {
  scale <- match.arg(scale)
  if (!is.numeric(mean) || length(mean) == 0 || anyNA(mean) || any(!is.finite(mean))) {
    stop("`mean` must hold finite numbers", call. = FALSE)
  }
  if (is.null(names(mean)) || anyNA(names(mean)) || anyDuplicated(names(mean)) > 0) {
    stop("`mean` needs one value per species, named by species", call. = FALSE)
  }
  if (scale == "log" && any(mean <= 0)) {
    stop("On the \"log\" scale every `mean` must be above 0", call. = FALSE)
  }
  if (!is.numeric(se) && !all(is.na(se))) stop("`se` must be numeric", call. = FALSE)
  se <- as.numeric(se_by_species(se, mean))
  if (any(se < 0, na.rm = TRUE) || any(is.infinite(se))) {
    stop("`se` must hold finite numbers, 0 or more, or NA", call. = FALSE)
  }
  check_number(se_missing, "se_missing", lower = 0, null_ok = TRUE)
  missing <- is.na(se)
  if (any(missing)) {
    if (is.null(se_missing)) {
      stop("`se` is NA for ", paste(names(mean)[missing], collapse = ", "),
           "; give `se_missing` to use a standard error for them", call. = FALSE)
    }
    se[missing] <- se_missing
  }
  values <- if (scale == "identity") {
    stats::rnorm(length(mean), unname(mean), se)
  } else {
    # lognormal with the mean and standard deviation of the species (moment matching)
    s2 <- log1p((se / unname(mean))^2)
    exp(stats::rnorm(length(mean), log(unname(mean)) - s2 / 2, sqrt(s2)))
  }
  structure(stats::setNames(values, names(mean)), se_missing = names(mean)[missing])
}

#' the standard errors in the order of `mean`: unnamed in that order, or named as `mean`
#' @noRd
se_by_species <- function(se, mean) {
  if (is.null(names(se))) {
    if (length(se) != length(mean)) {
      stop("`se` needs one value per species of `mean`", call. = FALSE)
    }
    return(se)
  }
  if (!setequal(names(se), names(mean)) || length(se) != length(mean)) {
    stop("A named `se` needs the species of `mean`", call. = FALSE)
  }
  se[names(mean)]
}
