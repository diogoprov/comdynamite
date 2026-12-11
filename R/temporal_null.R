#' Null models for the temporal change in composition
#'
#' Tests whether the composition of the sites changes through time more, or less, than when
#' the same records are rearranged in time within each site. The statistics of the observed
#' series are compared with those of `n` rearranged series, which gives a standardised effect
#' size and a permutation p value for each statistic. Nothing moves between sites or between
#' species, so differences among sites and among species are kept by every algorithm.
#'
#' The three algorithms keep different parts of the data:
#'
#' * `"permute"` permutes the series of each species of each site in time, independently of
#'   the other species and sites. It keeps how often each species occurred in each site (and
#'   its abundances), and breaks the order of the steps, the temporal autocorrelation of each
#'   species and the co-occurrence of species in the same step. Its null hypothesis is that
#'   the records of a species in a site are exchangeable in time.
#' * `"shift"` rotates the series of each species of each site by an offset drawn with equal
#'   probability from 0 to the number of steps minus 1, independently, and what leaves at
#'   the end returns at the start. It keeps what `"permute"` keeps and also the order of
#'   the records of each species around the circle, and breaks the synchrony among species.
#'   Its null hypothesis is that the distribution of each series does not change under
#'   rotation, which holds for exchangeable series and for circular ones, such as whole
#'   seasonal cycles. It does not hold for a series that is autocorrelated but not
#'   circular: a rotation joins the two ends of the series and separates two neighbours, so
#'   every rotated series has one junction where it changes more than between true
#'   neighbours, and its first and last steps were neighbours in the observed series. The
#'   test then rejects far too often (see Validation).
#' * `"communities"` permutes the whole communities of each site in time, independently
#'   among sites. It keeps every community, and so the co-occurrence of species and all the
#'   dissimilarities among the steps of a site, and breaks only their order. It can only
#'   change statistics that depend on the order of the steps, such as the dissimilarity
#'   between two given steps, the path length, the net change and the directionality;
#'   statistics that treat the steps alike, such as the mean dissimilarity among all pairs of
#'   steps or the temporal coefficients of variation, are the same in every draw. The path
#'   length, the net change and the directionality are also the same for an order and its
#'   reverse.
#'
#' By default the statistics are the incidence-based ones of [summary_stats()]: the mean
#' over sites of the dissimilarity of each site between the `pairs` of steps (`sor_<a>_<b>`
#' or `jac_<a>_<b>`), and the mean path length, net change and directionality of the
#' trajectories of the sites (`traj_length`, `traj_net`, `traj_directionality`). As there,
#' two steps without species have no dissimilarity and are left out; `"permute"` and
#' `"shift"` change which steps of a site are empty, so the sites that enter a mean may differ
#' among draws. `statistic` replaces them with any function of the array.
#'
#' @section Number of steps:
#' With two steps, none of the algorithms can change an incidence dissimilarity between the
#' two: a species present in both, or in neither, stays so, and the others only swap steps,
#' which keeps the number of species shared and the sum of the two richnesses. The built-in
#' statistics therefore need three steps or more, and a `statistic` of the user two.
#'
#' With few steps there are few distinct rearrangements. For each site, `"communities"` has
#' at most \eqn{T!} orders of \eqn{T} steps (6 with three steps, 24 with four), and half of
#' them for the statistics that are the same for an order and its reverse; for each species
#' in each site, `"shift"` has at most \eqn{T} rotations, and `"permute"`
#' \eqn{T! / \prod_v m_v!}{T! / prod(m_v!)} orders, with \eqn{m_v} the number of steps with
#' the value \eqn{v} (for incidences, the number of ways of placing the presences: 3 with
#' one or two presences in three steps, 1 for a species always present or always absent).
#' The numbers multiply over sites, or over species and sites, and their logarithm is
#' returned in `log10_configurations`; identical communities and periodic series are counted
#' once. The smallest p value that can be reached is about one over this number: when it is
#' smaller than `n`, the function warns, since the draws then repeat the same few
#' rearrangements.
#'
#' @section Validation:
#' `data-raw/validation_temporal_null.R` reports the checks of the algorithms and the rates
#' of rejection below, at the 5% level with two-sided tests and 199 draws, for 20 sites and
#' 15 species (simulated data, 500 or 1000 data sets per case).
#'
#' With series exchangeable in time (each species present in each step of a site with its
#' own constant probability, 6 steps), the rate of rejection of the three algorithms was
#' 0.044 to 0.055 for the dissimilarity between two consecutive steps, the path length, the
#' net change and the directionality. With a third of the species of each site arriving or
#' leaving for good, the net change and the directionality were above the null in every
#' data set, for the three algorithms.
#'
#' With autocorrelated series (two-state Markov chains with a lag-1 autocorrelation of 0.6,
#' 12 steps, no trend), `"permute"` and `"communities"` rejected in nearly every data set for
#' the path length and the directionality (0.71 to 0.77 for the net change): a rejection
#' means that the records are not exchangeable in time, which autocorrelation alone
#' produces, and not that there is a trend. `"shift"` kept the nominal level when the chains
#' were circular (0.036 to 0.061), and not when they were not: 0.13 for the dissimilarity
#' between two consecutive steps, and 0.99 or more for the path length, the net change and
#' the directionality; with 24 steps, 0.08, 0.95, 1.00 and 0.72. None of the three
#' algorithms therefore gives a test of trend with a nominal error rate for series that are
#' autocorrelated and not circular.
#'
#' @param x An array of sites x species x steps, an [mc_data()] object with `series` or an
#'   `mc_sim` with `history`, with abundances or incidences.
#' @param algorithm `"permute"`, `"shift"` or `"communities"`; see Details.
#' @param statistic `NULL` (the default) for the built-in statistics, or a function that
#'   takes an array like `x` and returns a numeric vector, with the same length (and names,
#'   if any) for every array.
#' @param n Number of null draws, one whole number, 1 or more.
#' @param pairs Pairs of steps for the built-in dissimilarities, as `temporal_pairs` of
#'   [summary_stats()]: `"consecutive"` (the default), `"all"` or a matrix with two columns
#'   of positions or names of steps.
#' @param index `"sorensen"` (the default) or `"jaccard"`, the dissimilarity of the built-in
#'   statistics.
#' @param alternative `"two.sided"` (the default), `"greater"` or `"less"`: the side of the
#'   p value.
#' @return A list of class `temporal_null` with `table`, a data frame with one row per
#'   statistic and the columns `statistic`, `observed`, `null_mean`, `null_sd`, `ses` (the
#'   observed value minus the mean of the null draws, over their standard deviation; `NA`
#'   when they do not vary), `p` and `n` (the draws in which the statistic was defined);
#'   `null`, a matrix with one row per draw and one column per statistic; and `algorithm`,
#'   `alternative`, `steps` and `log10_configurations`. The p value counts the observed
#'   value among the draws: for `"greater"`, the number of draws equal to or greater than the
#'   observed value plus 1, over the number of draws plus 1; for `"less"`, the same with the
#'   draws equal to or smaller; and for `"two.sided"`, twice the smaller of the two, at most
#'   1. Values within `sqrt(.Machine$double.eps)` of the observed one count as equal.
#' @seealso [summary_stats()] for the statistics; [torus_permutations()] and
#'   [env_surrogates()] for null models in space.
#' @family restricted null models
#' @examples
#' # 12 sites in which a third of the species arrive or leave for good (simulated)
#' set.seed(1)
#' series <- array(rbinom(12 * 10 * 6, 1, 0.4), c(12, 10, 6))
#' for (site in 1:12) for (species in 1:3) {
#'   series[site, species, ] <- as.numeric(1:6 > sample(5, 1))
#' }
#' temporal_null(series, "permute", n = 199)
#' # only the order of the communities
#' temporal_null(series, "communities", n = 199, pairs = rbind(c(1, 6)))
#' # a statistic of the user: change in mean richness from the first to the last step
#' gain <- function(a) c(gain = mean(rowSums(a[, , 6] > 0) - rowSums(a[, , 1] > 0)))
#' temporal_null(series, "shift", statistic = gain, n = 199)$table
#' @export
temporal_null <- function(x, algorithm = c("permute", "shift", "communities"), statistic = NULL,
                          n = 999, pairs = "consecutive", index = c("sorensen", "jaccard"),
                          alternative = c("two.sided", "greater", "less")) {
  algorithm <- match.arg(algorithm)
  index <- match.arg(index)
  alternative <- match.arg(alternative)
  check_count(n, "n")
  series <- temporal_series(x)
  steps <- dim(series)[3]
  if (is.null(statistic)) {
    if (steps < 3) {
      stop("the built-in statistics need 3 steps or more: with 2, no algorithm changes the ",
           "incidence dissimilarity between them", call. = FALSE)
    }
    pairs <- step_pairs(pairs, dimnames(series)[[3]] %||% seq_len(steps), "pairs")
    statistic <- function(series) {
      out <- incidence_stats(series, pairs, index, NULL, TRUE)
      out[!endsWith(names(out), "_undefined")]
    }
  } else if (!is.function(statistic)) {
    stop("`statistic` must be NULL or a function of the array", call. = FALSE)
  } else if (steps < 2) {
    stop("`x` needs 2 steps or more", call. = FALSE)
  }
  observed <- null_statistic(statistic, series)
  configurations <- null_configurations(series, algorithm)
  if (configurations < log10(n)) {
    warning("there are only ", format(round(10^configurations)), " distinct null configurations",
            " for `n` = ", n, ": the draws repeat them, and p cannot be smaller than about 1 / ",
            format(round(10^configurations)), call. = FALSE)
  }
  null <- matrix(NA_real_, n, length(observed), dimnames = list(NULL, names(observed)))
  for (draw in seq_len(n)) {
    null[draw, ] <- null_statistic(statistic, temporal_draw(series, algorithm), observed)
  }
  table <- data.frame(statistic = names(observed), observed = unname(observed),
                      null_summary(observed, null, alternative), row.names = NULL)
  structure(list(table = table, null = null, algorithm = algorithm, alternative = alternative,
                 steps = steps, log10_configurations = configurations),
            class = "temporal_null")
}

#' @export
print.temporal_null <- function(x, digits = 3, ...) {
  cat("Null model for temporal change: \"", x$algorithm, "\", ", nrow(x$null), " draws, ",
      x$steps, " steps, ", x$alternative, " p\n", sep = "")
  shown <- x$table
  numeric_columns <- vapply(shown, is.numeric, logical(1))
  shown[numeric_columns] <- lapply(shown[numeric_columns], signif, digits)
  print(shown, row.names = FALSE)
  invisible(x)
}

#' The array of sites x species x steps of an array, an mc_data or an mc_sim
#' @noRd
temporal_series <- function(x) {
  if (inherits(x, "mc_data")) x <- x$series
  if (inherits(x, "mc_sim")) x <- x$history
  if (length(dim(x)) != 3 || !(is.numeric(x) || is.logical(x))) {
    stop("`x` must be an array of sites x species x steps, an `mc_data` with `series` or an ",
         "`mc_sim` with `history`", call. = FALSE)
  }
  if (anyNA(x)) stop("`x` has missing values", call. = FALSE)
  if (any(dim(x) == 0)) stop("`x` needs sites, species and steps", call. = FALSE)
  x
}

#' The statistics of one array as a named numeric vector; with `like`, they must have the
#' length of the observed ones
#' @noRd
null_statistic <- function(statistic, series, like = NULL) {
  out <- statistic(series)
  if (!is.numeric(out) || !length(out) || (!is.null(like) && length(out) != length(like))) {
    stop("`statistic` must return a numeric vector with the same length for every array",
         call. = FALSE)
  }
  if (is.null(names(out))) names(out) <- paste0("stat", seq_along(out))
  out
}

#' One null array: the series of each species of each site permuted or rotated in time, or
#' the communities of each site permuted in time
#' @noRd
temporal_draw <- function(series, algorithm) {
  steps <- dim(series)[3]
  if (algorithm == "communities") {
    out <- series
    for (site in seq_len(dim(series)[1])) out[site, , ] <- series[site, , sample.int(steps)]
    return(out)
  }
  flat <- matrix(series, ncol = steps)  # one row per site and species
  rows <- nrow(flat)
  if (algorithm == "permute") {
    by_series <- t(flat)  # one column per series
    moved <- order(rep(seq_len(rows), each = steps), stats::runif(length(flat)))
    flat <- t(matrix(by_series[moved], steps))
  } else {
    offset <- sample.int(steps, rows, replace = TRUE) - 1
    from <- (outer(-offset, seq_len(steps) - 1, "+") %% steps) + 1
    flat <- matrix(flat[cbind(rep(seq_len(rows), steps), as.vector(from))], rows)
  }
  array(flat, dim(series), dimnames(series))
}

#' log10 of the number of distinct null arrays of an algorithm
#' @noRd
null_configurations <- function(series, algorithm) {
  steps <- dim(series)[3]
  if (algorithm == "communities") {
    each <- vapply(seq_len(dim(series)[1]), function(site) {
      communities <- apply(matrix(series[site, , ], ncol = steps), 2, paste, collapse = " ")
      lfactorial(steps) - sum(lfactorial(table(communities)))
    }, numeric(1))
    return(sum(each) / log(10))
  }
  flat <- matrix(series, ncol = steps)
  if (algorithm == "permute") {
    each <- lfactorial(steps) - apply(flat, 1, function(values) sum(lfactorial(table(values))))
    return(sum(each) / log(10))
  }
  period <- rep(steps, nrow(flat))
  for (lag in rev(seq_len(steps - 1))) {
    same <- !rowSums(flat != flat[, c(seq_len(steps)[-seq_len(lag)], seq_len(lag)), drop = FALSE])
    period[same] <- lag
  }
  sum(log10(period))
}

#' Mean, sd, SES and p of each statistic from the matrix of null draws
#' @noRd
null_summary <- function(observed, null, alternative) {
  tolerance <- sqrt(.Machine$double.eps)
  valid <- colSums(is.finite(null))
  centred <- sweep(null, 2, observed)
  greater <- (colSums(centred >= -tolerance, na.rm = TRUE) + 1) / (valid + 1)
  less <- (colSums(centred <= tolerance, na.rm = TRUE) + 1) / (valid + 1)
  p <- switch(alternative, greater = greater, less = less,
              two.sided = pmin(1, 2 * pmin(greater, less)))
  null_mean <- apply(null, 2, mean_or_na)
  null_sd <- apply(null, 2, function(values) {
    values <- values[is.finite(values)]
    if (length(values) > 1) stats::sd(values) else NA_real_
  })
  ses <- (observed - null_mean) / null_sd
  ses[!is.finite(ses)] <- NA_real_
  p[!is.finite(observed) | !valid] <- NA_real_
  data.frame(null_mean = unname(null_mean), null_sd = unname(null_sd), ses = unname(ses),
             p = unname(p), n = unname(valid))
}
