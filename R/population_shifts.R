# Estimation of local adaptation and character displacement from the means of populations,
# with diagnostics of the width of the competition kernel and a parametric bootstrap.

#' Local adaptation and character displacement from population means
#'
#' Estimates how far the populations of a species follow the environment of their site and
#' how far co-occurring species push them apart, by fitting both terms of the model of
#' [sample_individuals()] at once to the means of the populations:
#'
#' \deqn{m_{ij} = a_j + h E_i + c \sum_k p_{ik} (m_{ij} - m_{ik})
#'   \exp\left(-\frac{(m_{ij} - m_{ik})^2}{2 w^2}\right),}{m_ij = a_j + h E_i +
#'   c sum_k p_ik (m_ij - m_ik) exp(-(m_ij - m_ik)^2 / (2 w^2)),}
#'
#' where \eqn{m_{ij}}{m_ij} is the mean of species \eqn{j} at site \eqn{i}, \eqn{a_j}{a_j} a
#' constant of the species, \eqn{E_i}{E_i} the environment of the site and
#' \eqn{p_{ik}}{p_ik} the relative abundance of species \eqn{k} at the site. In
#' [sample_individuals()], \eqn{a_j = (1 - h) \theta_j}{a_j = (1 - h) theta_j}, `h` is
#' `local_adaptation`, `c` is `displacement` and `w` is `displacement_width`. The constants of
#' the species are removed by centring each variable within species, and `h` and `c` are the
#' coefficients of a regression through the origin; `w`, when not given, is the value of a
#' grid that leaves the smallest residual sum of squares.
#'
#' Local adaptation alone moves the populations of a species along the environment, and
#' displacement alone moves them away from the species they meet. The two leave different
#' signatures, but each term alone picks up part of the other: the slope of population means on
#' the environment falls when displacement pulls co-occurring populations apart, and the
#' spread of a site rises with displacement and falls with local adaptation. Fitting both
#' terms together separates them when populations of the same species meet different
#' environments and different competitors. The approach follows the advice of Goldberg & Lande
#' (2006) and Adams & Collyer (2007) to judge divergence among sympatric species after the
#' variation of the trait along the environment is accounted for, here with the strength of
#' competition at each site in place of a contrast between sympatry and allopatry.
#'
#' With several columns in `env`, each environmental variable gets its own coefficient
#' (\eqn{h E_i} becomes \eqn{\sum_v h_v E_{iv}}{sum_v h_v E_iv}). With `species_slopes = TRUE`
#' each species gets its own slope on each variable; the table then gives their unweighted mean
#' and the attribute `species_slopes` the slope of each species.
#'
#' @section Competitors that were not measured:
#' By default the competitors of a population are the other populations measured at its site,
#' weighted by `abundance`. Species that occur at a site but were not measured are then left
#' out of the push and bias `c`. With `community`, a matrix of abundances (sites in rows,
#' species in columns, with names as in `individuals`), every species present at a site pushes,
#' with its share of the abundance of the site. A species not measured at a site enters with
#' the mean of its populations measured elsewhere, moved along the gradient by the fitted slopes
#' (with `species_slopes`, their mean over species)
#' times the difference between the environment of the site and the mean environment of the
#' sites where the species was measured (the model is fitted once with the plain means, then
#' again with the moved ones). Species never measured have no trait value and are left out,
#' with a warning, of both the push and the total abundance of the site that sets the shares.
#' Populations measured at a site where `community` gives
#' them a smaller abundance than the number of individuals measured (such as zero, when the
#' census and the measurements come from different visits) take that number as abundance.
#'
#' @section Sampling error:
#' The mean of a population enters both sides of the equation, so its sampling error would
#' correlate the push of competitors with the response and inflate `c`. The individuals of each
#' population are therefore split at random in two halves (so the estimates change slightly
#' with the seed of the random number generator): the response is the
#' mean of one half, and the own mean in the push is that of the other half (competitors enter
#' with their full means). Both assignments are stacked in one fit. Only populations with at
#' least two individuals, of species with at least two such populations, enter as responses;
#' all populations enter as competitors. Sampling error left in the push still biases `c`
#' toward zero, more so with few individuals per population and with strong displacement:
#' strongly displaced populations sit in the tail of the kernel of their competitors, where the
#' push is small but its sampling error is not.
#'
#' Deviations of whole populations from the model (from genetic drift or unmeasured
#' environmental variables) are not removed by the split: they enter the own mean in the push
#' and the response alike, so `c` is biased even when there is no displacement. A deviation
#' \eqn{\delta}{delta} of a population changes its push from a competitor at distance \eqn{g}
#' by about \eqn{\delta \exp(-g^2 / (2 w^2)) (1 - g^2 / w^2)}{delta exp(-g^2 / (2 w^2))
#' (1 - g^2 / w^2)}: the bias is upward when most competitors are closer than `w` in trait (a
#' wide kernel) and downward when most are farther (a narrow one). It grows with the variance of
#' the deviations and does not shrink with more individuals per population. The bootstrap
#' reproduces this bias, so `p_displacement` and `displacement_corrected` account for it, but
#' the raw `displacement` does not.
#'
#' @section Width of the kernel:
#' Without displacement the width is not identified: the residual sum of squares changes little
#' along the grid, and a narrow kernel, which acts on few pairs of populations, can give a value
#' of `c` far from zero, of either sign. The grid runs from the larger of one eighth of the
#' median standard deviation of population means within sites and the pooled standard
#' deviation within populations (a kernel narrower than the spread of individuals mostly fits
#' sampling noise), but no higher than that median, to four times the median, and is refined by
#' [stats::optimize()] around its best value, on the logarithm of the width and with the
#' default tolerance of `optimize()`, since the residual sum of squares is flat near its
#' minimum and a finer width would not change `c` beyond its sampling error. A warning is given
#' when the best width stays at
#' one of the ends of the grid after the refinement or when the residual sum of squares changes
#' by less than 5% along the grid; `plot()` shows the profile of
#' the fit and of the estimates along the width. Fix `width` from independent knowledge of the
#' niche widths when it is not identified.
#'
#' @section Bootstrap:
#' With `n_boot > 0`, new data are simulated with the design of the data (the same sites,
#' species, environment, abundances and numbers of individuals per population), with the
#' within-population standard deviation of the data, and refitted as the data were (with the
#' same `width`, estimated or fixed). The species constants, slopes and population-level
#' standard deviation of the simulations come from a fit: the constants are the means within
#' species of the populations that enter as responses, and the variance of populations is the
#' root of a moment equation in which each squared residual is net of the sampling variance of
#' its mean and weighted by the inverse square of its expected value, so that means of few
#' individuals weigh little (solved by fixed-point iteration to a relative change below
#' \eqn{10^{-8}}{1e-8}, at most 50 iterations, which is ample for one parameter; in the fitted set, the sampling variance is scaled by
#' \eqn{(1 - c_0 D_j)^2}{(1 - c_0 D_j)^2}, with \eqn{D_j}{D_j} the derivative of the push on a
#' population with respect to its own mean, since the sampling error of the mean also enters
#' the push removed from it). Two sets are simulated:
#' * without displacement (`c = 0`), from the fit without displacement (the slopes of the full
#'   fit carry its error into the residuals, inflate the variance of populations and with it
#'   the bias of `c` under the null), which gives `p_displacement`, the two-sided p-value of
#'   `c` with the width chosen anew in each simulation, so that the choice of the width is
#'   accounted for. The p-value is \eqn{(1 + r) / (1 + n)}{(1 + r) / (1 + n)}, with `r` of `n`
#'   simulations at least as far from the mean of the simulations as the estimate, since that mean is not zero when sampling error or
#'   deviations of populations bias `c`;
#' * from the full fit, with its push removed from the means before they are displaced again,
#'   at \eqn{c_0 = \max(\hat c, 0)}{c_0 = max(c_hat, 0)} (the model of [sample_individuals()]
#'   has no attraction; with \eqn{\hat c \le 0}{c_hat <= 0} this set is the null set and its
#'   slopes those of the fit without displacement), which give a first-order bias correction of
#'   `c`, `displacement_corrected` (\eqn{\hat c - (\bar c^* - c_0)}{c_hat - (mean(c*) - c_0)}),
#'   and basic bootstrap intervals for `c` and for the slopes (\eqn{\hat\theta -
#'   (q^*_{1 - \alpha/2} - \theta_0)}{theta_hat - (q*(1 - alpha/2) - theta_0)} to
#'   \eqn{\hat\theta - (q^*_{\alpha/2} - \theta_0)}{theta_hat - (q*(alpha/2) - theta_0)}, with
#'   \eqn{\theta_0}{theta_0} the value that generated the simulations).
#'
#' The correction and the intervals assume that the bias does not change with `c` near the
#' estimate; it does change with strong displacement and with deviations of whole populations,
#' so the intervals of `c` cover the true value less often than `level`. The correction removes
#' most of the attenuation of `c` by sampling error when `w` is well identified; when it is not,
#' the intervals are wide and the p-value is the better guide. The test is somewhat
#' conservative: the null simulations take the variance of populations, which sets the bias of
#' `c`, from the same data as the estimate, so their centre follows it, and in simulations with
#' no displacement the test rejected at the 5% level in about 2--3% of data sets. Results change
#' with the seed of
#' the random number generator. The simulated values are in the attribute `bootstrap`, whose
#' own attribute `population_sd` gives the population-level standard deviation of each set.
#'
#' @param individuals Data frame with one row per individual, such as from
#'   [sample_individuals()].
#' @param trait,site,species Names of the columns with the trait value, the site and the
#'   species. One character string each.
#' @param env Names of one or more columns with the environment of the site (a character
#'   vector without repeats): one value for all individuals of a site.
#' @param abundance Name of the column with the abundance of the population (one character
#'   string), the same for all its individuals, 0 or more, and not 0 for every population of
#'   a site; not used with `community`, and may then be `NULL`.
#' @param width Width `w` of the competition kernel (one or more finite numbers greater than 0);
#'   `NULL` (the default) chooses it from the
#'   grid described in the section on the width. `c` is estimated at that width, and the two
#'   trade off when data are few.
#' @param species_slopes Give each species its own slope on each environmental variable? `TRUE`
#'   or `FALSE`.
#' @param community Optional matrix or data frame of abundances, sites in rows and species in
#'   columns, so that species present but not measured also push (see the section on
#'   competitors).
#' @param n_boot Number of parametric bootstrap simulations (0, the default, for none). One whole
#'   number, 0 or more.
#' @param level Confidence level of the bootstrap intervals. One number between 0 and 1, both
#'   excluded.
#' @return An object of class `population_shifts`: a data frame with one row and the columns
#'   `local_adaptation` (`h`; with several variables, `local_adaptation_<variable>`),
#'   `displacement` (`c`), `width` (`w`), `r_squared` (of the fit within species),
#'   `n_populations` and `n_species` (that entered as responses). With `n_boot > 0` it also has
#'   `displacement_corrected`, `displacement_low`, `displacement_high`, `p_displacement` and,
#'   for each slope, `_low` and `_high` columns. The attribute `profile` holds, for each width
#'   tried, the residual sum of squares, \eqn{R^2} and the estimates; the attribute `model`
#'   holds the regression at the chosen width, one row per half-sample mean of a population
#'   (`site`, `species`, `half`), with the `response` and `fitted` values and the `residual`,
#'   all centred within species. Methods: [coef()][coef.population_shifts], `confint()` and
#'   `vcov()` (from the bootstrap, with `n_boot > 0`), `nobs()`, `fitted()` and `residuals()`.
#' @references Adams, D. C., & Collyer, M. L. (2007). Analysis of character divergence along
#'   environmental gradients and other covariates. *Evolution*, 61, 510--515.
#'   \doi{10.1111/j.1558-5646.2007.00063.x}
#'
#'   Goldberg, E. E., & Lande, R. (2006). Ecological and reproductive character displacement on
#'   an environmental gradient. *Evolution*, 60, 1344--1357. \doi{10.1554/05-696.1}
#' @seealso [sample_individuals()], [tstats()] with `null_ip = "species"`.
#' @family trait variation among individuals
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' set.seed(1)
#' tree <- treeshapesim::sim_tree_shape(20)
#' sim <- simulate_metacommunity(landscape_implicit(15), species_traits(tree),
#'                               competition_matrix(tree, "none"), n_steps = 100,
#'                               seed_steps = 1:5)
#' ind <- sample_individuals(sim, n = 20, local_adaptation = 0.5, displacement = 2)
#' fit <- population_shifts(ind, n_boot = 19)
#' fit
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(fit)
#' @param na_action What to do with missing values: rows with a missing value in the trait,
#'   site, species, environment or abundance column are left out, with a message giving their
#'   number (`"omit"`, the default), or the function stops (`"fail"`).
#' @export
population_shifts <- function(individuals, trait = "trait", site = "site", species = "species",
                              env = "env", abundance = "abundance", width = NULL,
                              species_slopes = FALSE, community = NULL, n_boot = 0,
                              level = 0.95, na_action = c("omit", "fail")) {
  cite_method("population_shifts")
  na_action <- match.arg(na_action)
  check_shifts_arguments(trait, site, species, env, abundance, species_slopes, n_boot, level,
                         width, community)
  columns <- c(trait, site, species, env, if (is.null(community)) abundance)
  check_data_columns(individuals, columns)
  env_cols <- paste0(".env", seq_along(env))
  d <- shifts_data(individuals, columns, env, env_cols, is.null(community), na_action)
  if (!is.null(community)) community <- check_community(community, d)
  slope_names <- if (length(env) == 1) "local_adaptation" else
    paste0("local_adaptation_", env)
  prep <- shifts_prepare(d, env_cols, community, warn = TRUE)
  fit <- shifts_fit_full(prep, width, species_slopes, slope_names)
  prep <- fit$prep
  if (is.null(width)) warn_weak_width(fit)
  if (anyNA(fit$table[slope_names])) {
    warning("`env` does not vary among the sites of any species: its slope is NA",
            call. = FALSE)
  }
  out <- fit$table
  if (n_boot > 0) out <- shifts_bootstrap(out, fit, prep, d, env_cols, community, width,
                                         species_slopes, slope_names, n_boot, level)
  attr(out, "profile") <- fit$profile
  attr(out, "model") <- fit$model
  if (n_boot > 0) attr(out, "level") <- level
  if (species_slopes) attr(out, "species_slopes") <- fit$species_slopes
  if (n_boot > 0) attr(out, "bootstrap") <- attr(out, "draws")
  attr(out, "draws") <- NULL
  if (is.null(width) && isTRUE(prep$within_sd > prep$spread / 8)) {
    attr(out, "floor") <- prep$floor
  }
  class(out) <- c("population_shifts", class(out))
  out
}

#' warns when the profile of the fit (from shifts_fit()) identifies the width of the kernel
#' poorly: the best width at an end of the grid, or a flat residual sum of squares
#' @noRd
warn_weak_width <- function(fit) {
  if (!is.na(fit$table$displacement) && (fit$boundary || fit$flat)) {
    why <- c(if (fit$boundary) "the best width is at an end of the grid",
             if (fit$flat) sprintf("the residual sum of squares changes by %.1f%% along the grid",
                                   100 * fit$rss_change))
    warning(paste(why, collapse = " and "), ": `w` and `c` are poorly identified; see ",
            "plot(), give `width` or use `n_boot`", call. = FALSE)
  }
  invisible(NULL)
}

#' checks the arguments of population_shifts() other than the data
#' @noRd
check_shifts_arguments <- function(trait, site, species, env, abundance, species_slopes,
                                   n_boot, level, width, community) {
  check_string(trait, "trait")
  check_string(site, "site")
  check_string(species, "species")
  check_column_names(env, "env")
  if (anyDuplicated(env)) stop("`env` has repeated names", call. = FALSE)
  check_string(abundance, "abundance", null_ok = TRUE)
  check_flag(species_slopes, "species_slopes")
  check_count(n_boot, "n_boot", min = 0)
  check_number(level, "level", 0, 1, open = TRUE)
  bad_width <- !is.null(width) && (!is.numeric(width) || length(width) == 0 ||
                                     !all(is.finite(width)) || any(width <= 0))
  if (bad_width) {
    stop("`width` must be one or more finite numbers greater than 0, or NULL", call. = FALSE)
  }
  if (is.null(community) && is.null(abundance)) {
    stop("give the `abundance` column or a `community` matrix", call. = FALSE)
  }
  invisible(NULL)
}

#' the rows of `individuals` without missing values in `columns`, with the columns renamed to
#' trait, site, species, .env1, .env2, ... and abundance (when `with_abundance`), after checking
#' their types and that the environmental variables are not collinear
#' @noRd
shifts_data <- function(individuals, columns, env, env_cols, with_abundance, na_action) {
  d <- individuals[handle_missing(individuals[columns], na_action,
                                  paste0("`", paste(columns, collapse = "`, `"), "`")),
                   columns]
  names(d) <- c("trait", "site", "species", env_cols, if (with_abundance) "abundance")
  numeric_cols <- c("trait", env_cols, if (with_abundance) "abundance")
  if (!all(vapply(d[numeric_cols], is.numeric, logical(1)))) {
    stop("trait, environment and abundance must be numeric", call. = FALSE)
  }
  d$site <- as.character(d$site)
  d$species <- as.character(d$species)
  check_one_value(d, env_cols, d$site, "`env`", "site")
  if (with_abundance) {
    if (any(d$abundance < 0) || any(is.infinite(d$abundance))) {
      stop("`abundance` must hold non-negative numbers", call. = FALSE)
    }
    check_one_value(d, "abundance", paste(d$site, d$species, sep = "\r"), "`abundance`",
                    "population")
    check_site_abundance(d$abundance, d$site)
  }
  if (length(env) > 1) {
    site_env <- d[!duplicated(d$site), env_cols, drop = FALSE]
    names(site_env) <- env
    check_collinear(cbind(`(Intercept)` = 1, as.matrix(site_env)), "`env`")
  }
  d
}

#' stops unless each of the `columns` of `d` has a single value in each `group`
#' @noRd
check_one_value <- function(d, columns, group, name, unit) {
  first <- match(group, group)
  for (column in columns) {
    if (any(d[[column]] != d[[column]][first])) {
      stop(name, " must be the same for all individuals of a ", unit, call. = FALSE)
    }
  }
  invisible(NULL)
}

#' checks the community matrix and returns it as a numeric matrix
#' @noRd
check_community <- function(community, d) {
  community <- as.matrix(community)
  if (!is.numeric(community) || anyNA(community) || any(community < 0)) {
    stop("`community` must hold non-negative numbers without missing values", call. = FALSE)
  }
  if (is.null(rownames(community)) || is.null(colnames(community))) {
    stop("`community` needs site names as row names and species names as column names",
         call. = FALSE)
  }
  absent <- setdiff(unique(d$site), rownames(community))
  if (length(absent) > 0) {
    stop("`community` has no row for site ", toString(absent), call. = FALSE)
  }
  absent <- setdiff(unique(d$species), colnames(community))
  if (length(absent) > 0) {
    stop("`community` has no column for species ", toString(absent),
         call. = FALSE)
  }
  community
}

#' populations, the two random halves, the competitors of each site and the scales of the trait
#' @noRd
shifts_prepare <- function(d, env_cols, community, warn = FALSE) {
  label <- paste(d$site, d$species, sep = "\r")
  first <- !duplicated(label)
  pops <- d[first, c("site", "species", env_cols), drop = FALSE]
  pid <- match(label, label[first])
  n_pops <- nrow(pops)
  pops$n <- tabulate(pid, n_pops)
  pops$mean <- group_mean(d$trait, pid, n_pops)
  odd <- stats::ave(stats::runif(length(pid)), pid, FUN = function(u) rank(u) %% 2) == 1
  halves <- cbind(group_mean(d$trait[odd], pid[odd], n_pops),
                  group_mean(d$trait[!odd], pid[!odd], n_pops))
  deviation <- d$trait - pops$mean[pid]
  pooled <- pops$n[pid] > 1
  within_sd <- if (any(pooled)) {
    sqrt(sum(deviation[pooled]^2) / (sum(pooled) - sum(pops$n > 1)))
  } else NA_real_
  species_mean <- tapply(pops$mean, pops$species, mean)
  # mean environment of the sites where each species was measured
  species_env <- matrix(vapply(env_cols, function(v) {
    as.vector(tapply(pops[[v]], pops$species, mean)[names(species_mean)])
  }, numeric(length(species_mean))), length(species_mean),
  dimnames = list(names(species_mean), env_cols))
  sites <- unique(pops$site)
  members <- lapply(sites, shifts_members, pops = pops, abundance = d$abundance[first],
                    community = community, species_mean = species_mean,
                    species_env = species_env, env_cols = env_cols)
  warn_never_measured(community, sites, names(species_mean), warn)
  for (k in seq_along(members)) {
    total <- sum(members[[k]]$share) + sum(members[[k]]$ext_share)
    members[[k]]$share <- members[[k]]$share / total
    members[[k]]$ext_share <- members[[k]]$ext_share / total
  }
  spread <- stats::median(vapply(members, function(m) {
    if (length(m$ix) < 2) NA_real_ else stats::sd(pops$mean[m$ix])
  }, numeric(1)), na.rm = TRUE)
  if (!is.finite(spread) || spread <= 0) spread <- stats::sd(pops$mean)
  floor <- min(max(spread / 8, if (is.finite(within_sd)) within_sd else 0), spread)
  use <- pops$n >= 2
  use <- use & stats::ave(use, pops$species, FUN = sum) >= 2
  if (!any(use)) {
    stop("no species has two populations with at least two individuals", call. = FALSE)
  }
  list(pops = pops, halves = halves, members = members, use = use, env_cols = env_cols,
       within_sd = within_sd, spread = spread, floor = floor, n_pops = n_pops)
}

#' the competitors of the populations of site `s`: the rows of `pops` of the site (`ix`), their
#' shares of the community and, with a `community` matrix, the species of the site that were
#' not measured there (their mean elsewhere, the gap between the environment of the site and
#' their mean environment, and their shares); a list
#' @noRd
shifts_members <- function(s, pops, abundance, community, species_mean, species_env,
                           env_cols) {
  ix <- which(pops$site == s)
  if (is.null(community)) {
    return(list(ix = ix, share = abundance[ix], ext_mean = numeric(0),
                ext_base = numeric(0), ext_gap = matrix(0, 0, length(env_cols)),
                ext_share = numeric(0)))
  }
  row <- community[s, , drop = FALSE][1, ]
  measured <- pmax(row[pops$species[ix]], pops$n[ix])
  others <- setdiff(names(row)[row > 0], pops$species[ix])
  others <- others[others %in% names(species_mean)]
  # environment of the site minus the mean environment of the species elsewhere, so that
  # the mean of an unmeasured competitor can follow the gradient (see shifts_follow())
  site_env <- unlist(pops[ix[1], env_cols])
  gap <- matrix(rep(site_env, each = length(others)), length(others), length(env_cols)) -
    species_env[others, , drop = FALSE]
  list(ix = ix, share = unname(measured), ext_mean = unname(species_mean[others]),
       ext_base = unname(species_mean[others]), ext_gap = unname(gap),
       ext_share = unname(row[others]), ext_species = others)
}

#' warns (when `warn`) of the species of the `community` matrix present in the `sites` that
#' were never measured
#' @noRd
warn_never_measured <- function(community, sites, measured, warn) {
  if (is.null(community)) return(invisible(NULL))
  present <- colnames(community)[colSums(community[sites, , drop = FALSE]) > 0]
  dropped <- setdiff(present, measured)
  if (warn && length(dropped) > 0) {
    warning("species in `community` that were never measured are left out of the push: ",
            toString(dropped), call. = FALSE)
  }
  invisible(NULL)
}

#' push of the competitors of each population, with `own` as the population's own mean
#' @noRd
shifts_push <- function(prep, own, w) {
  out <- numeric(prep$n_pops)
  means <- prep$pops$mean
  for (m in prep$members) {
    ix <- m$ix
    if (length(ix) + length(m$ext_mean) < 2) next
    gap <- outer(own[ix], means[ix], "-")
    diag(gap) <- 0
    push <- as.vector((gap * exp(-gap^2 / (2 * w^2))) %*% m$share)
    if (length(m$ext_mean) > 0) {
      ext <- outer(own[ix], m$ext_mean, "-")
      push <- push + as.vector((ext * exp(-ext^2 / (2 * w^2))) %*% m$ext_share)
    }
    out[ix] <- push
  }
  out
}

#' derivative of the push of each population with respect to its own mean (with all means at
#' their observed values): sum_k p_k exp(-g^2 / (2 w^2)) (1 - g^2 / w^2)
#' @noRd
shifts_push_slope <- function(prep, w) {
  out <- numeric(prep$n_pops)
  means <- prep$pops$mean
  slope <- function(gap) exp(-gap^2 / (2 * w^2)) * (1 - gap^2 / w^2)
  for (m in prep$members) {
    ix <- m$ix
    if (length(ix) + length(m$ext_mean) < 2) next
    d <- slope(outer(means[ix], means[ix], "-"))
    diag(d) <- 0
    value <- as.vector(d %*% m$share)
    if (length(m$ext_mean) > 0) {
      value <- value + as.vector(slope(outer(means[ix], m$ext_mean, "-")) %*% m$ext_share)
    }
    out[ix] <- value
  }
  out
}

#' moves the means of unmeasured competitors along the gradient with the fitted slopes
#' @noRd
shifts_follow <- function(prep, slopes) {
  for (k in seq_along(prep$members)) {
    m <- prep$members[[k]]
    if (length(m$ext_base) > 0) {
      prep$members[[k]]$ext_mean <- m$ext_base + as.vector(m$ext_gap %*% slopes)
    }
  }
  prep
}

#' the slopes of the table of a fit, with 0 for those that the data cannot give (NA), so that
#' no mean moves along that variable
#' @noRd
known_slopes <- function(table, slope_names) {
  slopes <- unlist(table[slope_names])
  slopes[!is.finite(slopes)] <- 0
  slopes
}

#' fits the model; with unmeasured competitors, fits again after moving their means along the
#' gradient with the slopes of the first fit
#' @noRd
shifts_fit_full <- function(prep, width, species_slopes, slope_names) {
  fit <- shifts_fit(prep, width, species_slopes, slope_names)
  external <- any(vapply(prep$members, function(m) length(m$ext_base), integer(1)) > 0)
  slopes <- known_slopes(fit$table, slope_names)
  if (external) {
    prep <- shifts_follow(prep, slopes)
    fit <- shifts_fit(prep, width, species_slopes, slope_names)
  }
  fit$prep <- prep
  fit
}

#' fits the model over the grid of widths
#' @noRd
shifts_fit <- function(prep, width, species_slopes, slope_names, displacement = TRUE) {
  use <- prep$use
  pops <- prep$pops
  design <- shifts_design(prep, species_slopes, slope_names)
  y <- design$y
  slope_species <- design$slope_species
  search <- shifts_width_search(prep, width, function(w) {
    shifts_fit_width(w, prep, design, displacement)
  })
  grid <- search$grid
  fits <- search$fits
  rss <- search$rss
  best <- which.min(rss)
  slopes_of <- function(coef) {
    if (!species_slopes) return(coef[slope_names])
    vapply(slope_names, function(v) {
      mean(coef[startsWith(names(coef), paste0(v, "\r"))], na.rm = TRUE)
    }, numeric(1))
  }
  total <- sum(y^2)
  profile <- data.frame(width = grid, rss = rss, r_squared = 1 - rss / total,
                        displacement = vapply(fits, function(f) f$coef[["displacement"]],
                                              numeric(1)))
  profile <- cbind(profile, do.call(rbind, lapply(fits, function(f) slopes_of(f$coef))))
  coef <- fits[[best]]$coef
  table <- data.frame(as.list(slopes_of(coef)), displacement = coef[["displacement"]],
                      width = grid[best], r_squared = 1 - rss[best] / total,
                      n_populations = sum(use), n_species = length(slope_species),
                      check.names = FALSE)
  species_table <- NULL
  if (species_slopes) {
    species_table <- do.call(rbind, lapply(slope_names, function(v) {
      data.frame(species = slope_species, variable = v,
                 slope = unname(coef[paste(v, slope_species, sep = "\r")]))
    }))
  }
  model <- data.frame(site = rep(pops$site[use], 2), species = design$sp,
                      half = rep(1:2, each = sum(use)), response = y,
                      fitted = y - fits[[best]]$residuals, residual = fits[[best]]$residuals,
                      stringsAsFactors = FALSE)
  list(table = table, coef = coef, profile = profile, boundary = search$boundary,
       flat = search$flat, model = model, rss_change = search$rss_change,
       species_slopes = species_table, slope_species = slope_species)
}

#' the response and the slope columns of the model of population shifts, centred within
#' species: the two halves of the populations used (`y`), their species (`sp`), the
#' environment (`e`, one column per variable, or per variable and species with
#' `species_slopes`) and the species with slopes (`slope_species`); a list
#' @noRd
shifts_design <- function(prep, species_slopes, slope_names) {
  use <- prep$use
  pops <- prep$pops
  sp <- rep(pops$species[use], 2)
  centre <- function(v) v - stats::ave(v, sp)
  y <- centre(c(prep$halves[use, 1], prep$halves[use, 2]))
  e <- vapply(prep$env_cols, function(v) centre(rep(pops[[v]][use], 2)), numeric(length(y)))
  e <- matrix(e, length(y))
  colnames(e) <- slope_names
  slope_species <- sort(unique(sp))
  if (species_slopes) {
    e <- do.call(cbind, lapply(seq_along(slope_names), function(v) {
      x <- vapply(slope_species, function(s) e[, v] * (sp == s), numeric(length(y)))
      x <- matrix(x, length(y))
      colnames(x) <- paste(slope_names[v], slope_species, sep = "\r")
      x
    }))
  }
  list(y = y, e = e, sp = sp, slope_species = slope_species, centre = centre)
}

#' least-squares fit of the model of population shifts with a kernel of width `w`: the
#' coefficients (NA for columns of zeros), the residual sum of squares and the residuals
#' @noRd
shifts_fit_width <- function(w, prep, design, displacement) {
  use <- prep$use
  y <- design$y
  # without displacement, a column of zeros leaves `c` at NA and the slopes alone
  push <- if (displacement) {
    design$centre(c(shifts_push(prep, prep$halves[, 2], w)[use],
                    shifts_push(prep, prep$halves[, 1], w)[use]))
  } else numeric(length(y))
  x <- cbind(design$e, displacement = push)
  keep <- colSums(x^2) > 0
  coef <- stats::setNames(rep(NA_real_, ncol(x)), colnames(x))
  fit <- stats::lm.fit(x[, keep, drop = FALSE], y)
  coef[keep] <- fit$coefficients
  list(coef = coef, rss = sum(fit$residuals^2), residuals = fit$residuals)
}

#' fits of the model (`fit_width()`) over the widths given or, with `width = NULL`, over a
#' grid of 21 widths and the width that refines the best of them; returns the widths (`grid`),
#' the fits and their residual sums of squares (`fits`, `rss`), whether the best width is at
#' an end of the grid (`boundary`) and how flat the profile is (`flat`, `rss_change`)
#' @noRd
shifts_width_search <- function(prep, width, fit_width) {
  grid <- if (is.null(width)) {
    exp(seq(log(prep$floor), log(4 * prep$spread), length.out = 21))
  } else width
  fits <- lapply(grid, fit_width)
  rss <- vapply(fits, `[[`, numeric(1), "rss")
  boundary <- FALSE
  flat <- FALSE
  rss_change <- NA_real_
  if (is.null(width)) {
    at <- which.min(rss)
    boundary <- at %in% c(1, length(grid))
    rss_change <- (max(rss) - min(rss)) / min(rss)
    flat <- isTRUE(rss_change < 0.05)
    bounds <- log(grid[c(max(at - 1, 1), min(at + 1, length(grid)))])
    # the grid has 21 distinct points (its floor is below four times the spread), so the
    # neighbours of the best point always bracket an interval
    refined <- exp(stats::optimize(function(lw) fit_width(exp(lw))$rss, bounds)$minimum)
    # still at the end when the refinement did not move away from the end of the grid
    step <- diff(log(grid[1:2]))
    ends <- log(grid[c(1, length(grid))])
    boundary <- boundary && min(abs(log(refined) - ends)) < step / 10
    grid <- c(grid, refined)
    fits <- c(fits, list(fit_width(refined)))
    rss <- c(rss, fits[[length(fits)]]$rss)
  }
  list(grid = grid, fits = fits, rss = rss, boundary = boundary, flat = flat,
       rss_change = rss_change)
}

#' variance of populations about the model from squared residuals (already scaled for the
#' parameters fitted) and the sampling variance of each mean: the moment equation
#' sum w (r^2 - v - s) = 0 with weights w = 1 / (v + s)^2, so that means of few individuals,
#' whose squared residuals are mostly sampling error, weigh little
#' @noRd
population_variance <- function(r2, sampling, iter = 50) {
  sampling <- rep_len(sampling, length(r2))
  v <- max(0, mean(r2) - mean(sampling))
  for (k in seq_len(iter)) {
    w <- 1 / (v + sampling)^2
    if (!all(is.finite(w))) break
    new <- max(0, sum(w * (r2 - sampling)) / sum(w))
    if (abs(new - v) <= 1e-8 * max(v, 1e-12)) break
    v <- new
  }
  v
}

#' parametric bootstrap with the design of the data
#' @noRd
shifts_bootstrap <- function(out, fit, prep, d, env_cols, community, width, species_slopes,
                             slope_names, n_boot, level) {
  c_hat <- out$displacement
  w_hat <- out$width
  draws <- function(g) {
    t(vapply(seq_len(n_boot), function(b) {
      shifts_simulate(g, prep, d, env_cols, community, width, species_slopes, slope_names,
                      w_hat)
    }, numeric(length(slope_names) + 1)))
  }
  # the null simulations come from the fit without displacement, as a test under the null
  # should; slopes fitted with the push would carry its error into the deviations of
  # populations and exaggerate the bias of `c` that they cause
  null_model <- shifts_generator(shifts_fit(prep, 1, species_slopes, slope_names,
                                            displacement = FALSE),
                                 0, fit, prep, w_hat, species_slopes, slope_names)
  null <- draws(null_model)
  fitted_strength <- if (is.na(c_hat)) 0 else max(c_hat, 0)
  # with c_hat <= 0 the fit restricted to c >= 0 is the fit without displacement
  fitted_model <- if (fitted_strength > 0) {
    shifts_generator(fit, fitted_strength, fit, prep, w_hat, species_slopes, slope_names)
  } else {
    null_model
  }
  fitted <- if (fitted_strength > 0) draws(fitted_model) else null
  out <- shifts_intervals(out, null, fitted, fitted_strength, fitted_model$slopes,
                          slope_names, 1 - level)
  draws_table <- rbind(data.frame(set = "null", null, check.names = FALSE),
                       data.frame(set = "fitted", fitted, check.names = FALSE))
  attr(draws_table, "population_sd") <- c(null = null_model$pop_sd,
                                          fitted = fitted_model$pop_sd)
  attr(out, "draws") <- draws_table
  out
}

#' the model that generates the simulations of the bootstrap: the species constants and slopes
#' of a fit (`model`), the means before displacement (the observed means minus the push of the
#' fit, of strength `strength` and width `w_hat`) and the standard deviation of populations
#' about them, net of sampling error; a list
#' @noRd
shifts_generator <- function(model, strength, fit, prep, w_hat, species_slopes, slope_names) {
  pops <- prep$pops
  sampling <- if (is.finite(prep$within_sd)) prep$within_sd^2 / pops$n[prep$use] else 0
  slopes <- known_slopes(model$table, slope_names)
  # slopes of each population's species (the mean slope for species without their own)
  slope_matrix <- matrix(slopes, nrow(pops), length(slope_names), byrow = TRUE)
  if (species_slopes) {
    for (v in seq_along(slope_names)) {
      s <- model$coef[paste(slope_names[v], pops$species, sep = "\r")]
      slope_matrix[!is.na(s), v] <- s[!is.na(s)]
    }
  }
  along <- rowSums(as.matrix(pops[prep$env_cols]) * slope_matrix)
  pushed <- if (strength > 0) strength * shifts_push(prep, pops$mean, w_hat) else 0
  base <- pops$mean - along - pushed
  # constants from the populations that entered the fit, as in its centring within species;
  # populations of a single individual would add their sampling error to the constants and
  # through them to the residuals (species without such populations take all of theirs)
  constant <- stats::ave(base, pops$species)
  used_constant <- stats::ave(ifelse(prep$use, base, 0), pops$species, FUN = sum) /
    stats::ave(as.numeric(prep$use), pops$species, FUN = sum)
  constant[is.finite(used_constant)] <- used_constant[is.finite(used_constant)]
  residual <- (base - constant)[prep$use]
  df <- max(sum(prep$use) - length(fit$slope_species) - sum(!is.na(model$coef)), 1)
  # the sampling error of a mean enters the push removed from it, with slope strength * D,
  # so only (1 - strength * D)^2 of its sampling variance is left in the residual
  left <- if (strength > 0) {
    sampling * (1 - strength * shifts_push_slope(prep, w_hat)[prep$use])^2
  } else sampling
  list(mean = constant + along, slopes = slopes, strength = strength,
       pop_sd = sqrt(population_variance(residual^2 * length(residual) / df, left)))
}

#' one simulation of the bootstrap: individuals drawn with the design of the data from the
#' generating model `g` (see shifts_generator()), and the slopes and displacement fitted to them
#' @noRd
shifts_simulate <- function(g, prep, d, env_cols, community, width, species_slopes,
                            slope_names, w_hat) {
  pops <- prep$pops
  within_sd <- if (is.finite(prep$within_sd)) prep$within_sd else 0
  strength <- g$strength
  target <- g$mean + stats::rnorm(nrow(pops), 0, g$pop_sd)
  m <- target
  if (strength > 0) {
    for (mb in prep$members) {
      k <- length(mb$ix)
      if (k + length(mb$ext_mean) < 2) next
      # competitors that were not measured are displaced too, but only measured ones are kept
      moved <- suppressWarnings(displace(c(target[mb$ix], mb$ext_mean),
                                         c(mb$share, mb$ext_share), strength, w_hat))
      m[mb$ix] <- moved[seq_len(k)]
    }
  }
  rows <- rep(seq_len(nrow(pops)), pops$n)
  sim <- data.frame(trait = m[rows] + stats::rnorm(length(rows), 0, within_sd),
                    site = pops$site[rows], species = pops$species[rows],
                    stringsAsFactors = FALSE)
  for (v in env_cols) sim[[v]] <- pops[[v]][rows]
  if (is.null(community)) {
    sim$abundance <- d$abundance[!duplicated(paste(d$site, d$species, sep = "\r"))][rows]
  }
  sim_prep <- shifts_prepare(sim, env_cols, community)
  unlist(shifts_fit_full(sim_prep, width, species_slopes,
                         slope_names)$table[c(slope_names, "displacement")])
}

#' adds to the table of estimates `out` the bias-corrected displacement, its test against the
#' `null` draws and the basic intervals (of size `alpha`) of displacement and slopes from the
#' `fitted` draws, generated with displacement `fitted_strength` and slopes `fitted_slopes`
#' @noRd
shifts_intervals <- function(out, null, fitted, fitted_strength, fitted_slopes, slope_names,
                             alpha) {
  c_hat <- out$displacement
  # basic interval: the estimate minus the error of the simulations about the value that
  # generated them
  basic <- function(estimate, values, truth = estimate) {
    q <- stats::quantile(values, c(1 - alpha / 2, alpha / 2), na.rm = TRUE, names = FALSE)
    estimate - (q - truth)
  }
  if (is.na(c_hat)) {
    out$displacement_corrected <- out$displacement_low <- out$displacement_high <- NA_real_
    out$p_displacement <- NA_real_
  } else {
    c_null <- null[, "displacement"]
    c_fitted <- fitted[, "displacement"]
    out$displacement_corrected <- c_hat - (mean(c_fitted, na.rm = TRUE) - fitted_strength)
    interval <- basic(c_hat, c_fitted, fitted_strength)
    out$displacement_low <- interval[1]
    out$displacement_high <- interval[2]
    # centred on the mean of the null draws, which need not be zero
    centre <- mean(c_null, na.rm = TRUE)
    out$p_displacement <- (1 + sum(abs(c_null - centre) >= abs(c_hat - centre),
                                   na.rm = TRUE)) / (1 + sum(!is.na(c_null)))
  }
  for (v in slope_names) {
    interval <- basic(out[[v]], fitted[, v], fitted_slopes[[v]])
    out[[paste0(v, "_low")]] <- interval[1]
    out[[paste0(v, "_high")]] <- interval[2]
  }
  out
}

#' Plot the profile of a fit of population shifts
#'
#' Draws, along the width `w` of the competition kernel (on a log scale), the \eqn{R^2} of the
#' fit, the estimate of displacement `c` and the slopes `h` of [population_shifts()], with the
#' chosen width as a dashed line and the lower end of the default grid (the pooled standard
#' deviation within populations, when it sets it) as a dotted line. A flat \eqn{R^2} means that
#' `w` is not identified, and estimates that change along it are then not to be trusted. With a
#' bootstrap, the interval of `c` is drawn at the chosen width.
#'
#' @param x Result of [population_shifts()] with the width estimated (more than one width in
#'   its profile).
#' @param ... Not used.
#' @return A ggplot object.
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)
#' set.seed(1)
#' tree <- treeshapesim::sim_tree_shape(20)
#' sim <- simulate_metacommunity(landscape_implicit(15), species_traits(tree),
#'                               competition_matrix(tree, "none"), n_steps = 100,
#'                               seed_steps = 1:5)
#' ind <- sample_individuals(sim, n = 20, local_adaptation = 0.5, displacement = 2)
#' fit <- population_shifts(ind)
#' plot(fit)
#' @export
plot.population_shifts <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("plot() for population_shifts() needs the package ggplot2", call. = FALSE) # nocov
  }
  profile <- attr(x, "profile")
  if (is.null(profile) || nrow(profile) < 2) {
    stop("the width was fixed, so there is no profile to draw", call. = FALSE)
  }
  profile <- profile[order(profile$width), , drop = FALSE]
  value_cols <- setdiff(names(profile), c("width", "rss"))
  long <- do.call(rbind, lapply(value_cols, function(v) {
    data.frame(width = profile$width, quantity = v, value = profile[[v]])
  }))
  long$quantity <- factor(long$quantity, value_cols)
  .data <- ggplot2::.data
  p <- ggplot2::ggplot(long, ggplot2::aes(.data$width, .data$value)) +
    ggplot2::geom_hline(data = data.frame(quantity = factor(setdiff(value_cols, "r_squared"),
                                                            value_cols)),
                        ggplot2::aes(yintercept = 0), colour = "grey70") +
    ggplot2::geom_line(colour = "#0072B2", na.rm = TRUE) +
    ggplot2::geom_point(colour = "#0072B2", size = 1.2, na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = x$width, linetype = "dashed", colour = "#D55E00")
  floor <- attr(x, "floor")
  if (!is.null(floor)) {
    p <- p + ggplot2::geom_vline(xintercept = floor, linetype = "dotted", colour = "grey40")
  }
  if (!is.null(x$displacement_low)) {
    band <- data.frame(width = x$width, quantity = factor("displacement", value_cols),
                       low = x$displacement_low, high = x$displacement_high)
    p <- p + ggplot2::geom_errorbar(data = band, ggplot2::aes(x = .data$width,
                                                              ymin = .data$low,
                                                              ymax = .data$high),
                                    inherit.aes = FALSE, width = 0.05, colour = "#D55E00")
  }
  p +
    ggplot2::scale_x_log10() +
    ggplot2::facet_wrap(ggplot2::vars(.data$quantity), scales = "free_y", ncol = 1) +
    ggplot2::labs(x = "Width of the competition kernel (w)", y = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
