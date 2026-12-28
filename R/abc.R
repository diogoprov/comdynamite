#' Reference table for approximate Bayesian computation
#'
#' Draws parameters from uniform priors, simulates one data set per draw and summarises it, as
#' the first step of inference by approximate Bayesian computation (ABC). What `setup` returns is
#' drawn once and shared by every simulation, so it should hold what is fixed by the data, such
#' as the observed tree and landscape. A parameter that spans orders of magnitude, such as
#' dispersal, is better drawn on the log scale and transformed back inside `simulate`.
#'
#' @param prior Named list with one numeric vector of length 2 per parameter, the lower and upper
#'   limits of its uniform prior.
#' @param simulate Function of `scenario`, a list with one value per parameter, and `shared`,
#'   what `setup` returned, which gives a simulation. As in [run_scenarios()].
#' @param n Number of simulations. One whole number, 1 or more.
#' @param setup Optional function without arguments that gives what all simulations share.
#' @param summarise Function of `sim` and `shared` that gives a named numeric vector. The default
#'   is [summary_stats()], with `shared$tree` if there is one.
#' @param seed Integer that sets all the seeds. One finite whole number.
#' @return An `mc_abc_table`: a data frame with one row per simulation, the parameters and the
#'   statistics, with the attributes `prior`, `parameters`, `statistics` and `seed`.
#' @family inference
#' @seealso [abc_fit()] to estimate the parameters, [abc_recovery()] to check whether they can be
#'   recovered.
#' @examplesIf requireNamespace("treeshapesim", quietly = TRUE)
#' shared_pool <- function() {
#'   list(tree = treeshapesim::sim_tree_shape(10), landscape = landscape_implicit(8))
#' }
#' one_run <- function(scenario, shared) {
#'   simulate_metacommunity(shared$landscape, species_traits(shared$tree, scenario$lambda),
#'                          competition_matrix(shared$tree, "none"),
#'                          dispersal = 10^scenario$log_dispersal, n_steps = 30,
#'                          seed_steps = 1:3)
#' }
#' prior <- list(log_dispersal = c(-3, -0.3), lambda = c(0, 1))
#' table <- abc_table(prior, one_run, n = 20, setup = shared_pool)
#' head(table[, 1:5])
#' @export
abc_table <- function(prior, simulate, n, setup = NULL,
                      summarise = function(sim, shared) summary_stats(sim, shared$tree),
                      seed = 1) {
  check_prior(prior)
  check_function_arg(simulate, "simulate")
  check_function_arg(setup, "setup", null_ok = TRUE)
  check_function_arg(summarise, "summarise")
  check_count(n, "n")
  check_seed(seed)
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  cell_seed(seed)
  # `optional` keeps the names of the prior as they are given
  parameters <- as.data.frame(lapply(prior, function(limits) {
    stats::runif(n, limits[1], limits[2])
  }), optional = TRUE)
  table <- run_scenarios(parameters, simulate, setup, summarise, n_rep = 1, seed = seed + 1)
  table$replicate <- NULL
  structure(table, class = c("mc_abc_table", "data.frame"), prior = prior,
            parameters = names(prior), statistics = setdiff(names(table), names(prior)),
            seed = seed)
}

#' stops unless `table` is a data frame, such as an `mc_abc_table`
#' @noRd
check_abc_table <- function(table) {
  if (!is.data.frame(table)) {
    stop("`table` must be a data frame, such as one from abc_table()", call. = FALSE)
  }
  invisible(table)
}

#' stops unless `x` is a fit from abc_fit(); `name` is the argument
#' @noRd
check_abc_fit <- function(x, name) {
  if (!inherits(x, "mc_abc_fit")) {
    stop("`", name, "` must be an `mc_abc_fit` from abc_fit()", call. = FALSE)
  }
  invisible(x)
}

#' stops unless `seed` is one whole number that set.seed() takes as an integer, with room for
#' the offsets added to it for each cell
#' @noRd
check_seed <- function(seed, name = "seed") {
  limit <- .Machine$integer.max / 2
  if (!is_whole_number(seed) || abs(seed) > limit) {
    stop("`", name, "` must be one whole number between ", -floor(limit), " and ", floor(limit),
         call. = FALSE)
  }
  invisible(seed)
}

#' stops unless `x` is a function (or NULL when `null_ok` is TRUE); `name` is the argument
#' @noRd
check_function_arg <- function(x, name, null_ok = FALSE) {
  if (null_ok && is.null(x)) return(invisible(x))
  if (!is.function(x)) {
    stop("`", name, "` must be a function", if (null_ok) " or NULL", call. = FALSE)
  }
  invisible(x)
}

#' TRUE when every element of `x` has a name and no name is repeated
#' @noRd
distinct_names <- function(x) {
  !is.null(names(x)) && all(nzchar(names(x))) && !anyDuplicated(names(x))
}

#' TRUE when `p` is a pair of finite numbers, the first smaller than the second
#' @noRd
is_increasing_pair <- function(p) {
  is.numeric(p) && length(p) == 2 && all(is.finite(p)) && p[1] < p[2]
}

#' stops unless `prior` is a named list with one increasing pair of finite limits per parameter
#' @noRd
check_prior <- function(prior) {
  ok <- is.list(prior) && length(prior) >= 1 && distinct_names(prior) &&
    all(vapply(prior, is_increasing_pair, logical(1)))
  if (!ok) {
    stop("`prior` must be a named list with one increasing pair of finite limits per parameter.",
         call. = FALSE)
  }
  invisible(prior)
}

#' Estimate parameters by ABC with random forests
#'
#' Fits one regression random forest per parameter, with the statistics as predictors, following
#' Raynal et al. (2019) and the package abcrf. Random forests need no tolerance and no choice of
#' statistics, cope with many correlated statistics and rank their importance. [predict()] gives
#' the posterior median and a credible interval from quantile regression forests (Meinshausen
#' 2006). Statistics with 5% or more of missing or infinite values and constant statistics are
#' dropped, and then simulations with any missing statistic.
#'
#' Check with [abc_recovery()] that a parameter can be recovered from simulated data before
#' trusting its estimate from real data. A good estimate does not validate the model either.
#'
#' The credible intervals are approximate and are not calibrated by construction. The forest
#' gives the parameters of the simulations that share leaves with the observation, a sample of
#' the posterior given statistics near the observed ones and not given the observed statistics
#' themselves. With several statistics the leaves are wide along each of them, the posterior is
#' smoothed and the intervals are wider than the exact ones: Raynal et al. (2019) report fatter
#' tails and slightly conservative intervals, and in our extended tests (10 statistics, two
#' well identified parameters) the 90% intervals held the truth in 92% to 99% of 200
#' pseudo-observations. With one or two statistics the leaves are narrow and the sample is
#' small instead: with one statistic and the default `min_node_size` about 5 simulations carry
#' the weight, and the 90% interval of a parameter with a known posterior held the truth in
#' about 65% of the cases, whatever the number of simulations. The consistency of quantile
#' regression forests asks for leaves that grow with the number of simulations (Meinshausen
#' 2006); there, with 5000 simulations, a `min_node_size` of 50, 200 and 500 brought the
#' coverage to 0.85, 0.89 and 0.91.
#' [abc_recovery()] measures the coverage that the intervals have for a given table,
#' [abc_calibrate()] corrects it on average over the prior, and [abc_diagnose()] gives the
#' effective number of simulations behind a posterior.
#'
#' @param table An `mc_abc_table` from [abc_table()], or a data frame with the parameters and
#'   the statistics.
#' @param parameters Names of the parameters to estimate. By default those of `table`.
#' @param statistics Names of the statistics to use. By default all the others.
#' @param ntree Number of trees per forest. One whole number, 1 or more.
#' @param cores Number of threads for the forests. One whole number, 1 or more.
#' @param min_node_size Smallest number of simulations in a node for it to be split, the
#'   `min.node.size` of `ranger::ranger()`. One whole number, 1 or more. The default, 5, is that
#'   of Raynal et al. (2019); larger values give larger leaves, which widen intervals that
#'   [abc_recovery()] shows to be too narrow, at the cost of more smoothing.
#' @return An `mc_abc_fit`, a list with `forests` (one per parameter), `training`, `parameters`,
#'   `statistics` and `prior`.
#' @references
#' Meinshausen, N. (2006). Quantile regression forests. *Journal of Machine Learning Research*,
#' 7, 983–999.
#'
#' Raynal, L., Marin, J.-M., Pudlo, P., Ribatet, M., Robert, C. P., & Estoup, A. (2019). ABC
#' random forests for Bayesian parameter inference. *Bioinformatics*, 35, 1720–1728.
#' \doi{10.1093/bioinformatics/bty867}
#' @family inference
#' @examplesIf requireNamespace("abcrf", quietly = TRUE)
#' set.seed(1)
#' table <- data.frame(a = runif(300), b = runif(300))
#' table$s1 <- table$a + rnorm(300, 0, 0.05)
#' table$s2 <- table$b * table$a + rnorm(300, 0, 0.05)
#' fit <- abc_fit(table, parameters = c("a", "b"), ntree = 100)
#' predict(fit, c(s1 = 0.5, s2 = 0.2))
#' @export
abc_fit <- function(table, parameters = NULL, statistics = NULL, ntree = 500, cores = 1,
                    min_node_size = 5) {
  cite_method("abc_fit")
  if (!requireNamespace("abcrf", quietly = TRUE)) {
    stop("abc_fit() needs the package abcrf.", call. = FALSE) # nocov
  }
  check_abc_table(table)
  check_count(ntree, "ntree")
  check_count(cores, "cores")
  check_count(min_node_size, "min_node_size")
  parameters <- parameters %||% attr(table, "parameters")
  if (is.null(parameters)) stop("abc_fit(): Give `parameters` for a plain data frame.",
                                call. = FALSE)
  statistics <- statistics %||% attr(table, "statistics") %||% setdiff(names(table), parameters)
  missing <- setdiff(c(parameters, statistics), names(table))
  if (length(missing)) {
    stop("abc_fit(): Not in `table`: ", toString(missing), ".", call. = FALSE)
  }
  statistics <- setdiff(statistics, parameters)
  values <- as.matrix(as.data.frame(table)[, statistics, drop = FALSE])
  usable <- colMeans(is.finite(values)) > 0.95 &
    apply(values, 2, function(v) isTRUE(stats::sd(v[is.finite(v)]) > 0))
  if (!any(usable)) stop("abc_fit(): No statistic varies among the simulations.", call. = FALSE)
  statistics <- statistics[usable]
  training <- as.data.frame(table)[, c(parameters, statistics), drop = FALSE]
  training <- training[stats::complete.cases(training) &
                         rowSums(!is.finite(as.matrix(training))) == 0, , drop = FALSE]
  if (nrow(training) < 10) stop("Fewer than 10 complete simulations.", call. = FALSE)
  forests <- lapply(stats::setNames(parameters, parameters), function(p) {
    data <- data.frame(.parameter = training[[p]], training[statistics])
    abcrf::regAbcrf(.parameter ~ ., data, ntree = ntree, paral = cores > 1, ncores = cores,
                    min.node.size = min_node_size)
  })
  structure(list(forests = forests, training = training, parameters = parameters,
                 statistics = statistics, prior = attr(table, "prior")),
            class = "mc_abc_fit")
}

#' @describeIn abc_fit Posterior median and credible interval for each observation and parameter.
#' @param object An `mc_abc_fit`.
#' @param newdata Named numeric vector of observed statistics, as from [summary_stats()], or a
#'   data frame with one observation per row.
#' @param level Probability of the credible interval. One number greater than 0 and less
#'   than 1.
#' @param calibration `NULL` (the default), or an `mc_abc_calibration` from [abc_calibrate()]
#'   for the same fit, whose quantiles of the probability integral transform replace the
#'   nominal probabilities of `low` and `high`.
#' @param ... Not used.
#' @return For `predict()`, a data frame with `observation` (the row of `newdata`; with
#'   row names, also `name`), `parameter`, `estimate` (posterior median), `low`, `high` and
#'   `mean`. The interval from `low` to `high` is approximate; see
#'   Details.
#' @export
predict.mc_abc_fit <- function(object, newdata, level = 0.9, cores = 1, calibration = NULL,
                               ...) {
  chkDots(...)
  check_number(level, "level", 0, 1, open = TRUE)
  check_count(cores, "cores")
  check_calibration(calibration, object)
  observed <- observed_statistics(newdata, object$statistics)
  out <- lapply(object$parameters, function(p) {
    probs <- c((1 - level) / 2, (1 + level) / 2)
    if (!is.null(calibration)) probs <- calibrated_probs(calibration$pit[[p]], probs)
    training <- data.frame(.parameter = object$training[[p]], object$training[object$statistics])
    post <- stats::predict(object$forests[[p]], observed, training, quantiles = probs,
                           paral = cores > 1, ncores = cores)
    data.frame(observation = seq_len(nrow(observed)), parameter = p,
               estimate = as.vector(post$med), low = post$quantiles[, 1],
               high = post$quantiles[, 2], mean = post$expectation)
  })
  out <- do.call(rbind, out)
  if (is.data.frame(newdata) && .row_names_info(newdata) > 0) {
    out <- cbind(out[1], name = rownames(newdata)[out$observation], out[-1])
  }
  out[order(out$observation), , drop = FALSE] |> `rownames<-`(NULL)
}

#' Recalibrate the credible intervals of ABC with random forests
#'
#' Measures, on simulations that were not used to fit, where the true value of each parameter
#' falls in its estimated posterior, and uses this to correct the credible intervals of
#' [predict()][abc_fit()]. For each simulation of `pseudo`, the probability integral transform
#' (PIT) is the posterior distribution function at the true value, read from 999 quantiles of
#' the quantile regression forest. If the intervals were calibrated, the PIT would be uniform
#' between 0 and 1 (Prangle et al. 2014); intervals that are too wide give PIT values crowded
#' in the middle, and intervals that are too narrow give values crowded at the ends. With
#' `calibration`, [predict()][abc_fit()] then asks the forest for the quantiles of the PIT
#' instead of the nominal probabilities: for a `level` of 0.9, the 5% and 95% quantiles of the
#' PIT values, so that 90% of the calibration simulations would fall inside.
#'
#' This is a global version of the recalibration of Rodrigues et al. (2018), who weight the
#' calibration simulations by their closeness to the observation. It corrects the coverage on
#' average over the prior, as measured by [abc_recovery()], and not the interval of one
#' observation, which can still be too wide or too narrow where the posterior differs from the
#' average. It cannot make an uninformative posterior informative either: for a parameter that
#' the statistics do not inform, the PIT is already about uniform and nothing changes. Nor can
#' it widen an interval beyond the parameters of the simulations that share leaves with the
#' observation: with one statistic and the default `min_node_size`, the truth fell outside all
#' of them in about 13% of the simulations, so recalibrated 90% and 95% intervals both held it
#' in about 87% (`data-raw/abc_recalibration.R`); a larger `min_node_size` of [abc_fit()] is the
#' remedy there.
#'
#' @param fit An `mc_abc_fit` from [abc_fit()].
#' @param pseudo Data frame of simulations from the same prior and model that were not used to
#'   fit, with the parameters and statistics of `fit` (for example a second [abc_table()] with
#'   another seed). Rows with missing or infinite values are dropped; at least 20 must remain.
#'   A few hundred give quantiles of the PIT precise enough for a 90% interval.
#' @param cores Number of threads for the forests. One whole number, 1 or more.
#' @return An `mc_abc_calibration`: a list with `pit` (one vector per parameter), `coverage` (a
#'   data frame with the fraction of simulations of `pseudo` inside the nominal 50%, 80%, 90%
#'   and 95% intervals of each parameter, before recalibration) and `n`, the number of
#'   simulations used.
#' @references
#' Prangle, D., Blum, M. G. B., Popovic, G., & Sisson, S. A. (2014). Diagnostic tools for
#' approximate Bayesian computation using the coverage property. *Australian & New Zealand
#' Journal of Statistics*, 56, 309–329. \doi{10.1111/anzs.12087}
#'
#' Rodrigues, G. S., Prangle, D., & Sisson, S. A. (2018). Recalibration: A post-processing
#' method for approximate Bayesian computation. *Computational Statistics & Data Analysis*,
#' 126, 53–66. \doi{10.1016/j.csda.2018.04.004}
#' @family inference
#' @examplesIf requireNamespace("abcrf", quietly = TRUE)
#' set.seed(1)
#' make <- function(n) {
#'   d <- data.frame(a = runif(n))
#'   d$s <- d$a + rnorm(n, 0, 0.05)
#'   d
#' }
#' fit <- abc_fit(make(1000), parameters = "a", ntree = 100)
#' calibration <- abc_calibrate(fit, make(200))
#' calibration$coverage
#' predict(fit, c(s = 0.5), calibration = calibration)
#' @export
abc_calibrate <- function(fit, pseudo, cores = 1) {
  check_abc_fit(fit, "fit")
  check_count(cores, "cores")
  if (!is.data.frame(pseudo)) stop("`pseudo` must be a data frame.", call. = FALSE)
  missing <- setdiff(c(fit$parameters, fit$statistics), names(pseudo))
  if (length(missing)) {
    stop("Not in `pseudo`: ", toString(missing), ".", call. = FALSE)
  }
  pseudo <- as.data.frame(pseudo)[, c(fit$parameters, fit$statistics), drop = FALSE]
  pseudo <- pseudo[rowSums(!is.finite(as.matrix(pseudo))) == 0, , drop = FALSE]
  if (nrow(pseudo) < 20) {
    stop("`pseudo` must have at least 20 complete simulations.", call. = FALSE)
  }
  grid <- seq(0.001, 0.999, by = 0.001)
  observed <- pseudo[fit$statistics]
  pit <- lapply(stats::setNames(fit$parameters, fit$parameters), function(p) {
    training <- data.frame(.parameter = fit$training[[p]], fit$training[fit$statistics])
    q <- stats::predict(fit$forests[[p]], observed, training, quantiles = grid,
                        paral = cores > 1, ncores = cores)$quantiles
    truth <- pseudo[[p]]
    # the share of the 999 quantiles below the truth, ties counting half
    (rowSums(q < truth) + 0.5 * rowSums(q == truth) + 0.5) / (length(grid) + 1)
  })
  levels <- c(0.5, 0.8, 0.9, 0.95)
  coverage <- do.call(rbind, lapply(names(pit), function(p) {
    data.frame(parameter = p, level = levels,
               coverage = vapply(levels, function(l) {
                 mean(pit[[p]] >= (1 - l) / 2 & pit[[p]] <= (1 + l) / 2)
               }, 0))
  }))
  structure(list(pit = pit, coverage = coverage, n = nrow(pseudo)),
            class = "mc_abc_calibration")
}

#' probabilities of the recalibrated interval: the quantiles of the PIT at the nominal ones,
#' kept inside the grid of abc_calibrate()
#' @noRd
calibrated_probs <- function(pit, probs) {
  out <- unname(stats::quantile(pit, probs, type = 8))
  pmin(pmax(out, 0.001), 0.999)
}

#' stops unless `calibration` is NULL or an mc_abc_calibration with every parameter of `fit`
#' @noRd
check_calibration <- function(calibration, fit) {
  if (is.null(calibration)) return(invisible(NULL))
  if (!inherits(calibration, "mc_abc_calibration")) {
    stop("`calibration` must come from abc_calibrate().", call. = FALSE)
  }
  missing <- setdiff(fit$parameters, names(calibration$pit))
  if (length(missing)) {
    stop("`calibration` lacks the parameters ", toString(missing), ".", call. = FALSE)
  }
  invisible(calibration)
}

#' @describeIn abc_fit Importance of each statistic for each parameter, as the decrease in
#'   impurity scaled to sum to one.
#' @param x An `mc_abc_fit`.
#' @export
abc_importance <- function(x) {
  check_abc_fit(x, "x")
  out <- lapply(x$parameters, function(p) {
    imp <- x$forests[[p]]$model.rf$variable.importance
    data.frame(parameter = p, statistic = names(imp), importance = imp / sum(imp))
  })
  out <- do.call(rbind, out)
  out <- out[order(out$parameter, -out$importance), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @export
print.mc_abc_fit <- function(x, ...) {
  cat("ABC random forests for", length(x$parameters), "parameters (",
      toString(x$parameters), ")\n")
  cat(nrow(x$training), "simulations and", length(x$statistics), "statistics\n")
  invisible(x)
}

#' Plot the posterior of an ABC fit against the prior
#'
#' For one observation, draws for each parameter the histogram of the simulations of the
#' reference table weighted by its random forest, an approximate sample from the posterior,
#' over the histogram of the unweighted simulations, which are draws from the prior. When the
#' fit has the `prior` of [abc_table()], each panel spans the prior range. Each parameter has
#' its own weights, so the panels are marginal posteriors.
#'
#' @param x An `mc_abc_fit` from [abc_fit()].
#' @param newdata Named numeric vector of observed statistics, as from [summary_stats()], or a
#'   data frame with one row.
#' @param bins Number of bins of the histograms. One whole number, 1 or more.
#' @param colour Colour of the posterior.
#' @param ... Not used.
#' @return A ggplot object.
#' @seealso [abc_fit()], [abc_diagnose()] for the effective number of simulations behind the
#'   posterior.
#' @family inference
#' @examplesIf requireNamespace("abcrf", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)
#' set.seed(1)
#' table <- data.frame(a = runif(300), b = runif(300))
#' table$s1 <- table$a + rnorm(300, 0, 0.05)
#' table$s2 <- table$b * table$a + rnorm(300, 0, 0.05)
#' fit <- abc_fit(table, parameters = c("a", "b"), ntree = 100)
#' plot(fit, c(s1 = 0.5, s2 = 0.2))
#' @export
plot.mc_abc_fit <- function(x, newdata, bins = 30, colour = "#0072B2", ...) {
  need_ggplot("plot() of abc_fit()")
  check_count(bins, "bins")
  check_colours(colour, 1)
  observed <- observed_statistics(newdata, x$statistics)
  if (nrow(observed) != 1) stop("plot.mc_abc_fit(): `newdata` must hold one observation",
                                call. = FALSE)
  .data <- ggplot2::.data
  d <- do.call(rbind, lapply(x$parameters, function(p) {
    w <- parameter_weights(x, p, observed)[, 1]
    v <- x$training[[p]]
    data.frame(parameter = p, value = c(v, v), weight = c(rep(1, length(v)), w),
               distribution = rep(c("prior", "posterior"), each = length(v)))
  }))
  d$parameter <- factor(d$parameter, x$parameters)
  d$distribution <- factor(d$distribution, c("prior", "posterior"))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$value, weight = .data$weight,
                                       fill = .data$distribution)) +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = bins,
                            position = "identity", alpha = 0.7) +
    ggplot2::scale_fill_manual(values = c(prior = "grey70", posterior = colour)) +
    ggplot2::facet_wrap(~parameter, scales = "free") +
    ggplot2::labs(x = "Value", y = "Density", fill = NULL) +
    ggplot2::theme_minimal()
  prior <- x$prior[intersect(x$parameters, names(x$prior))]
  if (length(prior) > 0) {
    limits <- data.frame(parameter = factor(names(prior), x$parameters),
                         value = c(vapply(prior, `[`, numeric(1), 1),
                                   vapply(prior, `[`, numeric(1), 2)),
                         weight = 1, distribution = "prior")
    p <- p + ggplot2::geom_blank(data = limits)
  }
  p
}

#' Can the parameters be recovered by ABC?
#'
#' Leaves `n_test` simulations out of the reference table as pseudo-observations with known
#' parameters, fits [abc_fit()] on the rest and compares the estimates with the truth. A
#' parameter that is not recovered from simulated data should not be inferred from real data
#' (Pontarp et al. 2019).
#'
#' The credible intervals of [abc_fit()] are approximate, so their coverage is something to
#' measure and not to assume, and `coverage` is that measure for this table: the fraction of
#' pseudo-observations, drawn from the prior, whose interval holds the truth. Expect it at or
#' above `level` with several statistics, since the forests smooth the posterior (Raynal et al.
#' 2019 report slightly conservative intervals; 0.92 to 0.99 at a `level` of 0.9 in our extended
#' tests), and equal to `level` for a parameter the statistics say nothing about, whose
#' posterior is the prior. A coverage below `level` by more than about two `coverage_se` says
#' the intervals are too narrow, which happens with one or two statistics and small leaves
#' (about 0.65 with one statistic and the default `min_node_size`); a larger `min_node_size`
#' widens them. The coverage is an average over the prior and does not say that the interval
#' of one observation is right.
#'
#' @inheritParams abc_fit
#' @param n_test Number of pseudo-observations. One whole number, 2 or more and at least 11
#'   fewer than the rows of `table`.
#' @param level Probability of the credible interval. One number greater than 0 and less
#'   than 1.
#' @param seed Integer for the choice of the pseudo-observations. One finite whole number.
#' @return A data frame with one row per parameter: `n`, `r2` (1 minus the squared error over the
#'   variance of the truth), `bias` and `width` (mean width of the interval) as fractions of the
#'   prior range, and `coverage`, the fraction of intervals that contain the truth, with its
#'   standard error. The attribute `estimates` holds every estimate and `seed` the seed. A
#'   coverage near `level`
#'   says the intervals are calibrated, one above it that they are conservative and one below
#'   it that they are too narrow (see Details); R2 says how much the data narrow the prior.
#' @references
#' Pontarp, M., Brännström, Å., & Petchey, O. L. (2019). Inferring community assembly processes
#' from macroscopic patterns using dynamic eco-evolutionary models and Approximate Bayesian
#' Computation (ABC). *Methods in Ecology and Evolution*, 10, 450–460.
#' \doi{10.1111/2041-210X.13129}
#'
#' Raynal, L., Marin, J.-M., Pudlo, P., Ribatet, M., Robert, C. P., & Estoup, A. (2019). ABC
#' random forests for Bayesian parameter inference. *Bioinformatics*, 35, 1720–1728.
#' \doi{10.1093/bioinformatics/bty867}
#' @family inference
#' @examplesIf requireNamespace("abcrf", quietly = TRUE)
#' set.seed(1)
#' table <- data.frame(a = runif(400), b = runif(400))
#' table$s1 <- table$a + rnorm(400, 0, 0.05)
#' table$s2 <- rnorm(400)
#' abc_recovery(table, parameters = c("a", "b"), n_test = 50, ntree = 100)
#' @export
abc_recovery <- function(table, parameters = NULL, statistics = NULL, n_test = 200,
                         level = 0.9, ntree = 500, cores = 1, seed = 1, min_node_size = 5) {
  cite_method("abc_recovery")
  check_abc_table(table)
  check_count(n_test, "n_test", min = 2)
  if (n_test >= nrow(table) - 10) {
    stop("`n_test` must leave more than 10 rows of `table` (", nrow(table), " rows) to fit on",
         call. = FALSE)
  }
  check_number(level, "level", 0, 1, open = TRUE)
  check_count(ntree, "ntree")
  check_count(cores, "cores")
  check_seed(seed)
  check_count(min_node_size, "min_node_size")
  parameters <- parameters %||% attr(table, "parameters")
  if (is.null(parameters)) stop("abc_recovery(): Give `parameters` for a plain data frame.",
                                call. = FALSE)
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  cell_seed(seed)
  test <- sort(sample.int(nrow(table), n_test))
  train <- table[-test, , drop = FALSE]
  attributes(train)[c("prior", "parameters", "statistics")] <-
    attributes(table)[c("prior", "parameters", "statistics")]
  fit <- abc_fit(train, parameters, statistics, ntree = ntree, cores = cores,
                 min_node_size = min_node_size)
  pseudo <- as.data.frame(table)[test, , drop = FALSE]
  complete <- rowSums(!is.finite(as.matrix(pseudo[, fit$statistics, drop = FALSE]))) == 0
  pseudo <- pseudo[complete, , drop = FALSE]
  estimates <- stats::predict(fit, pseudo, level = level, cores = cores)
  estimates$truth <- unlist(lapply(seq_len(nrow(pseudo)), function(i) pseudo[i, parameters]))
  prior <- attr(table, "prior")
  out <- do.call(rbind, lapply(parameters, function(p) {
    d <- estimates[estimates$parameter == p, ]
    range <- if (!is.null(prior[[p]])) diff(prior[[p]]) else diff(range(table[[p]]))
    covered <- d$truth >= d$low & d$truth <= d$high
    data.frame(parameter = p, n = nrow(d),
               r2 = 1 - sum((d$truth - d$estimate)^2) / sum((d$truth - mean(d$truth))^2),
               bias = mean(d$estimate - d$truth) / range,
               coverage = mean(covered),
               coverage_se = sqrt(mean(covered) * (1 - mean(covered)) / nrow(d)),
               width = mean(d$high - d$low) / range)
  }))
  attr(out, "estimates") <- estimates
  attr(out, "seed") <- seed
  out
}

#' Choose among models by ABC with random forests
#'
#' Fits a classification random forest that predicts which model produced a simulation from its
#' statistics (Pudlo et al. 2016), with the linear discriminant axes of the statistics added as
#' predictors. The out-of-bag error and the confusion matrix measure, before looking at the data,
#' how often the models can be told apart. [predict()] gives the chosen model for observed
#' statistics, the votes of the trees and the posterior probability of the chosen model, which
#' is more reliable than the proportion of votes.
#'
#' @param tables Named list of reference tables, one per model, as from [abc_table()], or a data
#'   frame with a column `model`. Only the statistics shared by all models are used.
#' @param statistics Names of the statistics. By default all statistics shared by the models.
#'   Give them when the tables are plain data frames with columns of parameters: only a table
#'   from [abc_table()] says which columns are parameters.
#' @param ntree Number of trees. One whole number, 1 or more. In `predict()`, those of the
#'   regression forest that gives the posterior probability.
#' @param lda Add the linear discriminant axes as predictors? `TRUE` or `FALSE`.
#' @param cores Number of threads. One whole number, 1 or more.
#' @return An `mc_abc_choice`, a list with `forest`, `training`, `statistics`, `models`,
#'   `error` (out-of-bag error) and `confusion` (rows: true model; columns: chosen model).
#' @references
#' Pudlo, P., Marin, J.-M., Estoup, A., Cornuet, J.-M., Gautier, M., & Robert, C. P. (2016).
#' Reliable ABC model choice via random forests. *Bioinformatics*, 32, 859–866.
#' \doi{10.1093/bioinformatics/btv684}
#' @family inference
#' @examplesIf requireNamespace("abcrf", quietly = TRUE)
#' set.seed(1)
#' a <- data.frame(s1 = rnorm(200, 0), s2 = rnorm(200))
#' b <- data.frame(s1 = rnorm(200, 1.5), s2 = rnorm(200))
#' choice <- abc_choose(list(neutral = a, niche = b), ntree = 100)
#' choice$confusion
#' predict(choice, c(s1 = 1.2, s2 = 0))
#' @export
abc_choose <- function(tables, statistics = NULL, ntree = 500, lda = TRUE, cores = 1) {
  cite_method("abc_choose")
  if (!requireNamespace("abcrf", quietly = TRUE)) {
    stop("abc_choose() needs the package abcrf.", call. = FALSE) # nocov
  }
  check_count(ntree, "ntree")
  check_flag(lda, "lda")
  check_count(cores, "cores")
  tables <- choice_tables(tables)
  chosen <- choice_training(tables, statistics)
  training <- chosen$training
  forest <- abcrf::abcrf(model ~ ., training, lda = lda, ntree = ntree, paral = cores > 1,
                         ncores = cores)
  confusion <- forest$model.rf$confusion.matrix
  confusion <- confusion[, colnames(confusion) != "class.error", drop = FALSE]
  structure(list(forest = forest, training = training, statistics = chosen$statistics,
                 models = names(tables), error = forest$prior.err,
                 confusion = confusion),
            class = "mc_abc_choice")
}

#' the reference tables of `abc_choose()` as a named list, one table per model, from a list or
#' from a data frame with a column `model`
#' @noRd
choice_tables <- function(tables) {
  if (is.data.frame(tables)) {
    if (!"model" %in% names(tables)) stop("A data frame needs a column `model`.", call. = FALSE)
    model <- as.character(tables$model)
    tables <- split(as.data.frame(tables)[setdiff(names(tables), "model")], model)
  }
  if (!is.list(tables) || length(tables) < 2 || !distinct_names(tables)) {
    stop("`tables` must be a named list of at least two reference tables.", call. = FALSE)
  }
  tables
}

#' the training set of `abc_choose()`: the complete simulations of all models, with the
#' statistics that vary; a list with `training` and the `statistics` kept
#' @noRd
choice_training <- function(tables, statistics) {
  shared <- Reduce(intersect, lapply(tables, function(t) {
    attr(t, "statistics") %||% setdiff(names(t), attr(t, "parameters"))
  }))
  statistics <- statistics %||% shared
  missing <- setdiff(statistics, shared)
  if (length(missing)) {
    stop("Not in every table: ", toString(missing), ".", call. = FALSE)
  }
  training <- do.call(rbind, lapply(names(tables), function(m) {
    data.frame(model = m, as.data.frame(tables[[m]])[, statistics, drop = FALSE])
  }))
  values <- as.matrix(training[statistics])
  usable <- colMeans(is.finite(values)) > 0.95 &
    apply(values, 2, function(v) isTRUE(stats::sd(v[is.finite(v)]) > 0))
  if (!any(usable)) stop("abc_choose(): No statistic varies among the simulations.", call. = FALSE)
  statistics <- statistics[usable]
  training <- training[c("model", statistics)]
  training <- training[rowSums(!is.finite(as.matrix(training[statistics]))) == 0, , drop = FALSE]
  training$model <- factor(training$model, levels = names(tables))
  counts <- table(training$model)
  if (any(counts < 10)) stop("Fewer than 10 complete simulations in a model.", call. = FALSE)
  list(training = training, statistics = statistics)
}

#' @describeIn abc_choose Chosen model, votes and posterior probability of the chosen model.
#' @param object An `mc_abc_choice`.
#' @param newdata Named numeric vector of observed statistics or a data frame with one
#'   observation per row.
#' @param ... Not used.
#' @return For `predict()`, a data frame with `observation`, `model`, `probability` and one
#'   column of votes per model.
#' @export
predict.mc_abc_choice <- function(object, newdata, ntree = 500, cores = 1, ...) {
  chkDots(...)
  check_count(ntree, "ntree")
  check_count(cores, "cores")
  observed <- observed_statistics(newdata, object$statistics)
  post <- stats::predict(object$forest, observed, object$training, ntree = ntree,
                         paral = cores > 1, ncores = cores)
  votes <- as.data.frame(unclass(post$vote))
  names(votes) <- paste0("votes_", names(votes))
  data.frame(observation = seq_len(nrow(observed)), model = as.character(post$allocation),
             probability = as.numeric(post$post.prob), votes)
}

#' @export
print.mc_abc_choice <- function(x, digits = 3, ...) {
  check_count(digits, "digits")
  cat("ABC model choice among", length(x$models), "models (",
      toString(x$models), ")\n")
  cat(nrow(x$training), "simulations,", length(x$statistics), "statistics, out-of-bag error",
      format(round(x$error, digits)), "\n")
  print(x$confusion)
  invisible(x)
}

#' Plot an ABC model choice
#'
#' Without `newdata`, draws the out-of-bag confusion matrix of [abc_choose()] as the share of
#' the simulations of each true model (rows) assigned to each model (columns), which shows
#' before looking at the data which models can be told apart. With `newdata`, draws the votes
#' of the trees for each model for one observation, with the chosen model in `colour` and its
#' posterior probability in the subtitle, which is more reliable than the share of votes.
#'
#' @param x An `mc_abc_choice` from [abc_choose()].
#' @param newdata `NULL`, or a named numeric vector of observed statistics or a data frame with
#'   one row.
#' @param ntree Number of trees for the posterior probability, passed to [predict()]. One whole
#'   number, 1 or more.
#' @param colour Colour of the chosen model, or of the largest shares.
#' @param ... Not used.
#' @return A ggplot object.
#' @seealso [abc_choose()]
#' @family inference
#' @examplesIf requireNamespace("abcrf", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)
#' set.seed(1)
#' a <- data.frame(s1 = rnorm(200, 0), s2 = rnorm(200))
#' b <- data.frame(s1 = rnorm(200, 1.5), s2 = rnorm(200))
#' choice <- abc_choose(list(neutral = a, niche = b), ntree = 100)
#' plot(choice)
#' plot(choice, c(s1 = 1.2, s2 = 0), ntree = 100)
#' @export
plot.mc_abc_choice <- function(x, newdata = NULL, ntree = 500, colour = "#0072B2", ...) {
  need_ggplot("plot() of abc_choose()")
  check_colours(colour, 1)
  .data <- ggplot2::.data
  if (is.null(newdata)) {
    share <- x$confusion / rowSums(x$confusion)
    d <- data.frame(true = factor(rep(rownames(share), ncol(share)), rev(x$models)),
                    chosen = factor(rep(colnames(share), each = nrow(share)), x$models),
                    share = as.vector(share))
    return(ggplot2::ggplot(d, ggplot2::aes(x = .data$chosen, y = .data$true,
                                           fill = .data$share)) +
             ggplot2::geom_tile(colour = "white") +
             ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$share)), size = 3.5) +
             ggplot2::scale_fill_gradient(low = "white", high = colour, limits = c(0, 1)) +
             ggplot2::labs(x = "Chosen model", y = "True model", fill = "Share",
                           subtitle = sprintf("Out-of-bag error %.3f", x$error)) +
             ggplot2::theme_minimal())
  }
  post <- stats::predict(x, newdata, ntree = ntree)
  if (nrow(post) != 1) stop("plot.mc_abc_choice(): `newdata` must hold one observation",
                            call. = FALSE)
  d <- data.frame(model = factor(x$models, x$models),
                  votes = unlist(post[1, -(1:3)], use.names = FALSE))
  d$chosen <- d$model == post$model
  ggplot2::ggplot(d, ggplot2::aes(x = .data$model, y = .data$votes, fill = .data$chosen)) +
    ggplot2::geom_col(show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = colour, `FALSE` = "grey70")) +
    ggplot2::labs(x = "Model", y = "Votes of the trees",
                  subtitle = sprintf("Chosen: %s, posterior probability %.2f", post$model,
                                     post$probability)) +
    ggplot2::theme_minimal()
}

observed_statistics <- function(newdata, statistics) {
  if (!is.data.frame(newdata)) newdata <- as.data.frame(as.list(newdata))
  missing <- setdiff(statistics, names(newdata))
  if (length(missing)) {
    stop("Statistics missing from `newdata`: ", toString(missing), ".",
         call. = FALSE)
  }
  observed <- newdata[, statistics, drop = FALSE]
  if (!all(is.finite(as.matrix(observed)))) {
    stop("`newdata` has missing or infinite statistics.", call. = FALSE)
  }
  observed
}

#' Posterior predictive check after ABC
#'
#' Draws parameter sets from the approximate posterior of an [abc_fit()] and compares the
#' observed statistics with those of the data the model predicts. Statistics that did not enter
#' the fit make the check stronger, since the fit was tuned to reproduce the others (Gelman et
#' al. 2013). A model can give good estimates and still fail this check (Pontarp et al. 2019).
#'
#' Random forests give one set of weights over the reference table per parameter, not a joint
#' posterior. Whole rows of the table are drawn with the mean of these weights, which keeps the
#' correlation among parameters within a row but is an approximation of the joint posterior.
#' Without `simulate`, the statistics of the drawn rows are used, which costs nothing; with
#' `simulate`, new data are simulated from the drawn parameters.
#'
#' @param fit An `mc_abc_fit`.
#' @param observed Named numeric vector of observed statistics, with those of `fit` and those to
#'   check.
#' @param table The reference table `fit` was fitted on, needed without `simulate` and to draw
#'   the parameters.
#' @param statistics Names of the statistics to check. By default those of `table` that did not
#'   enter `fit`, or all if every statistic did. Give them when `table` is a plain data frame
#'   with parameters that `fit` does not estimate, which would be taken for statistics.
#' @param n Number of draws from the posterior. One whole number, 2 or more.
#' @param simulate,setup,summarise Optional functions to simulate new data, as in
#'   [abc_table()].
#' @param seed Integer that sets all the seeds. One finite whole number.
#' @return A data frame with one row per statistic: `observed`, the median and the 5% and 95%
#'   quantiles of the predicted statistic, and `p`, the two-sided posterior predictive p-value
#'   (twice the smaller tail), and `n`, the number of draws with a finite value. Small p-values point to statistics the model does not reproduce.
#'   The attribute `draws` holds the drawn parameters and predicted statistics, and `seed`
#'   the seed.
#' @references
#' Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., & Rubin, D. B. (2013).
#' *Bayesian data analysis* (3rd ed.). Chapman & Hall/CRC.
#' @family inference
#' @examplesIf requireNamespace("abcrf", quietly = TRUE)
#' set.seed(1)
#' table <- data.frame(a = runif(400))
#' table$s1 <- table$a + rnorm(400, 0, 0.05)
#' table$s2 <- table$a^2 + rnorm(400, 0, 0.05)
#' fit <- abc_fit(table, "a", "s1", ntree = 100)
#' abc_ppc(fit, c(s1 = 0.5, s2 = 0.25), table, n = 100)
#' @export
abc_ppc <- function(fit, observed, table, statistics = NULL, n = 200, simulate = NULL,
                    setup = NULL,
                    summarise = function(sim, shared) summary_stats(sim, shared$tree),
                    seed = 1) {
  check_abc_fit(fit, "fit")
  check_abc_table(table)
  check_count(n, "n", min = 2)
  check_function_arg(simulate, "simulate", null_ok = TRUE)
  check_function_arg(setup, "setup", null_ok = TRUE)
  check_function_arg(summarise, "summarise")
  check_seed(seed)
  others <- setdiff(attr(table, "statistics") %||% setdiff(names(table), fit$parameters),
                    c(fit$statistics, fit$parameters))
  statistics <- statistics %||% (if (length(others)) others else fit$statistics)
  if (is.null(simulate)) {
    missing <- setdiff(statistics, names(table))
    if (length(missing)) {
      stop("abc_ppc(): Not in `table`: ", toString(missing), ".", call. = FALSE)
    }
  }
  values <- observed_statistics(observed, unique(c(fit$statistics, statistics)))
  rows <- match(rownames(fit$training), rownames(table))
  if (anyNA(rows)) stop("`table` is not the table `fit` was fitted on.", call. = FALSE)
  weights <- forest_weights(fit, values[fit$statistics])[, 1]
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  cell_seed(seed)
  drawn <- rows[sample.int(length(rows), n, replace = TRUE, prob = weights)]
  parameters <- as.data.frame(table)[drawn, fit$parameters, drop = FALSE]
  rownames(parameters) <- NULL
  if (is.null(simulate)) {
    predicted <- as.data.frame(table)[drawn, statistics, drop = FALSE]
  } else {
    predicted <- run_scenarios(parameters, simulate, setup, summarise, n_rep = 1,
                               seed = seed + 1)[, statistics, drop = FALSE]
  }
  rownames(predicted) <- NULL
  out <- do.call(rbind, lapply(statistics, function(s) {
    v <- predicted[[s]]
    v <- v[is.finite(v)]
    obs <- values[[s]]
    data.frame(statistic = s, observed = obs, median = stats::median(v),
               low = unname(stats::quantile(v, 0.05)), high = unname(stats::quantile(v, 0.95)),
               p = min(1, 2 * min(mean(v >= obs), mean(v <= obs))), n = length(v))
  }))
  attr(out, "draws") <- cbind(parameters, predicted)
  attr(out, "seed") <- seed
  out
}

#' How many simulations does an ABC posterior rest on?
#'
#' The posterior of [abc_fit()] for an observation is a weighted sample of the reference table,
#' with weights from each random forest. For each observation and parameter this gives the
#' effective sample size of the weights (Kish) and the Pareto k-hat of their upper tail
#' (Vehtari et al. 2024), computed by [posterior::pareto_khat()] on the positive weights, and
#' for each observation the statistics that fall outside the central `coverage` of the
#' reference table.
#'
#' The weights of random forests are not importance ratios, so the thresholds of k-hat, derived
#' for importance sampling, do not carry over. In our checks (`data-raw/abc_diagnose.R`), k-hat
#' and the effective sample size did not predict which estimates were wrong within the model,
#' while data from another model had about half the effective sample size and more statistics
#' outside the table. Read them as warnings that the observation is unlike the simulations, not
#' as measures of the precision of an estimate. An observation outside the range of the
#' simulated statistics is the clearer warning, since the forests then extrapolate from the
#' edge of the table without saying so.
#'
#' @param fit An `mc_abc_fit`.
#' @param newdata Named numeric vector of observed statistics or a data frame with one
#'   observation per row.
#' @param coverage Central probability of the reference table within which a statistic counts
#'   as inside. One number greater than 0 and less than 1.
#' @return A data frame with `observation`, `parameter`, `n_positive` (simulations with positive
#'   weight), `ess`, `khat`, `khat_threshold`, `n_outside` (statistics of the observation outside
#'   the central `coverage` of the table) and `outside` (their names).
#' @references
#' Vehtari, A., Simpson, D., Gelman, A., Yao, Y., & Gabry, J. (2024). Pareto smoothed importance
#' sampling. *Journal of Machine Learning Research*, 25(72), 1–58.
#' @family inference
#' @examplesIf requireNamespace("abcrf", quietly = TRUE) && requireNamespace("posterior", quietly = TRUE)
#' set.seed(1)
#' table <- data.frame(a = runif(500))
#' table$s1 <- table$a + rnorm(500, 0, 0.05)
#' fit <- abc_fit(table, "a", "s1", ntree = 100)
#' abc_diagnose(fit, data.frame(s1 = c(0.5, 3)))
#' @export
abc_diagnose <- function(fit, newdata, coverage = 0.99) {
  check_abc_fit(fit, "fit")
  check_number(coverage, "coverage", 0, 1, open = TRUE)
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("abc_diagnose() needs the package posterior.", call. = FALSE) # nocov
  }
  observed <- observed_statistics(newdata, fit$statistics)
  limits <- vapply(fit$statistics, function(s) {
    stats::quantile(fit$training[[s]], c((1 - coverage) / 2, (1 + coverage) / 2))
  }, numeric(2))
  outside <- lapply(seq_len(nrow(observed)), function(o) {
    v <- unlist(observed[o, ])
    fit$statistics[v < limits[1, ] | v > limits[2, ]]
  })
  out <- lapply(fit$parameters, function(p) {
    w <- parameter_weights(fit, p, observed)
    do.call(rbind, lapply(seq_len(ncol(w)), function(o) {
      positive <- w[w[, o] > 0, o]
      diags <- if (length(positive) >= 10) {
        posterior::pareto_diags(log(positive), tail = "right", are_log_weights = TRUE,
                                r_eff = 1)
      } else {
        list(khat = NA_real_, khat_threshold = NA_real_)
      }
      data.frame(observation = o, parameter = p, n_positive = length(positive),
                 ess = 1 / sum(positive^2), khat = diags$khat,
                 khat_threshold = diags$khat_threshold, n_outside = length(outside[[o]]),
                 outside = toString(outside[[o]]))
    }))
  })
  out <- do.call(rbind, out)
  out <- out[order(out$observation), , drop = FALSE]
  rownames(out) <- NULL
  out
}
