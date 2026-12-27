#' Partition rescue among adaptation, immigration, gene flow and colonisation
#'
#' Runs a simulation under every admissible combination of the switches of
#' [counterfactual_control()] and divides the persistence that they give, between the onset of
#' a change (`step`) and `horizon` steps later, among four mechanisms: local adaptation
#' (**A**), the arrival of individuals in the cells that their species occupied at `step`
#' (**D**, demographic rescue), the genes those immigrants carry (**F**, gene flow), and the
#' arrival of species in cells where they were absent (**T**, colonisation: range shifts and
#' turnover).
#'
#' **The game.** Let \eqn{v(S)}{v(S)} be the mean outcome over replicates when only the
#' mechanisms in \eqn{S}{S} act from `step` on. Gene flow needs immigrants, so the admissible
#' sets are those in which F comes with D: 12 of the 16 subsets. Immigrants and their genes
#' form one union in the sense of Owen (1977), in which D comes first: the contribution of
#' each mechanism is the average of its marginal effects over the 6 orders in which F comes
#' right after D,
#' \deqn{\phi_j = \frac{1}{6} \sum_{\pi} [v(P_j^\pi \cup \{j\}) - v(P_j^\pi)],}{phi_j = (1/6)
#' sum over orders pi of [v(P_j(pi) + j) - v(P_j(pi))],}
#' where \eqn{P_j^\pi}{P_j(pi)} are the mechanisms before \eqn{j}{j} in the order
#' \eqn{\pi}{pi}. An interaction between A or T and immigration is thus split in halves, as
#' between A and T, and an effect that needs the genes of the immigrants goes all to F. (The
#' Shapley value over the 12 orders in which D merely comes before F would give D one third of
#' its interactions with A and with T.) The four values add up to the whole effect of the
#' mechanisms,
#' \eqn{v(\{A, D, F, T\}) - v(\emptyset)}{v(ADFT) - v(none)}: with a binary outcome, the excess
#' probability of persistence that they give. `share` is \eqn{\phi_j / \sum |\phi|}{phi_j /
#' sum |phi|}. The interaction of two mechanisms is the factorial contrast
#' \eqn{v(B + i + j) - v(B + i) - v(B + j) + v(B)}{v(B + i + j) - v(B + i) - v(B + j) + v(B)},
#' averaged over the admissible sets \eqn{B}{B} of the other mechanisms; D and F have none.
#'
#' **Outcomes**, at the end of step `step + horizon - 1`, relative to the cells occupied at the
#' start of `step`:
#'
#' * `"population"`: the share of the occupied cells (sites x species) that still are;
#' * `"species"`: the share of the species present at `step` that persist in some site;
#' * `"community"`: the mean number of species per site, relative to that at `step`.
#'
#' The same mechanism can act differently on each one. Colonisation cannot keep a population,
#' and the immigrants it brings compete with the residents, so \eqn{\phi_T}{phi_T} tends to be
#' negative for `"population"`. For `"species"` it includes the shift of the range of a species
#' that follows its environment, and for `"community"` the turnover of species, so it can be
#' positive there. The difference measures how much of the richness kept comes from species
#' other than those that were there.
#'
#' **Pairing.** Each replicate runs the 12 combinations from the same seed, so they are the same
#' until `step` and the differences come from the switches. `simulate` must draw its random
#' numbers from the generator of the session (as the functions of this package do); the
#' function stops if the cells occupied at `step` differ among the combinations of a replicate.
#' Intervals come from resampling replicates, with the 12 combinations of each kept together.
#' Combinations run in parallel under a plan of the future package, if you choose one.
#'
#' @param simulate Function of one argument, an object from [counterfactual_control()], that
#'   runs a simulation with it (as `counterfactual` of [simulate_metacommunity()]) and returns
#'   the `mc_sim`. Its last step must be `step + horizon - 1`, or that step must be among its
#'   `record_steps`.
#' @param step The step at which the mechanisms are switched off, the onset of the change: one
#'   whole number, 1 or more.
#' @param horizon Number of steps over which persistence is measured: one whole number, 1 or
#'   more.
#' @param n_rep Number of replicates. One whole number, 1 or more.
#' @param outcome The outcomes: any of `"population"`, `"species"` and `"community"`, or a named
#'   list of functions of `start`, the cells (sites x species) occupied at `step`, and `end`, the
#'   abundances at the end, that each give one number.
#' @param seed Integer that sets the seeds of the replicates. One finite whole number.
#' @param n_boot Number of bootstrap resamples of the replicates for the intervals; 0 for none.
#'   One whole number.
#' @param level Level of the intervals. One number between 0 and 1.
#' @param without_adaptation,blocked What switching a mechanism off means, passed to
#'   [counterfactual_control()]: `"freeze"` or `"no_variance"` for adaptation, and `"die"` or
#'   `"stay"` for the individuals that would reach a closed cell. The defaults are those of
#'   [counterfactual_control()]; the others measure how much the partition depends on these
#'   choices.
#' @return A `rescue_partition` object, a list with:
#'   * `shapley`: one row per outcome and mechanism, with `phi`, `share` and the interval
#'     (`lower`, `upper`);
#'   * `total`: one row per outcome, with `n_rep`, the replicates used, `all`
#'     (\eqn{v(\{A, D, F, T\})}{v(ADFT)}), `none` (\eqn{v(\emptyset)}{v(none)}), `total`, their
#'     difference, which the values of `shapley` add up to, and its interval. A replicate whose
#'     outcome is `NA`, as the built-in ones are when no cell is occupied at `step`, has
#'     nothing to rescue: it is left out of that outcome, with a warning;
#'   * `interactions`: one row per outcome and pair of mechanisms;
#'   * `values`: \eqn{v(S)}{v(S)} for each outcome and combination, with the switches and the
#'     standard deviation over replicates, to redo the calculation;
#'   * `replicates`: the outcome of each replicate and combination;
#'   * `settings`: the arguments.
#'   The session's random number generator is left as it was.
#' @references Shapley, L. S. (1953). A value for n-person games. In *Contributions to the
#'   Theory of Games II* (pp. 307--318). Princeton University Press.
#'   \doi{10.1515/9781400881970-018}
#'
#'   Owen, G. (1977). Values of games with a priori unions. In *Mathematical Economics and Game
#'   Theory: Essays in Honor of Oskar Morgenstern* (pp. 76--88). Lecture Notes in Economics and
#'   Mathematical Systems. Springer. \doi{10.1007/978-3-642-45494-3_7}
#'
#'   Hufbauer, R. A., Szűcs, M., Kasyon, E., Youngberg, C., Koontz, M. J., Richards, C. M., Tuff,
#'   T., & Melbourne, B. A. (2015). Three types of rescue can avert extinction in a changing
#'   environment. *Proceedings of the National Academy of Sciences*, 112, 10557--10562.
#'   \doi{10.1073/pnas.1504732112}
#' @family simulation studies
#' @examples
#' ls <- landscape_implicit(6)
#' tr <- species_traits(4)
#' run <- function(cf) {
#'   env <- env_over_time(ls$env, n_steps = 40, sd = 0, trend = 3, start = 21)
#'   simulate_metacommunity(ls, tr, competition_matrix(4, "none"), dispersal = 0.1,
#'                          n_steps = 40, seed_steps = 1:5, env_time = env,
#'                          evolution = evolution_control(genetic_var = 10),
#'                          counterfactual = cf)
#' }
#' rp <- rescue_partition(run, step = 21, horizon = 20, n_rep = 3, n_boot = 0)
#' rp
#' @export
rescue_partition <- function(simulate, step, horizon, n_rep = 10,
                             outcome = c("population", "species", "community"), seed = 1,
                             n_boot = 999, level = 0.95,
                             without_adaptation = c("freeze", "no_variance"),
                             blocked = c("die", "stay")) {
  check_function_arg(simulate, "simulate")
  without_adaptation <- match.arg(without_adaptation)
  blocked <- match.arg(blocked)
  check_count(step, "step")
  check_count(horizon, "horizon")
  check_count(n_rep, "n_rep")
  check_seed(seed)
  check_count(n_boot, "n_boot", min = 0)
  check_number(level, "level", 0, 1, open = TRUE)
  outcomes <- rescue_outcomes(outcome)
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  sets <- rescue_sets()
  end_step <- step + horizon - 1
  cells <- expand.grid(set = seq_len(nrow(sets)), replicate = seq_len(n_rep))
  runs <- progress_map(seq_len(nrow(cells)), function(i) {
    s <- sets[cells$set[i], ]
    cf <- counterfactual_control(step, adaptation = s$A, immigration = s$D,
                                 gene_flow = s$F || !s$D, colonisation = s$T,
                                 without_adaptation = without_adaptation, blocked = blocked)
    cell_seed(seed + cells$replicate[i] - 1)
    sim <- simulate(cf)
    start <- rescue_start(sim, step)
    end <- rescue_end(sim, end_step)
    list(start = start, values = vapply(outcomes, function(f) as.numeric(f(start, end))[1],
                                        numeric(1)))
  }, "Combinations")
  rescue_check_pairing(runs, cells)
  # one array of outcomes: replicates x combinations x outcomes
  vals <- array(NA_real_, c(n_rep, nrow(sets), length(outcomes)),
                dimnames = list(NULL, sets$label, names(outcomes)))
  for (i in seq_len(nrow(cells))) vals[cells$replicate[i], cells$set[i], ] <- runs[[i]]$values
  empty <- apply(is.na(vals), 1, any)
  if (any(empty)) {
    warning(sum(empty), " of ", n_rep, " replicates had an outcome that is NA (for the ",
            "built-in outcomes, no occupied cell at `step`) and were left out of it; `n_rep` ",
            "of `total` gives the replicates used", call. = FALSE)
  }
  rescue_result(vals, sets, n_boot, level,
                list(step = step, horizon = horizon, n_rep = n_rep, seed = seed,
                     n_boot = n_boot, level = level,
                     without_adaptation = without_adaptation, blocked = blocked))
}

#' the outcomes that rescue_partition() knows by name
#' @noRd
rescue_builtin_outcomes <- function() {
  list(
    population = function(start, end) {
      if (!any(start)) return(NA_real_)
      sum(end > 0 & start) / sum(start)
    },
    species = function(start, end) {
      sp <- colSums(start) > 0
      if (!any(sp)) return(NA_real_)
      mean(colSums(end > 0)[sp] > 0)
    },
    community = function(start, end) {
      if (!any(start)) return(NA_real_)
      mean(rowSums(end > 0)) / mean(rowSums(start))
    })
}

#' the outcomes of rescue_partition() as a named list of functions of `start` and `end`
#' @noRd
rescue_outcomes <- function(outcome) {
  builtin <- rescue_builtin_outcomes()
  if (is.character(outcome)) {
    bad <- setdiff(outcome, names(builtin))
    if (length(outcome) < 1 || length(bad)) {
      stop("`outcome` must hold \"population\", \"species\" or \"community\", or be a named ",
           "list of functions", call. = FALSE)
    }
    return(builtin[unique(outcome)])
  }
  ok <- is.list(outcome) && length(outcome) >= 1 && !is.null(names(outcome)) &&
    all(nzchar(names(outcome))) && !anyDuplicated(names(outcome)) &&
    all(vapply(outcome, is.function, logical(1)))
  if (!ok) {
    stop("`outcome` must hold \"population\", \"species\" or \"community\", or be a named ",
         "list of functions", call. = FALSE)
  }
  outcome
}

#' the 12 admissible combinations of the mechanisms (gene flow only with immigration), with
#' their labels
#' @noRd
rescue_sets <- function() {
  g <- expand.grid(A = c(FALSE, TRUE), D = c(FALSE, TRUE), F = c(FALSE, TRUE),
                   T = c(FALSE, TRUE))
  g <- g[!(g$F & !g$D), ]
  g$label <- apply(g[, c("A", "D", "F", "T")], 1, function(x) {
    if (any(x)) paste(c("A", "D", "F", "T")[x], collapse = "") else "none"
  })
  rownames(g) <- NULL
  g
}

#' the cells occupied at the start of `step`, from the `mc_sim` of rescue_partition()
#' @noRd
rescue_start <- function(sim, step) {
  if (!inherits(sim, "mc_sim") || is.null(sim$counterfactual$occupied)) {
    stop("`simulate` must return an `mc_sim` run with its argument as `counterfactual`",
         call. = FALSE)
  }
  if (sim$counterfactual$step != step) {
    stop("`simulate` must pass its argument on as `counterfactual`", call. = FALSE)
  }
  sim$counterfactual$occupied
}

#' the abundances at the end of step `end_step` of `sim`: the final ones, or recorded ones
#' @noRd
rescue_end <- function(sim, end_step) {
  if (sim$n_steps == end_step) return(sim$abundance)
  label <- step_label(end_step)
  if (!is.null(sim$history) && label %in% dimnames(sim$history)[[3]]) {
    return(sim$history[, , label])
  }
  stop("the simulation must end at step ", end_step, " (`step + horizon - 1`) or record it ",
       "in `record_steps`", call. = FALSE)
}

#' stops if the cells occupied at the step differ among the combinations of a replicate
#' @noRd
rescue_check_pairing <- function(runs, cells) {
  for (r in unique(cells$replicate)) {
    idx <- which(cells$replicate == r)
    first <- runs[[idx[1]]]$start
    same <- vapply(runs[idx], function(x) identical(x$start, first), logical(1))
    if (!all(same)) {
      stop("the combinations of replicate ", r, " differ before `step`: `simulate` must ",
           "draw all its random numbers from the generator of the session", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' the Shapley values of the mechanisms with D before F, from `v`, named by the labels of
#' rescue_sets()
#' @noRd
rescue_shapley <- function(v) {
  players <- c("A", "D", "F", "T")
  label <- function(s) {
    if (length(s)) paste(players[players %in% s], collapse = "") else "none"
  }
  orders <- rescue_orders()
  phi <- stats::setNames(numeric(4), players)
  for (o in orders) {
    for (i in seq_along(o)) {
      before <- o[seq_len(i - 1)]
      phi[o[i]] <- phi[o[i]] + v[[label(c(before, o[i]))]] - v[[label(before)]]
    }
  }
  phi / length(orders)
}

#' the 6 orders of A, D, F and T in which F comes right after D (D and F as one union, Owen
#' 1977)
#' @noRd
rescue_orders <- function() {
  perm <- function(x) {
    if (length(x) <= 1) return(list(x))
    out <- list()
    for (i in seq_along(x)) for (p in perm(x[-i])) out[[length(out) + 1]] <- c(x[i], p)
    out
  }
  all <- perm(c("A", "D", "F", "T"))
  Filter(function(o) match("F", o) == match("D", o) + 1L, all)
}

#' interactions of pairs of mechanisms: the factorial contrast averaged over the admissible
#' sets of the other mechanisms; NULL for D and F, which have none
#' @noRd
rescue_interactions <- function(v) {
  players <- c("A", "D", "F", "T")
  label <- function(s) {
    if (length(s)) paste(players[players %in% s], collapse = "") else "none"
  }
  ok <- function(s) !("F" %in% s && !"D" %in% s)
  pairs <- utils::combn(players, 2, simplify = FALSE)
  out <- list()
  for (p in pairs) {
    rest <- setdiff(players, p)
    backgrounds <- unlist(lapply(0:2, function(n) utils::combn(rest, n, simplify = FALSE)),
                          recursive = FALSE)
    terms <- c()
    for (b in backgrounds) {
      s <- list(b, c(b, p[1]), c(b, p[2]), c(b, p))
      if (!all(vapply(s, ok, logical(1)))) next
      terms <- c(terms, v[[label(s[[4]])]] - v[[label(s[[2]])]] - v[[label(s[[3]])]] +
                   v[[label(s[[1]])]])
    }
    if (length(terms)) out[[paste(p, collapse = "x")]] <- mean(terms)
  }
  unlist(out)
}

#' the tables of rescue_partition() from the outcomes `vals` (replicates x combinations x
#' outcomes)
#' @noRd
rescue_result <- function(vals, sets, n_boot, level, settings) {
  n_rep <- dim(vals)[1]
  alpha <- (1 - level) / 2
  shapley <- total <- inter <- values <- reps <- list()
  boot_idx <- if (n_boot > 0) {
    lapply(seq_len(n_boot), function(b) sample.int(n_rep, n_rep, replace = TRUE))
  }
  for (o in dimnames(vals)[[3]]) {
    x <- vals[, , o, drop = FALSE]
    dim(x) <- dim(x)[1:2]
    colnames(x) <- sets$label
    x_all <- x
    # replicates with nothing to rescue at the step (an NA outcome) are left out
    used <- rowSums(is.na(x)) == 0
    if (!all(used)) {
      x <- x[used, , drop = FALSE]
      idx_o <- if (n_boot > 0 && nrow(x) > 0) {
        lapply(seq_len(n_boot), function(b) sample.int(nrow(x), nrow(x), replace = TRUE))
      }
    } else {
      idx_o <- boot_idx
    }
    v <- colMeans(x)
    phi <- rescue_shapley(v)
    ints <- rescue_interactions(v)
    tot <- v[["ADFT"]] - v[["none"]]
    lo <- function(m) apply(m, 2, stats::quantile, alpha, na.rm = TRUE, names = FALSE)
    hi <- function(m) apply(m, 2, stats::quantile, 1 - alpha, na.rm = TRUE, names = FALSE)
    if (n_boot > 0 && nrow(x) > 0) {
      boot <- t(vapply(idx_o, function(idx) {
        vb <- colMeans(x[idx, , drop = FALSE])
        c(rescue_shapley(vb), rescue_interactions(vb), total = vb[["ADFT"]] - vb[["none"]])
      }, numeric(4 + length(ints) + 1)))
      ci_lo <- lo(boot)
      ci_hi <- hi(boot)
    } else {
      ci_lo <- ci_hi <- rep(NA_real_, 4 + length(ints) + 1)
    }
    n_phi <- 4
    n_int <- length(ints)
    denom <- sum(abs(phi))
    shapley[[o]] <- data.frame(outcome = o, mechanism = names(phi), phi = unname(phi),
                               share = if (isTRUE(denom > 0)) unname(phi) / denom else NA_real_,
                               lower = ci_lo[seq_len(n_phi)], upper = ci_hi[seq_len(n_phi)])
    inter[[o]] <- data.frame(outcome = o, pair = names(ints), value = unname(ints),
                             lower = ci_lo[n_phi + seq_len(n_int)],
                             upper = ci_hi[n_phi + seq_len(n_int)])
    total[[o]] <- data.frame(outcome = o, n_rep = nrow(x), all = v[["ADFT"]],
                             none = v[["none"]], total = tot,
                             lower = ci_lo[n_phi + n_int + 1], upper = ci_hi[n_phi + n_int + 1])
    values[[o]] <- data.frame(outcome = o, combination = sets$label, sets[, 1:4],
                              value = unname(v),
                              sd = unname(apply(x, 2, stats::sd)))
    reps[[o]] <- data.frame(outcome = o, replicate = rep(seq_len(n_rep), ncol(x)),
                            combination = rep(sets$label, each = n_rep), value = c(x_all))
  }
  bind <- function(l) {
    out <- do.call(rbind, l)
    rownames(out) <- NULL
    out
  }
  structure(list(shapley = bind(shapley), total = bind(total), interactions = bind(inter),
                 values = bind(values), replicates = bind(reps), settings = settings),
            class = "rescue_partition")
}

#' @export
print.rescue_partition <- function(x, digits = 3, ...) {
  s <- x$settings
  cat("<rescue_partition> mechanisms off from step ", s$step, ", outcomes after ", s$horizon,
      " steps, ", s$n_rep, " replicates\n", sep = "")
  cat("A adaptation, D immigration, F gene flow, T colonisation\n")
  how <- c(if (identical(s$without_adaptation, "no_variance")) "adaptation off without variance",
           if (identical(s$blocked, "stay")) "blocked individuals stay home")
  if (length(how) > 0) cat(paste(how, collapse = "; "), "\n")
  cat("\n")
  for (o in unique(x$total$outcome)) {
    tt <- x$total[x$total$outcome == o, ]
    cat(o, ": v(ADFT) = ", format(tt$all, digits = digits), ", v(none) = ",
        format(tt$none, digits = digits), ", total = ", format(tt$total, digits = digits),
        if (tt$n_rep < s$n_rep) paste0(" (", tt$n_rep, " replicates)"), "\n", sep = "")
    sh <- x$shapley[x$shapley$outcome == o, c("mechanism", "phi", "share", "lower", "upper")]
    print(format(sh, digits = digits), row.names = FALSE)
    cat("\n")
  }
  invisible(x)
}
