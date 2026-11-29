#' Settings for consumers in a metacommunity
#'
#' @description
#' **Experimental.** Turns some species of [simulate_metacommunity()] or [mc_dynamics()] into consumers of
#' others. Species with prey in `attack` are consumers; the others are basal and grow, as
#' without `trophic`, by Beverton-Holt competition among themselves. At each step, consumer
#' \eqn{i} eats prey \eqn{j} at the type II rate
#' \deqn{f_{ij} = \frac{a_{ij} N_j}{1 + \sum_l a_{il} h_{il} N_l},}{f_ij = a_ij N_j / (1 + sum_l a_il h_il N_l),}
#' with attack rates \eqn{a} and handling times \eqn{h} (a linear response with `handling = 0`),
#' from the abundances at the start of the step. The expected abundance after the step is
#' \deqn{N_i \exp\{(\sum_j e_{ij} f_{ij} - m_i - p_i)\,\Delta t\}}{N_i exp((sum_j e_ij f_ij - m_i - p_i) dt)}
#' for a consumer, with conversion efficiencies \eqn{e}, mortality \eqn{m} and the per capita
#' rate \eqn{p_i = \sum_c f_{ci} N_c / N_i}{p_i = sum_c f_ci N_c / N_i} at which its own consumers
#' eat it, and
#' \deqn{\frac{r N_j}{1 + \sum_l \alpha_{jl} N_l} \exp(-p_j \Delta t)}{r N_j / (1 + sum_l alpha_jl N_l) exp(-p_j dt)}
#' for a basal species, where the sum runs over basal species only. Abundances are then drawn
#' from a Poisson distribution with that mean, as for basal species without consumers. Growth
#' rates and competition coefficients of consumers are not used. Each trophic level, or each
#' species, disperses with its own probability through `dispersal`, which takes one value per
#' species.
#'
#' The rates are per unit of time and \eqn{\Delta t}{dt} is `step_length`: the update is exact
#' for each process alone, and with a short step the model approaches the continuous one of
#' Haegeman & Loreau (2014) for a basal growth rate \eqn{r = 1 + b B \Delta t}{r = 1 + b B dt}
#' and \eqn{\alpha = b \Delta t}{alpha = b dt}, i.e. logistic growth with intrinsic rate
#' \eqn{bB} and carrying capacity \eqn{B}. With `deterministic = TRUE`, abundances are
#' expected values instead of draws: emigrants are the expected fraction of each population,
#' immigrants the expected flow, seeds their mean, and populations below `threshold` are lost.
#' This mode is meant for comparison with differential equations, not for inference.
#'
#' Without `trophic`, or with an `attack` matrix of zeros, results are the same as before it
#' existed, for the same seed. The interface will change when the engine gets a general
#' description of food webs (block A of the roadmap).
#'
#' @param attack Matrix of attack rates with species on rows (consumers) and columns (prey),
#'   0 or more, named by species: all the species of the simulation, in any order. A species
#'   with a positive value in its row is a consumer, one without is basal. A species cannot eat
#'   itself. For rates that differ among sites, as in Haegeman & Loreau (2014), an array of
#'   species x species x sites, with the sites named or in their order.
#' @param handling Handling times, 0 or more: one value or a matrix like `attack`.
#' @param efficiency Conversion efficiencies, 0 or more: one value or a matrix like `attack`.
#' @param mortality Mortality rate of consumers, 0 or more: one value or one per species, named
#'   or in the order of `attack`; the values of basal species are not used.
#' @param step_length Length of a step in the units of the rates, a positive number.
#' @param deterministic Whether abundances are expected values instead of random draws.
#' @param threshold With `deterministic = TRUE`, the abundance below which a population is lost,
#'   0 or more.
#' @return A list of class `trophic_control` with the settings.
#' @references Haegeman, B., & Loreau, M. (2014). General relationships between consumer
#'   dispersal, resource dispersal and metacommunity diversity. *Ecology Letters*, 17,
#'   175--184. \doi{10.1111/ele.12214}
#' @family simulate metacommunities
#' @examples
#' # one resource and one consumer in two sites, as in Haegeman & Loreau (2014)
#' a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(c("R", "C"), c("R", "C")))
#' dt <- 0.05
#' troph <- trophic_control(a, mortality = 1, step_length = dt, deterministic = TRUE)
#' start <- matrix(c(1, 1, 0.1, 0.1), 2, dimnames = list(NULL, c("R", "C")))
#' out <- mc_dynamics(matrix(c(1 + dt, 1), 2, 2, byrow = TRUE), diag(c(dt, 0)),
#'                    dispersal = c(0.01, 0.01), n_steps = 2000, seed_steps = numeric(0),
#'                    initial = start, species = c("R", "C"), trophic = troph)
#' out$abundance
#' @export
trophic_control <- function(attack, handling = 0, efficiency = 1, mortality = 0,
                            step_length = 1, deterministic = FALSE, threshold = 1e-6) {
  cite_method("trophic_control")
  d <- dim(attack)
  ok <- is.numeric(attack) && length(d) %in% 2:3 && d[1] == d[2]
  ok <- ok && !is.null(dimnames(attack)[[1]]) &&
    identical(dimnames(attack)[[1]], dimnames(attack)[[2]])
  if (!ok || anyNA(attack) || any(!is.finite(attack)) || any(attack < 0)) {
    stop("`attack` must be a square numeric matrix of rates, 0 or more, with the same species ",
         "names on rows and columns, or an array of such matrices with one per site",
         call. = FALSE)
  }
  self <- if (length(d) == 2) diag(attack) else apply(attack, 3, diag)
  if (any(self > 0)) stop("a species cannot eat itself: the diagonal of `attack` ",
                                  "must be 0", call. = FALSE)
  species <- dimnames(attack)[[1]]
  as_pair <- function(x, name) {
    if (is.matrix(x)) {
      if (!identical(dim(x), d[1:2])) {
        stop("`", name, "` must be one value or a matrix like `attack`", call. = FALSE)
      }
      if (!is.null(rownames(x))) x <- x[species, species]
    } else if (length(x) == 1) {
      x <- matrix(x, d[1], d[1])
    } else {
      stop("`", name, "` must be one value or a matrix like `attack`", call. = FALSE)
    }
    if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) || any(x < 0)) {
      stop("`", name, "` must hold finite numbers, 0 or more", call. = FALSE)
    }
    dimnames(x) <- list(species, species)
    x
  }
  handling <- as_pair(handling, "handling")
  efficiency <- as_pair(efficiency, "efficiency")
  bad <- !is.numeric(mortality) || anyNA(mortality) || any(!is.finite(mortality))
  if (bad || any(mortality < 0) || !length(mortality) %in% c(1, length(species))) {
    stop("`mortality` must be one rate, 0 or more, or one per species", call. = FALSE)
  }
  mortality <- if (!is.null(names(mortality)) && length(mortality) > 1) {
    if (!setequal(names(mortality), species)) {
      stop("the names of `mortality` must be the species of `attack`", call. = FALSE)
    }
    mortality[species]
  } else stats::setNames(rep_len(as.numeric(mortality), length(species)), species)
  check_number(step_length, "step_length", lower = 0, open = c(TRUE, FALSE))
  check_flag(deterministic, "deterministic")
  if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold) || threshold < 0) {
    stop("`threshold` must be one number, 0 or more", call. = FALSE)
  }
  structure(list(attack = attack, handling = handling, efficiency = efficiency,
                 mortality = mortality, consumer = apply(attack > 0, 1, any),
                 step_length = step_length, deterministic = deterministic,
                 threshold = threshold),
            class = "trophic_control")
}

#' @export
print.trophic_control <- function(x, ...) {
  cat("Trophic settings (experimental):", sum(x$consumer), "consumers,",
      sum(!x$consumer), "basal species,", sum(x$attack > 0), "links\n")
  cat("Step length:", x$step_length,
      if (x$deterministic) paste("| deterministic, threshold", x$threshold) else "", "\n")
  invisible(x)
}

#' the trophic settings inside mc_dynamics(), in the order of its `species`: `troph` (NULL
#' without consumers, so that results are those of the engine without them), and the basal
#' crowding without consumers; evaluated in the frame `st`
#' @noRd
mc_setup_trophic <- function(st) {
  eval(quote({
    troph <- NULL
    if (!is.null(trophic)) {
      if (!inherits(trophic, "trophic_control")) {
        stop("`trophic` must come from `trophic_control()`", call. = FALSE)
      }
      if (!setequal(rownames(trophic$attack), species)) {
        stop("`trophic` must name the species of the simulation (", k_all, ") in `attack`",
             call. = FALSE)
      }
      if (lottery || !is.null(evolution)) {
        stop("`trophic` does not yet work with `evolution` or `recruitment = \"lottery\"`",
             call. = FALSE)
      }
      o <- match(species, rownames(trophic$attack))
      att <- trophic$attack
      if (length(dim(att)) == 3) {
        if (dim(att)[3] != m) {
          stop("an array in `attack` needs one matrix per site (", m, ")", call. = FALSE)
        }
        s_o <- if (is.null(dimnames(att)[[3]])) seq_len(m) else match(sites, dimnames(att)[[3]])
        if (anyNA(s_o)) stop("the sites of `attack` must be those of the simulation",
                             call. = FALSE)
        att <- att[o, o, s_o, drop = FALSE]
      } else {
        att <- att[o, o, drop = FALSE]
      }
      if (any(trophic$consumer) || trophic$deterministic) {
        troph <- list(attack = att,
                      handling = trophic$handling[o, o, drop = FALSE],
                      efficiency = trophic$efficiency[o, o, drop = FALSE],
                      mortality = unname(trophic$mortality[o]),
                      consumer = unname(trophic$consumer[o]), dt = trophic$step_length,
                      deterministic = trophic$deterministic, threshold = trophic$threshold)
      }
    }
  }), st)
  invisible(st)
}

#' expected abundances after reproduction and consumption, from the abundances at the start
#' `n`, the basal expectation `lam` (Beverton-Holt) and the trophic settings of the alive
#' species; see trophic_control()
#' @noRd
trophic_lambda <- function(n, lam, troph, alive) {
  h <- troph$handling[alive, alive, drop = FALSE]
  e <- troph$efficiency[alive, alive, drop = FALSE]
  cons <- troph$consumer[alive]
  dt <- troph$dt
  if (length(dim(troph$attack)) == 3) {
    a <- troph$attack[alive, alive, , drop = FALSE]
    if (!any(a > 0)) return(lam)
    gain <- eaten <- matrix(0, nrow(n), ncol(n))
    for (s in seq_len(nrow(n))) {
      as <- a[, , s]
      if (!any(as > 0)) next
      denom <- 1 + c((as * h) %*% n[s, ])
      gain[s, ] <- c((as * e) %*% n[s, ]) / denom
      eaten[s, ] <- c(crossprod(as, n[s, ] / denom))
    }
  } else {
    a <- troph$attack[alive, alive, drop = FALSE]
    if (!any(a > 0)) return(lam)
    # denominators of the functional responses: sites x consumers
    denom <- 1 + n %*% t(a * h)
    # per capita intake rate of each consumer, sum_j e_ij a_ij N_j / denom_i
    gain <- (n %*% t(a * e)) / denom
    # per capita rate at which each prey is eaten, sum_i a_ij N_i / denom_i
    eaten <- (n / denom) %*% a
  }
  rate <- matrix(0, nrow(n), ncol(n))
  rate[, cons] <- gain[, cons] - rep(troph$mortality[alive][cons], each = nrow(n))
  out <- lam
  out[, cons] <- n[, cons] * exp(rate[, cons] * dt)
  out * exp(-eaten * dt)
}
