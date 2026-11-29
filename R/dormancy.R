#' Settings for a dormant bank in a metacommunity
#'
#' @description
#' **Experimental.** Gives each population of [simulate_metacommunity()] or [mc_dynamics()] a
#' local bank of dormant individuals (seeds, eggs, cysts), as in the metacommunity model with
#' seed banks of Wisnoski & Shoemaker (2022), which extends that of Thompson et al. (2020). At
#' the start of each step, the individuals of a population, active and dormant, become active
#' with probability \eqn{g} (`germination`), and those that stay dormant survive in the bank
#' with probability \eqn{s} (`survival`):
#' \deqn{G \sim \mathrm{Binomial}(N + D, g), \qquad D' \sim \mathrm{Binomial}(N + D - G, s).}{G ~ Binomial(N + D, g), D' ~ Binomial(N + D - G, s).}
#' Only the active individuals \eqn{G} grow, compete, are eaten, disperse and are lost to
#' extirpation; the bank does not disperse (a trade-off between dormancy and dispersal, the
#' negative covariation of Wisnoski et al. 2019) and is not counted in the abundances, which
#' remain those of the active individuals after growth and dispersal. The bank is returned
#' separately as `bank` (and `bank_history` with `record_steps`).
#'
#' For consumers of [trophic_control()], `cue_half` makes germination depend on food, as in
#' predators whose resting cysts hatch when prey arrive: the probability becomes
#' \eqn{g F / (F + K)}{g F / (F + K)}, where \eqn{F = \sum_j a_{ij} N_j}{F = sum_j a_ij N_j} is
#' the encounter rate with the active prey of the site at the start of the step and \eqn{K} is
#' `cue_half`, so that nothing hatches without prey. When a site is disturbed, each dormant
#' population is lost with probability `bank_disturbance`: 0 (the default) keeps the bank, as
#' in disturbances that kill only active individuals (Wisnoski et al. 2019), and 1 removes it,
#' as when a habitat is replaced.
#'
#' With `germination = 1` for every species the bank stays empty and results are the same as
#' without `dormancy`, for the same seed. With `deterministic = TRUE` in `trophic`, the
#' transitions use expected values.
#'
#' @param germination Probability that an individual is active in a step, greater than 0 and
#'   up to 1: one value or one per species (named, or in the order of the species).
#' @param survival Probability that a dormant individual survives a step in the bank, between 0
#'   and 1: one value or one per species.
#' @param cue_half Optional half-saturation constants of food-dependent germination, positive
#'   numbers in the units of attack rate times abundance: one value or one per species, with
#'   `NA` for species whose germination does not depend on food. Needs `trophic`, and applies
#'   only to consumers. `NULL` (the default) for germination that does not depend on food.
#' @param bank_disturbance Probability that a dormant population is lost when its site is
#'   disturbed (see `disturbance` in [simulate_metacommunity()]), between 0 and 1: one value or
#'   one per species.
#' @return A list of class `dormancy_control` with the settings.
#' @references Wisnoski, N. I., Leibold, M. A., & Lennon, J. T. (2019). Dormancy in
#'   metacommunities. *The American Naturalist*, 194, 135--151. \doi{10.1086/704168}
#'
#'   Wisnoski, N. I., & Shoemaker, L. G. (2022). Seed banks alter metacommunity diversity: the
#'   interactive effects of competition, dispersal and dormancy. *Ecology Letters*, 25,
#'   740--753. \doi{10.1111/ele.13944}
#' @family simulate metacommunities
#' @examples
#' set.seed(1)
#' land <- landscape_grid(side = 5)
#' tr <- species_traits(4)
#' bank <- dormancy_control(germination = 0.3, survival = 0.9)
#' sim <- simulate_metacommunity(land, tr, alpha = matrix(0.05, 4, 4), n_steps = 50,
#'                               dormancy = bank)
#' colSums(sim$abundance)
#' colSums(sim$bank)
#' @export
dormancy_control <- function(germination, survival = 1, cue_half = NULL, bank_disturbance = 0) {
  cite_method("dormancy_control")
  prob <- function(x, name, open = FALSE) {
    ok <- is.numeric(x) && length(x) >= 1 && !anyNA(x) && all(x <= 1) &&
      (if (open) all(x > 0) else all(x >= 0))
    if (!ok) {
      stop("`", name, "` must hold probabilities, ", if (open) "greater than 0" else "0 or more",
           " and up to 1: one value or one per species", call. = FALSE)
    }
    x
  }
  germination <- prob(germination, "germination", open = TRUE)
  survival <- prob(survival, "survival")
  bank_disturbance <- prob(bank_disturbance, "bank_disturbance")
  if (!is.null(cue_half)) {
    ok <- is.numeric(cue_half) && length(cue_half) >= 1 && !all(is.na(cue_half)) &&
      all(cue_half[!is.na(cue_half)] > 0) && all(is.finite(cue_half[!is.na(cue_half)]))
    if (!ok) {
      stop("`cue_half` must hold positive numbers, with NA for species without a food cue",
           call. = FALSE)
    }
  }
  structure(list(germination = germination, survival = survival, cue_half = cue_half,
                 bank_disturbance = bank_disturbance),
            class = "dormancy_control")
}

#' @export
print.dormancy_control <- function(x, ...) {
  rng <- function(v) {
    v <- v[!is.na(v)]
    if (length(unique(v)) == 1) format(v[1]) else paste(format(range(v)), collapse = " to ")
  }
  cat("Dormant bank (experimental): germination", rng(x$germination), "| survival",
      rng(x$survival), "| loss to disturbance", rng(x$bank_disturbance), "\n")
  if (!is.null(x$cue_half)) cat("Germination of consumers depends on food, half-saturation",
                                rng(x$cue_half), "\n")
  invisible(x)
}

#' the dormancy settings inside mc_dynamics(), in the order of its `species`: `dorm` (NULL
#' without dormancy) and the bank `bank` (sites x alive species); evaluated in the frame `st`
#' @noRd
mc_setup_dormancy <- function(st) {
  eval(quote({
    dorm <- NULL
    bank <- NULL
    bank_history <- NULL
    if (!is.null(dormancy)) {
      if (!inherits(dormancy, "dormancy_control")) {
        stop("`dormancy` must come from `dormancy_control()`", call. = FALSE)
      }
      if (lottery || !is.null(evolution)) {
        stop("`dormancy` does not yet work with `evolution` or `recruitment = \"lottery\"`",
             call. = FALSE)
      }
      per_species <- function(x, name) {
        if (length(x) == 1) return(rep(x, k_all))
        if (length(x) != k_all) {
          stop("`", name, "` of `dormancy` must have one value or one per species (", k_all,
               ")", call. = FALSE)
        }
        if (is.null(names(x))) return(unname(x))
        if (!setequal(names(x), species)) {
          stop("the names of `", name, "` of `dormancy` must be the species", call. = FALSE)
        }
        unname(x[species])
      }
      cue <- NULL
      if (!is.null(dormancy$cue_half)) {
        if (is.null(troph)) {
          stop("`cue_half` of `dormancy` needs consumers in `trophic`", call. = FALSE)
        }
        cue <- per_species(dormancy$cue_half, "cue_half")
        cue[!troph$consumer] <- NA
      }
      dorm <- list(g = per_species(dormancy$germination, "germination"),
                   s = per_species(dormancy$survival, "survival"),
                   loss = per_species(dormancy$bank_disturbance, "bank_disturbance"),
                   cue = cue)
      bank <- matrix(0, m, k_all)
      if (!is.null(history)) bank_history <- array(0, dim(history), dimnames(history))
    }
  }), st)
  invisible(st)
}

#' germination probabilities of this step (sites x alive species), from the settings `dorm`,
#' the active abundances `n` and the trophic settings `troph`
#' @noRd
dormancy_germination <- function(dorm, n, troph, alive) {
  g <- matrix(dorm$g[alive], nrow(n), length(alive), byrow = TRUE)
  if (is.null(dorm$cue)) return(g)
  cue <- dorm$cue[alive]
  for (i in which(!is.na(cue))) {
    a <- troph$attack
    food <- if (length(dim(a)) == 3) {
      vapply(seq_len(nrow(n)), function(s) sum(a[alive[i], alive, s] * n[s, ]), numeric(1))
    } else {
      c(n %*% a[alive[i], alive])
    }
    g[, i] <- g[, i] * food / (food + cue[i])
  }
  g
}

#' the transitions between active and dormant individuals at the start of a step, in the frame
#' `st`: `n` becomes the active individuals and `bank` the dormant ones that survive
#' @noRd
mc_step_dormancy <- function(st) {
  eval(quote({
    if (!is.null(dorm)) {
      g <- dormancy_germination(dorm, n, troph, alive)
      s <- matrix(dorm$s[alive], m, k, byrow = TRUE)
      tot <- n + bank
      if (all(g == 1) && all(bank == 0)) {
        # everyone is active and the bank is empty: no draws, so that results are those
        # without a bank
      } else if (isTRUE(troph$deterministic)) {
        n <- g * tot
        bank <- s * (tot - n)
      } else {
        n <- matrix(stats::rbinom(m * k, tot, g), m, k)
        bank <- matrix(stats::rbinom(m * k, tot - n, s), m, k)
      }
    }
  }), st)
  invisible(st)
}

#' losses of the bank in the sites disturbed this step (`hit`), in the frame `st`
#' @noRd
mc_bank_losses <- function(st) {
  eval(quote({
    if (!is.null(dorm) && any(hit)) {
      loss <- dorm$loss[alive]
      if (any(loss > 0)) {
        sub <- bank[hit, , drop = FALSE]
        sub[stats::runif(length(sub)) < rep(loss, each = sum(hit))] <- 0
        bank[hit, ] <- sub
      }
    }
  }), st)
  invisible(st)
}
