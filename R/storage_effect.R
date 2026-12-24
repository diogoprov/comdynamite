#' Environment-competition covariance and the temporal storage effect of a simulation
#'
#' Measures, from a run of [simulate_metacommunity()], the ingredients of the temporal storage
#' effect (Chesson 1994, 2000) and the storage-effect component of the growth rate of each
#' species, by the simulation method of Ellner et al. (2016).
#'
#' In each site \eqn{x} and step \eqn{t}, from the state at the start of the step (active plus
#' dormant individuals, \eqn{T}), the per capita rate of increase of species \eqn{j} before
#' dispersal is
#' \deqn{\rho_j = s_j (1 - g_j) + \lambda_j g_j / (1 + \sum_k \alpha_{jk} g_k T_k),}{rho_j =
#' s_j (1 - g_j) + lambda_j g_j / (1 + sum_k alpha_jk g_k T_k),}
#' with \eqn{\lambda_j}{lambda_j} the growth rate of the niche in the environment of the step,
#' \eqn{g_j} the germination probability of the step (cued by the environment with
#' `env_cue` of [dormancy_control()]) and \eqn{s_j} the survival in the bank; without a bank,
#' \eqn{g_j = 1} and \eqn{s_j = 0}. This is the annual plant model of Chesson (1994), which the
#' engine follows in one site without dispersal or seeding. The environmental response is
#' \eqn{\mathcal{E}_j = \log(\lambda_j g_j)}{E_j = log(lambda_j g_j)} and the competitive
#' response \eqn{\mathcal{C}_j = \log(1 + \sum_k \alpha_{jk} g_k T_k)}{C_j = log(1 + sum_k
#' alpha_jk g_k T_k)}.
#'
#' For each species, pooled over sites and steps, the function returns the covariance and
#' correlation of \eqn{\mathcal{E}}{E} and \eqn{\mathcal{C}}{C}, the mean of
#' \eqn{\log \rho}{log rho} (\eqn{\bar r}{rbar}), the same mean with the competition series
#' \eqn{\sum_k \alpha_{jk} g_k T_k}{sum_k alpha_jk g_k T_k} permuted in time within each site
#' (\eqn{\bar r^\#}{rbar#}, averaged over `n_perm` permutations, the same for every species)
#' and the difference \eqn{\bar r - \bar r^\#}{rbar - rbar#}. The permutation keeps the
#' distributions of environment and competition and breaks only their covariance, so the
#' difference is the part of the growth rate that comes from that covariance.
#'
#' For a species absent from the run, \eqn{\bar r}{rbar} is its invasion growth rate against
#' the residents. The storage effect of an invader \eqn{i} is then
#' \eqn{\Delta_i = (\bar r_i - \bar r_i^\#) - q_{ir} (\bar r_r - \bar r_r^\#)}{Delta_i =
#' (rbar_i - rbar_i#) - q_ir (rbar_r - rbar_r#)}, summed over residents \eqn{r}, with the
#' scaling factors \eqn{q_{ir}}{q_ir} of Ellner et al. (2016). For species that are mirror
#' images of each other, \eqn{q_{ir} = 1}{q_ir = 1}; otherwise the scaling factors are left to
#' the user. When \eqn{\mathcal{E}}{E} and \eqn{\mathcal{C}}{C} enter \eqn{\log \rho}{log rho}
#' additively (without a bank, or with \eqn{s = 0}), the permutation does not change the mean
#' and the difference is 0: the storage effect needs a buffer.
#'
#' The state at the start of step \eqn{t} is the state recorded at the end of step
#' \eqn{t - 1}, so the run must record every step from the one before the first of `steps`
#' (`record_steps` of [simulate_metacommunity()]). In the steps with seeding (`seed_steps`),
#' the seeds enter before germination and the recorded state lacks them, so those steps are
#' better left out of `steps`. With random draws, \eqn{\rho}{rho} is the expected rate given
#' the state, not the realised one.
#'
#' @param sim An `mc_sim` object from [simulate_metacommunity()], with Beverton-Holt
#'   recruitment and without `evolution`, disturbance, losses of the bank or trophic
#'   interactions (a [trophic_control()] with all attack rates 0, as used for deterministic
#'   runs, is allowed).
#' @param env_time The `env_time` given to [simulate_metacommunity()] for the run, which the
#'   output does not keep. `NULL` for a run in a constant environment.
#' @param steps The steps to use, each with the state recorded at the end of the step before.
#'   `NULL` (the default) uses every step after the first recorded one, when the recorded
#'   steps are consecutive.
#' @param n_perm Number of permutations of the competition series.
#' @return A data frame of class `storage_effect`, one row per species, with `cov_ec` and
#'   `cor_ec` (covariance and correlation of \eqn{\mathcal{E}}{E} and \eqn{\mathcal{C}}{C}),
#'   `rbar`, `rbar_perm`, `component` (`rbar - rbar_perm`), `n` (site-steps) and `present`
#'   (whether the species was present at the start of any of them). The series are kept in the
#'   attribute `series`, a list with the arrays (sites x species x steps) `E`, `C` and
#'   `log_rho`. Species whose environmental response is 0 somewhere have `-Inf` in `E` and `NA`
#'   in `cov_ec` and `cor_ec`.
#' @references
#' Chesson, P. (1994). Multispecies competition in variable environments. *Theoretical
#' Population Biology*, 45, 227--276. \doi{10.1006/tpbi.1994.1013}
#'
#' Chesson, P. (2000). Mechanisms of maintenance of species diversity. *Annual Review of
#' Ecology and Systematics*, 31, 343--366. \doi{10.1146/annurev.ecolsys.31.1.343}
#'
#' Ellner, S. P., Snyder, R. E., & Adler, P. B. (2016). How to quantify the temporal storage
#' effect using simulations instead of math. *Ecology Letters*, 19, 1333--1342.
#' \doi{10.1111/ele.12672}
#' @family simulate metacommunities
#' @seealso [dormancy_control()] for the bank and the environmental cue of germination.
#' @examples
#' sp <- c("A", "B")
#' traits <- data.frame(optimum = c(35, 65), sigma = 15, r_max = 20, row.names = sp)
#' alpha <- matrix(0.01, 2, 2, dimnames = list(sp, sp))
#' set.seed(1)
#' env_time <- matrix(stats::runif(2 * 300, 20, 80), 2, 300)
#' initial <- matrix(c(10, 10, 0, 0), 2, 2, dimnames = list(NULL, sp))
#' sim <- simulate_metacommunity(
#'   landscape_implicit(n_sites = 2, env_range = c(20, 80)), traits, alpha,
#'   dispersal = 0, n_steps = 300, env_time = env_time, seed_steps = numeric(0),
#'   initial = initial, record_steps = 1:300,
#'   dormancy = dormancy_control(0.5, 0.9, env_cue = TRUE, germination_min = 0.02),
#'   trophic = trophic_control(matrix(0, 2, 2, dimnames = list(sp, sp)),
#'                             deterministic = TRUE, threshold = 1e-300))
#' # B is absent: its rbar is its invasion growth rate against A
#' set.seed(2)
#' se <- storage_effect(sim, env_time, steps = 101:300, n_perm = 50)
#' se
#' # the storage effect of B (the two species are mirror images: scaling factor 1)
#' se["B", "component"] - se["A", "component"]
#' @export
storage_effect <- function(sim, env_time = NULL, steps = NULL, n_perm = 200) {
  cite_method("storage_effect")
  if (!inherits(sim, "mc_sim")) {
    stop("`sim` must be an `mc_sim` object from `simulate_metacommunity()`", call. = FALSE)
  }
  check_count(n_perm, "n_perm")
  ser <- mechanism_series(sim, env_time, steps, "storage_effect")
  total <- ser$total
  m <- ser$m
  k <- ser$k
  sp <- ser$species
  n_t <- length(ser$steps)
  lam <- ser$lambda
  g <- ser$germination
  s_arr <- ser$survival
  comp <- ser$competition
  steps <- ser$steps
  log_rho <- function(comp) log(s_arr * (1 - g) + lam * g / (1 + comp))
  big_e <- log(lam * g)
  big_c <- log(1 + comp)
  lr <- log_rho(comp)

  # the same permutations of the steps within each site for every species
  perm_mean <- matrix(0, n_perm, k)
  for (p in seq_len(n_perm)) {
    shuffled <- comp
    for (x in seq_len(m)) shuffled[x, , ] <- comp[x, , sample(n_t), drop = FALSE]
    perm_mean[p, ] <- apply(log_rho(shuffled), 2, mean)
  }
  rbar <- apply(lr, 2, mean)
  rbar_perm <- colMeans(perm_mean)
  pooled <- function(fun) {
    vapply(seq_len(k), function(j) {
      e <- c(big_e[, j, ])
      if (any(!is.finite(e))) return(NA_real_)
      fun(e, c(big_c[, j, ]))
    }, numeric(1))
  }
  out <- data.frame(cov_ec = pooled(stats::cov), cor_ec = pooled(storage_effect_cor),
                    rbar = rbar, rbar_perm = rbar_perm, component = rbar - rbar_perm,
                    n = m * n_t, present = apply(total > 0, 2, any), row.names = sp)
  attr(out, "series") <- list(E = big_e, C = big_c, log_rho = lr)
  attr(out, "steps") <- steps
  class(out) <- c("storage_effect", "data.frame")
  out
}

#' the series that storage_effect() and coexistence_mechanisms() decompose, from the run
#' `sim`: for each site, species and step of `steps`, the state at the start of the step
#' (`total`, active plus dormant), the growth rate of the niche (`lambda`), the germination
#' (`germination`), the survival in the bank (`survival`) and the competition felt,
#' sum_k alpha_jk g_k T_k (`competition`); with `evolution` (only when `allow_evolution`), the
#' growth rates are those the run recorded (`growth_history` of `evolution`)
#' @noRd
mechanism_series <- function(sim, env_time, steps, caller, allow_evolution = FALSE) {
  if (!inherits(sim, "mc_sim")) {
    stop("`sim` must be an `mc_sim` object from `simulate_metacommunity()`", call. = FALSE)
  }
  storage_effect_check(sim, caller, allow_evolution)
  history <- sim$history
  if (is.null(history)) {
    stop("`sim` has no recorded steps: run it with `record_steps`", call. = FALSE)
  }
  recorded <- as.numeric(sub("^step", "", dimnames(history)[[3]]))
  if (is.null(steps)) {
    if (length(recorded) < 2 || any(diff(recorded) != 1)) {
      stop("the recorded steps of `sim` are not consecutive: give `steps`", call. = FALSE)
    }
    steps <- recorded[-1]
  }
  if (!is.numeric(steps) || length(steps) < 2 || anyNA(steps) || any(steps != round(steps)) ||
        any(steps < 2) || any(steps > sim$n_steps)) {
    stop("`steps` must be at least 2 whole steps between 2 and ", sim$n_steps, call. = FALSE)
  }
  steps <- sort(unique(steps))
  before <- match(steps - 1, recorded)
  if (anyNA(before)) {
    stop("`sim` does not record the steps before ", toString(utils::head(steps[is.na(before)])),
         ": record every step from ", min(steps) - 1, call. = FALSE)
  }
  evolving <- !is.null(sim$evolution)
  if (evolving) {
    growth <- sim$evolution$growth_history
    at <- match(steps, recorded)
    if (is.null(growth)) {
      stop("`sim` has no `growth_history` in `evolution`: run it again with this version of ",
           "comdynamite", call. = FALSE)
    }
    if (anyNA(at)) {
      stop("with `evolution`, `sim` must also record the steps ",
           toString(utils::head(steps[is.na(at)])), call. = FALSE)
    }
  }
  total <- history[, , before, drop = FALSE]
  if (!is.null(sim$bank_history)) total <- total + sim$bank_history[, , before, drop = FALSE]
  m <- dim(total)[1]
  sp <- dimnames(total)[[2]]
  k <- length(sp)
  n_t <- length(steps)

  # growth rates of the niche and germination of each step, as in the engine
  inp <- mc_sim_inputs(sim$landscape, sim$traits, sim$alpha, sim$env, env_time, NULL,
                       sim$n_steps)
  r_fun <- if (is.function(inp$r)) inp$r else function(step) inp$r
  dorm <- storage_effect_dormancy(sim, inp, k)
  lam <- g <- array(0, c(m, k, n_t), dimnames = dimnames(total))
  for (t in seq_len(n_t)) {
    r_now <- if (evolving) growth[, , at[t]] else r_fun(steps[t])
    r_now <- matrix(r_now, m, k)
    lam[, , t] <- r_now
    g[, , t] <- if (is.null(dorm)) 1 else {
      dormancy_germination(dorm, matrix(0, m, k), NULL, seq_len(k), r_now)
    }
  }
  s <- if (is.null(dorm)) rep(0, k) else dorm$s
  s_arr <- array(rep(s, each = m), c(m, k, n_t))
  alpha <- inp$alpha
  # competition felt by each species: sum_k alpha_jk g_k T_k (sites x species x steps)
  active <- g * total
  comp <- array(0, dim(active), dimnames(active))
  for (t in seq_len(n_t)) comp[, , t] <- active[, , t] %*% t(alpha)
  list(total = total, lambda = lam, germination = g, survival = s_arr, competition = comp,
       steps = steps, species = sp, m = m, k = k)
}

#' correlation, NA when either series is constant
#' @noRd
storage_effect_cor <- function(a, b) {
  if (stats::sd(a) == 0 || stats::sd(b) == 0) return(NA_real_)
  stats::cor(a, b)
}

#' stops unless the run of `sim` follows the annual plant model that storage_effect() uses
#' @noRd
storage_effect_check <- function(sim, caller = "storage_effect", allow_evolution = FALSE) {
  fun <- paste0("`", caller, "()`")
  if (!identical(sim$recruitment, "beverton_holt")) {
    stop(fun, " needs Beverton-Holt recruitment, not \"", sim$recruitment, "\"",
         call. = FALSE)
  }
  if (!is.null(sim$evolution) && !allow_evolution) {
    stop(fun, " does not work with `evolution`: use `coexistence_mechanisms()`", call. = FALSE)
  }
  if (!is.null(sim$evolution) && !is.null(sim$dormancy)) {
    stop(fun, " does not yet work with `evolution` and `dormancy` together", call. = FALSE)
  }
  if (any(sim$disturbance > 0)) {
    stop(fun, " does not work with `disturbance`", call. = FALSE)
  }
  troph <- sim$trophic
  if (!is.null(troph) && (any(troph$attack != 0) || identical(troph$basal, "ricker"))) {
    stop(fun, " does not work with trophic interactions: `trophic` may only set ",
         "deterministic transitions (all attack rates 0, Beverton-Holt)", call. = FALSE)
  }
  if (!is.null(sim$dormancy)) {
    if (any(sim$dormancy$bank_disturbance > 0)) {
      stop(fun, " does not work with `bank_disturbance`", call. = FALSE)
    }
    if (!is.null(sim$dormancy$cue_half)) {
      stop(fun, " does not work with germination cued by food (`cue_half`)",
           call. = FALSE)
    }
  }
  invisible(sim)
}

#' the settings of the bank of `sim` as the engine uses them (or NULL without a bank)
#' @noRd
storage_effect_dormancy <- function(sim, inp, k) {
  dormancy <- sim$dormancy
  if (is.null(dormancy)) return(NULL)
  sp <- rownames(inp$traits)
  per_species <- function(x) {
    if (length(x) == 1) return(rep(x, k))
    if (is.null(names(x))) unname(x) else unname(x[sp])
  }
  env_cue <- NULL
  if (isTRUE(dormancy$env_cue)) {
    niche <- if (is.data.frame(inp$niche)) list(inp$niche) else inp$niche
    r_max <- Reduce(`*`, lapply(niche, function(x) as_traits(x)[sp, "r_max"]))
    env_cue <- list(r_max = r_max, g_min = per_species(dormancy$germination_min))
  }
  list(g = per_species(dormancy$germination), s = per_species(dormancy$survival),
       cue = NULL, env_cue = env_cue)
}

#' @param x A `storage_effect` object.
#' @param digits Number of significant digits printed.
#' @param ... Passed to [print()].
#' @rdname storage_effect
#' @export
print.storage_effect <- function(x, digits = 4, ...) {
  cat("Environment-competition covariance and storage-effect components over",
      length(attr(x, "steps")), "steps\n")
  y <- x
  attr(y, "series") <- NULL
  attr(y, "steps") <- NULL
  print(format(as.data.frame(unclass(y), row.names = rownames(x)), digits = digits), ...)
  invisible(x)
}
