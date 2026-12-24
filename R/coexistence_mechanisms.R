#' Coexistence mechanisms of a simulation
#'
#' Partitions the growth rate of each species in a run of [simulate_metacommunity()] into
#' the contributions of variation in the environment, variation in competition and their
#' covariance, by the simulation approach of Ellner et al. (2016, 2019), in time (relative
#' nonlinearity and the temporal storage effect) or in space (spatial relative nonlinearity,
#' the spatial storage effect and the fitness-density covariance). Unlike
#' [storage_effect()], it also works with `evolution`, where the growth rates come from the
#' phenotypes of the populations.
#'
#' The model is that of [storage_effect()]: in site \eqn{x} and step \eqn{t}, from the state at
#' the start of the step (active plus dormant individuals, \eqn{T}), the per capita rate of
#' increase of species \eqn{j} is
#' \deqn{\rho_j = s_j (1 - g_j) + \lambda_j g_j / (1 + \kappa_j),}{rho_j = s_j (1 - g_j) +
#' lambda_j g_j / (1 + kappa_j),}
#' with the environmental factors \eqn{\lambda_j}{lambda_j} (growth rate of the niche) and
#' \eqn{g_j} (germination, cued by the environment with `env_cue` of [dormancy_control()]),
#' the competitive factor \eqn{\kappa_j = \sum_k \alpha_{jk} g_k T_k}{kappa_j = sum_k alpha_jk
#' g_k T_k} and the survival in the bank \eqn{s_j}. With `evolution`, \eqn{\lambda_j}{lambda_j}
#' is the rate the run recorded for each population in each step (`growth_history` of
#' `evolution`), which depends on its phenotype; for a species absent from a site, it is the
#' rate of an immigrant at the mean of the pool. A species that never takes part in the run (no
#' individuals and no arrivals) has no recorded rate and its components are `NA`: to measure
#' the growth of an invader with evolution, keep it in the run at low density, as Ellner et
#' al. (2016) do with invaders in their simulations.
#'
#' Following the functional decomposition of Ellner et al. (2019, eqns 14, 15 and 23), "removing
#' the variation" of a factor sets it to its average, and removing the covariance of the
#' factors pairs each value of one with every value of the other (the expectation of the
#' random shuffling of Ellner et al. 2016, computed exactly, so the result has no Monte Carlo
#' error):
#'
#' * `baseline`: \eqn{\varepsilon^0}{e0}, the rate with every factor at its average;
#' * `environment`: \eqn{\varepsilon^E}{eE}, the change when the environmental factors vary
#'   and competition stays at its average;
#' * `competition`: \eqn{\varepsilon^C}{eC}, the change when competition varies and the
#'   environment stays at its average;
#' * `interaction`: \eqn{\varepsilon^{(E\#C)}}{e(E#C)}, the further change when both vary
#'   independently of each other;
#' * `storage`: \eqn{\varepsilon^{(EC)}}{e(EC)}, the further change from their covariance.
#'
#' With `scale = "temporal"`, the averages are taken over the steps within each site, the
#' rate is \eqn{\log \rho}{log rho} and the components are averaged over sites; they add up to
#' `rbar`, the mean of \eqn{\log \rho}{log rho}, as in [storage_effect()], whose `component`
#' estimates `storage` by random permutations. With `scale = "spatial"`, the averages are taken
#' over the sites within each step and the rate is \eqn{\rho - 1}{rho - 1}; the growth of the
#' whole population in a step, \eqn{\tilde\lambda_j - 1 = \sum_x T_x \rho_x / \sum_x T_x - 1}{
#' sum_x T_x rho_x / sum_x T_x - 1}, adds the fitness-density covariance
#' \eqn{\mathrm{Cov}_x(\nu_j, \rho_j)}{Cov_x(nu_j, rho_j)}, with \eqn{\nu}{nu} the density in
#' each site relative to the mean density (Ellner et al. 2019, eqns 22 and 23), so that the six
#' components add up to `growth`. The spatial components are averaged over the steps in which
#' the species is present in some site; for a species never present, over every step, without
#' a density covariance, and `growth` is then the growth of an invader spread evenly over the
#' sites.
#'
#' Invader-resident comparisons are differences of these components between a species absent
#' from the run (the invader) and the residents; Ellner et al. (2019) suggest weighting the
#' residents equally rather than with the scaling factors of Chesson (1994). Their terms are not
#' identical to the small-variance terms of standard modern coexistence theory: the
#' `interaction` term, for instance, comes from higher-order terms that it drops (Ellner et al.
#' 2019).
#'
#' @inheritParams storage_effect
#' @param sim An `mc_sim` object from [simulate_metacommunity()], with Beverton-Holt
#'   recruitment and without disturbance, losses of the bank or trophic interactions (a
#'   [trophic_control()] with all attack rates 0, as used for deterministic runs, is allowed).
#'   With `evolution` (not yet together with `dormancy`), the run must also record the steps
#'   in `steps`.
#' @param scale `"temporal"` for the decomposition over time within sites, or `"spatial"` for
#'   the decomposition over sites within steps.
#' @return A data frame of class `coexistence_mechanisms`, one row per species, with
#'   `baseline`, `environment`, `competition`, `interaction` and `storage`, and with
#'   `scale = "temporal"` their sum `rbar`, or with `scale = "spatial"` the
#'   `density_covariance` and the sum `growth`; also `n` (site-steps, or steps, averaged over)
#'   and `present` (whether the species was present at the start of any of them). Components
#'   of a species whose rate is 0 somewhere, so that \eqn{\log \rho}{log rho} is infinite, are
#'   `NA`. The attributes `scale` and `steps` keep the settings.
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
#'
#' Ellner, S. P., Snyder, R. E., Adler, P. B., & Hooker, G. (2019). An expanded modern
#' coexistence theory for empirical applications. *Ecology Letters*, 22, 3--18.
#' \doi{10.1111/ele.13159}
#' @family simulate metacommunities
#' @seealso [storage_effect()] for the environment-competition covariance and the storage
#'   effect alone; [dormancy_control()] and [evolution_control()].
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
#' cm <- coexistence_mechanisms(sim, env_time, steps = 101:300)
#' cm
#' # B is absent: invader minus resident, component by component (equal weights)
#' cm["B", 1:6] - cm["A", 1:6]
#' @export
coexistence_mechanisms <- function(sim, env_time = NULL, steps = NULL,
                                   scale = c("temporal", "spatial")) {
  cite_method("coexistence_mechanisms")
  if (!inherits(sim, "mc_sim")) {
    stop("`sim` must be an `mc_sim` object from `simulate_metacommunity()`", call. = FALSE)
  }
  scale <- match.arg(scale)
  ser <- mechanism_series(sim, env_time, steps, "coexistence_mechanisms",
                          allow_evolution = TRUE)
  out <- if (scale == "temporal") mechanisms_temporal(ser) else mechanisms_spatial(ser)
  attr(out, "scale") <- scale
  attr(out, "steps") <- ser$steps
  class(out) <- c("coexistence_mechanisms", "data.frame")
  out
}

#' the per capita rate of increase from the environmental factors (lambda, g), the survival
#' s and the competition kappa, arrays of the same shape
#' @noRd
mechanism_rho <- function(lam, g, s, kappa) s * (1 - g) + lam * g / (1 + kappa)

#' the temporal decomposition of log rho in each site, averaged over sites (one row per
#' species), from the series of mechanism_series()
#' @noRd
mechanisms_temporal <- function(ser) {
  lam <- ser$lambda
  g <- ser$germination
  s <- ser$survival
  kap <- ser$competition
  m <- ser$m
  k <- ser$k
  n_t <- length(ser$steps)
  # averages over the steps of each site, repeated over the steps
  over_steps <- function(a) {
    avg <- apply(a, c(1, 2), mean)
    array(avg, dim(a))
  }
  lam0 <- over_steps(lam)
  g0 <- over_steps(g)
  kap0 <- over_steps(kap)
  r <- function(l, gg, kk) log(mechanism_rho(l, gg, s, kk))
  site_mean <- function(a) apply(a, c(1, 2), mean)
  r_full <- site_mean(r(lam, g, kap))
  r_0 <- site_mean(r(lam0, g0, kap0))
  r_e <- site_mean(r(lam, g, kap0))
  r_c <- site_mean(r(lam0, g0, kap))
  # E and C independent: every step of the environment with every step of competition
  r_ind <- matrix(0, m, k)
  for (u in seq_len(n_t)) {
    kk <- array(kap[, , u], c(m, k, n_t))
    r_ind <- r_ind + site_mean(r(lam, g, kk))
  }
  r_ind <- r_ind / n_t
  parts <- cbind(baseline = colMeans(r_0), environment = colMeans(r_e - r_0),
                 competition = colMeans(r_c - r_0),
                 interaction = colMeans(r_ind - r_e - r_c + r_0),
                 storage = colMeans(r_full - r_ind))
  parts[!is.finite(parts)] <- NA_real_
  data.frame(parts, rbar = rowSums(parts), n = m * n_t,
             present = apply(ser$total > 0, 2, any), row.names = ser$species)
}

#' the spatial decomposition of rho - 1 in each step, averaged over the steps (one row per
#' species), from the series of mechanism_series()
#' @noRd
mechanisms_spatial <- function(ser) {
  lam <- ser$lambda
  g <- ser$germination
  s <- ser$survival
  kap <- ser$competition
  total <- ser$total
  m <- ser$m
  k <- ser$k
  n_t <- length(ser$steps)
  over_sites <- function(a) {
    avg <- apply(a, c(2, 3), mean)
    array(rep(avg, each = m), dim(a))
  }
  lam0 <- over_sites(lam)
  g0 <- over_sites(g)
  kap0 <- over_sites(kap)
  rho <- function(l, gg, kk) mechanism_rho(l, gg, s, kk) - 1
  step_mean <- function(a) apply(a, c(2, 3), mean)
  full <- rho(lam, g, kap)
  e_full <- step_mean(full)
  e_0 <- step_mean(rho(lam0, g0, kap0))
  e_e <- step_mean(rho(lam, g, kap0))
  e_c <- step_mean(rho(lam0, g0, kap))
  # E and C independent: every site of the environment with every site of competition
  e_ind <- matrix(0, k, n_t)
  for (y in seq_len(m)) {
    kk <- array(rep(kap[y, , ], each = m), dim(kap))
    e_ind <- e_ind + step_mean(rho(lam, g, kk))
  }
  e_ind <- e_ind / m
  # growth of the whole population: sum_x T_x rho_x / sum_x T_x (species x steps)
  n_sum <- apply(total, c(2, 3), sum)
  weighted <- apply(total * (full + 1), c(2, 3), sum) / n_sum - 1
  cov_nu <- weighted - e_full
  present_t <- n_sum > 0
  rows <- lapply(seq_len(k), function(j) {
    use <- if (any(present_t[j, ])) present_t[j, ] else rep(TRUE, n_t)
    avg <- function(a) mean(a[j, use])
    dens <- if (any(present_t[j, ])) avg(cov_nu) else NA_real_
    c(baseline = avg(e_0), environment = avg(e_e - e_0), competition = avg(e_c - e_0),
      interaction = avg(e_ind - e_e - e_c + e_0), storage = avg(e_full - e_ind),
      density_covariance = dens, n = sum(use))
  })
  parts <- do.call(rbind, rows)
  parts[, 1:6][!is.finite(parts[, 1:6])] <- NA_real_
  comp <- parts[, 1:6, drop = FALSE]
  growth <- rowSums(comp[, 1:5, drop = FALSE]) + ifelse(is.na(comp[, 6]), 0, comp[, 6])
  data.frame(comp, growth = growth, n = parts[, "n"],
             present = apply(total > 0, 2, any), row.names = ser$species)
}

#' @param x A `coexistence_mechanisms` object.
#' @param digits Number of significant digits printed.
#' @param ... Passed to [print()].
#' @rdname coexistence_mechanisms
#' @export
print.coexistence_mechanisms <- function(x, digits = 4, ...) {
  steps <- attr(x, "steps")
  cat("Coexistence mechanisms (", attr(x, "scale"), ") over ", length(steps), " steps\n",
      sep = "")
  y <- x
  attr(y, "scale") <- NULL
  attr(y, "steps") <- NULL
  print(format(as.data.frame(unclass(y), row.names = rownames(x)), digits = digits), ...)
  invisible(x)
}
