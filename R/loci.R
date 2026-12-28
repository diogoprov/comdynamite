# A genetic architecture of a few diploid, biallelic, additive loci (`loci` of
# evolution_control()). Each population carries the frequency of allele 1 at each locus, as an
# array of sites x species x loci, and its genetic mean and variance follow from them under
# Hardy-Weinberg proportions and linkage equilibrium. The helpers at the top are functions of
# the frequencies; those at the bottom (`loci_step_*`) change the state frame of mc_dynamics().
# Selection changes the frequencies by the formula of Wright (1937), and the loss of variance
# to stabilising selection at loci with two alleles is that of Barton (1986); both are in the
# references of evolution_control().

#' stops unless `loci` is a list with `n`, `effect`, `mutation` and, optionally, `origin` and
#' `frequency`; returns it with `origin` filled in
#' @noRd
check_loci <- function(loci) {
  known <- c("n", "effect", "mutation", "origin", "frequency")
  ok <- is.list(loci) && !is.null(names(loci)) && all(names(loci) %in% known) &&
    all(known[1:3] %in% names(loci)) && !anyDuplicated(names(loci))
  if (!ok) {
    stop("`loci` must be `NULL` or a list with `n`, `effect` and `mutation` (and, optionally, ",
         "`origin` and `frequency`)", call. = FALSE)
  }
  check_count(loci$n, "loci$n")
  if (is.matrix(loci$effect)) {
    # effects on several traits (pleiotropy), for simulate_individuals()
    if (!is.numeric(loci$effect) || nrow(loci$effect) != loci$n ||
        !all(is.finite(loci$effect))) {
      stop("`loci$effect` as a matrix needs one row per locus (", loci$n, ") and one column ",
           "per trait, with finite numbers", call. = FALSE)
    }
  } else {
    check_number(loci$effect, "loci$effect", lower = 0, open = c(TRUE, FALSE))
  }
  mu <- loci$mutation
  if (!is.numeric(mu) || length(mu) < 1 || anyNA(mu) || any(mu < 0 | mu > 0.5)) {
    stop("`loci$mutation` must hold numbers between 0 and 0.5: one value or one per species",
         call. = FALSE)
  }
  if (is.null(loci$origin)) loci$origin <- 0
  check_number(loci$origin, "loci$origin")
  f <- loci$frequency
  if (!is.null(f)) {
    shape <- if (is.matrix(f)) ncol(f) == loci$n else length(f) %in% c(1, loci$n)
    if (!is.numeric(f) || !shape || anyNA(f) || any(f < 0 | f > 1)) {
      stop("`loci$frequency` must hold numbers between 0 and 1: one value, one per locus (",
           loci$n, ") or a matrix of species x loci", call. = FALSE)
    }
  }
  loci[intersect(known, names(loci))]
}

#' stops when `loci` meets a setting of evolution_control() that it cannot go with, and warns
#' when `genetic_var` was given (`given`), since the variance comes from the loci
#' @noRd
check_loci_settings <- function(given, env_var, mutation_var, variance_selection,
                                immigrant_selection, several = FALSE) {
  if (!is.null(mutation_var)) {
    stop("`loci` cannot go with `mutation_var`: the variance comes from the allele ",
         "frequencies, and mutation from `loci$mutation`", call. = FALSE)
  }
  if (!isFALSE(variance_selection)) {
    stop("`loci` cannot go with `variance_selection`: selection changes the allele ",
         "frequencies, and the variance with them", call. = FALSE)
  }
  if (!isFALSE(immigrant_selection)) {
    stop("`loci` cannot go with `immigrant_selection = TRUE` or \"two_class\"", call. = FALSE)
  }
  if (is_covariance(env_var) && !several) {
    stop("`loci` with one `effect` are for one trait: `env_var` cannot be a covariance matrix",
         call. = FALSE)
  }
  if (given) {
    warning("`genetic_var` is ignored with `loci`: the genetic variance comes from the allele ",
            "frequencies", call. = FALSE)
  }
  invisible(NULL)
}

#' the allele frequencies of the regional pool of each species (species x loci), which give
#' its `optimum`: the first loci fixed for allele 1, at most one locus at an intermediate
#' frequency and the others fixed for allele 0
#' @noRd
loci_initial <- function(optimum, loci) {
  top <- loci$origin + 2 * loci$effect * loci$n
  full <- (optimum - loci$origin) / (2 * loci$effect)
  if (any(full < -1e-8 | full > loci$n + 1e-8)) {
    stop("with `loci`, the optimum of every species must be between `origin` (", loci$origin,
         ") and `origin + 2 * effect * n` (", top, ")", call. = FALSE)
  }
  full[abs(full - round(full)) < 1e-8] <- round(full[abs(full - round(full)) < 1e-8])
  p <- outer(full, seq_len(loci$n) - 1, "-")
  matrix(pmin(pmax(p, 0), 1), length(optimum), loci$n)
}

#' the allele frequencies of the regional pool of each of `k` species (species x loci) from
#' `frequency` of `loci`: one value, one per locus or a matrix of species x loci
#' @noRd
loci_frequency <- function(loci, k, species = NULL) {
  f <- loci$frequency
  if (is.matrix(f)) f <- by_reference(f, species, "loci$frequency")
  if (is.matrix(f)) {
    if (nrow(f) != k) {
      stop("`loci$frequency` has ", nrow(f), " rows and there are ", k, " species",
           call. = FALSE)
    }
    return(unname(f))
  }
  matrix(as.numeric(f), k, loci$n, byrow = TRUE)
}

#' the allele frequencies of the regional pool of each species (species x loci): `frequency`
#' of `loci` when given, otherwise those that give its `optimum`
#' @noRd
loci_pool <- function(optimum, loci, species = NULL) {
  if (is.null(loci$frequency)) loci_initial(optimum, loci) else
    loci_frequency(loci, length(optimum), species)
}

#' the mutation probability of each of `k` species from `mutation` of `loci`: one value (kept
#' as one) or one per species
#' @noRd
loci_mutation <- function(loci, k, species = NULL) {
  mu <- as.numeric(by_reference(loci$mutation, species, "loci$mutation"))
  if (!length(mu) %in% c(1L, k)) {
    stop("`loci$mutation` needs one value or one per species (", k, ")", call. = FALSE)
  }
  mu
}

#' the mutation probability in the state `st`: one value, or a matrix of sites x alive species
#' @noRd
loci_step_mu <- function(st) {
  mu <- st$ev$loci_mu
  if (length(mu) == 1) mu else matrix(mu[st$alive], st$m, st$k, byrow = TRUE)
}

#' the genetic mean of each population (sites x species) from its allele frequencies `p`
#' (sites x species x loci): origin + 2 * effect * sum of the frequencies; NA where absent
#' @noRd
loci_mean <- function(p, loci) {
  loci$origin + 2 * loci$effect * rowSums(p, dims = 2)
}

#' the genetic variance of each population (sites x species) from its allele frequencies `p`,
#' with Hardy-Weinberg proportions and linkage equilibrium: 2 * effect^2 * sum of p (1 - p)
#' @noRd
loci_variance <- function(p, loci) {
  2 * loci$effect^2 * rowSums(p * (1 - p), dims = 2)
}

#' the allele frequencies `p` after Gaussian selection in the populations `cells`, by the
#' formula of Wright (1937), dp = p (1 - p) / 2 * dlog(W) / dp, with the mean fitness
#' log(W) = -log(V) / 2 - d^2 / (2 V), where `d` (sites x species) is the distance of the mean
#' phenotype from the optimum and `width` (V = sigma^2 + G + VE) the width of selection:
#' dp = p (1 - p) (a d / V - a^2 (1 - 2 p) / (2 V) (1 - d^2 / V)), over `per` steps per
#' generation. The first term changes the mean (summed over loci, the response of Lande 1976)
#' and the second, which comes from G in V, removes variance near the optimum (Barton 1986).
#' With `beta` (sites x species), the gradient of a growth rate w that is taken at the mean
#' of the population (that of `trophic`), log(W) = w dt adds p (1 - p) a beta dt for a step of
#' length `dt`: summed over loci, the response G beta dt, without a term for the variance
#' @noRd
loci_select <- function(p, cells, d, width, per, loci, beta = NULL, dt = 1) {
  n_loci <- dim(p)[3]
  a <- loci$effect
  idx <- rep(cells, n_loci)
  mean_term <- a * rep(d / width, n_loci)
  var_term <- a^2 * (1 - 2 * p) / 2 * rep((1 - d^2 / width) / width, n_loci)
  out <- p + p * (1 - p) * (mean_term - var_term) / per
  if (!is.null(beta)) out <- out + p * (1 - p) * a * rep(beta * dt, n_loci)
  p[idx] <- pmin(pmax(out[idx], 0), 1)
  p
}

#' the allele frequencies `p` after a fraction `f` of a generation (a number, or sites x
#' species) of mutation between the two alleles, each at the rate `mu` per generation (a
#' number, or sites x species)
#' @noRd
loci_mutate <- function(p, mu, f) {
  p + rep(f * mu, length.out = length(p)) * (1 - 2 * p)
}

#' drift of the allele frequencies `p` in the populations `cells`: a binomial sample of
#' `size` (sites x species, rounded, at least 1) alleles at each locus that is not fixed
#' @noRd
loci_drift <- function(p, cells, size) {
  n_loci <- dim(p)[3]
  idx <- which(rep(cells, n_loci) & !is.na(p) & p > 0 & p < 1)
  if (!length(idx)) return(p)
  draws <- pmax(round(rep(size, n_loci)[idx]), 1)
  p[idx] <- stats::rbinom(length(idx), draws, p[idx]) / draws
  p
}

#' the allele frequencies of two groups merged in the populations `cells`: `w` (sites x
#' species) of `p1` and `1 - w` of `p2`; a group without frequencies (NA) counts as absent
#' @noRd
loci_mix <- function(p1, p2, w, cells) {
  idx <- rep(cells, dim(p1)[3])
  a <- ifelse(is.na(p1), 0, p1)
  b <- ifelse(is.na(p2), 0, p2)
  out <- rep(w, dim(p1)[3]) * a + rep(1 - w, dim(p1)[3]) * b
  p1[idx] <- out[idx]
  p1
}

#' the allele frequencies of the immigrants into each population: the mean of those of their
#' sources, weighted by the emigrants `em` that each sends, locus by locus
#' @noRd
loci_immigrants <- function(em, p, disp_matrix) {
  for (l in seq_len(dim(p)[3])) {
    x <- matrix(p[, , l], nrow(em), ncol(em))
    p[, , l] <- immigrant_mean(em, x, disp_matrix, x)
  }
  p
}

#' the allele frequencies at the start, in the state `st`: every population present carries
#' those of the pool of its species (`pool_p`), and no species is frozen
#' @noRd
loci_setup <- function(st) {
  ev <- st$ev
  dims <- c(st$m, st$k_all, ev$loci$n)
  st$pool_p <- array(rep(ev$loci_pool, each = st$m), dims)
  st$lp <- array(NA_real_, dims)
  at_start <- rep(st$start_pop, ev$loci$n)
  st$lp[at_start] <- st$pool_p[at_start]
  st$pool_mean <- loci_mean(st$pool_p, ev$loci)
  st$pool_g <- loci_variance(st$pool_p, ev$loci)
  st$z <- loci_mean(st$lp, ev$loci)
  st$vg <- loci_variance(st$lp, ev$loci)
  st$fixed_z <- rep(FALSE, st$k_all)
  invisible(st)
}

#' the allele frequencies after the seeds of this step, which carry those of the pool and mix
#' with residents by their numbers; changes `lp`, `z` and `vg` in the state `st`
#' @noRd
loci_step_seed <- function(st) {
  alive <- st$alive
  got <- st$added_m > 0
  la <- loci_mix(st$lp[, alive, , drop = FALSE], st$pool_p[, alive, , drop = FALSE],
                 st$n / pmax(st$n + st$added_m, 1), got)
  st$lp[, alive, ] <- la
  st$z[, alive] <- loci_mean(la, st$ev$loci)
  st$vg[, alive] <- loci_variance(la, st$ev$loci)
  invisible(st)
}

#' the allele frequencies of the alive species at the start of a step (`la`, those of the
#' pool where a population is absent) and the genetic means that follow (`za`), in `st`
#' @noRd
loci_step_start <- function(st) {
  la <- st$lp[, st$alive, , drop = FALSE]
  pool <- st$pool_p[, st$alive, , drop = FALSE]
  la[is.na(la)] <- pool[is.na(la)]
  st$la <- la
  st$za <- loci_mean(la, st$ev$loci)
  invisible(st)
}

#' writes the allele frequencies `la` of the alive species to the state `st`, with the genetic
#' means (`za`), variances (`ga`, `vg`) and phenotypes (`pa`, unless given) that follow
#' @noRd
loci_update <- function(st, la, pa = NULL) {
  ev <- st$ev
  st$la <- la
  st$za <- loci_mean(la, ev$loci)
  st$ga <- loci_variance(la, ev$loci)
  st$vg[, st$alive] <- st$ga
  st$pa <- if (!is.null(pa)) pa else {
    st$za + sweep(matrix(st$e_now - ev$ref, st$m, st$k), 2, ev$b[st$alive], "*")
  }
  invisible(st)
}

#' the adults that survive a step of the lottery are a sample of the adults: drift of their
#' allele frequencies (`l_surv`), with their mean and variance (`z_surv`, `g_surv`), in `st`
#' @noRd
loci_step_survive <- function(st) {
  ev <- st$ev
  cells <- st$surv > 0 & st$x > 0 & is.finite(ev$nu)
  la <- st$la
  # with `trophic`, being eaten selects the adults too: p (1 - p) a beta dt (loci_select())
  beta <- st$troph_fed$gradient
  if (!is.null(beta)) {
    la <- la + la * (1 - la) * ev$loci$effect * rep(beta * st$troph$dt, ev$loci$n)
    la <- pmin(pmax(la, 0), 1)
  }
  st$l_surv <- loci_drift(la, cells, 2 * ev$nu / ifelse(cells, st$x, 1))
  st$z_surv <- loci_mean(st$l_surv, ev$loci)
  st$g_surv <- loci_variance(st$l_surv, ev$loci)
  invisible(st)
}

#' selection, mutation and drift of the allele frequencies in the populations present after
#' reproduction; with a lottery, mutation and drift act on the recruits instead
#' @noRd
loci_step_select <- function(st) {
  ev <- st$ev
  width <- selection_width(ev, st$alive, st$ga)
  live <- st$n > 0
  la <- loci_select(st$la, live, st$e_now - st$pa, width, ev$per, ev$loci,
                    st$troph_fed$gradient, st$troph$dt %||% 1)
  if (!st$lottery) {
    la <- loci_mutate(la, loci_step_mu(st), 1 / ev$per)
    if (is.finite(ev$nu)) la <- loci_drift(la, live, 2 * ev$nu * st$n * ev$per)
  }
  la[rep(!live, ev$loci$n)] <- NA_real_
  loci_update(st, la)
}

#' gene flow: residents and immigrants mix their allele frequencies by their numbers, and
#' populations founded by immigrants take a binomial sample of theirs (at recruitment, with a
#' lottery); changes the evolutionary state in `st`
#' @noRd
loci_step_flow <- function(st) {
  ev <- st$ev
  res <- st$res
  imm <- st$imm_m
  both <- res > 0 & imm > 0
  founded <- res == 0 & imm > 0
  li <- loci_immigrants(st$em_to, st$la, st$flow_matrix)
  la <- loci_mix(st$la, li, res / pmax(res + imm, 1), both | founded)
  pa_now <- st$pa
  pa_now[both] <- ((res * st$pa + imm * st$p_imm) / (res + imm))[both]
  pa_now[founded] <- st$p_imm[founded]
  if (st$lottery) {
    st$no_drift[founded] <- !ev$founder
  } else if (ev$founder) {
    la <- loci_drift(la, founded, 2 * imm)
  }
  loci_update(st, la, pa_now)
}

#' allele frequencies after a lottery: those of the survivors and of the recruits, which are a
#' sample of the offspring, weighted by their numbers, with mutation in the recruits
#' @noRd
loci_step_recruit <- function(st) {
  ev <- st$ev
  rec <- st$rec
  la <- st$la
  if (is.finite(ev$nu)) la <- loci_drift(la, rec > 0 & !st$no_drift, 2 * ev$nu * rec)
  has <- st$n_new > 0
  la <- loci_mix(st$l_surv, la, st$surv / pmax(st$n_new, 1), has)
  la <- loci_mutate(la, loci_step_mu(st), rec / pmax(st$n_new, 1))
  la[rep(!has, ev$loci$n)] <- NA_real_
  loci_update(st, la)
}

#' writes the allele frequencies of the alive species back to `lp` (NA where the population is
#' gone), in the state `st`
#' @noRd
loci_step_store <- function(st) {
  la <- st$la
  la[rep(st$n == 0, st$ev$loci$n)] <- NA_real_
  st$lp[, st$alive, ] <- la
  invisible(st)
}

#' the allele frequencies of the output: sites x species x loci, NA where absent
#' @noRd
loci_output <- function(lp, absent, sites, species) {
  lp[rep(absent, dim(lp)[3])] <- NA_real_
  dimnames(lp) <- list(sites, species, paste0("locus", seq_len(dim(lp)[3])))
  lp
}

#' Effects of loci that give a genetic covariance matrix
#'
#' Builds the `effect` of the `loci` of [evolution_control()] for which the founders of
#' [simulate_individuals()] carry the additive genetic covariance matrix `G0`. With `n_loci`
#' diploid loci of two alleles, additive effects \eqn{e_l}{e_l} (one row of the matrix per
#' locus, one column per trait) and allele 1 at frequency \eqn{p}{p} at every locus, under
#' Hardy-Weinberg proportions and linkage equilibrium the covariance of the breeding values
#' is \eqn{G = 2 \sum_l p (1 - p) e_l e_l^T}{G = 2 sum_l p (1 - p) e_l e_l'}. The effects
#' returned give \eqn{G = G_0}{G = G0}, for any positive definite `G0`, which need not be
#' proportional to the environmental or to the phenotypic covariance matrix.
#'
#' The matrix of effects is \eqn{Q R}{Q R}, with \eqn{R}{R} the Cholesky factor of
#' \eqn{G_0 / (2 p (1 - p))}{G0 / (2 p (1 - p))} (\eqn{R^T R}{R'R} equal to it; that of
#' \eqn{G_0}{G0} divided by \eqn{\sqrt{2 p (1 - p)}}{sqrt(2 p (1 - p))}) and
#' \eqn{Q}{Q} a matrix of loci x traits with orthonormal columns that are orthogonal to the
#' vector of ones, so that \eqn{(Q R)^T Q R = R^T R}{(Q R)'(Q R) = R'R} and the effects on
#' each trait sum to zero. The columns of \eqn{Q}{Q} are cosines,
#' \eqn{Q_{lj} = \sqrt{2 / n} \cos(\pi (l - 1/2) j / n)}{Q[l, j] = sqrt(2 / n) cos(pi (l - 1/2)
#' j / n)} for locus \eqn{l}{l} of \eqn{n}{n} and trait \eqn{j}{j} (the basis of the discrete
#' cosine transform), so that every locus has an effect and no random number is drawn: the
#' same arguments always give the same effects. There are \eqn{n - 1}{n - 1} such columns,
#' hence more loci than traits. Since the effects sum to zero, a genotype with allele 1 at
#' every locus has the breeding value of one with allele 0 at every locus, and with
#' `frequency = 0.5` the mean of the founders is the optimum of the species whatever the
#' effects.
#'
#' The covariance is that of the pool from which the founders are drawn; in a sample of
#' \eqn{N}{N} founders it varies around `G0`, and it then changes with drift, selection,
#' mutation and gene flow.
#'
#' @param G0 The additive genetic covariance matrix to obtain: a symmetric positive definite
#'   matrix of traits x traits, or one number greater than 0 for one trait.
#' @param n_loci The number of loci, greater than the number of traits.
#' @param frequency The frequency of allele 1 at every locus in the founders, one number
#'   greater than 0 and smaller than 1; the same value goes in `frequency` of `loci`.
#' @return A matrix of `n_loci` x traits with the effect of one copy of allele 1 at each
#'   locus on each trait, with the column names of `G0`, to pass as `effect` of `loci`. For
#'   one trait, the one number that `loci` takes there, the same effect at every locus:
#'   `sqrt(G0 / (2 * frequency * (1 - frequency) * n_loci))`.
#' @family simulate metacommunities
#' @seealso [evolution_control()] for `loci`, [simulate_individuals()] for the individuals
#'   that carry them, [genetic_matrices()] for covariance matrices among species.
#' @examples
#' G0 <- matrix(c(1, 0.6, 0.6, 2), 2, dimnames = list(NULL, c("size", "timing")))
#' effect <- loci_effects_for_G(G0, n_loci = 20)
#' # the covariance of the breeding values in the founders is G0
#' 2 * 0.5 * (1 - 0.5) * crossprod(effect)
#' colSums(effect)
#' # as the `effect` of the loci of a simulation of individuals with two traits
#' evolution <- evolution_control(
#'   env_var = diag(2),
#'   loci = list(n = 20, effect = effect, mutation = 1e-4, frequency = 0.5))
#' ls <- landscape_implicit(4)
#' sp <- data.frame(optimum = 0, sigma = 5, r_max = 5, row.names = "sp1")
#' set.seed(1)
#' sim <- simulate_individuals(
#'   ls, list(size = sp, timing = sp), matrix(200, 4, 1, dimnames = list(NULL, "sp1")),
#'   env = data.frame(size = rep(0, 4), timing = rep(0, 4)), n_steps = 1, record_steps = 1,
#'   evolution = evolution,
#'   control = individual_control(selection = "fecundity", microsites = 200,
#'                                snapshots = TRUE))
#' ind <- sim$individuals[[1]]
#' cov(ind[ind$site == ind$site[1], c("breeding_value_size", "breeding_value_timing")])
#' @export
loci_effects_for_G <- function(G0, n_loci, frequency = 0.5) {
  check_number(frequency, "frequency", lower = 0, upper = 1, open = TRUE)
  one <- !is.matrix(G0) || length(G0) == 1
  if (one) {
    G0 <- as.vector(G0)
    check_number(G0, "G0", lower = 0, open = c(TRUE, FALSE))
    G0 <- matrix(G0, 1, 1)
  }
  q <- ncol(G0)
  if (!is.numeric(G0) || nrow(G0) != q || q < 1 || !all(is.finite(G0)) ||
      !isSymmetric(unname(G0))) {
    stop("`G0` must be a symmetric positive definite matrix of traits x traits, or one ",
         "number greater than 0 for one trait", call. = FALSE)
  }
  check_count(n_loci, "n_loci")
  if (n_loci <= q) {
    stop("`n_loci` (", n_loci, ") must be greater than the number of traits (", q, ")",
         call. = FALSE)
  }
  # the Cholesky factor exists only for a positive definite matrix; with pivoting it also
  # tells a matrix that is singular to rounding, which the plain factor can let through
  r <- tryCatch(chol(unname(G0)), error = function(e) NULL)
  full <- !is.null(r) && attr(suppressWarnings(chol(unname(G0), pivot = TRUE)), "rank") == q
  if (!full) {
    stop("`G0` must be positive definite: every eigenvalue greater than 0", call. = FALSE)
  }
  # one trait: `loci` takes one effect, the same at every locus, so that
  # 2 n p (1 - p) e^2 = G0
  if (one) return(sqrt(G0[1, 1] / (2 * frequency * (1 - frequency) * n_loci)))
  # orthonormal columns orthogonal to the vector of ones: the cosines of the discrete cosine
  # transform, without its constant column
  basis <- sqrt(2 / n_loci) * cos(pi * outer(seq_len(n_loci) - 0.5, seq_len(q)) / n_loci)
  effect <- basis %*% r / sqrt(2 * frequency * (1 - frequency))
  colnames(effect) <- colnames(G0)
  effect
}
