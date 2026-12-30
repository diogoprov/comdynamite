# Engine of the two extensions of question 10: trait-dependent competition that also selects
# the traits, and genetic drift with a dynamic genetic variance. It follows
# simulate_metacommunity() with deterministic abundances on the implicit landscape, step by
# step and with the same random draws, and adds what the package does not have:
#   - `omega`, the width of the competition kernel. Competition between two populations of a
#     site is multiplied by exp(-d^2 / (2 (omega^2 + 2 P))), d the difference of their means and
#     P the phenotypic variance: 1 at d = 0, so that competition within a species never changes.
#     With `selects`, the means also follow the gradient of -log(1 + crowding), G times the sum
#     over the species j of the site of alpha_ij n_j a_ij d_ij / (omega^2 + 2 P) / (1 + crowding)
#     (the gradient at the mean of the population, exact for weak curvature);
#   - inert species, which feel competition and exert none: the limit of a rare invader. Their
#     total returns to `size` after every step, so that drift and the loss of genetic variance
#     act on an invader of that size while it stays without effect on the residents;
#   - a constant phenotypic variance when the genetic variance changes (`fixed_p`), as between
#     the heritabilities of question 10: the load does not change with G;
#   - `ne_floor`, the least effective size: with expected abundances, a population of 0.01 is a
#     chance of one individual, not 0.01 individuals, and the mean of one founder has variance G.
# With omega = Inf, fixed_p = FALSE and ne_floor = 0 it is the engine of the package
# (data-raw/q10b_validation.R).

# state: n (abundances), p (genetic means = phenotypes) and g (genetic variances), sites x species
engine <- function(state, traits, alpha, env_time, dispersal, steps, var_p, omega = Inf,
                   selects = FALSE, nu = Inf, vm = NULL, fixed_p = TRUE, ne_floor = 1,
                   size = NULL, record = NULL) {
  n <- state$n
  p <- state$p
  g <- state$g
  m <- nrow(n)
  k <- ncol(n)
  by_row <- function(x) matrix(x, m, k, byrow = TRUE)
  sigma2 <- by_row(traits$sigma^2)
  r_max <- by_row(traits$r_max)
  env_var <- if (fixed_p) NULL else by_row(var_p - g[1, ])
  inert <- if (is.null(size)) integer(0) else which(!is.na(size))
  effect <- setdiff(seq_len(k), inert)
  growth <- matrix(NA_real_, k, length(steps))
  local <- matrix(0, k, length(steps))
  kept <- list()
  w2 <- omega^2 + 2 * var_p
  for (t in seq_along(steps)) {
    e_now <- env_time[, steps[t]]
    pheno <- if (fixed_p) var_p else g + env_var
    width <- sigma2 + pheno
    # competition of each species that has an effect on all the others
    crowding <- gradient <- matrix(0, m, k)
    for (j in effect) {
      add <- n[, j] * rep(alpha[j, ], each = m)
      if (is.finite(omega)) {
        d <- p - p[, j]
        add <- add * exp(-d^2 / (2 * w2))
        if (selects) gradient <- gradient + add * d / w2
      }
      crowding <- crowding + add
    }
    rate <- r_max * sqrt(sigma2 / width) * exp(-(e_now - p)^2 / (2 * width)) / (1 + crowding)
    before <- colSums(n)
    grown <- n * rate
    live <- grown > 0
    # selection by the environment and by competition, then drift (Lande 1976)
    shift <- (g / width) * (e_now - p)
    if (selects) shift <- shift + g * gradient / (1 + crowding)
    p[live] <- p[live] + shift[live]
    if (is.finite(nu)) {
      ne <- pmax(nu * grown, ne_floor)
      drift <- live & g > 0
      p[drift] <- p[drift] + stats::rnorm(sum(drift), 0, sqrt(g[drift] / ne[drift]))
    }
    # genetic variance: selection, drift and mutation (the rule of variance_update())
    if (!is.null(vm)) {
      keep <- if (is.finite(nu)) pmax(1 - 1 / (2 * ne), 0) else 1
      g_new <- pmax(g * keep + by_row(vm) - g^2 / width, 0)
      g[live] <- g_new[live]
    }
    # dispersal to the other sites, at random, and gene flow
    em <- grown * dispersal
    stay <- grown - em
    from_others <- function(x) (by_row(colSums(x)) - x) / (m - 1)
    imm <- from_others(em)
    n <- stay + imm
    here <- n > 0
    p_new <- (stay * p + from_others(em * p)) / n
    p[here] <- p_new[here]
    if (!is.null(vm)) {
      g_new <- (stay * g + from_others(em * g)) / n
      g[here] <- g_new[here]
    }
    after <- colSums(n)
    growth[, t] <- log(after / before)
    local[, t] <- colMeans(rate) - 1
    if (length(inert)) n[, inert] <- n[, inert] * rep(size[inert] / after[inert], each = m)
    if (t %in% record) kept[[as.character(t)]] <- list(n = n, p = p, g = g)
  }
  list(state = list(n = n, p = p, g = g), growth = growth, local = local, kept = kept)
}

# the same in C++ (data-raw/q10b_engine.cpp), for the study
Rcpp::sourceCpp("data-raw/q10b_engine.cpp")
engine_cpp <- function(state, traits, alpha, env_time, dispersal, steps, var_p, omega = Inf,
                       selects = FALSE, nu = Inf, vm = NULL, fixed_p = TRUE, ne_floor = 1,
                       size = NULL, record = NULL) {
  k <- ncol(state$n)
  engine_loop(state$n, state$p, state$g, traits$sigma^2, traits$r_max, alpha, env_time, steps,
              dispersal, var_p, omega, selects && is.finite(omega), nu, !is.null(vm),
              if (is.null(vm)) numeric(k) else vm, fixed_p, ne_floor,
              if (is.null(size)) rep(NA_real_, k) else size,
              if (is.null(record)) integer(0) else as.integer(record))
}
