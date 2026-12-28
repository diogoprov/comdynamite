# The niche, the environment through time, the plasticity and the several traits of
# simulate_individuals(). With one trait, the breeding values and phenotypes of the individuals
# are vectors, as they were before these settings existed, so that the defaults give the same
# run for a seed; with a niche of several axes they are matrices of individuals x traits. The
# two life cycles reach both through the functions of `individuals_kit()`.

#' the niche of simulate_individuals(): the traits of the first axis (checked), the list of
#' traits of a niche of several axes (`several`; one data frame per axis, with the species in
#' the same order), the names of the axes and the environment of the sites as a function of
#' the step, `env_at()`: one value per site or, with several axes, a matrix of sites x axes
#' without names. `dynamic` says whether the environment was given through time (`env_time`)
#' @noRd
individuals_niche <- function(landscape, traits, env, env_time, n_steps, several) {
  m <- length(landscape$env)
  env_time <- env_time_by_site(env_time, paste0("site", seq_len(m)))
  if (!several && is.null(env)) {
    traits <- individuals_traits(traits)
    site_env <- landscape$env
    if (!is.null(env_time)) check_env_time_matrix(env_time, m, n_steps)
    env_at <- if (is.null(env_time)) function(step) site_env else {
      function(step) unname(as.numeric(env_time[, step]))
    }
    return(list(traits = traits, several = FALSE, q = 1L, env_frame = NULL, env_at = env_at,
                dynamic = !is.null(env_time)))
  }
  ax <- mc_niche_axes(traits, env, landscape, env_time, n_steps, several,
                      fn = "simulate_individuals")
  env <- ax$env
  rownames(env) <- paste0("site", seq_len(m))
  if (!all(vapply(env, is.numeric, logical(1))) || anyNA(env)) {
    stop("`env` must hold numbers, without NA", call. = FALSE)
  }
  env_time <- ax$env_time
  if (!several) {
    traits <- individuals_traits(traits)
    site_env <- env[[1]]
    env_at <- if (is.null(env_time)) function(step) site_env else {
      function(step) env_time[[1]][, step]
    }
    return(list(traits = traits, several = FALSE, q = 1L, env_frame = env, env_at = env_at,
                dynamic = !is.null(env_time)))
  }
  niche_cor <- attr(ax$trait_list, "niche_cor")
  species <- rownames(ax$trait_list[[1]])
  trait_list <- mv_state_traits(list(traits = stats::setNames(ax$trait_list, names(env))),
                                length(species), species)
  trait_list <- stats::setNames(lapply(trait_list, individuals_traits), names(env))
  if (!all(vapply(trait_list, function(t) identical(rownames(t), species), logical(1)))) {
    stop("the `traits` of every axis must name the same species", call. = FALSE)
  }
  attr(trait_list, "niche_cor") <- niche_cor
  site_env <- unname(as.matrix(env))
  env_at <- if (is.null(env_time)) function(step) site_env else {
    function(step) vapply(env_time, function(x) x[, step], numeric(m))
  }
  list(traits = trait_list[[1]], several = TRUE, q = length(trait_list), axes = names(env),
       trait_list = trait_list, niche_cor = niche_cor, env_frame = env, env_at = env_at,
       dynamic = !is.null(env_time))
}

#' what the life cycles of simulate_individuals() need to handle the traits of the individuals
#' without knowing their number, added to the genetic settings `gen`: `take()` and `put()` read
#' and write the rows of the individuals, `blank()` gives the traits of `n` individuals at
#' zero, `dev()` draws environmental deviations, `fit()` is the Gaussian fitness of the
#' phenotypes `z` in the environments `e`, `plastic()` the plastic part in the environments
#' `e` and `microsite()` the deviations of the microsites; `sp` is the species of each
#' individual. With one trait, the expressions are those of the engine before several traits.
#' `dev()` takes the factor of each individual on the standard deviation (`env_var_scale`),
#' and `fit()` the factors of the sites on the width (`omega_scale`: one per site or, with
#' several traits, sites x traits) and the site `patch` of each individual; both are NULL
#' without those settings, and the expressions are then the ones before they existed
#' @noRd
individuals_kit <- function(gen, traits, niche, control) {
  gen$mv <- FALSE
  gen$q <- 1L
  gen$ref <- mean(niche$env_at(1))
  gen$plastic_on <- any(gen$b != 0)
  gen$labile <- gen$plastic_on && control$plasticity == "labile"
  gen$natal <- gen$plastic_on && identical(control$plasticity, "natal")
  gen$optimum <- traits$optimum
  gen$r_max <- traits$r_max
  sigma <- traits$sigma
  two_omega2 <- 2 * sigma^2
  b <- gen$b
  ref <- gen$ref
  sd_e <- gen$sd_e
  gen$take <- function(x, i) x[i]
  gen$put <- function(x, i, v) {
    x[i] <- v
    x
  }
  gen$blank <- function(n) numeric(n)
  # the factor multiplies the standard deviation: the same number of draws, in the same
  # order, as without it
  gen$dev <- function(sp, scale = NULL) {
    if (is.null(scale)) return(stats::rnorm(length(sp), 0, sd_e[sp]))
    stats::rnorm(length(sp), 0, sd_e[sp] * scale)
  }
  # the width of the site is the product sigma x factor, squared as `two_omega2` is, so that
  # a constant factor s gives the numbers of sigma * s in `traits` to the last bit
  gen$fit <- function(z, e, sp, scale = NULL, patch = NULL) {
    if (is.null(scale)) return(exp(-(z - e)^2 / two_omega2[sp]))
    exp(-(z - e)^2 / (2 * (sigma[sp] * scale[patch])^2))
  }
  gen$plastic <- function(e, sp) b[sp] * (e - ref)
  gen$microsite <- function(n, sd) stats::rnorm(n, 0, sd)
  gen
}

#' the genetic settings of simulate_individuals() with a niche of several axes, one trait per
#' axis: the covariance matrices of each species and their roots, the plasticity (species x
#' traits), the selection on the axes with a finite breadth, the loci with effects on several
#' traits, and the functions of individuals_kit() for matrices of individuals x traits
#' @noRd
individuals_genetics_mv <- function(evolution, control, niche) {
  trait_list <- niche$trait_list
  species <- rownames(trait_list[[1]])
  k <- length(species)
  q <- niche$q
  if (!is.null(evolution$mutation_var)) {
    stop("`mutation_var` is not yet available with several traits", call. = FALSE)
  }
  column <- function(name) {
    matrix(vapply(trait_list, function(t) t[[name]], numeric(k)), k, q)
  }
  optimum <- column("optimum")
  sigma <- column("sigma")
  r_axis <- column("r_max")
  r_max <- Reduce(`*`, lapply(trait_list, function(t) t$r_max))
  G <- evolution_matrices(evolution$genetic_var, q, species, "genetic_var")
  E <- evolution_matrices(evolution$env_var, q, species, "env_var")
  b <- mv_state_plasticity(evolution$plasticity, species, k, q, niche$axes)
  # selection on the individuals: the Gaussian of the niche alone, since the variance of the
  # phenotypes is in the individuals; Omega is diagonal or, with niche_correlation(), D R D
  cor <- niche_cor_species(niche$niche_cor, species, q)
  correlated <- vapply(cor, function(m) any(m[row(m) != col(m)] != 0), logical(1))
  none <- rep(list(matrix(0, q, q)), k)
  sel <- lapply(seq_len(k), function(j) {
    mv_state_selection(j, sigma, none, none, cor, correlated, r_max, r_axis)
  })
  loci <- evolution$loci
  gen <- list(settings = evolution, inheritance = control$inheritance, loci = loci,
              n_loci = if (is.null(loci)) 0L else as.integer(loci$n), mv = TRUE, q = q,
              axes = niche$axes, b = b, ref = colMeans(niche$env_at(1)),
              plastic_on = any(b != 0), optimum = optimum, r_max = r_max,
              G = stats::setNames(G, species), E = stats::setNames(E, species))
  gen$labile <- gen$plastic_on && control$plasticity == "labile"
  gen$natal <- gen$plastic_on && identical(control$plasticity, "natal")
  if (!is.null(loci)) gen <- individuals_loci_mv(gen, loci, species)
  root_g <- lapply(G, evolution_root)
  root_e <- lapply(E, evolution_root)
  gen$root_g <- root_g
  gen$root_seg <- lapply(root_g, function(l) l / sqrt(2))
  gen$fixed_g <- vapply(G, function(g) all(g == 0), logical(1))
  fixed_e <- vapply(E, function(e) all(e == 0), logical(1))
  ref <- gen$ref
  gen$take <- function(x, i) x[i, , drop = FALSE]
  gen$put <- function(x, i, v) {
    x[i, ] <- v
    x
  }
  gen$blank <- function(n) matrix(0, n, q)
  # the factor of an individual multiplies its whole deviation (E_j = s_j^2 E), after the
  # draws, which are those of the run without it
  gen$dev <- function(sp, scale = NULL) {
    if (is.null(scale)) return(individuals_mvn(sp, root_e, fixed_e, q))
    individuals_mvn(sp, root_e, fixed_e, q) * scale
  }
  # with `omega_scale`, the sites with the same factors on every axis form a group, and the
  # selection of a species in a group is computed, as `sel` is, from sigma x factor: a
  # constant factor s then gives the numbers of sigma * s in `traits` to the last bit. The
  # groups and their matrices are kept while the factors of the sites do not change
  scaled <- new.env(parent = emptyenv())
  scaled$scale <- NULL
  scaled_selection <- function(scale, j, g) {
    key <- paste(j, g)
    if (is.null(scaled$sel[[key]])) {
      wide <- sigma
      wide[j, ] <- sigma[j, ] * scale[match(g, scaled$group), ]
      scaled$sel[[key]] <- mv_state_selection(j, wide, none, none, cor, correlated, r_max,
                                              r_axis)
    }
    scaled$sel[[key]]
  }
  gen$fit <- function(z, e, sp, scale = NULL, patch = NULL) {
    w <- rep(1, length(sp))
    if (is.null(scale)) {
      for (j in unique(sp)) {
        s <- sel[[j]]
        if (length(s$s)) {
          i <- which(sp == j)
          d <- z[i, s$s, drop = FALSE] - e[i, s$s, drop = FALSE]
          w[i] <- exp(-0.5 * rowSums((d %*% s$A) * d))
        }
      }
      return(w)
    }
    if (!identical(scale, scaled$scale)) {
      scaled$scale <- scale
      scaled$group <- individuals_row_groups(scale)
      scaled$sel <- list()
    }
    site_group <- scaled$group[patch]
    for (j in unique(sp)) {
      if (length(sel[[j]]$s)) {
        of_j <- which(sp == j)
        for (g in unique(site_group[of_j])) {
          s <- scaled_selection(scale, j, g)
          i <- of_j[site_group[of_j] == g]
          d <- z[i, s$s, drop = FALSE] - e[i, s$s, drop = FALSE]
          w[i] <- exp(-0.5 * rowSums((d %*% s$A) * d))
        }
      }
    }
    w
  }
  gen$plastic <- function(e, sp) b[sp, , drop = FALSE] * sweep(e, 2, ref, "-")
  gen$microsite <- function(n, sd) matrix(stats::rnorm(n * q, 0, sd), n, q)
  gen
}

#' the group of each row of the matrix `x`: rows with the same values in every column share a
#' number, that of the first of them in the order in which the groups appear
#' @noRd
individuals_row_groups <- function(x) {
  # the values of each column as integers, so that pasting them compares the numbers exactly
  ids <- lapply(seq_len(ncol(x)), function(a) match(x[, a], unique(x[, a])))
  key <- do.call(paste, ids)
  match(key, unique(key))
}

#' the factors of `omega_scale` of simulate_individuals() (NULL for none), checked: a matrix
#' of sites x steps, or one per axis of the niche as a list named with the axes or an array
#' of sites x steps x axes. Returns NULL or a list with `at()`, the factors of a step (one
#' per site or, with several axes, a matrix of sites x axes), `dynamic` (do they change over
#' the steps of the run?) and the `value` given. `name` is the argument and `check` the
#' function that checks each matrix: `canalization` is read in the same way
#' @noRd
individuals_omega_scale <- function(omega_scale, niche, m, n_steps, name = "omega_scale",
                                    check = individuals_scale_matrix) {
  if (is.null(omega_scale)) return(NULL)
  q <- niche$q
  value <- omega_scale
  if (is.array(omega_scale) && length(dim(omega_scale)) == 3) {
    named <- dimnames(omega_scale)[[3]]
    omega_scale <- stats::setNames(lapply(seq_len(dim(omega_scale)[3]), function(a) {
      matrix(omega_scale[, , a], dim(omega_scale)[1])
    }), named)
  }
  if (is.matrix(omega_scale)) {
    x <- check(omega_scale, name, m, n_steps)
    dynamic <- individuals_scale_dynamic(x, n_steps)
    # one matrix with several axes: the same factor on every axis
    at <- if (niche$several) function(step) matrix(x[, step], m, q) else {
      function(step) x[, step]
    }
    return(list(at = at, dynamic = dynamic, value = value))
  }
  if (!is.list(omega_scale) || is.data.frame(omega_scale) || length(omega_scale) != q) {
    stop("`", name, "` must be `NULL`, a matrix of sites x steps or one such matrix per ",
         "axis of the niche (", q, "), as a list named with the axes or an array of sites x ",
         "steps x axes", call. = FALSE)
  }
  if (niche$several && (!is.null(names(omega_scale)) || is.list(value))) {
    # a list is matched to the axes by its names; an array without names follows their order
    if (is.null(names(omega_scale)) || !setequal(names(omega_scale), niche$axes)) {
      stop("the matrices of `", name, "` must be named with the axes of the niche: ",
           toString(niche$axes), call. = FALSE)
    }
    omega_scale <- omega_scale[niche$axes]
  }
  x <- lapply(seq_len(q), function(a) {
    check(omega_scale[[a]], name, m, n_steps)
  })
  dynamic <- any(vapply(x, individuals_scale_dynamic, logical(1), n_steps = n_steps))
  at <- if (niche$several) {
    function(step) matrix(vapply(x, function(f) f[, step], numeric(m)), m, q)
  } else {
    function(step) x[[1]][, step]
  }
  list(at = at, dynamic = dynamic, value = value)
}

#' the matrix `x` of factors of the setting `name` of simulate_individuals(), without names:
#' stops unless it is a numeric matrix of sites x steps of finite numbers greater than 0
#' @noRd
individuals_scale_matrix <- function(x, name, m, n_steps) {
  if (is.matrix(x)) x <- by_reference(x, paste0("site", seq_len(m)), name, "sites")
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) != m || ncol(x) < n_steps) {
    stop("`", name, "` needs numeric matrices with one row per site (", m, ") and at least ",
         "`n_steps` (", n_steps, ") columns", call. = FALSE)
  }
  if (anyNA(x) || !all(is.finite(x)) || any(x <= 0)) {
    stop("`", name, "` must hold finite factors greater than 0, without NA", call. = FALSE)
  }
  unname(x)
}

#' the matrix `x` of `canalization` of simulate_individuals(), without names: stops unless
#' it is a numeric matrix of sites x steps of finite numbers from 0 and less than 1
#' @noRd
individuals_canalization_matrix <- function(x, name, m, n_steps) {
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) != m || ncol(x) < n_steps) {
    stop("`", name, "` needs numeric matrices with one row per site (", m, ") and at least ",
         "`n_steps` (", n_steps, ") columns", call. = FALSE)
  }
  if (anyNA(x) || !all(is.finite(x)) || any(x < 0 | x >= 1)) {
    stop("`", name, "` must hold finite numbers from 0 and less than 1, without NA",
         call. = FALSE)
  }
  unname(x)
}

#' the canalization of simulate_individuals() (`canalization`; NULL for none), read as
#' `omega_scale` is: `at()` gives kappa of a step, one per site or, with several axes, a
#' matrix of sites x axes
#' @noRd
individuals_canalization <- function(canalization, niche, m, n_steps) {
  individuals_omega_scale(canalization, niche, m, n_steps, name = "canalization",
                          check = individuals_canalization_matrix)
}

#' do the factors of the matrix `x` (sites x steps) change over the `n_steps` of the run?
#' @noRd
individuals_scale_dynamic <- function(x, n_steps) {
  any(x[, seq_len(n_steps), drop = FALSE] != x[, 1])
}

#' the factors of `env_var_scale` of simulate_individuals() (NULL for none), checked: a
#' matrix of sites x steps. Returns NULL or a list with `at()`, the factor of each site at a
#' step, and the `value` given
#' @noRd
individuals_env_var_scale <- function(env_var_scale, m, n_steps) {
  if (is.null(env_var_scale)) return(NULL)
  x <- individuals_scale_matrix(env_var_scale, "env_var_scale", m, n_steps)
  list(at = function(step) x[, step], value = env_var_scale)
}

#' the microsites of simulate_individuals() from `microsites` of individual_control(): one
#' number, one per site or a matrix of sites x steps. Returns a list with `at()`, the
#' microsites of each site at a step, `max`, the most that each site has over the run,
#' `dynamic` (do they change over the steps?) and `uniform` (was one number given?). `name`
#' is the setting and `whole` whether its values are whole numbers: `capacity` is read in
#' the same way, as numbers
#' @noRd
individuals_microsites <- function(microsites, m, n_steps, name = "microsites",
                                   whole = TRUE) {
  as_values <- if (whole) as.integer else as.numeric
  microsites <- by_reference(microsites, paste0("site", seq_len(m)), name, "sites")
  if (is.matrix(microsites)) {
    if (nrow(microsites) != m || ncol(microsites) < n_steps) {
      stop("a matrix of `", name, "` needs one row per site (", m, ") and at least ",
           "`n_steps` (", n_steps, ") columns", call. = FALSE)
    }
    x <- matrix(as_values(microsites), m)[, seq_len(n_steps), drop = FALSE]
    return(list(at = function(step) x[, step], max = apply(x, 1, max),
                dynamic = any(x != x[, 1]), uniform = FALSE))
  }
  if (!length(microsites) %in% c(1L, m)) {
    stop("`", name, "` needs one value, one per site (", m, ") or a matrix of sites x steps",
         call. = FALSE)
  }
  x <- rep_len(as_values(microsites), m)
  list(at = function(step) x, max = x, dynamic = FALSE, uniform = length(microsites) == 1L)
}

#' the `capacity` of simulate_individuals() from `capacity` of individual_control(), read as
#' `microsites` is: `at()` gives the capacity of each site at a step
#' @noRd
individuals_capacity <- function(capacity, m, n_steps) {
  individuals_microsites(capacity, m, n_steps, name = "capacity", whole = FALSE)
}

#' on survival, the change of the microsites of the sites from `cap` to `cap_new` at the
#' start of a step: where a site has more residents than its new microsites, the excess is
#' removed at random, whatever their phenotype; then the microsites that close are drawn
#' among the empty ones of the site and those that open among its closed ones. `sp` is the
#' species in each slot (0 for none), `active` whether the slot is a microsite now. Returns
#' the new `sp` and `active` and the number `removed`
#' @noRd
individuals_resize <- function(sp, active, slot_patch, cap, cap_new, m) {
  # the first n_take[site] of the `slots` of each site, in a random order
  pick <- function(slots, n_take) {
    slots <- slots[n_take[slot_patch[slots]] > 0L]
    slots <- slots[order(slot_patch[slots] + stats::runif(length(slots)))]
    n_site <- tabulate(slot_patch[slots], m)
    at <- n_site > 0L
    slots[sequence(n_site[at]) <= rep.int(n_take[at], n_site[at])]
  }
  occ <- which(sp > 0L)
  out <- pick(occ, pmax(tabulate(slot_patch[occ], m) - cap_new, 0L))
  sp[out] <- 0L
  change <- cap_new - cap
  active[pick(which(active & sp == 0L), pmax(-change, 0L))] <- FALSE
  active[pick(which(!active), pmax(change, 0L))] <- TRUE
  list(sp = sp, active = active, removed = length(out))
}

#' deviations (individuals x traits) drawn from the multivariate normal of the species `sp` of
#' each individual, whose covariance matrix has the root `roots[[species]]`; a species whose
#' matrix is zero (`fixed`) draws no random numbers
#' @noRd
individuals_mvn <- function(sp, roots, fixed, q) {
  out <- matrix(0, length(sp), q)
  for (j in unique(sp)) {
    if (!fixed[j]) {
      i <- which(sp == j)
      out[i, ] <- matrix(stats::rnorm(length(i) * q), length(i)) %*% t(roots[[j]])
    }
  }
  out
}

#' loci with effects on several traits (`effect` of `loci` as a matrix of loci x traits) in
#' the genetic settings `gen`: the frequencies of the founders (species x loci), the origin of
#' each species (species x traits), such that the expected breeding values of its founders
#' are its optima, and the genetic covariance matrix that those frequencies give
#' @noRd
individuals_loci_mv <- function(gen, loci, species) {
  k <- length(species)
  effect <- loci$effect
  if (!is.matrix(effect) || ncol(effect) != gen$q) {
    stop("with several traits, `effect` of `loci` must be a matrix of loci x traits (",
         loci$n, " x ", gen$q, ")", call. = FALSE)
  }
  if (is.null(loci$frequency)) {
    stop("with several traits, `loci` needs `frequency`: the allele frequencies of the ",
         "founders", call. = FALSE)
  }
  gen$start <- loci_frequency(loci, k, species)
  gen$mu <- loci_mutation(loci, k, species)
  gen$effect <- unname(effect)
  gen$origin <- gen$optimum - 2 * gen$start %*% gen$effect
  # G = 2 sum_l p_l (1 - p_l) e_l e_l', under Hardy-Weinberg and linkage equilibrium
  gen$G <- stats::setNames(lapply(seq_len(k), function(j) {
    loci_covariance(gen$start[j, ], gen$effect)
  }), species)
  gen
}

#' the genetic covariance matrix (traits x traits) of a population with the frequencies `p` of
#' allele 1 at loci with the effects `effect` (loci x traits): 2 sum_l p_l (1 - p_l) e_l e_l'
#' @noRd
loci_covariance <- function(p, effect) {
  2 * crossprod(effect * sqrt(p * (1 - p)))
}

#' the breeding values of the genotypes `geno` (one row per individual, the two copies of each
#' locus in the two halves of the columns) of individuals of the species `sp`: the origin plus
#' the effect of each copy of allele 1; a matrix of individuals x traits with several traits
#' @noRd
individuals_loci_value <- function(gen, geno, sp) {
  if (!gen$mv) return(gen$loci$origin + gen$loci$effect * rowSums(geno))
  n_loci <- gen$n_loci
  copies <- geno[, seq_len(n_loci), drop = FALSE] + geno[, n_loci + seq_len(n_loci), drop = FALSE]
  gen$origin[sp, , drop = FALSE] + copies %*% gen$effect
}

#' the breeding values (individuals x traits) of the founders `sp` and of offspring with
#' several traits under the infinitesimal model: the optima of the species plus a deviation
#' from N(0, G), and the midparent plus a segregation deviation from N(0, G / 2) (the breeding
#' values of the mother with clonal inheritance)
#' @noRd
individuals_founders_mv <- function(gen, sp) {
  gen$optimum[sp, , drop = FALSE] + individuals_mvn(sp, gen$root_g, gen$fixed_g, gen$q)
}

#' the breeding values of offspring with several traits (see individuals_founders_mv())
#' @noRd
individuals_offspring_mv <- function(gen, a, mother, father, sp) {
  if (gen$inheritance == "clonal") return(a[mother, , drop = FALSE])
  (a[mother, , drop = FALSE] + a[father, , drop = FALSE]) / 2 +
    individuals_mvn(sp, gen$root_seg, gen$fixed_g, gen$q)
}

#' counts, means and variances (n - 1) of the breeding values `a` (individuals x traits), mean
#' phenotypes `z` and mean plastic parts `pl` of each population, as arrays of sites x species
#' x traits, from the site (`patch`) and species (`sp`) of each individual; with `covariance`,
#' also the covariance matrices of the breeding values (sites x species x traits x traits)
#' @noRd
individuals_populations_mv <- function(st, patch, sp, a, z = NULL, pl = NULL,
                                       covariance = FALSE) {
  q <- st$gen$q
  mk <- st$m * st$k
  g <- (sp - 1L) * st$m + patch
  n <- tabulate(g, mk)
  at <- which(n > 0L)
  # sums by population, in the order of the populations present
  sums <- function(x) rowsum(x, g)
  shape <- function(v, ...) {
    array(v, c(st$m, st$k, ...), dimnames = c(st$labels, rep(list(st$gen$axes), length(c(...)))))
  }
  mean_of <- function(x) {
    out <- matrix(NA_real_, mk, q)
    out[at, ] <- sums(x) / n[at]
    out
  }
  mean <- mean_of(a)
  # (co)variances with n - 1 in the denominator, NA with fewer than two individuals
  spread <- function(i, j) {
    out <- rep(NA_real_, mk)
    out[at] <- (sums(a[, i, drop = FALSE] * a[, j, drop = FALSE]) -
                  n[at] * mean[at, i] * mean[at, j]) / (n[at] - 1)
    out[n < 2L] <- NA_real_
    out
  }
  var <- vapply(seq_len(q), function(i) pmax(spread(i, i), 0), numeric(mk))
  out <- list(n = matrix(n, st$m, st$k, dimnames = st$labels), mean = shape(mean, q),
              var = shape(var, q), phenotype = if (!is.null(z)) shape(mean_of(z), q),
              plastic = if (!is.null(pl)) shape(mean_of(pl), q))
  if (covariance) {
    cov <- array(NA_real_, c(mk, q, q))
    for (i in seq_len(q)) for (j in seq_len(i)) cov[, i, j] <- cov[, j, i] <- spread(i, j)
    out$covariance <- shape(cov, q, q)
  }
  out
}

#' the snapshot of the individuals of a recorded step with several traits: one row per
#' individual, with one column per trait for the breeding value, the plastic part (with
#' plasticity), the phenotype and the environment of its microsite
#' @noRd
individuals_snapshot_mv <- function(st, id, patch, sp, a, z, env, pl) {
  snap <- data.frame(id = id, site = st$sites[patch], species = st$species[sp],
                     stringsAsFactors = FALSE)
  parts <- list(breeding_value = a, plastic = pl, phenotype = z, microsite_env = env)
  for (part in names(parts)) {
    if (!is.null(parts[[part]])) {
      for (i in seq_len(st$gen$q)) {
        snap[[paste0(part, "_", st$gen$axes[i])]] <- parts[[part]][, i]
      }
    }
  }
  snap
}

#' the `evolution` of the output of simulate_individuals() with several traits, as that of
#' simulate_metacommunity(): arrays of sites x species x traits for the means of the
#' populations at the last step, their history, the environment on every axis and the
#' covariance matrices of the species
#' @noRd
individuals_evolution_mv <- function(st, run) {
  rec <- run$rec
  gen <- st$gen
  recorded <- length(st$record_steps) > 0
  pop <- individuals_populations_mv(st, run$patch, run$sp, run$a, run$z, run$pl,
                                    covariance = TRUE)
  storage.mode(pop$n) <- "integer"
  e_end <- st$env_at(st$n_steps)
  evolution <- list(
    genetic = pop$mean,
    plastic = if (gen$plastic_on) pop$plastic else pop$mean * 0,
    phenotype = pop$phenotype,
    history = if (recorded) rec$mean,
    environment = matrix(e_end, st$m, dimnames = list(st$sites, gen$axes)),
    environment_history = if (recorded) {
      array(vapply(st$record_steps, function(s) as.vector(st$env_at(s)),
                   numeric(st$m * gen$q)),
            c(st$m, gen$q, length(st$record_steps)),
            dimnames = list(st$sites, gen$axes, st$step_names))
    },
    since_change = since_change(st$env_at, st$n_steps, st$record_steps, st$sites),
    reference = stats::setNames(gen$ref, gen$axes),
    genetic_var = gen$G,
    env_var = gen$E,
    plasticity = matrix(gen$b, st$k, dimnames = list(st$species, gen$axes)),
    genetic_variance = pop$var,
    variance_history = if (recorded) rec$var,
    genetic_covariance = pop$covariance,
    settings = structure(unclass(gen$settings)[setdiff(names(gen$settings),
                                                        c("env", "traits"))],
                         class = "mc_evolution")
  )
  # the mean plastic part of each population, which with plasticity during development is not
  # the response to the environment of the step
  if (gen$plastic_on) evolution["plastic_history"] <- list(if (recorded) rec$plastic)
  evolution <- c(evolution, individuals_canalized_fields(st, run))
  if (gen$n_loci > 0L) {
    evolution$allele_frequency <- individuals_frequencies(st, run$patch, run$sp, run$geno)
  }
  list(evolution = evolution, abundance = pop$n)
}

#' the part of the phenotype that canalization adds to the breeding value and the plastic
#' part, by population (sites x species, or sites x species x traits; NA where absent), from
#' the site (`patch`), species (`sp`), breeding value (`a`) and plastic part (`pl`, or NULL)
#' of each individual and the share `ck` = 1 - kappa and shift `cs` = kappa x target of its
#' site and step of development. The canalized phenotype without the environmental deviation
#' is ck (a + pl) + cs, so that `offset` is the mean of (ck - 1) (a + pl) + cs, non-heritable
#' as the plastic part is, and `keep2` the mean of ck^2, the factor by which the variance
#' expressed around the mean shrinks. Zero and one, to the last bit, with kappa = 0
#' @noRd
individuals_canalized <- function(st, patch, sp, a, pl, ck, cs) {
  mv <- st$gen$mv
  q <- if (mv) st$gen$q else 1L
  mk <- st$m * st$k
  g <- (sp - 1L) * st$m + patch
  n <- tabulate(g, mk)
  at <- which(n > 0L)
  u <- if (is.null(pl)) a else a + pl
  mean_of <- function(x) {
    out <- matrix(NA_real_, mk, q)
    if (length(at)) out[at, ] <- rowsum(x, g) / n[at]
    out
  }
  shape <- function(v) {
    if (!mv) return(matrix(v, st$m, st$k, dimnames = st$labels))
    array(v, c(st$m, st$k, q), dimnames = c(st$labels, list(st$gen$axes)))
  }
  list(offset = shape(mean_of((ck - 1) * u + cs)), keep2 = shape(mean_of(ck^2)))
}

#' the elements that a run of simulate_individuals() with `canalization` adds to its
#' `evolution` (none without it, so that such a run keeps the elements it had): the mean
#' canalization offset of each population and the mean of (1 - kappa)^2, at the last step
#' and at the recorded steps (see individuals_canalized())
#' @noRd
individuals_canalized_fields <- function(st, run) {
  if (is.null(st$canal)) return(NULL)
  recorded <- length(st$record_steps) > 0
  end <- individuals_canalized(st, run$patch, run$sp, run$a, run$pl, run$ck, run$cs)
  list(canalized = end$offset, canalized_history = if (recorded) run$rec$canalized,
       canalized_keep2 = end$keep2,
       canalized_keep2_history = if (recorded) run$rec$keep2)
}

#' does the evolutionary state `ev` carry the canalization offset of each population
#' (`canalized`, from simulate_individuals() with `canalization`)?
#' @noRd
canalized_recorded <- function(ev) "canalized" %in% names(ev)

#' the element `name` of the evolutionary state `ev` at the recorded step `label`, from its
#' history `<name>_history` (sites x species x steps, or with several traits sites x species
#' x traits x steps), as the matrix or array of one step
#' @noRd
canalized_at <- function(ev, name, label) {
  h <- ev[[paste0(name, "_history")]]
  if (length(dim(h)) == 3) {
    return(matrix(h[, , label], dim(h)[1], dimnames = dimnames(h)[1:2]))
  }
  p <- h[, , , label, drop = FALSE]
  array(p, dim(p)[1:3], dimnames(p)[1:3])
}

#' does the evolutionary state `ev` of a simulation carry the mean plastic part of each
#' population (`plastic` and `plastic_history`, from simulate_individuals() with plasticity)?
#' It is then read, instead of the response of the reaction norm to the environment of the
#' step, which is not the plastic part of individuals whose plasticity acted during
#' development or in the environment of their microsite
#' @noRd
plastic_recorded <- function(ev) "plastic_history" %in% names(ev)

#' the mean plastic part of each population at the recorded step `label` of the evolutionary
#' state `ev` (see plastic_recorded()), as the matrix or array of one step
#' @noRd
plastic_at <- function(ev, label) {
  if (length(dim(ev$plastic_history)) == 3) {
    p <- ev$plastic_history[, , label]
    return(matrix(p, dim(ev$plastic_history)[1], dimnames = dimnames(ev$plastic_history)[1:2]))
  }
  p <- ev$plastic_history[, , , label, drop = FALSE]
  array(p, dim(p)[1:3], dimnames(p)[1:3])
}
