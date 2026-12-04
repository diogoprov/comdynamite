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
#' individual. With one trait, the expressions are those of the engine before several traits
#' @noRd
individuals_kit <- function(gen, traits, niche, control) {
  gen$mv <- FALSE
  gen$q <- 1L
  gen$ref <- mean(niche$env_at(1))
  gen$plastic_on <- any(gen$b != 0)
  gen$labile <- gen$plastic_on && control$plasticity == "labile"
  gen$optimum <- traits$optimum
  gen$r_max <- traits$r_max
  two_omega2 <- 2 * traits$sigma^2
  b <- gen$b
  ref <- gen$ref
  sd_e <- gen$sd_e
  gen$take <- function(x, i) x[i]
  gen$put <- function(x, i, v) {
    x[i] <- v
    x
  }
  gen$blank <- function(n) numeric(n)
  gen$dev <- function(sp) stats::rnorm(length(sp), 0, sd_e[sp])
  gen$fit <- function(z, e, sp) exp(-(z - e)^2 / two_omega2[sp])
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
  b <- mv_state_plasticity(evolution$plasticity, species, k, q)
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
  gen$dev <- function(sp) individuals_mvn(sp, root_e, fixed_e, q)
  gen$fit <- function(z, e, sp) {
    w <- rep(1, length(sp))
    for (j in unique(sp)) {
      s <- sel[[j]]
      if (length(s$s)) {
        i <- which(sp == j)
        d <- z[i, s$s, drop = FALSE] - e[i, s$s, drop = FALSE]
        w[i] <- exp(-0.5 * rowSums((d %*% s$A) * d))
      }
    }
    w
  }
  gen$plastic <- function(e, sp) b[sp, , drop = FALSE] * sweep(e, 2, ref, "-")
  gen$microsite <- function(n, sd) matrix(stats::rnorm(n * q, 0, sd), n, q)
  gen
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
  gen$start <- loci_frequency(loci, k)
  gen$mu <- loci_mutation(loci, k)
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
  if (gen$n_loci > 0L) {
    evolution$allele_frequency <- individuals_frequencies(st, run$patch, run$sp, run$geno)
  }
  list(evolution = evolution, abundance = pop$n)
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
