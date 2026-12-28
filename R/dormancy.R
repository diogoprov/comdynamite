#' Settings for a dormant bank in a metacommunity
#'
#' @description
#' Gives each population of [simulate_metacommunity()] or [mc_dynamics()] a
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
#' With `env_cue = TRUE`, germination also depends on the environment, as when rain,
#' hydroperiod or temperature cue the end of dormancy: the probability that an individual of
#' species \eqn{i} becomes active at site \eqn{x} in step \eqn{t} is
#' \deqn{g_i(x, t) = g_{\min} + (g_i - g_{\min}) f_i(E(x, t)),}{g_i(x, t) = g_min + (g_i - g_min) f_i(E(x, t)),}
#' where \eqn{f_i}{f_i} is the niche response of the species used for growth, scaled to a
#' maximum of 1 (its growth rate divided by `r_max`), \eqn{E(x, t)}{E(x, t)} is the
#' environment of the site in that step (from `env_time` when it changes), and
#' \eqn{g_{\min}}{g_min} is `germination_min`. Species then differ in the steps in which they
#' leave the bank, and a long-lived bank (high `survival`) buffers the years in which they do
#' not, the two ingredients of the storage effect (Chesson 2000) that come from recruitment.
#' With `evolution`, the cue still follows the optimum and the breadth of the species in
#' `traits`, not the genetic mean, the plasticity or the variance of each population, so that
#' germination does not evolve and stops matching growth where populations diverge from the
#' optimum of the species.
#' The cue needs the niche traits, so it works with [simulate_metacommunity()] and not with
#' [mc_dynamics()] called directly, which receives growth rates rather than niches, so that the
#' niche response that scales germination is not defined there; with a food cue as well
#' (`cue_half`), the two factors multiply.
#'
#' The bank does not work with `recruitment = "lottery"`, by design: it takes individuals out
#' of the population at the start of each step, which in the lottery would free the microsites
#' of adults, and the lottery already has a stage that stores recruitment through good and bad
#' steps, the adults that survive (`mortality` below 1). A bank of propagules that compete for
#' microsites would be a different model. With
#' `dispersal_rule = "habitat_selection"`, emigrants compare sites by their expected per capita
#' change including germination and survival in the bank (see `dispersal_rule` in
#' [simulate_metacommunity()]).
#'
#' With `evolution` (see [evolution_control()]), the bank is a genetic memory of the
#' population: it keeps the genotypes of earlier steps, which slows the response to selection
#' (Templeton & Levin 1979; Hairston & De Stasio 1988). The bank of each population carries
#' its own genetic mean of the optimum, \eqn{\bar z_b}{zb}. At the start of each step the
#' active (\eqn{N}, mean \eqn{\bar z}{z}) and dormant (\eqn{D}) individuals pool, with mean
#' \deqn{\bar z_p = \frac{N \bar z + D \bar z_b}{N + D},}{zp = (N z + D zb) / (N + D),}
#' and the individuals that become active and those that stay dormant both take
#' \eqn{\bar z_p}{zp}. Only the active individuals are then selected, drift, mutate and
#' receive gene flow, as without a bank; the dormant ones keep \eqn{\bar z_p}{zp} until the
#' next step. A population that loses its active individuals while its bank persists is
#' founded again by germination with the mean of its bank, not with that of the regional
#' pool.
#'
#' The same rule holds for the rest of the genetic state, with every option of
#' [evolution_control()]. With a genetic variance that changes (`mutation_var`, with or
#' without `variance_selection`), the bank carries its own variance, and the pooled variance
#' is \eqn{(N G + D G_b) / (N + D)}{(N G + D Gb) / (N + D)}; with
#' `variance_selection = "sexual"`, the same for the linkage disequilibrium. With `loci`, the
#' bank carries its own allele frequencies, each locus pools as
#' \eqn{(N p + D p_b) / (N + D)}{(N p + D pb) / (N + D)}, and the mean and the variance of
#' both parts follow from the frequencies. With several traits, the vector of means pools
#' trait by trait. A population founded again from its bank takes the variance, the
#' frequencies or the vector of means of the bank. With `immigrant_selection = TRUE`,
#' immigrants are selected before they join the active individuals, as without a bank, and
#' the bank is not affected; with `"two_class"`, the bank counts as residents, so that the
#' share of immigrants after pooling is \eqn{q N / (N + D)}{q N / (N + D)}, with \eqn{q} their
#' share among the active individuals, and the mean of the immigrant class does not change.
#'
#' The state of the banks is returned in `evolution`, `NA` where the bank is empty: the means
#' as `bank_genetic` (sites x species, or sites x species x traits with several traits) and,
#' with `record_steps`, `bank_history`; the variances as `bank_genetic_variance` (with
#' `mutation_var` or `loci`); the linkage disequilibrium as `bank_linkage_disequilibrium`
#' (`variance_selection = "sexual"`); and the allele frequencies as `bank_allele_frequency`
#' (sites x species x loci).
#'
#' With `germination = 1` for every species the bank stays empty and results are the same as
#' without `dormancy`, for the same seed. With `deterministic = TRUE` in `trophic`, the
#' transitions use expected values.
#'
#' @section Conventions:
#' The survival of dormant individuals follows equation 4 of Wisnoski & Shoemaker (2022): an
#' individual that does not germinate survives in the bank with probability \eqn{s}. Their code
#' (`metacom-seedbank`) uses \eqn{s(1 - g)}{s (1 - g)} instead. With constant germination the two
#' give the same transitions when `survival` is set to \eqn{s(1 - g)}{s (1 - g)}, so no argument
#' switches between them; the replication of their article
#' (`data-raw/replication_wisnoski2022.R` in the source of the package) checks both. Their code
#' also adds the seeds of the first steps to the bank, while here seeds arrive among the active
#' and dormant individuals before germination (see `seed_steps` in [simulate_metacommunity()]),
#' so that they germinate with probability \eqn{g} like the rest.
#'
#' The two cues have no published counterpart against which their forms were chosen, and their
#' forms are choices of this package. The food cue (`cue_half`) is a saturating function of the
#' encounter rate with prey, of the same form as the type II functional response of
#' [trophic_control()]. The environmental cue (`env_cue`) reuses the niche response of growth
#' rather than a separate response of germination, so that a species germinates most where it
#' grows best; germination and growth then respond to the environment together, which is the
#' case the storage effect needs, but not the only one found in nature. The environmental cue
#' follows the annual plant model with a seed bank of Chesson (1994) in one site without
#' dispersal or seeding, and produces a storage effect that [storage_effect()] measures
#' (`data-raw/validation_dormancy_storage_effect.R`).
#'
#' With `evolution`, the split between active and dormant individuals adds no drift: both
#' parts take the pooled state exactly, although each is a sample of the pooled population, so
#' that with few individuals the two parts differ less here than they would by sampling. Drift
#' acts on the active individuals after reproduction, as without a bank. Seeds from the
#' regional pool mix with the active individuals before they pool with the bank. The pooled
#' state follows the rule by which the engine mixes residents and immigrants in gene flow,
#' with the bank in the place of the immigrants: the pooled variance is the mean of the
#' variances of the two parts, without a term for the difference between their means (see
#' `mutation_var` in [evolution_control()]), so that a bank that lags behind the active
#' individuals does not raise the variance when it germinates; with a fixed `genetic_var`
#' the variance is the same in both parts. The means of the active individuals and of the
#' bank follow a recursion written apart from the engine, and the response to an abrupt
#' change of the optimum is slower with a bank and with lower germination
#' (`data-raw/validation_dormancy_evolution.R`); so do the variances, the linkage
#' disequilibrium and the vectors of means of several traits, and with loci the same slower
#' response is found (`data-raw/validation_dormancy_evolution_2.R`). With habitat selection
#' and `evolution`, an emigrant compares \eqn{g w + (1 - g) s}{g w + (1 - g) s} with its own
#' \eqn{w} in each site, from the genetic state of the active individuals of its population
#' (see the section on habitat selection of [trophic_control()]).
#'
#' @param germination Probability that an individual is active in a step, greater than 0 and
#'   up to 1: one value or one per species (named, or in the order of the species).
#' @param survival Probability that a dormant individual survives a step in the bank, between 0
#'   and 1: one value or one per species.
#' @param cue_half Optional half-saturation constants of food-dependent germination, positive
#'   numbers in the units of attack rate times abundance: one value or one per species, with
#'   `NA` for species whose germination does not depend on food. Needs `trophic`, and applies
#'   only to consumers. `NULL` (the default) for germination that does not depend on food.
#' @param env_cue Should germination depend on how well the environment of the site in each
#'   step matches the niche of the species? `FALSE` (the default) for germination that does
#'   not depend on the environment.
#' @param germination_min With `env_cue`, the germination probability in an environment where
#'   the niche response is 0, between 0 and `germination`: one value or one per species. 0 (the
#'   default) lets the bank close completely in poor steps.
#' @param bank_disturbance Probability that a dormant population is lost when its site is
#'   disturbed (see `disturbance` in [simulate_metacommunity()]), between 0 and 1: one value or
#'   one per species.
#' @return A list of class `dormancy_control` with the settings.
#' @references Chesson, P. (1994). Multispecies competition in variable environments.
#'   *Theoretical Population Biology*, 45, 227--276. \doi{10.1006/tpbi.1994.1013}
#'
#'   Chesson, P. (2000). Mechanisms of maintenance of species diversity. *Annual
#'   Review of Ecology and Systematics*, 31, 343--366.
#'   \doi{10.1146/annurev.ecolsys.31.1.343}
#'
#'   Hairston, N. G., Jr., & De Stasio, B. T., Jr. (1988). Rate of evolution slowed by a
#'   dormant propagule pool. *Nature*, 336, 239--242. \doi{10.1038/336239a0}
#'
#'   Templeton, A. R., & Levin, D. A. (1979). Evolutionary consequences of seed pools. *The
#'   American Naturalist*, 114, 232--249. \doi{10.1086/283471}
#'
#'   Wisnoski, N. I., Leibold, M. A., & Lennon, J. T. (2019). Dormancy in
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
#'
#' # germination cued by an environment that fluctuates from step to step
#' env_time <- matrix(rep(stats::runif(50, 20, 80), each = 25), 25, 50)
#' cued <- dormancy_control(germination = 0.5, survival = 0.95, env_cue = TRUE)
#' sim <- simulate_metacommunity(land, tr, alpha = matrix(0.05, 4, 4), n_steps = 50,
#'                               env_time = env_time, dormancy = cued)
#' colSums(sim$bank)
#' @export
dormancy_control <- function(germination, survival = 1, cue_half = NULL, bank_disturbance = 0,
                             env_cue = FALSE, germination_min = 0) {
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
  check_flag(env_cue, "env_cue")
  germination_min <- prob(germination_min, "germination_min")
  # with one value on either side the bound is checked here; per species, in the engine
  if (min(length(germination), length(germination_min)) == 1 &&
      any(germination_min > germination)) {
    stop("`germination_min` must not exceed `germination`", call. = FALSE)
  }
  if (!is.null(cue_half)) {
    ok <- is.numeric(cue_half) && length(cue_half) >= 1 && !all(is.na(cue_half)) &&
      all(cue_half[!is.na(cue_half)] > 0) && all(is.finite(cue_half[!is.na(cue_half)]))
    if (!ok) {
      stop("`cue_half` must hold positive numbers, with NA for species without a food cue",
           call. = FALSE)
    }
  }
  structure(list(germination = germination, survival = survival, cue_half = cue_half,
                 bank_disturbance = bank_disturbance, env_cue = env_cue,
                 germination_min = germination_min),
            class = "dormancy_control")
}

#' @export
print.dormancy_control <- function(x, ...) {
  rng <- function(v) {
    v <- v[!is.na(v)]
    if (length(unique(v)) == 1) format(v[1]) else paste(format(range(v)), collapse = " to ")
  }
  cat("Dormant bank: germination", rng(x$germination), "| survival",
      rng(x$survival), "| loss to disturbance", rng(x$bank_disturbance), "\n")
  if (!is.null(x$cue_half)) cat("Germination of consumers depends on food, half-saturation",
                                rng(x$cue_half), "\n")
  if (isTRUE(x$env_cue)) cat("Germination depends on the environment, from",
                             rng(x$germination_min), "in poor steps\n")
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
    # the genetic state of the banks with `evolution`, filled in by mc_setup_bank_traits()
    bank_z <- NULL
    bank_z_history <- NULL
    bank_vg <- NULL
    bank_vd <- NULL
    bank_lp <- NULL
    if (!is.null(dormancy)) {
      if (!inherits(dormancy, "dormancy_control")) {
        stop("`dormancy` must come from `dormancy_control()`", call. = FALSE)
      }
      if (lottery) {
        stop("`dormancy` does not work with `recruitment = \"lottery\"`: the bank takes ",
             "individuals out of the population at the start of a step, which in the lottery ",
             "would free the microsites of adults, and the lottery already stores through ",
             "the adults that survive (`mortality` below 1)", call. = FALSE)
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
      env_cue <- NULL
      if (isTRUE(dormancy$env_cue)) {
        if (is.null(dormancy$r_max)) {
          stop("`env_cue` of `dormancy` needs the niche traits: use ",
               "`simulate_metacommunity()`", call. = FALSE)
        }
        env_cue <- list(r_max = per_species(dormancy$r_max, "r_max"),
                        g_min = per_species(dormancy$germination_min, "germination_min"))
      }
      dorm <- list(g = per_species(dormancy$germination, "germination"),
                   s = per_species(dormancy$survival, "survival"),
                   loss = per_species(dormancy$bank_disturbance, "bank_disturbance"),
                   cue = cue, env_cue = env_cue)
      if (!is.null(env_cue) && any(env_cue$g_min > dorm$g)) {
        stop("`germination_min` must not exceed `germination`", call. = FALSE)
      }
      bank <- matrix(0, m, k_all)
      if (!is.null(history)) bank_history <- array(0, dim(history), dimnames(history))
    }
  }), st)
  invisible(st)
}

#' prepares, in the frame `st`, the genetic state of the bank of every population with
#' `evolution`, in the shapes of the state of the active individuals and NA where the bank is
#' empty: the genetic means `bank_z` (sites x all species, or sites x species x traits with
#' several traits) and their history, the genetic variances `bank_vg` when they change
#' (`mutation_var` or `loci`), the linkage disequilibria `bank_vd` (variance_selection =
#' "sexual") and the allele frequencies `bank_lp` (`loci`); called after mc_setup_evolution(),
#' which gives `ev`
#' @noRd
mc_setup_bank_traits <- function(st) {
  eval(quote({
    if (!is.null(dorm) && !is.null(ev)) {
      bank_z <- array(NA_real_, dim(z))
      if (!is.null(z_history)) {
        bank_z_history <- array(NA_real_, dim(z_history), dimnames(z_history))
      }
      if (isTRUE(ev$dyn)) bank_vg <- matrix(NA_real_, m, k_all)
      if (isTRUE(ev$sexual)) bank_vd <- matrix(NA_real_, m, k_all)
      if (isTRUE(ev$loci_on)) bank_lp <- array(NA_real_, dim(lp))
    }
  }), st)
  invisible(st)
}

#' germination probabilities of this step (sites x alive species), from the settings `dorm`,
#' the active abundances `n`, the trophic settings `troph` and, with an environmental cue, the
#' growth rates of the step `r_now`
#' @noRd
dormancy_germination <- function(dorm, n, troph, alive, r_now = NULL) {
  g <- matrix(dorm$g[alive], nrow(n), length(alive), byrow = TRUE)
  if (!is.null(dorm$env_cue)) {
    # the niche response scaled to a maximum of 1, between the floor and the full probability
    f <- sweep(r_now, 2, dorm$env_cue$r_max[alive], "/")
    f <- pmin(pmax(f, 0), 1)
    g_min <- matrix(dorm$env_cue$g_min[alive], nrow(n), length(alive), byrow = TRUE)
    g <- g_min + (g - g_min) * f
  }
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
      r_cue <- if (!is.null(dorm$env_cue)) r_fun(step)[, alive, drop = FALSE]
      g <- dormancy_germination(dorm, n, troph, alive, r_cue)
      s <- matrix(dorm$s[alive], m, k, byrow = TRUE)
      tot <- n + bank
      if (all(g == 1) && all(bank == 0)) {
        # everyone is active and the bank is empty: no draws, so that results are those
        # without a bank
      } else {
        # the genetic state pools before the split, while `n` and `bank` are those of the
        # end of the last step (and the seeds of this one)
        if (!is.null(bank_z)) mc_bank_pool(environment())
        if (isTRUE(troph$deterministic)) {
          n <- g * tot
          bank <- s * (tot - n)
        } else {
          n <- matrix(stats::rbinom(m * k, tot, g), m, k)
          bank <- matrix(stats::rbinom(m * k, tot - n, s), m, k)
        }
        # both parts take the pooled state, without drift from the split; a population
        # with a bank and no active individuals is so founded again with the state of its
        # bank, not with that of the regional pool
        if (!is.null(bank_z)) mc_bank_split(environment())
      }
    }
  }), st)
  invisible(st)
}

#' the alive species of a state array: the columns `alive` of a matrix of sites x species or
#' of an array of sites x species x traits (or loci)
#' @noRd
alive_columns <- function(x, alive) {
  if (length(dim(x)) == 3) x[, alive, , drop = FALSE] else x[, alive, drop = FALSE]
}

#' the genetic state of the active and dormant individuals of each population pooled before
#' the split, in the state `st`: `bank_pooled` holds, for the alive species, the pooled
#' genetic means (`z`, one trait or several), genetic variances (`vg`, with `mutation_var`)
#' and linkage disequilibria (`vd`, sexual) or, with `loci`, the pooled allele frequencies
#' (`lp`), from which mean and variance follow. Each is the mean of the two parts weighted by
#' their numbers, the rule of gene flow with the bank in the place of the immigrants: the
#' pooled variance has no term for the difference between the means of the parts, as in
#' mc_flow_merge(). With immigrant_selection = "two_class" the bank counts as residents, so
#' the share of immigrants `imm_share` falls to q N / (N + D) and their mean stays
#' @noRd
mc_bank_pool <- function(st) {
  ev <- st$ev
  alive <- st$alive
  pool <- function(x, xb) {
    dormancy_pooled_mean(st$n, alive_columns(x, alive), st$bank, alive_columns(xb, alive))
  }
  st$bank_pooled <- if (isTRUE(ev$loci_on)) list(lp = pool(st$lp, st$bank_lp)) else
    list(z = pool(st$z, st$bank_z), vg = if (isTRUE(ev$dyn)) pool(st$vg, st$bank_vg),
         vd = if (isTRUE(ev$sexual)) pool(st$vd, st$bank_vd))
  if (isTRUE(ev$two_class)) {
    # the weights of the pooled mean: a part without a mean does not count
    cells <- seq_len(st$m * st$k)
    wa <- st$n * !is.na(alive_columns(st$z, alive)[cells])
    wb <- st$bank * !is.na(alive_columns(st$bank_z, alive)[cells])
    st$imm_share[, alive] <- st$imm_share[, alive, drop = FALSE] *
      ifelse(wb > 0, wa / (wa + wb), 1)
  }
  invisible(st)
}

#' after the split, the active (`n` > 0) and the dormant (`bank` > 0) individuals of each
#' population both take the pooled state of mc_bank_pool(), in the state `st`; a part that is
#' empty has none (NA)
#' @noRd
mc_bank_split <- function(st) {
  ev <- st$ev
  alive <- st$alive
  pooled <- st$bank_pooled
  # the pooled state `x` where a part is present (`keep`, sites x species), NA elsewhere
  part <- function(x, keep) {
    x[rep(!keep, length(x) / length(keep))] <- NA_real_
    x
  }
  act <- st$n > 0
  dor <- st$bank > 0
  if (isTRUE(ev$loci_on)) {
    la <- part(pooled$lp, act)
    lb <- part(pooled$lp, dor)
    st$lp[, alive, ] <- la
    st$bank_lp[, alive, ] <- lb
    st$z[, alive] <- loci_mean(la, ev$loci)
    st$vg[, alive] <- loci_variance(la, ev$loci)
    st$bank_z[, alive] <- loci_mean(lb, ev$loci)
    st$bank_vg[, alive] <- loci_variance(lb, ev$loci)
  } else if (isTRUE(ev$mv)) {
    st$z[, alive, ] <- part(pooled$z, act)
    st$bank_z[, alive, ] <- part(pooled$z, dor)
  } else {
    st$z[, alive] <- part(pooled$z, act)
    st$bank_z[, alive] <- part(pooled$z, dor)
    if (isTRUE(ev$dyn)) {
      st$vg[, alive] <- part(pooled$vg, act)
      st$bank_vg[, alive] <- part(pooled$vg, dor)
    }
    if (isTRUE(ev$sexual)) {
      st$vd[, alive] <- part(pooled$vd, act)
      st$bank_vd[, alive] <- part(pooled$vd, dor)
    }
  }
  invisible(st)
}

#' the genetic state of a bank goes with it: NA in every array of the state `st` that holds
#' the state of the banks, where the bank of the alive species is empty
#' @noRd
mc_bank_lost <- function(st) {
  alive <- st$alive
  empty <- st$bank == 0
  for (name in c("bank_z", "bank_vg", "bank_vd", "bank_lp")) {
    x <- st[[name]]
    if (is.null(x)) next
    sub <- alive_columns(x, alive)
    sub[rep(empty, length(sub) / length(empty))] <- NA_real_
    if (length(dim(x)) == 3) x[, alive, ] <- sub else x[, alive] <- sub
    st[[name]] <- x
  }
  invisible(st)
}

#' adds to the output `out` of the state `st` the genetic state of the banks, with the names
#' of the state of the active individuals after `bank_`
#' @noRd
mc_finish_bank_traits <- function(st) {
  ev <- st$ev
  out <- st$out
  named <- function(x) {
    dimnames(x) <- c(st$labels, if (length(dim(x)) == 3) list(ev$axes))
    x
  }
  out$evolution$bank_genetic <- named(st$bank_z)
  out$evolution$bank_history <- st$bank_z_history
  if (!is.null(st$bank_vg)) out$evolution$bank_genetic_variance <- named(st$bank_vg)
  if (!is.null(st$bank_vd)) out$evolution$bank_linkage_disequilibrium <- named(st$bank_vd)
  if (!is.null(st$bank_lp)) {
    out$evolution$bank_allele_frequency <- loci_output(st$bank_lp, out$bank == 0, st$sites,
                                                       st$species)
  }
  st$out <- out
  invisible(st)
}

#' the genetic mean of the active (`n`, mean `z`) and dormant (`bank`, mean `zb`) individuals
#' of each population pooled, weighted by their numbers: that of one part alone where the
#' other is empty or has no mean, and NA where both are; `z` and `zb` may also be arrays of
#' sites x species x traits (or loci), or hold another quantity that pools in the same way
#' @noRd
dormancy_pooled_mean <- function(n, z, bank, zb) {
  wa <- ifelse(is.na(z), 0, n)
  wb <- ifelse(is.na(zb), 0, bank)
  # one part alone keeps its mean exactly, without the rounding of the weighted mean
  zp <- ifelse(wb == 0, z, ifelse(wa == 0, zb, (wa * z + wb * zb) / (wa + wb)))
  zp[wa + wb == 0] <- NA_real_
  zp
}

#' losses of the bank in the sites disturbed this step (`hit`), in the frame `st`; with
#' lineages of dispersal_lineages(), one draw per species and site
#' @noRd
mc_bank_losses <- function(st) {
  eval(quote({
    if (!is.null(dorm) && any(hit)) {
      loss <- dorm$loss[alive]
      if (any(loss > 0)) {
        sub <- bank[hit, , drop = FALSE]
        u <- if (is.null(lin_group)) stats::runif(length(sub)) else
          lineage_draws(sum(hit), lin_group[alive])
        sub[u < rep(loss, each = sum(hit))] <- 0
        bank[hit, ] <- sub
      }
    }
  }), st)
  invisible(st)
}
