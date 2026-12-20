#' Settings for consumers in a metacommunity
#'
#' @description
#' **Experimental.** Turns some species of [simulate_metacommunity()] or [mc_dynamics()] into consumers of
#' others. Species with prey in `attack` are consumers; the others are basal and grow, as
#' without `trophic`, by Beverton-Holt competition among themselves. At each step, consumer
#' \eqn{i} eats prey \eqn{j} at the type II rate
#' \deqn{f_{ij} = \frac{a_{ij} N_j}{1 + \sum_l a_{il} h_{il} N_l},}{f_ij = a_ij N_j / (1 + sum_l a_il h_il N_l),}
#' with attack rates \eqn{a} and handling times \eqn{h} (a linear response with `handling = 0`),
#' from the abundances at the start of the step. With `interference`, consumers of the same
#' species interfere with each other, and the denominator gains the term \eqn{c_i N_i}{c_i N_i}
#' (Beddington 1975; DeAngelis et al. 1975), so that the intake of each consumer falls as its
#' population grows. The expected abundance after the step is
#' \deqn{N_i \exp\{(\sum_j e_{ij} f_{ij} - m_i - p_i)\,\Delta t\}}{N_i exp((sum_j e_ij f_ij - m_i - p_i) dt)}
#' for a consumer, with conversion efficiencies \eqn{e}, mortality \eqn{m} and the per capita
#' rate \eqn{p_i = \sum_c f_{ci} N_c / N_i}{p_i = sum_c f_ci N_c / N_i} at which its own consumers
#' eat it, and
#' \deqn{\frac{r N_j}{1 + \sum_l \alpha_{jl} N_l} \exp(-p_j \Delta t)}{r N_j / (1 + sum_l alpha_jl N_l) exp(-p_j dt)}
#' for a basal species, where the sum runs over basal species only. With `basal = "ricker"`,
#' the growth of basal species is of the Ricker type instead,
#' \deqn{r N_j \exp(-\sum_l \alpha_{jl} N_l) \exp(-p_j \Delta t),}{r N_j exp(-sum_l alpha_jl N_l) exp(-p_j dt),}
#' so that, with `step_length = 1` and `handling = 0`, every species changes by the
#' exponential of a linear function of the abundances, as in the discrete-time food webs of
#' McPeek et al. (2024): \eqn{r = e^c}{r = exp(c)} for an intrinsic rate \eqn{c} and
#' \eqn{\alpha_{jj} = d}{alpha_jj = d} for the strength \eqn{d} of density dependence. The
#' growth rates and the competition coefficients are per step, as with Beverton-Holt growth.
#' Abundances are then drawn
#' from a Poisson distribution with that mean, as for basal species without consumers. Growth
#' rates and competition coefficients of consumers are not used. Each trophic level, or each
#' species, disperses with its own probability through `dispersal` and is lost from a site
#' with its own probability through `extirpation`, which both take one value per species, and
#' can follow its own routes of dispersal through `kernels` and `kernel_group` (for example,
#' predators that move farther than their prey). [trophic_levels()] assigns species to levels
#' and [trophic_stats()] gives the statistics of [summary_stats()] for each level.
#'
#' [food_web_dynamics()] is a separate model, after McPeek (2017): one patch, a resource, a
#' consumer and a predator in continuous time, with coevolving traits. It is not a special
#' case of this engine, whose basal species grow by Beverton-Holt competition in discrete
#' steps; use it to study coevolution within a site, and this engine for food webs in space.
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
#' @section Rates that depend on an evolving trait:
#' **Experimental.** With `evolution` (from [evolution_control()], one trait), `trait_attack`
#' makes the attack rates depend on the trait of each population, so that the trait evolves
#' through consumption. For a species \eqn{i} with trait \eqn{x_i} in a site, the attack rates
#' of that site become
#' \deqn{a_{ij}\, c_i(x_i)\, v_j(x_j),}{a_ij c_i(x_i) v_j(x_j),}
#' where \eqn{c_i} (`consumption`) multiplies the rates at which the species eats and
#' \eqn{v_j} (`vulnerability`) those at which it is eaten; both are 1 for species without
#' them. The trait is the phenotype of `evolution` (the genetic mean plus the plastic part, if
#' any), kept inside `range`, and the optimum of the species in `traits` is the trait of the
#' regional pool and of the populations at the start. The rates are those of the mean trait
#' of each population: the variance among individuals within a population does not enter
#' them.
#'
#' Selection follows the gradient of the per capita growth rate \eqn{w_i} of an individual
#' with respect to its own trait, at the mean of its population (Lande 1976; Iwasa et al.
#' 1991), with the functional responses of its consumers held at that mean:
#' \deqn{\Delta \bar x_i = G\, \frac{\partial w_i}{\partial x}\, \Delta t, \qquad
#' \frac{\partial w_i}{\partial x} = c_i'(x) \frac{(1 + q_i N_i) \sum_j e_{ij} a_{ij} v_j
#' N_j}{(1 + c_i \sum_l a_{il} h_{il} v_l N_l + q_i N_i)^2} - v_i'(x) \sum_c \frac{a_{ci}
#' c_c N_c}{1 + c_c \sum_l a_{cl} h_{cl} v_l N_l + q_c N_c},}{Delta xbar_i = G dw_i/dx dt,
#' dw_i/dx = c_i'(x) (1 + q_i N_i) sum_j e_ij a_ij v_j N_j / (1 + c_i sum_l a_il h_il v_l N_l
#' + q_i N_i)^2 - v_i'(x) sum_c a_ci c_c N_c / (1 + c_c sum_l a_cl h_cl v_l N_l + q_c N_c),}
#' where \eqn{q} is `interference` (0 without it), which does not depend on the trait of
#' the focal individual,
#' with \eqn{G} the `genetic_var` of `evolution`, the abundances at the start of the step and
#' the derivatives \eqn{c'} and \eqn{v'} taken numerically (central differences inside
#' `range`). The change is per unit of time, so `steps_per_generation` does not scale it. The
#' genetic mean is then kept inside `range`. Drift (`ne_ratio`), the sampling of founders
#' (`founder`), gene flow, seeds and the mutation-drift dynamics of the variance
#' (`mutation_var`) act as in [evolution_control()].
#'
#' With `trophic`, consumers are not selected toward the environment, since their growth does
#' not depend on it: without `trait_attack` their trait changes by drift and gene flow alone.
#' Basal species are selected toward the environment as without `trophic`, and also through
#' their `vulnerability`, if they have one. Several traits, `loci`, `immigrant_selection` and
#' `variance_selection` are not yet available with `trophic`. For a run without random draws,
#' use `deterministic = TRUE` with `ne_ratio = Inf` and `founder = FALSE`.
#'
#' The example of Guariento et al. (2026) is a prey that allocates \eqn{x} between
#' competition and defence: it eats the resource at the rate \eqn{g x} and is eaten by the
#' predator at the rate \eqn{f x^\alpha}{f x^alpha}, i.e. `attack` holds \eqn{g} and \eqn{f}
#' and `trait_attack = list(prey = list(consumption = function(x) x, vulnerability =
#' function(x) x^alpha))`.
#'
#' @param attack Matrix of attack rates with species on rows (consumers) and columns (prey),
#'   0 or more, named by species: all the species of the simulation, in any order. A species
#'   with a positive value in its row is a consumer, one without is basal. A species cannot eat
#'   itself. For rates that differ among sites, as in Haegeman & Loreau (2014), an array of
#'   species x species x sites, with the sites named or in their order.
#' @param handling Handling times, 0 or more: one value or a matrix like `attack`.
#' @param efficiency Conversion efficiencies, 0 or more: one value or a matrix like `attack`.
#' @param mortality Mortality rate of consumers, 0 or more: one value or one per species, named
#'   or in the order of `attack`; the values of basal species are not used. For rates that
#'   differ among sites, a matrix of sites x species, with the species on named columns or in
#'   the order of `attack`, and the sites on named rows or in their order. For rates that
#'   also change in time, a function of the time step that returns such a matrix, as `r` of
#'   [mc_dynamics()]; with `dispersal_rule = "habitat_selection"`, the emigrants compare the
#'   sites with the mortality of the next step, as they do with the growth rates.
#' @param interference Interference among consumers of the same species (the coefficient
#'   \eqn{c} of a Beddington-DeAngelis functional response), 0 or more: one value or one per
#'   species, as `mortality`; the values of basal species are not used. With 0, the default,
#'   the response is the type II one above.
#' @param step_length Length of a step in the units of the rates, a positive number.
#' @param deterministic Whether abundances are expected values instead of random draws.
#' @param threshold With `deterministic = TRUE`, the abundance below which a population is lost,
#'   0 or more.
#' @param trait_attack Optional (experimental): a list named by species, each element a list
#'   with `consumption`, `vulnerability` or both, functions of the trait that return
#'   multipliers, 0 or more, of the attack rates of the species on its prey and of its
#'   consumers on it, and optionally `range`, the two limits of the trait (0 and 1 by
#'   default). The functions take a vector of traits and return one value for each. Needs
#'   `evolution`; see the section on rates that depend on an evolving trait.
#' @param basal How basal species grow: `"beverton_holt"` (the default), as without `trophic`,
#'   or `"ricker"`, the growth rate times the exponential of minus the competition they
#'   experience (see the description).
#' @return A list of class `trophic_control` with the settings.
#' @references Beddington, J. R. (1975). Mutual interference between parasites or predators and
#'   its effect on searching efficiency. *Journal of Animal Ecology*, 44, 331--340.
#'   \doi{10.2307/3866}
#'
#'   DeAngelis, D. L., Goldstein, R. A., & O'Neill, R. V. (1975). A model for trophic
#'   interaction. *Ecology*, 56, 881--892. \doi{10.2307/1936298}
#'
#'   Haegeman, B., & Loreau, M. (2014). General relationships between consumer
#'   dispersal, resource dispersal and metacommunity diversity. *Ecology Letters*, 17,
#'   175--184. \doi{10.1111/ele.12214}
#'
#'   Guariento, R. D., Meirelles-Pereira, F., da Rocha Gripp, A., Santangelo, J. M., Carneiro,
#'   L. S., & Caliman, A. (2026). Defense-competition trade-offs shape prey eco-evolutionary
#'   dynamics across environmental gradients. *Ecology*, 107(9), e70518. \doi{10.1002/ecy.70518}
#'
#'   Iwasa, Y., Pomiankowski, A., & Nee, S. (1991). The evolution of costly mate preferences
#'   II. The "handicap" principle. *Evolution*, 45, 1431--1442.
#'   \doi{10.1111/j.1558-5646.1991.tb02646.x}
#'
#'   Lande, R. (1976). Natural selection and random genetic drift in phenotypic evolution.
#'   *Evolution*, 30, 314--334. \doi{10.1111/j.1558-5646.1976.tb00911.x}
#'
#'   McPeek, M. A. (2017). *Evolutionary Community Ecology*. Princeton University Press.
#'   \doi{10.23943/princeton/9780691088778.001.0001}
#'
#'   McPeek, M. A., Resetarits, W. J., Jr, & Holt, R. D. (2024). The evolution of passive
#'   dispersal versus habitat selection have differing emergent consequences in
#'   metacommunities. *Philosophical Transactions of the Royal Society B*, 379, 20230126.
#'   \doi{10.1098/rstb.2023.0126}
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
#'
#' # a prey that evolves its allocation between competition and defence (Guariento et al.
#' # 2026): it eats the resource at the rate 5 x and is eaten at the rate 4 x^2
#' sp <- c("R", "N", "P")
#' a <- matrix(0, 3, 3, dimnames = list(sp, sp))
#' a["N", "R"] <- 5
#' a["P", "N"] <- 4
#' dt <- 0.01
#' troph <- trophic_control(a, efficiency = 0.1, mortality = c(R = 0, N = 0.3, P = 0.2),
#'                          step_length = dt, deterministic = TRUE,
#'                          trait_attack = list(N = list(consumption = function(x) x,
#'                                                       vulnerability = function(x) x^2)))
#' # the optimum of the prey is its allocation at the start; the resource grows logistically
#' tr <- data.frame(optimum = c(0, 0.5, 0), sigma = 1, r_max = c(exp(5 * dt), 1, 1),
#'                  row.names = sp)
#' evo <- evolution_control(genetic_var = c(0, 0.05, 0), ne_ratio = Inf, founder = FALSE,
#'                          env = 0, traits = tr)
#' out <- mc_dynamics(matrix(1, 1, 3), diag(c((exp(5 * dt) - 1) / 5, 0, 0)), dispersal = 0,
#'                    n_steps = 2000, seed_steps = numeric(0), species = sp, evolution = evo,
#'                    trophic = troph,
#'                    initial = matrix(c(5, 0.5, 0.2), 1, dimnames = list(NULL, sp)))
#' out$evolution$genetic
#' @export
trophic_control <- function(attack, handling = 0, efficiency = 1, mortality = 0,
                            step_length = 1, deterministic = FALSE, threshold = 1e-6,
                            trait_attack = NULL, interference = 0,
                            basal = c("beverton_holt", "ricker")) {
  cite_method("trophic_control")
  basal <- match.arg(basal)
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
  per_species <- function(x, name) {
    bad <- !is.numeric(x) || anyNA(x) || any(!is.finite(x))
    if (bad || any(x < 0) || !length(x) %in% c(1, length(species))) {
      stop("`", name, "` must be one rate, 0 or more, or one per species", call. = FALSE)
    }
    if (!is.null(names(x)) && length(x) > 1) {
      if (!setequal(names(x), species)) {
        stop("the names of `", name, "` must be the species of `attack`", call. = FALSE)
      }
      x[species]
    } else stats::setNames(rep_len(as.numeric(x), length(species)), species)
  }
  mortality <- if (is.function(mortality)) {
    check_step_mortality(mortality, 1, species)
    mortality
  } else if (is.matrix(mortality)) {
    check_site_mortality(mortality, species)
  } else per_species(mortality, "mortality")
  interference <- per_species(interference, "interference")
  check_number(step_length, "step_length", lower = 0, open = c(TRUE, FALSE))
  check_flag(deterministic, "deterministic")
  if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold) || threshold < 0) {
    stop("`threshold` must be one number, 0 or more", call. = FALSE)
  }
  out <- list(attack = attack, handling = handling, efficiency = efficiency,
              mortality = mortality, consumer = apply(attack > 0, 1, any),
              step_length = step_length, deterministic = deterministic,
              threshold = threshold)
  # kept out of the settings without traits, so that they are as they were
  if (!is.null(trait_attack)) out$trait_attack <- check_trait_attack(trait_attack, species)
  if (any(interference > 0)) out$interference <- interference
  if (basal == "ricker") out$basal <- basal
  structure(out, class = "trophic_control")
}

#' checks a matrix `mortality` (sites x species) of trophic_control() and returns it with the
#' species of `attack` on its columns, in their order
#' @noRd
check_site_mortality <- function(mortality, species) {
  bad <- !is.numeric(mortality) || anyNA(mortality) || any(!is.finite(mortality))
  if (bad || any(mortality < 0) || ncol(mortality) != length(species)) {
    stop("a matrix `mortality` must hold rates, 0 or more, with one row per site and one ",
         "column per species", call. = FALSE)
  }
  if (!is.null(colnames(mortality))) {
    if (!setequal(colnames(mortality), species)) {
      stop("the column names of `mortality` must be the species of `attack`", call. = FALSE)
    }
    mortality <- mortality[, species, drop = FALSE]
  }
  colnames(mortality) <- species
  mortality
}

#' the matrix (sites x species) that a function `mortality` of trophic_control() returns at
#' `step`, checked and with the species of `attack` on its columns
#' @noRd
check_step_mortality <- function(mortality, step, species) {
  now <- mortality(step)
  if (!is.matrix(now)) {
    stop("a function `mortality` must return a matrix of sites x species", call. = FALSE)
  }
  check_site_mortality(now, species)
}

#' a function of the step that gives the mortality of a function `mortality` of
#' trophic_control() as the engine uses it: sites x species, in the order `o` of its species
#' @noRd
trophic_mortality_step <- function(mortality, species, o, sites) {
  force(mortality)
  force(species)
  force(o)
  force(sites)
  function(step) {
    trophic_site_mortality(check_step_mortality(mortality, step, species), o, sites)
  }
}

#' the trophic settings of the engine with the mortality of `step`, when it changes in time
#' @noRd
trophic_at <- function(troph, step) {
  if (!is.null(troph$mortality_step)) troph$mortality <- troph$mortality_step(step)
  troph
}

#' the mortality of trophic_control() in the order of the species of the engine (`o`): a
#' vector, or, when it differs among sites, a matrix with the `sites` of the engine on rows
#' @noRd
trophic_site_mortality <- function(mortality, o, sites) {
  if (!is.matrix(mortality)) return(unname(mortality[o]))
  if (nrow(mortality) != length(sites)) {
    stop("a matrix `mortality` needs one row per site (", length(sites), ")", call. = FALSE)
  }
  s_o <- if (is.null(rownames(mortality))) seq_along(sites) else
    match(sites, rownames(mortality))
  if (anyNA(s_o)) stop("the sites of `mortality` must be those of the simulation",
                       call. = FALSE)
  unname(mortality[s_o, o, drop = FALSE])
}

#' the mortality of the consumers `cons` among the `alive` species, in a form that can be
#' subtracted from a matrix of `m` sites x consumers
#' @noRd
trophic_mortality <- function(troph, alive, cons, m) {
  if (is.matrix(troph$mortality)) return(troph$mortality[, alive, drop = FALSE][, cons])
  rep(troph$mortality[alive][cons], each = m)
}

#' checks `trait_attack` of trophic_control() against the species and returns it with a
#' `range` for every species
#' @noRd
check_trait_attack <- function(trait_attack, species) {
  nm <- names(trait_attack)
  if (!is.list(trait_attack) || !length(trait_attack) || is.null(nm) || anyDuplicated(nm) ||
        !all(nm %in% species)) {
    stop("`trait_attack` must be a list named by species of `attack`, each one once",
         call. = FALSE)
  }
  for (sp in nm) {
    x <- trait_attack[[sp]]
    parts <- intersect(names(x), c("consumption", "vulnerability"))
    if (!is.list(x) || !length(parts) || !all(names(x) %in% c(parts, "range")) ||
          !all(vapply(x[parts], is.function, logical(1)))) {
      stop("each element of `trait_attack` must be a list with the functions `consumption`, ",
           "`vulnerability` or both, and optionally `range`", call. = FALSE)
    }
    rg <- if (is.null(x$range)) c(0, 1) else x$range
    if (!is.numeric(rg) || length(rg) != 2 || !all(is.finite(rg)) || rg[1] >= rg[2]) {
      stop("`range` in `trait_attack` must hold two finite numbers, the lower one first",
           call. = FALSE)
    }
    probe <- seq(rg[1], rg[2], length.out = 5)
    for (part in parts) {
      val <- x[[part]](probe)
      if (!is.numeric(val) || length(val) != 5 || !all(is.finite(val)) || any(val < 0)) {
        stop("`", part, "` of `", sp, "` in `trait_attack` must return one finite number, 0 ",
             "or more, for each trait in `range`", call. = FALSE)
      }
    }
    trait_attack[[sp]]$range <- as.numeric(rg)
  }
  trait_attack
}

#' @export
print.trophic_control <- function(x, ...) {
  cat("Trophic settings (experimental):", sum(x$consumer), "consumers,",
      sum(!x$consumer), "basal species,", sum(x$attack > 0), "links\n")
  if (!is.null(x$basal)) cat("Basal growth: Ricker\n")
  cat("Step length:", x$step_length,
      if (x$deterministic) paste("| deterministic, threshold", x$threshold) else "", "\n")
  if (!is.null(x$trait_attack)) {
    cat("Rates depend on the evolving trait of:", paste(names(x$trait_attack), collapse = ", "),
        "\n")
  }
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
      if (lottery) {
        stop("`trophic` does not yet work with `recruitment = \"lottery\"`", call. = FALSE)
      }
      trophic_check_evolution(evolution, trophic)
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
      if (any(trophic$consumer) || trophic$deterministic || !is.null(trophic$basal)) {
        # a mortality that changes in time: the matrix of each step, in the order of the engine
        mortality_step <- if (is.function(trophic$mortality)) {
          trophic_mortality_step(trophic$mortality, rownames(trophic$attack), o, sites)
        }
        troph <- list(attack = att,
                      handling = trophic$handling[o, o, drop = FALSE],
                      efficiency = trophic$efficiency[o, o, drop = FALSE],
                      mortality = if (is.null(mortality_step)) {
                        trophic_site_mortality(trophic$mortality, o, sites)
                      } else mortality_step(1),
                      mortality_step = mortality_step,
                      consumer = unname(trophic$consumer[o]), dt = trophic$step_length,
                      deterministic = trophic$deterministic, threshold = trophic$threshold)
        if (!is.null(trophic$trait_attack)) {
          troph$trait <- trophic_trait_state(trophic$trait_attack, species)
        }
        if (!is.null(trophic$interference)) {
          troph$interference <- unname(trophic$interference[o])
        }
        troph$ricker <- !is.null(trophic$basal)
      }
    }
  }), st)
  invisible(st)
}

#' expected abundances after reproduction and consumption, from the abundances at the start
#' `n`, the basal expectation `lam` (Beverton-Holt) and the trophic settings of the alive
#' species; see trophic_control(). With `per_capita`, `lam` holds the per capita expectation
#' of basal species and the result is per capita too, also where a population is absent
#' @noRd
trophic_lambda <- function(n, lam, troph, alive, per_capita = FALSE) {
  h <- troph$handling[alive, alive, drop = FALSE]
  e <- troph$efficiency[alive, alive, drop = FALSE]
  crowd <- trophic_interference(n, troph, alive)
  cons <- troph$consumer[alive]
  dt <- troph$dt
  if (length(dim(troph$attack)) == 3) {
    a <- troph$attack[alive, alive, , drop = FALSE]
    if (!any(a > 0)) return(lam)
    gain <- eaten <- matrix(0, nrow(n), ncol(n))
    for (s in seq_len(nrow(n))) {
      as <- a[, , s]
      if (!any(as > 0)) next
      denom <- 1 + c((as * h) %*% n[s, ]) + crowd[s, ]
      gain[s, ] <- c((as * e) %*% n[s, ]) / denom
      eaten[s, ] <- c(crossprod(as, n[s, ] / denom))
    }
  } else {
    a <- troph$attack[alive, alive, drop = FALSE]
    if (!any(a > 0)) return(lam)
    # denominators of the functional responses: sites x consumers
    denom <- 1 + n %*% t(a * h) + crowd
    # per capita intake rate of each consumer, sum_j e_ij a_ij N_j / denom_i
    gain <- (n %*% t(a * e)) / denom
    # per capita rate at which each prey is eaten, sum_i a_ij N_i / denom_i
    eaten <- (n / denom) %*% a
  }
  rate <- matrix(0, nrow(n), ncol(n))
  rate[, cons] <- gain[, cons] - trophic_mortality(troph, alive, cons, nrow(n))
  out <- lam
  out[, cons] <- if (per_capita) exp(rate[, cons] * dt) else n[, cons] * exp(rate[, cons] * dt)
  out * exp(-eaten * dt)
}

#' the interference term of the functional responses, c_i N_i (sites x alive species), 0
#' without `interference`
#' @noRd
trophic_interference <- function(n, troph, alive) {
  if (is.null(troph$interference)) return(0 * n)
  n * rep(troph$interference[alive], each = nrow(n))
}

#' stops when the settings of `evolution` cannot go with those of `trophic`
#' @noRd
trophic_check_evolution <- function(evolution, trophic) {
  if (is.null(evolution)) {
    if (!is.null(trophic$trait_attack)) {
      stop("`trait_attack` of `trophic` needs `evolution`", call. = FALSE)
    }
    return(invisible(trophic))
  }
  check_evolution(evolution)
  several <- evolution_is_mv(evolution) || is_covariance(evolution$genetic_var)
  if (several || !is.null(evolution$loci) || !isFALSE(evolution$immigrant_selection) ||
        !isFALSE(evolution$variance_selection)) {
    stop("`trophic` does not yet work with several traits, `loci`, `immigrant_selection` or ",
         "`variance_selection` in `evolution`", call. = FALSE)
  }
  invisible(trophic)
}

#' the trait-dependent rates of `trait_attack` in the order of the `species` of the engine:
#' which species have them (`has`), their functions and the limits of their traits
#' @noRd
trophic_trait_state <- function(trait_attack, species) {
  k_all <- length(species)
  out <- list(has = species %in% names(trait_attack), lo = rep(-Inf, k_all),
              hi = rep(Inf, k_all), consumption = vector("list", k_all),
              vulnerability = vector("list", k_all))
  for (sp in names(trait_attack)) {
    i <- match(sp, species)
    out$lo[i] <- trait_attack[[sp]]$range[1]
    out$hi[i] <- trait_attack[[sp]]$range[2]
    for (part in intersect(names(trait_attack[[sp]]), c("consumption", "vulnerability"))) {
      out[[part]][[i]] <- trait_attack[[sp]][[part]]
    }
  }
  out
}

#' the traits `x` (sites x alive species) kept inside the limits of `trait`; NA stays NA
#' @noRd
trophic_clamp <- function(x, trait, alive) {
  x[] <- pmin(pmax(x, rep(trait$lo[alive], each = nrow(x))),
              rep(trait$hi[alive], each = nrow(x)))
  x
}

#' the multipliers of the attack rates of each population from its trait `x` (sites x alive
#' species): `consumption` and `vulnerability`, and their derivatives `d_consumption` and
#' `d_vulnerability` by central differences inside the limits of the trait
#' @noRd
trophic_trait_multipliers <- function(x, trait, alive) {
  x <- trophic_clamp(x, trait, alive)
  one <- matrix(1, nrow(x), ncol(x))
  out <- list(consumption = one, vulnerability = one, d_consumption = 0 * one,
              d_vulnerability = 0 * one)
  for (i in which(trait$has[alive])) {
    sp <- alive[i]
    h <- 1e-6 * (trait$hi[sp] - trait$lo[sp])
    up <- pmin(x[, i] + h, trait$hi[sp])
    down <- pmax(x[, i] - h, trait$lo[sp])
    for (part in c("consumption", "vulnerability")) {
      f <- trait[[part]][[sp]]
      if (!is.null(f)) {
        out[[part]][, i] <- f(x[, i])
        out[[paste0("d_", part)]][, i] <- (f(up) - f(down)) / (up - down)
      }
    }
  }
  out
}

#' trophic_lambda() with `evolution`: the expected abundances (`lambda`) and the selection
#' gradient of the trait of each population (`gradient`, the derivative of its per capita
#' growth rate with respect to the trait of an individual, 0 without `trait_attack`), from the
#' phenotypes `x` (sites x alive species); see trophic_control()
#' @noRd
trophic_lambda_trait <- function(n, lam, troph, alive, x) {
  zero <- matrix(0, nrow(n), ncol(n))
  if (is.null(troph$trait)) {
    return(list(lambda = trophic_lambda(n, lam, troph, alive), gradient = zero))
  }
  h <- troph$handling[alive, alive, drop = FALSE]
  e <- troph$efficiency[alive, alive, drop = FALSE]
  cons <- troph$consumer[alive]
  dt <- troph$dt
  by_site <- length(dim(troph$attack)) == 3
  a <- if (by_site) troph$attack[alive, alive, , drop = FALSE] else
    troph$attack[alive, alive, drop = FALSE]
  if (!any(a > 0)) return(list(lambda = lam, gradient = zero))
  mult <- trophic_trait_multipliers(x, troph$trait, alive)
  # prey weighted by their vulnerability
  vn <- mult$vulnerability * n
  # per unit of the consumption multiplier: handling and intake of each consumer
  busy <- intake <- zero
  if (by_site) {
    for (s in seq_len(nrow(n))) {
      busy[s, ] <- c((a[, , s] * h) %*% vn[s, ])
      intake[s, ] <- c((a[, , s] * e) %*% vn[s, ])
    }
  } else {
    busy <- vn %*% t(a * h)
    intake <- vn %*% t(a * e)
  }
  # interference of conspecifics: it does not depend on the trait of the focal individual
  interf <- trophic_interference(n, troph, alive)
  denom <- 1 + mult$consumption * busy + interf
  hunters <- mult$consumption * n / denom
  # per unit of the vulnerability multiplier: per capita rate at which each prey is eaten
  pressure <- zero
  if (by_site) {
    for (s in seq_len(nrow(n))) pressure[s, ] <- c(crossprod(a[, , s], hunters[s, ]))
  } else {
    pressure <- hunters %*% a
  }
  gain <- mult$consumption * intake / denom
  eaten <- mult$vulnerability * pressure
  rate <- zero
  rate[, cons] <- gain[, cons] - trophic_mortality(troph, alive, cons, nrow(n))
  out <- lam
  out[, cons] <- n[, cons] * exp(rate[, cons] * dt)
  list(lambda = out * exp(-eaten * dt),
       gradient = mult$d_consumption * intake * (1 + interf) / denom^2 -
         mult$d_vulnerability * pressure)
}

#' the change of the genetic means by selection in a step with `trophic`: consumers are not
#' selected toward the environment (`shift`, sites x alive species), and every population
#' follows the gradient of its trophic growth rate (`gradient`) with genetic variance `g`
#' @noRd
trophic_selection <- function(shift, g, gradient, troph, alive) {
  shift[, troph$consumer[alive]] <- 0
  shift + g * gradient * troph$dt
}
