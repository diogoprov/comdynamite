#' Switch off mechanisms of persistence from a step on
#'
#' Settings for the `counterfactual` argument of [simulate_metacommunity()]: from step `step` on,
#' each switch set to `FALSE` removes one mechanism by which populations persist, while the
#' rest of the simulation runs as before. Run with the same seed, the simulations with and
#' without a mechanism are identical until `step`, so the difference in an outcome measures what
#' that mechanism contributed. [rescue_partition()] runs the combinations of switches and
#' divides the persistence among the mechanisms.
#'
#' The cells (sites x species) occupied at the start of `step` are recorded. From then on:
#'
#' * `adaptation = FALSE` (**A**) freezes the genetic means of all populations: no selection,
#'   no drift, no sampling of founders, and, with `mutation_var`, no change of the genetic
#'   variance. The genetic variance \eqn{G}{G} stays in the phenotypic variance
#'   \eqn{P = G + V_E}{P = G + VE}, so the cost that the variance takes from growth (the load
#'   \eqn{\sqrt{\sigma^2 / (\sigma^2 + P)}}{sqrt(sigma^2 / (sigma^2 + P))} of
#'   [evolution_control()]) is the same as with adaptation. Setting `genetic_var = 0` instead
#'   would change the load and the adaptation at once. Gene flow still mixes the means of
#'   residents and immigrants, and plasticity still acts.
#' * `immigration = FALSE` (**D**) stops the arrival of individuals of a species in the cells
#'   that it occupied at `step`, also after a local extinction (recolonisation). Seeds from the
#'   regional pool are stopped too.
#' * `gene_flow = FALSE` (**F**) keeps those immigrants but takes away what they carry: they
#'   arrive with the genetic mean (and variance) of the population that receives them, or, if it
#'   is gone, with those it had at `step`. Their number does not change. It has no effect with
#'   `immigration = FALSE`.
#' * `colonisation = FALSE` (**T**) stops the arrival of a species in the cells that it did not
#'   occupy at `step`: both the shift of its range and the turnover of species in each site.
#'
#' By default (`blocked = "die"`), blocked individuals emigrate and die on the way, so the
#' sources lose the same emigrants in every scenario. With `blocked = "stay"`, those that would
#' go to a closed cell stay home instead, as with `pool_from` of [simulate_metacommunity()]: the
#' flows into open cells are unchanged, and the sources keep the rest. With all four switches
#' `TRUE`, the simulation is the same as without `counterfactual`, for the same seed, whatever
#' `without_adaptation` and `blocked`.
#'
#' `without_adaptation` sets what `adaptation = FALSE` means. `"freeze"` (the default) is the
#' description above: the means stop, and \eqn{G}{G} stays in \eqn{P}{P}, with its load.
#' `"no_variance"` also takes \eqn{G}{G} out of \eqn{P}{P} from `step` on, as if the populations
#' had no genetic variance: the means stop, and the load of \eqn{G}{G} on growth goes too. The
#' two give the bounds of the effect of adaptation: with the load (a population that cannot
#' adapt but pays for its variance) or without it (one with no variance at all).
#'
#' `adaptation = FALSE` and `gene_flow = FALSE` work with one trait (not with a niche of several
#' axes, `loci` or `immigrant_selection = "two_class"`). `adaptation = FALSE` also excludes
#' `immigrant_selection = TRUE`, which selects immigrants, and `dormancy`, whose banks keep their
#' own genetic means. `gene_flow = FALSE` excludes seeds (`seed_steps`) from `step` on.
#'
#' @param step The step from which the switches act, the onset of the change (\eqn{t_0}): one
#'   whole number, 1 or more, at most the `n_steps` of the simulation.
#' @param adaptation,immigration,gene_flow,colonisation Keep each mechanism: `TRUE` or `FALSE`.
#' @param without_adaptation What `adaptation = FALSE` does: `"freeze"` the genetic means and
#'   keep the genetic variance in the phenotypic variance, or also remove that variance,
#'   `"no_variance"`.
#' @param blocked What happens to the individuals that would reach a closed cell: they `"die"`
#'   on the way, or `"stay"` in their site.
#' @return An `mc_counterfactual` object, to pass as `counterfactual`. The `mc_sim` that the
#'   simulation returns holds it as `counterfactual`, with `occupied`, the cells (sites x
#'   species) occupied at the start of `step`.
#' @references Hufbauer, R. A., Szűcs, M., Kasyon, E., Youngberg, C., Koontz, M. J.,
#'   Richards, C. M., Tuff, T., & Melbourne, B. A. (2015). Three types of rescue can avert
#'   extinction in a changing environment. *Proceedings of the National Academy of Sciences*,
#'   112, 10557--10562. \doi{10.1073/pnas.1504732112}
#' @family simulate metacommunities
#' @examples
#' set.seed(1)
#' ls <- landscape_implicit(6)
#' tr <- species_traits(3)
#' a <- competition_matrix(3, "none")
#' off <- counterfactual_control(step = 20, immigration = FALSE, colonisation = FALSE)
#' sim <- simulate_metacommunity(ls, tr, a, dispersal = 0.1, n_steps = 40, seed_steps = 1:5,
#'                               counterfactual = off)
#' sim$counterfactual
#' @export
counterfactual_control <- function(step, adaptation = TRUE, immigration = TRUE,
                                   gene_flow = TRUE, colonisation = TRUE,
                                   without_adaptation = c("freeze", "no_variance"),
                                   blocked = c("die", "stay")) {
  check_count(step, "step")
  check_flag(adaptation, "adaptation")
  check_flag(immigration, "immigration")
  check_flag(gene_flow, "gene_flow")
  check_flag(colonisation, "colonisation")
  without_adaptation <- match.arg(without_adaptation)
  blocked <- match.arg(blocked)
  structure(list(step = as.integer(step), adaptation = adaptation, immigration = immigration,
                 gene_flow = gene_flow, colonisation = colonisation,
                 without_adaptation = without_adaptation, blocked = blocked),
            class = "mc_counterfactual")
}

#' @export
print.mc_counterfactual <- function(x, ...) {
  on <- c(A = x$adaptation, D = x$immigration, F = x$gene_flow, T = x$colonisation)
  cat("<mc_counterfactual> from step", x$step, "| on:",
      if (any(on)) paste(names(on)[on], collapse = " ") else "none",
      "| off:", if (any(!on)) paste(names(on)[!on], collapse = " ") else "none", "\n")
  how <- c(if (identical(x$without_adaptation, "no_variance")) "without adaptation: no variance",
           if (identical(x$blocked, "stay")) "blocked: stay")
  if (length(how) > 0) cat(paste(how, collapse = " | "), "\n")
  if (!is.null(x$occupied)) {
    cat("cells occupied at step ", x$step, ": ", sum(x$occupied), " of ",
        length(x$occupied), "\n", sep = "")
  }
  invisible(x)
}

#' prepares, in the frame `st` of mc_dynamics(), the switches of `counterfactual`, if any, and
#' checks them against the rest of the settings
#' @noRd
mc_setup_counterfactual <- function(st) {
  cf <- if (exists("counterfactual", envir = st, inherits = FALSE)) st$counterfactual
  if (!is.null(cf)) check_counterfactual(cf, st)
  st$cf <- cf
  st$cf_block <- NULL
  st$cf_neutral <- NULL
  st$cf_occupied <- NULL
  invisible(st)
}

#' stops unless `cf` is from counterfactual_control() and works with the settings in `st`
#' @noRd
check_counterfactual <- function(cf, st) {
  if (!inherits(cf, "mc_counterfactual")) {
    stop("`counterfactual` is not an object from `counterfactual_control()`", call. = FALSE)
  }
  if (cf$step > st$n_steps) {
    stop("`step` of `counterfactual` (", cf$step, ") is after the last step (", st$n_steps,
         ")", call. = FALSE)
  }
  check_counterfactual_evolution(cf, st)
  invisible(cf)
}

#' stops if the genetic switches of `cf` do not work with the evolution and seeds in `st`
#' @noRd
check_counterfactual_evolution <- function(cf, st) {
  ev <- st$ev
  if (is.null(ev)) return(invisible(cf))
  genetic <- !cf$adaptation || !cf$gene_flow
  if (genetic) {
    if (isTRUE(ev$mv) || isTRUE(ev$loci_on) || isTRUE(ev$two_class)) {
      stop("`adaptation = FALSE` and `gene_flow = FALSE` of `counterfactual` work with one ",
           "trait, without `loci` or `immigrant_selection = \"two_class\"`", call. = FALSE)
    }
  }
  if (!cf$adaptation) {
    if (isTRUE(ev$imm_sel)) {
      stop("`adaptation = FALSE` of `counterfactual` does not work with ",
           "`immigrant_selection = TRUE`, which selects the immigrants", call. = FALSE)
    }
    if (!is.null(st$bank)) {
      stop("`adaptation = FALSE` of `counterfactual` does not work with `dormancy`",
           call. = FALSE)
    }
  }
  if (!cf$gene_flow && cf$immigration && any(st$seed_steps >= cf$step)) {
    stop("`gene_flow = FALSE` of `counterfactual` needs the seeds (`seed_steps`) to end ",
         "before its `step`", call. = FALSE)
  }
  invisible(cf)
}

#' at the start of the step of `counterfactual`, in the state `st`: records the cells occupied
#' (`cf_occupied`), those closed to arrivals (`cf_block`) and those whose immigrants carry no
#' genes (`cf_neutral`, with the genetic state of that step), and freezes the genetic means;
#' sets `cf_no_g` (G out of P) and `cf_stay` (blocked emigrants stay home) by its options
#' @noRd
mc_counterfactual_start <- function(st) {
  eval(quote({
    cf_occupied <- matrix(FALSE, m, k_all)
    cf_occupied[, alive] <- n > 0
    blocked <- (cf_occupied & !cf$immigration) | (!cf_occupied & !cf$colonisation)
    if (any(blocked)) cf_block <- blocked
    neutral <- cf_occupied & cf$immigration & !cf$gene_flow
    if (any(neutral) && !is.null(ev)) {
      cf_neutral <- neutral
      z0 <- z
      vg0 <- vg
      vd0 <- vd
    }
    frozen <- !cf$adaptation && !is.null(ev)
    # objects from older versions have neither field: their defaults
    cf_no_g <- frozen && identical(cf$without_adaptation, "no_variance")
    cf_stay <- !is.null(cf_block) && identical(cf$blocked, "stay")
  }), st)
  invisible(st)
}

#' the immigrants into the cells that `counterfactual` closes die on the way: sets `imm` to 0
#' there, in the state `st`
#' @noRd
mc_block_arrivals <- function(st) {
  eval(quote({
    imm <- imm * !cf_block[, alive, drop = FALSE]
  }), st)
  invisible(st)
}

#' with gene_flow = FALSE of `counterfactual`, the immigrants into the cells occupied at its step
#' carry the genetic mean and variance of the population that receives them (or those it had at
#' that step, if it is gone), with one trait; changes what mc_flow_sources() set, in `st`
#' @noRd
mc_flow_neutral <- function(st) {
  eval(quote({
    cells <- cf_neutral[, alive, drop = FALSE]
    z_rec <- za
    gone <- is.na(z_rec) | res <= 0
    z_rec[gone] <- z0[, alive, drop = FALSE][gone]
    zi[cells] <- z_rec[cells]
    between[cells] <- 0
    p_rec <- z_rec + sweep(matrix(e_now - ev$ref, m, k), 2, ev$b[alive], "*")
    p_imm[cells] <- p_rec[cells]
    if (isTRUE(ev$dyn)) {
      g_rec <- ga
      g_gone <- is.na(g_rec) | res <= 0
      g_rec[g_gone] <- vg0[, alive, drop = FALSE][g_gone]
      vi[cells] <- g_rec[cells]
    }
    if (isTRUE(ev$sexual)) {
      d_rec <- da
      d_gone <- is.na(d_rec) | res <= 0
      d_rec[d_gone] <- vd0[, alive, drop = FALSE][d_gone]
      d_rec[is.na(d_rec)] <- 0
      vi_d[cells] <- d_rec[cells]
    }
  }), st)
  invisible(st)
}

#' Critical rate of environmental change
#'
#' The fastest steady change of the environment that a population can follow by evolution and
#' still grow, in the model of [evolution_control()], for each species. Use it to set the
#' `trend` of [env_over_time()] relative to what the species can track, for example
#' `trend = 0.5 * min(critical_rate(evolution, traits))`.
#'
#' This is the critical rate of Bürger & Lynch (1995, eq. 10), written for the model of
#' [evolution_control()], at low density. When the environment rises by \eqn{k}{k} per step,
#' the phenotype \eqn{p = \bar z + b (E - E_0)}{p = zbar + b (E - E0)} settles at a constant
#' lag \eqn{L = E - p}{L = E - p} behind it, at which selection moves the genetic mean by
#' \eqn{(1 - b) k}{(1 - b) k} per step:
#' \deqn{L = \frac{|1 - b| \, k}{a}, \quad a = \frac{G}{g (\sigma^2 + P)},}{L = |1 - b| k / a,
#'   a = G / (g (sigma^2 + P)),}
#' with \eqn{g}{g} steps per generation. With drift, the mean of a population varies around
#' its expected value with variance \eqn{V}{V}, which follows \eqn{V' = (1 - a)^2 V +
#' G / (g N_e)}{V' = (1 - a)^2 V + G / (g Ne)} (their eq. 6b) and settles at
#' \eqn{V = G / (g N_e (1 - (1 - a)^2))}{V = G / (g Ne (1 - (1 - a)^2))}, with
#' \eqn{N_e}{Ne} = `ne_ratio` \eqn{\times}{x} `size`; \eqn{V = 0}{V = 0} with `size = Inf`. The
#' expected growth rate at the lag is \eqn{r_{max} \sqrt{\sigma^2 / V_\lambda}
#' \exp(-L^2 / (2 V_\lambda))}{r_max sqrt(sigma^2 / V_lambda) exp(-L^2 / (2 V_lambda))}, with
#' \eqn{V_\lambda = \sigma^2 + P + V}{V_lambda = sigma^2 + P + V}, and the population grows
#' while it is above 1. The critical rate is the \eqn{k}{k} at which it equals 1:
#' \deqn{k_c = \frac{a}{|1 - b|}
#'   \sqrt{2 V_\lambda \ln\left(r_{max} \sqrt{\sigma^2 / V_\lambda}\right)}.}{k_c =
#'   a / |1 - b| sqrt(2 V_lambda ln(r_max sqrt(sigma^2 / V_lambda))).}
#' With one step per generation and no plasticity it is their eq. 10, with \eqn{\sigma^2}{sigma^2}
#' as their \eqn{\omega^2}{omega^2}, \eqn{r_{max}}{r_max} as their \eqn{B}{B} and no
#' fluctuation of the optimum. Plasticity is not in their model: here it reduces the change that
#' evolution must follow to \eqn{(1 - b) k}{(1 - b) k}. The rate is 0 when the population cannot
#' grow even at the optimum, and `Inf` when plasticity follows the environment exactly
#' (\eqn{b = 1}{b = 1}) or the niche is infinitely wide. The variance \eqn{V}{V} lowers the peak
#' of the expected growth rate and widens it, so \eqn{k_c}{k_c} rises with \eqn{V}{V} when
#' \eqn{r_{max} \sqrt{\sigma^2 / V_\lambda} > e^{1/2}}{r_max sqrt(sigma^2 / V_lambda) > e^(1/2)}
#' and falls otherwise. As Bürger & Lynch (1995) show, a
#' finite population can still go extinct below this rate, by demographic stochasticity and
#' the loss of genetic variance, which this model keeps constant unless `mutation_var` is set.
#'
#' Diniz-Filho & Bini (2019) use this maximum sustainable evolutionary rate as the quantity to
#' compare with the rate of climate change.
#'
#' @param evolution Settings from [evolution_control()] with one trait.
#' @param traits Traits of the species, from [species_traits()]: their `sigma` (niche breadth)
#'   and `r_max`.
#' @param size Census size of the population, for the drift of its mean: one number greater than
#'   0, or `Inf` (the default) for no drift. Without drift (`ne_ratio = Inf`), `size` does not
#'   matter.
#' @return Named numeric vector, the critical rate of each species in units of the environment
#'   per step.
#' @references Diniz-Filho, J. A. F., & Bini, L. M. (2019). Will life find a way out?
#'   Evolutionary rescue and Darwinian adaptation to climate change. *Perspectives in Ecology
#'   and Conservation*, 17, 117--121. \doi{10.1016/j.pecon.2019.06.001}
#'
#'   Bürger, R., & Lynch, M. (1995). Evolution and extinction in a changing environment: a
#'   quantitative-genetic analysis. *Evolution*, 49, 151--163.
#'   \doi{10.1111/j.1558-5646.1995.tb05967.x}
#' @family simulate metacommunities
#' @examples
#' tr <- species_traits(3)
#' ev <- evolution_control(genetic_var = 4, env_var = 1, ne_ratio = 0.5)
#' critical_rate(ev, tr)
#' # with the drift of the mean in populations of 50
#' critical_rate(ev, tr, size = 50)
#' @export
critical_rate <- function(evolution, traits, size = Inf) {
  if (!inherits(evolution, "mc_evolution")) {
    stop("`evolution` is not an object from `evolution_control()`", call. = FALSE)
  }
  if (!is.null(evolution$loci) || is_covariance(evolution$genetic_var) ||
        is_covariance(evolution$env_var)) {
    stop("`critical_rate()` needs `evolution` with one trait and without `loci`",
         call. = FALSE)
  }
  traits <- as_traits(traits)
  k <- nrow(traits)
  each <- function(name) evolution_each(evolution[[name]], k, rownames(traits), name)
  g_var <- each("genetic_var")
  p_var <- g_var + each("env_var")
  b <- each("plasticity")
  check_number(size, "size", lower = 0, open = c(TRUE, FALSE), finite = FALSE)
  sigma2 <- traits$sigma^2
  width <- sigma2 + p_var
  per <- evolution$steps_per_generation
  a <- g_var / (per * width)
  # variance of the mean among populations at the balance of drift and selection
  ne <- evolution$ne_ratio * size
  v_mean <- if (is.finite(ne)) ifelse(a > 0, g_var / (per * ne * (1 - (1 - a)^2)), 0) else 0
  v_lambda <- width + v_mean
  peak <- traits$r_max * ifelse(is.finite(sigma2), sqrt(sigma2 / v_lambda), 1)
  out <- a / abs(1 - b) * sqrt(2 * v_lambda * log(pmax(peak, 1)))
  out[!is.finite(sigma2) | b == 1] <- Inf
  out[peak <= 1] <- 0
  out[is.nan(out)] <- 0
  stats::setNames(out, rownames(traits))
}
