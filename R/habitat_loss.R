#' prepares, in the frame `st` of mc_dynamics(), the sites lost through `habitat_time`:
#' `hab_time`, a function of the step that returns the sites lost at that step (a logical vector
#' with one value per site), or NULL when every site is habitat at every step
#' @noRd
mc_setup_habitat_loss <- function(st) {
  given <- if (exists("habitat_time", envir = st, inherits = FALSE)) st$habitat_time
  st$hab_time <- habitat_by_step(given, st$m, st$n_steps)
  st$hab_lost <- NULL
  invisible(st)
}

#' the sites lost at each step from `habitat_time` (a logical matrix of sites x steps, or a
#' function of the step that returns one value per site; TRUE where the site is habitat): a
#' function of the step that returns TRUE for the sites lost, checked once for a matrix and at
#' every step for a function; NULL without `habitat_time`
#' @noRd
habitat_by_step <- function(habitat_time, m, n_steps) {
  if (is.null(habitat_time)) return(NULL)
  if (is.function(habitat_time)) {
    return(function(step) !habitat_sites(habitat_time(step), m, step))
  }
  ok <- is.matrix(habitat_time) && (is.logical(habitat_time) || is.numeric(habitat_time))
  if (!ok || nrow(habitat_time) != m || ncol(habitat_time) < n_steps) {
    stop("`habitat_time` must be a logical matrix with one row per site (", m, ") and one ",
         "column per step (", n_steps, "), or a function of the step", call. = FALSE)
  }
  lost <- !habitat_values(habitat_time[, seq_len(n_steps), drop = FALSE])
  if (!any(lost)) return(NULL)
  function(step) lost[, step]
}

#' the habitat of the sites at one step, from a function `habitat_time`: checked to be one
#' logical value (or 0 or 1) per site (`m`)
#' @noRd
habitat_sites <- function(x, m, step) {
  if (!(is.logical(x) || is.numeric(x)) || length(x) != m) {
    stop("`habitat_time` must return one value per site (", m, "), TRUE where the site is ",
         "habitat; at step ", step, " it did not", call. = FALSE)
  }
  habitat_values(x)
}

#' logical habitat from TRUE/FALSE or 1/0 values, with no NA
#' @noRd
habitat_values <- function(x) {
  if (anyNA(x) || (is.numeric(x) && !all(x %in% c(0, 1)))) {
    stop("`habitat_time` must hold TRUE or FALSE (or 1 or 0), with no NA", call. = FALSE)
  }
  out <- as.logical(x)
  dim(out) <- dim(x)
  out
}

#' at the start of a step, in the state `st`: the sites lost at this step (`hab_lost`, NULL
#' when none)
#' @noRd
mc_habitat_step <- function(st) {
  lost <- st$hab_time(st$step)
  st$hab_lost <- if (any(lost)) lost
  invisible(st)
}

#' the immigrants into lost sites die on the way: sets `imm` to 0 there, in the state `st`
#' @noRd
mc_habitat_arrivals <- function(st) {
  eval(quote({
    imm <- imm * !hab_lost
  }), st)
  invisible(st)
}

#' at the end of a step, the populations (and the dormant banks) of the lost sites are gone,
#' in the state `st`
#' @noRd
mc_habitat_losses <- function(st) {
  eval(quote({
    n[hab_lost, ] <- 0L
    if (!is.null(bank)) {
      bank[hab_lost, ] <- 0
      if (!is.null(bank_z)) mc_bank_lost(environment())
    }
  }), st)
  invisible(st)
}

#' the destinations open to emigrants with habitat selection: those open so far (`open_to`, all
#' when `NULL`) that are not lost at this step
#' @noRd
habitat_open <- function(open_to, hab_lost, k) {
  if (is.null(open_to)) open_to <- matrix(TRUE, length(hab_lost), k)
  open_to & !hab_lost
}
