#' Adaptive dynamics of a single trait
#'
#' @description
#' **Experimental.** Analyses the evolution of a continuous trait by small mutations with the
#' tools of adaptive dynamics (Geritz et al. 1998), from an invasion fitness given by the user:
#' the per-capita growth rate of a rare mutant with trait \eqn{y} in a population of residents
#' with trait \eqn{x} at their ecological equilibrium, \eqn{W(y, x)}, with \eqn{W(x, x) = 0}.
#' The function computes the pairwise invasibility plot (PIP), the selection gradient
#' \eqn{D(x) = \partial W(y, x) / \partial y}{D(x) = dW(y, x)/dy} at \eqn{y = x}, and the singular
#' strategies \eqn{x^*}{x*} where \eqn{D(x^*) = 0}{D(x*) = 0}. Each singular strategy is
#' classified by two conditions: evolutionary stability (ES, no nearby mutant can invade, so
#' \eqn{\partial^2 W / \partial y^2 < 0}{d2W/dy2 < 0}) and convergence stability (CS, nearby
#' residents evolve towards it, so \eqn{dD / dx < 0}{dD/dx < 0}). A strategy that is both is a
#' continuously stable strategy (CSS), the end point of evolution; CS without ES is a branching
#' point, where the population splits into two; ES without CS is a "Garden of Eden" that
#' cannot be reached; and neither is a repeller. When one of the two derivatives is zero the
#' strategy is reported as degenerate (see Conventions). Without an interior singular strategy,
#' selection is directional and the trait evolves to a limit of `range`.
#'
#' @details
#' **Equations.** With \eqn{W(y, x)} the invasion fitness and \eqn{s} the step of the
#' derivatives (`h` times the width of `range`), the function computes by central differences
#' \deqn{D(x) = \frac{W(x + s, x) - W(x - s, x)}{2 s}, \quad
#'   E(x) = \frac{W(x + s, x) - 2 W(x, x) + W(x - s, x)}{s^2}, \quad
#'   C(x) = \frac{D(x + s) - D(x - s)}{2 s},}{D(x) = (W(x + s, x) - W(x - s, x)) / (2 s),
#'   E(x) = (W(x + s, x) - 2 W(x, x) + W(x - s, x)) / s^2, C(x) = (D(x + s) - D(x - s)) / (2 s),}
#' the estimates of the selection gradient, of
#' \eqn{\partial^2 W / \partial y^2}{d2W/dy2} at \eqn{y = x}, and of \eqn{dD / dx}. The
#' gradient is computed on the `n - 2` inner values of the grid. A singular strategy is located
#' where \eqn{D} changes sign between two neighbouring grid values (and refined with
#' [stats::uniroot()] to a precision of \eqn{10^{-4} s}{1e-4 s}), or where \eqn{D} is exactly
#' zero on a grid value and has opposite signs half a grid interval to each side. It is ES when
#' \eqn{E(x^*) < 0}{E(x*) < 0} and CS when \eqn{C(x^*) < 0}{C(x*) < 0}.
#'
#' **Assumptions.** These are those of adaptive dynamics (Geritz et al. 1998): one scalar
#' trait; clonal inheritance; a monomorphic resident population at a point equilibrium of its
#' ecological dynamics (not a cycle); a mutant that is rare, so that its growth depends only on
#' the resident; and mutations of small effect, so that the local derivatives of \eqn{W}
#' decide the outcome. `fitness` must satisfy \eqn{W(x, x) = 0}.
#'
#' **Limits.** The derivatives are numerical, with a fixed step, so `fitness` must be smooth
#' at that scale. Singular strategies are found by a change of sign of \eqn{D} on the grid:
#' one where \eqn{D} touches zero without changing sign, or two closer than a grid interval,
#' are missed, and so is one on the limits of `range`, where the gradient is not computed. The
#' classification is local. The function does not follow the population after a branching
#' point (no dimorphic analysis), and it does not simulate the dynamics of the trait.
#'
#' **Relation to the engines.** The function is standalone by design: it takes any invasion
#' fitness as an R function and does not call the simulation engines, so none of their options
#' applies to it. The engine can supply \eqn{W}: with [trophic_control()] and
#' `deterministic = TRUE`, [mc_dynamics()] runs the resident to its equilibrium, and the
#' fitness of a mutant added at a very low density is the log of its change over one step,
#' divided by the step length (`data-raw/validation_adaptive_dynamics.R` in the source of the
#' package).
#'
#' @section Conventions:
#' Where Geritz et al. (1998) leave a choice open, or a numerical choice had to be made, the
#' function follows these conventions.
#'
#' * A mutant invades when \eqn{W > 0}, strictly; \eqn{W = 0} is drawn as failure in the PIP.
#' * ES and CS are strict inequalities with a tolerance. With
#'   \eqn{m = \max(|E|, |C|, |C - E|)}{m = max(|E|, |C|, |C - E|)} at the singular strategy
#'   (\eqn{C - E} is the mixed derivative
#'   \eqn{\partial^2 W / \partial x \partial y}{d2W/dxdy}), a derivative within `tol` times
#'   \eqn{m} of zero has no sign: `es` or `cs` is then `NA` and the `type` is `"degenerate"`,
#'   because the second derivatives do not decide the case and the classification of Geritz et
#'   al. (1998) does not apply. Otherwise ES is \eqn{E < 0} and CS is \eqn{C < 0}. `tol = 0`
#'   treats only exact zeros as degenerate. With `h` much smaller than its default, rounding
#'   errors of the order of \eqn{10^{-16} \max|W| / s^2}{1e-16 max|W| / s^2} in \eqn{E} can
#'   exceed the tolerance.
#' * CS is taken from the numerical derivative of \eqn{D} along the trait, not from the sum of
#'   \eqn{\partial^2 W / \partial y^2}{d2W/dy2} and the mixed derivative; the two are equal
#'   for a smooth \eqn{W}.
#' * The analysis is deterministic and static: it gives the direction of selection and the
#'   kind of each singular strategy, not the speed of evolution, which in the canonical
#'   equation of adaptive dynamics also depends on mutation and population size.
#' * `fitness` is given by the user, and `NA` means that the resident cannot persist at that
#'   trait value. Such values are left out of the gradient and drawn apart in the PIP.
#' * \eqn{W(x, x) = 0} is checked on the grid: the function warns, and continues, when
#'   \eqn{|W(x, x)|} exceeds `tol` times the largest \eqn{|W|} of the PIP, since a fitness
#'   obtained by simulation is zero only approximately.
#' * `h` is relative to the width of `range`, so that the same value suits traits on any
#'   scale. All evaluations stay inside `range`, which requires `h` below `1 / (2 * (n - 1))`.
#' * `direction` is `"upper"` or `"lower"` only when the gradient has one sign on the whole
#'   grid where it is defined. It is `NA` when a singular strategy was found, and also when
#'   the gradient changes sign or is zero somewhere without a singular strategy being
#'   detected (for instance across a gap of `NA`).
#'
#' @param fitness A function of the trait of the mutant (`invader`, a number) and of the
#'   residents (`resident`, a number), in that order, returning the invasion fitness, one
#'   number. It must take two arguments, be zero when the two are equal, and return `NA`
#'   where the resident population cannot persist.
#' @param range The range of the trait: two finite, increasing numbers.
#' @param n The number of trait values on the grid of the PIP and of the selection gradient:
#'   a whole number of at least 5. The PIP takes `n^2` evaluations of `fitness`.
#' @param h The step of the numerical derivatives, as a fraction of the width of `range`:
#'   above 0, below 0.1 and below `1 / (2 * (n - 1))`.
#' @param tol The relative tolerance below which a second derivative, or \eqn{W(x, x)}, counts
#'   as zero (see Conventions): at least 0 and below 1.
#' @return A list of class `adaptive_dynamics` with `pip` (a data frame with `resident`,
#'   `invader` and `fitness`), `gradient` (a data frame with `resident` and `gradient`, on the
#'   inner values of the grid), `singular` (a data frame with the singular strategies `x`, the
#'   logical columns `es` and `cs`, `NA` when the derivative is zero within the tolerance,
#'   their `type`, one of `"CSS"`, `"branching point"`, `"Garden of Eden"`, `"repeller"` or
#'   `"degenerate"`, and the derivatives `curvature`, \eqn{E}, and `convergence`, \eqn{C}),
#'   `direction` (where selection leads without an interior singular strategy: `"upper"`,
#'   `"lower"` or `NA`) and `range`. Its `plot()` method draws the PIP with ggplot2: shaded
#'   where the mutant invades, with the singular strategies marked.
#' @references Geritz, S. A. H., Kisdi, E., Meszena, G., & Metz, J. A. J. (1998).
#'   Evolutionarily singular strategies and the adaptive growth and branching of the
#'   evolutionary tree. *Evolutionary Ecology*, 12, 35--57. \doi{10.1023/A:1006554906681}
#'
#'   Guariento, R. D., Meirelles-Pereira, F., da Rocha Gripp, A., Santangelo, J. M.,
#'   Carneiro, L. S., & Caliman, A. (2026). Defense-competition trade-offs shape prey
#'   eco-evolutionary dynamics across environmental gradients. *Ecology*, 107, e70518.
#'   \doi{10.1002/ecy.70518}
#' @family simulate metacommunities
#' @examples
#' # A prey that allocates x between consumption of a resource (g x) and defence against a
#' # predator (vulnerability f x^2), as in Guariento et al. (2026): the invasion fitness of a
#' # mutant y in the equilibrium of a resident x with the resource and, where it persists, the
#' # predator
#' p <- list(dN = 0.3, dP = 0.2, f = 4, g = 5, eN = 0.1, eP = 0.1, lambda = 1, K = 10, a = 2)
#' fitness <- function(invader, resident) {
#'   with(p, {
#'     N <- dP / (eP * f * resident^a)
#'     R <- K - g * resident * N / lambda
#'     P <- (eN * g * resident * R - dN) / (f * resident^a)
#'     if (R <= 0 || P <= 0) {
#'       R <- dN / (eN * g * resident)
#'       P <- 0
#'     }
#'     if (R >= K) return(NA)
#'     eN * g * invader * R - f * invader^a * P - dN
#'   })
#' }
#' ad <- adaptive_dynamics(fitness, range = c(0.05, 1))
#' ad
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(ad)
#' @export
adaptive_dynamics <- function(fitness, range = c(0, 1), n = 101, h = 1e-4, tol = 1e-6) {
  cite_method("adaptive_dynamics")
  if (!is.function(fitness)) stop("`fitness` must be a function", call. = FALSE)
  fm <- formals(args(fitness))
  if (!"..." %in% names(fm)) {
    required <- sum(vapply(seq_along(fm), function(i) identical(fm[[i]], quote(expr = )),
                           logical(1)))
    if (length(fm) < 2 || required > 2) {
      stop("`fitness` must take two arguments, the trait of the invader and of the resident",
           call. = FALSE)
    }
  }
  if (!is.numeric(range) || length(range) != 2 || !all(is.finite(range)) ||
        range[1] >= range[2]) {
    stop("`range` must be two finite, increasing numbers", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || n < 5 || n != round(n)) {
    stop("`n` must be a whole number of at least 5", call. = FALSE)
  }
  if (!is.numeric(h) || length(h) != 1 || !is.finite(h) || h <= 0 || h >= 0.1) {
    stop("`h` must be a number above 0 and below 0.1", call. = FALSE)
  }
  if (h >= 1 / (2 * (n - 1))) {
    stop("`h` must be below 1 / (2 * (n - 1)), so that the derivatives stay inside `range`",
         call. = FALSE)
  }
  if (!is.numeric(tol) || length(tol) != 1 || !is.finite(tol) || tol < 0 || tol >= 1) {
    stop("`tol` must be a number of at least 0 and below 1", call. = FALSE)
  }
  w <- function(y, x) {
    v <- fitness(y, x)
    if (length(v) != 1 || !(is.numeric(v) || is.na(v))) {
      stop("`fitness` must return one number", call. = FALSE)
    }
    as.numeric(v)
  }
  step <- h * diff(range)
  grad <- function(x) (w(x + step, x) - w(x - step, x)) / (2 * step)
  curv <- function(x) (w(x + step, x) - 2 * w(x, x) + w(x - step, x)) / step^2
  grid <- seq(range[1], range[2], length.out = n)
  pip <- expand.grid(resident = grid, invader = grid)
  pip$fitness <- mapply(w, pip$invader, pip$resident)
  # W(x, x) = 0 is part of the definition of an invasion fitness: warn when it does not hold
  self <- abs(pip$fitness[pip$resident == pip$invader])
  if (any(self > tol * max(c(0, abs(pip$fitness)), na.rm = TRUE), na.rm = TRUE)) {
    warning("`fitness` is not zero when the invader equals the resident (largest |W(x, x)| = ",
            signif(max(self, na.rm = TRUE), 3), "): the residents may not be at equilibrium",
            call. = FALSE)
  }
  inner <- grid[-c(1, n)]
  gr <- vapply(inner, grad, numeric(1))
  gradient <- data.frame(resident = inner, gradient = gr)
  left <- gr[-length(gr)]
  right <- gr[-1]
  # a sign change between two neighbouring grid values, refined by root finding
  cross <- which(!is.na(left) & !is.na(right) & left * right < 0)
  xs <- vapply(cross, function(i) {
    stats::uniroot(grad, inner[c(i, i + 1)], tol = step * 1e-4)$root
  }, numeric(1))
  # a zero exactly on a grid value, the first and last inner values included: a singular
  # strategy if the gradient has opposite signs half a grid interval to each side
  half <- (grid[2] - grid[1]) / 2
  zero <- inner[which(gr == 0)]
  zero <- zero[vapply(zero, function(x) isTRUE(grad(x - half) * grad(x + half) < 0),
                      logical(1))]
  xs <- sort(c(xs, zero))
  e <- vapply(xs, curv, numeric(1))
  cs <- vapply(xs, function(x) (grad(x + step) - grad(x - step)) / (2 * step), numeric(1))
  # a second derivative within `tol` of zero, relative to the largest of the second
  # derivatives of W, has no sign: the case is degenerate
  small <- tol * pmax(abs(e), abs(cs), abs(cs - e))
  sign_of <- function(v) ifelse(abs(v) <= small, NA, v < 0)
  singular <- data.frame(x = xs, es = as.logical(sign_of(e)), cs = as.logical(sign_of(cs)))
  singular$type <- ifelse(is.na(singular$es) | is.na(singular$cs), "degenerate",
                          ifelse(singular$es & singular$cs, "CSS",
                                 ifelse(singular$cs, "branching point",
                                        ifelse(singular$es, "Garden of Eden", "repeller"))))
  singular$curvature <- e
  singular$convergence <- cs
  direction <- NA_character_
  if (!nrow(singular) && any(!is.na(gr))) {
    g <- gr[!is.na(gr)]
    if (all(g > 0)) direction <- "upper"
    if (all(g < 0)) direction <- "lower"
  }
  structure(list(pip = pip, gradient = gradient, singular = singular, direction = direction,
                 range = range),
            class = "adaptive_dynamics")
}

#' @export
print.adaptive_dynamics <- function(x, digits = 3, ...) {
  cat("Adaptive dynamics (experimental) on", paste(format(x$range, digits = digits),
                                                  collapse = " to "), "\n")
  if (nrow(x$singular)) {
    for (i in seq_len(nrow(x$singular))) {
      cat(sprintf("singular strategy x* = %s: %s (ES %s, CS %s)\n",
                  format(x$singular$x[i], digits = digits), x$singular$type[i],
                  x$singular$es[i], x$singular$cs[i]))
    }
  } else if (!is.na(x$direction)) {
    cat("no interior singular strategy: selection leads to the", x$direction, "limit\n")
  } else {
    cat("no interior singular strategy\n")
  }
  invisible(x)
}

#' @export
plot.adaptive_dynamics <- function(x, colour = "#0072B2", ...) {
  need_ggplot("plot() of adaptive_dynamics()")
  d <- x$pip
  d$invades <- factor(ifelse(is.na(d$fitness), "resident absent",
                             ifelse(d$fitness > 0, "mutant invades", "mutant fails")),
                      c("mutant invades", "mutant fails", "resident absent"))
  .data <- ggplot2::.data
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$resident, .data$invader)) +
    ggplot2::geom_raster(ggplot2::aes(fill = .data$invades)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, colour = "grey30", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = c("mutant invades" = colour, "mutant fails" = "white",
                                          "resident absent" = "grey85"),
                               name = NULL, drop = FALSE) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::labs(x = "Trait of the resident", y = "Trait of the mutant") +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")
  if (nrow(x$singular)) {
    p <- p + ggplot2::geom_point(data = x$singular, ggplot2::aes(.data$x, .data$x),
                                 shape = 21, fill = "white", colour = "black", size = 3) +
      ggplot2::labs(subtitle = paste0("x* = ", format(x$singular$x, digits = 3), " (",
                                      x$singular$type, ")", collapse = "; "))
  }
  p
}
