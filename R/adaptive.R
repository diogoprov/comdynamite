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
#' cannot be reached; and neither is a repeller. Without an interior singular strategy,
#' selection is directional and the trait evolves to a limit of `range`.
#'
#' @param fitness A function of the trait of the mutant (`invader`, a number) and of the
#'   residents (`resident`, a number), in that order, returning the invasion fitness. It should
#'   return `NA` where the resident population cannot persist.
#' @param range The range of the trait, two numbers.
#' @param n The number of trait values on the grid of the PIP and of the selection gradient.
#' @param h The step of the numerical derivatives, as a fraction of the width of `range`.
#' @return A list of class `adaptive_dynamics` with `pip` (a data frame with `resident`,
#'   `invader` and `fitness`), `gradient` (a data frame with `resident` and `gradient`),
#'   `singular` (a data frame with the singular strategies `x`, the logical columns `es` and
#'   `cs` and their `type`), `direction` (where selection leads without an interior singular
#'   strategy: `"upper"`, `"lower"` or `NA`) and `range`. Its `plot()` method draws the PIP
#'   with ggplot2: shaded where the mutant invades, with the singular strategies marked.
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
#' plot(ad)
#' @export
adaptive_dynamics <- function(fitness, range = c(0, 1), n = 101, h = 1e-4) {
  cite_method("adaptive_dynamics")
  if (!is.function(fitness)) stop("`fitness` must be a function", call. = FALSE)
  if (!is.numeric(range) || length(range) != 2 || anyNA(range) || range[1] >= range[2]) {
    stop("`range` must be two increasing numbers", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1 || n < 5) {
    stop("`n` must be a number of at least 5", call. = FALSE)
  }
  if (!is.numeric(h) || length(h) != 1 || h <= 0 || h >= 0.1) {
    stop("`h` must be a small positive number", call. = FALSE)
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
  inner <- grid[-c(1, n)]
  gr <- vapply(inner, grad, numeric(1))
  gradient <- data.frame(resident = inner, gradient = gr)
  left <- gr[-length(gr)]
  right <- gr[-1]
  before <- c(NA, gr[-c(length(gr) - 1, length(gr))])
  # a sign change between two grid values, or a zero on the grid between opposite signs
  ok <- which(!is.na(left) & !is.na(right) &
                (left * right < 0 | (left == 0 & !is.na(before) & before * right < 0)))
  xs <- vapply(ok, function(i) {
    if (left[i] == 0) return(inner[i])
    stats::uniroot(grad, inner[c(i, i + 1)], tol = step / 10)$root
  }, numeric(1))
  singular <- data.frame(x = xs, es = vapply(xs, curv, numeric(1)) < 0,
                         cs = vapply(xs, function(x) (grad(x + step) - grad(x - step)) / (2 * step),
                                     numeric(1)) < 0)
  singular$type <- ifelse(singular$es & singular$cs, "CSS",
                          ifelse(singular$cs, "branching point",
                                 ifelse(singular$es, "Garden of Eden", "repeller")))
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
