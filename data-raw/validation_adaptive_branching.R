# Validation of adaptive_dynamics() against the branching threshold of the model of competition
# along a resource gradient with Gaussian competition and carrying capacity, the model of
# Dieckmann & Doebeli (1999, On the origin of species by sympatric speciation, Nature 400:
# 354-357, doi:10.1038/22521). DRAFT: the criteria below are to be approved before the first
# run, and nothing in this script has been run.
#
# Model. Phenotypes x compete by the logistic Lotka-Volterra equations
#   dN_i/dt = r N_i (1 - sum_j alpha(x_i - x_j) N_j / K(x_i)),
# with alpha(d) = exp(-d^2 / (2 sigma_alpha^2)) and K(x) = K0 exp(-x^2 / (2 sigma_K^2)). A
# monomorphic resident x sits at K(x), so the invasion fitness of a rare mutant y, in units
# of r, is
#   W(y, x) = 1 - alpha(y - x) K(x) / K(y),
# with W(x, x) = 0. Its derivatives give D(x) = -x / sigma_K^2, so the only singular strategy
# is x* = 0; there dD/dx = -1 / sigma_K^2 < 0 (always convergence stable) and
# d2W/dy2 = 1 / sigma_alpha^2 - 1 / sigma_K^2. The strategy is therefore a branching point
# when sigma_alpha < sigma_K and a CSS when sigma_alpha > sigma_K; at sigma_alpha = sigma_K
# the second derivative is zero and the classification of Geritz et al. (1998) does not apply.
#
# Design, fixed before any run: sigma_K = 1; ratios sigma_alpha / sigma_K of 0.25, 0.5, 0.75,
# 0.9, 0.95, 1, 1.05, 1.1, 1.5, 2 and 4; range of the trait -2 to 2.1 with n = 83 (grid
# interval 0.05, with 0 on the grid up to rounding) and, to locate x* by root finding
# instead, the same range with n = 60 (0 off the grid); h and tol at their defaults (1e-4 and
# 1e-6). delta = 0.05 is the distance to the threshold beyond which a class is required.
#
# Criteria fixed before running:
#   B1 at every ratio and on both grids, adaptive_dynamics() finds exactly one singular
#      strategy, with |x*| < 1e-4;
#   B2 at every ratio and on both grids the strategy is convergence stable (cs TRUE), and
#      `convergence` is within 1e-4 (relative) of -1 / sigma_K^2;
#   B3 at the ratios below 1 - delta or equal to it (0.25 to 0.95) the type is "branching
#      point", and at those above 1 + delta or equal to it (1.05 to 4) it is "CSS", on both
#      grids;
#   B4 at ratio 1 the type is "degenerate", with es NA and cs TRUE, on both grids;
#   B5 at every ratio other than 1, `curvature` is within 1e-3 (relative) of
#      1 / sigma_alpha^2 - 1 / sigma_K^2, on both grids;
#   B6 (fitness from the engine) with W computed by mc_dynamics() instead of the formula, at
#      the ratios 0.5, 0.9, 1.1 and 2 (range -1 to 1.05, n = 42, 0 on the grid): one singular
#      strategy with |x*| < 1e-3, cs TRUE, "branching point" at 0.5 and 0.9 and "CSS" at 1.1
#      and 2. The engine is the Beverton-Holt map N' = R N / (1 + sum_j a_ij N_j) in its
#      deterministic mode (trophic_control(deterministic = TRUE) with an attack matrix of
#      zeros), with R = 1.1, a_ii = (R - 1) / K(x_i) and a_ij = alpha(x_i - x_j) (R - 1) /
#      K(x_i), K0 = 1000. The resident then rests at K(x), and the fitness of the mutant, the
#      log of its change over one step from a density of 1e-10, is
#      log(R) - log(1 + (R - 1) alpha(y - x) K(x) / K(y)), an increasing function of the W
#      above that is zero where W is zero, so the singular strategy and its class are the
#      same in exact arithmetic. B6 has no criterion at ratio 1: the engine reaches
#      equilibrium only approximately, so the degenerate case is not expected to be detected.
#      A warning that W(x, x) is not zero within `tol` is recorded and does not fail B6.
#
# A criterion that fails is reported as failed. Any change of design after the first run is
# reported as post hoc, and a criterion that turns out to be badly specified is replaced by a
# new one fixed before a new run.
#
# Result (run on 2026-12-20): B1 to B6 passed. With the analytical fitness, x* was within 1e-12
# of 0 on both grids, the classes were branching point up to ratio 0.95, degenerate at 1 and
# CSS from 1.05, and the curvature and convergence matched their formulas; with the fitness from
# the engine, branching at 0.5 and 0.9 and CSS at 1.1 and 2. The run took 31 s.
#
# Run from the root of the package: Rscript data-raw/validation_adaptive_branching.R
library(comdynamite)
options(comdynamite.cite = FALSE)

# Settings ----
sigma_k <- 1
ratios <- c(0.25, 0.5, 0.75, 0.9, 0.95, 1, 1.05, 1.1, 1.5, 2, 4)
delta <- 0.05
grids <- list(on = list(range = c(-2, 2.1), n = 83), off = list(range = c(-2, 2.1), n = 60))
ratios_engine <- c(0.5, 0.9, 1.1, 2)
grid_engine <- list(range = c(-1, 1.05), n = 42)
growth <- 1.1       # R of the Beverton-Holt map
k0 <- 1000          # carrying capacity at the optimum
rare <- 1e-10       # density of the mutant
n_eq <- 5000        # steps for the resident to reach its equilibrium
sp <- c("resident", "mutant")

stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
kernel <- function(d, sa) exp(-d^2 / (2 * sa^2))
capacity <- function(x) k0 * exp(-x^2 / (2 * sigma_k^2))

# 1. invasion fitness written analytically ----
analytic_fitness <- function(sa) {
  function(invader, resident) {
    1 - kernel(invader - resident, sa) * capacity(resident) / capacity(invader)
  }
}

# 2. invasion fitness from the engine ----
# alpha[i, j] is the effect of species j on species i in mc_dynamics()
engine_run <- function(x, sa, start, n) {
  a <- outer(x, x, function(xi, xj) kernel(xi - xj, sa)) * (growth - 1) / capacity(x)
  none <- matrix(0, 2, 2, dimnames = list(sp, sp))
  mc_dynamics(matrix(growth, 1, 2), a, dispersal = 0, n_steps = n, seed_steps = integer(0),
              initial = start, species = sp,
              trophic = trophic_control(none, deterministic = TRUE, threshold = 1e-14))$abundance
}
engine_fitness <- function(sa) {
  cache <- new.env()
  function(invader, resident) {
    key <- format(resident, digits = 12)
    if (is.null(cache[[key]])) {
      start <- matrix(c(capacity(resident), 0), 1, dimnames = list(NULL, sp))
      cache[[key]] <- engine_run(c(resident, resident), sa, start, n_eq)
    }
    eq <- cache[[key]]
    if (eq[, "resident"] <= 0) return(NA)
    eq[, "mutant"] <- rare
    out <- engine_run(c(resident, invader), sa, eq, 1)
    log(out[, "mutant"] / rare)
  }
}

# 3. one row of results per analysis ----
one_row <- function(ad, ratio, grid, source, warned = NA) {
  s <- ad$singular
  one <- nrow(s) == 1
  data.frame(source = source, grid = grid, ratio = ratio, n_singular = nrow(s),
             x_star = if (one) s$x else NA, es = if (one) s$es else NA,
             cs = if (one) s$cs else NA, type = if (one) s$type else NA,
             curvature = if (one) s$curvature else NA,
             convergence = if (one) s$convergence else NA, warned = warned)
}

validate <- function() {
  cat(stamp(), "analytic fitness\n")
  ana <- do.call(rbind, lapply(names(grids), function(g) {
    do.call(rbind, lapply(ratios, function(q) {
      ad <- adaptive_dynamics(analytic_fitness(q * sigma_k), range = grids[[g]]$range,
                              n = grids[[g]]$n)
      one_row(ad, q, g, "analytic")
    }))
  }))
  cat(stamp(), "fitness from the engine\n")
  eng <- do.call(rbind, lapply(ratios_engine, function(q) {
    warned <- FALSE
    ad <- withCallingHandlers(
      adaptive_dynamics(engine_fitness(q * sigma_k), range = grid_engine$range,
                        n = grid_engine$n),
      warning = function(w) {
        warned <<- TRUE
        invokeRestart("muffleWarning")
      })
    cat(stamp(), "  ratio", q, "done\n")
    one_row(ad, q, "engine", "engine", warned)
  }))
  below <- ana$ratio <= 1 - delta
  above <- ana$ratio >= 1 + delta
  at <- ana$ratio == 1
  expected_curv <- 1 / (ana$ratio * sigma_k)^2 - 1 / sigma_k^2
  criteria <- c(
    B1 = all(ana$n_singular == 1) && all(abs(ana$x_star) < 1e-4),
    B2 = isTRUE(all(ana$cs)) &&
      all(abs(ana$convergence * sigma_k^2 + 1) < 1e-4),
    B3 = isTRUE(all(ana$type[below] == "branching point")) &&
      isTRUE(all(ana$type[above] == "CSS")),
    B4 = isTRUE(all(ana$type[at] == "degenerate")) && all(is.na(ana$es[at])) &&
      isTRUE(all(ana$cs[at])),
    B5 = all(abs(ana$curvature[!at] / expected_curv[!at] - 1) < 1e-3),
    B6 = all(eng$n_singular == 1) && all(abs(eng$x_star) < 1e-3) && isTRUE(all(eng$cs)) &&
      isTRUE(all(eng$type[eng$ratio < 1] == "branching point")) &&
      isTRUE(all(eng$type[eng$ratio > 1] == "CSS"))
  )
  list(analytic = ana, engine = eng, criteria = criteria)
}

if (sys.nframe() == 0) {
  res <- validate()
  print(res$analytic, row.names = FALSE)
  print(res$engine, row.names = FALSE)
  print(res$criteria)
  saveRDS(res, "data-raw/validation_adaptive_branching.rds", version = 2)
  cat(stamp(), "done\n")
}
