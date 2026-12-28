# Validation of adaptive_dynamics() against the singular strategies of the defence-competition
# trade-off of Guariento et al. (2026, Ecology 107: e70518, doi:10.1002/ecy.70518), with the
# invasion fitness computed by the engine. Their model is a diamond web with a logistic resource
# R, prey and one predator P, with linear responses: a prey with allocation x consumes R at rate
# g x and is attacked by P at rate f x^alpha. Parameters of their Table S1: d_N 0.3, d_P 0.2, f 4,
# g 5, e_N = e_P = 0.1, lambda 1 and r = lambda K. The invasion fitness of a mutant y in a
# resident x is obtained from the deterministic mode of trophic_control(): the resident, the
# resource and the predator are run to equilibrium (500 time units in steps of 0.01, without
# immigration), the mutant is added at a density of 1e-10, and its fitness is the log of its
# change over one step divided by the step length. Their analytic singular strategies, from
# their eqns (solved in closed form for alpha = 2), are x* = 0.739, 0.370, 0.1845 and 0.074 at
# K = 5, 10, 20 and 50, and x = 1 (directional selection) for alpha = 0.5 and 1.
#
# Criteria fixed before running:
#   A1 with alpha = 2, adaptive_dynamics() finds a single singular strategy at each K, within
#      0.01 of the analytic x*, classified as a CSS (their ESS and convergence-stable strategy);
#   A2 with alpha = 0.5 and 1, it finds no interior singular strategy at any K, and selection
#      leads to the upper limit of x.
#
# Result: A2 passed; A1 failed, the engine placed x* about 0.015 above the analytic value at
# every K (0.756, 0.386, 0.201 and 0.089). Post hoc, after that failure: the resource grew by a
# Beverton-Holt step with r = 1 + lambda K dt and alpha = lambda dt, which approximates the
# logistic only when lambda K dt is small (0.1 at K = 10), so the equilibrium of R was too low
# (2.81 against 3.24 at K = 10 and x = 0.37). The Beverton-Holt step with r = exp(lambda K dt)
# and alpha = (r - 1) / K is the exact solution of the logistic over a step; A1 and A2 are
# rerun with it (exact = TRUE) and reported as post hoc.
#
# Round 2, criteria fixed on 2026-12-20 before its run (E4 of the article on experimental
# functions, which does not count a post hoc pass). The exact one-step solution of the logistic
# for the resource (exact = TRUE) is the only encoding, at carrying capacities not used before,
# K = 7.5, 15, 30 and 40. With alpha = 2 the singular strategy of their model is x* = 3.7 / K
# (0.4933, 0.2467, 0.1233 and 0.0925): this closed form is our derivation from the invasion
# fitness, D(x) = 0 giving x* = (2 d_N / (e_N g) + g d_P / (e_P f lambda)) / K, and it agrees
# with the values above at K = 5 to 50 up to their rounding.
#   A1' with alpha = 2, adaptive_dynamics() with the fitness from the engine (range 0.02 to 1,
#       n = 50) finds a single singular strategy at each K, within 0.005 of x* = 3.7 / K,
#       classified as a CSS;
#   A2' with alpha = 0.5 and 1, it finds no interior singular strategy at any of these K, and
#       selection leads to the upper limit of x.
# A warning of adaptive_dynamics() that W(x, x) is not zero within its tolerance is recorded
# and does not fail A1' or A2'. The first run above stays reported as it is.
#
# Result of round 2 (run on 2026-12-20): A1' and A2' passed. With alpha = 2, x* = 0.4974,
# 0.2508, 0.1276 and 0.0968 at K = 7.5, 15, 30 and 40, all CSS, about 0.004 above 3.7 / K at
# every K; with alpha = 0.5 and 1, no interior singular strategy and selection to the upper
# limit. adaptive_dynamics() warned in 11 of 12 runs that W(x, x) was not zero (largest
# 1e-4 to 0.058), recorded as the criteria require.
#
# Run again on 2026-12-27 with the code of 1.0.0 after the fix for a consumer without prey
# (PR #354): both rounds identical() to the saved results.
#
# Run from the root of the package: Rscript data-raw/validation_adaptive_dynamics.R, or with
# the argument round2 for the second round only.
library(comdynamite)
options(comdynamite.cite = FALSE)
p <- list(dN = 0.3, dP = 0.2, f = 4, g = 5, eN = 0.1, eP = 0.1, lambda = 1)
dt <- 0.01
sp <- c("R", "resident", "mutant", "P")

ad_model <- function(x, K, a, exact = FALSE) {
  att <- matrix(0, 4, 4, dimnames = list(sp, sp))
  att[2:3, "R"] <- p$g * x
  att["P", 2:3] <- p$f * x^a
  eff <- att * 0
  eff[2:3, "R"] <- p$eN
  eff["P", 2:3] <- p$eP
  alpha <- matrix(0, 4, 4)
  r0 <- if (exact) exp(p$lambda * K * dt) else 1 + p$lambda * K * dt
  alpha[1, 1] <- if (exact) (r0 - 1) / K else p$lambda * dt
  list(r = matrix(c(r0, 1, 1, 1), 1), alpha = alpha,
       trophic = trophic_control(att, efficiency = eff, mortality = c(0, p$dN, p$dN, p$dP),
                                 step_length = dt, deterministic = TRUE, threshold = 1e-14))
}
ad_run <- function(m, start, n) {
  mc_dynamics(m$r, m$alpha, dispersal = 0, n_steps = n, seed_steps = integer(0),
              initial = start, species = sp, trophic = m$trophic)$abundance
}

# invasion fitness from the engine, with the equilibria of the residents kept in a cache
engine_fitness <- function(K, a, exact = FALSE) {
  cache <- new.env()
  function(invader, resident) {
    key <- format(resident, digits = 12)
    if (is.null(cache[[key]])) {
      start <- matrix(c(K, 1, 0, 1), 1, dimnames = list(NULL, sp))
      cache[[key]] <- ad_run(ad_model(c(resident, resident), K, a, exact), start, 50000)
    }
    eq <- cache[[key]]
    if (eq[, "resident"] <= 0) return(NA)
    eq[, "mutant"] <- 1e-10
    out <- ad_run(ad_model(c(resident, invader), K, a, exact), eq, 1)
    log(out[, "mutant"] / 1e-10) / dt
  }
}

analytic <- c("5" = 0.739, "10" = 0.37, "20" = 0.1845, "50" = 0.074)

validate <- function(exact, Ks = c(5, 10, 20, 50), x_star = analytic, tolerance = 0.01) {
  grid <- expand.grid(K = Ks, alpha = c(0.5, 1, 2))
  res <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    adaptive_dynamics(engine_fitness(grid$K[i], grid$alpha[i], exact), range = c(0.02, 1),
                      n = 50)
  }, mc.cores = max(1, parallel::detectCores() - 2))
  tab <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    s <- res[[i]]$singular
    data.frame(grid[i, ], n_singular = nrow(s),
               x_star = if (nrow(s)) paste(signif(s$x, 4), collapse = ", ") else NA,
               type = if (nrow(s)) paste(s$type, collapse = ", ") else NA,
               direction = res[[i]]$direction,
               analytic = if (grid$alpha[i] == 2) x_star[[as.character(grid$K[i])]] else 1)
  }))
  two <- tab[tab$alpha == 2, ]
  A1 <- all(two$n_singular == 1) && all(abs(as.numeric(two$x_star) - two$analytic) < tolerance) &&
    all(two$type == "CSS")
  A2 <- all(tab$n_singular[tab$alpha < 2] == 0) && all(tab$direction[tab$alpha < 2] == "upper")
  list(table = tab, criteria = c(A1 = A1, A2 = A2), pip = lapply(res, `[[`, "pip"), grid = grid)
}

if (sys.nframe() == 0 && identical(commandArgs(TRUE)[1], "round2")) {
  Ks <- c(7.5, 15, 30, 40)
  round2 <- withCallingHandlers(
    validate(TRUE, Ks, stats::setNames(3.7 / Ks, Ks), tolerance = 0.005),
    warning = function(w) {
      message("warning recorded: ", conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  names(round2$criteria) <- c("A1'", "A2'")
  print(round2$table, row.names = FALSE)
  print(round2$criteria)
  saveRDS(round2, "data-raw/validation_adaptive_dynamics_round2.rds", version = 2)
} else if (sys.nframe() == 0) {
  pre <- validate(FALSE)
  print(pre$table, row.names = FALSE)
  print(pre$criteria)
  post <- validate(TRUE)
  cat("\npost hoc, exact logistic step for the resource\n")
  print(post$table, row.names = FALSE)
  print(post$criteria)
  saveRDS(list(preregistered = pre, post_hoc = post),
          "data-raw/validation_adaptive_dynamics.rds", version = 2)
}
