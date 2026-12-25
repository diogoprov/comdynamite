# Validation of the type II response and of interference in trophic_control(), for criterion E4
# of the article on the assessment of the functions that were experimental. The earlier
# validations of the engine with consumers (Haegeman & Loreau 2014, trophic_validation.R;
# Guariento et al. 2026, validation_guariento2026.R; McPeek et al. 2024,
# replication_mcpeek2024.R) all have linear responses, so `handling` and `interference` had
# been checked by hand calculations of one step only.
#
# Reference: the differential equations that the help page says the engine approaches with
# short steps, solved by deSolve::lsoda (relative and absolute tolerance 1e-10), software
# independent of the engine:
#   dR_j/dt = b_j R_j (B - sum_l w_jl R_l) - R_j sum_i a_ij N_i / D_i
#   dN_i/dt = N_i (sum_j e_ij a_ij N_j / D_i - m_i - sum_c a_ci N_c / D_c)
#   D_i     = 1 + sum_l a_il h_il N_l + c_i N_i
# The engine has the exact logistic step: growth rate exp(b B dt) and competition
# coefficients w (exp(b B dt) - 1) / B. Deterministic mode, one site, no dispersal,
# `threshold = 0`.
#
# With one resource and one consumer, no interference and b = 1, the equilibrium is
# R* = m / (a (e - m h)), and it loses stability by enrichment when B exceeds
#   Bc = 1 / (a h) + 2 R* = (e + m h) / (a h (e - m h)),
# the B at which R* is at the peak of the isocline of the resource, N = (B - R)(1 + a h R) / a
# (Rosenzweig & MacArthur 1963, American Naturalist 97: 209-223, doi:10.1086/282272;
# Rosenzweig 1971, Science 171: 385-387, doi:10.1126/science.171.3969.385). Bc was derived here
# from the equations; no figure or table of the two articles was compared.
#
# Criteria, fixed and committed BEFORE any run (2026-12-25):
# F1. Trajectories over 50 units of time, recorded at each unit, in three food webs: (a) one
#     resource and one consumer with a type II response, (b) the same with interference, (c)
#     two competing resources, two consumers and an omnivorous predator, with a different
#     handling time and efficiency for each link and interference in one consumer. The largest
#     difference from the equations, relative to the mean of each species in time, is below 2%
#     with dt = 0.005 and falls by a factor between 1.7 and 2.3 at each halving of dt from
#     0.02 to 0.005, as expected from a scheme of first order.
# F2. The B at which the equilibrium of the engine loses stability (largest modulus of the
#     eigenvalues of the numerical Jacobian of one step equal to 1) is within 2% of Bc with
#     dt = 0.01, and its distance from Bc falls by a factor between 1.7 and 2.3 when dt goes to
#     0.005, for each of three sets of parameters.
# F3. Paradox of enrichment, dt = 0.01, 1000 units of time from 1.2 times the equilibrium,
#     first set of parameters: with B = 0.8 Bc the engine ends within 1% of R* in the last 100
#     units, and with B = 1.3 Bc it cycles, with the minimum and the maximum of the resource
#     over the last 200 units within 5% of those of the equations.
# F4. Interference removes the cycles: at B = 1.3 Bc, the interference c at which the
#     equilibrium of the engine becomes stable is within 5% of that of the equations
#     (eigenvalues of the analytic Jacobian), with dt = 0.01.
# A criterion that fails is reported as failed; any other setting tried later is post hoc.
#
# Disclosure: in the first run F2 and F4 passed and F1 and F3 failed because of an error of this
# script, not of the engine: engine_run() read the history of species x steps as steps x
# species, so that the error in F1 did not change with dt. Only that reading was corrected; no
# criterion or setting changed.
#
# Run from the root of the package: Rscript data-raw/validation_trophic_type2.R. OUTPUT changes
# the file of results.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
output <- Sys.getenv("OUTPUT", "data-raw/validation_trophic_type2.rds")

# a food web: attack, handling and efficiency matrices, mortality, interference, growth rate
# `b` and competition `w` of basal species, carrying capacity `B`
web <- function(sp, links, m, interf, b, w, B) {
  zero <- matrix(0, length(sp), length(sp), dimnames = list(sp, sp))
  out <- list(sp = sp, a = zero, h = zero, e = zero, m = m, interf = interf, b = b, w = w, B = B)
  for (l in links) {
    out$a[l$who, l$eats] <- l$a
    out$h[l$who, l$eats] <- l$h
    out$e[l$who, l$eats] <- l$e
  }
  out$basal <- rowSums(out$a) == 0
  out
}

one_consumer <- function(p, B, interf = 0) {
  web(c("R", "N"), list(list(who = "N", eats = "R", a = p$a, h = p$h, e = p$e)),
      m = c(0, p$m), interf = c(0, interf), b = c(1, 0), w = diag(c(1, 0)), B = B)
}

engine_run <- function(g, start, dt, time, every = NULL) {
  k <- length(g$sp)
  r <- ifelse(g$basal, exp(g$b * g$B * dt), 1)
  troph <- trophic_control(g$a, handling = g$h, efficiency = g$e, mortality = g$m,
                           interference = g$interf, step_length = dt, deterministic = TRUE,
                           threshold = 0)
  steps <- round(time / dt)
  rec <- if (is.null(every)) steps else seq(round(every / dt), steps, by = round(every / dt))
  out <- mc_dynamics(matrix(r, 1), g$w * (r - 1) / g$B, dispersal = 0, n_steps = steps,
                     seed_steps = numeric(0), species = g$sp, trophic = troph,
                     initial = matrix(start, 1, dimnames = list(NULL, g$sp)),
                     record_steps = rec)
  # one site: `history` is 1 x species x steps
  t(matrix(out$history, nrow = k, dimnames = list(g$sp, NULL)))
}

ode_run <- function(g, start, times) {
  field <- function(t, n, parms) {
    d <- 1 + c((g$a * g$h) %*% n) + g$interf * n
    grow <- ifelse(g$basal, g$b * (g$B - c(g$w %*% n)), c((g$a * g$e) %*% n) / d - g$m)
    list(n * (grow - c(crossprod(g$a, n / d))))
  }
  out <- deSolve::lsoda(start, c(0, times), field, NULL, rtol = 1e-10, atol = 1e-10,
                        maxsteps = 1e5)
  out[-1, -1, drop = FALSE]
}

# equilibrium of the equations with one consumer: e a R = m (1 + a h R + c N) and
# (B - R)(1 + a h R + c N) = a N
equilibrium <- function(p, B, interf) {
  # from the first, D = e a R / m, so N = (B - R) e R / m, and R solves D = 1 + a h R + c N
  f <- function(R) p$e * p$a * R / p$m - 1 - p$a * p$h * R - interf * (B - R) * p$e * R / p$m
  R <- if (interf == 0) p$m / (p$a * (p$e - p$m * p$h)) else
    stats::uniroot(f, c(1e-9, B), tol = 1e-13)$root
  c(R, (B - R) * p$e * R / p$m)
}

# largest modulus of the eigenvalues of one step of the engine at its own equilibrium
engine_modulus <- function(p, B, interf, dt) {
  g <- one_consumer(p, B, interf)
  step <- function(n) c(engine_run(g, n, dt, dt))
  jac <- function(n) {
    vapply(1:2, function(i) {
      d <- 1e-5 * n[i] * (1:2 == i)
      (step(n + d) - step(n - d)) / (2 * sum(d))
    }, numeric(2))
  }
  n <- equilibrium(p, B, interf)
  for (i in 1:8) n <- n - solve(jac(n) - diag(2), step(n) - n)
  max(Mod(eigen(jac(n), only.values = TRUE)$values))
}

# largest real part of the eigenvalues of the equations at their equilibrium
ode_real <- function(p, B, interf) {
  n <- equilibrium(p, B, interf)
  R <- n[1]
  N <- n[2]
  D <- 1 + p$a * p$h * R + interf * N
  f_r <- p$a * (1 + interf * N) / D^2
  f_n <- -p$a * R * interf / D^2
  J <- rbind(c(B - 2 * R - N * f_r, -p$a * R / D - N * f_n), c(p$e * N * f_r, p$e * N * f_n))
  max(Re(eigen(J, only.values = TRUE)$values))
}

sets <- list(list(a = 2, h = 0.4, e = 0.5, m = 0.4), list(a = 1, h = 0.8, e = 0.6, m = 0.3),
             list(a = 4, h = 0.5, e = 0.3, m = 0.2))
critical <- function(p) (p$e + p$m * p$h) / (p$a * p$h * (p$e - p$m * p$h))

if (sys.nframe() == 0) {
  started <- Sys.time()
  p <- sets[[1]]
  webs <- list(
    a = list(g = one_consumer(p, 2), start = c(1.5, 0.3)),
    b = list(g = one_consumer(p, 2, interf = 0.6), start = c(1.5, 0.3)),
    c = list(g = web(c("R1", "R2", "N1", "N2", "P"),
                     list(list(who = "N1", eats = "R1", a = 2, h = 0.3, e = 0.5),
                          list(who = "N1", eats = "R2", a = 0.5, h = 0.6, e = 0.4),
                          list(who = "N2", eats = "R2", a = 1.8, h = 0.2, e = 0.6),
                          list(who = "P", eats = "N1", a = 1.5, h = 0.5, e = 0.4),
                          list(who = "P", eats = "N2", a = 1, h = 0.7, e = 0.5),
                          list(who = "P", eats = "R1", a = 0.3, h = 0.4, e = 0.2)),
                     m = c(0, 0, 0.3, 0.35, 0.15), interf = c(0, 0, 0.4, 0, 0),
                     b = c(1, 0.8, 0, 0, 0),
                     w = rbind(c(1, 0.4, 0, 0, 0), c(0.5, 1, 0, 0, 0), matrix(0, 3, 5)),
                     B = 2),
             start = c(1, 1, 0.3, 0.3, 0.2)))
  dts <- c(0.02, 0.01, 0.005)
  f1 <- do.call(rbind, lapply(names(webs), function(id) {
    x <- webs[[id]]
    ref <- ode_run(x$g, x$start, 1:50)
    err <- vapply(dts, function(dt) {
      max(sweep(abs(engine_run(x$g, x$start, dt, 50, 1) - ref), 2, colMeans(ref), "/"))
    }, numeric(1))
    data.frame(web = id, dt_0.02 = err[1], dt_0.01 = err[2], dt_0.005 = err[3],
               ratio1 = err[1] / err[2], ratio2 = err[2] / err[3])
  }))
  first_order <- function(x) x > 1.7 & x < 2.3
  f1$pass <- f1$dt_0.005 < 0.02 & first_order(f1$ratio1) & first_order(f1$ratio2)

  f2 <- do.call(rbind, lapply(seq_along(sets), function(i) {
    q <- sets[[i]]
    bc <- critical(q)
    eng <- vapply(c(0.01, 0.005), function(dt) {
      stats::uniroot(function(B) engine_modulus(q, B, 0, dt) - 1, bc * c(0.8, 1.2),
                     tol = 1e-8)$root
    }, numeric(1))
    data.frame(set = i, Bc = bc, dt_0.01 = eng[1], dt_0.005 = eng[2],
               relative = abs(eng[1] - bc) / bc, ratio = (eng[1] - bc) / (eng[2] - bc))
  }))
  f2$pass <- f2$relative < 0.02 & first_order(f2$ratio)

  bc <- critical(p)
  low <- one_consumer(p, 0.8 * bc)
  high <- one_consumer(p, 1.3 * bc)
  start_low <- 1.2 * equilibrium(p, 0.8 * bc, 0)
  start_high <- 1.2 * equilibrium(p, 1.3 * bc, 0)
  r_star <- equilibrium(p, bc, 0)[1]
  calm <- engine_run(low, start_low, 0.01, 1000, 0.1)[9001:10000, "R"]
  cycle <- range(engine_run(high, start_high, 0.01, 1000, 0.1)[8001:10000, "R"])
  cycle_ode <- range(ode_run(high, start_high, seq(0.1, 1000, 0.1))[8001:10000, 1])
  f3 <- list(low = max(abs(calm / r_star - 1)), cycle = cycle, cycle_ode = cycle_ode)
  f3$pass <- c(stable = f3$low < 0.01, cycles = all(abs(cycle / cycle_ode - 1) < 0.05) &&
                 diff(cycle_ode) > 0.1 * r_star)

  c_eng <- stats::uniroot(function(x) engine_modulus(p, 1.3 * bc, x, 0.01) - 1, c(0, 2),
                          tol = 1e-8)$root
  c_ode <- stats::uniroot(function(x) ode_real(p, 1.3 * bc, x), c(0, 2), tol = 1e-10)$root
  f4 <- c(engine = c_eng, equations = c_ode, pass = abs(c_eng / c_ode - 1) < 0.05)

  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  print(f1, digits = 3)
  print(f2, digits = 5)
  print(f3)
  print(f4)
  cat(round(minutes, 1), "min\n")
  saveRDS(list(f1 = f1, f2 = f2, f3 = f3, f4 = f4, sets = sets, minutes = minutes,
               date = Sys.Date()), output, compress = "xz")
}
