# Spatial extension of the defence-competition trade-off of Guariento et al. (2026, Ecology 107:
# e70518, doi:10.1002/ecy.70518), which the article does not treat (roadmap, block I, item
# (vii)(d)). Does dispersal along a gradient of resource supply maintain the variation in
# defence that evolution removes locally?
#
# Model. The diamond web of data-raw/validation_guariento2026.R (logistic resource R, prey with
# allocation x between consumption g x and vulnerability f x^alpha, one predator P, linear
# responses, Table S1: d_N 0.3, d_P 0.2, f 4, g 5, e_N = e_P = 0.1, lambda 1), alpha = 2, on a
# chain of 10 sites whose carrying capacity K rises from 5 to 50 (log-spaced). The resource does
# not disperse; prey and predator disperse to the neighbouring sites (half to each side, all to
# the only neighbour at the ends). Dispersal rates d are per unit of time (probability d dt per
# step). The resource grows by a Beverton-Holt step with competition lambda dt and growth rate
# r_s = 1 + lambda dt K_s in site s, so that its equilibrium without consumers is K_s and its
# effective lambda is lambda_s = log(r_s) / (K_s dt); the local singular strategy of an isolated
# site is then x*_s = (g d_P / (e_P f lambda_s) + 2 d_N / (e_N g)) / K_s (derived as in
# validation_guariento2026.R). dt = 0.005; deterministic trophic mode.
#
# Version 1, quantitative genetics: one mean allocation per prey population, evolving with
# `trait_attack` (G = 0.02, no drift), from x0 = 0.5 everywhere, 5000 units of time.
# Version 2, clones: 25 fixed prey phenotypes, x = 0.04, 0.08, ..., 1, in every site, with a
# rain of 1e-6 individuals of every clone every 1 unit of time (as in the clonal pilot), 3000
# units of time.
# Prey dispersal d_N in {0, 1e-4, 1e-3, 1e-2, 0.05, 0.2}, with d_P = d_N or d_P = 0.
#
# Criteria fixed before running (2026-11-29):
#   D1 without dispersal, x_s of version 1 ends within 0.03 of x*_s in every site;
#   D2 in version 1, the variance of x_s among sites falls monotonically with d_N, and the mean
#      |x_s - x*_s| rises (maladaptation by gene flow), for each setting of d_P;
#   D3 without dispersal, the local variance of x in version 2 (weighted by biomass) is below
#      0.001 in every site;
#   D4 in version 2, with an intermediate d_N (1e-3 to 1e-2) the local variance exceeds 0.01 in
#      at least half of the sites (variation kept by source-sink dynamics), and with the highest
#      d_N the regional variance (all sites pooled, weighted by biomass) is lower than with the
#      intermediate one; for each setting of d_P.
#
# Result (2026-11-29): D1 and D3 passed; D2 and D4 failed. D2: the variance of x among sites
# fell monotonically with d_N, but the mean |x_s - x*_s| dipped slightly at low dispersal
# (0.0020, 0.0020, 0.0016-0.0017 at d_N = 0, 1e-4, 1e-3) before rising (0.036 and 0.069 at
# d_N = 0.2). D4: the local variance of x rose monotonically over the grid (mean 0.0002 without
# dispersal to 0.014-0.019 at d_N = 0.2) and stayed below 0.01 at 1e-3 and 1e-2; the regional
# variance did not fall with dispersal (0.0080 to 0.0064 with d_P = d_N, 0.0084 with d_P = 0).
# Post hoc, after seeing these results, and without value as a test: the grid is extended to
# d_N in {0.5, 1, 2} (post_hoc in the .rds) to see whether the local variance peaks.
#
# Run again on 2026-12-27 with the code of 1.0.0 after the fix for a consumer without prey
# (PR #354): results equal to the saved ones, with D1 to D4 and the post hoc part as above;
# the .rds was not replaced.
#
# Run from the root of the package: Rscript data-raw/spatial_guariento2026.R
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
cores <- as.integer(Sys.getenv("CORES", "12"))
par_g <- list(d_n = 0.3, d_p = 0.2, f = 4, g = 5, e = 0.1, lambda = 1)
dt <- 0.005
shape <- 2
k_sites <- exp(seq(log(5), log(50), length.out = 10))
m <- length(k_sites)
r_res <- 1 + par_g$lambda * dt * k_sites
lambda_s <- log(r_res) / (k_sites * dt)
x_local <- (par_g$g * par_g$d_p / (par_g$e * par_g$f * lambda_s) +
              2 * par_g$d_n / (par_g$e * par_g$g)) / k_sites
chain <- matrix(0, m, m)
chain[cbind(1:(m - 1), 2:m)] <- 1
chain[cbind(2:m, 1:(m - 1))] <- 1
chain <- chain / rowSums(chain)
clones <- seq(0.04, 1, 0.04)

# version 1: one evolving prey per site; returns x, abundances and x*_s by site, and the
# recorded allocation over time
spatial_qg <- function(d_n, d_p, horizon = 5000, record = 100) {
  sp <- c("R", "N", "P")
  a <- matrix(0, 3, 3, dimnames = list(sp, sp))
  a["N", "R"] <- par_g$g
  a["P", "N"] <- par_g$f
  troph <- trophic_control(a, efficiency = par_g$e,
                           mortality = c(R = 0, N = par_g$d_n, P = par_g$d_p),
                           step_length = dt, deterministic = TRUE, threshold = 0,
                           trait_attack = list(N = list(consumption = function(x) x,
                                                        vulnerability = function(x) x^shape)))
  # the growth rate of the resource varies among sites through the environment:
  # r_max exp(-env^2 / 2) = r_s
  r_max <- max(r_res)
  env <- sqrt(2 * log(r_max / r_res))
  tr <- data.frame(optimum = c(0, 0.5, 0), sigma = 1, r_max = c(r_max, 1, 1), row.names = sp)
  evo <- evolution_control(genetic_var = c(0, 0.02, 0), ne_ratio = Inf, founder = FALSE,
                           env = env, traits = tr)
  n_steps <- round(horizon / dt)
  out <- mc_dynamics(matrix(1, m, 3), diag(c(par_g$lambda * dt, 0, 0)),
                     dispersal = c(0, d_n, d_p) * dt, disp_matrix = chain, n_steps = n_steps,
                     seed_steps = numeric(0), species = sp, evolution = evo, trophic = troph,
                     record_steps = round(seq(0, horizon, record)[-1] / dt),
                     initial = matrix(rep(c(1, 0.5, 0.2), each = m), m,
                                      dimnames = list(NULL, sp)) * c(k_sites, rep(1, 2 * m)))
  list(final = data.frame(d_n = d_n, d_p = d_p, site = seq_len(m), K = k_sites,
                          x = out$evolution$genetic[, "N"], x_star = x_local,
                          R = out$abundance[, "R"], N = out$abundance[, "N"],
                          P = out$abundance[, "P"]),
       history = out$evolution$history)
}

# version 2: fixed clones; returns the biomass of every clone in every site, final and recorded
spatial_clones <- function(d_n, d_p, horizon = 3000, record = 50) {
  q <- length(clones)
  sp <- c("R", sprintf("x%.2f", clones), "P")
  a <- matrix(0, q + 2, q + 2, dimnames = list(sp, sp))
  a[2:(q + 1), "R"] <- par_g$g * clones
  a["P", 2:(q + 1)] <- par_g$f * clones^shape
  eff <- a * 0
  eff[2:(q + 1), "R"] <- par_g$e
  eff["P", 2:(q + 1)] <- par_g$e
  troph <- trophic_control(a, efficiency = eff, mortality = c(0, rep(par_g$d_n, q), par_g$d_p),
                           step_length = dt, deterministic = TRUE, threshold = 1e-9)
  r <- cbind(r_res, matrix(1, m, q + 1))
  alpha <- matrix(0, q + 2, q + 2)
  alpha[1, 1] <- par_g$lambda * dt
  n_steps <- round(horizon / dt)
  start <- cbind(k_sites, matrix(0.01, m, q), 0.01)
  colnames(start) <- sp
  out <- mc_dynamics(r, alpha, dispersal = c(0, rep(d_n, q), d_p) * dt, disp_matrix = chain,
                     n_steps = n_steps, seed_steps = seq(round(1 / dt), n_steps, round(1 / dt)),
                     seed_mean = c(0, rep(1e-6, q), 1e-6), initial = start, species = sp,
                     record_steps = round(seq(0, horizon, record)[-1] / dt), trophic = troph)
  list(d_n = d_n, d_p = d_p, abundance = out$abundance, history = out$history)
}

# biomass-weighted mean and variance of x of the clones, by site and pooled over sites
clone_summary <- function(run) {
  prey <- run$abundance[, 2:(length(clones) + 1), drop = FALSE]
  w <- prey / rowSums(prey)
  mean_x <- c(w %*% clones)
  local <- rowSums(w * outer(mean_x, clones, function(a, b) (b - a)^2))
  tot <- colSums(prey) / sum(prey)
  regional <- sum(tot * (clones - sum(tot * clones))^2)
  data.frame(d_n = run$d_n, d_p = run$d_p, site = seq_len(m), K = k_sites, mean_x = mean_x,
             x_star = x_local, local_var = local, regional_var = regional,
             prey = rowSums(prey), P = run$abundance[, "P"])
}

# `setting` labels the runs: "d_P = d_N" or "d_P = 0"; the run without dispersal belongs to both
spatial_criteria <- function(qg, cl, setting) {
  q <- do.call(rbind, Map(function(r, s) cbind(r$final, setting = s), qg, setting))
  dev <- abs(q$x - q$x_star)
  by <- stats::aggregate(cbind(x, dev) ~ d_n + setting, cbind(q, dev = dev), mean)
  by$between <- stats::aggregate(x ~ d_n + setting, q, stats::var)$x
  by <- by[order(by$setting, by$d_n), ]
  rising <- function(v) all(diff(v) > 0)
  c_s <- do.call(rbind, Map(function(r, s) cbind(clone_summary(r), setting = s), cl, setting))
  d4 <- vapply(split(c_s, c_s$setting), function(d) {
    share <- tapply(d$local_var > 0.01, d$d_n, mean)
    reg <- tapply(d$regional_var, d$d_n, `[`, 1)
    any(share[c("0.001", "0.01")] >= 0.5) &&
      reg[[length(reg)]] < max(reg[c("0.001", "0.01")])
  }, logical(1))
  list(summary_qg = by, summary_clones = c_s,
       criteria = c(D1 = all(dev[q$d_n == 0] < 0.03),
                    D2 = all(vapply(split(by, by$setting), function(d) {
                      rising(-d$between) && rising(d$dev)
                    }, logical(1))),
                    D3 = all(c_s$local_var[c_s$d_n == 0] < 0.001),
                    D4 = all(d4)))
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  grid <- rbind(data.frame(d_n = c(0, 1e-4, 1e-3, 1e-2, 0.05, 0.2), same = TRUE),
                data.frame(d_n = c(1e-4, 1e-3, 1e-2, 0.05, 0.2), same = FALSE))
  grid$d_p <- ifelse(grid$same, grid$d_n, 0)
  qg <- parallel::mclapply(seq_len(nrow(grid)), function(i) spatial_qg(grid$d_n[i], grid$d_p[i]),
                           mc.cores = cores)
  cl <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    spatial_clones(grid$d_n[i], grid$d_p[i])
  }, mc.cores = cores)
  setting <- ifelse(grid$same, "d_P = d_N", "d_P = 0")
  # the run without dispersal belongs to both settings
  res <- spatial_criteria(c(qg, qg[1]), c(cl, cl[1]), c(setting, "d_P = 0"))
  print(res$summary_qg, digits = 3)
  print(stats::aggregate(cbind(local_var, regional_var) ~ d_n + setting, res$summary_clones,
                         mean),
        digits = 3)
  print(res$criteria)
  # post hoc: higher dispersal
  high <- expand.grid(d_n = c(0.5, 1, 2), same = c(TRUE, FALSE))
  high$d_p <- ifelse(high$same, high$d_n, 0)
  qg_h <- parallel::mclapply(seq_len(nrow(high)), function(i) {
    spatial_qg(high$d_n[i], high$d_p[i])
  }, mc.cores = cores)
  cl_h <- parallel::mclapply(seq_len(nrow(high)), function(i) {
    spatial_clones(high$d_n[i], high$d_p[i])
  }, mc.cores = cores)
  set_h <- ifelse(high$same, "d_P = d_N", "d_P = 0")
  all_res <- spatial_criteria(c(qg, qg[1], qg_h), c(cl, cl[1], cl_h),
                              c(setting, "d_P = 0", set_h))
  cat("\npost hoc, with d_N up to 2\n")
  print(all_res$summary_qg, digits = 3)
  print(stats::aggregate(cbind(local_var, regional_var) ~ d_n + setting,
                         all_res$summary_clones, mean), digits = 3)
  saveRDS(list(qg = qg, clones = cl, results = res, grid = grid, k = k_sites, x_star = x_local,
               post_hoc = list(qg = qg_h, clones = cl_h, grid = high, results = all_res),
               elapsed = format(Sys.time() - started)),
          "data-raw/spatial_guariento2026.rds", version = 2)
}
