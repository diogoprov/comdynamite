# Test of the spatial scale of dispersal in the spatial extension of Guariento et al. (2026):
# a new test, with criteria fixed before running, of the interpretation left untested by D5 in
# data-raw/spatial_guariento2026_d5.R (roadmap, block I, open item (a) after D5).
#
# Interpretation under test. In the chains of data-raw/spatial_guariento2026.R the same range of
# K (5 to 50, log-spaced) is split into m patches, so a step between neighbours covers
# Delta = log(10) / (m - 1) of the gradient. With more patches, the same dispersal rate per
# patch moves genes over a shorter stretch of the gradient, which would explain why the peak of
# the local variance of defence moved to higher dispersal with 20 patches (D5a failed in the
# opposite direction). If the spatial scale of dispersal alone explains it, the curves of local
# and regional variance against dispersal should coincide among chains once dispersal is
# expressed per unit of gradient, u = d (Delta / Delta_10)^p, with Delta_10 the step of the
# chain of 10 patches. Two scalings compete:
#   p = 1, linear: gene flow across a fixed stretch of the gradient (the wording of the
#          roadmap, d_N proportional to the number of patches);
#   p = 2, diffusive: the diffusion coefficient d Delta^2 of a stepping-stone chain, which has
#          a continuum limit.
# For the chains of 10, 20 and 40 patches the two scalings differ by factors of 2.11 and 4.33,
# more than the tolerance below, so at most one of them can pass for every pair of chains.
#
# What was seen before writing these criteria (declared, so that the test is not blind to it):
# the D5 runs on 10 and 20 patches, with the peak of the local variance at d_N = 0.2 and 0.5
# (d_P = d_N; ratio 2.5) and 0.75 and >= 2 (d_P = 0), and the regional variance with
# d_P = d_N falling to about 0.0033 at d_N = 0.5 with 10 patches and to 0.0035 at d_N = 2 with
# 20 (a ratio of about 4). These hint at p between 1 and 2, with the peak closer to p = 1 and
# the regional variance closer to p = 2. The chain of 40 patches has not been run and is the
# out-of-sample part of the test.
#
# Design, fixed before running (2026-12-01): the clone version of spatial_guariento2026.R (same
# model, parameters, 25 clones, seed rain and horizon of 3000 units of time), on chains of 10,
# 20 and 40 patches over the same range of K, with prey dispersal d_N on a log10 grid of step
# 0.1 from 10^-2.5 up to 3 ((m - 1) / 9)^2 per unit of time (the upper end covers the peak
# under either scaling), plus d_N = 0; the predator disperses at the same rate (d_P = d_N) or
# not at all (d_P = 0). Biomass is recorded every 500 units of time.
#
# Statistics. For each chain and setting: the mean over patches of the local variance of x,
# L(d), and the regional variance, V(d), as in clone_summary(). The peak d* of L is the vertex
# of a quadratic in log10 d fitted to the five grid points centred on the maximum of L (the grid
# maximum if the vertex falls outside those points). The half-point h* (d_P = d_N only) is the
# lowest d at which V falls below half of V(0), by linear interpolation in log10 d.
#
# Criteria fixed before running:
#   T0 convergence: for every run, the mean local variance at t = 3000 differs from that at
#      t = 2500 by less than 5% (or by less than 1e-4 in absolute value);
#   S1 for a given p, the rescaled peaks u* = d* (Delta / Delta_10)^p of every pair of chains
#      (10-20, 10-40, 20-40) differ by a factor of at most 1.5, in both settings;
#   S2 for a given p, the rescaled half-points of every pair of chains differ by a factor of at
#      most 1.5 (d_P = d_N).
# Decision rule: the scaling p is supported if S1 and S2 pass for it; the interpretation that the
# spatial scale of dispersal explains the shift of the peak is supported if one scaling passes,
# and rejected if neither does. If T0 fails for a run, the criteria are reported anyway and the
# failure is declared. Reported only, with no criterion: the exponents p fitted to each pair,
# log(d*_a / d*_b) / log(Delta_b / Delta_a), for the peaks and half-points, and the heights of
# the peaks.
#
# Result (2026-12-01, single run, 223 runs, 2.2 hours on 8 cores): T0 passed for every run. The
# interpretation is rejected by the registered rule, since neither scaling passed S1 and S2.
# S2 passed with p = 2 and failed with p = 1: the half-points of the regional variance were
# d = 0.41, 1.66 and 6.96 with 10, 20 and 40 patches, fitted exponents 1.87, 1.93 and 1.99.
# S1 failed with both scalings. With p = 2 it failed only for the pair 10-20 (ratios of the
# rescaled peaks 1.70 with d_P = d_N and 1.60 with d_P = 0, against 1.5); the pairs with 40
# patches were within 1.19 to 1.44. Peaks d* (d_P = d_N, d_P = 0): 0.228 and 0.643 (10
# patches), 0.597 and 4.58 (20), 3.61 and 17.5 (40); fitted exponents of the peaks 1.29 to
# 2.63. Reported only: the height of the peak fell with the number of patches when the predator
# dispersed (0.0143, 0.0110, 0.0089) and did not when it stayed put (0.0271, 0.0209, 0.0209);
# with d_P = 0 the curve has a broad plateau (0.0204 to 0.0205 between d = 3 and 6 with 20
# patches), which leaves the position of the peak poorly determined; at a given low dispersal,
# the local variance halved with each doubling of the number of patches (0.0036, 0.0018 and
# 0.0009 at d = 0.01). Interpretation, not tested: the regional variance follows the diffusive
# scale of dispersal, whereas the local variance also depends on something that changes with
# the spacing of patches, such as the difference between the phenotypes of neighbours.
#
# Run again on 2026-12-27 with the code of 1.0.0 after the fix for a consumer without prey
# (PR #354): results equal to the saved ones; the .rds was not replaced.
#
# Run from the root of the package: Rscript data-raw/spatial_guariento2026_scale.R
source("data-raw/spatial_guariento2026_d5.R")

# step of the chain of m patches in units of log K
scale_step <- function(n_patches) log(10) / (n_patches - 1)

scale_grid <- function(n_patches) {
  top <- log10(3 * ((n_patches - 1) / 9)^2)
  d <- c(0, 10^seq(-2.5, top, by = 0.1))
  rbind(data.frame(d_n = d, d_p = d, setting = "d_P = d_N"),
        data.frame(d_n = d[-1], d_p = 0, setting = "d_P = 0"))
}

# mean local variance at a recorded time, from the history (sites x species x records)
history_local <- function(run, record) {
  prey <- run$history[, 2:(length(clones) + 1), record]
  w <- prey / rowSums(prey)
  mx <- c(w %*% clones)
  mean(rowSums(w * outer(mx, clones, function(a, b) (b - a)^2)))
}

scale_run <- function(n_patches) {
  set_chain(n_patches)
  grid <- scale_grid(n_patches)
  runs <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    spatial_clones(grid$d_n[i], grid$d_p[i], record = 500)
  }, mc.cores = cores)
  do.call(rbind, lapply(seq_along(runs), function(i) {
    r <- runs[[i]]
    n_rec <- dim(r$history)[3]
    s <- clone_summary(r)
    data.frame(d_n = grid$d_n[i], setting = grid$setting[i], patches = n_patches,
               local_var = mean(s$local_var), regional_var = s$regional_var[1],
               local_2500 = history_local(r, n_rec - 1),
               local_3000 = history_local(r, n_rec))
  }))
}

# the run without dispersal belongs to both settings
with_zero <- function(s) {
  z <- s[s$d_n == 0, ]
  z$setting <- "d_P = 0"
  rbind(s, z)
}

peak_of <- function(d, v) {
  o <- order(d)
  d <- d[o]
  v <- v[o]
  keep <- d > 0
  x <- log10(d[keep])
  y <- v[keep]
  j <- which.max(y)
  idx <- max(1, j - 2):min(length(y), j + 2)
  if (length(idx) == 5) {
    b <- stats::coef(stats::lm(y[idx] ~ x[idx] + I(x[idx]^2)))
    vertex <- -b[2] / (2 * b[3])
    if (b[3] < 0 && vertex >= min(x[idx]) && vertex <= max(x[idx]))
      return(c(d = 10^unname(vertex), height = max(y), at_edge = 0))
  }
  c(d = 10^x[j], height = y[j], at_edge = as.numeric(j %in% c(1, length(y))))
}

half_of <- function(d, v) {
  o <- order(d)
  d <- d[o]
  v <- v[o]
  target <- v[d == 0] / 2
  x <- log10(d[d > 0])
  y <- v[d > 0]
  j <- which(y < target)[1]
  if (is.na(j)) return(NA_real_)
  if (j == 1) return(10^x[1])
  10^(x[j - 1] + (target - y[j - 1]) * (x[j] - x[j - 1]) / (y[j] - y[j - 1]))
}

scale_criteria <- function(s) {
  s <- with_zero(s)
  chains <- sort(unique(s$patches))
  settings <- c("d_P = d_N", "d_P = 0")
  peaks <- do.call(rbind, lapply(chains, function(m) do.call(rbind, lapply(settings, function(st) {
    a <- s[s$patches == m & s$setting == st, ]
    data.frame(patches = m, setting = st, t(peak_of(a$d_n, a$local_var)))
  }))))
  halves <- data.frame(patches = chains, h = vapply(chains, function(m) {
    a <- s[s$patches == m & s$setting == "d_P = d_N", ]
    half_of(a$d_n, a$regional_var)
  }, numeric(1)))
  pairs <- utils::combn(chains, 2)
  ratio_ok <- function(a, b) max(a / b, b / a) <= 1.5
  rescale <- function(d, m, p) d * (scale_step(m) / scale_step(10))^p
  crit <- do.call(rbind, lapply(c(1, 2), function(p) {
    s1 <- all(vapply(settings, function(st) {
      pk <- peaks[peaks$setting == st, ]
      u <- rescale(pk$d, pk$patches, p)
      all(apply(pairs, 2, function(pr) ratio_ok(u[pk$patches == pr[1]], u[pk$patches == pr[2]])))
    }, logical(1)))
    u_h <- rescale(halves$h, halves$patches, p)
    s2 <- !anyNA(u_h) && all(apply(pairs, 2, function(pr) {
      ratio_ok(u_h[halves$patches == pr[1]], u_h[halves$patches == pr[2]])
    }))
    data.frame(p = p, S1 = s1, S2 = s2, supported = s1 && s2)
  }))
  fitted_p <- do.call(rbind, apply(pairs, 2, function(pr) {
    lr <- log(scale_step(pr[2]) / scale_step(pr[1]))
    pk <- function(st, m) peaks$d[peaks$setting == st & peaks$patches == m]
    hf <- function(m) halves$h[halves$patches == m]
    data.frame(pair = paste(pr, collapse = "-"),
               p_peak_same = log(pk("d_P = d_N", pr[1]) / pk("d_P = d_N", pr[2])) / lr,
               p_peak_zero = log(pk("d_P = 0", pr[1]) / pk("d_P = 0", pr[2])) / lr,
               p_half = log(hf(pr[1]) / hf(pr[2])) / lr)
  }))
  change <- abs(s$local_3000 - s$local_2500)
  t0 <- change < 0.05 * s$local_3000 | change < 1e-4
  list(peaks = peaks, halves = halves, criteria = crit, fitted_p = fitted_p,
       T0 = all(t0), T0_failures = s[!t0, ])
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  s <- do.call(rbind, lapply(c(10, 20, 40), scale_run))
  res <- scale_criteria(s)
  print(res$peaks, digits = 3)
  print(res$halves, digits = 3)
  print(res$fitted_p, digits = 3)
  cat("T0:", res$T0, "\n")
  print(res$criteria)
  saveRDS(list(summary = s, results = res, elapsed = format(Sys.time() - started)),
          "data-raw/spatial_guariento2026_scale.rds", version = 2)
}
