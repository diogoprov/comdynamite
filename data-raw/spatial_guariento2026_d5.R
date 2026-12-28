# Test D5 of the spatial extension of Guariento et al. (2026): a new test, with criteria fixed
# before running, of the explanation of the failure of D4 in data-raw/spatial_guariento2026.R.
#
# Explanation under test (derived after D4 failed). With clones, the prey of a patch keeps the
# phenotypes of other patches as sink populations, at a share of the order of d / (d + s), where
# d is dispersal and s the deficit in growth rate of an immigrant phenotype. On the chain of 10
# patches, the optimal phenotype of a neighbouring patch grows about s = 0.019 per unit of time
# more slowly than the local one (from the analytic invasion fitness), so the local variance
# becomes large only when d exceeds s, which places its peak at d of 0.2 to 0.5, far above the
# range 1e-3 to 1e-2 assumed by D4. With 20 patches over the same range of K, the singular
# strategies of neighbours differ by about half as much and, since the deficit grows with the
# square of the difference, s falls to about a quarter, so the peak should move to lower
# dispersal.
#
# Design, fixed before running (2026-11-29): the clone version of spatial_guariento2026.R
# (same model, parameters, seed rain and horizon of 3000 units of time), on chains of 10 and of
# 20 patches with K from 5 to 50 (log-spaced), with prey dispersal d_N in {0, 0.003, 0.01,
# 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1, 1.5, 2} per unit of time, and the predator
# dispersing at the same rate (d_P = d_N) or not at all (d_P = 0). The chain of 10 patches is
# rerun on this finer grid so that both chains are compared on the same grid.
#
# Criteria fixed before running:
#   D5a for each setting of d_P, the d_N of maximal local variance (mean over patches) with 20
#       patches is lower than with 10 patches by a factor between 2 and 8, inclusive;
#   D5b with 20 patches, the regional variance at d_N = 2 is below half of that without
#       dispersal when d_P = d_N, and not below half when d_P = 0.
#
# Result (2026-11-29, single run): D5a failed and D5b passed. With 20 patches the peak of the
# local variance moved to HIGHER dispersal, not lower: d_N = 0.5 against 0.2 with d_P = d_N, and
# 2 (the end of the grid) against 0.75 with d_P = 0 (ratios 0.40 and 0.375). The explanation by
# the deficit s of the phenotype of a neighbour alone is therefore refuted. The regional variance
# at d_N = 2 fell to 0.0035 from 0.0081 when the predator dispersed and stayed at 0.0087 when it
# did not (D5b).
#
# Run again on 2026-12-27 with the code of 1.0.0 after the fix for a consumer without prey
# (PR #354): results equal to the saved ones; the .rds was not replaced.
#
# Run from the root of the package: Rscript data-raw/spatial_guariento2026_d5.R
source("data-raw/spatial_guariento2026.R")

# the chain of m patches: sets the objects used by spatial_clones() and clone_summary()
set_chain <- function(n_patches) {
  k <- exp(seq(log(5), log(50), length.out = n_patches))
  r <- 1 + par_g$lambda * dt * k
  lam <- log(r) / (k * dt)
  ch <- matrix(0, n_patches, n_patches)
  ch[cbind(1:(n_patches - 1), 2:n_patches)] <- 1
  ch[cbind(2:n_patches, 1:(n_patches - 1))] <- 1
  assign("k_sites", k, envir = globalenv())
  assign("m", n_patches, envir = globalenv())
  assign("r_res", r, envir = globalenv())
  assign("lambda_s", lam, envir = globalenv())
  assign("x_local", (par_g$g * par_g$d_p / (par_g$e * par_g$f * lam) +
                       2 * par_g$d_n / (par_g$e * par_g$g)) / k, envir = globalenv())
  assign("chain", ch / rowSums(ch), envir = globalenv())
}

d5_run <- function(n_patches, grid) {
  set_chain(n_patches)
  runs <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    spatial_clones(grid$d_n[i], grid$d_p[i], record = 3000)
  }, mc.cores = cores)
  out <- do.call(rbind, lapply(seq_along(runs), function(i) {
    cbind(clone_summary(runs[[i]]), setting = grid$setting[i], patches = n_patches)
  }))
  out
}

d5_criteria <- function(s) {
  agg <- stats::aggregate(cbind(local_var, regional_var) ~ d_n + setting + patches, s, mean)
  peak <- stats::aggregate(local_var ~ setting + patches, agg, function(v) v[1])
  peak$d_peak <- vapply(seq_len(nrow(peak)), function(i) {
    a <- agg[agg$setting == peak$setting[i] & agg$patches == peak$patches[i], ]
    a$d_n[which.max(a$local_var)]
  }, numeric(1))
  peak$local_var <- NULL
  ratio <- vapply(c("d_P = d_N", "d_P = 0"), function(st) {
    peak$d_peak[peak$setting == st & peak$patches == 10] /
      peak$d_peak[peak$setting == st & peak$patches == 20]
  }, numeric(1))
  reg <- function(st, d) agg$regional_var[agg$setting == st & agg$patches == 20 & agg$d_n == d]
  list(variance = agg, peak = peak, ratio = ratio,
       criteria = c(D5a = all(ratio >= 2 & ratio <= 8),
                    D5b = reg("d_P = d_N", 2) < reg("d_P = d_N", 0) / 2 &&
                      reg("d_P = 0", 2) >= reg("d_P = 0", 0) / 2))
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  d_grid <- c(0, 0.003, 0.01, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1, 1.5, 2)
  grid <- rbind(data.frame(d_n = d_grid, d_p = d_grid, setting = "d_P = d_N"),
                data.frame(d_n = d_grid, d_p = 0, setting = "d_P = 0"))
  s <- rbind(d5_run(10, grid), d5_run(20, grid))
  res <- d5_criteria(s)
  print(res$variance, digits = 3)
  print(res$peak)
  print(res$ratio)
  print(res$criteria)
  saveRDS(list(summary = s, results = res, grid = grid,
               elapsed = format(Sys.time() - started)),
          "data-raw/spatial_guariento2026_d5.rds", version = 2)
}
