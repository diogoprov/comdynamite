# Urbanisation gradient, item (ii) of block K of dev/ROADMAP.md (project "Reconciling phenotypic
# evolution with metacommunity theory"). Tests whether two features of urban sites, lower
# connectivity and lower temporal variance of the environment, produce the outcomes that the
# project predicts: homogenisation of trait variation, maladaptation, local extirpation and
# loss of genetic variance in urban sites.
#
# Design, fixed before running (2026-11-29). The 40 ponds of `anurans` (two cities), with their
# coordinates (exponential kernel with a scale of 3 km, so the two cities do not exchange
# individuals) and their urban cover (0 to 98%) as the environment. The 44 species observed,
# with the phylogenetic competition of the pruned tree, niche breadth 20, r_max 4, and an
# optimum equal to the mean urban cover of the ponds where they occur, weighted by abundance (a
# realised optimum, the only one that the public data give). One evolving trait (the niche
# optimum), with G = 10. Prey dispersal 0.05. Urbanisation in time (`env_time`): 300 steps with
# each pond at half its observed cover, a linear ramp to the observed cover over 100 steps, and
# 100 steps at the observed cover; every step adds noise with a standard deviation of 10.
# Factorial design, with the same random numbers in the four cells of a replicate:
#   connectivity: emigration multiplied by 1 - 0.8 u / 100 (u = urban cover), growing with the
#                 ramp (`dispersal_site`), or unchanged;
#   variance:     the noise multiplied by 1 - 0.8 u / 100, or unchanged.
# 100 replicates per cell. A further 100 replicates of the two connectivity settings (variance
# unchanged) with a genetic architecture of 10 loci (effect 5, mutation 1e-3) for U4.
#
# Responses per pond, over the 10 records of the last 100 steps (every 10 steps): the variance
# of the genetic means among species, weighted by abundance (trait variation); the mean lag load
# of maladaptation(), weighted by abundance; the share of the populations present at the start
# of the ramp that are absent at the end of the run (extirpation); with loci, the mean genetic
# variance of the populations at the end, weighted by abundance. For each run, the slope of each
# response on urban cover over the 40 ponds.
#
# Criteria fixed before running, on the difference of slopes between the treatment and the
# control within each replicate (the 95% interval is mean +- t * sd / sqrt(n) over replicates):
#   U1 homogenisation: with reduced variance (connectivity unchanged), the slope of trait
#      variation is lower than with unchanged variance, and the interval excludes 0;
#   U2 maladaptation: with reduced connectivity (variance unchanged), the slope of the load is
#      higher than with unchanged connectivity, and the interval excludes 0. Less gene flow
#      also lowers migration load, so the direction is not given by construction;
#   U3 extirpation: with reduced connectivity (variance unchanged), the slope of extirpation is
#      higher, and the interval excludes 0;
#   U4 loss of genetic variance: with loci and reduced connectivity, the slope of genetic
#      variance is lower than with unchanged connectivity, and the interval excludes 0.
# The same differences in the other level of the other factor are reported, not tested.
#
# Result (2026-11-29, 100 replicates per cell, 1.3 min with 12 cores): U1, U3 and U4 passed and
# U2 failed in the opposite direction. Differences of slopes (95% interval): U1 -0.57 (-0.67 to
# -0.47); U2 -0.00056 (-0.00066 to -0.00046); U3 +0.00052 (+0.00042 to +0.00062); U4 -0.030
# (-0.035 to -0.024). U1 and U4 pass only as relative effects: trait variation and genetic
# variance rise with urban cover in every cell (trait variation 26 in ponds with at most 10%
# cover against 310 above 50%; genetic variance with loci 22 against 56), and the reduced
# variance or connectivity only makes the rise smaller (12% and 7% of the slope). Reduced
# connectivity lowered the load of urban ponds (0.32 to 0.29 above 50% cover), which seems to
# reflect a lower migration load, and raised their extirpation (0.37 to 0.41).
#
# Calibrated sensitivity run, fixed before running (2026-11-29). The ramp above gives a median
# rate of evolution of about 0.018 haldanes, above the 90th percentile of the records of PROCEED
# v6.2 with intervals of 100 to 1000 generations (data-raw/proceed_calibration.R), whose median
# is 0.0036. With RAMP = 500 the same total change takes five times longer, which should bring
# the median close to 0.0036 (burn-in and post-ramp phases unchanged, 900 steps in all).
# Criteria, the same four with the same directions:
#   C0 the rate over the ramp, |change of the genetic mean| / sqrt(G) / RAMP for the
#      populations present at its start and end (median per pond, then median over ponds and
#      runs without loci), lies between 0.0018 and 0.0072 (a factor of
#      two around the target); if it does not, U1 to U4 are still reported;
#   U1 to U4 as above, each judged again on the calibrated run.
# Output in data-raw/urban_gradient_calibrated.rds.
#
# Calibrated result (2026-11-29, 100 replicates per cell, 2.9 min with 12 cores): C0 passed with
# a median of 0.0059 haldanes (67th percentile of the PROCEED records with 100 to 1000
# generations, against 0.020 and the 95th percentile for the original ramp, by the same
# measure), above the target, perhaps because the noise of the environment enters the change
# between the two ends of the ramp. U1, U3 and U4 passed and U2 failed again in the opposite
# direction: U1 -1.22 (-1.28 to -1.15); U2 -0.00025 (-0.00030 to -0.00020); U3 +0.00052
# (+0.00043 to +0.00062); U4 -0.043 (-0.049 to -0.038). The slower ramp lowered the slope of
# the load about tenfold and left the conclusions unchanged.
#
# Run from the root of the package: Rscript data-raw/urban_gradient.R. REPS, CORES, RAMP and
# OUTPUT change the run (REPS = 3 for the pilot; RAMP = 500 for the calibrated run).
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
reps <- as.integer(Sys.getenv("REPS", "100"))
cores <- as.integer(Sys.getenv("CORES", "12"))
ramp <- as.integer(Sys.getenv("RAMP", "100"))
output <- Sys.getenv("OUTPUT", if (ramp == 100) "data-raw/urban_gradient.rds" else
  "data-raw/urban_gradient_calibrated.rds")

burn <- 300
post <- 100
n_steps <- burn + ramp + post
record <- seq(10, n_steps, 10)
last <- record[record > burn + ramp]
urban <- unname(anurans$env[, "urban_cover"])
comm <- anurans$comm
tree <- ape::keep.tip(anurans$tree, colnames(comm))
optima <- (colSums(comm * urban) / colSums(comm))[tree$tip.label]
k <- length(optima)
traits <- species_traits(tree, optima = optima, sigma = rep(20, k), r_max = rep(4, k),
                         rescale_optima = FALSE)
alpha <- competition_matrix(tree, "phylo")
ramp_share <- c(rep(0, burn), seq_len(ramp) / ramp, rep(1, post))
pre <- 0.5 * urban
mean_env <- outer(pre, rep(1, n_steps)) + outer(urban - pre, ramp_share)
reduction <- 1 - 0.8 * urban / 100
land <- landscape_points(anurans$coords, env = pre, disp_scale = 3, lonlat = TRUE)
loci <- list(n = 10, effect = 5, mutation = 1e-3)

one_run <- function(connectivity, variance, rep, genetics = "infinitesimal", keep = FALSE) {
  set.seed(1000 * rep + 11)
  z <- matrix(stats::rnorm(length(urban) * n_steps), length(urban))
  noise_sd <- if (variance == "reduced") 10 * reduction else rep(10, length(urban))
  env_time <- mean_env + z * noise_sd
  dsite <- if (connectivity == "reduced") 1 - 0.8 * outer(urban / 100, ramp_share) else NULL
  evo <- if (genetics == "loci") evolution_control(loci = loci) else evolution_control(10)
  set.seed(1000 * rep + 12)
  sim <- simulate_metacommunity(land, traits, alpha, dispersal = 0.05, n_steps = n_steps,
                                env_time = env_time, record_steps = record,
                                dispersal_site = dsite, evolution = evo)
  if (keep) return(sim)
  responses(sim, genetics)
}

weighted_var <- function(x, w) {
  ok <- w > 0 & !is.na(x)
  if (sum(ok) < 2) return(NA_real_)
  w <- w[ok] / sum(w[ok])
  sum(w * (x[ok] - sum(w * x[ok]))^2)
}

responses <- function(sim, genetics) {
  lab <- paste0("step", last)
  ab <- sim$history[, , lab, drop = FALSE]
  gen <- sim$evolution$history[, , lab, drop = FALSE]
  trait_var <- rowMeans(vapply(seq_along(lab), function(t) {
    vapply(seq_along(urban), function(s) weighted_var(gen[s, , t], ab[s, , t]), numeric(1))
  }, numeric(length(urban))), na.rm = TRUE)
  # with loci, maladaptation() keeps only the last step, and U4 does not use the load
  load <- rep(NA_real_, length(urban))
  if (genetics != "loci") {
    mal <- maladaptation(sim, step = last)
    mal$site_id <- match(mal$site, rownames(sim$history))
    load <- vapply(seq_along(urban), function(s) {
      d <- mal[mal$site_id == s, ]
      if (!nrow(d)) NA_real_ else sum(d$abundance * d$load) / sum(d$abundance)
    }, numeric(1))
  }
  start <- sim$history[, , paste0("step", burn)] > 0
  end <- sim$history[, , paste0("step", n_steps)] > 0
  extirpation <- rowSums(start & !end) / pmax(rowSums(start), 1)
  out <- data.frame(site = seq_along(urban), urban = urban, trait_var = trait_var, load = load,
                    extirpation = extirpation, richness_end = rowSums(end),
                    genetic_var = NA_real_, haldanes = NA_real_)
  if (genetics != "loci") {
    # rate of evolution over the ramp, median over the populations present at its start and end
    a0 <- sim$history[, , paste0("step", burn)]
    a1 <- sim$history[, , paste0("step", burn + ramp)]
    z0 <- sim$evolution$history[, , paste0("step", burn)]
    z1 <- sim$evolution$history[, , paste0("step", burn + ramp)]
    h <- abs(z1 - z0) / sqrt(10) / ramp
    h[!(a0 > 0 & a1 > 0)] <- NA
    out$haldanes <- apply(h, 1, stats::median, na.rm = TRUE)
  }
  if (genetics == "loci") {
    g <- sim$evolution$genetic_variance
    a <- sim$history[, , paste0("step", n_steps)]
    out$genetic_var <- vapply(seq_along(urban), function(s) {
      ok <- a[s, ] > 0 & !is.na(g[s, ])
      if (!any(ok)) NA_real_ else sum(a[s, ok] * g[s, ok]) / sum(a[s, ok])
    }, numeric(1))
  }
  out
}

slopes <- function(d, vars) {
  vapply(vars, function(v) {
    ok <- !is.na(d[[v]])
    if (sum(ok) < 3) NA_real_ else unname(stats::coef(stats::lm(d[[v]][ok] ~ d$urban[ok]))[2])
  }, numeric(1))
}

contrast <- function(sl, response, treat, control, direction) {
  a <- sl[sl$cell == treat, c("rep", response)]
  b <- sl[sl$cell == control, c("rep", response)]
  m <- merge(a, b, by = "rep")
  d <- m[[2]] - m[[3]]
  d <- d[!is.na(d)]
  half <- stats::qt(0.975, length(d) - 1) * stats::sd(d) / sqrt(length(d))
  lo <- mean(d) - half
  hi <- mean(d) + half
  data.frame(response = response, treatment = treat, control = control, n = length(d),
             difference = mean(d), lower = lo, upper = hi,
             pass = if (direction > 0) lo > 0 else hi < 0)
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  grid <- rbind(
    expand.grid(connectivity = c("unchanged", "reduced"), variance = c("unchanged", "reduced"),
                rep = seq_len(reps), genetics = "infinitesimal", stringsAsFactors = FALSE),
    expand.grid(connectivity = c("unchanged", "reduced"), variance = "unchanged",
                rep = seq_len(reps), genetics = "loci", stringsAsFactors = FALSE))
  grid$cell <- paste(grid$genetics, grid$connectivity, grid$variance, sep = "/")
  runs <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    with(grid[i, ], one_run(connectivity, variance, rep, genetics))
  }, mc.cores = cores)
  failed <- vapply(runs, inherits, logical(1), "try-error")
  if (any(failed)) stop(runs[[which(failed)[1]]])
  vars <- c("trait_var", "load", "extirpation", "genetic_var")
  sl <- do.call(rbind, lapply(seq_along(runs), function(i) {
    v <- intersect(vars, names(runs[[i]]))
    s <- slopes(runs[[i]], v)
    out <- grid[i, ]
    for (nm in vars) out[[nm]] <- if (nm %in% v) s[[nm]] else NA_real_
    out
  }))
  sites <- do.call(rbind, lapply(seq_along(runs), function(i) cbind(grid[rep(i, nrow(runs[[i]])), ], runs[[i]], row.names = NULL)))
  inf <- "infinitesimal"
  cell <- function(conn, var, gen = inf) paste(gen, conn, var, sep = "/")
  criteria <- rbind(
    U1 = contrast(sl, "trait_var", cell("unchanged", "reduced"), cell("unchanged", "unchanged"),
                  -1),
    U2 = contrast(sl, "load", cell("reduced", "unchanged"), cell("unchanged", "unchanged"), 1),
    U3 = contrast(sl, "extirpation", cell("reduced", "unchanged"),
                  cell("unchanged", "unchanged"), 1),
    U4 = contrast(sl, "genetic_var", cell("reduced", "unchanged", "loci"),
                  cell("unchanged", "unchanged", "loci"), -1))
  reported <- rbind(
    contrast(sl, "trait_var", cell("reduced", "reduced"), cell("reduced", "unchanged"), -1),
    contrast(sl, "load", cell("reduced", "reduced"), cell("unchanged", "reduced"), 1),
    contrast(sl, "extirpation", cell("reduced", "reduced"), cell("unchanged", "reduced"), 1))
  mean_slopes <- stats::aggregate(cbind(trait_var, load, extirpation) ~ cell, sl, mean)
  haldanes <- stats::median(sites$haldanes, na.rm = TRUE)
  criteria_c0 <- haldanes >= 0.0018 && haldanes <= 0.0072
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  saveRDS(list(slopes = sl, sites = sites, criteria = criteria, reported = reported,
               mean_slopes = mean_slopes, haldanes = haldanes, c0 = criteria_c0,
               minutes = minutes,
               settings = list(reps = reps, burn = burn, ramp = ramp, post = post,
                               optima = optima, loci = loci),
               date = Sys.Date()), output, compress = "xz")
  print(mean_slopes, digits = 3)
  print(criteria, digits = 3)
  print(reported, digits = 3)
  cat("median haldanes over the ramp:", signif(haldanes, 3), "C0:", criteria_c0, "\n")
  cat(round(minutes, 1), "min\n")
}
