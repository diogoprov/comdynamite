# Does the phenotypic wright of Richardson et al. (2014) identify the process behind the
# divergence among populations? Run from the package root:
#   Rscript data-raw/wright_identifiability.R pilot   (calibration, 5 replicates per cell)
#   Rscript data-raw/wright_identifiability.R full    (100 replicates per cell)
# Writes data-raw/wright_identifiability_pilot.rds or data-raw/wright_identifiability.rds.
#
# Design (approved 2026-11-29). One species evolves in simulate_metacommunity() with
# evolution_control() on a 7 x 7 torus (49 sites, 1176 pairs), for 300 steps with emigration
# 0.1 and extirpation 0.005, and 20 individuals per population are sampled at the end with
# sample_individuals(source = "evolution"). Four processes:
#   null        no selection (niche width 1e4) and no drift (ne_ratio = Inf);
#   selection   niche width 20, genetic variance 20, no drift, no plasticity;
#   plasticity  no selection, no genetic variance, reaction norm with slope b;
#   drift       no selection, genetic variance 20, finite ne_ratio, founder effects.
# Crossed with the scale of the dispersal kernel (0.5, 1 and 2 cells), its shape (exponential,
# Gaussian) and the landscape (smooth environment, env_bandwidth 3; patchy, 0.3): 48 cells.
# The environmental variance of the phenotype is 20 in every process. sigma is the axial
# standard deviation of the kernel from kernel_sigma(), with toroidal distances, so it is
# known exactly. Each replicate gives, for the phenotypes and for the genetic part alone (the
# phenotype minus the plastic part of its site): the median wright over pairs, the share of
# microgeographic pairs (d < 1 and Welch test significant after BH at 0.05) and the partial
# correlation between the standardised difference of means and the environmental difference
# of each pair, given distance.
#
# Calibration (pilot): the magnitude of divergence under drift and plasticity depends on
# ne_ratio and b. The pilot runs drift with ne_ratio in {0.003, 0.01, 0.03, 0.1} and
# plasticity with b in {0.05, 0.1, 0.15, 0.25} (grids narrowed after one test replicate, in
# which b = 0.5 gave a standardised difference of 3.7 against 0.85 under selection), and keeps the value whose mean standardised
# difference of means (over cells) is closest to that of selection, so that the processes are
# compared at similar magnitudes of divergence. The criteria below are fixed before the full
# run, with those values.
#
# Pilot (2026-11-29, 600 runs in 8 s with 12 cores): ne_ratio = 0.01 and b = 0.15 gave mean
# standardised differences of 1.30 and 1.18, against 1.14 under selection, and were kept. The
# axial sigma of the kernels on this 7 x 7 torus was 0.75 to 1.74 cells, below the value of an
# infinite plane for the widest kernels, since the torus truncates dispersal.
#
# Criteria, fixed before the full run (AUC from the Mann-Whitney statistic between the 100
# replicates of two processes in a cell):
#   W1 under null, the share of microgeographic pairs is <= 0.05 in at least 95% of the
#      replicates of every cell;
#   W2 under selection, the median phenotypic wright exceeds the 95th percentile of the null
#      in every cell, and the share of microgeographic pairs exceeds 0.2 in every cell with a
#      kernel scale of 1 cell or more;
#   W3 selection against plasticity: the AUC of the median phenotypic wright is below 0.7, and
#      that of the median genetic wright above 0.9, in every cell;
#   W4 drift against selection: the AUC of the median phenotypic wright is below 0.7, and the
#      AUC of a logistic regression on the median phenotypic wright and the environmental
#      association (fitted on half the replicates, assessed on the other half) is at least
#      0.8, in every cell.
#
# Result (2026-11-29, 19200 runs in 1.2 min): W1 passed, W2, W3 and W4 failed.
#   W1 no microgeographic pair in any null replicate.
#   W2 failed in part: the median wright under selection exceeded the 95th percentile of the
#      null in every replicate of every cell, but with a Gaussian kernel of scale 1 the share
#      of microgeographic pairs was 0.11 to 0.12, below 0.2.
#   W3 failed in its first part: the median phenotypic wright did separate selection from
#      plasticity in most cells, but in a direction that changed with the kernel (AUC of
#      selection over plasticity from 0.001 with wide kernels, where plasticity gave larger
#      values, to 0.997 with a narrow Gaussian kernel); the genetic wright separated them
#      perfectly (AUC 1) in every cell.
#   W4 failed in its first part for the same reason (AUC 0.01 to 0.97); the logistic
#      regression on the wright and the environmental association separated drift from
#      selection in every cell (AUC 0.97 to 1).
# The calibration matched the magnitude of divergence on average over cells, not within each:
# the median wright under selection stayed near 0.9 to 1.0 at every kernel scale, whereas
# under drift and plasticity it rose from 0.7-0.8 to 1.3-1.4 with the scale. So the magnitude
# of the phenotypic wright does not identify the process: which process gives the larger
# value depends on dispersal. Post hoc, not in the criteria: the environmental association
# was 0.91 under plasticity, 0.24 to 0.27 under selection and 0 under drift (medians), and
# separated plasticity from selection with AUC 0.84 to 1 (1 in 11 of 12 cells).
library(comdynamite)
options(comdynamite.cite = FALSE)

cells <- expand.grid(scale = c(0.5, 1, 2), shape = c("exponential", "gaussian"),
                     landscape = c("smooth", "patchy"), stringsAsFactors = FALSE)
processes <- c("null", "selection", "plasticity", "drift")
cores <- 12

settings <- function(process, ne_ratio, b) {
  switch(process,
         null = list(sigma = 1e4, evo = evolution_control(20, ne_ratio = Inf, env_var = 20)),
         selection = list(sigma = 20, evo = evolution_control(20, ne_ratio = Inf, env_var = 20)),
         plasticity = list(sigma = 1e4, evo = evolution_control(0, ne_ratio = Inf, plasticity = b,
                                                                env_var = 20)),
         drift = list(sigma = 1e4, evo = evolution_control(20, ne_ratio = ne_ratio, env_var = 20,
                                                           founder = TRUE)))
}

# partial correlation of y and x given z, from residuals
partial_cor <- function(y, x, z) {
  stats::cor(stats::residuals(stats::lm(y ~ z)), stats::residuals(stats::lm(x ~ z)))
}

pair_stats <- function(trait, site, land, sigma) {
  w <- wright(trait, site, land$dist, sigma = sigma)
  env <- stats::setNames(land$env, rownames(land$dist))
  d_env <- abs(env[w$population_1] - env[w$population_2])
  c(w_median = stats::median(w$w[is.finite(w$w)]), micro = mean(w$microgeographic),
    env_assoc = partial_cor(w$difference_sd, d_env, w$distance),
    diff_sd = mean(w$difference_sd))
}

run_one <- function(cell, process, seed, ne_ratio = 0.1, b = 0.5) {
  set.seed(seed)
  bw <- if (cell$landscape == "smooth") 3 else 0.3
  land <- landscape_grid(7, env_bandwidth = bw, disp_scale = cell$scale,
                         disp_shape = cell$shape)
  site_names <- paste0("site", seq_along(land$env))
  dimnames(land$dist) <- list(site_names, site_names)
  sigma <- stats::median(kernel_sigma(land$dispersal, land$dist))
  s <- settings(process, ne_ratio, b)
  traits <- data.frame(optimum = 50, sigma = s$sigma, r_max = 3, row.names = "sp1")
  sim <- simulate_metacommunity(land, traits, matrix(0.01), n_steps = 300, dispersal = 0.1,
                                extirpation = 0.005, evolution = s$evo)
  ind <- sample_individuals(sim, n = 20, source = "evolution", min_n = 2)
  if (length(unique(ind$site)) < 10) return(NULL)
  plastic <- stats::setNames(sim$evolution$plastic[, 1], site_names)
  genetic <- ind$trait - plastic[ind$site]
  ph <- pair_stats(ind$trait, ind$site, land, sigma)
  ge <- pair_stats(genetic, ind$site, land, sigma)
  data.frame(cell, process = process, seed = seed, ne_ratio = ne_ratio, b = b,
             sigma = sigma, n_sites = length(unique(ind$site)),
             t(stats::setNames(ph, paste0("ph_", names(ph)))),
             t(stats::setNames(ge, paste0("ge_", names(ge)))), row.names = NULL)
}

run_grid <- function(jobs) {
  out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    tryCatch(run_one(cells[jobs$cell[i], ], jobs$process[i], jobs$seed[i],
                     jobs$ne_ratio[i], jobs$b[i]),
             error = function(e) {
               message("job ", i, ": ", conditionMessage(e))
               NULL
             })
  }, mc.cores = cores)
  do.call(rbind, out)
}

auc <- function(a, b) {
  a <- a[is.finite(a)]
  b <- b[is.finite(b)]
  r <- rank(c(a, b))
  (sum(r[seq_along(a)]) - length(a) * (length(a) + 1) / 2) / (length(a) * length(b))
}

calibrate <- function(pilot) {
  ref <- mean(pilot$ph_diff_sd[pilot$process == "selection"])
  pick <- function(proc, col) {
    m <- stats::aggregate(pilot$ph_diff_sd[pilot$process == proc],
                          list(v = pilot[[col]][pilot$process == proc]), mean)
    m$v[which.min(abs(m$x - ref))]
  }
  list(reference = ref, ne_ratio = pick("drift", "ne_ratio"), b = pick("plasticity", "b"))
}

criteria <- function(res) {
  by_cell <- split(res, interaction(res$scale, res$shape, res$landscape, drop = TRUE))
  per_cell <- do.call(rbind, lapply(by_cell, function(x) {
    p <- function(proc) x[x$process == proc, ]
    nul <- p("null")
    sel <- p("selection")
    pla <- p("plasticity")
    dri <- p("drift")
    half <- function(n) seq_len(n) <= n / 2
    two <- rbind(transform(sel, y = 1), transform(dri, y = 0))
    two <- two[stats::complete.cases(two[, c("ph_w_median", "ph_env_assoc")]), ]
    train <- unlist(lapply(split(seq_len(nrow(two)), two$y), function(i) i[half(length(i))]))
    fit <- stats::glm(y ~ ph_w_median + ph_env_assoc, binomial, data = two[train, ])
    test <- two[-train, ]
    pred <- stats::predict(fit, test)
    data.frame(scale = x$scale[1], shape = x$shape[1], landscape = x$landscape[1],
               null_micro_ok = mean(nul$ph_micro <= 0.05),
               sel_above_null = mean(sel$ph_w_median > stats::quantile(nul$ph_w_median, 0.95)),
               sel_micro = mean(sel$ph_micro),
               auc_sel_pla_ph = auc(sel$ph_w_median, pla$ph_w_median),
               auc_sel_pla_ge = auc(sel$ge_w_median, pla$ge_w_median),
               auc_sel_dri_ph = auc(sel$ph_w_median, dri$ph_w_median),
               auc_sel_dri_both = auc(pred[test$y == 1], pred[test$y == 0]))
  }))
  sym <- function(a) pmax(a, 1 - a)  # separation regardless of direction
  list(per_cell = per_cell,
       criteria = c(
         W1 = all(per_cell$null_micro_ok >= 0.95),
         W2 = all(per_cell$sel_above_null == 1) &&
           all(per_cell$sel_micro[per_cell$scale >= 1] > 0.2),
         W3 = all(sym(per_cell$auc_sel_pla_ph) < 0.7) && all(sym(per_cell$auc_sel_pla_ge) > 0.9),
         W4 = all(sym(per_cell$auc_sel_dri_ph) < 0.7) && all(sym(per_cell$auc_sel_dri_both) >= 0.8)))
}

if (sys.nframe() == 0) {
  mode <- commandArgs(trailingOnly = TRUE)[1]
  started <- Sys.time()
  if (identical(mode, "pilot")) {
    base <- expand.grid(cell = seq_len(nrow(cells)), rep = 1:5)
    jobs <- rbind(
      data.frame(base, process = "null", ne_ratio = Inf, b = 0),
      data.frame(base, process = "selection", ne_ratio = Inf, b = 0),
      do.call(rbind, lapply(c(0.05, 0.1, 0.15, 0.25), function(b)
        data.frame(base, process = "plasticity", ne_ratio = Inf, b = b))),
      do.call(rbind, lapply(c(0.003, 0.01, 0.03, 0.1), function(v)
        data.frame(base, process = "drift", ne_ratio = v, b = 0))))
    jobs$seed <- 20261129 + seq_len(nrow(jobs))
    pilot <- run_grid(jobs)
    cal <- calibrate(pilot)
    print(stats::aggregate(cbind(ph_diff_sd, ph_w_median, ph_micro, ph_env_assoc, ge_w_median) ~
                             process + ne_ratio + b, pilot, mean), digits = 3)
    str(cal)
    elapsed <- difftime(Sys.time(), started, units = "secs")
    cat("elapsed:", format(elapsed), "for", nrow(jobs), "runs\n")
    saveRDS(list(pilot = pilot, calibration = cal, elapsed = elapsed),
            "data-raw/wright_identifiability_pilot.rds", version = 2)
  } else if (identical(mode, "full")) {
    cal <- readRDS("data-raw/wright_identifiability_pilot.rds")$calibration
    base <- expand.grid(cell = seq_len(nrow(cells)), rep = 1:100, process = processes,
                        stringsAsFactors = FALSE)
    base$ne_ratio <- ifelse(base$process == "drift", cal$ne_ratio, Inf)
    base$b <- ifelse(base$process == "plasticity", cal$b, 0)
    base$seed <- 20261200 + seq_len(nrow(base))
    res <- run_grid(base)
    out <- criteria(res)
    print(out$per_cell, digits = 3)
    print(out$criteria)
    saveRDS(list(results = res, summary = out, calibration = cal,
                 elapsed = format(Sys.time() - started)),
            "data-raw/wright_identifiability.rds", version = 2)
  } else {
    stop("give `pilot` or `full`", call. = FALSE)
  }
}
