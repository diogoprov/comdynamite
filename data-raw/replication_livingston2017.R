# Replication of the variation partitioning of Livingston et al. (2017, Journal of Animal Ecology
# 86: 501-510) from the dataset livingston2017, and its qualitative replication with the trophic
# module of the engine (trophic_control()).
#
# Empirical part. As in the article, the counts of Paramecium and Colpidium of each landscape
# (replicate x disturbance x week) are Hellinger-transformed and partitioned with vegan::varpart()
# among resource (seeded or not), Didinium (presence), and Moran eigenvector maps (MEMs) of broad
# and fine scale (full model), or among resource and the two sets of MEMs (partial model). The
# MEMs follow the supplementary script of the article: a rook network on the 10 x 10 grid with
# the edges joined (torus), weights 1 - d / max(d), and the 38 MEMs of positive and significant
# Moran's I, numbered 1-19 (broad) and 20-38 (fine). These 38 are the first 38 of the 44 MEMs of
# positive eigenvalue, so they are taken here without the permutation test; with the archived
# MEMs of the authors, the 16 fractions of the 30 landscapes with Didinium match to 0. The
# summaries follow the article: resource = [a], Didinium = [b], space = [c] + [d] (fine and broad
# MEMs), negative fractions set to 0, and the total explained = 1 - residuals; weeks 4-6 for the
# comparison among disturbance levels.
#
# Simulated part. Two prey and a predator on a 10 x 10 grid without torus, with half the patches
# seeded at random: Paramecium grows in both types of patch, Colpidium only in seeded patches,
# both compete, and Didinium eats Paramecium fast and Colpidium slowly. One step is a day;
# dispersal to the four neighbours happens once a week, and disturbance empties 0, 15 or 30
# patches chosen at random each week from week 2, before dispersal. Prey are inoculated in a third
# of the patches each, and Didinium (one individual) in a random third at week 2, after sampling.
# The same partition is applied to the simulated counts at weeks 2-6. Criteria fixed before the
# runs (weeks 4-6, mean over landscapes):
#   C1 without disturbance, the unique fraction of Didinium exceeds those of resource and space;
#   C2 the unique fraction of Didinium decreases from no to intermediate to high disturbance;
#   C3 omitting Didinium lowers the total explained, and the fractions of resource and space
#      change by less than half of that loss (the variation of the predator goes to the residuals,
#      not to space, as in the article).
# Calibration, in two rounds. Round 1 (before any partition of simulated data) fitted the
# parameters of the predator to the occupancies of Fig. 2 (weeks 4-6): Didinium 0.31 without and
# 0.13 with high disturbance, Paramecium 0.38 where Didinium is present and 0.95 where it is
# absent, Colpidium about 0.4. With it the simulation failed C1-C3, and two diagnostics outside
# the partition showed why: the simulated Didinium was clustered (Moran's I of its presence about
# 0.3, observed 0.00-0.15) and Colpidium was absent from unseeded patches (observed 0.23).
# Round 2 is post hoc, run after seeing that failure: it adds to the targets of round 1 the
# occupancy of Colpidium in unseeded (0.23) and seeded (0.58) patches and a Moran's I of Didinium
# of 0.08, sweeps attack, mortality and dispersal of the predator, growth of Colpidium in both
# types of patch and the competition of Paramecium on Colpidium, and takes the set of smallest
# total absolute deviation (liv_parameters()); the second and third sets are run as sensitivity.
# The decision rule (best set, two more as sensitivity) was fixed before running C1-C3 on round 2.
# Exploratory, without value of replication: the shared fraction of Didinium and space as the
# weekly dispersal of the predator varies.
# Mechanism, post hoc (run after C1-C3 failed with rounds 1 and 2 and with resting cysts, and
# without value of replication): liv_mechanism() compares the weekly transitions of the presence
# of Didinium and its Moran's I between the observed and simulated landscapes, and the last block
# reruns C1-C3 as the weekly dispersal of the predator, resting cysts and an imperfect detection
# of Didinium in the sample (p_det) vary. The observed Didinium rarely colonised neighbouring
# patches (about 6% of the patch-weeks with an occupied neighbour, against 26% in round 2), so its
# presence had little spatial structure, and the MEMs of the partial model could not absorb it.
# With a weekly dispersal of the predator of 0.01-0.02 (prey 0.1), C1-C3 pass with and without
# cysts; imperfect detection is not needed, and with p_det = 0.7 it breaks C1. A plausible
# reading, not tested here, is that Didinium was rare in each patch, so that a weekly transfer
# of medium seldom carried an individual.
#
# Run from the root of the package: Rscript data-raw/replication_livingston2017.R
# Needs vegan, spdep and adespatial (data-raw only) and the installed comdynamite.

options(comdynamite.cite = FALSE)

liv_mem <- function() {
  load("data/livingston2017.rda")
  xy <- unique(livingston2017[livingston2017$replicate == 1 & livingston2017$week == 2 &
                                livingston2017$disturbance == "none", c("x", "y")])
  nb <- spdep::cell2nb(10, 10, "rook", torus = TRUE)
  d1 <- spdep::nbdists(nb, as.matrix(xy))
  w <- lapply(d1, function(x) 1 - x / max(stats::dist(xy)))
  mem <- as.matrix(adespatial::scores.listw(spdep::nb2listw(nb, glist = w, style = "B")))
  list(broad = mem[, 1:19], fine = mem[, 20:38], xy = paste(xy$x, xy$y))
}

# partition of one landscape: counts (patches x 2), resource and Didinium (logical) in the order of
# the MEMs; Didinium NULL for the partial model
liv_partition <- function(counts, seeded, didinium, mem) {
  y <- vegan::decostand(as.matrix(counts), "hellinger")
  y[is.na(y)] <- 0
  pos <- function(v) max(v, 0)
  if (is.null(didinium)) {
    f <- vegan::varpart(y, as.numeric(seeded), mem$fine, mem$broad)$part$indfract[, 3]
    return(c(resource = pos(f[1]), didinium = NA, space = pos(f[2] + f[3]),
             fine = pos(f[2]), broad = pos(f[3]), did_fine = NA, did_broad = NA,
             explained = 1 - f[8]))
  }
  f <- vegan::varpart(y, as.numeric(seeded), as.numeric(didinium), mem$fine,
                      mem$broad)$part$indfract[, 3]
  c(resource = pos(f[1]), didinium = pos(f[2]), space = pos(f[3] + f[4]), fine = pos(f[3]),
    broad = pos(f[4]), did_fine = pos(f[6]), did_broad = pos(f[9]), explained = 1 - f[16])
}

# full and partial models of every landscape of a table with the columns of livingston2017
liv_landscapes <- function(x, mem) {
  key <- paste(x$replicate, x$disturbance, x$week, sep = "|")
  out <- lapply(split(x, key), function(d) {
    d <- d[match(mem$xy, paste(d$x, d$y)), ]
    did <- if (anyNA(d$didinium) || !any(d$didinium)) NULL else d$didinium
    none <- stats::setNames(rep(NA_real_, 8), c("resource", "didinium", "space", "fine", "broad",
                                                 "did_fine", "did_broad", "explained"))
    full <- if (is.null(did)) none else liv_partition(d[c("paramecium", "colpidium")],
                                                           d$seeded, did, mem)
    part <- liv_partition(d[c("paramecium", "colpidium")], d$seeded, NULL, mem)
    rbind(data.frame(model = "full", t(full)), data.frame(model = "partial", t(part))) |>
      cbind(replicate = d$replicate[1], disturbance = d$disturbance[1], week = d$week[1])
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

liv_summary <- function(p, weeks = 4:6) {
  p <- p[p$week %in% weeks, ]
  stats::aggregate(cbind(resource, didinium, space, explained) ~ model + disturbance, p,
                   function(v) mean(v, na.rm = TRUE), na.action = stats::na.pass)
}

liv_criteria <- function(s) {
  f <- s[s$model == "full", ]
  pt <- s[s$model == "partial", ]
  f <- f[match(c("none", "intermediate", "high"), f$disturbance), ]
  pt <- pt[match(c("none", "intermediate", "high"), pt$disturbance), ]
  loss <- mean(f$explained - pt$explained)
  shift <- mean(abs(pt$resource - f$resource) + abs(pt$space - f$space))
  c(C1 = f$didinium[1] > f$resource[1] && f$didinium[1] > f$space[1],
    C2 = f$didinium[1] > f$didinium[2] && f$didinium[2] > f$didinium[3],
    C3 = loss > 0 && shift < loss / 2)
}

# ---- simulation ----------------------------------------------------------------------------

liv_rook <- function(side = 10) {
  xy <- expand.grid(x = seq_len(side), y = seq_len(side))
  d <- as.matrix(stats::dist(xy))
  w <- (abs(d - 1) < 1e-9) * 1
  w / rowSums(w)
}

# set = 1 is the best of round 2 of the calibration, 2 and 3 the next ones; alpha[i, j] is the
# effect of j on i
liv_parameters <- function(set = 1) {
  v <- list(c(attack = 0.2, mortality = 0.05, disp_pred = 0.1, c_noseed = 0.95, a_cp = 1.5,
              c_seed = 2),
            c(attack = 0.2, mortality = 0.03, disp_pred = 0.03, c_noseed = 0.95, a_cp = 0.6,
              c_seed = 2),
            c(attack = 0.2, mortality = 0.01, disp_pred = 0.03, c_noseed = 0.9, a_cp = 1.5,
              c_seed = 2))[[set]]
  sp <- c("P", "C", "D")
  alpha <- matrix(0, 3, 3, dimnames = list(sp, sp))
  alpha["P", "P"] <- alpha["C", "C"] <- 1 / 150
  alpha["P", "C"] <- 0.6 / 150
  alpha["C", "P"] <- v[["a_cp"]] / 150
  list(r_seed = c(P = 2, C = v[["c_seed"]], D = 1), r_noseed = c(P = 2, C = v[["c_noseed"]], D = 1),
       alpha = alpha, attack = c(P = v[["attack"]], C = 0.002), handling = 0.2, efficiency = 0.1,
       mortality = v[["mortality"]], disp_prey = 0.1, disp_pred = v[["disp_pred"]], start = 5)
}

# one landscape: n_dist patches emptied each week from week 2; returns the counts at weeks 2-6
# resting cysts (exploratory, after the failure of rounds 1 and 2): calibrated on the same
# targets as round 2, sweeping attack, mortality and weekly dispersal of active Didinium, the
# hatching probability g and half-saturation K of the cysts, their daily survival s, and the
# competition of Paramecium on Colpidium; set = 1 is the best, 2 and 3 are run as sensitivity
liv_cyst_parameters <- function(set = 1) {
  v <- list(c(attack = 0.2, mortality = 0.05, disp_pred = 0.1, g = 1, K = 1, s = 0.99, a_cp = 0.6),
            c(attack = 0.2, mortality = 0.05, disp_pred = 0.1, g = 1, K = 1, s = 0.95, a_cp = 1.5),
            c(attack = 1, mortality = 0.05, disp_pred = 0.1, g = 1, K = 10, s = 0.95,
              a_cp = 1.5))[[set]]
  par <- liv_parameters(1)
  par$attack["P"] <- v[["attack"]]
  par$mortality <- v[["mortality"]]
  par$disp_pred <- v[["disp_pred"]]
  par$alpha["C", "P"] <- v[["a_cp"]] / 150
  par$cyst <- list(g = v[["g"]], s = v[["s"]], K = v[["K"]])
  par
}

liv_simulate <- function(n_dist, par = liv_parameters(), side = 10) {
  n <- side^2
  sp <- c("P", "C", "D")
  seeded <- sample(rep(c(TRUE, FALSE), length.out = n))
  r <- t(sapply(seeded, function(s) if (s) par$r_seed else par$r_noseed))
  colnames(r) <- sp
  a <- matrix(0, 3, 3, dimnames = list(sp, sp))
  a["D", "P"] <- par$attack["P"]
  a["D", "C"] <- par$attack["C"]
  troph <- comdynamite::trophic_control(a, handling = par$handling, efficiency = par$efficiency,
                                        mortality = par$mortality)
  disp <- liv_rook(side)
  # resting cysts of Didinium (par$cyst = list(g, s, K)): they hatch with probability
  # g F / (F + K), F the encounter rate with prey, survive with probability s per day, do not
  # disperse, and are removed with the medium when a patch is disturbed
  dorm <- if (!is.null(par$cyst)) {
    comdynamite::dormancy_control(c(P = 1, C = 1, D = par$cyst$g),
                                  c(P = 1, C = 1, D = par$cyst$s),
                                  cue_half = c(P = NA, C = NA, D = par$cyst$K),
                                  bank_disturbance = 1)
  }
  # within a step, dispersal follows growth and precedes losses (disturbance) and recording: the
  # patches are disturbed on the first day of each week and dispersal follows on the second day,
  # so that the counts at the end of the week do not include migrants that have just arrived
  weekly <- function(steps, days) {
    m <- matrix(0, steps, 3)
    m[days, ] <- rep(c(par$disp_prey, par$disp_prey, par$disp_pred), each = length(days))
    m
  }
  start <- matrix(0, n, 3, dimnames = list(NULL, sp))
  who <- sample(rep(1:3, length.out = n))
  start[who == 1, "P"] <- par$start
  start[who == 2, "C"] <- par$start
  run <- function(initial, steps, dist, days) {
    comdynamite::mc_dynamics(r, par$alpha, dispersal = c(1, 1, 1), n_steps = steps,
                             seed_steps = numeric(0), disp_matrix = disp,
                             record_steps = seq(7, steps, 7), initial = initial,
                             species = sp, disturbance = dist, dispersal_time = weekly(steps, days),
                             trophic = troph, dormancy = dorm)
  }
  first <- run(start, 14, 0, 8)
  init <- first$abundance
  init[sample(n, round(n / 3)), "D"] <- 1
  dist <- matrix(0, n, 28)
  for (w in seq(1, 28, 7)) dist[sample(n, n_dist), w] <- 1
  second <- run(init, 28, dist, seq(2, 28, 7))
  # as in the experiment, cysts count as presence of Didinium
  wk <- function(x, i, week) {
    h <- x$history
    d <- h[, "D", i] + if (is.null(x$bank_history)) 0 else x$bank_history[, "D", i]
    # optional imperfect detection of Didinium in the sample (par$p_det)
    seen <- d > 0
    if (!is.null(par$p_det)) seen <- seen & stats::runif(n) < par$p_det
    data.frame(patch = seq_len(n), week = week, seeded = seeded,
               didinium = if (week == 2) NA else seen,
               paramecium = h[, "P", i], colpidium = h[, "C", i])
  }
  rbind(wk(first, 2, 2), do.call(rbind, lapply(1:4, function(i) wk(second, i, i + 2))))
}

liv_sim_landscapes <- function(n_rep = 50, levels = c(none = 0, intermediate = 15, high = 30),
                               par = liv_parameters(), cores = 1) {
  grid <- expand.grid(replicate = seq_len(n_rep), disturbance = names(levels),
                      stringsAsFactors = FALSE)
  one <- function(i) {
    set.seed(i)
    s <- liv_simulate(levels[[grid$disturbance[i]]], par)
    s$replicate <- grid$replicate[i]
    s$disturbance <- grid$disturbance[i]
    xy <- expand.grid(x = 1:10, y = 1:10)
    s$x <- xy$x[s$patch]
    s$y <- xy$y[s$patch]
    s
  }
  out <- parallel::mclapply(seq_len(nrow(grid)), one, mc.cores = cores)
  out <- do.call(rbind, out)
  out$disturbance <- factor(out$disturbance, names(levels))
  out
}

# ---- mechanism (post hoc) -------------------------------------------------------------------

# Moran's I of the presence of Didinium (rook without torus) and the weekly transitions of its
# presence: persistence, colonisation of patches with an occupied neighbour and of isolated ones
liv_moran <- function(z, w) {
  z <- z - mean(z)
  if (all(z == 0)) return(NA)
  (length(z) / sum(w)) * sum(w * outer(z, z)) / sum(z^2)
}
liv_mechanism <- function(x) {
  w <- (liv_rook() > 0) * 1
  x <- x[!is.na(x$didinium), ]
  x <- x[order(x$replicate, x$disturbance, x$week, x$y, x$x), ]
  key <- paste(x$replicate, x$disturbance)
  tr <- do.call(rbind, lapply(split(x, key), function(d) {
    wks <- sort(unique(d$week))
    do.call(rbind, lapply(which(diff(wks) == 1), function(k) {
      a <- d$didinium[d$week == wks[k]]
      data.frame(a = a, b = d$didinium[d$week == wks[k + 1]], nb = c(w %*% a) > 0)
    }))
  }))
  late <- x[x$week >= 4, ]
  mi <- vapply(split(late$didinium, paste(late$replicate, late$disturbance, late$week)),
               liv_moran, numeric(1), w = w)
  c(persistence = mean(tr$b[tr$a]), colonisation_neighbour = mean(tr$b[!tr$a & tr$nb]),
    colonisation_isolated = mean(tr$b[!tr$a & !tr$nb]), moran = mean(mi, na.rm = TRUE))
}

if (sys.nframe() == 0) {
  mem <- liv_mem()
  load("data/livingston2017.rda")
  obs <- liv_landscapes(livingston2017, mem)
  obs_summary <- liv_summary(obs)
  print(obs_summary, digits = 3)
  print(liv_criteria(obs_summary))
  cores <- max(1, parallel::detectCores() - 2)
  runs <- lapply(1:3, function(set) {
    sim <- liv_sim_landscapes(50, par = liv_parameters(set), cores = cores)
    occ <- stats::aggregate(cbind(P = paramecium > 0, C = colpidium > 0, D = didinium) ~
                              disturbance, sim[sim$week >= 4, ], mean)
    simp <- do.call(rbind, parallel::mclapply(split(sim, sim$replicate), liv_landscapes,
                                              mem = mem, mc.cores = cores))
    sm <- liv_summary(simp)
    cat("\nparameter set", set, "\n")
    print(occ, digits = 2)
    print(sm, digits = 3)
    print(liv_criteria(sm))
    list(partition = simp, occupancy = occ, summary = sm, criteria = liv_criteria(sm))
  })
  cyst <- lapply(1:3, function(set) {
    sim <- liv_sim_landscapes(50, par = liv_cyst_parameters(set), cores = cores)
    occ <- stats::aggregate(cbind(P = paramecium > 0, C = colpidium > 0, D = didinium) ~
                              disturbance, sim[sim$week >= 4, ], mean)
    simp <- do.call(rbind, parallel::mclapply(split(sim, sim$replicate), liv_landscapes,
                                              mem = mem, mc.cores = cores))
    sm <- liv_summary(simp)
    cat("\ncyst parameter set", set, "\n")
    print(occ, digits = 2)
    print(sm, digits = 3)
    print(liv_criteria(sm))
    list(partition = simp, occupancy = occ, summary = sm, criteria = liv_criteria(sm))
  })
  simp <- runs[[1]]$partition
  occ <- runs[[1]]$occupancy
  # exploratory: weekly dispersal of the predator, without disturbance
  explore <- lapply(c(0.01, 0.03, 0.1, 0.3), function(dp) {
    par <- liv_parameters()
    par$disp_pred <- dp
    s <- liv_sim_landscapes(50, levels = c(none = 0), par = par, cores = cores)
    p <- do.call(rbind, parallel::mclapply(split(s, s$replicate), liv_landscapes, mem = mem,
                                           mc.cores = cores))
    p <- p[p$model == "full" & p$week >= 4, ]
    data.frame(disp_pred = dp, didinium = mean(p$didinium, na.rm = TRUE),
               space = mean(p$space, na.rm = TRUE),
               did_space = mean(p$did_fine + p$did_broad, na.rm = TRUE),
               occupancy_d = mean(s$didinium[s$week >= 4]))
  })
  explore <- do.call(rbind, explore)
  print(explore, digits = 3)
  # post hoc, after C1-C3 failed with and without cysts: what separates the simulated from the
  # observed Didinium (liv_mechanism()), and C1-C3 as the weekly dispersal of the predator
  # (disp_pred), resting cysts and an imperfect detection of Didinium in the sample (p_det) vary
  mechanism <- rbind(observed = liv_mechanism(livingston2017),
                     round2 = liv_mechanism(liv_sim_landscapes(50, par = liv_parameters(1),
                                                               cores = cores)),
                     cyst = liv_mechanism(liv_sim_landscapes(50, par = liv_cyst_parameters(1),
                                                             cores = cores)))
  print(mechanism, digits = 3)
  factors <- data.frame(set = c(1, 2, 1, 2, rep("cyst", 5)),
                        disp_pred = c(0.02, 0.02, 0.01, 0.01, 0.1, 0.1, 0.02, 0.02, 0.02),
                        p_det = c(1, 1, 1, 1, 0.85, 0.7, 1, 0.85, 0.7))
  post_hoc <- do.call(rbind, lapply(seq_len(nrow(factors)), function(i) {
    f <- factors[i, ]
    par <- if (f$set == "cyst") liv_cyst_parameters(1) else liv_parameters(as.integer(f$set))
    par$disp_pred <- f$disp_pred
    if (f$p_det < 1) par$p_det <- f$p_det
    sim <- liv_sim_landscapes(50, par = par, cores = cores)
    simp <- do.call(rbind, parallel::mclapply(split(sim, sim$replicate), liv_landscapes,
                                              mem = mem, mc.cores = cores))
    sm <- liv_summary(simp)
    full <- sm[sm$model == "full", ]
    cbind(f, didinium_none = full$didinium[1], explained_none = full$explained[1],
          t(liv_criteria(sm)), t(liv_mechanism(sim)))
  }))
  print(post_hoc, digits = 3)
  saveRDS(list(observed = obs, simulated = runs, cyst = cyst, explore = explore,
               mechanism = mechanism, post_hoc = post_hoc,
               parameters = lapply(1:3, liv_parameters),
               cyst_parameters = lapply(1:3, liv_cyst_parameters)),
          "data-raw/replication_livingston2017.rds")
}
