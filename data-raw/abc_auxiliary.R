# Do the coefficients of simple auxiliary models, fitted to each simulated metacommunity, recover
# the assembly parameters better than the statistics of summary_stats()? Item (xiv) of block C of
# dev/ROADMAP.md. The criteria below were committed before any recovery was computed.
#
# DESIGN. Model, priors and tree of data-raw/abc_recovery.R: 30 species, phylogenetic competition,
# 1000 steps, surveys at steps 800, 850, ..., 1000. Grids of 25, 100 and 400 sites, one landscape
# per size, always 30 species, so that only the number of sites changes. For each size, 20 000
# simulations to train and 2000 to test. Four views of each simulation:
#   survey / series:    the last survey, or the five surveys (sites x surveys as rows);
#   perfect / observed: all individuals, or three visits with detection log-uniform between 0.02
#                       and 0.5 and the largest count kept, with detection estimated as well.
# Two extra tables: competition of type "random" with 100 sites (own training), and 2000 test
# cases with 100 sites and a second environmental axis that acts on growth but is not given to
# the statistics (scored with the fit of the main table). With 400 sites, the grain is also
# coarsened to 100 blocks of 2 x 2 sites, perfect view (own training).
#
# STATISTICS. global: summary_stats() (without the temporal ones in the survey view). Auxiliary:
#   niche (sigma_mean):  Poisson GLM of each species on the environment and its square: median
#     and standard deviation of the log niche breadth, share of species with a concave curve;
#   signal (lambda):     Pagel's lambda, by maximum likelihood, of the optima of these GLM, with
#     the sampling variance of each optimum in the model;
#   moments (inter_max): where the GLM expects one individual or more, abundance of a species on
#     its expected abundance and on the total of the other species: slope common to all species
#     and weighted standard deviation of the slopes among species (Barbier, Bunin & Leibold
#     2025, doi:10.24072/pcjournal.483, adapted: they fit one slope per pair);
#   residual (inter_max): correlations among species of the Dunn-Smyth residuals of the GLM
#     (negative binomial): mean, standard deviation, share of negative pairs. A stand-in for the
#     residual covariance of a joint species distribution model, compared with gllvm in the pilot;
#   space (log_dispersal): adjusted R2 of the Hellinger-transformed composition on environment
#     given space, on space given environment, and on both;
#   exploratory, in no criterion: correlation between the residual associations and the
#     phylogenetic distance.
#
# CRITERIA. Error is 1 - R2 over the test cases; intervals are paired bootstraps of the test cases.
# C1 (main) The auxiliary statistics help a parameter in a view if, added to the global ones, the
#    error falls by 20% or more, the 95% interval of the fall excludes zero, and the coverage of
#    the 90% interval is 85% or more. It is relative because R2 is already 0.9 or more for some
#    parameters, where the gain of 0.05 of data-raw/abc_internal.R is out of reach; that gain is
#    reported too.
# C2 For inter_max, moments beat residual (each added to the global ones) if the 95% interval of
#    the difference in error excludes zero.
# C3 More sites are worth their cost for a parameter if the error with all the statistics falls by
#    20% or more from 25 to 100 sites, and again from 100 to 400.
# C4 The gain of C1 for inter_max, if any, does not depend on phylogenetic structure if it also
#    holds with random competition.
# C5 Robustness to an unmeasured gradient: coverage of inter_max at 85% or more and absolute bias
#    below 10% of the prior range. If only one of moments and residual passes, it is preferred
#    whatever C2 says.
# C6 Coarser grain: the fall in error of C1 for inter_max is smaller with 2 x 2 blocks than with
#    the 400 sites (95% interval of the difference excludes zero).
# Coverage by thirds of log_dispersal is reported, with 80% as the warning level.
# Four parameters, four views and three sizes make 48 tests of C1: a gain in one isolated cell is
# read as noise; a claim needs the same parameter to pass in two sizes or in two views.
# Missing statistics are never filled in. All sets are scored on the rows complete for all of them,
# with the share left out reported; if it is above 5% in a view, that view is not interpreted.
#
# AMENDMENTS of 2026-12-29, after the pilot and before any simulation of the study, approved by the
# user. No threshold changes.
# A1 aux_signal enters only the sets that estimate lambda. The sets of a parameter are scored on
#    the rows complete for all the sets of that parameter, and the 5% limit applies to them.
# A2 A fifth set, gllvm (inter_max; mean, standard deviation and share of negative pairs of the
#    residual correlations of a joint negative binomial model with two latent variables, species
#    with 5 records or more), with 25 and 100 sites in the perfect survey view. There C2 also
#    compares moments with gllvm, and C5 includes it. It is outside the auxiliary statistics of C1.
# Settings fixed at the same time: the unmeasured axis has the same smoothing as the first, optima
# without phylogenetic signal and breadth of 30 +- 2, the widest of the prior; the prior draws are
# the same for all sizes and tables; the bootstrap has 2000 replicates.
#
# RUN. From the root of the package, one process per MODE:
#   MODE=check Rscript data-raw/abc_auxiliary.R      known cases, seeds apart from the study
#   MODE=pilot SIDE=5 Rscript ...                     cost, missing values, agreement with gllvm;
#                                                     no recovery is computed
#   MODE=simulate TABLE=main SIDE=5 CORES=5 Rscript ...   chunks of 500 runs in DIR, resumed if
#                                                     they exist; TABLE main, random or axis2
#   MODE=score TABLE=main SIDE=5 CORES=5 Rscript ...  forests and scores, one file per table
#   MODE=criteria Rscript ...                         C1 to C6 from the scores
# The simulation and scoring of the full study were added after the pilot. The pilot may change
# only what depends on cost or on missing values, before any recovery is computed, with a dated
# note.
# RUN LOG 2026-12-29 America/Campo_Grande, pilot (200, 200 and 60 runs; no recovery computed):
#   seconds per run, 25 / 100 / 400 sites: simulation 0.15 / 0.46 / 3.3; global statistics of both
#   detections 0.02 / 0.06 / 0.18; auxiliary of the four views 0.04 / 0.07 / 0.16; gllvm on one
#   view 0.10 / 0.52 / 6.1.
#   Rows with a missing statistic: 25 sites, 6.5% (survey, perfect) and 9.5% (survey, observed),
#   above the 5% limit and mostly from aux_signal (fewer than 5 species with a concave curve);
#   2% or less in the series; at most 3.3% with 100 and 400 sites.
#   residual is NOT a stand-in for gllvm: over 19 or 20 runs, Spearman correlation of the mean
#   association -0.21 / -0.26 / -0.40, and of its standard deviation 0.51 / 0.47 / 0.14.
#   Both points were settled by the amendments A1 and A2.
# RUN LOG 2026-12-29 America/Campo_Grande, full study (22 000 runs per table, 2000 for axis2, none
#   failed; 5.7 h of simulation and 1.2 h of forests on a shared laptop). Fall of the error when the
#   auxiliary statistics are added, range over the four views with 25 / 100 / 400 sites:
#     sigma_mean     0.35-0.45 / 0.42-0.56 / 0.39-0.54   C1 met in every view
#     log_dispersal  0.08-0.37 / 0.14-0.44 / 0.16-0.56   met except in survey_perfect
#     inter_max      0.09-0.15 / 0.20-0.26 / 0.23-0.31   not met / 3 of 4 views / met
#     lambda         0.00-0.01 at every size             never met
#   In absolute terms the gains are small: R2 rises by at most 0.08.
#   C2: moments beat residual in the 20 comparisons and gllvm in the two it enters.
#   C3: 25 to 100 sites is worth it for log_dispersal (4 views), sigma_mean (3) and inter_max (2);
#       100 to 400 only for log_dispersal in survey_observed.
#   C4 met (0.28-0.36). C5 met (coverage 0.88-0.93, bias below 0.05). C6 met.
#   POST HOC: with the unmeasured gradient R2 of inter_max falls from about 0.90 to 0.77, and the
#   gain of the auxiliary statistics is told apart from zero only in survey_observed (0.12).
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE, width = 140)

# ⚙️ Settings ----
mode <- Sys.getenv("MODE", "check")
side <- as.integer(Sys.getenv("SIDE", "5"))
n_pilot <- as.integer(Sys.getenv("N_PILOT", "40"))
cores <- as.integer(Sys.getenv("CORES", "5"))
min_expected <- 1     # individuals expected by the GLM for a site to enter the moments
min_records <- 5      # rows with individuals for a species to enter an auxiliary model
# spatial eigenvectors by side of the grid; on a torus they come in tied sets, never split here
n_space <- c(`5` = 4, `10` = 8, `20` = 20)
table_name <- Sys.getenv("TABLE", "main")
n_ref <- as.integer(Sys.getenv("N_REF", "20000"))
n_test <- as.integer(Sys.getenv("N_TEST", "2000"))
chunk <- as.integer(Sys.getenv("CHUNK", "500"))
ntree <- as.integer(Sys.getenv("NTREE", "500"))
dir <- Sys.getenv("DIR", "data-raw/abc_auxiliary_run") # tables of simulations, not versioned
n_boot <- 2000
prior <- list(log_dispersal = log10(c(0.001, 0.5)), inter_max = c(0, 1), sigma_mean = c(2, 30),
              lambda = c(0, 1), log_detection = log10(c(0.02, 0.5)))

# 🧮 Auxiliary statistics ----
# eigenvectors of the centred matrix of proximity among sites, largest eigenvalues first
space_vectors <- function(distance, k) {
  w <- exp(-distance)
  diag(w) <- 0
  w <- w - outer(rowMeans(w), colMeans(w), "+") + mean(w)
  eigen(w, symmetric = TRUE)$vectors[, seq_len(k), drop = FALSE]
}
adjusted_r2 <- function(y, x) {
  y <- scale(y, scale = FALSE)
  fit <- qr(cbind(1, x))
  r2 <- 1 - sum(qr.resid(fit, y)^2) / sum(y^2)
  1 - (1 - r2) * (nrow(y) - 1) / (nrow(y) - fit$rank)
}
# one Poisson GLM per species: expected values, breadth, optimum and its variance (delta method)
niche_glm <- function(n, e) {
  centre <- mean(e)
  spread <- stats::sd(e)
  x <- cbind(1, (e - centre) / spread, ((e - centre) / spread)^2)
  one <- function(y) {
    out <- list(mu = rep(NA_real_, length(y)), sigma = NA_real_, optimum = NA_real_,
                variance = NA_real_, converged = NA)
    if (sum(y > 0) < min_records) return(out)
    fit <- tryCatch(suppressWarnings(stats::glm.fit(x, y, family = stats::poisson())),
                    error = function(cond) NULL)
    out$converged <- !is.null(fit) && fit$converged && !anyNA(fit$coefficients)
    if (!out$converged) return(out)
    out$mu <- fit$fitted.values
    b <- fit$coefficients
    if (b[3] >= 0) return(out)
    out$sigma <- spread * sqrt(-1 / (2 * b[3]))
    optimum <- -b[2] / (2 * b[3])
    # overdispersed counts: the variance is multiplied by the Pearson statistic per df
    phi <- max(1, sum((y - out$mu)^2 / pmax(out$mu, 1e-8)) / max(1, length(y) - 3))
    v <- tryCatch(phi * chol2inv(fit$qr$qr[1:3, 1:3]), error = function(cond) NULL)
    if (is.null(v)) return(out)
    g <- c(-1 / (2 * b[3]), b[2] / (2 * b[3]^2))
    out$optimum <- centre + spread * optimum
    out$variance <- spread^2 * drop(g %*% v[2:3, 2:3] %*% g)
    out
  }
  lapply(stats::setNames(seq_len(ncol(n)), colnames(n)), function(i) one(n[, i]))
}
# Pagel's lambda of estimates with known sampling variance; NA with fewer than 5 species
signal_ml <- function(optimum, variance, vcv) {
  ok <- is.finite(optimum) & is.finite(variance)
  if (sum(ok) < 5) return(NA_real_)
  y <- optimum[ok]
  c0 <- vcv[ok, ok] / max(diag(vcv))
  minus_log_lik <- function(p) {
    s <- stats::plogis(p[1]) * c0
    diag(s) <- diag(c0)
    s <- exp(p[2]) * s + diag(variance[ok])
    u <- tryCatch(chol(s), error = function(cond) NULL)
    if (is.null(u)) return(1e10)
    z <- backsolve(u, cbind(1, y), transpose = TRUE)
    m <- sum(z[, 1] * z[, 2]) / sum(z[, 1]^2)
    2 * sum(log(diag(u))) + sum((z[, 2] - m * z[, 1])^2) + log(sum(z[, 1]^2))
  }
  start <- log(max(stats::var(y), 1e-6))
  fits <- lapply(c(-2, 2), function(l) stats::optim(c(l, start), minus_log_lik))
  best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  stats::plogis(best$par[1])
}
# `n`: matrix of rows (sites, or sites x surveys) x species; `space`: one row per row of `n`
auxiliary <- function(n, e, space, vcv, distance) {
  fits <- niche_glm(n, e)
  get <- function(what) vapply(fits, `[[`, numeric(1), what)
  sigma <- get("sigma")
  mu <- vapply(fits, `[[`, numeric(nrow(n)), "mu")
  used <- colSums(is.na(mu)) == 0
  out <- c(aux_niche_breadth = stats::median(log(sigma), na.rm = TRUE),
           aux_niche_breadth_sd = stats::sd(log(sigma), na.rm = TRUE),
           aux_niche_concave = sum(is.finite(sigma)) / sum(used),
           aux_signal = signal_ml(get("optimum"), get("variance"), vcv))
  # moments: residuals of abundance and of the total of the others on the expected abundance
  total <- rowSums(n)
  cross <- vapply(which(used), function(i) {
    rows <- mu[, i] >= min_expected
    others <- total[rows] - n[rows, i]
    if (sum(rows) < min_records || stats::sd(others) == 0) return(c(NA_real_, NA_real_))
    x <- qr(cbind(1, mu[rows, i]))
    ry <- qr.resid(x, n[rows, i])
    ro <- qr.resid(x, others)
    c(sum(ry * ro), sum(ro^2))
  }, numeric(2))
  cross <- cross[, is.finite(cross[1, ]) & cross[2, ] > 1e-8, drop = FALSE]
  common <- sum(cross[1, ]) / sum(cross[2, ])
  out <- c(out, aux_moment_mean = if (ncol(cross) >= 2) common else NA_real_,
           aux_moment_sd = if (ncol(cross) >= 2) {
             sqrt(sum(cross[2, ] * (cross[1, ] / cross[2, ] - common)^2) / sum(cross[2, ]))
           } else NA_real_)
  # residual associations: Dunn-Smyth residuals, negative binomial with the size by moments
  z <- vapply(which(used), function(i) {
    y <- n[, i]
    m <- mu[, i]
    excess <- sum((y - m)^2 - m)
    size <- if (excess > 0) sum(m^2) / excess else Inf
    p <- function(q) stats::pnbinom(q, size = size, mu = m)
    u <- stats::runif(length(y), p(y - 1), p(y))
    stats::qnorm(pmin(pmax(u, 1e-10), 1 - 1e-10))
  }, numeric(nrow(n)))
  pairs <- if (sum(used) >= 3) stats::cor(z)[upper.tri(diag(sum(used)))] else NA_real_
  d <- if (sum(used) >= 3) distance[used, used][upper.tri(diag(sum(used)))] else NA_real_
  hellinger <- sqrt(n[total > 0, , drop = FALSE] / total[total > 0])
  x_env <- cbind(e, e^2)[total > 0, , drop = FALSE]
  x_space <- space[total > 0, , drop = FALSE]
  r2 <- if (sum(total > 0) > ncol(space) + 4 && sum((scale(hellinger, scale = FALSE))^2) > 0) {
    c(adjusted_r2(hellinger, x_env), adjusted_r2(hellinger, x_space),
      adjusted_r2(hellinger, cbind(x_env, x_space)))
  } else rep(NA_real_, 3)
  c(out, aux_residual_mean = mean(pairs), aux_residual_sd = stats::sd(pairs),
    aux_residual_negative = mean(pairs < 0),
    aux_space_env = r2[3] - r2[2], aux_space_space = r2[3] - r2[1], aux_space_both = r2[3],
    exploratory_phylo = if (length(pairs) >= 3) stats::cor(pairs, d) else NA_real_)
}
# rows of an array of sites x species x surveys stacked, with the site of each row
stack_surveys <- function(a) {
  do.call(rbind, lapply(seq_len(dim(a)[3]), function(k) matrix(a[, , k], dim(a)[1], dim(a)[2],
                                                               dimnames = dimnames(a)[1:2])))
}
auxiliary_views <- function(a, shared) {
  species <- shared$tree$tip.label
  dimnames(a)[[2]] <- if (is.null(dimnames(a)[[2]])) species else dimnames(a)[[2]]
  e <- shared$landscape$env
  vcv <- shared$vcv[dimnames(a)[[2]], dimnames(a)[[2]]]
  distance <- shared$phylo[dimnames(a)[[2]], dimnames(a)[[2]]]
  last <- a[, , dim(a)[3]]
  k <- dim(a)[3]
  sites <- rep(seq_len(dim(a)[1]), k)
  list(survey = auxiliary(last, e, shared$space, vcv, distance),
       series = auxiliary(stack_surveys(a), e[sites], shared$space[sites, ], vcv, distance))
}
make_shared <- function(side) {
  set.seed(20261107)
  tree <- treeshapesim::sim_tree_shape(30)
  landscape <- landscape_grid(side = side)
  list(tree = tree, landscape = landscape, vcv = ape::vcv(tree),
       phylo = ape::cophenetic.phylo(tree),
       space = space_vectors(landscape$dist, n_space[[as.character(side)]]))
}
one_run <- function(scenario, shared, competition = "phylo") {
  simulate_metacommunity(shared$landscape,
                         species_traits(shared$tree, scenario$lambda,
                                        sigma_mean = scenario$sigma_mean, sigma_sd = 2),
                         competition_matrix(shared$tree, competition,
                                            inter_max = scenario$inter_max),
                         dispersal = 10^scenario$log_dispersal, n_steps = 1000,
                         record_steps = seq(800, 1000, by = 50))
}
draw_prior <- function(n) as.data.frame(lapply(prior, function(r) stats::runif(n, r[1], r[2])))

# ✅ Known cases ----
if (mode == "check") {
  set.seed(1)
  sh <- make_shared(10)
  species <- sh$tree$tip.label
  e <- sh$landscape$env
  z <- scale(e)[, 1]
  means <- function(n_rep, f) rowMeans(replicate(n_rep, f()), na.rm = TRUE)
  run <- function(n) auxiliary(`dimnames<-`(n, list(NULL, species)), e, sh$space, sh$vcv, sh$phylo)
  counts <- function(mu) matrix(stats::rpois(length(mu), mu), nrow(mu))
  gauss <- function(optimum, sigma) 20 * exp(-outer(e, optimum, "-")^2 / (2 * sigma^2))
  cat("\n1. niche breadth, independent species: true, estimated\n")
  for (sigma in c(5, 10, 20)) {
    m <- means(20, function() run(counts(gauss(stats::runif(30, 0, 100), sigma))))
    cat(sigma, round(exp(m["aux_niche_breadth"]), 2), " residual mean",
        round(m["aux_residual_mean"], 3), " moment mean", round(m["aux_moment_mean"], 3), "\n")
  }
  cat("2. phylogenetic signal: true lambda, mean estimate\n")
  for (l in c(0, 0.5, 1)) {
    v <- l * sh$vcv
    diag(v) <- diag(sh$vcv)
    u <- chol(v / max(v))
    m <- mean(replicate(60, signal_ml(drop(stats::rnorm(30) %*% u) * 20 + stats::rnorm(30, 0, 3),
                                      rep(9, 30), sh$vcv)))
    cat(l, round(m, 2), "\n")
  }
  cat("3. linear competition of strength a, carrying capacity on the environment plus noise\n")
  for (a in c(0, 0.01, 0.03)) {
    m <- means(20, function() {
      k <- 30 + gauss(stats::runif(30, 0, 100), 20) + stats::rnorm(3000, 0, 3)
      n <- t(solve(diag(1 - a, 30) + a, t(k)))
      run(counts(pmax(n, 0)))
    })
    cat(a, " moment mean", round(m["aux_moment_mean"], 4), " residual mean",
        round(m["aux_residual_mean"], 4), "\n")
  }
  cat("4. composition on environment only, on space only, on neither: env | space, space | env\n")
  drivers <- list(env = z, space = sh$space[, 1] * 10, none = z * 0)
  for (d in names(drivers)) {
    m <- means(20, function() run(counts(exp(2 + outer(drivers[[d]], stats::rnorm(30, 0, 0.7))))))
    cat(d, round(m[c("aux_space_env", "aux_space_space")], 3), "\n")
  }
}

# ⏱️ Pilot ----
if (mode == "pilot") {
  sh <- make_shared(side)
  set.seed(20261229)
  draws <- draw_prior(n_pilot)
  time <- function(expr) system.time(expr)[["elapsed"]]
  one <- function(i) {
    set.seed(20261229 + i)
    seconds <- numeric()
    seconds["simulation"] <- time(sim <- one_run(draws[i, ], sh))
    seconds["detection"] <- time(obs <- observe_detection(sim, 10^draws$log_detection[i],
                                                          visits = 3))
    seconds["global_perfect"] <- time(g1 <- summary_stats(sim, sh$tree, n_null = 49))
    seconds["global_observed"] <- time(g2 <- summary_stats(obs, sh$tree, n_null = 49))
    seconds["aux_perfect"] <- time(a1 <- auxiliary_views(sim$history, sh))
    seconds["aux_observed"] <- time(a2 <- auxiliary_views(obs$series, sh))
    # agreement of the residual summaries with a joint model, on the last survey
    joint <- c(mean = NA_real_, sd = NA_real_)
    if (requireNamespace("gllvm", quietly = TRUE) && i <= 20) {
      y <- sim$history[, , dim(sim$history)[3]]
      y <- y[, colSums(y > 0) >= min_records, drop = FALSE]
      if (ncol(y) >= 3) {
        x <- data.frame(e = as.numeric(scale(sh$landscape$env)))
        seconds["gllvm"] <- time(fit <- tryCatch(suppressWarnings(suppressMessages(
          gllvm::gllvm(y, x, formula = ~ e + I(e^2), family = "negative.binomial", num.lv = 2,
                       sd.errors = FALSE, seed = 1))), error = function(cond) NULL))
        if (!is.null(fit) && isTRUE(fit$convergence)) {
          r <- gllvm::getResidualCor(fit)
          joint <- c(mean = mean(r[upper.tri(r)]), sd = stats::sd(r[upper.tri(r)]))
        }
      }
    }
    list(seconds = seconds, joint = joint, richness = sum(colSums(sim$abundance) > 0),
         stats = c(global_perfect = list(g1), global_observed = list(g2),
                   stats::setNames(a1, paste0("aux_perfect_", names(a1))),
                   stats::setNames(a2, paste0("aux_observed_", names(a2)))))
  }
  runs <- parallel::mclapply(seq_len(n_pilot), function(i) {
    tryCatch(one(i), error = function(cond) {
      cat("run", i, "failed:", conditionMessage(cond), "\n")
      NULL
    })
  }, mc.cores = cores)
  runs <- runs[!vapply(runs, is.null, logical(1))]
  cat("\nsides:", side, " runs:", length(runs), "of", n_pilot, "\nmean seconds\n")
  steps <- c("simulation", "detection", "global_perfect", "global_observed", "aux_perfect",
             "aux_observed", "gllvm")
  print(round(vapply(steps, function(s) {
    mean(vapply(runs, function(x) x$seconds[s], numeric(1)), na.rm = TRUE)
  }, numeric(1)), 3))
  cat("share of missing or infinite values, statistics above 0, and rows with any\n")
  for (v in names(runs[[1]]$stats)) {
    m <- do.call(rbind, lapply(runs, function(x) x$stats[[v]]))
    bad <- !is.finite(m)
    cat(v, " any:", round(mean(rowSums(bad) > 0), 3), "\n")
    if (any(bad)) print(round(colMeans(bad)[colSums(bad) > 0], 3))
  }
  joint <- do.call(rbind, lapply(runs, `[[`, "joint"))
  mine <- do.call(rbind, lapply(runs, function(x) x$stats$aux_perfect_survey))
  both <- is.finite(joint[, 1]) & is.finite(mine[, "aux_residual_mean"])
  cat("gllvm: fitted", sum(both), " Spearman of mean and sd:",
      round(stats::cor(joint[both, 1], mine[both, "aux_residual_mean"], method = "spearman"), 2),
      round(stats::cor(joint[both, 2], mine[both, "aux_residual_sd"], method = "spearman"), 2),
      "\n")
}

# 🔁 Simulations of the study ----
stamp <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "America/Campo_Grande"), ..., "\n")
}
job <- paste0(table_name, "_", side)
# summaries of the residual correlations of a joint model; NA if it cannot be fitted
joint_summaries <- function(y, e) {
  out <- c(gllvm_mean = NA_real_, gllvm_sd = NA_real_, gllvm_negative = NA_real_)
  y <- y[, colSums(y > 0) >= min_records, drop = FALSE]
  if (ncol(y) < 3) return(out)
  fit <- tryCatch(suppressWarnings(suppressMessages(
    gllvm::gllvm(y, data.frame(e = as.numeric(scale(e))), formula = ~ e + I(e^2),
                 family = "negative.binomial", num.lv = 2, sd.errors = FALSE, seed = 1))),
    error = function(cond) NULL)
  if (is.null(fit) || !isTRUE(fit$convergence)) return(out)
  r <- gllvm::getResidualCor(fit)
  r <- r[upper.tri(r)]
  c(gllvm_mean = mean(r), gllvm_sd = stats::sd(r), gllvm_negative = mean(r < 0))
}
# the grid in blocks of 2 x 2 sites: individuals summed, environment and position averaged
coarsen <- function(shared, side) {
  xy <- as.matrix(shared$landscape$coords)
  block <- xy[, 1] %/% 2 + (side / 2) * (xy[, 2] %/% 2) + 1
  corner <- which(xy[, 1] %% 2 == 0 & xy[, 2] %% 2 == 0)
  corner <- corner[order(block[corner])]
  average <- function(v) as.numeric(tapply(v, block, mean))
  distance <- shared$landscape$dist[corner, corner]
  out <- shared
  out$block <- block
  out$landscape <- list(env = average(shared$landscape$env), dist = distance,
                        coords = data.frame(x = average(xy[, 1]), y = average(xy[, 2])))
  out$space <- space_vectors(distance, n_space[[as.character(side / 2)]])
  out
}
add_prefix <- function(x, prefix) stats::setNames(x, paste0(prefix, "__", names(x)))
study_run <- function(i, draw, shared, coarse) {
  set.seed(20270000 + i)
  if (table_name == "axis2") {
    first <- species_traits(shared$tree, draw$lambda, sigma_mean = draw$sigma_mean, sigma_sd = 2)
    second <- species_traits(shared$tree, 0, sigma_mean = 30, sigma_sd = 2, rmax_range = c(1, 1))
    raw <- simulate_metacommunity(shared$landscape, list(axis1 = first, axis2 = second),
                                  competition_matrix(shared$tree, "phylo",
                                                     inter_max = draw$inter_max),
                                  dispersal = 10^draw$log_dispersal, n_steps = 1000,
                                  record_steps = seq(800, 1000, by = 50))
    # what an observer has: the first axis and the optima on it
    sites <- rownames(raw$abundance)
    sim <- mc_data(raw$abundance, tree = shared$tree, traits = first, series = raw$history,
                   env = data.frame(env = shared$landscape$env, row.names = sites),
                   coords = `rownames<-`(as.matrix(shared$landscape$coords), sites))
    series <- raw$history
  } else {
    sim <- one_run(draw, shared, if (table_name == "random") "random" else "phylo")
    series <- sim$history
  }
  obs <- observe_detection(sim, 10^draw$log_detection, visits = 3)
  temporal <- c("cv_population", "cv_site", "cv_regional", "turnover")
  views <- function(data, a, shared, detection) {
    global <- summary_stats(data, shared$tree, n_null = 49)
    aux <- auxiliary_views(a, shared)
    c(add_prefix(c(global[setdiff(names(global), temporal)], aux$survey),
                 paste0("survey_", detection)),
      add_prefix(c(global, aux$series), paste0("series_", detection)))
  }
  out <- c(views(sim, series, shared, "perfect"), views(obs, obs$series, shared, "observed"))
  if (table_name != "random" && side <= 10) {
    out <- c(out, add_prefix(joint_summaries(series[, , dim(series)[3]], shared$landscape$env),
                             "survey_perfect"))
  }
  if (!is.null(coarse)) {
    a <- apply(series, c(2, 3), function(v) tapply(v, coarse$block, sum))
    dimnames(a)[[1]] <- paste0("block", seq_len(dim(a)[1]))
    block <- mc_data(a[, , dim(a)[3]], tree = shared$tree, traits = sim$traits, series = a,
                     env = data.frame(env = coarse$landscape$env, row.names = rownames(a)),
                     coords = `rownames<-`(as.matrix(coarse$landscape$coords), rownames(a)))
    out <- c(out, views(block, a, coarse, "blocks"))
  }
  out
}
if (mode == "simulate") {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  shared <- make_shared(side)
  if (table_name == "axis2") {
    # the same tree and first axis, with a second one
    set.seed(20261107)
    invisible(treeshapesim::sim_tree_shape(30))
    two <- landscape_grid(side = side, n_axes = 2)
    stopifnot(isTRUE(all.equal(two$env, shared$landscape$env)))
    shared$landscape <- two
  }
  coarse <- if (side == 20) coarsen(shared, side)
  set.seed(20270000)
  draws <- draw_prior(n_ref + n_test)
  # axis2 is only a test set: the test rows of the main table
  rows <- if (table_name == "axis2") n_ref + seq_len(n_test) else seq_len(n_ref + n_test)
  chunks <- split(rows, ceiling(seq_along(rows) / chunk))
  started <- Sys.time()
  for (k in seq_along(chunks)) {
    file <- file.path(dir, sprintf("%s_%04d.rds", job, k))
    if (file.exists(file)) next
    runs <- parallel::mclapply(chunks[[k]], function(i) {
      tryCatch(study_run(i, draws[i, ], shared, coarse), error = function(cond) {
        structure(conditionMessage(cond), class = "failed")
      })
    }, mc.cores = cores, mc.set.seed = FALSE)
    ok <- vapply(runs, is.numeric, logical(1))
    if (!all(ok)) {
      stamp(job, "chunk", k, sum(!ok), "failed, for example run", chunks[[k]][!ok][1], ":",
            as.character(unlist(runs[!ok][1])))
    }
    if (mean(ok) < 0.95) stop("more than 5% of a chunk failed")
    saveRDS(cbind(row = chunks[[k]][ok], draws[chunks[[k]][ok], ],
                  as.data.frame(do.call(rbind, runs[ok]))), paste0(file, ".part"))
    invisible(file.rename(paste0(file, ".part"), file))
    done <- as.numeric(difftime(Sys.time(), started, units = "mins"))
    stamp(job, "chunk", k, "of", length(chunks), "at", round(done, 1), "min")
  }
}

# 🌲 Forests and scores ----
read_table <- function(name) {
  files <- list.files(dir, paste0("^", name, "_[0-9]{4}[.]rds$"), full.names = TRUE)
  do.call(rbind, lapply(files, readRDS))
}
four <- setdiff(names(prior), "log_detection")
view_of <- function(d, view) {
  columns <- startsWith(names(d), paste0(view, "__"))
  out <- d[columns]
  names(out) <- sub(paste0(view, "__"), "", names(out), fixed = TRUE)
  cbind(d[c("row", names(prior))], out)
}
sets_of <- function(statistics, parameter) {
  own <- grepl("^(aux|exploratory|gllvm)_", statistics)
  global <- statistics[!own]
  aux <- statistics[startsWith(statistics, "aux_")]
  if (parameter != "lambda") aux <- setdiff(aux, "aux_signal")
  sets <- list(global = global, all = c(global, aux))
  if (parameter == "inter_max") {
    sets$moments <- c(global, grep("^aux_moment", aux, value = TRUE))
    sets$residual <- c(global, grep("^aux_residual", aux, value = TRUE))
    if (any(startsWith(statistics, "gllvm_"))) {
      sets$gllvm <- c(global, grep("^gllvm_", statistics, value = TRUE))
    }
  }
  sets
}
complete <- function(d, columns) rowSums(!is.finite(as.matrix(d[columns]))) == 0
# predictions for the test rows, in pieces because the weights of the forests take memory
predictions <- function(fit, test) {
  pieces <- split(seq_len(nrow(test)), ceiling(seq_len(nrow(test)) / 500))
  do.call(rbind, lapply(pieces, function(k) {
    e <- predict(fit, test[k, ], cores = cores)
    data.frame(row = test$row[k], truth = test[[fit$parameters]][k], estimate = e$estimate,
               low = e$low, high = e$high)
  }))
}
if (mode == "score") {
  d <- read_table(job)
  extra <- if (table_name == "main" && side == 10) read_table("axis2_10")
  stopifnot(nrow(d) > 0)
  views <- unique(sub("__.*", "", grep("__", names(d), value = TRUE)))
  out <- list()
  for (view in views) {
    v <- view_of(d, view)
    v <- v[colSums(!is.na(v)) > 0]
    statistics <- setdiff(names(v), c("row", names(prior)))
    if (!is.null(extra)) x <- view_of(extra, view)
    for (p in four) {
      sets <- sets_of(statistics, p)
      used <- unique(unlist(sets))
      ok <- complete(v, used)
      train <- v[ok & v$row <= n_ref, ]
      test <- v[ok & v$row > n_ref, ]
      for (set in names(sets)) {
        fit <- abc_fit(structure(train[c(p, sets[[set]])], prior = prior[p], parameters = p,
                                 statistics = sets[[set]], class = c("mc_abc_table", "data.frame")),
                       ntree = ntree, cores = cores)
        stopifnot(setequal(fit$statistics, sets[[set]]))
        out[[length(out) + 1]] <- cbind(table = table_name, side = side, view = view,
                                        parameter = p, set = set, missing = mean(!ok),
                                        predictions(fit, test))
        if (p == "inter_max" && !is.null(extra)) {
          okx <- complete(x, used)
          out[[length(out) + 1]] <- cbind(table = "axis2", side = side, view = view,
                                          parameter = p, set = set, missing = mean(!okx),
                                          predictions(fit, x[okx, ]))
        }
      }
      stamp(job, view, p, "missing", round(mean(!ok), 4))
    }
  }
  saveRDS(do.call(rbind, out), file.path(dir, paste0("scores_", job, ".rds")))
}

# ⚖️ Criteria ----
if (mode == "criteria") {
  files <- list.files(dir, "^scores_.*[.]rds$", full.names = TRUE)
  p_all <- do.call(rbind, lapply(files, readRDS))
  range_of <- vapply(prior, diff, numeric(1))
  error <- function(truth, estimate) {
    sum((truth - estimate)^2) / sum((truth - mean(truth))^2)
  }
  # predictions of several sets for the same rows, side by side
  wide <- function(d, sets) {
    parts <- lapply(sets, function(s) d[d$set == s, ])
    rows <- Reduce(intersect, lapply(parts, `[[`, "row"))
    parts <- lapply(parts, function(x) x[match(rows, x$row), ])
    list(row = rows, truth = parts[[1]]$truth,
         estimate = stats::setNames(lapply(parts, `[[`, "estimate"), sets))
  }
  interval <- function(n, f) {
    set.seed(1)
    b <- replicate(n_boot, f(sample.int(n, replace = TRUE)))
    stats::setNames(stats::quantile(b, c(0.025, 0.975), names = FALSE), c("lo", "hi"))
  }
  key <- c("table", "side", "view", "parameter", "set")
  scores <- do.call(rbind, lapply(split(p_all, p_all[key], drop = TRUE), function(d) {
    ci <- interval(nrow(d), function(k) 1 - error(d$truth[k], d$estimate[k]))
    data.frame(d[1, key], n = nrow(d), missing = d$missing[1],
               r2 = 1 - error(d$truth, d$estimate), r2_lo = ci["lo"], r2_hi = ci["hi"],
               coverage = mean(d$truth >= d$low & d$truth <= d$high),
               bias = mean(d$estimate - d$truth) / range_of[[d$parameter[1]]], row.names = NULL)
  }))
  rownames(scores) <- NULL
  scores$read <- scores$missing <= 0.05
  find <- function(tab, s, v, p, set) {
    scores[scores$table == tab & scores$side == s & scores$view == v & scores$parameter == p &
             scores$set == set, ]
  }
  cells <- unique(p_all[p_all$table != "axis2", key[1:4]])
  cells <- cells[order(cells$parameter, cells$table, cells$side, cells$view), ]
  pick <- function(cell) {
    p_all[p_all$table == cell$table & p_all$side == cell$side & p_all$view == cell$view &
            p_all$parameter == cell$parameter, ]
  }
  # C1 and C4: relative fall of the error when a set is added to the global statistics
  fall_of <- function(cell, set) {
    w <- wide(pick(cell), c("global", set))
    f <- function(k) {
      1 - error(w$truth[k], w$estimate[[set]][k]) / error(w$truth[k], w$estimate$global[k])
    }
    s <- find(cell$table, cell$side, cell$view, cell$parameter, set)
    g <- find(cell$table, cell$side, cell$view, cell$parameter, "global")
    fall <- f(seq_along(w$truth))
    ci <- interval(length(w$truth), f)
    data.frame(cell, set = set, r2_global = g$r2, r2_set = s$r2, fall = fall, lo = ci["lo"],
               hi = ci["hi"], coverage = s$coverage, missing = s$missing, read = s$read,
               helps = fall >= 0.2 & ci["lo"] > 0 & s$coverage >= 0.85 & s$read, row.names = NULL)
  }
  each <- function(d, f) do.call(rbind, lapply(seq_len(nrow(d)), function(i) f(d[i, ])))
  c1 <- each(cells, function(cell) fall_of(cell, "all"))
  # C2: error of residual, and of gllvm, minus the error of moments (positive: moments better)
  competition <- cells[cells$parameter == "inter_max", ]
  parts <- each(competition, function(cell) {
    sets <- intersect(c("moments", "residual", "gllvm"), pick(cell)$set)
    do.call(rbind, lapply(sets, function(set) fall_of(cell, set)))
  })
  c2 <- each(competition, function(cell) {
    rivals <- intersect(c("residual", "gllvm"), pick(cell)$set)
    do.call(rbind, lapply(rivals, function(rival) {
      w <- wide(pick(cell), c("moments", rival))
      f <- function(k) {
        error(w$truth[k], w$estimate[[rival]][k]) - error(w$truth[k], w$estimate$moments[k])
      }
      ci <- interval(length(w$truth), f)
      data.frame(cell, rival = rival, difference = f(seq_along(w$truth)), lo = ci["lo"],
                 hi = ci["hi"], best = if (ci["lo"] > 0) "moments" else if (ci["hi"] < 0) rival
                 else "neither", row.names = NULL)
    }))
  })
  # C3: fall of the error with all the statistics from one size to the next
  c3 <- each(unique(cells[cells$table == "main" & !startsWith(cells$view, "survey_blocks") &
                            !startsWith(cells$view, "series_blocks"), c("view", "parameter")]),
             function(cell) {
    e <- vapply(c(5, 10, 20), function(s) {
      r <- 1 - find("main", s, cell$view, cell$parameter, "all")$r2
      if (length(r)) r else NA_real_
    }, numeric(1))
    data.frame(cell, r2_25 = 1 - e[1], r2_100 = 1 - e[2], r2_400 = 1 - e[3],
               fall_25_100 = 1 - e[2] / e[1], fall_100_400 = 1 - e[3] / e[2],
               worth_100 = 1 - e[2] / e[1] >= 0.2, worth_400 = 1 - e[3] / e[2] >= 0.2)
  })
  # C5: the unmeasured gradient
  c5 <- scores[scores$table == "axis2", ]
  c5$passes <- c5$coverage >= 0.85 & abs(c5$bias) < 0.1 & c5$read
  # C6: fall of the error with sites minus the fall with blocks, on the same simulations
  c6 <- if (any(cells$side == 20)) do.call(rbind, lapply(c("survey", "series"), function(v) {
    get <- function(detection) {
      wide(pick(data.frame(table = "main", side = 20, view = paste0(v, "_", detection),
                           parameter = "inter_max")), c("global", "all"))
    }
    fine <- get("perfect")
    blocks <- get("blocks")
    rows <- intersect(fine$row, blocks$row)
    part <- function(w) {
      i <- match(rows, w$row)
      list(truth = w$truth[i], global = w$estimate$global[i], all = w$estimate$all[i])
    }
    a <- part(fine)
    b <- part(blocks)
    fall <- function(w, k) 1 - error(w$truth[k], w$all[k]) / error(w$truth[k], w$global[k])
    f <- function(k) fall(a, k) - fall(b, k)
    ci <- interval(length(rows), f)
    data.frame(view = v, fall_sites = fall(a, seq_along(rows)),
               fall_blocks = fall(b, seq_along(rows)), lo = ci["lo"], hi = ci["hi"],
               smaller_with_blocks = ci["lo"] > 0, row.names = NULL)
  }))
  # POST HOC, added after the results: C5 says nothing about the gain itself. Does the fall of the
  # error for inter_max survive the unmeasured gradient? Same test draws with and without it.
  post_hoc <- do.call(rbind, lapply(c("main", "axis2"), function(tab) {
    d <- p_all[p_all$table == tab & p_all$side == 10 & p_all$parameter == "inter_max", ]
    grid <- expand.grid(set = c("all", "moments", "residual"), view = unique(d$view),
                        stringsAsFactors = FALSE)
    each(grid, function(cell) {
      w <- wide(d[d$view == cell$view, ], c("global", cell$set))
      f <- function(k) {
        1 - error(w$truth[k], w$estimate[[cell$set]][k]) / error(w$truth[k], w$estimate$global[k])
      }
      ci <- interval(length(w$truth), f)
      data.frame(table = tab, view = cell$view, set = cell$set,
                 r2_global = 1 - error(w$truth, w$estimate$global),
                 r2_set = 1 - error(w$truth, w$estimate[[cell$set]]),
                 fall = f(seq_along(w$truth)), lo = ci["lo"], hi = ci["hi"], row.names = NULL)
    })
  }))
  # coverage by thirds of dispersal, with all the statistics
  set.seed(20270000)
  dispersal <- draw_prior(n_ref + n_test)$log_dispersal
  third <- cut(dispersal, seq(prior$log_dispersal[1], prior$log_dispersal[2], length.out = 4),
               labels = c("low", "middle", "high"), include.lowest = TRUE)
  a <- p_all[p_all$set == "all" & p_all$table != "axis2", ]
  thirds <- stats::aggregate(list(coverage = a$truth >= a$low & a$truth <= a$high),
                             c(a[key[1:4]], list(dispersal = third[a$row])), mean)
  thirds$warning <- thirds$coverage < 0.8
  out <- list(scores = scores, c1 = c1, sets = parts, c2 = c2, c3 = c3, c5 = c5, c6 = c6,
              thirds = thirds, post_hoc = post_hoc,
              settings = list(n_ref = n_ref, n_test = n_test, ntree = ntree))
  saveRDS(out, Sys.getenv("OUTPUT", "data-raw/abc_auxiliary.rds"))
  show <- function(title, x) {
    cat("\n", title, "\n")
    print(x, digits = 3, row.names = FALSE)
  }
  show("C1 (random: C4)", c1)
  show("each family for inter_max", parts)
  show("C2", c2)
  show("C3", c3)
  show("C5", c5)
  show("C6", c6)
  show("post hoc: fall for inter_max with 100 sites, without and with the unmeasured gradient",
       post_hoc)
  show("coverage below 80% in a third of dispersal", thirds[thirds$warning, ])
}
