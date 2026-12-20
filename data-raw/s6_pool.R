# 🌳 S6 of the DAMOCLES paper (dev/plano-artigo-damocles.md, "S6. Pool mal especificado"):
# how fitting DAMOCLES to the union of the species observed in the communities, instead of the
# true regional pool, biases colonisation (gamma), local extinction (mu) and the covariate slope
# (beta), and changes the size and power of the tests among regimes.
#
# Design
# 1. Trees and communities as in S2 and S6b (data-raw/s2_power.R, data-raw/s6_detection.R): a
#    true pool of 250 species, sim_shift_tree(250, 1, 2) redrawn until the focal regime holds
#    0.25 of the tips (factor 0.8-1.2); n = 14 or 40 communities simulated with
#    simulate_damocles().
# 2. Two base rates:
#    - "high": gamma = 5, mu = 1 in the background, as in S2 and S6b. Each community holds about
#      a third of the pool, so the union of 14 communities already holds 94-100% of the 250
#      species (pilot of 2026-12-20): the misspecification is mild.
#    - "low": gamma = 0.5, mu = 1, calibrated in the same pilot so that the union of 14
#      communities holds about half the pool (mean 137 of 250, richness ~16), as the 112
#      species observed in Benicio et al. (2021) are about half the regional pool of 222.
# 3. Effects, as in S6b: none (ratio 1, for the size), or gamma or mu of the focal regime
#    multiplied by 1.5 or 3. Covariate settings, as in S3 (data-raw/s3_integration.R): a
#    Brownian log x along the edges (sd 0.5 among edges), gamma = base * exp(beta * (log x -
#    mean)), beta 0 or 1, no regimes.
# 4. Each replicate (one tree, one set of communities) is fitted twice, paired:
#    (i) true pool: the 250-tip tree, species never observed kept as absences in every
#        community;
#    (ii) observed union: species never observed are dropped from the matrix and pruned from the
#        tree (ape::keep.tip(), which keeps it ultrametric). When the most recent common
#        ancestor of the observed species is younger than the root of the pool, a root edge
#        restores the original root age, so both fits start the process at the same time.
#        Regimes and covariate of a pruned edge come from the original edges it merges: the
#        regime of its lower end (the convention of sim_shift_tree()) and the length-weighted
#        mean of log x along the merged path.
#    Regime settings: the four models of S2 layer C (constant; gamma, mu or both free per
#    regime; alternatives started from the constant estimates). Covariate settings: constant
#    and gamma with the covariate (beta_gamma).
#
# Inputs: none (simulation). Outputs: data-raw/s6_pool.rds (list of settings, results, summary,
# minutes), written atomically; one checkpoint per replicate in JOBS (ignored by git), skipped
# on a rerun unless OVERWRITE=1.
# Run: nice -n 10 Rscript data-raw/s6_pool.R (environment variables in Settings).

# ⚙️ Settings ----
# ====
workers <- as.integer(Sys.getenv("WORKERS", "14")) # processes; at most 14 on this machine
reps <- as.integer(Sys.getenv("REPS", "200")) # replicates per setting
only <- Sys.getenv("SETTINGS", "") # e.g. "1,5": run only these settings (pilot)
overwrite <- Sys.getenv("OVERWRITE", "0") == "1" # TRUE: refit replicates already saved
n_tips <- 250 # true pool
focal_fraction <- 0.25 # share of tips in the focal regime
base_rates <- list(high = c(gamma = 5, mu = 1), low = c(gamma = 0.5, mu = 1))
ratios <- c(1.5, 3) # effects in the focal regime
betas <- c(0, 1) # covariate slopes
n_comms <- c(14, 40)
seed_base <- 6060 # seed of a replicate: seed_base + 10000 * setting + rep

# 📁 Paths ----
# ====
jobs_dir <- Sys.getenv("JOBS", "data-raw/s6_jobs_pool")
out <- Sys.getenv("OUT", "data-raw/s6_pool.rds")

suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE))
options(comdynamite.cite = FALSE)
RNGkind("L'Ecuyer-CMRG")
dir.create(jobs_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
say <- function(...) message("⏱️ ", stamp(), " ", ...)

# 1️⃣ Settings table ----
# ====
regime_settings <- rbind(
  expand.grid(base = names(base_rates), n_comm = n_comms, kind = "regimes", ratio = 1,
              effect = "none", beta = NA, stringsAsFactors = FALSE),
  expand.grid(base = names(base_rates), n_comm = n_comms, kind = "regimes", ratio = ratios,
              effect = c("gamma", "mu"), beta = NA, stringsAsFactors = FALSE))
covariate_settings <- expand.grid(base = names(base_rates), n_comm = n_comms, kind = "covariate",
                                  ratio = NA, effect = "beta", beta = betas,
                                  stringsAsFactors = FALSE)
settings <- rbind(regime_settings, covariate_settings)
settings$setting <- seq_len(nrow(settings))

# 2️⃣ Simulation and fitting ----
# ====
quiet <- function(x) suppressWarnings(x)
focal_tree <- function(max_tries = 1000) {
  for (i in seq_len(max_tries)) {
    sim <- sim_shift_tree(n_tips, 1, 2)
    f <- mean(sim$tip_regime > 0)
    if (f >= 0.8 * focal_fraction && f <= 1.2 * focal_fraction) return(sim)
  }
  stop("no tree with the focal fraction in ", max_tries, " tries", call. = FALSE)
}
# Brownian log x along the edges, scaled to sd 0.5 (as in data-raw/s3_integration.R).
log_rate_edges <- function(tree) {
  ord <- ape::reorder.phylo(tree, "cladewise", index.only = TRUE)
  z <- numeric(nrow(tree$edge))
  for (e in ord) {
    parent_edge <- which(tree$edge[, 2] == tree$edge[e, 1])
    z[e] <- (if (length(parent_edge)) z[parent_edge] else 0) + stats::rnorm(1)
  }
  0.5 * (z - mean(z)) / stats::sd(z)
}
simulate <- function(s) {
  sim <- focal_tree()
  base <- base_rates[[s$base]]
  n_edge <- nrow(sim$tree$edge)
  gamma <- rep(base[["gamma"]], n_edge)
  mu <- rep(base[["mu"]], n_edge)
  log_x <- NULL
  if (s$kind == "regimes") {
    focal <- sim$regimes != "0"
    if (s$effect == "gamma") gamma[focal] <- gamma[focal] * s$ratio
    if (s$effect == "mu") mu[focal] <- mu[focal] * s$ratio
  } else {
    log_x <- log_rate_edges(sim$tree)
    gamma <- base[["gamma"]] * exp(s$beta * (log_x - mean(log_x)))
  }
  list(sim = sim, log_x = log_x,
       comm = simulate_damocles(sim$tree, gamma, mu, n = s$n_comm))
}

# Pruning to the observed union. Each edge of the pruned tree ends at a node that is the most
# recent common ancestor (in the full tree) of its tips; it merges the full-tree edges on the
# path from that node up to the node of its parent. The regime is the one of the lowest of them,
# the covariate the length-weighted mean of their log x.
prune_to_union <- function(tree, observed, regimes, log_x) {
  pruned <- ape::keep.tip(tree, observed)
  full_height <- max(ape::node.depth.edgelength(tree))
  height <- max(ape::node.depth.edgelength(pruned))
  if (height < full_height - 1e-8) pruned$root.edge <- full_height - height
  n_full <- ape::Ntip(tree)
  desc <- function(phy, node) {
    if (node <= ape::Ntip(phy)) phy$tip.label[node] else ape::extract.clade(phy, node)$tip.label
  }
  full_node <- vapply(pruned$edge[, 2], function(v) {
    tips <- desc(pruned, v)
    if (length(tips) == 1) match(tips, tree$tip.label) else as.integer(ape::getMRCA(tree, tips))
  }, integer(1))
  parent_full <- vapply(pruned$edge[, 1], function(v) {
    as.integer(ape::getMRCA(tree, desc(pruned, v)))
  }, integer(1))
  edge_of <- match(seq_len(max(tree$edge)), tree$edge[, 2]) # edge ending at each node
  new_regimes <- if (!is.null(regimes)) factor(as.character(regimes[edge_of[full_node]]),
                                               levels = levels(regimes))
  new_x <- NULL
  if (!is.null(log_x)) {
    new_x <- vapply(seq_along(full_node), function(k) {
      node <- full_node[k]
      path <- integer(0)
      while (node != parent_full[k]) {
        e <- edge_of[node]
        path <- c(path, e)
        node <- tree$edge[e, 1]
      }
      stats::weighted.mean(log_x[path], tree$edge.length[path])
    }, numeric(1))
  }
  stopifnot(ape::is.ultrametric(pruned),
            abs(height + (pruned$root.edge %||% 0) - full_height) < 1e-8)
  list(tree = pruned, regimes = new_regimes, log_x = new_x, root_edge = pruned$root.edge %||% 0,
       n_tips = ape::Ntip(pruned), n_full = n_full)
}

ll <- function(x) attr(x, "loglik_total")
lrt <- function(alt, null, df) stats::pchisq(pmax(2 * (ll(alt) - ll(null)), 0), df,
                                             lower.tail = FALSE)
fit_regimes <- function(comm, tree, regimes) {
  null <- quiet(damocles_fit(comm, tree, shared = TRUE))
  start <- c(null$gamma[1], null$mu[1])
  fit <- function(vary) quiet(damocles_fit(comm, tree, shared = TRUE, regimes = regimes,
                                           vary = vary, start = start))
  both <- fit("both")
  g <- fit("gamma")
  m <- fit("mu")
  data.frame(gamma_null = null$gamma[1], mu_null = null$mu[1],
             gamma_0 = both$gamma_0[1], gamma_1 = both$gamma_1[1],
             mu_0 = both$mu_0[1], mu_1 = both$mu_1[1], beta_gamma = NA_real_,
             ll_null = ll(null), ll_gamma = ll(g), ll_mu = ll(m), ll_both = ll(both),
             p_both = lrt(both, null, 2), p_gamma = lrt(g, null, 1), p_mu = lrt(m, null, 1),
             pick = if (ll(g) >= ll(m)) "gamma" else "mu",
             convergence = max(null$convergence, both$convergence, g$convergence,
                               m$convergence))
}
fit_covariate <- function(comm, tree, log_x) {
  null <- quiet(damocles_fit(comm, tree, shared = TRUE))
  start <- c(null$gamma[1], null$mu[1])
  cov <- quiet(damocles_fit(comm, tree, shared = TRUE, edge_covariate = exp(log_x),
                            vary = "gamma", start = start))
  data.frame(gamma_null = null$gamma[1], mu_null = null$mu[1],
             gamma_0 = cov$gamma[1], gamma_1 = NA_real_, mu_0 = cov$mu[1], mu_1 = NA_real_,
             beta_gamma = cov$beta_gamma[1],
             ll_null = ll(null), ll_gamma = ll(cov), ll_mu = NA_real_, ll_both = NA_real_,
             p_both = NA_real_, p_gamma = lrt(cov, null, 1), p_mu = NA_real_, pick = NA,
             convergence = max(null$convergence, cov$convergence))
}
one <- function(s) {
  d <- simulate(s)
  tree <- d$sim$tree
  regimes <- if (s$kind == "regimes") d$sim$regimes
  observed <- colnames(d$comm)[colSums(d$comm) > 0]
  pr <- prune_to_union(tree, observed, regimes, d$log_x)
  fit <- function(comm, tr, reg, x) {
    if (s$kind == "regimes") fit_regimes(comm, tr, reg) else fit_covariate(comm, tr, x)
  }
  focal_obs <- if (!is.null(regimes)) sum(d$sim$tip_regime[match(observed, tree$tip.label)] > 0)
  rbind(
    cbind(pool = "true", n_pool = ncol(d$comm), fit(d$comm, tree, regimes, d$log_x)),
    cbind(pool = "union", n_pool = length(observed),
          fit(d$comm[, observed, drop = FALSE], pr$tree, pr$regimes, pr$log_x))
  ) |>
    cbind(root_edge = pr$root_edge, focal_tips_obs = focal_obs %||% NA_integer_,
          richness = mean(rowSums(d$comm)))
}

# 3️⃣ Run, with one checkpoint per replicate ----
# ====
run <- settings$setting
if (nzchar(only)) run <- intersect(run, as.integer(strsplit(only, ",")[[1]]))
jobs <- expand.grid(setting = run, rep = seq_len(reps))
jobs$file <- file.path(jobs_dir, sprintf("p%02d_r%04d.rds", jobs$setting, jobs$rep))
todo <- if (overwrite) seq_len(nrow(jobs)) else which(!file.exists(jobs$file))
# Larger jobs (40 communities) first, so the tail of the run is short.
todo <- todo[order(-settings$n_comm[jobs$setting[todo]])]
say("🚀 S6 pool: ", length(todo), " of ", nrow(jobs), " replicates on ", workers,
    " workers; checkpoints in ", jobs_dir)
started <- Sys.time()
progress <- file.path(jobs_dir, "progress.log")
invisible(parallel::mclapply(todo, function(j) {
  s <- settings[jobs$setting[j], ]
  set.seed(seed_base + 10000 * jobs$setting[j] + jobs$rep[j])
  t0 <- Sys.time()
  r <- tryCatch(one(s), error = function(e) data.frame(pool = NA, error = conditionMessage(e)))
  if (is.null(r$error)) r$error <- NA_character_
  r$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  # Atomic write: a partial file is never taken for a finished replicate.
  tmp <- paste0(jobs$file[j], ".tmp")
  saveRDS(cbind(s, rep = jobs$rep[j], r, row.names = NULL), tmp)
  file.rename(tmp, jobs$file[j])
  cat(stamp(), " ✅ setting ", jobs$setting[j], " rep ", jobs$rep[j], " ",
      round(r$seconds[1]), " s", if (!is.na(r$error[1])) paste(" ❌", r$error[1]), "\n",
      sep = "", file = progress, append = TRUE)
  NULL
}, mc.cores = workers, mc.preschedule = FALSE))
elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
done <- file.exists(jobs$file)
if (!all(done)) stop(sum(!done), " replicates missing in ", jobs_dir, call. = FALSE)

# 4️⃣ Collect ----
# ====
columns <- c("pool", "n_pool", "gamma_null", "mu_null", "gamma_0", "gamma_1", "mu_0", "mu_1",
             "beta_gamma", "ll_null", "ll_gamma", "ll_mu", "ll_both", "p_both", "p_gamma",
             "p_mu", "pick", "convergence", "root_edge", "focal_tips_obs", "richness")
results <- do.call(rbind, lapply(jobs$file, function(f) {
  x <- readRDS(f)
  for (k in setdiff(columns, names(x))) x[[k]] <- NA
  x[, c(names(settings), "rep", columns, "error", "seconds")]
}))
say("📦 ", nrow(results), " fits (", sum(!is.na(results$error)), " errors) in ",
    round(elapsed, 1), " min")

# 5️⃣ Summary ----
# ====
# Median estimates and their paired change (union / true pool, same replicate); rejection at 5%
# of the matched test (gamma -> p_gamma, mu -> p_mu, none -> the three; covariate -> p_gamma),
# with Wilson 95% intervals, and the share of detected regime effects (best single-rate model
# significant) attributed to the right rate.
results$p_match <- with(results, ifelse(effect %in% c("gamma", "beta"), p_gamma,
                                        ifelse(effect == "mu", p_mu, p_both)))
results$best_p <- with(results, stats::pchisq(pmax(2 * (pmax(ll_gamma, ll_mu, na.rm = TRUE) -
                                                          ll_null), 0), 1, lower.tail = FALSE))
wilson <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(c(NA, NA, NA))
  ci <- stats::prop.test(sum(x), length(x), correct = FALSE)$conf.int
  c(mean(x), ci[1], ci[2])
}
keys <- c("setting", "base", "n_comm", "kind", "ratio", "effect", "beta", "pool")
ok <- results[is.na(results$error), ]
summary <- do.call(rbind, lapply(split(ok, ok[, c("setting", "pool")], drop = TRUE), function(d) {
  rej <- wilson(d$p_match < 0.05)
  size <- if (d$effect[1] == "none") {
    c(p_gamma = mean(d$p_gamma < 0.05), p_mu = mean(d$p_mu < 0.05))
  } else c(p_gamma = NA, p_mu = NA)
  det <- d$best_p < 0.05 & !is.na(d$best_p)
  data.frame(d[1, keys], n = nrow(d), n_pool = stats::median(d$n_pool),
             gamma_null = stats::median(d$gamma_null), mu_null = stats::median(d$mu_null),
             gamma_0 = stats::median(d$gamma_0), mu_0 = stats::median(d$mu_0),
             gamma_ratio = stats::median(d$gamma_1 / d$gamma_0),
             mu_ratio = stats::median(d$mu_1 / d$mu_0),
             beta = stats::median(d$beta_gamma),
             reject = rej[1], reject_lo = rej[2], reject_hi = rej[3],
             p_gamma_none = size[["p_gamma"]], p_mu_none = size[["p_mu"]],
             right_rate = if (d$kind[1] == "covariate" || d$effect[1] == "none" || !any(det)) NA
               else mean(d$pick[det] == d$effect[1]),
             not_converged = sum(d$convergence != 0, na.rm = TRUE),
             root_edge = sum(d$root_edge > 0))
}))
summary <- summary[order(summary$kind, summary$base, summary$effect, summary$ratio,
                         summary$beta, summary$n_comm, summary$pool), ]
rownames(summary) <- NULL
# Paired change per replicate: union over true pool of each estimate.
paired <- merge(ok[ok$pool == "true", c("setting", "rep", "gamma_null", "mu_null", "gamma_0",
                                        "gamma_1", "mu_0", "mu_1", "beta_gamma", "p_match")],
                ok[ok$pool == "union", c("setting", "rep", "gamma_null", "mu_null", "gamma_0",
                                         "gamma_1", "mu_0", "mu_1", "beta_gamma", "p_match")],
                by = c("setting", "rep"), suffixes = c("_true", "_union"))
paired_summary <- do.call(rbind, lapply(split(paired, paired$setting), function(d) {
  data.frame(setting = d$setting[1], n_pairs = nrow(d),
             gamma_null = stats::median(d$gamma_null_union / d$gamma_null_true),
             mu_null = stats::median(d$mu_null_union / d$mu_null_true),
             gamma_ratio = stats::median((d$gamma_1_union / d$gamma_0_union) /
                                           (d$gamma_1_true / d$gamma_0_true)),
             mu_ratio = stats::median((d$mu_1_union / d$mu_0_union) /
                                        (d$mu_1_true / d$mu_0_true)),
             beta_diff = stats::median(d$beta_gamma_union - d$beta_gamma_true),
             same_decision = mean((d$p_match_true < 0.05) == (d$p_match_union < 0.05)))
}))
paired_summary <- merge(settings, paired_summary, by = "setting")
options(width = 220)
print(summary, row.names = FALSE, digits = 3)
print(paired_summary, row.names = FALSE, digits = 3)
tmp <- paste0(out, ".tmp")
saveRDS(list(settings = settings, results = results, summary = summary,
             paired = paired_summary, minutes = elapsed), tmp)
invisible(file.rename(tmp, out))
say("💾 written ", out)
