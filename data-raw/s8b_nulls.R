# 🧮 S8b of the DAMOCLES paper (dev/plano-artigo-damocles.md, "S8b. Nulos que preservam a
# ocupação"): two null distributions for the likelihood-ratio statistics of regimes and branch
# covariates that keep the overdispersed occupancy of the species, which S8
# (data-raw/s8_overdispersion.R) showed inflates the chi-square tests to sizes of 0.34-0.99.
#
# Nulls (each from B resampled data sets, the LR statistic refitted on each):
# (a) "perm": permutation of the species labels on the tree (the columns of the presence
#     matrix are shuffled among the tips). Keeps every occupancy vector, removes any link
#     between occupancy and the tree. Exact when species are exchangeable; it also rejects when
#     occupancy has phylogenetic signal that has nothing to do with diversification.
# (b) "phylo_boot": parametric bootstrap of a phylogenetic occupancy model fitted to the data:
#     - occupancy of species i is p_i = qbeta(pnorm(z_i), a, b), with a and b from the mean and
#       variance of the number of occupied areas (beta-binomial moments);
#     - z = sqrt(lambda) * (Brownian motion on the tree, standardised) + sqrt(1 - lambda) * noise;
#     - lambda is Pagel's lambda of the normal scores of the observed occupancy (nlme::gls with
#       ape::corPagel, bounded to [0, 1]).
#     It keeps the overdispersion and the general phylogenetic signal of occupancy; a rejection
#     says that regimes or the covariate explain occupancy beyond that signal.
#
# Design
# 1. Tree, DR, BAMM lambda and BAMM regimes of the inland pool at 25 km (59 species), as in S8.
# 2. Validation, n = 7 communities, generators:
#    - "beta": Beta occupancy calibrated on the inland data, no signal (G1 of S8);
#    - "beta_phylo": the same with full Brownian signal (G2 of S8, lambda = 1);
#    - "dr_effect": z = sqrt(0.5) BM + sqrt(0.5) noise + EFFECT_DR * standardised log DR of the
#      terminal edge; occupancy increases with tip DR, beyond a background signal;
#    - "regime_effect": the same background, + EFFECT_REGIME for the species whose terminal edge
#      is in the focal BAMM regime (the non-basal regime holding the share of tips closest to
#      0.3).
#    z is standardised before pnorm(), so the Beta marginal is kept in every generator.
#    Tests: DR on gamma and BAMM regimes on gamma, each against the constant shared fit; p of
#    the chi-square, of (a) and of (b).
# 3. Application: the inland data themselves, with B_EMP resamples, for the seven tests of S8.
#
# Inputs: as data-raw/s8_overdispersion.R (DATA_DIR, ATLANTIC_DIR).
# Outputs: data-raw/s8b_nulls.rds (validation results and summary, application), written
# atomically; one checkpoint per replicate in JOBS (ignored by git), skipped on a rerun unless
# OVERWRITE=1.
# Run: DATA_DIR=... ATLANTIC_DIR=... nice -n 10 Rscript data-raw/s8b_nulls.R

# ⚙️ Settings ----
# ====
workers <- as.integer(Sys.getenv("WORKERS", "14")) # processes; at most 14 on this machine
reps <- as.integer(Sys.getenv("REPS", "100")) # validation replicates per generator
b_val <- as.integer(Sys.getenv("B", "49")) # resamples per null in the validation
b_emp <- as.integer(Sys.getenv("B_EMP", "999")) # resamples per null in the application
only <- Sys.getenv("SETTINGS", "") # e.g. "1,2": run only these generators (pilot)
skip_emp <- Sys.getenv("SKIP_EMP", "0") == "1" # TRUE: validation only
overwrite <- Sys.getenv("OVERWRITE", "0") == "1"
pool_km <- 25
n_comm <- 7
generators <- c("beta", "beta_phylo", "dr_effect", "regime_effect")
effect_dr <- 0.7 # shift of z per sd of log tip DR
effect_regime <- 1 # shift of z in the focal regime (z has sd ~1 before standardising)
bamm_tree <- 1
seed_base <- 8180 # seed of a replicate: seed_base + 10000 * setting + rep

# 📁 Paths ----
# ====
data_dir <- Sys.getenv("DATA_DIR", "data-raw")
atlantic_dir <- Sys.getenv("ATLANTIC_DIR", file.path(data_dir, "atlantic_amphibians"))
jobs_dir <- Sys.getenv("JOBS", "data-raw/s8b_jobs")
out <- Sys.getenv("OUT", "data-raw/s8b_nulls.rds")

suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE))
options(comdynamite.cite = FALSE)
RNGkind("L'Ecuyer-CMRG")
dir.create(jobs_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
say <- function(...) message("⏱️ ", stamp(), " ", ...)

# 1️⃣ Inland data, tree, covariates and regimes (as in data-raw/s8_overdispersion.R) ----
# ====
norm <- function(x) sub("_+$", "", gsub("'", "", x))
regional_tree <- readRDS(file.path(data_dir, "benicio2021_trees.rds"))$regional$best
covariates <- readRDS(file.path(data_dir, "benicio2021_edge_covariates.rds"))$regional$best
bamm <- readRDS(file.path(data_dir, "benicio2021_bamm.rds"))$regional$best
stopifnot(all(covariates$child == regional_tree$edge[, 2]))
edge_x <- list(dr = covariates$dr, bamm_lambda = rowMeans(bamm$lambda))
bamm_regimes <- bamm$best_configuration[[bamm_tree]]

comm_raw <- read.csv(file.path(data_dir, "benicio2021", "frog_data.csv"), row.names = 1,
                     check.names = FALSE)
taxonomy <- read.csv("data-raw/benicio2021_taxonomy.csv")
colnames(comm_raw) <- taxonomy$name[match(norm(colnames(comm_raw)), taxonomy$comm_name)]
coords <- read.csv(file.path(data_dir, "benicio2021", "coordinates.csv"), row.names = 1)
coords <- coords[rownames(comm_raw), ]
inland <- coords$Latitude > -23
obs <- as.matrix(comm_raw[inland, ] > 0) * 1L
observed_sp <- colnames(obs)[colSums(obs) > 0]

pool_table <- read.csv("data-raw/benicio2021_regional_pool.csv")
sites <- read.csv(file.path(atlantic_dir, "ATLANTIC_AMPHIBIANS_sites.csv"))
species <- read.csv(file.path(atlantic_dir, "ATLANTIC_AMPHIBIANS_species.csv"))
species <- species[species$order %in% "Anura" & !is.na(species$valid_name), ]
species$valid_name <- gsub(" ", "_", species$valid_name)
species$name <- pool_table$name[match(species$valid_name, pool_table$atlantic_name)]
species$name[!species$name %in% regional_tree$tip.label] <- NA
km <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  6371 * 2 * asin(sqrt(a))
}
a <- coords[inland, ]
near <- apply(sapply(seq_len(nrow(a)), function(i)
  km(a$Latitude[i], a$Longitude[i], sites$latitude, sites$longitude)), 1, min)
pool <- union(observed_sp, unique(stats::na.omit(species$name[species$id %in%
                                                              sites$id[near <= pool_km]])))

prune <- function(tree, keep) {
  pruned <- ape::keep.tip(tree, keep)
  desc <- function(phy, node) {
    if (node <= ape::Ntip(phy)) phy$tip.label[node] else ape::extract.clade(phy, node)$tip.label
  }
  lower <- vapply(pruned$edge[, 2], function(v) {
    tips <- desc(pruned, v)
    if (length(tips) == 1) match(tips, tree$tip.label) else as.integer(ape::getMRCA(tree, tips))
  }, integer(1))
  upper <- vapply(pruned$edge[, 1], function(v) as.integer(ape::getMRCA(tree, desc(pruned, v))),
                  integer(1))
  edge_of <- match(seq_len(max(tree$edge)), tree$edge[, 2])
  paths <- lapply(seq_along(lower), function(k) {
    node <- lower[k]
    path <- integer(0)
    while (node != upper[k]) {
      e <- edge_of[node]
      path <- c(path, e)
      node <- tree$edge[e, 1]
    }
    path
  })
  carry <- function(x) vapply(paths, function(p)
    exp(stats::weighted.mean(log(x[p]), tree$edge.length[p])), numeric(1))
  pruned$edge.length <- pruned$edge.length / max(ape::node.depth.edgelength(pruned))
  list(tree = pruned, x = lapply(edge_x, carry),
       regimes = droplevels(bamm_regimes[edge_of[lower]]))
}
pr <- prune(regional_tree, pool)
tree <- pr$tree
n_tip <- ape::Ntip(tree)
comm_data <- matrix(0L, nrow(obs), length(pool), dimnames = list(rownames(obs), tree$tip.label))
comm_data[, observed_sp] <- obs[, observed_sp]

# Tip covariates for the effect generators: log DR and regime of the terminal edge.
tip_edge <- match(seq_len(n_tip), tree$edge[, 2])
tip_log_dr <- as.numeric(scale(log(pr$x$dr[tip_edge])))
tip_regime <- pr$regimes[tip_edge]
root_regime <- as.character(pr$regimes[tree$edge[, 1] == n_tip + 1][1])
shares <- table(tip_regime) / n_tip
shares <- shares[names(shares) != root_regime]
focal_regime <- names(shares)[which.min(abs(shares - 0.3))]
in_focal <- as.character(tip_regime) == focal_regime
say("🌳 inland pool ", n_tip, " species; focal BAMM regime ", focal_regime, " with ",
    sum(in_focal), " tips; cor(tip log DR, focal) = ", round(stats::cor(tip_log_dr, in_focal), 2))

# 2️⃣ Occupancy model: Beta moments and Pagel's lambda ----
# ====
beta_moments <- function(comm) {
  occ <- colSums(comm)
  n <- nrow(comm)
  m <- mean(occ) / n
  rho <- (stats::var(occ) / (n * m * (1 - m)) - 1) / (n - 1)
  rho <- min(max(rho, 1e-3), 0.999) # binomial or less: almost no overdispersion
  ab <- 1 / rho - 1
  c(a = m * ab, b = (1 - m) * ab)
}

pagel_lambda <- function(comm) {
  occ <- colSums(comm)
  y <- stats::qnorm((rank(occ, ties.method = "average") - 0.5) / length(occ))
  d <- data.frame(y = y, sp = tree$tip.label)
  fit <- tryCatch(nlme::gls(y ~ 1, data = d, method = "ML",
                            correlation = ape::corPagel(0.5, tree, form = ~ sp, fixed = FALSE)),
                  error = function(e) NULL)
  # A failed fit (rare, near lambda = 0 in a pilot on random trees) is taken as no signal.
  if (is.null(fit)) return(0)
  lam <- unname(stats::coef(fit$modelStruct$corStruct, unconstrained = FALSE))
  min(max(lam, 0), 1)
}
latent <- function(lambda) {
  bm <- ape::rTraitCont(tree, model = "BM", sigma = 1)[tree$tip.label]
  bm <- (bm - mean(bm)) / stats::sd(bm)
  sqrt(lambda) * bm + sqrt(1 - lambda) * stats::rnorm(n_tip)
}
draw_occ <- function(z, ab, n) {
  p <- stats::qbeta(stats::pnorm((z - mean(z)) / stats::sd(z)), ab[["a"]], ab[["b"]])
  matrix(stats::rbinom(n * n_tip, 1, rep(p, each = n)), n, n_tip,
         dimnames = list(paste0("site", seq_len(n)), tree$tip.label))
}

# 3️⃣ LR statistics ----
# ====
tests_all <- c("dr_gamma", "dr_mu", "dr_both", "bamm_lambda_gamma", "bamm_lambda_mu",
               "regimes_gamma", "regimes_both")
lr_stats <- function(comm, tests) {
  q <- function(x) suppressWarnings(x)
  null <- q(damocles_fit(comm, tree, shared = TRUE))
  start <- c(null$gamma[1], null$mu[1])
  fit_one <- function(t) {
    parts <- strsplit(t, "_(?=[^_]+$)", perl = TRUE)[[1]]
    if (parts[1] == "regimes") {
      q(damocles_fit(comm, tree, shared = TRUE, start = start, regimes = pr$regimes,
                     vary = parts[2]))
    } else {
      q(damocles_fit(comm, tree, shared = TRUE, start = start, edge_covariate = pr$x[[parts[1]]],
                     vary = parts[2]))
    }
  }
  ll0 <- attr(null, "loglik_total")
  vapply(tests, function(t) {
    alt <- fit_one(t)
    c(lr = max(2 * (attr(alt, "loglik_total") - ll0), 0),
      df = length(attr(alt, "parameters")) - length(attr(null, "parameters")))
  }, numeric(2))
}
calibrate <- function(comm, tests, b) {
  observed <- lr_stats(comm, tests)
  ab <- beta_moments(comm)
  lam <- pagel_lambda(comm)
  perm <- replicate(b, {
    shuffled <- comm[, sample(n_tip), drop = FALSE]
    colnames(shuffled) <- colnames(comm)
    lr_stats(shuffled, tests)["lr", ]
  })
  boot <- replicate(b, lr_stats(draw_occ(latent(lam), ab, nrow(comm)), tests)["lr", ])
  perm <- matrix(perm, nrow = length(tests))
  boot <- matrix(boot, nrow = length(tests))
  data.frame(test = tests, lr = observed["lr", ], df = observed["df", ],
             p_chisq = stats::pchisq(observed["lr", ], observed["df", ], lower.tail = FALSE),
             p_perm = (1 + rowSums(perm >= observed["lr", ])) / (b + 1),
             p_boot = (1 + rowSums(boot >= observed["lr", ])) / (b + 1),
             lambda_hat = lam, a = ab[["a"]], b_beta = ab[["b"]], row.names = NULL)
}

# 4️⃣ Validation ----
# ====
ab_data <- beta_moments(comm_data)
generate <- function(g) {
  z <- switch(g,
              beta = stats::rnorm(n_tip),
              beta_phylo = latent(1),
              dr_effect = latent(0.5) + effect_dr * tip_log_dr,
              regime_effect = latent(0.5) + effect_regime * in_focal)
  draw_occ(z, ab_data, n_comm)
}
settings <- data.frame(generator = generators, setting = seq_along(generators))
run <- settings$setting
if (nzchar(only)) run <- intersect(run, as.integer(strsplit(only, ",")[[1]]))
jobs <- expand.grid(setting = run, rep = seq_len(reps))
jobs$file <- file.path(jobs_dir, sprintf("v%02d_r%04d.rds", jobs$setting, jobs$rep))
todo <- if (overwrite) seq_len(nrow(jobs)) else which(!file.exists(jobs$file))
progress <- file.path(jobs_dir, "progress.log")
say("🚀 S8b validation: ", length(todo), " of ", nrow(jobs), " replicates, B = ", b_val, ", on ",
    workers, " workers; progress in ", progress)
started <- Sys.time()
invisible(parallel::mclapply(todo, function(j) {
  g <- settings$generator[jobs$setting[j]]
  set.seed(seed_base + 10000 * jobs$setting[j] + jobs$rep[j])
  t0 <- Sys.time()
  r <- tryCatch(calibrate(generate(g), c("dr_gamma", "regimes_gamma"), b_val),
                error = function(e) data.frame(test = NA, error = conditionMessage(e)))
  if (is.null(r$error)) r$error <- NA_character_
  r$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  tmp <- paste0(jobs$file[j], ".tmp") # atomic write
  saveRDS(cbind(generator = g, rep = jobs$rep[j], r), tmp)
  file.rename(tmp, jobs$file[j])
  cat(stamp(), " ✅ ", g, " rep ", jobs$rep[j], " ", round(r$seconds[1]), " s",
      if (!is.na(r$error[1])) paste(" ❌", r$error[1]), "\n", sep = "", file = progress,
      append = TRUE)
  NULL
}, mc.cores = workers, mc.preschedule = FALSE))
minutes_val <- as.numeric(difftime(Sys.time(), started, units = "mins"))
done <- file.exists(jobs$file)
if (!all(done)) stop(sum(!done), " replicates missing in ", jobs_dir, call. = FALSE)
results <- do.call(rbind, lapply(jobs$file, readRDS))
ok <- results[is.na(results$error), ]
wilson <- function(k, n, z = 1.96) {
  p <- k / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(lo = centre - half, hi = centre + half)
}
summary <- do.call(rbind, lapply(split(ok, list(ok$generator, ok$test), drop = TRUE), function(d) {
  do.call(rbind, lapply(c("p_chisq", "p_perm", "p_boot"), function(col) {
    k <- sum(d[[col]] < 0.05)
    ci <- wilson(k, nrow(d))
    data.frame(generator = d$generator[1], test = d$test[1], null = sub("p_", "", col),
               n = nrow(d), reject = k / nrow(d), lo = ci[["lo"]], hi = ci[["hi"]],
               lambda_hat = stats::median(d$lambda_hat))
  }))
}))
rownames(summary) <- NULL
options(width = 200)
print(summary, digits = 3)
say("📊 validation: ", nrow(results), " rows, ", sum(!is.na(results$error)), " errors, ",
    round(minutes_val, 1), " min")

# 5️⃣ Application to the inland data ----
# ====
application <- NULL
minutes_emp <- NA
if (!skip_emp) {
  emp_file <- file.path(jobs_dir, "empirical.rds")
  if (overwrite || !file.exists(emp_file)) {
    say("🐸 application to the inland data: ", length(tests_all), " tests, B = ", b_emp)
    t0 <- Sys.time()
    set.seed(seed_base - 1)
    obs_lr <- lr_stats(comm_data, tests_all)
    lam <- pagel_lambda(comm_data)
    # The B resamples of each null, split over the workers.
    chunk <- function(kind, i) {
      set.seed(seed_base + (if (kind == "perm") 1e6 else 2e6) + i)
      m <- if (kind == "perm") {
        s <- comm_data[, sample(n_tip), drop = FALSE]
        colnames(s) <- colnames(comm_data)
        s
      } else {
        draw_occ(latent(lam), ab_data, nrow(comm_data))
      }
      lr_stats(m, tests_all)["lr", ]
    }
    perm <- do.call(cbind, parallel::mclapply(seq_len(b_emp), function(i) chunk("perm", i),
                                              mc.cores = workers))
    boot <- do.call(cbind, parallel::mclapply(seq_len(b_emp), function(i) chunk("boot", i),
                                              mc.cores = workers))
    application <- data.frame(test = tests_all, lr = obs_lr["lr", ], df = obs_lr["df", ],
                              p_chisq = stats::pchisq(obs_lr["lr", ], obs_lr["df", ],
                                                      lower.tail = FALSE),
                              p_perm = (1 + rowSums(perm >= obs_lr["lr", ])) / (b_emp + 1),
                              p_boot = (1 + rowSums(boot >= obs_lr["lr", ])) / (b_emp + 1),
                              perm_q95 = apply(perm, 1, stats::quantile, 0.95),
                              boot_q95 = apply(boot, 1, stats::quantile, 0.95),
                              lambda_hat = lam, row.names = NULL)
    minutes_emp <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    tmp <- paste0(emp_file, ".tmp")
    saveRDS(list(application = application, perm = perm, boot = boot, minutes = minutes_emp), tmp)
    file.rename(tmp, emp_file)
  } else {
    e <- readRDS(emp_file)
    application <- e$application
    minutes_emp <- e$minutes
  }
  print(application, digits = 3)
  say("📊 application: ", round(minutes_emp, 1), " min")
}

tmp <- paste0(out, ".tmp")
saveRDS(list(settings = settings, results = results, summary = summary,
             application = application, minutes = c(validation = minutes_val,
                                                    application = minutes_emp),
             b = c(validation = b_val, application = b_emp), beta = ab_data,
             effects = c(dr = effect_dr, regime = effect_regime), focal_regime = focal_regime,
             n_pool = n_tip, when = stamp()), tmp)
invisible(file.rename(tmp, out))
say("✅ written ", out)
