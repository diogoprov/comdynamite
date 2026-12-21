# 🎲 S8 of the DAMOCLES paper (dev/plano-artigo-damocles.md, "S8. Ocupação sobredispersa"):
# size of the likelihood-ratio tests of regimes and branch covariates when the occupancy of the
# species is heterogeneous (overdispersed) for reasons unrelated to diversification.
# data-raw/benicio2021_union_covariates.R showed that no DAMOCLES model (constant, DR, phenotypic
# rate, BAMM lambda, BAMM regimes) reproduces the variance of occupancy among the inland species
# of Benicio et al. (2021): 7.6 observed against at most ~3 simulated. S1-S6 always simulated
# DAMOCLES itself, so they do not say how the tests behave on such data.
#
# Design
# 1. Tree, regimes and covariates: the inland pool at 25 km of
#    data-raw/benicio2021_union_region.R (59 species), best regional tree pruned and rescaled to
#    height one; DR and mean BAMM lambda per edge and the BAMM regimes (best configuration on
#    tree 1 of Vasquez-Restrepo et al. 2024), carried to the pruned tree as in
#    data-raw/benicio2021_union_covariates.R (the pruning code is repeated here so that the
#    script runs on its own).
# 2. Generating models, none with any effect of regimes or covariates:
#    - G0 "damocles": constant DAMOCLES with the rates fitted to the inland data (control: the
#      tests should hold their nominal size);
#    - G1 "beta": each species has its own occupancy p_i drawn from a Beta distribution matched
#      by moments to the inland data (mean occupancy and variance of the number of occupied
#      areas, beta-binomial); each species present in each community independently with p_i.
#      No phylogenetic signal;
#    - G2 "beta_phylo": the same Beta marginal, with phylogenetic signal: z ~ Brownian motion on
#      the tree (ape::rTraitCont), standardised across tips, p_i = qbeta(pnorm(z_i)). Signal in
#      occupancy that has nothing to do with diversification.
#    p_i is redrawn in every replicate.
# 3. Number of communities: 7 (the inland design) and 14.
# 4. Tests, each against the constant shared fit, chi-square with df = extra parameters:
#    DR on gamma, on mu and on both; BAMM lambda on gamma and on mu; BAMM regimes with gamma
#    and with both rates per regime. Rejection at 5%, with Wilson 95% intervals.
#
# Inputs: as data-raw/benicio2021_union_covariates.R (DATA_DIR, ATLANTIC_DIR).
# Outputs: data-raw/s8_overdispersion.rds (settings, results, summary, minutes), written
# atomically; one checkpoint per replicate in JOBS (ignored by git), skipped on a rerun unless
# OVERWRITE=1.
# Run: DATA_DIR=... ATLANTIC_DIR=... nice -n 10 Rscript data-raw/s8_overdispersion.R

# ⚙️ Settings ----
# ====
workers <- as.integer(Sys.getenv("WORKERS", "14")) # processes; at most 14 on this machine
reps <- as.integer(Sys.getenv("REPS", "300")) # replicates per setting
only <- Sys.getenv("SETTINGS", "") # e.g. "1,4": run only these settings (pilot)
overwrite <- Sys.getenv("OVERWRITE", "0") == "1" # TRUE: refit replicates already saved
pool_km <- 25 # inland pool distance (km)
n_comms <- c(7, 14)
generators <- c("damocles", "beta", "beta_phylo")
bamm_tree <- 1
seed_base <- 8080 # seed of a replicate: seed_base + 10000 * setting + rep

# 📁 Paths ----
# ====
data_dir <- Sys.getenv("DATA_DIR", "data-raw")
atlantic_dir <- Sys.getenv("ATLANTIC_DIR", file.path(data_dir, "atlantic_amphibians"))
jobs_dir <- Sys.getenv("JOBS", "data-raw/s8_jobs")
out <- Sys.getenv("OUT", "data-raw/s8_overdispersion.rds")

suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE))
options(comdynamite.cite = FALSE)
RNGkind("L'Ecuyer-CMRG")
dir.create(jobs_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
say <- function(...) message("⏱️ ", stamp(), " ", ...)

# 1️⃣ Inland data, pool, tree, covariates and regimes ----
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

# Pruning with covariates and regimes (as in data-raw/benicio2021_union_covariates.R).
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
comm_data <- matrix(0L, nrow(obs), length(pool), dimnames = list(rownames(obs), tree$tip.label))
comm_data[, observed_sp] <- obs[, observed_sp]

# Constant fit to the data (G0) and Beta moments (G1, G2): beta-binomial with n areas,
# Var(count) = n m (1 - m) (1 + (n - 1) rho), rho = 1 / (a + b + 1).
fit_data <- suppressWarnings(damocles_fit(comm_data, tree, shared = TRUE))
occ <- colSums(comm_data)
n_data <- nrow(comm_data)
m <- mean(occ) / n_data
rho <- (stats::var(occ) / (n_data * m * (1 - m)) - 1) / (n_data - 1)
ab <- 1 / rho - 1
beta_a <- m * ab
beta_b <- (1 - m) * ab
say("🌳 inland pool ", length(pool), " species, ", nlevels(pr$regimes), " BAMM regimes; data ",
    "fit gamma = ", signif(fit_data$gamma[1], 3), ", mu = ", signif(fit_data$mu[1], 3),
    "; Beta(", signif(beta_a, 3), ", ", signif(beta_b, 3), "), mean occupancy ", signif(m, 3),
    ", rho ", signif(rho, 3))
stopifnot(rho > 0, rho < 1)

# 2️⃣ Settings table ----
# ====
settings <- expand.grid(generator = generators, n_comm = n_comms, stringsAsFactors = FALSE)
settings$setting <- seq_len(nrow(settings))

# 3️⃣ Simulation and tests ----
# ====
draw <- function(s) {
  n <- s$n_comm
  if (s$generator == "damocles") {
    return(simulate_damocles(tree, fit_data$gamma[1], fit_data$mu[1], n = n))
  }
  u <- if (s$generator == "beta") {
    stats::runif(ape::Ntip(tree))
  } else {
    z <- ape::rTraitCont(tree, model = "BM", sigma = 1)[tree$tip.label]
    stats::pnorm((z - mean(z)) / stats::sd(z))
  }
  p <- stats::qbeta(u, beta_a, beta_b)
  out <- matrix(stats::rbinom(n * length(p), 1, rep(p, each = n)), n, length(p),
                dimnames = list(paste0("site", seq_len(n)), tree$tip.label))
  out
}
ll <- function(x) attr(x, "loglik_total")
lrt_p <- function(alt, null) {
  df <- length(attr(alt, "parameters")) - length(attr(null, "parameters"))
  stats::pchisq(pmax(2 * (ll(alt) - ll(null)), 0), df, lower.tail = FALSE)
}
one <- function(s) {
  comm <- draw(s)
  q <- function(x) suppressWarnings(x)
  null <- q(damocles_fit(comm, tree, shared = TRUE))
  start <- c(null$gamma[1], null$mu[1])
  cov_fit <- function(x, vary) q(damocles_fit(comm, tree, shared = TRUE, start = start,
                                              edge_covariate = pr$x[[x]], vary = vary))
  reg_fit <- function(vary) q(damocles_fit(comm, tree, shared = TRUE, start = start,
                                           regimes = pr$regimes, vary = vary))
  alts <- list(dr_gamma = cov_fit("dr", "gamma"), dr_mu = cov_fit("dr", "mu"),
               dr_both = cov_fit("dr", "both"), bamm_lambda_gamma = cov_fit("bamm_lambda", "gamma"),
               bamm_lambda_mu = cov_fit("bamm_lambda", "mu"), regimes_gamma = reg_fit("gamma"),
               regimes_both = reg_fit("both"))
  occ <- colSums(comm)
  data.frame(test = names(alts), p = vapply(alts, lrt_p, 0, null = null),
             convergence = vapply(alts, function(x) max(x$convergence), 0),
             gamma_null = null$gamma[1], mu_null = null$mu[1],
             richness = mean(rowSums(comm)), occupancy_var = stats::var(occ),
             union = sum(occ > 0), row.names = NULL)
}

# 4️⃣ Run, with one checkpoint per replicate ----
# ====
run <- settings$setting
if (nzchar(only)) run <- intersect(run, as.integer(strsplit(only, ",")[[1]]))
jobs <- expand.grid(setting = run, rep = seq_len(reps))
jobs$file <- file.path(jobs_dir, sprintf("s%02d_r%04d.rds", jobs$setting, jobs$rep))
todo <- if (overwrite) seq_len(nrow(jobs)) else which(!file.exists(jobs$file))
todo <- todo[order(-settings$n_comm[jobs$setting[todo]])] # larger jobs first
progress <- file.path(jobs_dir, "progress.log")
say("🚀 S8: ", length(todo), " of ", nrow(jobs), " replicates on ", workers, " workers; ",
    "progress in ", progress)
started <- Sys.time()
invisible(parallel::mclapply(todo, function(j) {
  s <- settings[jobs$setting[j], ]
  set.seed(seed_base + 10000 * jobs$setting[j] + jobs$rep[j])
  t0 <- Sys.time()
  r <- tryCatch(one(s), error = function(e) data.frame(test = NA, error = conditionMessage(e)))
  if (is.null(r$error)) r$error <- NA_character_
  r$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  tmp <- paste0(jobs$file[j], ".tmp") # atomic write
  saveRDS(cbind(s, rep = jobs$rep[j], r, row.names = NULL), tmp)
  file.rename(tmp, jobs$file[j])
  cat(stamp(), " ✅ setting ", jobs$setting[j], " rep ", jobs$rep[j], " ", round(r$seconds[1]),
      " s", if (!is.na(r$error[1])) paste(" ❌", r$error[1]), "\n", sep = "", file = progress,
      append = TRUE)
  NULL
}, mc.cores = workers, mc.preschedule = FALSE))
elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
done <- file.exists(jobs$file)
if (!all(done)) stop(sum(!done), " replicates missing in ", jobs_dir, call. = FALSE)

# 5️⃣ Collect ----
# ====
results <- do.call(rbind, lapply(jobs$file, readRDS))
errors <- sum(!is.na(results$error))
ok <- results[is.na(results$error), ]
wilson <- function(k, n, z = 1.96) {
  p <- k / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(lo = centre - half, hi = centre + half)
}
summary <- do.call(rbind, lapply(split(ok, list(ok$generator, ok$n_comm, ok$test), drop = TRUE),
                                 function(d) {
  k <- sum(d$p < 0.05)
  ci <- wilson(k, nrow(d))
  data.frame(generator = d$generator[1], n_comm = d$n_comm[1], test = d$test[1], n = nrow(d),
             reject = k / nrow(d), lo = ci[["lo"]], hi = ci[["hi"]],
             not_converged = mean(d$convergence != 0),
             occupancy_var = stats::median(d$occupancy_var), richness = stats::median(d$richness))
}))
rownames(summary) <- NULL
options(width = 200)
print(summary, digits = 3)
say("📊 ", nrow(results), " rows, ", errors, " errors, ", round(elapsed, 1), " min")

tmp <- paste0(out, ".tmp")
saveRDS(list(settings = settings, results = results, summary = summary, minutes = elapsed,
             beta = c(a = beta_a, b = beta_b, mean = m, rho = rho),
             data_fit = c(gamma = fit_data$gamma[1], mu = fit_data$mu[1]),
             n_pool = length(pool), when = stamp()), tmp)
invisible(file.rename(tmp, out))
say("✅ written ", out)
