# 🧬 Expected versus observed occupancy with branch covariates and regimes, for the DAMOCLES
# paper (dev/plano-artigo-damocles.md, S5, "Pool por região", next step).
# data-raw/benicio2021_union_region.R showed that with constant rates every species has the same
# marginal occupancy, so the constant model cannot produce the overdispersed occupancy of the
# data (many singletons and widespread species, high Jaccard). Only rates that vary among
# branches give species different occupancies. Here the check is repeated, in the inland region
# (where the scale of the rates is identified), with the branch covariates and regimes of E2.
#
# Design
# 1. Inland region (latitude north of 23 S, seven areas). Pools as in
#    data-raw/benicio2021_union_region.R: d = 0 (observed union), 25 and 50 km of ATLANTIC
#    AMPHIBIANS records, restricted to the 222 species of the regional tree.
# 2. Tree: best regional tree pruned to the pool and rescaled to height one. Covariates and
#    regimes of the 442 edges of the regional tree (data-raw/benicio2021_edge_covariates.R,
#    data-raw/benicio2021_bamm.R) carried to the pruned tree as in data-raw/s6_pool.R: an edge
#    of the pruned tree merges the original edges from its lower node up to its parent node; it
#    takes the length-weighted mean of their log covariate and the regime of the lowest one.
#    Covariates:
#    - dr: DR of the edge (geometric mean of tip DR below it);
#    - pheno_rate: phenotypic change per Myr (traittree, log SVL, log litter size,
#      verticality). Terminal edges of species without traits have change 0, and a covariate
#      must be positive: they take the value of their parent edge (open decision E4; here the
#      "inherit" option);
#    - bamm_lambda: mean BAMM speciation rate of the edge over the 1000 posterior samples.
#    Regimes: the best shift configuration of BAMM on the first of the 100 trees of
#    Vasquez-Restrepo et al. (2024), mapped onto the regional tree in data-raw/benicio2021_bamm.R.
# 3. Models, all with shared rates for the seven communities: constant; each covariate with
#    vary = "gamma", "mu" and "both"; BAMM regimes with vary = "both". AIC for each.
# 4. For each model, N_SIM sets of seven communities simulated independently with the fitted
#    rates per edge (attr(fit, "edge_rates")). Statistics: union, mean richness, singletons,
#    widespread (at least WIDESPREAD_MIN of seven areas), mean Jaccard, and the variance of the
#    occupancy (number of areas) among the species of the pool, which measures the
#    overdispersion directly. Two-sided Monte Carlo p.
#
# Inputs: DATA_DIR/benicio2021/ (Dryad), DATA_DIR/benicio2021_trees.rds,
# DATA_DIR/benicio2021_edge_covariates.rds, DATA_DIR/benicio2021_bamm.rds (not committed),
# ATLANTIC_DIR/ATLANTIC_AMPHIBIANS_{sites,species}.csv, data-raw/benicio2021_taxonomy.csv and
# data-raw/benicio2021_regional_pool.csv.
# Output: data-raw/benicio2021_union_covariates.rds (summary, fits), written atomically.
# Run: DATA_DIR=... ATLANTIC_DIR=... Rscript data-raw/benicio2021_union_covariates.R

# ⚙️ Settings ----
# ====
n_sim <- as.integer(Sys.getenv("N_SIM", "999")) # parametric bootstrap replicates
distances <- c(0, 25, 50) # km around the inland areas; 0 = observed union only
widespread_min <- 5 # widespread: in at least this many of the seven areas
bamm_tree <- 1 # which of the 100 Vasquez-Restrepo trees gives the BAMM shift configuration
seed <- 2814 # 🎲 seed of the bootstrap

# 📁 Paths ----
# ====
data_dir <- Sys.getenv("DATA_DIR", "data-raw")
atlantic_dir <- Sys.getenv("ATLANTIC_DIR", file.path(data_dir, "atlantic_amphibians"))
out <- Sys.getenv("OUT", "data-raw/benicio2021_union_covariates.rds")

suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE))
options(comdynamite.cite = FALSE)
RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
say <- function(...) message("⏱️ ", stamp(), " ", ...)

# 1️⃣ Data ----
# ====
norm <- function(x) sub("_+$", "", gsub("'", "", x))
regional_tree <- readRDS(file.path(data_dir, "benicio2021_trees.rds"))$regional$best
covariates <- readRDS(file.path(data_dir, "benicio2021_edge_covariates.rds"))$regional$best
bamm <- readRDS(file.path(data_dir, "benicio2021_bamm.rds"))$regional$best
stopifnot(nrow(covariates) == nrow(regional_tree$edge),
          all(covariates$child == regional_tree$edge[, 2]))

# Phenotypic rate: terminal edges of species without traits inherit the parent edge.
pheno <- covariates$pheno_rate
parent_edge <- match(regional_tree$edge[, 1], regional_tree$edge[, 2])
fix <- which(covariates$tip_without_traits | pheno <= 0)
pheno[fix] <- pheno[parent_edge[fix]]
say("🧪 pheno_rate: ", length(fix), " terminal edges without traits take the parent value")
edge_x <- list(dr = covariates$dr, pheno_rate = pheno, bamm_lambda = rowMeans(bamm$lambda))
stopifnot(all(vapply(edge_x, function(x) all(is.finite(x) & x > 0), TRUE)))
bamm_regimes <- bamm$best_configuration[[bamm_tree]]

comm_raw <- read.csv(file.path(data_dir, "benicio2021", "frog_data.csv"), row.names = 1,
                     check.names = FALSE)
taxonomy <- read.csv("data-raw/benicio2021_taxonomy.csv")
colnames(comm_raw) <- taxonomy$name[match(norm(colnames(comm_raw)), taxonomy$comm_name)]
stopifnot(!anyNA(colnames(comm_raw)))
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

# 2️⃣ Pruning with covariates and regimes ----
# ====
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

# 3️⃣ Statistics ----
# ====
stats_of <- function(m) {
  occ <- colSums(m)
  both <- tcrossprod(m)
  rich <- rowSums(m)
  jac <- (both / (outer(rich, rich, "+") - both))[lower.tri(both)]
  c(union = sum(occ > 0), richness = mean(rich), singletons = sum(occ == 1),
    widespread = sum(occ >= widespread_min), jaccard = mean(jac, na.rm = TRUE),
    occupancy_var = stats::var(occ))
}

# 4️⃣ Fits and bootstrap ----
# ====
models <- rbind(data.frame(model = "constant", covariate = NA, vary = NA),
                expand.grid(model = "covariate", covariate = names(edge_x),
                            vary = c("gamma", "mu", "both"), stringsAsFactors = FALSE),
                data.frame(model = "bamm_regimes", covariate = NA, vary = "both"))
rows <- list()
fits <- list()
for (d in distances) {
  ids <- sites$id[near <= d]
  pool <- union(observed_sp, unique(stats::na.omit(species$name[species$id %in% ids])))
  pr <- prune(regional_tree, pool)
  tree <- pr$tree
  comm <- matrix(0L, nrow(obs), length(pool), dimnames = list(rownames(obs), tree$tip.label))
  comm[, observed_sp] <- obs[, observed_sp]
  observed <- stats_of(comm)
  say("🌳 inland, ", d, " km: pool ", length(pool), ", ", nlevels(pr$regimes),
      " BAMM regimes on the pruned tree")
  for (i in seq_len(nrow(models))) {
    mdl <- models[i, ]
    fit <- suppressWarnings(switch(
      mdl$model,
      constant = damocles_fit(comm, tree, shared = TRUE),
      covariate = damocles_fit(comm, tree, shared = TRUE, vary = mdl$vary,
                               edge_covariate = pr$x[[mdl$covariate]]),
      bamm_regimes = damocles_fit(comm, tree, shared = TRUE, vary = "both",
                                  regimes = pr$regimes)))
    rates <- attr(fit, "edge_rates")[[1]]
    k <- length(attr(fit, "parameters"))
    ll <- attr(fit, "loglik_total")
    sims <- t(replicate(n_sim, stats_of(simulate_damocles(tree, rates$gamma, rates$mu,
                                                          n = nrow(comm)))))
    upper <- (1 + colSums(sweep(sims, 2, observed, ">="))) / (n_sim + 1)
    lower <- (1 + colSums(sweep(sims, 2, observed, "<="))) / (n_sim + 1)
    label <- paste(c(mdl$model, stats::na.omit(c(mdl$covariate, mdl$vary))), collapse = ":")
    pars <- as.data.frame(unclass(fit))[1, attr(fit, "parameters"), drop = FALSE]
    say("  ", label, ": logLik ", round(ll, 2), ", AIC ", round(2 * k - 2 * ll, 2), "; ",
        paste(names(pars), signif(unlist(pars), 3), sep = " = ", collapse = ", "))
    key <- paste(d, label, sep = "_")
    fits[[key]] <- list(fit = fit, sims = sims, parameters = pars)
    rows[[key]] <- data.frame(distance_km = d, n_pool = length(pool), model = label,
                              n_par = k, loglik = ll, aic = 2 * k - 2 * ll,
                              occ_range = paste(signif(range(rates$gamma / (rates$gamma +
                                                                             rates$mu)), 2),
                                                collapse = "-"),
                              convergence = fit$convergence[1],
                              statistic = names(observed), observed = observed,
                              sim_median = apply(sims, 2, stats::median),
                              sim_lo = apply(sims, 2, stats::quantile, 0.025),
                              sim_hi = apply(sims, 2, stats::quantile, 0.975),
                              p = pmin(1, 2 * pmin(upper, lower)), row.names = NULL)
  }
}
summary <- do.call(rbind, rows)
rownames(summary) <- NULL
summary$delta_aic <- summary$aic - ave(summary$aic, summary$distance_km, FUN = min)
options(width = 220)
print(summary[summary$statistic %in% c("union", "singletons", "widespread", "jaccard",
                                       "occupancy_var"), ], digits = 3)

# 💾 Atomic write ----
# ====
tmp <- paste0(out, ".tmp")
saveRDS(list(summary = summary, fits = fits, models = models, n_sim = n_sim, seed = seed,
             distances = distances, widespread_min = widespread_min, bamm_tree = bamm_tree,
             pheno_inherited = length(fix), when = stamp()), tmp)
invisible(file.rename(tmp, out))
say("✅ written ", out)
