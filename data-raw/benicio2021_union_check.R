# 🔎 Expected versus observed union for the DAMOCLES paper (dev/plano-artigo-damocles.md, S6,
# "Uma ressalva sobre os dados reais"): with the rates fitted to the 14 communities of Benicio
# et al. (2021), how many species of each pool should appear in at least one community if the
# communities were independent realisations of DAMOCLES on the same tree, as the shared fit
# assumes? The data have 112 of 222 species (regional pool) and 112 of 248 (tree of Benicio et
# al.); a quick pilot fit of the regional pool gave an implied occupancy near 0.14, which under
# independence should give a union well above half the pool.
#
# Design
# 1. For each pool (community_112, regional, pool_248) the best tree of
#    data-raw/benicio2021_trees.R, rescaled to height one (as in data-raw/s5_benicio_spatial.R);
#    the 14 x 112 presence matrix padded with zeros for pool species never observed.
# 2. Shared constant fit (damocles_fit(shared = TRUE)), and a fit per region (inland: latitude
#    north of 23 S; coast and Serra do Mar), as in S5, which lets the rates differ between the
#    two groups of seven areas.
# 3. Parametric bootstrap: N_SIM sets of 14 communities simulated independently with the fitted
#    rates on the same tree (simulate_damocles(); per region, seven communities with each
#    region's rates). Statistics, observed and simulated:
#    - union: species present in at least one community;
#    - mean richness per community;
#    - singletons: species present in exactly one community;
#    - widespread: species present in at least 10 of the 14 communities;
#    - mean pairwise Jaccard similarity.
#    Two-sided Monte Carlo p-value: 2 * min(upper, lower), capped at 1.
#    If the observed union falls far below the simulated one while richness fits, the species
#    never observed are not explained by DAMOCLES with independent communities: they point to
#    spatial structure (species of the pool that do not occur in these areas), outside the model.
#
# Inputs: DATA_DIR/benicio2021/ (Dryad: frog_data.csv, coordinates.csv) and
# DATA_DIR/benicio2021_trees.rds (not committed); data-raw/benicio2021_taxonomy.csv.
# Output: data-raw/benicio2021_union_check.rds (fits, summary table, simulated statistics),
# written atomically.
# Run: DATA_DIR=<folder with the Dryad data and trees> Rscript data-raw/benicio2021_union_check.R

# ⚙️ Settings ----
# ====
n_sim <- as.integer(Sys.getenv("N_SIM", "999")) # parametric bootstrap replicates
widespread_min <- 10 # a species in at least this many of the 14 areas counts as widespread
seed <- 2812 # 🎲 seed of the bootstrap

# 📁 Paths ----
# ====
data_dir <- Sys.getenv("DATA_DIR", "data-raw")
out <- Sys.getenv("OUT", "data-raw/benicio2021_union_check.rds")

suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE))
options(comdynamite.cite = FALSE)
RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
say <- function(...) message("⏱️ ", stamp(), " ", ...)

# 1️⃣ Data ----
# ====
trees <- readRDS(file.path(data_dir, "benicio2021_trees.rds"))
norm <- function(x) sub("_+$", "", gsub("'", "", x))
comm_raw <- read.csv(file.path(data_dir, "benicio2021", "frog_data.csv"), row.names = 1,
                     check.names = FALSE)
taxonomy <- read.csv("data-raw/benicio2021_taxonomy.csv")
colnames(comm_raw) <- taxonomy$name[match(norm(colnames(comm_raw)), taxonomy$comm_name)]
stopifnot(!anyNA(colnames(comm_raw)))
comm_obs <- as.matrix(comm_raw > 0) * 1L
coords <- read.csv(file.path(data_dir, "benicio2021", "coordinates.csv"), row.names = 1)
coords <- coords[rownames(comm_obs), ]
region <- ifelse(coords$Latitude > -23, "inland", "coast")
say("📥 ", nrow(comm_obs), " areas, ", ncol(comm_obs), " species observed; regions: ",
    paste(names(table(region)), table(region), collapse = ", "))

# Pad the observed matrix to the pool: species of the pool never observed are absent everywhere.
# This is a true zero of the design (not sampled in any area), which is what DAMOCLES assumes.
pad <- function(tree) {
  m <- matrix(0L, nrow(comm_obs), ape::Ntip(tree),
              dimnames = list(rownames(comm_obs), tree$tip.label))
  stopifnot(all(colnames(comm_obs) %in% tree$tip.label))
  m[, colnames(comm_obs)] <- comm_obs
  m
}
rescale <- function(tree) {
  tree$edge.length <- tree$edge.length / max(ape::node.depth.edgelength(tree))
  tree
}

# 2️⃣ Statistics ----
# ====
stats_of <- function(m) {
  occ <- colSums(m)
  both <- tcrossprod(m)
  rich <- rowSums(m)
  low <- lower.tri(both)
  jac <- (both / (outer(rich, rich, "+") - both))[low]
  c(union = sum(occ > 0), richness = mean(rich), singletons = sum(occ == 1),
    widespread = sum(occ >= widespread_min), jaccard = mean(jac, na.rm = TRUE))
}

# 3️⃣ Fits and bootstrap per pool ----
# ====
results <- list()
for (pool in c("community_112", "regional", "pool_248")) {
  tree <- rescale(trees[[pool]]$best)
  comm <- pad(tree)
  shared <- suppressWarnings(damocles_fit(comm, tree, shared = TRUE))
  by_region <- lapply(split(seq_len(nrow(comm)), region), function(i)
    suppressWarnings(damocles_fit(comm[i, , drop = FALSE], tree, shared = TRUE)))
  say("🌳 ", pool, " (", ape::Ntip(tree), " tips): shared gamma = ",
      signif(shared$gamma[1], 4), ", mu = ", signif(shared$mu[1], 4), "; ",
      paste(sprintf("%s gamma = %.4g, mu = %.4g", names(by_region),
                    vapply(by_region, function(x) x$gamma[1], 0),
                    vapply(by_region, function(x) x$mu[1], 0)), collapse = "; "))
  observed <- stats_of(comm)
  sim_shared <- t(replicate(n_sim, stats_of(
    simulate_damocles(tree, shared$gamma[1], shared$mu[1], n = nrow(comm)))))
  sim_region <- t(replicate(n_sim, {
    m <- comm
    for (r in names(by_region)) {
      i <- which(region == r)
      m[i, ] <- simulate_damocles(tree, by_region[[r]]$gamma[1], by_region[[r]]$mu[1],
                                  n = length(i))
    }
    stats_of(m)
  }))
  summarise <- function(sims, model) {
    upper <- (1 + colSums(sweep(sims, 2, observed, ">="))) / (n_sim + 1)
    lower <- (1 + colSums(sweep(sims, 2, observed, "<="))) / (n_sim + 1)
    data.frame(pool = pool, n_pool = ape::Ntip(tree), model = model,
               statistic = names(observed), observed = observed,
               sim_median = apply(sims, 2, stats::median),
               sim_lo = apply(sims, 2, stats::quantile, 0.025),
               sim_hi = apply(sims, 2, stats::quantile, 0.975),
               p = pmin(1, 2 * pmin(upper, lower)), row.names = NULL)
  }
  results[[pool]] <- list(
    shared = shared, by_region = by_region,
    summary = rbind(summarise(sim_shared, "shared"), summarise(sim_region, "by_region")),
    sims = list(shared = sim_shared, by_region = sim_region),
    occupancy = c(shared = shared$gamma[1] / (shared$gamma[1] + shared$mu[1])))
}

summary <- do.call(rbind, lapply(results, `[[`, "summary"))
rownames(summary) <- NULL
options(width = 200)
print(summary, digits = 3)

# 💾 Atomic write ----
# ====
tmp <- paste0(out, ".tmp")
saveRDS(list(results = results, summary = summary, n_sim = n_sim, seed = seed,
             region = setNames(region, rownames(comm_obs)), when = stamp()), tmp)
invisible(file.rename(tmp, out))
say("✅ written ", out)
