# 🗺️ Expected versus observed union with one pool per region, for the DAMOCLES paper
# (dev/plano-artigo-damocles.md, S5, "União esperada × observada", consequence 1).
# data-raw/benicio2021_union_check.R showed that with the state-wide pool (222) or the 248 of
# the tree of Benicio et al. the fitted model expects ~200 species in the union of the 14 areas
# against 112 observed. Here each region gets its own pool, from the records of ATLANTIC
# AMPHIBIANS (Vancine et al. 2018) near its areas, and the check is repeated per region.
#
# Design
# 1. Regions as in data-raw/s5_benicio_spatial.R: inland (latitude north of 23 S) and coast /
#    Serra do Mar, seven areas each.
# 2. Pool of a region at distance d: the species observed in its seven areas, plus the anurans
#    of ATLANTIC AMPHIBIANS recorded at sites within d km (haversine) of at least one of its
#    areas, restricted to the 222 species of the regional pool (data-raw/benicio2021_trees.R;
#    names through data-raw/benicio2021_regional_pool.csv). Records outside that table (sites in
#    other states, names without a match) are counted and left out, because they have no place
#    on the tree. d = 25, 50 and 100 km; d = 0 is the observed union of the region (the pool
#    that fits the union by construction, as a reference).
# 3. Tree: the best regional tree pruned to the pool (ape::keep.tip()), rescaled to height one.
# 4. Constant DAMOCLES fit to the seven communities of the region (damocles_fit(shared = TRUE));
#    N_SIM sets of seven communities simulated independently with the fitted rates.
#    Statistics: union, mean richness, singletons (one area), widespread (at least
#    WIDESPREAD_MIN of the seven areas), mean pairwise Jaccard; two-sided Monte Carlo p.
#    Also the profile of the log-likelihood along the scale of the rates (gamma and mu
#    multiplied by the same factor), to see whether the scale becomes identified.
#
# Inputs: DATA_DIR/benicio2021/ (Dryad), DATA_DIR/benicio2021_trees.rds (not committed),
# ATLANTIC_DIR/ATLANTIC_AMPHIBIANS_{sites,species}.csv, data-raw/benicio2021_taxonomy.csv and
# data-raw/benicio2021_regional_pool.csv.
# Output: data-raw/benicio2021_union_region.rds (pools, fits, summary), written atomically.
# Run: DATA_DIR=... ATLANTIC_DIR=... Rscript data-raw/benicio2021_union_region.R

# ⚙️ Settings ----
# ====
n_sim <- as.integer(Sys.getenv("N_SIM", "999")) # parametric bootstrap replicates
distances <- c(0, 25, 50, 100) # km around the areas of a region; 0 = observed union only
widespread_min <- 5 # a species in at least this many of the seven areas counts as widespread
profile_scale <- c(1e-3, 1e-2, 0.1, 1, 10) # factors on the fitted rates for the profile
seed <- 2813 # 🎲 seed of the bootstrap

# 📁 Paths ----
# ====
data_dir <- Sys.getenv("DATA_DIR", "data-raw")
atlantic_dir <- Sys.getenv("ATLANTIC_DIR", file.path(data_dir, "atlantic_amphibians"))
out <- Sys.getenv("OUT", "data-raw/benicio2021_union_region.rds")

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
comm_raw <- read.csv(file.path(data_dir, "benicio2021", "frog_data.csv"), row.names = 1,
                     check.names = FALSE)
taxonomy <- read.csv("data-raw/benicio2021_taxonomy.csv")
colnames(comm_raw) <- taxonomy$name[match(norm(colnames(comm_raw)), taxonomy$comm_name)]
stopifnot(!anyNA(colnames(comm_raw)), all(colnames(comm_raw) %in% regional_tree$tip.label))
comm_obs <- as.matrix(comm_raw > 0) * 1L
coords <- read.csv(file.path(data_dir, "benicio2021", "coordinates.csv"), row.names = 1)
coords <- coords[rownames(comm_obs), ]
region <- ifelse(coords$Latitude > -23, "inland", "coast")

pool_table <- read.csv("data-raw/benicio2021_regional_pool.csv")
sites <- read.csv(file.path(atlantic_dir, "ATLANTIC_AMPHIBIANS_sites.csv"))
species <- read.csv(file.path(atlantic_dir, "ATLANTIC_AMPHIBIANS_species.csv"))
species <- species[species$order %in% "Anura" & !is.na(species$valid_name), ]
species$valid_name <- gsub(" ", "_", species$valid_name)
# Tree names of the records; NA when the record has no place on the regional tree.
species$name <- pool_table$name[match(species$valid_name, pool_table$atlantic_name)]
species$name[!species$name %in% regional_tree$tip.label] <- NA
say("📥 ", nrow(comm_obs), " areas (", paste(names(table(region)), table(region), collapse = ", "),
    "); ATLANTIC AMPHIBIANS: ", nrow(sites), " sites, ", nrow(species), " anuran records")

km <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  6371 * 2 * asin(sqrt(a))
}
# Distance from each ATLANTIC site to the nearest area of each region.
near <- sapply(c("inland", "coast"), function(r) {
  a <- coords[region == r, ]
  apply(sapply(seq_len(nrow(a)), function(i)
    km(a$Latitude[i], a$Longitude[i], sites$latitude, sites$longitude)), 1, min)
})

# 2️⃣ Statistics ----
# ====
stats_of <- function(m) {
  occ <- colSums(m)
  both <- tcrossprod(m)
  rich <- rowSums(m)
  jac <- (both / (outer(rich, rich, "+") - both))[lower.tri(both)]
  c(union = sum(occ > 0), richness = mean(rich), singletons = sum(occ == 1),
    widespread = sum(occ >= widespread_min), jaccard = mean(jac, na.rm = TRUE))
}

# 3️⃣ Pools, fits and bootstrap ----
# ====
rows <- list()
fits <- list()
pools <- list()
for (r in c("inland", "coast")) {
  obs_r <- comm_obs[region == r, , drop = FALSE]
  observed_sp <- colnames(obs_r)[colSums(obs_r) > 0]
  for (d in distances) {
    ids <- sites$id[near[, r] <= d]
    rec <- species[species$id %in% ids, ]
    atlantic_sp <- unique(stats::na.omit(rec$name))
    off_tree <- unique(rec$valid_name[is.na(rec$name)])
    pool <- union(observed_sp, atlantic_sp)
    tree <- ape::keep.tip(regional_tree, pool)
    tree$edge.length <- tree$edge.length / max(ape::node.depth.edgelength(tree))
    comm <- matrix(0L, nrow(obs_r), length(pool), dimnames = list(rownames(obs_r), tree$tip.label))
    comm[, observed_sp] <- obs_r[, observed_sp]
    fit <- suppressWarnings(damocles_fit(comm, tree, shared = TRUE))
    g <- fit$gamma[1]
    m <- fit$mu[1]
    prof <- vapply(profile_scale, function(k) sum(damocles_loglik(comm, tree, g * k, m * k)), 0)
    observed <- stats_of(comm)
    sims <- t(replicate(n_sim, stats_of(simulate_damocles(tree, g, m, n = nrow(comm)))))
    upper <- (1 + colSums(sweep(sims, 2, observed, ">="))) / (n_sim + 1)
    lower <- (1 + colSums(sweep(sims, 2, observed, "<="))) / (n_sim + 1)
    key <- paste(r, d, sep = "_")
    say("🌳 ", r, ", ", d, " km: ", length(ids), " sites, pool ", length(pool), " (observed ",
        length(observed_sp), ", ATLANTIC on the tree ", length(atlantic_sp), ", off the tree ",
        length(off_tree), "); gamma = ", signif(g, 4), ", mu = ", signif(m, 4),
        "; union expected ", stats::median(sims[, "union"]), " vs ", observed[["union"]])
    pools[[key]] <- list(pool = pool, atlantic = atlantic_sp, off_tree = off_tree,
                         n_sites = length(ids))
    fits[[key]] <- list(fit = fit, profile = data.frame(scale = profile_scale,
                                                        dloglik = prof - max(prof)),
                        sims = sims)
    rows[[key]] <- data.frame(region = r, distance_km = d, n_sites = length(ids),
                              n_pool = length(pool), n_observed = length(observed_sp),
                              gamma = g, mu = m, occupancy = g / (g + m),
                              dloglik_scale_0.01 = prof[profile_scale == 0.01] - max(prof),
                              statistic = names(observed), observed = observed,
                              sim_median = apply(sims, 2, stats::median),
                              sim_lo = apply(sims, 2, stats::quantile, 0.025),
                              sim_hi = apply(sims, 2, stats::quantile, 0.975),
                              p = pmin(1, 2 * pmin(upper, lower)), row.names = NULL)
  }
}
summary <- do.call(rbind, rows)
rownames(summary) <- NULL
options(width = 220)
print(summary, digits = 3)

# 💾 Atomic write ----
# ====
tmp <- paste0(out, ".tmp")
saveRDS(list(summary = summary, pools = pools, fits = fits, n_sim = n_sim, seed = seed,
             distances = distances, widespread_min = widespread_min,
             region = setNames(region, rownames(comm_obs)), when = stamp()), tmp)
invisible(file.rename(tmp, out))
say("✅ written ", out)
