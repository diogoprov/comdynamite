# BAMM regimes and branch rates of the DAMOCLES case study (dev/plano-artigo-damocles.md, step E2,
# item 4), carried from the BAMM runs of Vasquez-Restrepo et al. (2024; 100 amphibian trees of
# 7239 tips, event data in DATA_DIR/vasquez2024/Amphibians_BAMM FILES.zip) to the trees of step E1
# (data-raw/benicio2021_trees.R; Portik et al. 2023 pruned to three pools).
# The topologies differ, so shifts are not moved edge by edge. Each pool edge gets the value of a
# Vasquez edge: the edge above the most recent common ancestor, in the Vasquez tree, of the pool
# species below the pool edge (matched by name; see `candidates()`). A pool edge whose species
# are all absent from the Vasquez tree (undescribed lineages and grafted taxa, 11 of 222 in the
# regional pool) takes the value of its parent edge. The value on a pool edge is therefore that
# of the youngest Vasquez edge on its path; deeper pieces of the path are not averaged.
# For each Vasquez tree k (k = 1..100): `n_samples` posterior samples (after 10% burn-in), each
# giving (i) the regime of every edge (its BAMM event, as a factor) and (ii) the mean speciation
# rate of every edge (getMarginalBranchRateMatrix()); plus the best shift configuration
# (getBestShiftConfiguration()). They are mapped onto the best Portik tree and onto Portik
# bootstrap tree k, a pairing by index that only spreads tree uncertainty, not a correspondence.
# Output: DATA_DIR/benicio2021_bamm.rds (not committed: tied to the edge order of the Portik
# trees). Per-tree checkpoints in DATA_DIR/benicio2021_bamm_jobs/. BAMMtools (GPL) only here.
suppressMessages(library(BAMMtools))

# ⚙️ Settings ----
# ==============================================================================
data_dir <- Sys.getenv("DATA_DIR", "data-raw")
cores <- as.integer(Sys.getenv("CORES", "6"))     # Vasquez trees processed in parallel
n_samples <- 10L                                  # posterior samples kept per Vasquez tree
burnin <- 0.1                                     # fraction of the BAMM chain discarded
expected_shifts <- 1                              # prior used by getBestShiftConfiguration()
resume <- TRUE                                    # FALSE to redo every tree
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
RNGkind("L'Ecuyer-CMRG")
set.seed(2024)  # which posterior samples getEventData() keeps

# 📂 Paths ----
# ==============================================================================
zip_path <- file.path(data_dir, "vasquez2024", "Amphibians_BAMM FILES.zip")
jobs_dir <- file.path(data_dir, "benicio2021_bamm_jobs")
out_path <- file.path(data_dir, "benicio2021_bamm.rds")
dir.create(jobs_dir, showWarnings = FALSE)
trees <- readRDS(file.path(data_dir, "benicio2021_trees.rds"))
taxonomy <- read.csv(file.path(data_dir, "benicio2021_taxonomy.csv"))
regional <- read.csv(file.path(data_dir, "benicio2021_regional_pool.csv"))

# 1. Names --------------------------------------------------------------------------------------
# Candidate names of each canonical name, as in data-raw/benicio2021_edge_covariates.R, plus the
# name in the tree of Benicio et al. The Vasquez trees follow an older taxonomy for some genera.
generic <- function(x) c(x, sub("^Boana_", "Hypsiboas_", x),
                         sub("a$", "us", sub("^Boana_", "Hypsiboas_", x[grepl("^Boana_", x)])),
                         sub("^Scinax_", "Ololygon_", x),
                         sub("^Phyllomedusa_", "Pithecopus_", x),
                         sub("^Physalaemus_nattereri$", "Eupemphix_nattereri", x))
candidates <- function(name) {
  pool <- c(taxonomy$portik_name[taxonomy$name == name], taxonomy$comm_name[taxonomy$name == name],
            taxonomy$tree_name[taxonomy$name == name],
            regional$portik_name[regional$name == name], regional$atlantic_name[regional$name == name])
  pool <- gsub(" ", "_", trimws(pool[!is.na(pool) & pool != ""]))
  unique(generic(unique(c(name, pool))))
}
# All Vasquez trees share their tip set, so names are matched once, on tree 1.
tmp_dir <- tempfile("vasquez")
dir.create(tmp_dir)
utils::unzip(zip_path, files = "Amphibians/Amphibians_Tree_1.tre", exdir = tmp_dir)
vasquez_tips <- ape::read.tree(file.path(tmp_dir, "Amphibians/Amphibians_Tree_1.tre"))$tip.label
pool_tips <- unique(unlist(lapply(trees, function(p) p$best$tip.label)))
key <- vapply(pool_tips, function(tip) {
  hit <- intersect(candidates(tip), vasquez_tips)
  if (length(hit)) hit[1] else NA_character_
}, character(1))
for (p in names(trees)) {
  cat("🕒", stamp(), p, ": in the Vasquez trees", sum(!is.na(key[trees[[p]]$best$tip.label])),
      "/", ape::Ntip(trees[[p]]$best), "\n")
}

# 2. Mapping ------------------------------------------------------------------------------------
# For a pool tree, the Vasquez names below each edge (NULL when none is matched).
below_names <- function(tree) {
  n_tip <- ape::Ntip(tree)
  lapply(tree$edge[, 2], function(node) {
    tips <- if (node <= n_tip) tree$tip.label[node] else
      ape::extract.clade(tree, node)$tip.label
    v <- key[tips]
    v[!is.na(v)]
  })
}
# The Vasquez edge for each pool edge; NA when no species below it is matched.
vasquez_edge <- function(pool_tree, names_below, vtree) {
  vapply(names_below, function(v) {
    if (!length(v)) return(NA_integer_)
    node <- if (length(v) == 1) match(v, vtree$tip.label) else ape::getMRCA(vtree, v)
    e <- which(vtree$edge[, 2] == node)
    if (length(e)) e else NA_integer_  # the root has no edge
  }, integer(1))
}
# Fill NA edges from their parent edge, top down (tree$edge is in cladewise order).
fill_from_parent <- function(values, tree) {
  parent_edge <- match(tree$edge[, 1], tree$edge[, 2])
  for (e in seq_along(values)) {
    if (is.na(values[e]) && !is.na(parent_edge[e])) values[e] <- values[parent_edge[e]]
  }
  values
}
map_values <- function(edge_map, tree, values) fill_from_parent(values[edge_map], tree)
names_below <- lapply(trees, function(p) {
  list(best = below_names(p$best), boot = lapply(p$boot, below_names))
})

# 3. One Vasquez tree ---------------------------------------------------------------------------
run_tree <- function(k) {
  job <- file.path(jobs_dir, sprintf("tree_%03d.rds", k))
  if (resume && file.exists(job)) return(job)
  dir_k <- tempfile(sprintf("vasquez_%03d_", k))
  dir.create(dir_k)
  on.exit(unlink(dir_k, recursive = TRUE))
  files <- sprintf(c("Amphibians/Amphibians_Tree_%d.tre",
                     "Amphibians/event_data/Amphibians_Tree_%d_event_data.txt"), k)
  utils::unzip(zip_path, files = files, exdir = dir_k)
  vtree <- ape::read.tree(file.path(dir_k, files[1]))
  quiet <- function(x) {
    utils::capture.output(value <- suppressMessages(x))
    value
  }
  edata <- quiet(getEventData(vtree, file.path(dir_k, files[2]), burnin = burnin,
                              nsamples = n_samples, verbose = FALSE))
  stopifnot(identical(edata$edge, vtree$edge))
  lambda <- getMarginalBranchRateMatrix(edata, verbose = FALSE)$lambda_branch_matrix
  best <- quiet(getBestShiftConfiguration(edata, expectedNumberOfShifts = expected_shifts))
  one_target <- function(pool_tree, nb) {
    edge_map <- vasquez_edge(pool_tree, nb, vtree)
    list(regimes = lapply(edata$eventVectors, function(ev) {
           factor(map_values(edge_map, pool_tree, ev))
         }),
         lambda = sapply(seq_len(ncol(lambda)), function(i) {
           map_values(edge_map, pool_tree, lambda[, i])
         }),
         best = factor(map_values(edge_map, pool_tree, best$eventVectors[[1]])))
  }
  result <- lapply(stats::setNames(names(trees), names(trees)), function(p) {
    list(best_tree = one_target(trees[[p]]$best, names_below[[p]]$best),
         boot_tree = one_target(trees[[p]]$boot[[k]], names_below[[p]]$boot[[k]]))
  })
  result$n_shifts <- vapply(edata$eventData, nrow, integer(1)) - 1L
  tmp <- paste0(job, ".tmp")
  saveRDS(result, tmp)
  file.rename(tmp, job)
  job
}
cat("🕒", stamp(), "3. 100 Vasquez trees on", cores, "workers; checkpoints in", jobs_dir, "\n")
status <- parallel::mclapply(1:100, function(k) {
  tryCatch({
    run_tree(k)
    "ok"
  }, error = function(e) conditionMessage(e))
}, mc.cores = cores, mc.preschedule = FALSE)
failed <- which(unlist(status) != "ok")
cat("🕒", stamp(), "trees done:", 100 - length(failed), "/ 100\n")
if (length(failed)) {
  cat("❌ failed:", paste(failed, collapse = ", "), "\n   first error:", status[[failed[1]]], "\n")
  stop("some Vasquez trees failed; rerun to resume", call. = FALSE)
}

# 4. Assemble -----------------------------------------------------------------------------------
jobs <- lapply(1:100, function(k) readRDS(file.path(jobs_dir, sprintf("tree_%03d.rds", k))))
result <- lapply(stats::setNames(names(trees), names(trees)), function(p) {
  list(best = list(regimes = unlist(lapply(jobs, function(j) j[[p]]$best_tree$regimes),
                                    recursive = FALSE),
                   lambda = do.call(cbind, lapply(jobs, function(j) j[[p]]$best_tree$lambda)),
                   best_configuration = lapply(jobs, function(j) j[[p]]$best_tree$best)),
       boot = lapply(jobs, function(j) j[[p]]$boot_tree))
})
result$n_shifts <- unlist(lapply(jobs, function(j) j$n_shifts))
for (p in names(trees)) {
  n_regimes <- lengths(lapply(result[[p]]$best$regimes, levels))
  cat("   ", p, ": regimes per sample on the best tree, median", stats::median(n_regimes),
      "(range", paste(range(n_regimes), collapse = "-"), "); best configurations with > 1 regime:",
      sum(vapply(result[[p]]$best$best_configuration, nlevels, integer(1)) > 1), "/ 100\n")
}
cat("    shifts per sample over the whole tree: median", stats::median(result$n_shifts), "\n")
tmp <- paste0(out_path, ".tmp")
saveRDS(result, tmp)
file.rename(tmp, out_path)
cat("🕒", stamp(), "💾 written", out_path, "\n")
