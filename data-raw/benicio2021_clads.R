# ClaDS2 branch rates of the DAMOCLES case study (dev/plano-artigo-damocles.md, step E2, item 3),
# carried from the ClaDS2 run on the whole best tree of Portik et al. (2023)
# (data-raw/benicio2021_clads.jl, output DATA_DIR/benicio2021_clads.Rdata) to the best trees of
# the three pools of step E1 (data-raw/benicio2021_trees.R).
# The pool trees are pruned from the Portik tree plus grafted taxa, so the method is the one of
# data-raw/benicio2021_bamm.R: each pool edge takes the rate of the Portik edge above the most
# recent common ancestor of its species that are in the Portik tree (by their name in Portik et
# al.); edges whose species were all grafted take the rate of their parent edge. The rate is the
# MAP of the branch-specific speciation rate (lambdai_map, in the edge order of the tree saved by
# PANDA.jl). Only the best tree: ClaDS2 on the 100 bootstrap trees is out of reach (~6.9 s per
# iteration on 5326 tips).
# Output: DATA_DIR/benicio2021_clads.rds (not committed, like the trees).

# ⚙️ Settings ----
# ==============================================================================
data_dir <- Sys.getenv("DATA_DIR", "data-raw")
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")

# 📂 Paths ----
# ==============================================================================
clads_path <- file.path(data_dir, "benicio2021_clads.Rdata")
out_path <- file.path(data_dir, "benicio2021_clads.rds")
trees <- readRDS(file.path(data_dir, "benicio2021_trees.rds"))
taxonomy <- read.csv(file.path(data_dir, "benicio2021_taxonomy.csv"))
regional <- read.csv(file.path(data_dir, "benicio2021_regional_pool.csv"))
load(clads_path)  # CladsOutput
clads_tree <- CladsOutput$tree
rates <- CladsOutput$lambdai_map
stopifnot(length(rates) == nrow(clads_tree$edge))
norm <- function(x) sub("_+$", "", gsub("'", "", x))  # as in data-raw/benicio2021_trees.R
clads_tree$tip.label <- norm(clads_tree$tip.label)
cat("🕒", stamp(), "ClaDS tree:", ape::Ntip(clads_tree), "tips; Gelman statistic",
    format(CladsOutput$gelm[2], digits = 3), "\n")

# 1. Names in Portik et al. ---------------------------------------------------------------------
portik_name <- c(stats::setNames(norm(taxonomy$portik_name), taxonomy$name),
                 stats::setNames(norm(regional$portik_name), regional$name))
portik_name <- portik_name[!is.na(portik_name) & portik_name != ""]
portik_name <- portik_name[!duplicated(names(portik_name))]

# 2. Mapping ------------------------------------------------------------------------------------
map_rates <- function(tree) {
  n_tip <- ape::Ntip(tree)
  values <- vapply(tree$edge[, 2], function(node) {
    tips <- if (node <= n_tip) tree$tip.label[node] else ape::extract.clade(tree, node)$tip.label
    v <- intersect(portik_name[tips], clads_tree$tip.label)
    if (!length(v)) return(NA_real_)
    target <- if (length(v) == 1) match(v, clads_tree$tip.label) else ape::getMRCA(clads_tree, v)
    e <- which(clads_tree$edge[, 2] == target)
    if (length(e)) rates[e] else NA_real_
  }, numeric(1))
  parent_edge <- match(tree$edge[, 1], tree$edge[, 2])
  for (e in seq_along(values)) {  # cladewise order: parents before children
    if (is.na(values[e]) && !is.na(parent_edge[e])) values[e] <- values[parent_edge[e]]
  }
  values
}
result <- lapply(trees, function(p) map_rates(p$best))
for (p in names(result)) {
  cat("   ", p, ": edges", length(result[[p]]), "| NA", sum(is.na(result[[p]])),
      "| MAP rate range", paste(signif(range(result[[p]], na.rm = TRUE), 3), collapse = "-"), "\n")
}

# 💾 Save (atomic) ----
# ==============================================================================
tmp <- paste0(out_path, ".tmp")
saveRDS(list(map_rates = result, gelman = CladsOutput$gelm,
             parameters = c(sigma = CladsOutput$sig_map, alpha = CladsOutput$al_map,
                            epsilon = CladsOutput$eps_map, lambda0 = CladsOutput$lambda0_map)),
        tmp)
file.rename(tmp, out_path)
cat("🕒", stamp(), "💾 written", out_path, "\n")
