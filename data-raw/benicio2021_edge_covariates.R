# Edge covariates of the DAMOCLES case study (dev/plano-artigo-damocles.md, step E2), on the
# trees of step E1 (data-raw/benicio2021_trees.R): the best tree and the 100 dated bootstrap trees
# of Portik et al. (2023), each pruned to three pools (the 112 species of the communities, the 248
# of the tree of Benicio et al. 2021, and the regional pool of 222).
# 1. DR (Jetz et al. 2012) per edge with dr_rates(tree, "edge"): the geometric mean of the tip DR
#    below each edge.
# 2. Phenotypic change per edge with traittree::scale_branches_multidimensional() (Maitner et al.
#    2026, bioRxiv doi:10.64898/2026.12.08.772359): multivariate Brownian ancestral states
#    (Rphylopars), then the Euclidean distance between the states at the two ends of each edge,
#    with traits scaled by their SD. Stored both as the amount of change and as change per Myr
#    (rate = TRUE). Traits from TetrapodTraits v3.0.1 (Moura et al. 2024): log snout-vent length
#    (no imputed values among these species), log litter size (partial coverage) and
#    verticality (0 = fossorial to 1 = arboreal). Body mass is left out: it is partly imputed and
#    allometric with length. Species absent from TetrapodTraits stay in the tree with NA traits,
#    so their states come from the reconstruction alone; their terminal edges are flagged.
# Output: DATA_DIR/benicio2021_edge_covariates.rds, a list per pool with, for the best tree, a
# data frame per edge (in the order of tree$edge) and, for the bootstrap trees, one matrix per
# covariate (edges x trees). Like the trees, it is not committed (the trees of Portik et al. have
# no open licence and the values are tied to their edge order).
# ClaDS and BAMM are in their own scripts (step E2, items 3 and 4).
suppressMessages({
  devtools::load_all(".", quiet = TRUE)
  library(traittree)
})

# ⚙️ Settings ----
# ==============================================================================
data_dir <- Sys.getenv("DATA_DIR", "data-raw")           # where the E1 trees live
cores <- as.integer(Sys.getenv("CORES", "8"))             # workers for the 100 bootstrap trees
traits_used <- c("log_svl", "log_litter", "verticality")  # columns passed to traittree
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
RNGkind("L'Ecuyer-CMRG")
set.seed(2026)  # Rphylopars is deterministic; the seed only fixes the parallel streams

# 📂 Paths ----
# ==============================================================================
trees_path <- file.path(data_dir, "benicio2021_trees.rds")
traits_path <- file.path(data_dir, "tetrapodtraits", "TetrapodTraits_v3.0.1.csv")
out_path <- file.path(data_dir, "benicio2021_edge_covariates.rds")
trees <- readRDS(trees_path)
taxonomy <- read.csv(file.path(data_dir, "benicio2021_taxonomy.csv"))
regional <- read.csv(file.path(data_dir, "benicio2021_regional_pool.csv"))
cat("🕒", stamp(), "trees:", paste(names(trees), vapply(trees, function(p) ape::Ntip(p$best),
                                                        numeric(1)), collapse = ", "), "\n")

# 1. DR -----------------------------------------------------------------------------------------
dr_best <- lapply(trees, function(p) dr_rates(p$best, "edge"))
dr_boot <- lapply(trees, function(p) {
  do.call(cbind, parallel::mclapply(p$boot, dr_rates, per = "edge", mc.cores = cores))
})
cat("🕒", stamp(), "1. DR per edge done\n")

# 2. Phenotypic change --------------------------------------------------------------------------
tt <- read.csv(traits_path)
tt <- tt[tt$Class == "Amphibia", ]
tt$key <- gsub(" ", "_", tt$Scientific.Name)
# Candidate names of each canonical name: the name itself, its name in Portik et al., in ATLANTIC
# AMPHIBIANS and in the community matrix, plus the generic synonyms TetrapodTraits (which follows
# an older taxonomy for some genera) may use. The first candidate found in TetrapodTraits wins.
generic <- function(x) c(x, sub("^Boana_", "Hypsiboas_", x),
                         sub("a$", "us", sub("^Boana_", "Hypsiboas_", x[grepl("^Boana_", x)])),
                         sub("^Scinax_", "Ololygon_", x),
                         sub("^Phyllomedusa_", "Pithecopus_", x),
                         sub("^Physalaemus_nattereri$", "Eupemphix_nattereri", x))
candidates <- function(name) {
  pool <- c(taxonomy$portik_name[taxonomy$name == name], taxonomy$comm_name[taxonomy$name == name],
            regional$portik_name[regional$name == name], regional$atlantic_name[regional$name == name])
  pool <- gsub(" ", "_", trimws(pool[!is.na(pool) & pool != ""]))
  unique(generic(unique(c(name, pool))))
}
match_traits <- function(tips) {
  key <- vapply(tips, function(tip) {
    hit <- intersect(candidates(tip), tt$key)
    if (length(hit)) hit[1] else NA_character_
  }, character(1))
  row <- tt[match(key, tt$key), ]
  data.frame(species = tips, tt_name = key,
             log_svl = log(row$BodyLength_mm), log_litter = log(row$LitterSize),
             verticality = row$Verticality, row.names = NULL)
}
traits <- lapply(trees, function(p) match_traits(p$best$tip.label))
for (p in names(traits)) {
  cat("   ", p, ": in TetrapodTraits", sum(!is.na(traits[[p]]$tt_name)), "/", nrow(traits[[p]]),
      "| non-NA per trait:", paste(traits_used, colSums(!is.na(traits[[p]][traits_used])),
                                   sep = " = ", collapse = ", "), "\n")
}
change <- function(tree, trait_table, rate) {
  scaled <- scale_branches_multidimensional(tree, trait_table[c("species", traits_used)],
                                            rate = rate)
  stopifnot(identical(scaled$edge, tree$edge))
  scaled$edge.length
}
pheno_best <- lapply(names(trees), function(p) {
  tree <- trees[[p]]$best
  tips <- tree$tip.label
  no_data <- is.na(traits[[p]]$tt_name)
  data.frame(edge = seq_len(nrow(tree$edge)), parent = tree$edge[, 1], child = tree$edge[, 2],
             length_myr = tree$edge.length, dr = dr_best[[p]],
             pheno_change = change(tree, traits[[p]], rate = FALSE),
             pheno_rate = change(tree, traits[[p]], rate = TRUE),
             tip_without_traits = tree$edge[, 2] <= length(tips) &
               no_data[pmin(tree$edge[, 2], length(tips))])
})
names(pheno_best) <- names(trees)
pheno_boot <- lapply(names(trees), function(p) {
  runs <- parallel::mclapply(trees[[p]]$boot, function(tree) {
    cbind(change = change(tree, traits[[p]], rate = FALSE),
          rate = change(tree, traits[[p]], rate = TRUE))
  }, mc.cores = cores)
  list(pheno_change = sapply(runs, function(r) r[, "change"]),
       pheno_rate = sapply(runs, function(r) r[, "rate"]))
})
names(pheno_boot) <- names(trees)
cat("🕒", stamp(), "2. phenotypic change per edge done\n")
for (p in names(pheno_best)) {
  b <- pheno_best[[p]]
  cat("   ", p, ": edges", nrow(b), "| zero change", sum(b$pheno_change == 0),
      "| terminal edges without traits", sum(b$tip_without_traits),
      "| Spearman log DR vs log rate (non-zero):",
      round(stats::cor(log(b$dr), log(b$pheno_rate), method = "spearman",
                       use = "complete.obs"), 2), "\n")
}

# 💾 Save (atomic) ----
# ==============================================================================
result <- lapply(stats::setNames(names(trees), names(trees)), function(p) {
  list(best = pheno_best[[p]], traits = traits[[p]],
       boot = list(dr = dr_boot[[p]], pheno_change = pheno_boot[[p]]$pheno_change,
                   pheno_rate = pheno_boot[[p]]$pheno_rate))
})
tmp <- paste0(out_path, ".tmp")
saveRDS(result, tmp)
file.rename(tmp, out_path)
cat("🕒", stamp(), "💾 written", out_path, "\n")
