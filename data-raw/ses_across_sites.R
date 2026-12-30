# ⚙️ Is the t test of SES across sites inflated because the sites share species?
#
# Purpose: explain a result of data-raw/detection_phylo_signal.R (roadmap, 2zzzp): the one-sample t
#   test of the SES of MPD over sites rejects most neutral communities, even with perfect detection.
# POST HOC: written after that result, without criteria set beforehand.
# Design: neutral communities of the same generator and sizes. The species are shuffled among the
#   tips of the tree, so the null hypothesis holds by construction, in two ways:
#   joint  one shuffle for all sites, so that sites that share species stay dependent;
#   indep  each site takes its value from a different shuffle, which removes the dependence only.
#   If the dependence is the cause, joint is inflated and indep is near 0.05.
#   perm is the alternative: the mean SES of the community against the means of the joint shuffles.
# Precedent: Hardy (2008, J. Ecol. 96: 914-926, 10.1111/j.1365-2745.2008.01421.x) shows the same kind
#   of error for the mean MPD over sites when the null model draws each site independently.
# Inputs: none (the generator comes from detection_phylo_signal.R). Outputs: printed table.
# Run from the root of the package: Rscript data-raw/ses_across_sites.R (about 1 min on 12 cores)

# RUN LOG 2026-12-30 08:30 America/Campo_Grande (1000 communities per size, 36 s, none failed).
# Rejection at 0.05, large (98 sites) and small (23): observed 0.593 and 0.310; joint 0.596 and
# 0.314; indep 0.053 and 0.060; perm 0.049 and 0.044. Mean correlation between sites 0.109, 0.105.

# ⚙️ Settings ------------------------------------------------------------------------------------
# =================================================================================================
Sys.setenv(MODE = "none") # only defines the functions of the study
source("data-raw/detection_phylo_signal.R")
N_COMMUNITIES <- as.integer(Sys.getenv("N_COMMUNITIES", "1000"))
N_SHUFFLES <- 999 # for the centre and spread of each site and for perm
N_TESTED <- 200   # shuffled communities submitted to the t test, per community
WORKERS <- 12
FIRST_SEED <- 900000L # no overlap with the seeds of the study

# 🔧 One community ---------------------------------------------------------------------------------
# =================================================================================================
site_mpd <- function(presence, distances) {
  n <- rowSums(presence)
  rowSums((presence %*% distances) * presence) / (n * (n - 1))
}

one_community <- function(i, size) {
  set.seed(FIRST_SEED + i)
  m <- make_community(size, "neutral")
  presence <- (m$data$comm > 0) * 1
  presence <- presence[, colSums(presence) > 0]
  presence <- presence[rowSums(presence) > 1, ] # MPD needs two species
  distances <- ape::cophenetic.phylo(m$tree)[colnames(presence), colnames(presence)]
  shuffled <- replicate(N_SHUFFLES, {
    moved <- sample.int(ncol(distances))
    site_mpd(presence, distances[moved, moved])
  })
  centre <- rowMeans(shuffled)
  spread <- apply(shuffled, 1, stats::sd)
  joint <- (shuffled - centre) / spread
  indep <- t(apply(joint, 1, sample)) # the values of each site in its own order
  observed <- (site_mpd(presence, distances) - centre) / spread
  p_t <- function(ses) stats::t.test(ses)$p.value
  between <- stats::cor(t(joint))
  c(sites = nrow(presence),
    correlation = mean(between[upper.tri(between)]),
    observed = p_t(observed) <= 0.05,
    joint = mean(apply(joint[, seq_len(N_TESTED)], 2, p_t) <= 0.05),
    indep = mean(apply(indep[, seq_len(N_TESTED)], 2, p_t) <= 0.05),
    perm = (1 + sum(abs(colMeans(joint)) >= abs(mean(observed)))) / (N_SHUFFLES + 1) <= 0.05)
}

# 🏃 Run -------------------------------------------------------------------------------------------
# =================================================================================================
for (size in c("large", "small")) {
  out <- parallel::mclapply(seq_len(N_COMMUNITIES), function(i) {
    tryCatch(one_community(i, size), error = function(e) conditionMessage(e))
  }, mc.cores = WORKERS)
  failed <- vapply(out, is.character, logical(1))
  stamp("✅", size, "communities:", sum(!failed), "failed:", sum(failed))
  print(round(colMeans(do.call(rbind, out[!failed])), 3))
}
