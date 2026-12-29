# Validation of the curve of phylogenetic signal at the metacommunity level: pcps.curve() of the
# package PCPS (Debastiani & Duarte 2014, doi:10.21425/F5FBG22943), called neutral trait
# diffusion representation (NTDR) by Duarte et al. (2018, doi:10.1002/ecy.2081). The curve is
# the R2 of the regression of the community-weighted mean trait (CWM) on the first k principal
# coordinates of phylogenetic structure (PCPS), against the cumulative share of their
# eigenvalues. Nothing here enters the package before 1.0.0: the study decides whether the curve
# is worth a function later. Written from the articles; no code of PCPS (GPL-2) is copied.
#
# WHAT EACH TEST ASKS ---------------------------------------------------------------------------
# ts  Tips shuffled (Debastiani & Duarte 2014; null.model.ts). The trait and the composition stay
#     and species move over the tips, so the PCPS change. H0: the tree carries no information on
#     the species, neither on their traits nor on their distributions. H0 is true only if BOTH
#     lack phylogenetic signal. A rejection with signal in one of them is not a type I error, but
#     it does show that the test cannot say which of the two has the signal.
# bm  Brownian traits (Duarte et al. 2018; null.model.bm). The tree and the composition stay and
#     the trait is simulated. H0: the trait evolved by Brownian motion on this tree AND
#     independently of what set the composition. H0 is true for traits with lambda = 1 that are
#     not the filter, whatever the signal in the distributions.
# bmk As bm, keeping only simulated traits with 0.7 <= K <= 1.3 (K of Blomberg et al. 2003), as in
#     the text of the 2018 article. PCPS 1.0.9 does not do this. Its H0 is not Brownian motion,
#     but Brownian traits whose realised K is near 1.
# Tests of CWM against the environment E, for comparison. H0 of interest: the trait is not linked
#     to E, although E may set the composition.
#     raw_site, raw_trait, raw_max: OLS of CWM on E with sites permuted (H0: CWM unrelated to E),
#       trait values permuted among species (H0: trait values exchangeable among species), and
#       the larger p, the max test that Zeleny (2018, doi:10.1111/jvs.12688) recommends when
#       neither link is assumed.
#     fourth_max: fourth-corner correlation with the larger p of rows and columns (Peres-Neto et
#       al. 2017, doi:10.1111/ecog.02302), with the internal functions behind trait_partition().
#     cor_trait, cor_max: as raw, with the trait replaced by the normalized residuals of a PGLS
#       with intercept only (Duarte et al. 2018).
#
# STATISTICS OF THE CURVE -----------------------------------------------------------------------
# area   Primary. Area under the curve over the cumulative share, trapezoids from (0, 0), minus
#        0.5, the area under the 1:1 line; two-sided p from the ranks among the null areas. It is
#        the area between observed and null curves, up to a constant.
# any    How the figure is read: the curve leaves the pointwise 95% envelope (quantiles 2.5% and
#        97.5% of the null, axis by axis) at one axis or more. Differences below 1e-8 do not count.
# maxdev Secondary. Largest absolute standardised deviation over the axes, with mean and standard
#        deviation over observed and null curves together, which makes the ranks exchangeable.
# area_k Secondary. Mean of R2 over the axes, which does not use the eigenvalues.
#
# DESIGN ----------------------------------------------------------------------------------------
# As Duarte et al. (2018) where possible: tree new in each replicate (treeshapesim, Yule), E from
# U(0, 100), Gaussian response, maxima from U(0, 30), breadths from N(10, 10) above 0, Poisson
# counts turned into incidence, optima from 1 to 101. Empty sites and absent species leave.
# Sizes: article = 100 sites and 100 species; small = 30 and 30.
# neutral: the trait is not the filter. Signal in the distributions (lambda of the optima) 0, 0.5
#   and 1, crossed with signal in the trait: lambda 0, 0.5 and 1 (Brownian), and "high", Brownian
#   on the tree with branches of Grafen with rho = 1.2, the article's level of high signal.
# filter: the trait is the filter. The composition is simulated from trait + N(0, 25) and
#   E + N(0, 25), and the tests use the trait and E without noise (their Table 3); lambda 0, 0.5, 1.
# 15 cells x 2 sizes, 1000 replicates, 199 draws of each null, alpha = 0.05.
#
# CRITERIA, set before any run ------------------------------------------------------------------
# With 1000 replicates the standard error of a rate of 0.05 is 0.007. Type I error is acceptable up
# to 0.07; power is enough from 0.80.
# C1 type I error of `area` with bm: <= 0.07 in the 3 neutral cells with lambda = 1 in the trait, in
#    both sizes.
# C2 type I error of `area` with ts: <= 0.07 in the 2 cells without signal in trait and distribution
#    (neutral and filter), in both sizes.
# C3 `any` as a test: <= 0.07 in the cells of C1 (bm) and of C2 (ts). If it fails, the envelope
#    axis by axis is not a test at 5%.
# C4 power of `area` with bm, article size, lambda 1 in the distributions, neutral: >= 0.80 against
#    trait lambda 0 AND against "high".
# C5 power of `area` with ts, article size, neutral: >= 0.80 with lambda 1 in both.
# C6 specificity of ts for the trait: <= 0.07 with lambda 0 in the trait and 1 in the distributions,
#    neutral, both sizes. If it fails, a departure is not evidence of signal in the trait.
# C7 specificity of bm for the mode of evolution: <= 0.07 in the filter cell with lambda 1, both
#    sizes. If it fails, a departure is not evidence against Brownian motion.
# C8 use that the article proposes, to decide when to correct CWM by phylogeny. Rule: cor_max if
#    `area` with ts has p <= 0.05, raw_max otherwise. It helps if, in both sizes, its type I error
#    is at most 0.02 above that of always correcting in every neutral cell, and its power,
#    averaged over the 3 filter cells, is at least 0.05 above that of always correcting.
# Decision: the curve is a candidate for the package (after 1.0.0) if one null passes all of its
#    criteria on `area` (bm: C1, C4 and C7; ts: C2, C5 and C6), or if C8 passes. Otherwise the result
#    goes to the article whole-tree. Everything else that the script reports is descriptive, and
#    maxdev, area_k and bmk cannot rescue a criterion (but see the amendment for area_k).
# AMENDMENT 2026-12-29, after the pilot and before the full run, approved by the author of the package:
#    shuffling the tips also changes the eigenvalues, so with ts `area` mixes the change of R2 with
#    that of the abscissa, and in the pilot it rejected less than area_k. C2, C5 and C6 are therefore
#    also evaluated on area_k (C2k, C5k, C6k, same limits), and ts passes if one of the two statistics
#    passes its three criteria. area_k stays descriptive for bm, whose abscissa is fixed. The full
#    run uses another seed, so no replicate of the pilot enters it.
# Reported without a criterion: R2 against k / (number of axes), the mean for a CWM unrelated to the
#    axes; the area under the Brownian null, 0 if the 1:1 line were the Brownian expectation; the
#    curve with a star phylogeny; rejections of the pointwise envelope per axis; the tests of CWM.
#
# WHAT WAS CHECKED IN THE SOURCES ---------------------------------------------------------------
# Full texts of the four articles, and pcps.curve() and pcpc.curve.calc() of PCPS 1.0.9 (read on
# CRAN's mirror). The Data S1 and S2 of the 2018 article (cwm.sig) were not read; a public copy of
# cwm.sig() uses nlme::gls() with ape::corBrownian() and normalized residuals, as here.
#
# RUN LOG 2026-12-29 13:41 America/Campo_Grande, pilot (seed 20261229, 16 replicates of the small size
# and 2 of the article size): no failures; 0.13 and 0.85 s per replicate on one core of a busy
# machine, so about 2 h on 2 cores for the full run. Checks: R2 as lm() and 1 with all axes, shares
# as vegan, K as phytools, fourth-corner as ade4, all within 1e-15; noise gives k / (number of
# axes). The normalized residuals of the PGLS depend on the order of the tips in the tree
# (correlation of 0.54 between two orders of the same tree).
# RUN LOG 2026-12-29 13:46 America/Campo_Grande: against pcps.curve() of PCPS 1.0.9 (temporary
# library), in 12 communities, observed curves and curves with the same shuffled tips equal to 1e-14.
# RUN LOG 2026-12-29 16:41 America/Campo_Grande, full run (seed 20261230, 30 cells x 1000 replicates,
# 199 draws of each null, no failures, no NA; 175 min on 2 cores of a busy machine). Worst cell of each:
#   C1 0.055 pass; C2 0.060 pass; C3 bm 0.397 and ts 0.645 FAIL; C4 0.128 FAIL (0.143 against trait
#   lambda 0, 0.128 against "high"); C5 0.181 FAIL; C6 0.196 FAIL (small 0.068); C7 0.328 FAIL (small
#   0.116); C8 type I excess 0.285 FAIL, power gain 0.205 pass; C2k 0.065 pass; C5k 0.916 pass; C6k 0.137
#   FAIL (small 0.057). Decision: no null passes its three criteria and C8 fails, so the curve is not a
#   candidate for the package.
#   Without a criterion: under Brownian motion the mean area is within 0.03 of the 1:1 line.
#   Post hoc, not a criterion: the rule of C8 with area_k in place of area has type I excess 0.026 (small,
#   above the limit) and 0.010 (article), and power gain 0.214 and 0.128. The correction itself reaches
#   a type I error of 0.106 with "high" signal in the trait (article size, distribution lambda 1).
#
# Run from the root of the package. STAGE = checks, run or summary; N_REP, N_NULL, CORES, SIZES
# and OUTPUT change the run; CHUNKS is the folder of finished cells, reused if it has them.
suppressMessages(devtools::load_all(".", quiet = TRUE))
stage <- Sys.getenv("STAGE", "run")
n_rep <- as.integer(Sys.getenv("N_REP", "1000"))
n_null <- as.integer(Sys.getenv("N_NULL", "199"))
cores <- as.integer(Sys.getenv("CORES", "2"))
sizes <- strsplit(Sys.getenv("SIZES", "small,article"), ",")[[1]]
output <- Sys.getenv("OUTPUT", "data-raw/validation_pcps_curve.rds")
chunks <- Sys.getenv("CHUNKS", file.path(tempdir(), "pcps_curve"))
seed <- as.integer(Sys.getenv("SEED", "20261230")) # the pilot used 20261229
clock <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")

# 1. The curve ------------------------------------------------------------------------------------
# R2 on the first k axes for each column of `cwm`. The axes are centred and orthogonal, so the R2
# of k axes is the sum of the squared correlations with each.
curve_r2 <- function(scores, cwm) {
  axes <- sweep(scores, 2, sqrt(colSums(scores^2)), "/")
  centred <- sweep(cwm, 2, colMeans(cwm))
  each <- crossprod(axes, centred)^2
  r2 <- apply(each, 2, cumsum) / rep(colSums(centred^2), each = nrow(each))
  matrix(r2, nrow(each))
}
# signed area between each curve and the 1:1 line
curve_area <- function(r2, share) {
  before <- rbind(0, r2[-nrow(r2), , drop = FALSE])
  colSums(share * (r2 + before) / 2) - 0.5
}
two_sided <- function(null, observed) {
  null <- null[!is.na(null)]
  min(1, 2 * min(sum(null >= observed) + 1, sum(null <= observed) + 1) / (length(null) + 1))
}
# the tests of one curve against a matrix of null curves (axes in rows)
curve_tests <- function(r2, area, null_r2, null_area) {
  limits <- apply(null_r2, 1, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  outside <- r2 < limits[1, ] - 1e-8 | r2 > limits[2, ] + 1e-8
  pooled <- cbind(r2, null_r2)
  spread <- apply(pooled, 1, stats::sd, na.rm = TRUE)
  varies <- which(spread > 1e-8)
  deviation <- apply(abs(pooled[varies, , drop = FALSE] - rowMeans(pooled, na.rm = TRUE)[varies]) /
                       spread[varies], 2, max, na.rm = TRUE)
  c(area = two_sided(null_area, area), any = as.numeric(any(outside)),
    maxdev = permutation_p(deviation[-1], deviation[1]),
    area_k = two_sided(colMeans(null_r2, na.rm = TRUE), mean(r2)),
    out_share = mean(outside), null_area = mean(null_area, na.rm = TRUE))
}
# K of Blomberg et al. (2003) of each column of `x`
blomberg_k <- function(x, cv) {
  inverse <- solve(cv)
  n <- nrow(cv)
  root <- colSums(inverse %*% x) / sum(inverse)
  residual <- x - rep(root, each = n)
  observed <- colSums(residual^2) / colSums(residual * (inverse %*% residual))
  observed / ((sum(diag(cv)) - n / sum(inverse)) / (n - 1))
}
brownian <- function(cv, n) crossprod(covariance_root(cv), matrix(stats::rnorm(nrow(cv) * n), nrow(cv)))
# Brownian traits with K in the range of the 2018 article
brownian_k <- function(cv, n, range = c(0.7, 1.3)) {
  kept <- matrix(0, nrow(cv), 0)
  for (attempt in 1:200) {
    x <- brownian(cv, n)
    k <- blomberg_k(x, cv)
    kept <- cbind(kept, x[, k >= range[1] & k <= range[2], drop = FALSE])
    if (ncol(kept) >= n) return(kept[, seq_len(n)])
  }
  stop("too few Brownian traits with K in the range")
}
curve_analysis <- function(comm, tree, trait, n_null) {
  weights <- comm / rowSums(comm)
  belonging <- fuzzy_belonging(tree)
  cv <- ape::vcv.phylo(tree)[tree$tip.label, tree$tip.label]
  cwm <- weights %*% trait
  axes <- pcps_axes(pcps_gower(weights, belonging))
  r2 <- curve_r2(axes$scores, cwm)
  area <- curve_area(r2, axes$share)
  n_axes <- nrow(r2)
  star <- pcps_axes(pcps_gower(weights, diag(ncol(comm))))
  star_r2 <- curve_r2(star$scores, cwm)

  shuffled <- lapply(seq_len(n_null), function(i) {
    moved <- sample.int(ncol(comm))
    null_axes <- pcps_axes(pcps_gower(weights, belonging[moved, moved]))
    null_r2 <- curve_r2(null_axes$scores, cwm)
    list(r2 = null_r2[seq_len(n_axes)], area = curve_area(null_r2, null_axes$share))
  })
  ts_r2 <- vapply(shuffled, `[[`, numeric(n_axes), "r2")
  ts_area <- vapply(shuffled, `[[`, numeric(1), "area")
  bm_r2 <- curve_r2(axes$scores, weights %*% brownian(cv, n_null))
  bmk_r2 <- curve_r2(axes$scores, weights %*% brownian_k(cv, n_null))
  tests <- c(ts = curve_tests(r2, area, ts_r2, ts_area),
             bm = curve_tests(r2, area, bm_r2, curve_area(bm_r2, axes$share)),
             bmk = curve_tests(r2, area, bmk_r2, curve_area(bmk_r2, axes$share)))
  # the curves at fractions of the axes, to compare with k / n_axes. Sites with the same species
  # share a position, so there is one axis fewer than distinct communities, not than sites
  at <- ceiling(c(0.05, 0.1, 0.25, 0.5, 0.75) * n_axes)
  curves <- c(obs = r2[at], star = star_r2[pmin(at, nrow(star_r2))], ts = rowMeans(ts_r2, na.rm = TRUE)[at],
              bm = rowMeans(bm_r2)[at], chance = at / n_axes)
  c(tests, area = area, star_area = curve_area(star_r2, star$share), n_axes = n_axes,
    k_trait = blomberg_k(cbind(trait), cv), curves)
}

# 2. Tests of CWM against the environment -----------------------------------------------------------
corrected_trait <- function(trait, tree) {
  d <- data.frame(trait = unname(trait), species = tree$tip.label)
  fit <- nlme::gls(trait ~ 1, data = d,
                   correlation = ape::corBrownian(1, phy = tree, form = ~species))
  stats::setNames(as.numeric(stats::residuals(fit, type = "normalized")), tree$tip.label)
}
cwm_tests <- function(comm, env, trait, n_null) {
  weights <- comm / rowSums(comm)
  cwm <- drop(weights %*% trait)
  observed <- abs(stats::cor(cwm, env))
  by_site <- replicate(n_null, abs(stats::cor(cwm, sample(env))))
  by_trait <- abs(stats::cor(weights %*% replicate(n_null, sample(trait)), env))
  p <- c(site = permutation_p(by_site, observed), trait = permutation_p(by_trait, observed))
  c(p, max = max(p))
}
fourth_corner <- function(comm, env, trait, n_null) {
  trait <- cbind(trait = trait)
  env <- cbind(env = env)
  observed <- abs(as.numeric(corner_correlation(comm, trait, env)))
  rows <- t(replicate(n_null, sample.int(nrow(comm))))
  nulls <- corner_nulls(comm, trait, env, env, rows, n_null)
  c(max = max(permutation_p(abs(nulls$site), observed), permutation_p(abs(nulls$taxa), observed)))
}

# 3. One replicate -----------------------------------------------------------------------------------
draw_trait <- function(tree, signal) {
  if (signal == "high") {
    return(trait_bm(ape::compute.brlen(tree, method = "Grafen", power = 1.2)))
  }
  trait_bm(tree, as.numeric(signal))
}
simulate_case <- function(cell) {
  n <- if (cell$size == "article") 100 else 30
  tree <- treeshapesim::sim_tree_shape(n)
  species <- species_traits(tree, lambda = cell$distribution, optima_range = c(1, 101),
                            sigma_mean = 10, sigma_sd = 10, rmax_range = c(0, 30))
  env <- stats::runif(n, 0, 100)
  filter <- cell$role == "filter"
  trait <- if (filter) stats::setNames(species$optimum, tree$tip.label) else draw_trait(tree, cell$trait)
  if (filter) species$optimum <- species$optimum + stats::rnorm(n, 0, 25)
  local_env <- env + if (filter) stats::rnorm(n, 0, 25) else 0
  comm <- simulate_static(species, local_env, incidence = TRUE)$abundance
  occupied <- rowSums(comm) > 0
  matched <- present_species(check_phylo_comm(comm[occupied, ], tree), minimum = 3)
  list(comm = matched$comm, tree = matched$tree, env = env[occupied],
       trait = trait[matched$tree$tip.label])
}
replicate_once <- function(cell, i, n_null) {
  set.seed(seed + cell$id * 1e5 + i)
  case <- simulate_case(cell)
  corrected <- corrected_trait(case$trait, case$tree)
  c(rep = i, sites = nrow(case$comm), species = ncol(case$comm),
    curve_analysis(case$comm, case$tree, case$trait, n_null),
    raw = cwm_tests(case$comm, case$env, case$trait, n_null),
    fourth = fourth_corner(case$comm, case$env, case$trait, n_null),
    cor = cwm_tests(case$comm, case$env, corrected, n_null))
}
cells <- rbind(
  expand.grid(role = "neutral", distribution = c(0, 0.5, 1), trait = c("0", "0.5", "1", "high"),
              size = c("small", "article"), stringsAsFactors = FALSE),
  data.frame(role = "filter", distribution = rep(c(0, 0.5, 1), 2), trait = rep(c("0", "0.5", "1"), 2),
             size = rep(c("small", "article"), each = 3))
)
cells$id <- seq_len(nrow(cells))

# 4. Known cases --------------------------------------------------------------------------------------
if (stage == "checks") {
  set.seed(seed)
  case <- simulate_case(cells[cells$role == "neutral" & cells$distribution == 1 & cells$trait == "1" &
                                cells$size == "small", ])
  weights <- case$comm / rowSums(case$comm)
  cwm <- weights %*% case$trait
  axes <- pcps_axes(pcps_gower(weights, fuzzy_belonging(case$tree)))
  r2 <- curve_r2(axes$scores, cwm)
  n <- nrow(cwm)
  fitted_axes <- seq_len(ncol(axes$scores) - 1)
  by_lm <- vapply(fitted_axes, function(k) {
    summary(stats::lm(cwm ~ axes$scores[, seq_len(k)]))$r.squared
  }, numeric(1))
  noise <- curve_r2(axes$scores, matrix(stats::rnorm(n * 20000), n))
  cat("axes", ncol(axes$scores), "; distinct communities - 1:", nrow(unique(weights)) - 1, "; R2 with all axes - 1:", r2[nrow(r2)] - 1, "\n")
  cat("largest difference from lm():", max(abs(r2[fitted_axes] - by_lm)), "\n")
  cat("CWM equal to axis 1, R2 from axis 1:", curve_r2(axes$scores, axes$scores[, 1, drop = FALSE])[1], "\n")
  cat("noise, largest |mean R2 - k / (n - 1)|:",
      max(abs(rowMeans(noise) - seq_len(nrow(noise)) / (n - 1))), "\n")
  line <- cbind(cumsum(axes$share))
  cat("area of the 1:1 line:", curve_area(line, axes$share), "\n")
  by_vegan <- vegan::wcmdscale(sqrt(vegan::vegdist(weights %*% fuzzy_belonging(case$tree))), eig = TRUE)
  cat("shares against vegan::wcmdscale():",
      max(abs(by_vegan$eig[seq_along(axes$share)] / sum(by_vegan$eig) - axes$share)), "\n")
  cv <- ape::vcv.phylo(case$tree)
  cat("K against phytools:", blomberg_k(cbind(case$trait), cv) -
        as.numeric(phytools::phylosig(case$tree, case$trait, method = "K")), "\n")
  k <- blomberg_k(brownian(cv, 20000), cv)
  cat("Brownian traits: mean K", mean(k), "; share with K in 0.7-1.3:", mean(k >= 0.7 & k <= 1.3), "\n")
  # normalized residuals: uncorrelated with mean 0 under Brownian motion, and they depend on the order of tips
  residual <- corrected_trait(case$trait, case$tree)
  turned <- ape::rotateConstr(case$tree, rev(case$tree$tip.label))
  turned <- ape::read.tree(text = ape::write.tree(turned))
  again <- corrected_trait(case$trait[turned$tip.label], turned)[names(residual)]
  cat("correlation of corrected traits with tips in two orders:", stats::cor(residual, again), "\n")
  corner <- ade4::fourthcorner(data.frame(env = case$env), as.data.frame(case$comm),
                               data.frame(trait = case$trait), nrepet = 9)
  cat("fourth-corner r against ade4:", corner_correlation(case$comm, cbind(trait = case$trait),
                                                          cbind(env = case$env)) - corner$tabD$obs, "\n")
  if (requireNamespace("PCPS", quietly = TRUE)) {
    theirs <- PCPS::pcps.curve(case$comm, ape::cophenetic.phylo(case$tree),
                               data.frame(trait = case$trait), ranks = FALSE)$curve.obs
    cat("against PCPS::pcps.curve():", max(abs(theirs[, 2] - r2)),
        max(abs(theirs[, 1] - cumsum(axes$share))), "\n")
  } else {
    cat("PCPS is not installed: not compared with pcps.curve()\n")
  }
}

# 5. Run ------------------------------------------------------------------------------------------------
if (stage == "run") {
  dir.create(chunks, showWarnings = FALSE, recursive = TRUE)
  RNGkind("Mersenne-Twister")
  todo <- cells[cells$size %in% sizes, ]
  started <- Sys.time()
  for (j in seq_len(nrow(todo))) {
    cell <- todo[j, ]
    file <- file.path(chunks, sprintf("cell_%02d_%d_%d.rds", cell$id, n_rep, n_null))
    if (file.exists(file)) next
    runs <- parallel::mclapply(seq_len(n_rep), function(i) {
      tryCatch(replicate_once(cell, i, n_null), error = function(e) conditionMessage(e))
    }, mc.cores = cores)
    failed <- vapply(runs, function(x) !is.numeric(x), logical(1))
    if (any(failed)) message(clock(), " cell ", cell$id, ": ", sum(failed), " failed: ",
                             toString(unique(unlist(runs[failed]))))
    table <- cbind(cell, as.data.frame(do.call(rbind, runs[!failed])), row.names = NULL)
    attr(table, "failed") <- sum(failed)
    saveRDS(table, paste0(file, ".part"))
    file.rename(paste0(file, ".part"), file)
    message(clock(), " cell ", j, " of ", nrow(todo), " (", cell$size, "), ",
            round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1), " min")
  }
  tables <- lapply(file.path(chunks, sprintf("cell_%02d_%d_%d.rds", todo$id, n_rep, n_null)), readRDS)
  results <- list(runs = do.call(rbind, tables), failed = vapply(tables, attr, numeric(1), "failed"),
                  n_rep = n_rep, n_null = n_null, finished = clock())
  saveRDS(results, output)
}

# 6. Rates and criteria ------------------------------------------------------------------------------------
if (stage %in% c("run", "summary")) {
  results <- readRDS(output)
  runs <- results$runs
  runs$rule <- ifelse(runs$ts.area <= 0.05, runs$cor.max, runs$raw.max)
  p_columns <- c(outer(c("ts", "bm", "bmk"), c("area", "maxdev", "area_k"), paste, sep = "."),
                 "raw.site", "raw.trait", "raw.max", "fourth.max", "cor.trait", "cor.max", "rule")
  rejected <- cbind(runs[c("role", "distribution", "trait", "size")], runs[p_columns] <= 0.05,
                    runs[c("ts.any", "bm.any", "bmk.any")])
  key <- c("size", "role", "distribution", "trait")
  rates <- stats::aggregate(rejected[setdiff(names(rejected), key)], rejected[key], mean)
  rates$n <- stats::aggregate(rejected["raw.max"], rejected[key], length)$raw.max
  rates <- rates[order(rates$size, rates$role, rates$distribution, rates$trait), ]
  pick <- function(column, size = c("small", "article"), role = c("neutral", "filter"),
                   distribution = c(0, 0.5, 1), trait = c("0", "0.5", "1", "high")) {
    rates[rates$size %in% size & rates$role %in% role & rates$distribution %in% distribution &
            rates$trait %in% trait, column]
  }
  top <- function(x) if (length(x) == 0) NA_real_ else max(x)
  low <- function(x) if (length(x) == 0) NA_real_ else min(x)
  excess <- top(pick("rule", role = "neutral") - pick("cor.max", role = "neutral"))
  gain <- low(vapply(intersect(c("small", "article"), rates$size), function(s) {
    mean(pick("rule", s, "filter") - pick("cor.max", s, "filter"))
  }, numeric(1)))
  criteria <- data.frame(
    criterion = c("C1", "C2", "C3 bm", "C3 ts", "C4", "C5", "C6", "C7", "C8 type I", "C8 power",
                  "C2k", "C5k", "C6k"),
    value = c(top(pick("bm.area", role = "neutral", trait = "1")),
              top(pick("ts.area", distribution = 0, trait = "0")),
              top(pick("bm.any", role = "neutral", trait = "1")),
              top(pick("ts.any", distribution = 0, trait = "0")),
              low(pick("bm.area", "article", "neutral", 1, c("0", "high"))),
              low(pick("ts.area", "article", "neutral", 1, "1")),
              top(pick("ts.area", role = "neutral", distribution = 1, trait = "0")),
              top(pick("bm.area", role = "filter", distribution = 1)), excess, gain,
              top(pick("ts.area_k", distribution = 0, trait = "0")),
              low(pick("ts.area_k", "article", "neutral", 1, "1")),
              top(pick("ts.area_k", role = "neutral", distribution = 1, trait = "0"))),
    limit = c(0.07, 0.07, 0.07, 0.07, 0.80, 0.80, 0.07, 0.07, 0.02, 0.05, 0.07, 0.80, 0.07),
    direction = c("<=", "<=", "<=", "<=", ">=", ">=", "<=", "<=", "<=", ">=",
                  "<=", ">=", "<="))
  criteria$pass <- ifelse(criteria$direction == "<=", criteria$value <= criteria$limit,
                          criteria$value >= criteria$limit)
  described <- grep("^(obs|star|ts|bm|chance)[1-5]$|area$|out_share$|^k_trait|^sites$|^species$|^n_axes$",
                    names(runs), value = TRUE)
  described <- setdiff(described, c("ts.area", "bm.area", "bmk.area"))
  means <- stats::aggregate(runs[described], runs[key], mean)
  results <- c(results[c("runs", "failed", "n_rep", "n_null", "finished")],
               list(rates = rates, criteria = criteria, means = means))
  saveRDS(results, output)
  options(width = 200)
  print(data.frame(rates[key], round(rates[setdiff(names(rates), key)], 3)), row.names = FALSE)
  print(data.frame(means[key], round(means[setdiff(names(means), key)], 3)), row.names = FALSE)
  print(criteria, row.names = FALSE)
}
