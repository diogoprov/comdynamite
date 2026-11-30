# Why does local adaptation track the environment less closely than plasticity? A test of the
# interpretation left untested in data-raw/wright_identifiability.R. Run from the package root:
#   Rscript data-raw/wright_gene_flow.R
# Writes data-raw/wright_gene_flow.rds.
#
# Hypothesis (derived after the run of wright_identifiability.R): under selection, gene flow
# from sites with other environments pulls each population away from its local optimum, so the
# association between divergence and environmental difference is weak; a plastic phenotype
# responds to its own site and pays no such cost.
#
# Design, fixed before running (2026-11-29). The model, landscape, sampling and statistics of
# wright_identifiability.R (7 x 7 torus, 300 steps, extirpation 0.005, environmental variance
# 20, 20 individuals per population, exponential kernel), with:
#   selection   genetic variance 20, no drift, niche width (strength of selection) 10, 20 or 40;
#   plasticity  no genetic variance, b = 0.15 (the calibrated value), no selection;
# crossed with emigration 0.001, 0.01, 0.1 and 0.3, kernel scale 0.5, 1 and 2 cells and the
# smooth and patchy landscapes, 50 replicates per cell (96 cells). Statistics per replicate:
# the environmental association of wright_identifiability.R (partial correlation between the
# standardised difference of the sampled means of each pair and their environmental difference,
# given distance), and, from the true genetic means of all occupied sites, the slope of the
# genetic mean on the environment, whose value without gene flow is 1 (the optimum equals the
# environment).
#
# Criteria fixed before running (medians over replicates):
#   H1 under selection, in every combination of niche width, kernel scale and landscape, the
#      environmental association and the slope of the genetic means both decrease at each step
#      from emigration 0.001 to 0.3;
#   H2 under plasticity, the environmental association varies by less than 0.1 across the
#      four emigration rates, in every combination of kernel scale and landscape;
#   H3 under selection with emigration 0.001 and niche width 10, the environmental
#      association is at least 0.8 in every combination of kernel scale and landscape;
#   H4 under selection with emigration 0.1, the environmental association increases as the
#      niche width falls from 40 to 20 to 10, in every combination of kernel scale and
#      landscape.
#
# Result (2026-11-29, 4800 runs in 59 s): H2 and H3 passed, H1 and H4 failed.
#   H1 the slope of the genetic means on the environment fell at each step of emigration in
#      all 18 combinations (from 0.72-0.99 at 0.001 to 0.02-0.06 at 0.3), but the
#      environmental association rose from emigration 0.001 to 0.01 in 7 of them (all six with
#      niche width 40, and niche width 20 with kernel scale 0.5 on the smooth landscape), and
#      fell at every later step in all 18. With weak selection and almost no dispersal,
#      adaptation was incomplete (slope 0.71-0.84) and fewer sites were occupied.
#   H2 the association under plasticity stayed between 0.90 and 0.92 at every emigration.
#   H3 with emigration 0.001 and niche width 10, the association under selection was 0.97 in
#      every combination, above that of plasticity.
#   H4 failed in the opposite direction: at emigration 0.1, the association was highest with
#      the weakest selection (0.45-0.79 with niche width 40, against 0.03-0.30 with 10), while
#      the slopes were similar (0.06-0.22). Why is not tested here.
# So gene flow does erode the match between local adaptation and the environment, and a
# plastic phenotype does not pay that cost; at low dispersal, selection matched the
# environment more closely than plasticity with b = 0.15. The standardised divergence under
# selection fell from 4.3-5.1 to 0.3-0.9 as emigration rose, whereas under plasticity it
# stayed near 1.17, which is why matching magnitudes on average over cells in
# wright_identifiability.R did not match them within cells.
library(comdynamite)
options(comdynamite.cite = FALSE)
source("data-raw/wright_identifiability.R")  # pair_stats(), partial_cor(); its main block is guarded

gf_cells <- rbind(
  expand.grid(process = "selection", niche = c(10, 20, 40), emigration = c(0.001, 0.01, 0.1, 0.3),
              scale = c(0.5, 1, 2), landscape = c("smooth", "patchy"), stringsAsFactors = FALSE),
  expand.grid(process = "plasticity", niche = NA, emigration = c(0.001, 0.01, 0.1, 0.3),
              scale = c(0.5, 1, 2), landscape = c("smooth", "patchy"), stringsAsFactors = FALSE))
gf_b <- 0.15

gf_one <- function(cell, seed) {
  set.seed(seed)
  bw <- if (cell$landscape == "smooth") 3 else 0.3
  land <- landscape_grid(7, env_bandwidth = bw, disp_scale = cell$scale)
  site_names <- paste0("site", seq_along(land$env))
  dimnames(land$dist) <- list(site_names, site_names)
  sigma <- stats::median(kernel_sigma(land$dispersal, land$dist))
  if (cell$process == "selection") {
    traits <- data.frame(optimum = 50, sigma = cell$niche, r_max = 3, row.names = "sp1")
    evo <- evolution_control(20, ne_ratio = Inf, env_var = 20)
  } else {
    traits <- data.frame(optimum = 50, sigma = 1e4, r_max = 3, row.names = "sp1")
    evo <- evolution_control(0, ne_ratio = Inf, plasticity = gf_b, env_var = 20)
  }
  sim <- simulate_metacommunity(land, traits, matrix(0.01), n_steps = 300,
                                dispersal = cell$emigration, extirpation = 0.005,
                                evolution = evo)
  occupied <- sim$abundance[, 1] > 0
  if (sum(occupied) < 10) return(NULL)
  genetic <- sim$evolution$genetic[occupied, 1]
  env <- land$env[occupied]
  slope <- unname(stats::coef(stats::lm(genetic ~ env))[2])
  ind <- sample_individuals(sim, n = 20, source = "evolution", min_n = 2)
  ph <- pair_stats(ind$trait, ind$site, land, sigma)
  data.frame(cell, seed = seed, sigma = sigma, n_sites = sum(occupied), slope = slope,
             env_assoc = unname(ph["env_assoc"]), w_median = unname(ph["w_median"]),
             diff_sd = unname(ph["diff_sd"]), micro = unname(ph["micro"]), row.names = NULL)
}

gf_criteria <- function(res) {
  med <- stats::aggregate(cbind(env_assoc, slope, w_median, diff_sd) ~
                            process + niche + emigration + scale + landscape,
                          transform(res, niche = ifelse(is.na(niche), 0, niche)), stats::median)
  sel <- med[med$process == "selection", ]
  pla <- med[med$process == "plasticity", ]
  dec <- function(v) all(diff(v) < 0)
  h1 <- vapply(split(sel, list(sel$niche, sel$scale, sel$landscape), drop = TRUE), function(x) {
    x <- x[order(x$emigration), ]
    dec(x$env_assoc) && dec(x$slope)
  }, logical(1))
  h2 <- vapply(split(pla, list(pla$scale, pla$landscape), drop = TRUE),
               function(x) diff(range(x$env_assoc)) < 0.1, logical(1))
  h3 <- sel$env_assoc[sel$emigration == 0.001 & sel$niche == 10] >= 0.8
  h4 <- vapply(split(sel[sel$emigration == 0.1, ], list(sel$scale[sel$emigration == 0.1],
                                                        sel$landscape[sel$emigration == 0.1]),
                     drop = TRUE), function(x) {
    x <- x[order(-x$niche), ]
    all(diff(x$env_assoc) > 0)
  }, logical(1))
  list(medians = med, h1 = h1, h2 = h2, h3 = h3, h4 = h4,
       criteria = c(H1 = all(h1), H2 = all(h2), H3 = all(h3), H4 = all(h4)))
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  jobs <- expand.grid(cell = seq_len(nrow(gf_cells)), rep = 1:50)
  jobs$seed <- 20261300 + seq_len(nrow(jobs))
  out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    tryCatch(gf_one(gf_cells[jobs$cell[i], ], jobs$seed[i]), error = function(e) {
      message("job ", i, ": ", conditionMessage(e))
      NULL
    })
  }, mc.cores = cores)
  res <- do.call(rbind, out)
  cr <- gf_criteria(res)
  print(cr$medians[order(cr$medians$process, cr$medians$landscape, cr$medians$scale,
                         cr$medians$niche, cr$medians$emigration), ], digits = 3, row.names = FALSE)
  print(cr$criteria)
  saveRDS(list(results = res, summary = cr, elapsed = format(Sys.time() - started)),
          "data-raw/wright_gene_flow.rds", version = 2)
}
