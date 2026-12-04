# Convergence of the erosion of G with the number of loci in simulate_individuals(), after V6
# of data-raw/validation_individuals_mv.R. With loci, G = 2 sum_l p_l (1 - p_l) e_l e_l'
# erodes under drift; the infinitesimal model of the package keeps G constant, and the
# infinitesimal model with inbreeding (Barton, Etheridge & Veber 2017, Theor. Popul. Biol.
# 118: 50-73, doi:10.1016/j.tpb.2017.06.001) is its limit with infinitely many loci. This
# script asks whether the erosion depends on the number of loci when G_0 is held fixed, to
# justify a choice of loci for studies with small populations. All data are simulated.
#
# Design and criteria, fixed and committed before running (2026-12-03).
#   Two traits, one species, no selection (sigma = Inf on both axes), selection on fecundity
#   (generations that do not overlap), sexual inheritance, isolated demes (dispersal 0),
#   founders from allele frequency 0.5, no mutation, t = 50 generations.
#   Loci: L = 20, 100 and 500. Effects as in V6, the pattern of 0.5 on trait 1 and
#   (0.5, 0.5, -0.5, 0) on trait 2 repeated over the loci, times sqrt(20 / L), so that
#   G_0 = [2.5, 0.625; 0.625, 1.875] for every L.
#   N = 10 (4000 demes: 8 runs of 500) and N = 25 (2000 demes: 4 runs of 500); run i of
#   L and N has the seed 8000 + 100 * (index of L) + 10 * (index of N) + i.
#   G_t is the genic matrix 2 sum_l p_l (1 - p_l) e_l e_l' from the allele frequencies of each
#   deme at generation 50, averaged over demes, as in V6.
#   Expected: tr(G_t) / tr(G_0) = (1 - 1 / (2N))^(t + 1), the t generations plus the draw of
#   the founders (the comparison reported without a criterion in V6).
#   C1: for every L and N, tr(G_t) / tr(G_0) is within 5% of the expectation.
#   C2 (convergence): for every N, the ratios with L = 20 and L = 100 are within 5% of the
#       ratio with L = 500.
#   C3: for every L and N, |G_t,ij / tr(G_t) - G_0,ij / tr(G_0)| <= 0.1.
#   Reported without a criterion: the mean over demes of the realised covariance matrix of
#   breeding values within demes (`genetic_covariance`, which includes linkage
#   disequilibrium), relative to G_t.
#   Before the criteria were committed, the code of one case was run once with 4 demes and 3
#   generations to check that it runs (values not inspected).
#   Everything is reported, failures included; an analysis added after seeing the results is
#   marked post hoc.
#
# Result (2026-12-03, single run, 38 seconds on 8 cores). No criterion or code was changed
# after the criteria were committed. All three criteria passed.
#   N = 10, expected 0.0731: L = 20 0.0728 (-0.4%), L = 100 0.0732 (+0.2%), L = 500 0.0732
#   (+0.1%). N = 25, expected 0.3569: L = 20 0.3567 (-0.1%), L = 100 0.3554 (-0.4%),
#   L = 500 0.3572 (+0.1%).
#   C2: the ratios with 20 and 100 loci differed from those with 500 by at most 0.5%.
#   C3: the largest deviation of the shape of G was 0.002.
#   Without a criterion: the realised covariance within demes exceeded the genic matrix by
#   5.4% to 6.2% (N = 10) and 1.7% to 2.7% (N = 25), with no trend in L; not explained here.
#   Reading: with G_0 fixed, the erosion of G does not depend on the number of loci between
#   20 and 500, and follows (1 - 1 / (2N))^(t + 1); 20 loci suffice for this purpose.
#
# Run from the root of the package: Rscript data-raw/validation_individuals_loci.R
# The results are saved in data-raw/validation_individuals_loci.rds.

library(parallel)

# Settings ----
n_cores <- 8
out_file <- "data-raw/validation_individuals_loci.rds"
loci_n <- c(20, 100, 500)
deme_n <- c(10, 25)
runs <- c(8, 4)        # runs of 500 demes for N = 10 and N = 25
demes <- 500
t <- 50

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
trace <- function(m) sum(diag(m))
one_species <- function(sigma = Inf, r_max = 1) {
  data.frame(optimum = 0, sigma = sigma, r_max = r_max, row.names = "sp1")
}

# effects of L loci on two traits, with G_0 the same for every L
effects <- function(L) {
  cbind(rep(0.5, L), rep(c(0.5, 0.5, -0.5, 0), L / 4)) * sqrt(20 / L)
}

# one combination of L and N: mean over demes of p (1 - p) per locus and of the realised
# covariance within demes, over all runs
one_case <- function(il, inn) {
  L <- loci_n[il]
  n <- deme_n[inn]
  effect <- effects(L)
  loci <- list(n = L, effect = effect, mutation = 0, frequency = 0.5)
  niche <- list(axis1 = one_species(r_max = 4), axis2 = one_species())
  out <- mclapply(seq_len(runs[inn]), function(i) {
    set.seed(8000 + 100 * il + 10 * inn + i)
    sim <- simulate_individuals(
      landscape_implicit(demes), niche, matrix(n, demes, 1, dimnames = list(NULL, "sp1")),
      dispersal = 0, n_steps = t, env = matrix(0, demes, 2),
      evolution = evolution_control(loci = loci),
      control = individual_control(selection = "fecundity", microsites = n))
    p <- sim$evolution$allele_frequency[, 1, ]
    list(het = colMeans(p * (1 - p)),
         cov = apply(sim$evolution$genetic_covariance[, 1, , , drop = FALSE], c(3, 4), mean),
         abundance = range(sim$abundance))
  }, mc.cores = n_cores)
  failed <- vapply(out, inherits, logical(1), what = "try-error")
  if (any(failed)) stop("a run failed: ", out[[which(failed)[1]]])
  pq <- rowMeans(vapply(out, function(o) o$het, numeric(L)))
  G0 <- 2 * crossprod(effect * sqrt(0.25))
  Gt <- 2 * crossprod(effect * sqrt(pq))
  realised <- Reduce(`+`, lapply(out, function(o) o$cov)) / length(out)
  ratio <- trace(Gt) / trace(G0)
  expected <- (1 - 1 / (2 * n))^(t + 1)
  shape <- max(abs(Gt / trace(Gt) - G0 / trace(G0)))
  data.frame(loci = L, n = n, demes = demes * runs[inn], ratio = ratio, expected = expected,
             relative = ratio / expected - 1, shape = shape,
             realised_over_genic = trace(realised) / trace(Gt),
             abundance_min = min(vapply(out, function(o) o$abundance[1], numeric(1))),
             pass_c1 = abs(ratio / expected - 1) <= 0.05, pass_c3 = shape <= 0.1)
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()
  cases <- expand.grid(il = seq_along(loci_n), inn = seq_along(deme_n))
  res <- do.call(rbind, lapply(seq_len(nrow(cases)), function(k) {
    stamp("L = ", loci_n[cases$il[k]], ", N = ", deme_n[cases$inn[k]])
    one_case(cases$il[k], cases$inn[k])
  }))
  res$vs_500 <- res$ratio / vapply(res$n, function(n) res$ratio[res$loci == 500 & res$n == n],
                                   numeric(1)) - 1
  res$pass_c2 <- res$loci == 500 | abs(res$vs_500) <= 0.05
  pass <- c(C1 = all(res$pass_c1), C2 = all(res$pass_c2), C3 = all(res$pass_c3))
  print(res, digits = 4)
  print(pass)
  saveRDS(list(results = res, pass = pass,
               elapsed_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
          out_file, version = 2)
  stamp("done")
}
