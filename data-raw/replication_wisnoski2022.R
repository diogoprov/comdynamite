# Replication of the dispersal-diversity relationships with seed banks of Wisnoski & Shoemaker
# (2022, Ecology Letters 25: 740-753, doi:10.1111/ele.13944), Figure 2 (equal intra- and
# interspecific competition), with dormancy_control(). Their model is that of Thompson et al.
# (2020) with a local seed bank: each step, individuals germinate with probability g, those that
# do not survive in the bank with probability s, and only the germinated grow and disperse. The
# setup follows their article and code (metacom-seedbank, GPL-3, read only): 100 patches at
# random on a 100 x 100 plane, 40 species with optima at random on [0, 1], niche breadth 0.5,
# r_max 5, competition 1 x 0.05 for every pair, exponential dispersal kernel, the environment of
# Thompson et al. (env_space_time(), as in validation_thompson.R), one individual of every
# species in every patch at the start and Poisson seeds (mean 0.5) every 10 steps to step 100,
# 3000 steps, and richness at the last step: alpha is the mean number of species per patch,
# gamma the number in the metacommunity and beta = gamma / alpha. Their seeds also went to the
# bank; ours go to the active populations. Reduced grid: g in {0.1, 0.5, 1}, s in {0.5, 0.99},
# 12 dispersal rates from 1e-5 to 1, 5 replicate landscapes.
#
# Criteria fixed before running (from the text and caption of their Figure 2):
#   W1 g = 1 gives the same results as no bank for the same seed (tests/testthat);
#   W2 without a bank (g = 1), mean alpha peaks at an intermediate dispersal rate (not the
#      lowest or highest), and beta and gamma decline with dispersal (Spearman rho < 0);
#   W3 with s = 0.99 and g = 0.1, over the rates d > 1e-2, mean alpha is at least 2 times and
#      gamma at least 3 times that without a bank (about 4 and 10 times in the article);
#   W4 with s = 0.99 and d < 1e-4, gamma is lower with g = 0.1 than without a bank;
#   W5 with s = 0.5 and g = 0.1, no species persists at d < 1e-3, and some do at higher rates.
#
# Round 2 (criteria W4' and W5' fixed and committed on 2026-12-20, before the run, criterion E4
# of dormancy_control()). Reasons: round 1 found the sign of W4 only at the lowest rate (d =
# 1e-5: gamma 29.2 with a bank and 34.2 without), seen after the run, so W4' is tested on new
# landscapes; the threshold of "low dispersal" in the article is an inline equation we could not
# read, and the article calls the effect slight (a "slightly negative effect" on beta). W5 could
# not pass in our model or in theirs: with g = 0.1 and s = 0.5 the largest per-capita change is
# g r_max + (1 - g) s = 0.95 (0.905 with their s (1 - g)), below 1. Reading their code
# (metacom-seedbank, read only) showed three differences from round 1: optima evenly spaced on
# [0, 1], initial abundances Poisson(0.5) + 1, and the seeds of the first 100 steps going to the
# bank as well; round 2 takes the first two, and the third is not possible in our engine (seeds
# go to the active individuals). Design: 10 new landscapes (seed 20261220), 20 dispersal rates
# from 1e-5 to 1, g in {0.1, 0.2, 0.3, 0.5, 1}, s in {0.5, 0.99}, both conventions of survival
# (s as in their eqn 4, the package's; s (1 - g) as in their code). Criteria use the article's
# convention; the code's is reported.
#   W4' with s = 0.99 and g = 0.1, paired by landscape: the mean of gamma with a bank minus gamma
#       without one is < 0 at d = 1e-5 and > 0 over the rates d >= 1e-2.
#   W5' (a) with s = 0.5, at the lowest g in {0.1, 0.2, 0.3, 0.5} at which mean gamma is > 0 at
#       d = 1, gamma is 0 in all 10 landscapes at d = 1e-5 (a minimum dispersal for any species
#       to persist, their Figure S1); (b) with g = 0.1 and s = 0.5, gamma is 0 at every rate in
#       every landscape, under both conventions.
# Failures are reported as failures.
#
# Run from the root of the package: Rscript data-raw/replication_wisnoski2022.R [n_rep]
# Round 2: Rscript data-raw/replication_wisnoski2022.R round2
library(comdynamite)
options(comdynamite.cite = FALSE)
args <- commandArgs(trailingOnly = TRUE)
round2 <- identical(args[1], "round2")
n_rep <- if (length(args) && !round2) as.integer(args[1]) else 5
RNGkind("L'Ecuyer-CMRG")
set.seed(2022)
n_sites <- 100
n_species <- 40
n_steps <- 3000
seeds <- seq(10, 100, 10)
dispersal_rates <- 10^seq(-5, 0, length.out = 12)
design <- rbind(data.frame(g = 1, s = 1),
                expand.grid(g = c(0.1, 0.5), s = c(0.5, 0.99)))

richness <- function(n) {
  pa <- n > 0
  gamma <- sum(colSums(pa) > 0)
  alpha <- mean(rowSums(pa))
  c(alpha = alpha, beta = if (alpha > 0) gamma / alpha else NA, gamma = gamma)
}

one_landscape <- function(replicate) {
  xy <- matrix(runif(2 * n_sites, 1, 100), n_sites)
  kernel <- exp(-0.1 * as.matrix(stats::dist(xy)))
  diag(kernel) <- 0
  kernel <- kernel / rowSums(kernel)
  env <- env_space_time(xy, n_steps = n_steps, burn_in = 200)
  traits <- data.frame(optimum = runif(n_species), sigma = sqrt(2) * 0.5, r_max = 5)
  alpha <- matrix(0.05, n_species, n_species)
  sp <- paste0("sp", seq_len(n_species))
  start <- matrix(1L, n_sites, n_species, dimnames = list(NULL, sp))
  grid <- merge(design, data.frame(d = dispersal_rates))
  out <- t(vapply(seq_len(nrow(grid)), function(i) {
    bank <- if (grid$g[i] < 1) dormancy_control(grid$g[i], grid$s[i])
    sim <- mc_dynamics(function(step) growth_rates(env[, step], traits), alpha, grid$d[i],
                       n_steps = n_steps, seed_steps = seeds, disp_matrix = kernel,
                       initial = start, species = sp, dormancy = bank)
    richness(sim$abundance)
  }, numeric(3)))
  cbind(replicate = replicate, grid, out)
}

w_criteria <- function(res) {
  m <- stats::aggregate(cbind(alpha, beta, gamma) ~ g + s + d, res, mean,
                        na.action = stats::na.pass)
  none <- m[m$g == 1, ]
  none <- none[order(none$d), ]
  pick <- function(g, s) {
    x <- m[m$g == g & !is.na(m$s) & m$s == s, ]
    x[order(x$d), ]
  }
  b <- pick(0.1, 0.99)
  hi <- none$d > 1e-2
  lo <- none$d < 1e-4
  low5 <- pick(0.1, 0.5)
  peak <- which.max(none$alpha)
  c(W2 = peak > 1 && peak < nrow(none) &&
      stats::cor(log(none$d), none$beta, method = "spearman", use = "complete.obs") < 0 &&
      stats::cor(log(none$d), none$gamma, method = "spearman") < 0,
    W3 = mean(b$alpha[hi]) >= 2 * mean(none$alpha[hi]) &&
      mean(b$gamma[hi]) >= 3 * mean(none$gamma[hi]),
    W4 = mean(b$gamma[lo]) < mean(none$gamma[lo]),
    W5 = all(low5$gamma[low5$d < 1e-3] == 0) && any(low5$gamma[low5$d >= 1e-3] > 0))
}

# Post hoc checks, run after W4 and W5 failed. (a) With s = 0.5 and g = 0.1, a population
# cannot grow even at its optimum without competitors (g r_max + (1 - g) s = 0.95 < 1), so W5 as
# written could not pass; the threshold of the article is checked at g = 0.2 and 0.3. (b) Their
# code draws the survival of the non-germinated with probability s (1 - g), not s as in their
# eqn 4, and adds the seeds of the first 100 steps to the bank as well; W3 and W4 are checked
# with that survival (s = 0.99 (1 - 0.1) = 0.891 for g = 0.1).
post_hoc <- function(n_rep = 5) {
  design <<- data.frame(g = c(1, 0.2, 0.3, 0.1), s = c(1, 0.5, 0.5, 0.99 * 0.9))
  res <- do.call(rbind, parallel::mclapply(seq_len(n_rep), one_landscape,
                                           mc.cores = max(1, parallel::detectCores() - 2)))
  m <- stats::aggregate(cbind(alpha, beta, gamma) ~ g + s + d, res, mean,
                        na.action = stats::na.pass)
  none <- m[m$g == 1, ]
  b <- m[m$g == 0.1, ]
  hi <- none$d > 1e-2
  lo <- none$d < 1e-4
  thr <- function(g) {
    x <- m[m$g == g, ]
    x <- x[order(x$d), ]
    min(c(x$d[x$gamma > 0], Inf))
  }
  list(means = m,
       checks = c(W3_code = mean(b$alpha[hi]) >= 2 * mean(none$alpha[hi]) &&
                    mean(b$gamma[hi]) >= 3 * mean(none$gamma[hi]),
                  W4_code = mean(b$gamma[lo]) < mean(none$gamma[lo])),
       lowest_persisting_d = c(g0.2 = thr(0.2), g0.3 = thr(0.3)))
}

# Round 2: the design and criteria W4' and W5' of the header.
round2_landscape <- function(replicate) {
  xy <- matrix(runif(2 * n_sites, 1, 100), n_sites)
  kernel <- exp(-0.1 * as.matrix(stats::dist(xy)))
  diag(kernel) <- 0
  kernel <- kernel / rowSums(kernel)
  env <- env_space_time(xy, n_steps = n_steps, burn_in = 200)
  # optima evenly spaced, as in their code
  traits <- data.frame(optimum = seq(0, 1, length.out = n_species), sigma = sqrt(2) * 0.5,
                       r_max = 5)
  alpha <- matrix(0.05, n_species, n_species)
  sp <- paste0("sp", seq_len(n_species))
  # initial abundances Poisson(0.5) + 1, as in their code
  start <- matrix(stats::rpois(n_sites * n_species, 0.5) + 1L, n_sites, n_species,
                  dimnames = list(NULL, sp))
  banks <- expand.grid(g = c(0.1, 0.2, 0.3, 0.5), s = c(0.5, 0.99),
                       convention = c("article", "code"), stringsAsFactors = FALSE)
  design2 <- rbind(data.frame(g = 1, s = 1, convention = "none"), banks)
  grid <- merge(design2, data.frame(d = 10^seq(-5, 0, length.out = 20)))
  out <- t(vapply(seq_len(nrow(grid)), function(i) {
    g <- grid$g[i]
    s_eff <- if (grid$convention[i] == "code") grid$s[i] * (1 - g) else grid$s[i]
    bank <- if (g < 1) dormancy_control(g, s_eff)
    sim <- mc_dynamics(function(step) growth_rates(env[, step], traits), alpha, grid$d[i],
                       n_steps = n_steps, seed_steps = seeds, disp_matrix = kernel,
                       initial = start, species = sp, dormancy = bank)
    richness(sim$abundance)
  }, numeric(3)))
  cbind(replicate = replicate, grid, out)
}

round2_criteria <- function(res) {
  d_all <- sort(unique(res$d))
  none <- res[res$convention == "none", ]
  paired_diff <- function(conv) {
    b <- res[res$convention == conv & res$g == 0.1 & res$s == 0.99, ]
    m <- merge(b[, c("replicate", "d", "gamma")], none[, c("replicate", "d", "gamma")],
               by = c("replicate", "d"), suffixes = c("_bank", "_none"))
    m$diff <- m$gamma_bank - m$gamma_none
    stats::aggregate(diff ~ d, m, mean)
  }
  w4 <- function(conv) {
    x <- paired_diff(conv)
    c(low = x$diff[x$d == min(d_all)], high = mean(x$diff[x$d >= 1e-2]))
  }
  w5a <- function(conv) {
    x <- res[res$convention == conv & res$s == 0.5, ]
    at_top <- stats::aggregate(gamma ~ g, x[x$d == max(d_all), ], mean)
    g_min <- min(c(at_top$g[at_top$gamma > 0], Inf))
    low <- x$gamma[x$g == g_min & x$d == min(d_all)]
    list(g_min = g_min, gamma_low = low,
         pass = is.finite(g_min) && length(low) > 0 && all(low == 0))
  }
  w5b <- function(conv) {
    all(res$gamma[res$convention == conv & res$g == 0.1 & res$s == 0.5] == 0)
  }
  w4a <- w4("article")
  w4c <- w4("code")
  a5 <- w5a("article")
  c5 <- w5a("code")
  list(w4_article = w4a, w4_code = w4c,
       w4_diff_article = paired_diff("article"), w4_diff_code = paired_diff("code"),
       w5a_article = a5, w5a_code = c5,
       w5b = c(article = w5b("article"), code = w5b("code")),
       pass = c(W4p = unname(w4a["low"] < 0 && w4a["high"] > 0),
                W4p_code = unname(w4c["low"] < 0 && w4c["high"] > 0),
                W5pa = a5$pass, W5pa_code = c5$pass,
                W5pb = w5b("article") && w5b("code")))
}

if (sys.nframe() == 0 && !exists("pilot") && round2) {
  stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
  message("\u23f1\ufe0f ", stamp(), " round 2 start")
  set.seed(20261220)
  res2 <- do.call(rbind, parallel::mclapply(seq_len(10), round2_landscape,
                                            mc.cores = max(1, parallel::detectCores() - 2)))
  message("\u23f1\ufe0f ", stamp(), " round 2 done")
  m2 <- stats::aggregate(cbind(alpha, beta, gamma) ~ convention + g + s + d, res2, mean,
                         na.action = stats::na.pass)
  print(m2[order(m2$convention, m2$s, m2$g, m2$d), ], digits = 3)
  cr <- round2_criteria(res2)
  print(cr[names(cr) != "pass"], digits = 3)
  print(cr$pass)
  saveRDS(list(results = res2, criteria = cr),
          "data-raw/replication_wisnoski2022_round2.rds", version = 2)
}

if (sys.nframe() == 0 && !exists("pilot") && !round2) {
  res <- do.call(rbind, parallel::mclapply(seq_len(n_rep), one_landscape,
                                           mc.cores = max(1, parallel::detectCores() - 2)))
  m <- stats::aggregate(cbind(alpha, beta, gamma) ~ g + s + d, res, mean,
                        na.action = stats::na.pass)
  print(m[order(m$g, m$s, m$d), ], digits = 3)
  print(w_criteria(res))
  ph <- post_hoc(n_rep)
  print(ph$means[order(ph$means$g, ph$means$d), ], digits = 3)
  print(ph$checks)
  print(ph$lowest_persisting_d)
  saveRDS(list(results = res, criteria = w_criteria(res), post_hoc = ph),
          "data-raw/replication_wisnoski2022.rds", version = 2)
}

# RUN LOG 2026-12-19 23:25 America/Campo_Grande (round 2, 10 landscapes, 10 min on 16 cores):
# W4' passed (article convention: -3.9 species at 1e-5, +20.5 at d >= 1e-2; code convention:
# 0.0 and +7.3, failed); W5'(a) failed with the article convention (g = 0.2, gamma 0 in 1 of
# 10 landscapes at 1e-5, mean 2.6) and passed with the code convention (0 in 10 of 10); W5'(b)
# passed with both. E4 counted as met by the user on 2026-12-20, with the failure of W5'(a)
# explained by the survival convention.
