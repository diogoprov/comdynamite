# Block L, item (v): selection gradients of Lande & Arnold (1983, Evolution 37: 1210-1226,
# doi:10.1111/j.1558-5646.1983.tb00236.x) from the realised fitness of individuals in
# simulate_individuals(), linked with item (iv) of block K (data-raw/selection_gradients.R).
#
# Why. In block K the offspring of the measured individuals were drawn by us from the niche of
# the model, so the recovery of beta tested the regression and not the engine. In the
# individual-based engine each individual lives or dies and leaves offspring in the simulation
# itself, and the snapshots record that realised fitness over the next time step (`survived`
# and `offspring` with selection on survival; `offspring` and `recruits` with selection on
# fecundity). Two questions: (a) does the linear gradient estimated from that realised fitness
# recover the gradient expected from the fitness function of the engine, and (b) does the
# analytic gradient of block K, computed from the mean and variance of the population alone,
# hold for populations of individuals?
#
# Design, fixed before running (2026-12-01). One species on a 6 x 6 grid (landscape_grid(side =
# 6, disp_scale = 0.5, torus = FALSE)) with an environment that rises by column from 20 to 80;
# optimum 50, sigma 20, r_max 5; infinitesimal genetics with genetic_var = 4 and env_var = 4
# (P = 8 at the start); dispersal 0.05. Founders at the optimum 50 everywhere, so that the
# populations at the edges start 30 units from their environment and then adapt.
# * Selection on survival: individual_control(microsites = 600, capacity = 400, birth = 2,
#   mortality = 0.1, microsite_sd = 2, snapshots = TRUE), 400 founders per site, records at
#   steps 10, 50, 100, 200 and 500. Fitness: survival over the next step (survived); expected
#   value s = (1 - 0.1) exp(-(z - e)^2 / (2 sigma^2)), with e the environment of the microsite.
# * Selection on fecundity: individual_control(selection = "fecundity", microsites = 400,
#   snapshots = TRUE), 400 founders per site, records at generations 1, 5, 10, 20 and 50.
#   Fitness: number of offspring; expected value r_max exp(-(E - z)^2 / (2 sigma^2)), with E
#   the environment of the site.
# 20 replicate simulations per mode. In each recorded population with at least n individuals,
# n individuals are drawn at random (n in 25, 50, 100 and 200).
#
# Estimates, as in block K: relative fitness w = fitness / mean fitness of the sample, trait
# standardised by the mean and standard deviation of the sample, beta from lm(w ~ z) and gamma
# as twice the coefficient of z^2 in lm(w ~ z + I(z^2)), with ordinary least-squares 95%
# intervals. Two targets per population, from all its individuals:
#   beta_c, conditional: the same regression with the expected fitness of each individual in
#     place of its realised fitness (the gradient of the fitness function of the engine, given
#     the phenotypes and microsites present);
#   beta_a, analytic (block K): sqrt(P) (E - m) / (sigma^2 + V + P), with m and P the mean
#     and variance of the phenotypes of the population and V = microsite_sd^2 with selection on
#     survival (0 on fecundity), the gradient of a normal phenotype under Gaussian selection
#     whose optimum varies independently of the phenotype.
#
# Hypotheses and criteria, fixed before running:
#   G1 (survival, recovery): for n >= 100, the mean error of beta against beta_c is within 10%
#      of the mean |beta_c|;
#   G2 (survival, coverage): for n >= 100, the 95% interval of beta covers beta_c in 90% to 98%
#      of the populations;
#   G3 (survival, analytic): over all recorded populations, the mean of beta_a - beta_c is
#      within 10% of the mean |beta_c|;
#   G4 (fecundity, recovery and coverage): G1 and G2 on fecundity;
#   G5 (fecundity, analytic): G3 on fecundity.
# For G1, G2 and G4 the smallest n that meets the criterion is reported as well. Gamma, the
# power to detect beta and the gradients by record step are reported, not tested. A failure
# is not rescued by changing the thresholds afterwards; any further analysis is labelled post
# hoc.
#
# Results (2026-12-01, 20 replicates per mode, 3600 recorded populations per mode, about 5 s).
# All five hypotheses were supported, each from n = 25.
#   Survival: mean |beta_c| 0.051 (0.041 among the populations with 200 individuals or more);
#     mean error -0.0013, -0.0006, -0.0002 and -0.0004 for n = 25, 50, 100 and 200 (G1);
#     coverage 0.91, 0.93, 0.93 and 0.93 (G2); power 8%, 13%, 17% and 25%. Analytic beta:
#     mean of beta_a - beta_c -0.00003, correlation 0.997 (G3).
#   Fecundity: mean |beta_c| 0.110; mean error within 0.0022 of zero; coverage 0.95 to 0.96
#     (G4); power 15%, 28%, 46% and 67%. Analytic beta: mean difference -0.000003, correlation
#     0.99997 (G5).
#   By record step, mean |beta_c| fell from 0.109 at step 10 to 0.009 at step 500 with
#   selection on survival, and from 0.123 at generation 1 to 0.088 at generation 50 with
#   selection on fecundity, as the populations at the edges adapted.
# Not tested, reported as planned: the coverage of gamma was 0.91 to 0.94 on survival and 0.95
# to 0.96 on fecundity, and gamma differed from zero in 7% to 14% and 5% to 6% of the samples.
# Post hoc: for populations with |beta_c| > 0.1, the power at n = 200 was 53% on survival and
# 91% on fecundity (84% in block K, item (iv)). The mean gamma_a was 12% more negative than
# gamma_c on survival (-0.0165 against -0.0147) and 5% on fecundity, which seems to come from
# the covariance between phenotype and microsite that survival builds among older adults,
# since the analytic formula assumes the two independent.
#
# Run from the root of the package: Rscript data-raw/ibm_selection_gradients.R. REPS and CORES
# change the run; the results go to data-raw/ibm_selection_gradients.rds only with REPS = 20.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
reps <- as.integer(Sys.getenv("REPS", "20"))
cores <- as.integer(Sys.getenv("CORES", max(1, parallel::detectCores() - 2)))
sizes <- c(25, 50, 100, 200)
sigma <- 20
r_max <- 5
microsite_sd <- 2
records <- list(survival = c(10, 50, 100, 200, 500), fecundity = c(1, 5, 10, 20, 50))

gradient_case <- function() {
  ls <- landscape_grid(side = 6, disp_scale = 0.5, torus = FALSE)
  ls$env <- rep(seq(20, 80, length.out = 6), each = 6)
  list(ls = ls, traits = data.frame(optimum = 50, sigma = sigma, r_max = r_max,
                                    row.names = "sp1"),
       initial = matrix(400, 36, 1, dimnames = list(NULL, "sp1")))
}

run_mode <- function(mode, seed) {
  cs <- gradient_case()
  ctl <- if (mode == "survival") {
    individual_control(microsites = 600, capacity = 400, birth = 2, mortality = 0.1,
                       microsite_sd = microsite_sd, snapshots = TRUE)
  } else {
    individual_control(selection = "fecundity", microsites = 400, snapshots = TRUE)
  }
  set.seed(seed)
  sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.05,
                              n_steps = max(records[[mode]]) + 1,
                              record_steps = records[[mode]],
                              evolution = evolution_control(genetic_var = 4, env_var = 4),
                              control = ctl)
  env_site <- stats::setNames(cs$ls$env, rownames(sim$abundance))
  do.call(rbind, lapply(names(sim$individuals), function(at) {
    snap <- sim$individuals[[at]]
    snap$E <- env_site[snap$site]
    if (mode == "survival") {
      snap$fit <- as.numeric(snap$survived)
      snap$expected <- 0.9 * exp(-(snap$phenotype - snap$microsite_env)^2 / (2 * sigma^2))
    } else {
      snap$fit <- snap$offspring
      snap$expected <- r_max * exp(-(snap$E - snap$phenotype)^2 / (2 * sigma^2))
    }
    snap$step <- as.integer(sub("step", "", at))
    snap
  }))
}

slope <- function(y, z) {
  w <- y / mean(y)
  zs <- (z - mean(z)) / stats::sd(z)
  f1 <- stats::lm(w ~ zs)
  f2 <- stats::lm(w ~ zs + I(zs^2))
  ci1 <- suppressWarnings(stats::confint(f1)["zs", ])
  ci2 <- suppressWarnings(stats::confint(f2)["I(zs^2)", ]) * 2
  c(beta = unname(stats::coef(f1)["zs"]), lo = ci1[[1]], hi = ci1[[2]],
    gamma = 2 * unname(stats::coef(f2)["I(zs^2)"]), glo = ci2[[1]], ghi = ci2[[2]])
}

analyse <- function(ind, mode, rep) {
  v <- if (mode == "survival") microsite_sd^2 else 0
  pops <- split(ind, list(ind$step, ind$site), drop = TRUE)
  do.call(rbind, lapply(pops, function(p) {
    if (nrow(p) < min(sizes) || stats::var(p$phenotype) == 0) return(NULL)
    m <- mean(p$phenotype)
    pv <- mean((p$phenotype - m)^2)
    beta_c <- slope(p$expected, p$phenotype)
    beta_a <- sqrt(pv) * (p$E[1] - m) / (sigma^2 + v + pv)
    gamma_a <- ((p$E[1] - m)^2 / (sigma^2 + v + pv)^2 - 1 / (sigma^2 + v + pv)) * pv
    do.call(rbind, lapply(sizes[sizes <= nrow(p)], function(n) {
      s <- p[sample.int(nrow(p), n), ]
      if (mean(s$fit) == 0) return(NULL)
      est <- slope(s$fit, s$phenotype)
      data.frame(mode = mode, rep = rep, step = p$step[1], site = p$site[1], N = nrow(p),
                 n = n, E = p$E[1], m = m, P = pv, beta_c = beta_c[["beta"]],
                 gamma_c = beta_c[["gamma"]], beta_a = beta_a, gamma_a = gamma_a,
                 t(est))
    }))
  }))
}

design <- expand.grid(mode = c("survival", "fecundity"), rep = seq_len(reps),
                      stringsAsFactors = FALSE)
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(design)), function(i) {
  d <- design[i, ]
  seed <- 7000 + 100 * match(d$mode, c("survival", "fecundity")) + d$rep
  ind <- run_mode(d$mode, seed)
  set.seed(seed + 50000)
  analyse(ind, d$mode, d$rep)
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop("runs failed: ", res[[which(bad)[1]]])
res <- do.call(rbind, res)
message("runs: ", format(Sys.time() - t0))

# criteria
crit <- function(d) {
  d$cover <- d$lo <= d$beta_c & d$beta_c <= d$hi
  by_n <- do.call(rbind, lapply(split(d, d$n), function(x) {
    data.frame(n = x$n[1], populations = nrow(x), mean_abs_beta_c = mean(abs(x$beta_c)),
               mean_error = mean(x$beta - x$beta_c), coverage = mean(x$cover),
               rmse = sqrt(mean((x$beta - x$beta_c)^2)),
               power = mean(x$lo > 0 | x$hi < 0))
  }))
  by_n$recovery <- abs(by_n$mean_error) <= 0.1 * by_n$mean_abs_beta_c
  by_n$covered <- by_n$coverage >= 0.90 & by_n$coverage <= 0.98
  full <- d[!duplicated(d[c("rep", "step", "site")]), ]
  list(by_n = by_n,
       analytic = c(mean_diff = mean(full$beta_a - full$beta_c),
                    mean_abs_beta_c = mean(abs(full$beta_c)),
                    cor = stats::cor(full$beta_a, full$beta_c)),
       full = full)
}
cs <- crit(res[res$mode == "survival", ])
cf <- crit(res[res$mode == "fecundity", ])
big <- function(cr, col) all(cr$by_n[cr$by_n$n >= 100, col])
smallest <- function(cr, col) {
  ok <- vapply(seq_len(nrow(cr$by_n)), function(i) all(cr$by_n[i:nrow(cr$by_n), col]),
               logical(1))
  if (any(ok)) cr$by_n$n[which(ok)[1]] else NA
}
ana_ok <- function(cr) abs(cr$analytic[["mean_diff"]]) <= 0.1 * cr$analytic[["mean_abs_beta_c"]]
hyp <- data.frame(
  hypothesis = paste0("G", 1:5),
  supported = c(big(cs, "recovery"), big(cs, "covered"), ana_ok(cs),
                big(cf, "recovery") && big(cf, "covered"), ana_ok(cf)),
  smallest_n = c(smallest(cs, "recovery"), smallest(cs, "covered"), NA,
                 max(smallest(cf, "recovery"), smallest(cf, "covered")), NA))
print(cs$by_n)
print(cs$analytic)
print(cf$by_n)
print(cf$analytic)
print(hyp)
out <- list(results = res, survival = cs[c("by_n", "analytic")],
            fecundity = cf[c("by_n", "analytic")], hypotheses = hyp)
saveRDS(out, if (reps == 20) "data-raw/ibm_selection_gradients.rds" else
  file.path(tempdir(), "ibm_selection_gradients.rds"))
