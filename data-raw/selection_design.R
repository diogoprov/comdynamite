# Field design for selection gradients along an environmental gradient, a follow-up of item (iv)
# of block K (data-raw/selection_gradients.R). With a fixed budget of individuals whose fitness
# is measured, is it better to sample many populations with few individuals or few populations
# with many, when the question is how the linear selection gradient beta changes along a
# gradient (for example, of urbanisation)?
#
# Design, fixed before running (2026-11-29). One species on a 10 x 10 grid (dispersal 0.01,
# niche breadth 15, r_max 4, intraspecific competition 0.001, G = 4, V_E = 1, so P = 5). Each
# site has a position g from 0 to 1 along the gradient (its column) and its environment warms
# from 50 at a rate of 0.15 g + e per step, with e ~ N(0, 0.03) drawn per site and truncated at
# 0, for 200 steps, so populations lag more where g is high and also differ for reasons
# unrelated to g. 20 replicate simulations. The estimand is the slope b of the true beta (as in
# selection_gradients.R, from the lag of each population) on g over the 100 populations of a
# simulation. A budget of 2000 individuals is split into m populations of n individuals:
# (m, n) = (80, 25), (40, 50), (20, 100), (10, 200) and (5, 400). In each of 25 samplings per
# simulation and design, m sites are drawn at random, n individuals per site come from
# sample_individuals(source = "evolution"), each leaves Poisson offspring under the niche of the
# model, beta is estimated per population as in selection_gradients.R, and b by the ordinary
# least-squares slope of the estimated beta on g (a two-stage estimate), with its 95% interval.
#
# Criteria fixed before running:
#   D1 for every design, the mean error of the estimated b is within 10% of the mean b;
#   D2 the power (share of samplings in which the interval of b excludes 0) falls
#      monotonically from (80, 25) to (5, 400);
#   D3 for every design, the interval of b covers the true b in 90% to 98% of the samplings.
#
# Result (2026-11-29, 500 samplings per design, b about 0.13): D1, D2 and D3 passed. The power
# to detect b fell from 93% with 80 populations of 25 individuals to 86%, 82%, 60% and 32% with
# 40 x 50, 20 x 100, 10 x 200 and 5 x 400; the root mean square error rose from 0.039 to 0.084;
# the mean error stayed below 0.006 and the coverage between 0.950 and 0.958. The cost of a
# population was taken as that of 25 individuals of it or less, as nothing else enters the
# budget; a fixed cost per population, usual in the field, would move the best design towards
# fewer populations.
#
# Run from the root of the package: Rscript data-raw/selection_design.R. REPS, CORES and
# OUTPUT change the run.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
reps <- as.integer(Sys.getenv("REPS", "20"))
samplings <- as.integer(Sys.getenv("SAMPLINGS", "25"))
cores <- as.integer(Sys.getenv("CORES", "12"))
output <- Sys.getenv("OUTPUT", "data-raw/selection_design.rds")
designs <- data.frame(m = c(80, 40, 20, 10, 5), n = c(25, 50, 100, 200, 400))
sigma <- 15
r_max <- 4
p_var <- 5
n_steps <- 200

one_sim <- function(rep) {
  set.seed(4000 + rep)
  ls <- landscape_grid(10)
  g <- (ls$coords[, 1] - min(ls$coords[, 1])) / diff(range(ls$coords[, 1]))
  rate <- pmax(0.15 * g + stats::rnorm(length(g), 0, 0.03), 0)
  traits <- data.frame(optimum = 50, sigma = sigma, r_max = r_max, row.names = "sp1")
  alpha <- matrix(0.001, 1, 1, dimnames = list("sp1", "sp1"))
  env_time <- 50 + outer(rate, seq_len(n_steps))
  sim <- simulate_metacommunity(ls, traits, alpha, dispersal = 0.01, n_steps = n_steps,
                                env_time = env_time, record_steps = n_steps,
                                evolution = evolution_control(4, env_var = 1))
  list(sim = sim, g = g)
}

beta_hat <- function(ind) {
  z <- (ind$trait - mean(ind$trait)) / stats::sd(ind$trait)
  off <- stats::rpois(length(z), r_max * exp(-(ind$env - ind$trait)^2 / (2 * sigma^2)))
  if (sum(off) == 0) return(NA_real_)
  unname(stats::coef(stats::lm(I(off / mean(off)) ~ z))[2])
}

one_rep <- function(rep) {
  s <- one_sim(rep)
  ev <- s$sim$evolution
  sites <- rownames(s$sim$history)
  true_beta <- (ev$environment - ev$phenotype[, 1]) / (sigma^2 + p_var) * sqrt(p_var)
  b <- unname(stats::coef(stats::lm(true_beta ~ s$g))[2])
  do.call(rbind, lapply(seq_len(nrow(designs)), function(k) {
    m <- designs$m[k]
    n <- designs$n[k]
    set.seed(5000 + 100 * rep + k)
    available <- unique(sample_individuals(s$sim, n = n, min_n = n, source = "evolution")$site)
    do.call(rbind, lapply(seq_len(samplings), function(j) {
      pick <- sample(available, m)
      ind <- sample_individuals(s$sim, n = n, min_n = n, source = "evolution")
      bh <- vapply(pick, function(st) beta_hat(ind[ind$site == st, ]), numeric(1))
      gg <- s$g[match(pick, sites)]
      fit <- stats::lm(bh ~ gg)
      ci <- stats::confint(fit)["gg", ]
      data.frame(rep = rep, sampling = j, m = m, n = n, b = b,
                 b_hat = unname(stats::coef(fit)["gg"]), lower = ci[1], upper = ci[2],
                 row.names = NULL)
    }))
  }))
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  runs <- parallel::mclapply(seq_len(reps), one_rep, mc.cores = cores)
  failed <- vapply(runs, inherits, logical(1), "try-error")
  if (any(failed)) stop(runs[[which(failed)[1]]])
  est <- do.call(rbind, runs)
  by_design <- do.call(rbind, lapply(split(est, est$m), function(d) {
    data.frame(m = d$m[1], n = d$n[1], samplings = nrow(d), mean_b = mean(d$b),
               bias = mean(d$b_hat - d$b), rmse = sqrt(mean((d$b_hat - d$b)^2)),
               power = mean(d$lower > 0 | d$upper < 0),
               coverage = mean(d$lower <= d$b & d$b <= d$upper))
  }))
  by_design <- by_design[order(-by_design$m), ]
  criteria <- c(D1 = all(abs(by_design$bias) <= 0.1 * by_design$mean_b),
                D2 = all(diff(by_design$power) < 0),
                D3 = all(by_design$coverage >= 0.9 & by_design$coverage <= 0.98))
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  saveRDS(list(estimates = est, by_design = by_design, criteria = criteria, minutes = minutes,
               settings = list(reps = reps, samplings = samplings, designs = designs),
               date = Sys.Date()), output, compress = "xz")
  print(by_design, digits = 3, row.names = FALSE)
  print(criteria)
  cat(round(minutes, 1), "min\n")
}
