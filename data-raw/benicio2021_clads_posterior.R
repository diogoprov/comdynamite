# 🎲 Posterior uncertainty of the ClaDS2 rates in the DAMOCLES case study
# (dev/plano-artigo-damocles.md, "ClaDS2: taxas e ocupação"). S3 recommends testing a covariate
# that comes from ClaDS2 with the likelihood integrated over the posterior, because the summary
# (MAP or mean) loses power; data-raw/benicio2021_clads_tests.R uses the MAP.
#
# Design
# 1. N_DRAWS draws from the second half of the three chains, carried to the inland pool (59
#    species) exactly as the MAP (data-raw/benicio2021_clads.R, then prune() of S8b).
#    Reliability: Spearman between pairs of draws over the edges of the pool; sd of the log rate
#    within an edge (posterior) and between edges.
# 2. Statistic: LR of L(theta) = mean over draws of L(theta | draw) against constant rates, with
#    the rate on gamma or on mu. The chi-square reference is liberal under overdispersed
#    occupancy (S8) and here also because the mean is dominated by the draws that fit best, so
#    the null is the phylogenetic parametric bootstrap of S8b, refitting the integrated
#    likelihood with the same draws on each resample (B resamples, seeds of S8b).
# 3. The optimiser of damocles_samples(integrate = TRUE) takes ~4 min per fit with 99 draws. Here
#    each fit starts from the constant rates with slope -0.7 and +0.7, one Nelder-Mead pass each.
#    The data and the resamples go through the same optimiser. CHECK=1 compares it with the
#    complete one on the data and on two resamples and stops.
#
# Inputs: as data-raw/benicio2021_clads_tests.R, and DATA_DIR/benicio2021_clads.Rdata.
# Output: data-raw/benicio2021_clads_posterior.rds, written atomically.
# Run: DATA_DIR=... ATLANTIC_DIR=... nice -n 10 Rscript data-raw/benicio2021_clads_posterior.R

# ⚙️ Settings and 📁 paths ----
# ====
Sys.setenv(JOBS = Sys.getenv("JOBS", tempfile("clads_jobs"))) # S8b creates it; not used here
s8b <- readLines("data-raw/s8b_nulls.R")
eval(parse(text = s8b[seq_len(grep("^# 4️⃣ Validation", s8b) - 1)], encoding = "UTF-8"))
n_draws <- as.integer(Sys.getenv("N_DRAWS", "99")) # a third from each chain
b_boot <- as.integer(Sys.getenv("B", "199"))
check <- Sys.getenv("CHECK", "0") == "1"
out_file <- Sys.getenv("OUT", "data-raw/benicio2021_clads_posterior.rds")
rates <- c("gamma", "mu")

# 1️⃣ Posterior draws on the inland pool ----
# ====
clads_rate <- readRDS(file.path(data_dir, "benicio2021_clads.rds"))$map_rates$regional
mapping <- new.env()
code <- readLines("data-raw/benicio2021_clads.R")
eval(parse(text = code[seq_len(grep("^result <- ", code) - 1)], encoding = "UTF-8"), mapping)
clads_map <- mapping$rates
mapping$rates <- seq_along(clads_map) # maps the index of the ClaDS edge instead of its rate
source_edge <- mapping$map_rates(regional_tree)
stopifnot(isTRUE(all.equal(clads_map[source_edge], clads_rate)))
# Each chain is a list of traces: sigma, alpha, epsilon, lambda0, then the rate of each edge.
kept <- round(seq(502, 1001, length.out = n_draws / 3))
draws <- do.call(rbind, lapply(mapping$CladsOutput$chains, function(chain)
  vapply(4 + source_edge, function(k) chain[[k]][kept], numeric(length(kept)))))
stopifnot(all(draws > 0),
          stats::cor(colMeans(log(draws)), log(clads_rate)) > 0.9) # right offset in the chain
edge_x <- lapply(seq_len(nrow(draws)), function(i) draws[i, ])
draw_x <- prune(regional_tree, pool)$x
rm(mapping)
log_draws <- log(do.call(cbind, draw_x))
between <- stats::cor(log_draws, method = "spearman")
reliability <- c(cor_draws = stats::median(between[lower.tri(between)]),
                 sd_within = sqrt(mean(apply(log_draws, 1, stats::var))),
                 sd_between = stats::sd(rowMeans(log_draws)))
print(reliability, digits = 3)

# 2️⃣ Integrated likelihood ----
# ====
post <- damocles_postorder(tree)
designs <- lapply(stats::setNames(rates, rates), function(v)
  lapply(draw_x, function(x) damocles_design(tree, NULL, x, v, 0)))
integrated_lr <- function(comm, v) {
  presence <- damocles_presence(comm, tree)
  constant <- suppressWarnings(damocles_fit(comm, tree, shared = TRUE))
  objectives <- lapply(designs[[v]], function(d)
    damocles_objective(presence, tree, post, "both", d))
  each <- function(par) -vapply(objectives, function(o) o(par), numeric(1))
  fits <- lapply(c(-0.7, 0.7), function(slope)
    stats::optim(c(log(constant$gamma[1]), log(constant$mu[1]), slope),
                 function(par) -log_mean_exp(each(par)),
                 control = list(reltol = 1e-7, maxit = 1000)))
  best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  ll <- each(best$par)
  weight <- exp(ll - max(ll))
  c(lr = max(2 * (-best$value - attr(constant, "loglik_total")), 0), slope = best$par[3],
    effective_draws = sum(weight)^2 / sum(weight^2), # 1: a single draw dominates the mean
    convergence = best$convergence)
}
lam <- pagel_lambda(comm_data)
ab_data <- beta_moments(comm_data)
resample <- function(i) { # same seeds as the bootstrap of the application of S8b
  set.seed(seed_base + 2e6 + i)
  draw_occ(latent(lam), ab_data, nrow(comm_data))
}
if (check) {
  jobs <- expand.grid(v = rates, i = 0:2, stringsAsFactors = FALSE)
  r <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    comm <- if (jobs$i[j] == 0) comm_data else resample(jobs$i[j])
    seconds <- system.time(fast <- integrated_lr(comm, jobs$v[j]))[["elapsed"]]
    full <- suppressWarnings(damocles_integrated(
      damocles_presence(comm, tree), tree, draw_x, FALSE, jobs$v[j], "both", 0,
      damocles_fit(comm, tree, shared = TRUE)))
    data.frame(jobs[j, ], seconds, fast = fast[["lr"]], full = full$statistic,
               effective_draws = fast[["effective_draws"]])
  }, mc.cores = nrow(jobs))
  print(do.call(rbind, r), digits = 5)
  quit(save = "no")
}

# 3️⃣ Data and bootstrap ----
# ====
started <- Sys.time()
jobs <- expand.grid(v = rates, i = 0:b_boot, stringsAsFactors = FALSE) # i = 0: the data
say("🚀 ", nrow(jobs), " integrated fits with ", n_draws, " draws on ", workers, " workers")
r <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  comm <- if (jobs$i[j] == 0) comm_data else resample(jobs$i[j])
  if (jobs$i[j] %% 20 == 0) say("✅ resample ", jobs$i[j], " (", jobs$v[j], ")")
  integrated_lr(comm, jobs$v[j])
}, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(all(vapply(r, is.numeric, TRUE))) # an error in a worker stops the run
results <- cbind(jobs, do.call(rbind, r))
application <- do.call(rbind, lapply(rates, function(v) {
  observed <- results[results$v == v & results$i == 0, ]
  null <- results$lr[results$v == v & results$i > 0]
  data.frame(rate = v, observed[c("lr", "slope", "effective_draws")],
             p_chisq = stats::pchisq(observed$lr, 1, lower.tail = FALSE),
             p_boot = (1 + sum(null >= observed$lr)) / (b_boot + 1),
             boot_median = stats::median(null), boot_q95 = stats::quantile(null, 0.95)[[1]],
             row.names = NULL)
}))
print(application, digits = 3)
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
say("📊 not converged: ", sum(results$convergence != 0), " of ", nrow(results), "; ",
    round(minutes, 1), " min")

# 💾 Save (atomic) ----
# ====
tmp <- paste0(out_file, ".tmp")
saveRDS(list(application = application, results = results, reliability = reliability,
             n_draws = n_draws, b = b_boot, minutes = minutes, when = stamp()), tmp)
invisible(file.rename(tmp, out_file))
say("✅ written ", out_file)
