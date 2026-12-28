# 🔋 S8c of the DAMOCLES paper (dev/plano-artigo-damocles.md, "S8c. Poder do bootstrap
# filogenético"): power of the phylogenetic-bootstrap test of S8b (data-raw/s8b_nulls.R) for
# smaller effects of DR and for BAMM regimes of different sizes and effects.
#
# Design
# 1. Data, tree, covariates, occupancy model and LR statistics are those of S8b: this script
#    evaluates sections 1-3 of data-raw/s8b_nulls.R, so the two studies cannot diverge.
# 2. Generator: z = latent(background) + effect * x, Beta marginal calibrated on the inland data,
#    n = 7 communities; x is the standardised log DR of the terminal edge, or the indicator of a
#    focal BAMM regime. Background lambda is 0 (the estimate for the inland data) or 0.5 (S8b).
# 3. Regimes: "small" is the configuration used so far (BAMM sample 1, focal regime with 4 of 59
#    tips, already its largest non-basal regime); "large" is the BAMM posterior sample whose
#    focal regime has the share of tips closest to 0.3.
# 4. Warp-speed bootstrap (one resample per replicate, critical value = 95% quantile of the
#    resampled LR pooled over the replicates of a setting) instead of B resamples per replicate:
#    about 25 times fewer fits than B = 49. It assumes that the null distribution varies little
#    with the estimated nuisance parameters, so settings already run in S8b with the full
#    bootstrap (anchor = TRUE) are repeated as a check.
#    ⚠️ Result: the assumption fails for the regime settings (the critical value depends on the
#    estimated lambda), so their power here is NOT valid; use data-raw/s8c_check.R (full
#    bootstrap). The DR settings pass the check of the anchor.
# 5. Application: regimes_gamma on the inland data with the "large" configuration, B_EMP
#    resamples; and the correlation of tip log DR with observed occupancy.
#
# Inputs: as data-raw/s8b_nulls.R (DATA_DIR, ATLANTIC_DIR).
# Outputs: data-raw/s8c_power.rds, written atomically; one checkpoint per replicate in JOBS
# (ignored by git), skipped on a rerun unless OVERWRITE=1.
# Run: DATA_DIR=... ATLANTIC_DIR=... nice -n 10 Rscript data-raw/s8c_power.R

# ⚙️ Settings and 📁 paths ----
# ====
Sys.setenv(JOBS = Sys.getenv("JOBS", "data-raw/s8c_jobs"))
s8b <- readLines("data-raw/s8b_nulls.R")
stage4 <- grep("^# 4️⃣ Validation", s8b)
stopifnot(length(stage4) == 1)
eval(parse(text = s8b[seq_len(stage4 - 1)], encoding = "UTF-8")) # sections 1-3 of S8b
reps <- as.integer(Sys.getenv("REPS", "500")) # replicates per setting
b_emp <- as.integer(Sys.getenv("B_EMP", "999"))
out <- Sys.getenv("OUT", "data-raw/s8c_power.rds")
seed_base <- 9180 # seed of a replicate: seed_base + 10000 * setting + rep

settings <- rbind(
  expand.grid(x = "dr", background = c(0, 0.5), effect = c(0, 0.2, 0.3, 0.4, 0.5, 0.7),
              stringsAsFactors = FALSE),
  expand.grid(x = "large", background = c(0, 0.5), effect = c(0, 0.5, 1, 1.5, 2),
              stringsAsFactors = FALSE),
  expand.grid(x = "small", background = c(0, 0.5), effect = c(0, 1, 2, 3),
              stringsAsFactors = FALSE)
)
settings$setting <- seq_len(nrow(settings))
settings$anchor <- settings$background == 0.5 &
  ((settings$x == "dr" & settings$effect == 0.7) | (settings$x == "small" & settings$effect == 1))

ab_data <- beta_moments(comm_data) # Beta marginal of the inland data, as in S8b

# 1️⃣ The two regime configurations ----
# ====
focal_of <- function(regimes) {
  tip <- as.character(regimes[tip_edge])
  root <- as.character(regimes[tree$edge[, 1] == n_tip + 1][1])
  share <- table(tip) / n_tip
  share <- share[names(share) != root]
  if (!length(share)) return(list(share = NA_real_, focal = rep(FALSE, n_tip)))
  f <- names(share)[which.min(abs(share - 0.3))]
  list(share = share[[f]], focal = tip == f)
}
configurations <- lapply(bamm$best_configuration, function(b) {
  bamm_regimes <<- b # read by prune()
  prune(regional_tree, pool)$regimes
})
config_share <- vapply(configurations, function(r) focal_of(r)$share, numeric(1))
large <- which.min(abs(config_share - 0.3))
regime_set <- list(small = configurations[[bamm_tree]], large = configurations[[large]])
stopifnot(identical(as.character(regime_set$small), as.character(pr$regimes)))
focal <- lapply(regime_set, function(r) focal_of(r)$focal)
for (k in names(regime_set)) {
  say("🌿 ", k, " configuration: tips per regime ",
      paste(sort(table(as.character(regime_set[[k]][tip_edge])), decreasing = TRUE),
            collapse = "/"), "; focal ", sum(focal[[k]]), " tips")
}
say("📊 share of BAMM samples whose focal regime has >= 20% of the tips: ",
    mean(config_share >= 0.2, na.rm = TRUE))

# 2️⃣ Simulation ----
# ====
jobs <- expand.grid(setting = settings$setting, rep = seq_len(reps))
jobs$file <- file.path(jobs_dir, sprintf("p%02d_r%04d.rds", jobs$setting, jobs$rep))
todo <- if (overwrite) seq_len(nrow(jobs)) else which(!file.exists(jobs$file))
progress <- file.path(jobs_dir, "progress.log")
say("🚀 S8c: ", length(todo), " of ", nrow(jobs), " replicates on ", workers,
    " workers; progress in ", progress)
started <- Sys.time()
invisible(parallel::mclapply(todo, function(j) {
  s <- settings[jobs$setting[j], ]
  set.seed(seed_base + 10000 * s$setting + jobs$rep[j])
  test <- if (s$x == "dr") "dr_gamma" else "regimes_gamma"
  if (s$x != "dr") pr$regimes <<- regime_set[[s$x]] # read by lr_stats(); local to the fork
  x <- if (s$x == "dr") tip_log_dr else as.numeric(focal[[s$x]])
  r <- tryCatch({
    comm <- draw_occ(latent(s$background) + s$effect * x, ab_data, n_comm)
    lam <- pagel_lambda(comm)
    lr <- lr_stats(comm, test)
    boot <- lr_stats(draw_occ(latent(lam), beta_moments(comm), n_comm), test)["lr", ]
    data.frame(lr = lr["lr", ], df = lr["df", ], lr_boot = boot, lambda_hat = lam,
               # effect on the occupancy scale: correlation (DR) or difference (regime)
               realised = if (s$x == "dr") stats::cor(colMeans(comm), x) else
                 mean(colMeans(comm)[x == 1]) - mean(colMeans(comm)[x == 0]),
               error = NA_character_)
  }, error = function(e) data.frame(lr = NA, df = NA, lr_boot = NA, lambda_hat = NA,
                                    realised = NA, error = conditionMessage(e)))
  tmp <- paste0(jobs$file[j], ".tmp") # atomic write
  saveRDS(cbind(setting = s$setting, rep = jobs$rep[j], r, row.names = NULL), tmp)
  file.rename(tmp, jobs$file[j])
  if (jobs$rep[j] %% 25 == 0) {
    cat(stamp(), " ✅ setting ", s$setting, " rep ", jobs$rep[j], "\n", sep = "",
        file = progress, append = TRUE)
  }
  NULL
}, mc.cores = workers, mc.preschedule = FALSE))
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
if (!all(file.exists(jobs$file))) stop("replicates missing in ", jobs_dir, call. = FALSE)
results <- do.call(rbind, lapply(jobs$file, readRDS))
ok <- results[is.na(results$error), ]
wilson <- function(k, n, z = 1.96) {
  p <- k / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(lo = centre - half, hi = centre + half)
}
# The interval ignores the error of the pooled critical value, so it is slightly too narrow.
summary <- do.call(rbind, lapply(split(ok, ok$setting), function(d) {
  crit <- stats::quantile(d$lr_boot, 0.95)
  k <- sum(d$lr > crit)
  ci <- wilson(k, nrow(d))
  data.frame(settings[d$setting[1], ], n = nrow(d), power = k / nrow(d), lo = ci[["lo"]],
             hi = ci[["hi"]], crit = crit[[1]],
             chisq = mean(stats::pchisq(d$lr, d$df, lower.tail = FALSE) < 0.05),
             realised = mean(d$realised, na.rm = TRUE), lambda_hat = stats::median(d$lambda_hat))
}))
rownames(summary) <- NULL
options(width = 200)
print(summary, digits = 3)
say("📊 ", nrow(results), " rows, ", sum(!is.na(results$error)), " errors, ", round(minutes, 1),
    " min")

# 3️⃣ Inland data: "large" configuration and the DR-occupancy correlation ----
# ====
occ_data <- colMeans(comm_data)
pr$regimes <- regime_set$large
set.seed(seed_base - 1)
obs_lr <- lr_stats(comm_data, "regimes_gamma")
lam_data <- pagel_lambda(comm_data)
boot <- unlist(parallel::mclapply(seq_len(b_emp), function(i) {
  set.seed(seed_base + 2e6 + i)
  lr_stats(draw_occ(latent(lam_data), ab_data, nrow(comm_data)), "regimes_gamma")["lr", ]
}, mc.cores = workers))
stopifnot(length(boot) == b_emp, !anyNA(boot))
application <- data.frame(
  configuration = large, lr = obs_lr["lr", ], df = obs_lr["df", ],
  p_chisq = stats::pchisq(obs_lr["lr", ], obs_lr["df", ], lower.tail = FALSE),
  p_boot = (1 + sum(boot >= obs_lr["lr", ])) / (b_emp + 1), lambda_hat = lam_data,
  diff_large = mean(occ_data[focal$large]) - mean(occ_data[!focal$large]),
  diff_small = mean(occ_data[focal$small]) - mean(occ_data[!focal$small]),
  cor_dr = stats::cor(occ_data, tip_log_dr), row.names = NULL
)
print(application, digits = 3)

tmp <- paste0(out, ".tmp")
saveRDS(list(settings = settings, results = results, summary = summary,
             application = application, config_share = config_share, large = large,
             focal_tips = vapply(focal, sum, numeric(1)), minutes = minutes, b_emp = b_emp,
             when = stamp()), tmp)
invisible(file.rename(tmp, out))
say("✅ written ", out)
