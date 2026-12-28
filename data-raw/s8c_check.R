# 🔎 Check of the warp-speed bootstrap of data-raw/s8c_power.R against the full bootstrap, on
# the same simulated data sets (dev/plano-artigo-damocles.md, "S8c").
#
# Why: the warp-speed critical value is pooled over the replicates of a setting. In the regime
# test the LR and its resample both depend on the estimated lambda, so the pooled value can be
# wrong for a given data set, and the anchor "small regime, 1 SD" disagreed with S8b.
#
# Each replicate gets its own bootstrap of up to B resamples. Resampling stops at the
# STOP-th exceedance, when p <= 0.05 is no longer reachable (Bernoulli early stopping): the
# decision is identical to that of the complete B resamples, with far fewer fits.
#
# Inputs: as data-raw/s8c_power.R, plus data-raw/s8c_power.rds.
# Outputs: OUT, written atomically; one checkpoint per replicate in JOBS (ignored by git).
# Runs (both with DATA_DIR=... ATLANTIC_DIR=... nice -n 10 Rscript data-raw/s8c_check.R):
#   SETTINGS=26,17 REPS=150                                     -> data-raw/s8c_check.rds
#   SETTINGS=13,15,19,21,23,25,27,29 REPS=100 OUT=data-raw/s8c_regimes.rds

# ⚙️ Settings and 📁 paths ----
# ====
Sys.setenv(JOBS = Sys.getenv("CHECK_JOBS", "data-raw/s8c_jobs/check"))
s8c <- readLines("data-raw/s8c_power.R")
stage2 <- grep("^# 2️⃣ Simulation", s8c)
stopifnot(length(stage2) == 1)
eval(parse(text = s8c[seq_len(stage2 - 1)], encoding = "UTF-8")) # design of S8c
run <- as.integer(strsplit(Sys.getenv("SETTINGS", "26,17"), ",")[[1]])
reps <- as.integer(Sys.getenv("REPS", "150")) # the first replicates of each S8c setting
b_full <- as.integer(Sys.getenv("B", "99"))
stop_at <- floor(0.05 * (b_full + 1)) # exceedances that make p > 0.05
out <- Sys.getenv("OUT", "data-raw/s8c_check.rds")
power_file <- "data-raw/s8c_power.rds"
warp <- readRDS(power_file)

# 1️⃣ Full bootstrap on the data sets of S8c ----
# ====
jobs <- expand.grid(setting = run, rep = seq_len(reps))
jobs$file <- file.path(jobs_dir, sprintf("c%02d_r%04d.rds", jobs$setting, jobs$rep))
todo <- if (overwrite) seq_len(nrow(jobs)) else which(!file.exists(jobs$file))
say("🚀 S8c check: ", length(todo), " of ", nrow(jobs), " replicates, B = ", b_full, ", on ",
    workers, " workers; checkpoints in ", jobs_dir)
started <- Sys.time()
invisible(parallel::mclapply(todo, function(j) {
  s <- settings[jobs$setting[j], ]
  set.seed(seed_base + 10000 * s$setting + jobs$rep[j]) # the seed of S8c: same data set
  test <- if (s$x == "dr") "dr_gamma" else "regimes_gamma"
  if (s$x != "dr") pr$regimes <<- regime_set[[s$x]]
  x <- if (s$x == "dr") tip_log_dr else as.numeric(focal[[s$x]])
  r <- tryCatch({
    comm <- draw_occ(latent(s$background) + s$effect * x, ab_data, n_comm)
    lam <- pagel_lambda(comm)
    lr <- lr_stats(comm, test)["lr", ]
    ab <- beta_moments(comm)
    above <- 0L
    used <- 0L
    while (used < b_full && above < stop_at) {
      used <- used + 1L
      above <- above + (lr_stats(draw_occ(latent(lam), ab, n_comm), test)["lr", ] >= lr)
    }
    data.frame(lr = lr, lambda_hat = lam, above = above, used = used, reject = above < stop_at,
               error = NA_character_)
  }, error = function(e) data.frame(lr = NA, lambda_hat = NA, above = NA, used = NA,
                                    reject = NA, error = conditionMessage(e)))
  tmp <- paste0(jobs$file[j], ".tmp") # atomic write
  saveRDS(cbind(setting = s$setting, rep = jobs$rep[j], r, row.names = NULL), tmp)
  file.rename(tmp, jobs$file[j])
  NULL
}, mc.cores = workers, mc.preschedule = FALSE))
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
if (!all(file.exists(jobs$file))) stop("replicates missing in ", jobs_dir, call. = FALSE)
results <- do.call(rbind, lapply(jobs$file, readRDS))
say("📊 ", nrow(results), " rows, ", sum(!is.na(results$error)), " errors, ", round(minutes, 1),
    " min")

# 2️⃣ Comparison with the pooled critical value ----
# ====
m <- merge(results, warp$results[c("setting", "rep", "lr")], by = c("setting", "rep"),
           suffixes = c("", "_warp"))
stopifnot(isTRUE(all.equal(m$lr, m$lr_warp, tolerance = 1e-6))) # same data sets
m$pooled <- m$lr > warp$summary$crit[match(m$setting, warp$summary$setting)]
summary <- do.call(rbind, lapply(split(m, m$setting), function(d) {
  d <- d[is.na(d$error), ]
  ci <- stats::prop.test(sum(d$reject), nrow(d), correct = FALSE)$conf.int # Wilson
  data.frame(settings[d$setting[1], c("setting", "x", "background", "effect")], n = nrow(d),
             full = mean(d$reject), lo = ci[1], hi = ci[2], pooled = mean(d$pooled),
             only_full = sum(d$reject & !d$pooled), only_pooled = sum(!d$reject & d$pooled),
             resamples = mean(d$used))
}))
rownames(summary) <- NULL
options(width = 200)
print(summary, digits = 3)

tmp <- paste0(out, ".tmp")
saveRDS(list(results = m, summary = summary, b = b_full, stop_at = stop_at, minutes = minutes,
             when = stamp()), tmp)
invisible(file.rename(tmp, out))
say("✅ written ", out)
