# 🐸 ClaDS2 branch rates in the DAMOCLES case study (dev/plano-artigo-damocles.md, "ClaDS2: taxas
# e ocupação"): do the conclusions reached with DR and BAMM (S5 and S8b) hold when speciation
# rates come from ClaDS2?
#
# Design
# 1. Agreement of the ClaDS2 MAP rate per edge with DR and with the mean BAMM rate (Spearman):
#    on the regional tree (222 species) and on the inland pool at 25 km (59 species); all edges
#    and terminal edges; with and without the terminal edges of species grafted onto the Portik
#    tree, whose rate is inherited from the parent edge.
# 2. Tests of the rate on gamma, mu and both, inland data: likelihood ratio against the constant
#    shared fit, with the chi-square and the two nulls of S8b (permutation of species; phylogenetic
#    parametric bootstrap). Sections 1-3 of data-raw/s8b_nulls.R are evaluated here, and the seeds
#    of its application are reused, so the resampled data sets are the same as for DR and BAMM.
# 3. Expected versus observed occupancy: the code of
#    data-raw/benicio2021_union_covariates.R with the ClaDS2 rate, on gamma or on mu, as the only
#    covariate (pools at 0, 25 and 50 km).
# The posterior uncertainty of the rates is in data-raw/benicio2021_clads_posterior.R.
#
# Inputs: those of the two scripts above and DATA_DIR/benicio2021_clads.rds
# (data-raw/benicio2021_clads.R).
# Output: data-raw/benicio2021_clads_tests.rds, written atomically.
# Run: DATA_DIR=... ATLANTIC_DIR=... nice -n 10 Rscript data-raw/benicio2021_clads_tests.R

# ⚙️ Settings and 📁 paths ----
# ====
# WORKERS, B_EMP (resamples per null, 999), DATA_DIR and ATLANTIC_DIR are read by S8b.
Sys.setenv(JOBS = Sys.getenv("JOBS", tempfile("clads_jobs"))) # S8b creates it; not used here
out_file <- Sys.getenv("OUT", "data-raw/benicio2021_clads_tests.rds")
Sys.unsetenv("OUT") # the evaluated scripts read it too
sections <- function(path, from, to) { # code of a script between two stage headers
  code <- readLines(path)
  first <- if (is.null(from)) 1 else grep(from, code)
  last <- grep(to, code) - 1
  stopifnot(length(first) == 1, length(last) == 1)
  parse(text = code[first:last], encoding = "UTF-8")
}
eval(sections("data-raw/s8b_nulls.R", NULL, "^# 4️⃣ Validation"))
clads <- readRDS(file.path(data_dir, "benicio2021_clads.rds"))
clads_rate <- clads$map_rates$regional
stopifnot(length(clads_rate) == nrow(regional_tree$edge), all(clads_rate > 0))
edge_x$clads <- clads_rate
pr <- prune(regional_tree, pool) # again, now with the ClaDS2 rate

# 1️⃣ Agreement with DR and BAMM ----
# ====
ungrafted <- pool_table$name[!is.na(pool_table$portik_name) & pool_table$portik_name != ""]
agreement <- function(phy, x, label) {
  terminal <- phy$edge[, 2] <= ape::Ntip(phy)
  known <- terminal & phy$tip.label[ifelse(terminal, phy$edge[, 2], 1)] %in% ungrafted
  sets <- list(all_edges = rep(TRUE, length(terminal)), terminal = terminal,
               terminal_ungrafted = known)
  do.call(rbind, lapply(names(sets), function(s) {
    k <- sets[[s]]
    rho <- function(a, b) stats::cor(x[[a]][k], x[[b]][k], method = "spearman")
    data.frame(tree = label, edges = s, n = sum(k), clads_dr = rho("clads", "dr"),
               clads_bamm = rho("clads", "bamm_lambda"), dr_bamm = rho("dr", "bamm_lambda"))
  }))
}
correlations <- rbind(agreement(regional_tree, edge_x, "regional"),
                      agreement(tree, pr$x, "inland_25km"))
print(correlations, digits = 2)
spread <- vapply(pr$x, function(x) stats::sd(log(x)), numeric(1)) # sd of the log rate
tip_occupancy <- vapply(pr$x, function(x) stats::cor(colMeans(comm_data), log(x[tip_edge]),
                                                     method = "spearman"), numeric(1))
print(rbind(sd_log = spread, cor_occupancy = tip_occupancy), digits = 2)

# 2️⃣ Tests with the nulls of S8b ----
# ====
tests <- c("clads_gamma", "clads_mu", "clads_both")
started <- Sys.time()
obs_lr <- lr_stats(comm_data, tests)
print(obs_lr)
beta_hat <- suppressWarnings(lapply(c("gamma", "mu", "both"), function(v)
  damocles_fit(comm_data, tree, shared = TRUE, edge_covariate = pr$x$clads, vary = v)))
beta_hat <- lapply(beta_hat, function(f) unlist(as.data.frame(unclass(f))[1, attr(f, "parameters")]))
print(beta_hat)
lam <- pagel_lambda(comm_data)
resample <- function(kind, i) { # same seeds as section 5 of data-raw/s8b_nulls.R
  set.seed(seed_base + (if (kind == "perm") 1e6 else 2e6) + i)
  m <- if (kind == "perm") {
    s <- comm_data[, sample(n_tip), drop = FALSE]
    colnames(s) <- colnames(comm_data)
    s
  } else {
    draw_occ(latent(lam), ab_data, nrow(comm_data))
  }
  lr_stats(m, tests)["lr", ]
}
ab_data <- beta_moments(comm_data)
null_lr <- lapply(c(perm = "perm", boot = "boot"), function(kind) {
  r <- parallel::mclapply(seq_len(b_emp), function(i) resample(kind, i), mc.cores = workers)
  stopifnot(all(vapply(r, is.numeric, TRUE))) # an error in a worker stops the run
  say("🎲 ", kind, ": ", b_emp, " resamples")
  do.call(cbind, r)
})
p_of <- function(null) (1 + rowSums(null >= obs_lr["lr", ])) / (b_emp + 1)
application <- data.frame(
  test = tests, lr = obs_lr["lr", ], df = obs_lr["df", ],
  p_chisq = stats::pchisq(obs_lr["lr", ], obs_lr["df", ], lower.tail = FALSE),
  p_perm = p_of(null_lr$perm), p_boot = p_of(null_lr$boot),
  perm_q95 = apply(null_lr$perm, 1, stats::quantile, 0.95),
  boot_q95 = apply(null_lr$boot, 1, stats::quantile, 0.95), lambda_hat = lam, row.names = NULL
)
print(application, digits = 3)
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
say("📊 tests: ", round(minutes, 1), " min")

# 3️⃣ Expected versus observed occupancy ----
# ====
occupancy <- new.env()
script <- "data-raw/benicio2021_union_covariates.R"
eval(sections(script, NULL, "^# 4️⃣ Fits and bootstrap"), occupancy)
occupancy$edge_x <- list(clads = clads_rate)
# ⚠️ Not simulated with the rate on gamma and mu at once: at 50 km that fit runs to the boundary
# and its rates are not finite. Its likelihood ratio at 25 km is in stage 2.
occupancy$models <- data.frame(model = c("constant", "covariate", "covariate"),
                               covariate = c(NA, "clads", "clads"), vary = c(NA, "gamma", "mu"))
eval(sections(script, "^rows <- list\\(\\)", "^# 💾 Atomic write"), occupancy)
occupancy_summary <- occupancy$summary

# 💾 Save (atomic) ----
# ====
tmp <- paste0(out_file, ".tmp")
saveRDS(list(correlations = correlations, sd_log = spread, cor_occupancy = tip_occupancy,
             application = application, estimates = beta_hat, null_lr = null_lr,
             occupancy = occupancy_summary, clads_parameters = clads$parameters,
             gelman = clads$gelman, n_pool = n_tip, b = b_emp, minutes = minutes,
             when = stamp()), tmp)
invisible(file.rename(tmp, out_file))
say("✅ written ", out_file)
