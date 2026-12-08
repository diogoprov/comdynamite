# Benicio et al. (2021) as one generative model: stage 0, identifiability on simulated data, and
# stage 1, inference on the real data restricted to what stage 0 found separable.
#
# Benicio et al. (2021, J Biogeogr 48:2211-2225, doi:10.1111/jbi.14145; data Dryad
# doi:10.5061/dryad.sf7m0cg65, CC0) explain the frogs of 14 protected areas of Sao Paulo (seven on
# the coast and Serra do Mar, seven inland) with separate analyses: GeoSSE, LTT, DEC colonisation
# ages, Rao's Q of reproductive modes along nodes, and SES MPD/MNTD at three extents. Here the same
# questions are one simulator with four layers, inferred by ABC-RF:
#   1. regional pool: GeoHiSSE tree (hisse::SimulateGeoHiSSE, GPL, used only in data-raw) of
#      248 / rho tips, of which 248 (the sequenced pool of the paper) are kept at random, rescaled
#      to the root age of their 248-species tree; states coast (A), inland (B), both (AB), and two
#      hidden rate classes (speciation and extinction k times faster in the second, switching at
#      rate qh) in every model, so that a difference between regions is tested against rate
#      heterogeneity that has nothing to do with region;
#   2. reproductive mode, three states (pond, stream or phytotelma, terrestrial or endotrophic),
#      evolving on the tree by trait_mk() with rate q per Myr into stream and terrestrial and 4q
#      into pond (pond 2/3 at equilibrium, 70% in the paper), pond at the root (low q =
#      conservatism);
#   3. assembly in the 14 real areas: a coast area draws from species in A or AB, an inland area
#      from B or AB, each species with its own incidence (beta, mean m, concentration 2); in the
#      inland areas the incidence of non-pond modes is multiplied by 1 - f (environmental filter);
#   4. detection: observe_detection(), presence over three visits with detection p_det.
# The observed species are those detected somewhere; the tree is pruned to them and the region of
# a species is where it was detected, as the region of the 112 species of the paper follows from
# the 14 areas.
#
# Eight models, 2 x 2 x 2. A constrained parameter is left out of the prior of the models that
# constrain it and takes its fixed value:
#   rate:    "eq" sA = sB (log_s_ratio = 0)  vs "fast" sA > sB (log_s_ratio ~ U(0.2, log 4))
#   history: "sym" root state A or B at random, dA = dB (log_d_asym = 0)
#            vs "coast" root state A and dispersal out of the coast faster
#            (log_d_asym = log(dA / dB) ~ U(0.2, log 5))
#   filter:  "none" f = 0 vs "filter" f ~ U(0.2, 0.9)
# A late colonisation of the interior (a rate that changes in time) is not in the simulator; it
# would need one of our own and is left out of stage 0.
#
# Revision 0b (2026-12-08). Stage 0a (commit f421dd10, data-raw/benicio_unified_stage0.rds) failed
# B0.1 and B0.2: only the rate factor separated (marginal error 0.117), history was near chance
# (0.377) and the filter at 0.245; the real data sat at the edge of the simulations in MPD of all
# species, DR and MPD of the coast areas. Two changes, the criteria unchanged:
#   - the pool is GeoHiSSE with hidden rate classes instead of GeoSSE: constant-rate trees are too
#     balanced (MPD over twice the root depth about 0.85, against 0.53 in the 112-species tree of
#     the paper), and hidden classes with k up to 10 reach about 0.5 in a pilot;
#   - statistics aimed at history and filter: phylogenetic distance from each inland-only species
#     to the nearest species present on the coast, and the reverse (a recent colonisation of the
#     interior leaves inland species close to coastal relatives), signal of region, the rates of
#     an ARD Mk model of region (ape::ace) and the likelihood of a coastal root; for the filter,
#     the share of pond and of non-pond species detected inland and their mean incidence in the
#     inland areas.
#
# Statistics, from the analyses of the paper (with the additions of revision 0b above): number of observed species and share by region;
# mean log DR (dr_rates) by region and coast minus inland; gamma (LTT); mean log terminal branch
# length by region (a stand-in for the stem colonisation ages of DEC); node_test() semipartials
# against latitude (mean and largest absolute value, share above 0.5); signal of the mode (mean
# distance between species of the same mode over the mean distance); share of non-pond species
# per area by region; MPD and MNTD per area by region and of each regional pool, over the MPD of
# all species, and MPD and MNTD of all species (three extents; no null standardisation, which ABC
# does not need; relative so that they do not repeat the time scale of the tree); richness by region;
# Jaccard within the coast, within the interior and between.
#
# Criteria, fixed before the run (plan approved 2026-12-08):
#   B0.1 out-of-sample error of abc_choose() among the 8 models < 0.30 (chance 0.875), and the
#        marginal error of each factor (rate, history, filter), from the 8-model prediction, < 0.20;
#   B0.2 abc_recovery() on the full model (fast, coast, filter): r2 >= 0.5 for log_s_ratio,
#        log_d_asym and f, and >= 0.3 for log10_q;
#   B0.3 the model chosen for the real data is the same with the trees of Pyron and of Feng
#        (112 species of the paper).
# A factor that fails is merged and reported as not identifiable.
#
# Inputs: DATA_DIR/benicio2021/ (Dryad files: frog_data.csv, coordinates.csv,
# reproductive_modes_total.csv, tree_pyron_248_species, tree_pyron_112_species,
# tree_feng_112_species). Output: data-raw/benicio_unified_stage0b.rds (STAGE=0) or
# data-raw/benicio_unified_stage1.rds (STAGE=1).
#
# Stage 1 (STAGE=1; criteria fixed 2026-12-08 before the run, after stages 0a and 0b). Only the
# rate factor separated in stage 0, so two models: "eq" (sA = sB) and "fast" (sA > sB,
# log_s_ratio ~ U(0.2, log 4)). History and filter are no longer factors but nuisance parameters
# of both models, with the generator of revision 0b: log_d_asym ~ U(0, log 5), root on the coast
# or inland with probability 1/2 (root_coast ~ U(0, 1)), f ~ U(0, 0.9); the choice of rate then
# integrates over what cannot be separated. N_REF1 reference runs plus N_TEST1 held-out runs per
# model.
#   S1.1 out-of-sample error of abc_choose() between the two models < 0.20; if it fails, stop
#        before the real data;
#   S1.2 model and posterior probability for the real data with the trees of Pyron and of Feng;
#        the choice counts only if both agree;
#   S1.3 posterior predictive check: the N_PPC reference runs of the chosen model closest to the
#        real data (Euclidean distance on the statistics scaled by their MAD, Pyron tree) are
#        simulated again with their parameters; reported is the number of statistics whose real
#        value falls outside the 5-95% range of these runs (no pass mark; the same statistics
#        serve for the distance, so the check is not held-out).
# Posteriors (abc_fit() on the table of the chosen model) are reported for log10_q (recovery r2
# 0.64 in stage 0b), m, log_d, p_det and turnover; log_s_ratio only as a direction (r2 0.23).
# Disclosure: B0.3 of stages 0a and 0b already predicted the real data with the 8-model forest;
# both trees chose a model with sA > sB (probability 0.42 to 0.49 among 8), so the direction of
# stage 1 is not blind.

# ⚙️ Settings ----
# ==============================================================================
suppressMessages({
  devtools::load_all(".", quiet = TRUE)
  library(ape)
})
options(comdynamite.cite = FALSE)
stage <- Sys.getenv("STAGE", "0")                     # "0" identifiability, "1" real data
n_ref <- as.integer(Sys.getenv("N_REF", "1000"))       # reference runs per model
n_test <- as.integer(Sys.getenv("N_TEST", "250"))      # held-out runs per model, for B0.1
n_recovery <- as.integer(Sys.getenv("N_RECOVERY", "200"))
cores <- as.integer(Sys.getenv("CORES", "16"))
ntree <- as.integer(Sys.getenv("NTREE", "500"))
resume <- Sys.getenv("RESUME", "true") == "true"
data_dir <- Sys.getenv("DATA_DIR", "data-raw")
output <- Sys.getenv("OUTPUT", if (stage == "1") "data-raw/benicio_unified_stage1.rds" else
  "data-raw/benicio_unified_stage0b.rds")
n_ref1 <- as.integer(Sys.getenv("N_REF1", "3000"))     # stage 1: reference runs per model
n_test1 <- as.integer(Sys.getenv("N_TEST1", "500"))    # stage 1: held-out runs per model
n_ppc <- as.integer(Sys.getenv("N_PPC", "200"))        # stage 1: posterior predictive runs
output_dir <- Sys.getenv("OUTPUT_DIR", file.path(tempdir(), "benicio_unified"))
n_pool <- 248                                           # tips of the sequenced pool of the paper
max_missing <- 0.05
stamp <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
}
stopifnot(stage %in% c("0", "1"))

# 📂 Real data ----
# ==============================================================================
path <- function(...) file.path(data_dir, "benicio2021", ...)
norm <- function(x) sub("_+$", "", gsub("'", "", x))
read_tree <- function(file) {
  tr <- read.tree(path(file))
  tr$tip.label <- norm(tr$tip.label)
  tr
}
comm_obs <- read.csv(path("frog_data.csv"), row.names = 1, check.names = FALSE)
colnames(comm_obs) <- norm(colnames(comm_obs))
comm_obs <- as.matrix(comm_obs > 0) * 1L
coords <- read.csv(path("coordinates.csv"), row.names = 1)[rownames(comm_obs), ]
latitude <- coords$Latitude
coast_site <- latitude < -23                          # seven areas each, as in the paper
stopifnot(sum(coast_site) == 7)
root_age <- max(node.depth.edgelength(read_tree("tree_pyron_248_species")))

# modes: terrestrial or endotrophic first, then stream or phytotelma, else pond
modes_raw <- read.csv2(path("reproductive_modes_total.csv"), row.names = 1)
rownames(modes_raw) <- norm(rownames(modes_raw))
modes_raw <- modes_raw[colnames(comm_obs), ]
mode_obs <- ifelse(modes_raw$G_endotroficos == 1 | modes_raw$D_direto == 1, "terrestrial",
                   ifelse(modes_raw$G_Riachos == 1 | modes_raw$G_Plantas_Aereas == 1, "stream",
                          "pond"))
names(mode_obs) <- colnames(comm_obs)

# 📏 Statistics ----
# ==============================================================================
# comm: sites x species presence (rows in the order of the real areas); tree with those species;
# mode: named by species
mean_dist <- function(d, x) {
  if (length(x) < 2) return(NA_real_)
  m <- d[x, x]
  mean(m[upper.tri(m)])
}
mntd <- function(d, x) {
  if (length(x) < 2) return(NA_real_)
  m <- d[x, x]
  diag(m) <- Inf
  mean(apply(m, 1, min))
}
jaccard <- function(a, b) sum(a & b) / sum(a | b)

summarise_obs <- function(comm, tree, mode) {
  sp <- colnames(comm)
  occ_c <- colSums(comm[coast_site, , drop = FALSE]) > 0
  occ_i <- colSums(comm[!coast_site, , drop = FALSE]) > 0
  region <- ifelse(occ_c & occ_i, "both", ifelse(occ_c, "coast", "inland"))
  out <- c(n_species = length(sp), share_coast = mean(region == "coast"),
           share_inland = mean(region == "inland"), share_both = mean(region == "both"))
  if (length(sp) < 10) return(out)
  log_dr <- log(dr_rates(tree)[sp])
  term <- setNames(tree$edge.length[match(seq_along(tree$tip.label), tree$edge[, 2])],
                   tree$tip.label)[sp]
  by_region <- function(x, r) if (any(region == r)) mean(x[region == r]) else NA_real_
  d <- cophenetic(tree)[sp, sp]
  same <- outer(mode, mode, "==")
  mpd_all <- mean_dist(d, sp)
  nt <- node_test(comm, node_contrasts(tree), data.frame(latitude = latitude), n_perm = 1)
  semi <- abs(nt$semipartial[, 1])
  non_pond <- comm %*% (mode != "pond") / pmax(rowSums(comm), 1)
  site_mpd <- apply(comm, 1, function(z) mean_dist(d, sp[z > 0]))
  site_mntd <- apply(comm, 1, function(z) mntd(d, sp[z > 0]))
  pairs <- utils::combn(nrow(comm), 2)
  jac <- apply(pairs, 2, function(p) jaccard(comm[p[1], ] > 0, comm[p[2], ] > 0))
  kind <- ifelse(coast_site[pairs[1, ]] & coast_site[pairs[2, ]], "coast",
                 ifelse(!coast_site[pairs[1, ]] & !coast_site[pairs[2, ]], "inland", "between"))
  # history: nearest relative across regions, signal of region, Mk of region
  on_coast <- region != "inland"
  on_inland <- region != "coast"
  nn <- function(from, to) {
    if (!any(from) || !any(to)) return(NA_real_)
    m <- d[from, to, drop = FALSE]
    m[m == 0] <- NA
    mean(apply(m, 1, min, na.rm = TRUE)) / mpd_all
  }
  same_region <- outer(region, region, "==")
  mk <- tryCatch(suppressWarnings(ape::ace(region, tree, type = "discrete", model = "ARD")),
                 error = function(e) NULL)
  mk_stats <- c(mk_root_coast = NA_real_, mk_out_coast = NA_real_, mk_out_inland = NA_real_)
  if (!is.null(mk) && length(unique(region)) == 3) {
    idx <- mk$index.matrix
    st <- colnames(mk$lik.anc)
    rate <- function(from, to) mk$rates[idx[match(from, st), match(to, st)]]
    # ace() can return a complex likelihood with a null imaginary part (eigen decomposition)
    mk_stats <- Re(c(mk_root_coast = mk$lik.anc[1, "coast"],
                     mk_out_coast = log1p(rate("coast", "both") * 100),
                     mk_out_inland = log1p(rate("inland", "both") * 100)))
  }
  # filter: detection inland of pond and non-pond species, and their incidence there
  pond <- mode == "pond"
  inc_inland <- colMeans(comm[!coast_site, , drop = FALSE])
  mean_or_na <- function(x) if (length(x)) mean(x) else NA_real_
  c(out,
    nn_inland_to_coast = nn(region == "inland", on_coast),
    nn_coast_to_inland = nn(region == "coast", on_inland),
    region_signal = mean(d[same_region & upper.tri(d)]) / mean(d[upper.tri(d)]),
    mk_stats,
    inland_share_pond = mean(on_inland[pond]), inland_share_nonpond = mean_or_na(on_inland[!pond]),
    inland_inc_pond = mean_or_na(inc_inland[pond & on_inland]),
    inland_inc_nonpond = mean_or_na(inc_inland[!pond & on_inland]),
    dr_coast = by_region(log_dr, "coast"), dr_inland = by_region(log_dr, "inland"),
    dr_both = by_region(log_dr, "both"),
    dr_diff = by_region(log_dr, "coast") - by_region(log_dr, "inland"),
    gamma = ape::gammaStat(tree),
    term_coast = by_region(log(term), "coast"), term_inland = by_region(log(term), "inland"),
    nt_mean = mean(semi, na.rm = TRUE), nt_max = max(semi, na.rm = TRUE),
    nt_share = mean(semi > 0.5, na.rm = TRUE),
    mode_signal = mean(d[same & upper.tri(d)]) / mean(d[upper.tri(d)]),
    nonpond_coast = mean(non_pond[coast_site]), nonpond_inland = mean(non_pond[!coast_site]),
    mpd_site_coast = mean(site_mpd[coast_site], na.rm = TRUE) / mpd_all,
    mpd_site_inland = mean(site_mpd[!coast_site], na.rm = TRUE) / mpd_all,
    mntd_site_coast = mean(site_mntd[coast_site], na.rm = TRUE) / mpd_all,
    mntd_site_inland = mean(site_mntd[!coast_site], na.rm = TRUE) / mpd_all,
    mpd_pool_coast = mean_dist(d, sp[occ_c]) / mpd_all,
    mpd_pool_inland = mean_dist(d, sp[occ_i]) / mpd_all,
    mntd_pool_coast = mntd(d, sp[occ_c]) / mpd_all, mntd_pool_inland = mntd(d, sp[occ_i]) / mpd_all,
    mpd_all = mpd_all, mntd_all = mntd(d, sp),
    rich_coast = mean(rowSums(comm[coast_site, ])), rich_inland = mean(rowSums(comm[!coast_site, ])),
    jac_coast = mean(jac[kind == "coast"]), jac_inland = mean(jac[kind == "inland"]),
    jac_between = mean(jac[kind == "between"]))
}

# 🎲 Simulator ----
# ==============================================================================
models <- expand.grid(rate = c("eq", "fast"), history = c("sym", "coast"),
                      filter = c("none", "filter"), stringsAsFactors = FALSE)
models$key <- paste(models$rate, models$history, models$filter, sep = "_")

# constrained parameters are left out of the prior and take their fixed value in one_run()
make_prior <- function(rate, history, filter) {
  prior <- list(log_s_ratio = c(0.2, log(4)),
                turnover = c(0, 0.8),                 # x / s, equal in both regions
                frac_sab = c(0, 0.3),                 # between-region speciation / mean s
                log_d = c(log(0.05), log(1)),         # mean dispersal / mean s
                log_d_asym = c(0.2, log(5)),
                log10_q = c(-3, -1),                  # mode changes per Myr
                f = c(0.2, 0.9),
                m = c(0.15, 0.7),                     # mean incidence in the region
                p_det = c(0.3, 0.9),
                log10_rho = c(-1.3, -0.3),            # share of the clade in the 248 sequenced
                log_k = c(0, log(10)),                # rate multiplier of the hidden fast class
                log10_qh = c(-3, -1.5),               # switching between hidden classes
                root_coast = c(0, 1))                 # > 0.5: root in A
  if (rate == "eq") prior$log_s_ratio <- NULL
  if (history == "sym") prior$log_d_asym <- NULL else prior$root_coast <- NULL
  if (filter == "none") prior$f <- NULL
  prior
}

one_run <- function(scenario, shared) {
  scenario$log_s_ratio <- scenario$log_s_ratio %||% 0
  scenario$log_d_asym <- scenario$log_d_asym %||% 0
  scenario$f <- scenario$f %||% 0
  scenario$root_coast <- scenario$root_coast %||% 1
  s_mean <- 0.1
  s_ratio <- exp(scenario$log_s_ratio)
  s_b <- 2 * s_mean / (1 + s_ratio)
  s_a <- s_ratio * s_b
  d <- exp(scenario$log_d) * s_mean
  asym <- exp(scenario$log_d_asym)
  # hisse: areas 0 (coast) and 1 (inland); class A slow, class B k times faster in speciation and
  # extinction, not in dispersal; Range in the output: 1 coast, 2 inland, 0 both (checked)
  base <- c(s01 = scenario$frac_sab * s_mean, s0 = s_a, s1 = s_b,
            x0 = scenario$turnover * s_a, x1 = scenario$turnover * s_b,
            d0 = 2 * d * asym / (1 + asym), d1 = 2 * d / (1 + asym))
  k <- exp(scenario$log_k)
  qh <- 10^scenario$log10_qh
  pars <- hisse::SimulateGeoHiSSE(hidden.traits = 1, return.GeoHiSSE_pars = TRUE)
  pars$model.pars[, "A"] <- base
  pars$model.pars[, "B"] <- base * c(k, k, k, k, k, 1, 1)
  for (m in c("q.0", "q.1", "q.01")) pars[[m]][1, 2] <- pars[[m]][2, 1] <- qh
  root <- if (scenario$root_coast > 0.5) "0A" else "1A"
  # the 248 sequenced species are a share rho of a larger clade: incomplete sampling of the deep
  # history is what makes gamma of the real tree strongly negative (-4.5)
  n_total <- round(n_pool / 10^scenario$log10_rho)
  sim <- NULL
  utils::capture.output(sim <- tryCatch(
    hisse::SimulateGeoHiSSE(pars = pars, hidden.traits = 1, x0 = root, max.taxa = n_total),
    error = function(e) NULL))
  if (is.null(sim) || Ntip(sim$phy) != n_total) return(NULL)
  tree <- ape::keep.tip(sim$phy, sample(sim$phy$tip.label, n_pool))
  geo <- setNames(sim$data[, 2], sim$data[, 1])[tree$tip.label]
  state <- c("0" = 0, "1" = 1, "2" = 2)[geo]           # 0 both, 1 coast, 2 inland
  tree <- ape::collapse.singles(tree)
  tree$edge.length <- tree$edge.length * root_age / max(node.depth.edgelength(tree))
  # changes into pond four times as fast as into the others: pond holds 2/3 at equilibrium, as
  # 78 of the 112 species of the paper (70%); the root is pond
  q <- 10^scenario$log10_q
  q_matrix <- matrix(c(0, q / 4, q / 4, q, 0, q / 4, q, q / 4, 0), 3, byrow = TRUE,
                     dimnames = rep(list(c("pond", "stream", "terrestrial")), 2))
  hist <- trait_mk(tree, q = q_matrix, root_state = "pond")
  mode <- history_states(hist)$tips[tree$tip.label]
  # incidence: coast areas draw from A or AB, inland areas from B or AB
  a <- 2 * scenario$m
  b <- 2 * (1 - scenario$m)
  inc_c <- stats::rbeta(n_pool, a, b) * (state %in% c(0, 1))
  inc_i <- stats::rbeta(n_pool, a, b) * (state %in% c(0, 2)) *
    ifelse(mode == "pond", 1, 1 - scenario$f)
  prob <- t(sapply(coast_site, function(cs) if (cs) inc_c else inc_i))
  truth <- matrix(stats::rbinom(length(prob), 1, prob), nrow(prob),
                  dimnames = list(rownames(comm_obs), tree$tip.label))
  # three visits, detected at least once
  seen <- truth * matrix(stats::rbinom(length(truth), 1, 1 - (1 - scenario$p_det)^3),
                         nrow(truth))
  list(comm = seen, tree = tree, mode = mode)
}

summarise_run <- function(sim, shared) {
  if (is.null(sim)) return(NULL)
  keep <- colSums(sim$comm) > 0
  if (sum(keep) < 3) return(c(n_species = sum(keep)))
  tree <- ape::keep.tip(sim$tree, colnames(sim$comm)[keep])
  summarise_obs(sim$comm[, keep, drop = FALSE], tree, sim$mode[keep])
}

usable <- function(statistics, tables) {
  ok <- vapply(statistics, function(s) {
    all(vapply(tables, function(t) mean(is.finite(t[[s]])) >= 1 - max_missing, TRUE)) &&
      stats::sd(unlist(lapply(tables, `[[`, s)), na.rm = TRUE) > 1e-10
  }, TRUE)
  statistics[ok]
}
keep_rows <- function(t, rows) {
  out <- t[rows, ]
  attributes(out)[c("prior", "parameters", "statistics", "class")] <-
    attributes(t)[c("prior", "parameters", "statistics", "class")]
  out
}

# 🚀 Run ----
# ==============================================================================
if (sys.nframe() == 0 && stage == "0") {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  stamp("tables in", output_dir)

  # 0. statistics of the real data, with the trees of Pyron and of Feng
  observed <- lapply(c(pyron = "tree_pyron_112_species", feng = "tree_feng_112_species"),
                     function(f) {
                       tr <- keep.tip(read_tree(f), colnames(comm_obs))
                       summarise_obs(comm_obs, tr, mode_obs)
                     })
  stamp("observed:", paste(sprintf("%s %.3g", names(observed$pyron), observed$pyron),
                           collapse = "; "))

  # 1. reference tables
  future::plan(future::multicore, workers = cores)
  tables <- list()
  minutes <- c()
  for (i in seq_len(nrow(models))) {
    key <- models$key[i]
    file <- file.path(output_dir, paste0(key, ".rds"))
    if (resume && file.exists(file)) {
      tables[[key]] <- readRDS(file)
      stamp("read", key)
      next
    }
    started <- Sys.time()
    tab <- abc_table(make_prior(models$rate[i], models$history[i], models$filter[i]), one_run,
                     n = n_ref + n_test, summarise = summarise_run, seed = 5200 + i)
    minutes[key] <- as.numeric(difftime(Sys.time(), started, units = "mins"))
    tmp <- paste0(file, ".tmp")
    saveRDS(tab, tmp, compress = "xz")
    file.rename(tmp, file)
    tables[[key]] <- tab
    stamp("simulated", key, "in", round(minutes[key], 1), "min;",
          sum(stats::complete.cases(as.data.frame(tab))), "complete of", nrow(tab))
  }
  future::plan(future::sequential)

  # 2. B0.1: choice among the 8 models on held-out runs
  statistics <- usable(attr(tables[[1]], "statistics"), tables)
  stamp("statistics used:", length(statistics), "-", paste(statistics, collapse = ", "))
  ref <- lapply(tables, keep_rows, rows = seq_len(n_ref))
  held <- do.call(rbind, lapply(names(tables), function(k) {
    data.frame(model = k, as.data.frame(tables[[k]])[n_ref + seq_len(n_test), statistics])
  }))
  held <- held[stats::complete.cases(held[statistics]), ]
  fit <- abc_choose(ref, statistics = statistics, ntree = ntree, ncores = cores)
  pred <- predict(fit, held[statistics], ntree = ntree, ncores = cores)
  factor_of <- function(k, j) vapply(strsplit(k, "_"), `[`, "", j)
  marginal <- vapply(1:3, function(j) mean(factor_of(pred$model, j) != factor_of(held$model, j)),
                     0)
  names(marginal) <- c("rate", "history", "filter")
  confusion <- table(true = held$model, chosen = pred$model)
  error_8 <- mean(pred$model != held$model)
  stamp("B0.1: 8-model error", round(error_8, 3), "| marginal",
        paste(sprintf("%s %.3f", names(marginal), marginal), collapse = "; "))
  print(confusion)

  # 3. B0.2: recovery in the full model
  full <- "fast_coast_filter"
  rec <- abc_recovery(tables[[full]],
                      parameters = c("log_s_ratio", "turnover", "frac_sab", "log_d", "log_d_asym",
                                     "log10_q", "f", "m", "p_det"),
                      statistics = statistics, n_test = n_recovery, ntree = ntree,
                      ncores = cores, seed = 11)
  recovery <- as.data.frame(rec)[, c("parameter", "r2", "bias", "coverage", "width")]
  print(recovery, digits = 3)

  # 4. B0.3: model chosen for the real data with each tree; prior predictive position
  real <- as.data.frame(do.call(rbind, observed))[statistics]
  chosen <- predict(fit, real, ntree = ntree, ncores = cores)
  stamp("B0.3: chosen", paste(sprintf("%s %s (%.2f)", rownames(real), chosen$model,
                                      chosen$probability), collapse = "; "))
  pooled <- do.call(rbind, lapply(ref, function(t) as.data.frame(t)[statistics]))
  position <- vapply(statistics, function(s) {
    mean(pooled[[s]] <= real["pyron", s], na.rm = TRUE)
  }, 0)

  r2 <- setNames(recovery$r2, recovery$parameter)
  hypotheses <- data.frame(
    criterion = c("B0.1 8-model error < 0.30", "B0.1 rate marginal < 0.20",
                  "B0.1 history marginal < 0.20", "B0.1 filter marginal < 0.20",
                  "B0.2 log_s_ratio r2 >= 0.5", "B0.2 log_d_asym r2 >= 0.5", "B0.2 f r2 >= 0.5",
                  "B0.2 log10_q r2 >= 0.3", "B0.3 same model, Pyron and Feng"),
    value = c(error_8, marginal, r2[c("log_s_ratio", "log_d_asym", "f", "log10_q")], NA),
    pass = c(error_8 < 0.30, marginal < 0.20,
             r2[c("log_s_ratio", "log_d_asym", "f")] >= 0.5, r2["log10_q"] >= 0.3,
             chosen$model[1] == chosen$model[2]))
  print(hypotheses, digits = 3)

  results <- list(models = models, observed = observed, statistics = statistics,
                  error_8 = error_8, marginal = marginal, confusion = confusion,
                  oob_error = fit$error, recovery = recovery,
                  chosen = data.frame(tree = rownames(real), model = chosen$model,
                                      probability = chosen$probability),
                  prior_position = position, hypotheses = hypotheses, minutes = minutes,
                  n_ref = n_ref, n_test = n_test, n_held = nrow(held),
                  date = format(Sys.time(), "%Y-%m-%d %H:%M %Z", tz = "America/Campo_Grande"))
  tmp <- paste0(output, ".tmp")
  saveRDS(results, tmp)
  file.rename(tmp, output)
  stamp("written", output)
}

# 🚀 Stage 1 ----
# ==============================================================================
make_prior_1 <- function(rate) {
  prior <- make_prior(rate, "coast", "filter")
  prior$log_d_asym <- c(0, log(5))
  prior$f <- c(0, 0.9)
  prior$root_coast <- c(0, 1)
  prior
}

if (sys.nframe() == 0 && stage == "1") {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  stamp("stage 1; tables in", output_dir)
  observed <- lapply(c(pyron = "tree_pyron_112_species", feng = "tree_feng_112_species"),
                     function(f) {
                       tr <- keep.tip(read_tree(f), colnames(comm_obs))
                       summarise_obs(comm_obs, tr, mode_obs)
                     })

  # 1. reference tables of the two models
  future::plan(future::multicore, workers = cores)
  tables <- list()
  minutes <- c()
  for (rate in c("eq", "fast")) {
    file <- file.path(output_dir, paste0("stage1_", rate, ".rds"))
    if (resume && file.exists(file)) {
      tables[[rate]] <- readRDS(file)
      stamp("read", rate)
      next
    }
    started <- Sys.time()
    tab <- abc_table(make_prior_1(rate), one_run, n = n_ref1 + n_test1,
                     summarise = summarise_run, seed = if (rate == "eq") 6101 else 6102)
    minutes[rate] <- as.numeric(difftime(Sys.time(), started, units = "mins"))
    tmp <- paste0(file, ".tmp")
    saveRDS(tab, tmp, compress = "xz")
    file.rename(tmp, file)
    tables[[rate]] <- tab
    stamp("simulated", rate, "in", round(minutes[rate], 1), "min;",
          sum(stats::complete.cases(as.data.frame(tab))), "complete of", nrow(tab))
  }

  # 2. S1.1: choice on held-out runs
  statistics <- usable(attr(tables[[1]], "statistics"), tables)
  stamp("statistics used:", length(statistics))
  ref <- lapply(tables, keep_rows, rows = seq_len(n_ref1))
  held <- do.call(rbind, lapply(names(tables), function(k) {
    data.frame(model = k, as.data.frame(tables[[k]])[n_ref1 + seq_len(n_test1), statistics])
  }))
  held <- held[stats::complete.cases(held[statistics]), ]
  fit <- abc_choose(ref, statistics = statistics, ntree = ntree, ncores = cores)
  pred <- predict(fit, held[statistics], ntree = ntree, ncores = cores)
  error_2 <- mean(pred$model != held$model)
  error_by <- tapply(pred$model != held$model, held$model, mean)
  stamp("S1.1: error", round(error_2, 3), "| eq", round(error_by[["eq"]], 3), "| fast",
        round(error_by[["fast"]], 3))
  results <- list(stage = 1, statistics = statistics, observed = observed, error = error_2,
                  error_by_model = error_by, oob_error = fit$error, minutes = minutes,
                  n_ref = n_ref1, n_test = n_test1, n_held = nrow(held))
  if (error_2 >= 0.20) {
    stamp("S1.1 fails: the real data are not used")
  } else {
    # 3. S1.2: real data with both trees
    real <- as.data.frame(do.call(rbind, observed))[statistics]
    chosen <- predict(fit, real, ntree = ntree, ncores = cores)
    stamp("S1.2:", paste(sprintf("%s %s (%.2f)", rownames(real), chosen$model,
                                 chosen$probability), collapse = "; "))
    results$chosen <- data.frame(tree = rownames(real), model = chosen$model,
                                 probability = chosen$probability)
    agree <- chosen$model[1] == chosen$model[2]
    results$agree <- agree
    best <- as.character(chosen$model[1])

    # posteriors in the chosen model, Pyron and Feng
    params <- intersect(c("log10_q", "m", "log_d", "p_det", "turnover", "log_s_ratio", "f",
                          "log_d_asym", "log10_rho", "log_k"), attr(tables[[best]], "parameters"))
    pfit <- abc_fit(tables[[best]], parameters = params, statistics = statistics, ntree = ntree,
                    ncores = cores)
    posterior <- predict(pfit, real, ncores = cores)
    print(posterior, digits = 3)
    results$posterior <- posterior

    # 4. S1.3: posterior predictive check from the nearest runs of the chosen model
    tab <- as.data.frame(tables[[best]])
    tab <- tab[stats::complete.cases(tab[statistics]), ]
    scale <- vapply(statistics, function(s) stats::mad(tab[[s]]), 0)
    scale[scale == 0] <- 1
    z <- sweep(sweep(as.matrix(tab[statistics]), 2, unlist(real["pyron", ]), "-"), 2, scale, "/")
    near <- order(rowSums(z^2))[seq_len(n_ppc)]
    accepted <- tab[near, attr(tables[[best]], "parameters")]
    ppc <- future.apply::future_lapply(seq_len(n_ppc), function(i) {
      summarise_run(one_run(as.list(accepted[i, ]), NULL), NULL)
    }, future.seed = 6103)
    ppc <- do.call(rbind, lapply(ppc, function(x) x[statistics]))
    band <- apply(ppc, 2, stats::quantile, c(0.05, 0.95), na.rm = TRUE)
    outside <- unlist(real["pyron", ]) < band[1, ] | unlist(real["pyron", ]) > band[2, ]
    stamp("S1.3:", sum(outside), "of", length(statistics), "statistics outside 5-95%:",
          paste(statistics[outside], collapse = ", "))
    results$ppc <- list(band = band, outside = statistics[outside], accepted = accepted)
  }
  future::plan(future::sequential)
  results$date <- format(Sys.time(), "%Y-%m-%d %H:%M %Z", tz = "America/Campo_Grande")
  tmp <- paste0(output, ".tmp")
  saveRDS(results, tmp)
  file.rename(tmp, output)
  stamp("written", output)
}
