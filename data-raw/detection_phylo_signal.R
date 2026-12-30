# Question 4 of dev/perguntas-em-aberto.md: does imperfect detection create spurious phylogenetic
# clustering, and does it when the detectability of the species has phylogenetic signal?
#
# Purpose: the same simulated community is analysed as it is (truth) and as a survey records it, so
#   any difference comes from detection. Nothing here changes the package.
# Inputs:  none (all simulated).
# Outputs: data-raw/detection_phylo_signal.rds (rates, shifts, criteria). The tables per replicate
#   go to RUN_DIR, outside git; the seeds remake them.
# Run from the root of the package: MODE=check, pilot, run or criteria.
#
# DESIGN ----------------------------------------------------------------------------------------
# Community: simulate_metacommunity(), a new Yule tree (treeshapesim) and landscape per replicate.
#   small: 25 sites, 30 species. large: 100 sites, 60 species. 1000 replicates per cell.
# Assembly (3):
#   neutral      optima without signal (lambda 0), no interspecific competition. The tree carries no
#                information on the composition, so a rejection is an error. Neutral for the TREE:
#                the environment still filters the species.
#   filter       optima with lambda 1, no competition: true clustering.
#   competition  optima with lambda 0, competition stronger between close relatives.
# Detection: probability per INDIVIDUAL and visit, p_j = plogis(b + 1.5 z_j), presence if found in
#   any visit, so abundant species are easier to find. Closed population, no false positives.
#   Kinds (4): equal (sd 0); random (z without signal); half (lambda 0.5); signal (lambda 1).
#   Mean p 0.05 or 0.20, crossed with 1, 3 or 10 visits: 6 levels of effort.
#   The 24 surveys of a replicate see the same community.
# Indices: MPD and MNTD from presences, as mean SES over the sites with two or more species.
# Null models (199 draws):
#   tips_regional  species shuffled over the tips, pool = all the species of the tree.
#   tips_recorded  the same, pool = the species recorded at least once in the survey.
#   strata         candidate remedy: species recorded, shuffled only within classes of about 6
#                  species with similar recorded occupancy, so that a clade that is hard to find
#                  is exchanged only with species as rarely recorded.
#   swap           curveball of vegan: richness of sites and occupancy of species fixed. The other
#                  candidate, common in practice.
# Test: rank of the mean SES among the means of the null communities, each standardised by the same
#   centre and spread. One-sided at 0.05: lower tail = clustering, upper tail = overdispersion. The
#   community is the unit, so sites that share species do not count as independent.
# pcps_test(): p_max of the whole dissimilarity against the environment (199 permutations).
# node_test(): small size, neutral, p 0.05 and 3 visits only (999
#   permutations, and only the first 500 replicates, for its cost); error = any node with
#   Holm-adjusted p_max <= 0.05.
#
# CALIBRATION on TRUE communities only, before the criteria and without looking at any survey (60
#   communities of the large size per setting): with dispersal 0.05 and breadths N(10, 10) the filter
#   was detected in 0.15 (MPD) and 0.05 (MNTD) of them, so nothing could be compared with it. With
#   dispersal 0.002 and breadths N(5, 5), 0.75 and 0.90. Overdispersion under competition: 0.97 and
#   0.98 with inter_max 1, 0.53 and 0.32 with 0.5, so 1 was kept, at the price of poor sites (about
#   29 of the 60 species persist, 2 to 3 per site). In the neutral cell the swap null rejected
#   0.25 to 0.38 in EACH tail: it breaks the co-occurrence that the environment creates, which the
#   test then reads as phylogenetic structure. So swap is known to fail C5a, and strata was added.
#
# CRITERIA, set before any run ------------------------------------------------------------------
# With 1000 replicates the standard error of a rate of 0.05 is 0.007. A rate is acceptable up to
# 0.07. Spurious clustering is relevant from 0.10, twice the nominal rate. "Rate" is the rate of
# rejection in the lower tail. Each criterion is evaluated per index.
# C0 control. True communities, neutral, tips_regional and tips_recorded: rate <= 0.07 in both sizes.
#    If it fails, C1 to C4 are not interpreted.
# C1 imperfect detection alone. Kinds equal and random, neutral, both tips nulls, both sizes: rate
#    <= 0.07 in at least 95% of the cells and never above 0.10. Expected by construction, since the
#    species stay exchangeable; a failure would point to an error in the code.
# C2 main question. Kind signal, neutral, large: detection with signal creates spurious clustering if
#    the rate is >= 0.10 in at least 3 of the 6 levels of effort. Separately for the two tips nulls.
# C3 size of the effect. Mean of (SES recorded - SES true) with kind signal, neutral, large, over
#    (mean true SES with filter - mean true SES with neutral), tips_recorded: detection imitates
#    filtering in a relevant degree if the ratio is >= 0.25 in at least 3 of the 6 levels of effort.
#    Not evaluated if the true filter does not lower the SES (rate of filter < 0.50).
# C4 effort. For each mean p, the smallest number of visits with rate <= 0.07 (kind signal, neutral,
#    large), or none up to 10.
# C5 remedy, for strata and for swap, kind signal, large. It solves the problem if (a) neutral: rate
#    <= 0.07 in the true communities and in at least 5 of the 6 levels of effort, never above 0.10;
#    and (b) filter: rate in the true communities >= 0.50, and at least 0.80 of it kept in at least 3
#    of 6.
# C6 masking. Detection with signal hides overdispersion if, in competition, large, tips_recorded, the
#    rate of the upper tail falls by 0.10 or more from the true communities in at least 3 of 6. Not
#    evaluated if the rate in the true communities is < 0.50.
# C7 tests against the environment. pcps_test(), kind signal, neutral: rate <= 0.07 in the 12 cells of
#    effort and size. node_test(), its one cell: <= 0.07.
# Reported without a criterion: kind half; the two-sided one-sample t test of the SES over sites and
#    the share of sites with SES < -1.96, both common in practice; the share of the species and of
#    the occurrences recorded; the filter and competition cells of everything else.
#
# LIMITS KNOWN BEFOREHAND: detectability differs among species but not among sites; the survey is a
# single season; one strength of variation (sd 1.5), one dispersal rate, Yule trees; the swap null
# has fixed margins of the RECORDED matrix, itself subject to error.

# RUN LOG 2026-12-29 22:10 America/Campo_Grande, pilot (6 replicates per cell, seed 20261229): 1.4 min on
# 12 cores, no chunk failed, about 4 h expected for the full run. SES as in summary_stats(). Used for
# the cost and for failures only; the criteria did not change after it. pcps_test() and node_test()
# refuse empty sites (up to 6% of the sites with little effort), which leave only those two tests.
#
# PRECEDENT OF strata, found on 2026-12-30, after the run: it is a variant of null model 1a of Hardy
# (2008, J. Ecol. 96: 914-926, 10.1111/j.1365-2745.2008.01421.x), resamp.1a() in spacodiR, which
# permutes species within classes of abundance. Lososova et al. (2015, J. Veg. Sci. 26: 1080-1089,
# 10.1111/jvs.12308) used it with occurrence frequencies. Hardy sets the classes by a ratio of
# maximum to minimum (3 in his simulations, 4 in his example) and advises moving the limits from one
# permutation to the next; here each class has about 6 species. His model 1a was not exact for the
# mean MPD over sites (his Table 4). The header called it "ours" before.
#
# RUN LOG 2026-12-30 01:07 America/Campo_Grande, full run (1000 replicates per cell): 176.8 min on 12
# cores, 600 of 600 chunks, none failed. C0, C1 and C7 pass. C2 not met: spurious clustering with
# signal in detection only at low effort (MPD, tips_recorded: 0.227, 0.137, 0.087 for p 0.05 and
# 1, 3, 10 visits; 0.089, 0.072, 0.059 for p 0.20). C3 not met (ratio at most 0.166). C5: strata
# solves it, swap does not. C6 not met. With little effort in the small size, 178 of 1000 surveys of
# the competition cell had too few species for any test. Table in detection_phylo_signal.rds.

# ⚙️ Settings ------------------------------------------------------------------------------------
# =================================================================================================
MODE <- Sys.getenv("MODE", "check")
CORES <- as.integer(Sys.getenv("CORES", "12"))
REPS <- as.integer(Sys.getenv("REPS", if (MODE == "pilot") "12" else "1000"))
RUN_DIR <- Sys.getenv("RUN_DIR", "data-raw/detection_phylo_signal_run")
SEED <- if (MODE == "pilot") 20261229L else 20261231L # the pilot shares no replicate with the run
CHUNK <- if (MODE == "pilot") 1L else 10L        # replicates per saved file; files already written are skipped on a rerun
N_NULL <- 199L      # draws of each null
N_NODE <- 999L      # node_test() needs more: Holm over 29 nodes
NODE_REPS <- 500L   # replicates with node_test()
SD_LOGIT <- 1.5     # variation of detectability among species
DISPERSAL <- 0.002
BREADTH <- 5        # mean and standard deviation of the niche breadths; environment from 0 to 100
STEPS <- 200L
INTER_MAX <- 1      # upper limit of the competition between species, before scaling
sizes <- list(small = c(side = 5, species = 30), large = c(side = 10, species = 60))
assemblies <- c("neutral", "filter", "competition")
kinds <- list(equal = c(sd = 0, lambda = 0), random = c(sd = SD_LOGIT, lambda = 0),
              half = c(sd = SD_LOGIT, lambda = 0.5), signal = c(sd = SD_LOGIT, lambda = 1))
means <- c(0.05, 0.20)
visits <- c(1, 3, 10)

suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE, warn = -1) # warnings: species of the tree absent from a survey
stamp <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), ..., "\n")
}

# 🧮 Statistics of one matrix --------------------------------------------------------------------
# =================================================================================================
# index values: one row per site, first column observed, the others the null draws
summarise_index <- function(values, index, null) {
  values <- values[is.finite(values[, 1]), , drop = FALSE]
  empty <- data.frame(null, index, ses = NA, p_low = NA, p_high = NA, p_t = NA, low_sites = NA)
  if (nrow(values) == 0) return(empty)
  # SES as in picante and summary_stats(): centre and spread of the null only
  spread <- apply(values[, -1, drop = FALSE], 1, stats::sd)
  centre <- rowMeans(values[, -1, drop = FALSE])
  use <- spread > sqrt(.Machine$double.eps) * abs(centre)
  if (!any(use)) return(empty)
  ses <- ((values[, 1] - centre) / spread)[use]
  # the test standardises observed and null draws alike, which keeps them exchangeable
  pooled <- values[use, , drop = FALSE]
  score <- colMeans((pooled - rowMeans(pooled)) / apply(pooled, 1, stats::sd))
  tol <- 1e-9
  data.frame(null, index, ses = mean(ses), p_low = mean(score <= score[1] + tol),
             p_high = mean(score >= score[1] - tol),
             p_t = if (sum(use) > 2 && stats::sd(ses) > 0) stats::t.test(ses)$p.value else NA,
             low_sites = mean(ses < -1.96))
}

tips_null <- function(presence, distances, null, draw = function() sample.int(ncol(presence))) {
  used <- which(colSums(presence) > 0)
  observed <- presence[, used, drop = FALSE]
  mpd <- mntd <- matrix(NA_real_, nrow(presence), N_NULL + 1)
  for (r in seq_len(N_NULL + 1)) {
    moved <- if (r == 1) used else draw()[used]
    d <- distances[moved, moved, drop = FALSE]
    mpd[, r] <- mean_pairwise(observed, d)
    mntd[, r] <- mean_nearest(observed, d)
  }
  rbind(summarise_index(mpd, "mpd", null), summarise_index(mntd, "mntd", null))
}

strata_null <- function(presence, distances) {
  occupancy <- colSums(presence)
  order_of <- order(occupancy, stats::runif(length(occupancy))) # ties at random
  n_class <- max(1, round(length(occupancy) / 6))
  class_of <- integer(length(occupancy))
  class_of[order_of] <- ceiling(seq_along(order_of) * n_class / length(order_of))
  members <- split(seq_along(occupancy), class_of)
  tips_null(presence, distances, "strata", function() {
    moved <- seq_along(occupancy)
    for (m in members) moved[m] <- m[sample.int(length(m))]
    moved
  })
}

swap_null <- function(presence, distances) {
  observed <- presence[rowSums(presence) > 1, colSums(presence) > 0, drop = FALSE]
  observed <- observed[, colSums(observed) > 0, drop = FALSE]
  d <- distances[colnames(observed), colnames(observed)]
  draws <- stats::simulate(vegan::nullmodel(observed, "curveball"), nsim = N_NULL,
                           burnin = 5000, thin = 2000)
  mpd <- mntd <- matrix(NA_real_, nrow(observed), N_NULL + 1)
  for (r in seq_len(N_NULL + 1)) {
    m <- if (r == 1) observed else matrix(draws[, , r - 1], nrow(observed))
    mpd[, r] <- mean_pairwise(m, d)
    mntd[, r] <- mean_nearest(m, d)
  }
  rbind(summarise_index(mpd, "mpd", "swap"), summarise_index(mntd, "mntd", "swap"))
}

row_of <- function(null, index, p) {
  data.frame(null, index, ses = NA, p_low = p, p_high = NA, p_t = NA, low_sites = NA)
}

analyse <- function(presence, tree, distances, env, truth, node) {
  recorded <- presence[, colSums(presence) > 0, drop = FALSE]
  out <- if (ncol(recorded) < 5 || sum(rowSums(recorded) > 1) < 5) {
    row_of("none", "too_few", NA) # kept and counted, never dropped in silence
  } else {
    d <- distances[colnames(recorded), colnames(recorded)]
    # these two tests need at least one species per site; empty sites leave and are counted
    filled <- rowSums(recorded) > 0
    comm <- recorded[filled, , drop = FALSE]
    pcps <- tryCatch(pcps_test(comm, tree, env[filled], axes = 1, n_perm = N_NULL)$tests$p_max[1],
                     error = function(e) NA_real_)
    nodes <- if (node) tryCatch({
      kept <- ape::keep.tip(tree, colnames(recorded))
      p <- node_test(comm, node_contrasts(kept), env[filled], n_perm = N_NODE)$nodes$p_max
      min(stats::p.adjust(p, "holm"), na.rm = TRUE)
    }, error = function(e) NA_real_)
    rbind(tips_null(presence, distances, "tips_regional"), tips_null(recorded, d, "tips_recorded"),
          strata_null(recorded, d), swap_null(recorded, distances), row_of("site_species", "pcps", pcps),
          if (node) row_of("site_species", "node", nodes))
  }
  out$species <- ncol(recorded) / sum(colSums(truth) > 0)
  out$occurrences <- sum(presence) / sum(truth)
  out$empty_sites <- mean(rowSums(presence) == 0)
  out
}

# 🌱 One replicate: a community, the truth and its 24 surveys ------------------------------------
# =================================================================================================
make_community <- function(size, assembly) {
  n <- sizes[[size]]
  tree <- treeshapesim::sim_tree_shape(n[["species"]])
  traits <- species_traits(tree, lambda = if (assembly == "filter") 1 else 0,
                           sigma_mean = BREADTH, sigma_sd = BREADTH)
  alpha <- if (assembly == "competition") {
    competition_matrix(tree, "phylo", inter_max = INTER_MAX)
  } else competition_matrix(tree, "none")
  sim <- simulate_metacommunity(landscape_grid(n[["side"]]), traits, alpha,
                                dispersal = DISPERSAL, n_steps = STEPS)
  list(tree = tree, data = as_mc_data(sim))
}

one_replicate <- function(size, assembly, rep) {
  cell <- (match(size, names(sizes)) - 1) * length(assemblies) + match(assembly, assemblies)
  set.seed(SEED + 100000L * cell + rep)
  made <- make_community(size, assembly)
  data <- made$data
  truth <- (data$comm > 0) * 1
  distances <- ape::cophenetic.phylo(made$tree)[colnames(truth), colnames(truth)]
  env <- data$env[[1]]
  with_node <- size == "small" && assembly == "neutral" && rep <= NODE_REPS
  look <- function(presence, kind, mean, visits) {
    node <- with_node && (kind == "none" || (mean == 0.05 && visits == 3))
    data.frame(size, assembly, rep, kind, mean, visits,
               analyse(presence, made$tree, distances, env, truth, node))
  }
  out <- list(look(truth, "none", NA, NA))
  for (kind in names(kinds)) for (m in means) {
    p <- phylo_probabilities(made$tree, m, sd = kinds[[kind]][["sd"]],
                             lambda = kinds[[kind]][["lambda"]])
    for (v in visits) {
      seen <- observe_detection(data, p, visits = v, record = "presence")$comm
      out[[length(out) + 1]] <- look((seen > 0) * 1, kind, m, v)
    }
  }
  do.call(rbind, out)
}

# 🔎 Checks --------------------------------------------------------------------------------------
# =================================================================================================
if (MODE == "check") {
  set.seed(1)
  made <- make_community("small", "filter")
  truth <- (made$data$comm > 0) * 1
  distances <- ape::cophenetic.phylo(made$tree)[colnames(truth), colnames(truth)]
  stopifnot(identical(rownames(distances), colnames(truth)))
  set.seed(2)
  mine <- tips_null(truth, distances, "x")$ses
  set.seed(2)
  # the first pass of tips_null() is the observed one and draws nothing, so the shuffles match
  package <- summary_stats(truth, tree = made$tree, n_null = N_NULL)[c("ses_mpd", "ses_mntd")]
  stamp("🔎 SES here and in summary_stats():", format(mine), "|", format(package))
  stopifnot(isTRUE(all.equal(mine, unname(package))))
  # surveys only lose species, and almost none with p near 1
  p <- phylo_probabilities(made$tree, 0.05, sd = 1.5)
  seen <- observe_detection(made$data, p, visits = 1, record = "presence")$comm
  stopifnot(all((seen > 0) <= truth), abs(mean(p) - 0.05) < 1e-6)
  all_seen <- observe_detection(made$data, 1, visits = 1, record = "presence")$comm
  stopifnot(all((all_seen > 0) == truth))
  # the swap keeps both margins
  m <- truth[rowSums(truth) > 1, colSums(truth) > 0]
  draw <- stats::simulate(vegan::nullmodel(m, "curveball"), nsim = 2, burnin = 5000, thin = 2000)[, , 2]
  stopifnot(all(rowSums(draw) == rowSums(m)), all(colSums(draw) == colSums(m)))
  for (size in "small") for (assembly in assemblies) {
    took <- system.time(x <- one_replicate(size, assembly, 1))[["elapsed"]]
    stamp("⏱️", size, assembly, round(took, 1), "s; NA in p_low:", sum(is.na(x$p_low)), "of", nrow(x))
  }
}

# 🏃 Pilot and full run --------------------------------------------------------------------------
# =================================================================================================
if (MODE %in% c("pilot", "run")) {
  dir.create(RUN_DIR, showWarnings = FALSE)
  jobs <- expand.grid(start = seq(1, REPS, by = CHUNK), assembly = assemblies, size = names(sizes),
                      stringsAsFactors = FALSE)
  # in order of replicate, so that an interrupted run is balanced over the cells; large ones first
  jobs <- jobs[order(jobs$start, jobs$size != "large"), ]
  jobs$file <- file.path(RUN_DIR, sprintf("%s_%s_%s_%04d.rds", MODE, jobs$size, jobs$assembly,
                                          jobs$start))
  todo <- jobs[!file.exists(jobs$file), ]
  stamp("🏃", MODE, ":", nrow(todo), "of", nrow(jobs), "chunks to do on", CORES, "cores")
  began <- Sys.time()
  status <- parallel::mclapply(seq_len(nrow(todo)), function(i) {
    tools::psnice(value = 10)
    job <- todo[i, ]
    tryCatch({
      reps <- job$start:min(job$start + CHUNK - 1L, REPS)
      out <- do.call(rbind, lapply(reps, function(r) one_replicate(job$size, job$assembly, r)))
      saveRDS(out, paste0(job$file, ".tmp"))
      file.rename(paste0(job$file, ".tmp"), job$file)
      passed <- as.numeric(difftime(Sys.time(), began, units = "mins"))
      stamp("✅", basename(job$file), "| chunk", i, "of", nrow(todo), "| min left ~",
            round(passed / i * (nrow(todo) - i)))
      "ok"
    }, error = function(e) {
      stamp("❌", basename(job$file), conditionMessage(e))
      conditionMessage(e)
    })
  }, mc.cores = CORES, mc.preschedule = FALSE)
  bad <- !vapply(status, identical, logical(1), "ok")
  stamp("🏁 done in", round(as.numeric(difftime(Sys.time(), began, units = "mins")), 1),
        "min; chunks that failed:", sum(bad))
}

# 📏 Criteria ------------------------------------------------------------------------------------
# =================================================================================================
if (MODE == "criteria") {
  prefix <- Sys.getenv("PREFIX", "run")
  files <- list.files(RUN_DIR, paste0("^", prefix, "_.*rds$"), full.names = TRUE)
  x <- dplyr::bind_rows(lapply(files, readRDS))
  stopifnot(!anyDuplicated(x[c("size", "assembly", "rep", "kind", "mean", "visits", "null", "index")]))
  key <- c("size", "assembly", "kind", "mean", "visits", "null", "index")
  rates <- x |>
    dplyr::group_by(dplyr::across(dplyr::all_of(key))) |>
    dplyr::summarise(n = dplyr::n(), n_missing = sum(is.na(p_low)), ses = mean(ses, na.rm = TRUE),
                     low = mean(p_low <= 0.05, na.rm = TRUE), high = mean(p_high <= 0.05, na.rm = TRUE),
                     t_low = mean(p_t <= 0.05, na.rm = TRUE), low_sites = mean(low_sites, na.rm = TRUE),
                     species = mean(species), occurrences = mean(occurrences),
                     empty_sites = mean(empty_sites), .groups = "drop") |>
    dplyr::mutate(se_low = sqrt(low * (1 - low) / (n - n_missing)))
  pick <- function(size, assembly, kind, null, index) {
    rates[rates$size == size & rates$assembly == assembly & rates$kind == kind &
            rates$null == null & rates$index == index, ]
  }
  tips <- c("tips_regional", "tips_recorded")
  verdict <- function(id, index, null, value, limit, pass) {
    data.frame(id, index, null, value = paste(round(value, 3), collapse = " "), limit, pass)
  }
  out <- list()
  for (i in c("mpd", "mntd")) {
    for (nl in tips) {
      v <- sapply(names(sizes), function(s) pick(s, "neutral", "none", nl, i)$low)
      out[[length(out) + 1]] <- verdict("C0", i, nl, v, "<= 0.07, both sizes", all(v <= 0.07))
    }
    v <- unlist(lapply(names(sizes), function(s) lapply(tips, function(nl) {
      c(pick(s, "neutral", "equal", nl, i)$low, pick(s, "neutral", "random", nl, i)$low)
    })))
    out[[length(out) + 1]] <- verdict("C1", i, "tips, max and share <= 0.07",
                                      c(max(v), mean(v <= 0.07)), "<= 0.10 and >= 0.95",
                                      max(v) <= 0.10 && mean(v <= 0.07) >= 0.95)
    for (nl in tips) {
      v <- pick("large", "neutral", "signal", nl, i)$low
      out[[length(out) + 1]] <- verdict("C2", i, nl, v, "spurious if >= 0.10 in 3 of 6", sum(v >= 0.10) >= 3)
    }
    base <- pick("large", "neutral", "none", "tips_recorded", i)
    filter <- pick("large", "filter", "none", "tips_recorded", i)
    v <- (pick("large", "neutral", "signal", "tips_recorded", i)$ses - base$ses) / (filter$ses - base$ses)
    out[[length(out) + 1]] <- verdict("C3", i, "tips_recorded", v, "imitates if >= 0.25 in 3 of 6",
                                      if (filter$low < 0.50) NA else sum(v >= 0.25) >= 3)
    for (nl in tips) for (m in means) {
      cell <- pick("large", "neutral", "signal", nl, i)
      cell <- cell[cell$mean == m, ]
      enough <- cell$visits[cell$low <= 0.07]
      out[[length(out) + 1]] <- verdict(paste0("C4 p=", m), i, nl, if (length(enough)) min(enough) else NA,
                                        "fewest visits with <= 0.07", length(enough) > 0)
    }
    for (nl in c("strata", "swap")) {
      true_n <- pick("large", "neutral", "none", nl, i)$low
      v <- pick("large", "neutral", "signal", nl, i)$low
      out[[length(out) + 1]] <- verdict("C5a", i, nl, c(true_n, v), "true and 5 of 6 <= 0.07, max 0.10",
                                        true_n <= 0.07 && sum(v <= 0.07) >= 5 && max(v) <= 0.10)
      true_f <- pick("large", "filter", "none", nl, i)$low
      v <- pick("large", "filter", "signal", nl, i)$low
      out[[length(out) + 1]] <- verdict("C5b", i, nl, c(true_f, v), "true >= 0.50; 0.80 of it in 3 of 6",
                                        true_f >= 0.50 && sum(v >= 0.80 * true_f) >= 3)
    }
    true_c <- pick("large", "competition", "none", "tips_recorded", i)$high
    v <- pick("large", "competition", "signal", "tips_recorded", i)$high
    out[[length(out) + 1]] <- verdict("C6", i, "tips_recorded", c(true_c, v), "hides if it falls 0.10 in 3 of 6",
                                      if (true_c < 0.50) NA else sum(true_c - v >= 0.10) >= 3)
  }
  v <- unlist(lapply(names(sizes), function(s) pick(s, "neutral", "signal", "site_species", "pcps")$low))
  out[[length(out) + 1]] <- verdict("C7", "pcps", "site_species", v, "<= 0.07 in the 12", all(v <= 0.07))
  v <- pick("small", "neutral", "signal", "site_species", "node")$low
  out[[length(out) + 1]] <- verdict("C7", "node", "site_species", v, "<= 0.07", all(v <= 0.07))
  criteria <- do.call(rbind, out)
  stamp("📏", length(files), "files,", nrow(x), "rows; rows without a test:", sum(is.na(x$p_low)))
  print(criteria, right = FALSE)
  if (prefix == "run") {
    saveRDS(list(rates = rates, criteria = criteria,
                 settings = list(reps = REPS, n_null = N_NULL, n_node = N_NODE, sd_logit = SD_LOGIT,
                                 dispersal = DISPERSAL, breadth = BREADTH, inter_max = INTER_MAX,
                                 steps = STEPS, seed = SEED, sizes = sizes, kinds = kinds)),
            "data-raw/detection_phylo_signal.rds")
  }
}
