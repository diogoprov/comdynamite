# Question 23 of dev/perguntas-em-aberto.md: does DAMOCLES, fitted to a metacommunity with
# endogenous speciation, recover the true rates of local colonisation and extinction?
#
# Inputs: none (every metacommunity is simulated here). Outputs: one file per replicate in
# JOBS (not versioned) and data-raw/q23_evolving_rates.rds. Run from the root of the package:
#   PILOT=1 Rscript data-raw/q23_evolving_rates.R   # cost and failures only, other seeds
#   CORES=16 Rscript data-raw/q23_evolving_rates.R
# Finished replicates are skipped on a rerun; empty JOBS to start again.
#
# DESIGN (fixed before any DAMOCLES fit to these simulations). The settings of the scenarios
# were chosen by looking only at the number of species, the turnover and the run time.
# * simulate_evolving_metacommunity(): 30 sites, one ancestor, 500 generations. The replicate
#   is the metacommunity: 200 per cell. A run is accepted with 30 to 250 extant species, and
#   redrawn otherwise (the number of draws is kept), so results hold for trees of that size.
# * Scenarios, each adding departures from the assumptions of DAMOCLES:
#     base    random fission, sites equally connected, no competition, no niche. Departures:
#             colonisation grows with occupancy, regional survival, hidden speciation, demography
#     space   base + limited dispersal in space, fission by distance
#     compet  base + competition that falls with phylogenetic distance
#     niche   base + environmental filtering with an evolving optimum
#     point   base with point mutation (mother and daughter share the site of origin)
#     geo     space, with speciation by isolation: it depends on colonisation and extinction
#     full    geo + compet + niche
#   base to point at three levels of turnover (slow, medium, fast); geo and full only at the
#   medium one, because at the others the trees fall outside the accepted sizes. 17 cells.
# * True rates, from `ranges` (every change of presence by generation): colonisations per
#   absent site-generation and extinctions per present site-generation, turned into rates of
#   a two-state process in continuous time, in the units of the branches (generations). Sites
#   passed on at speciation are neither events nor exposure. Versions:
#     tree (primary)  lineages on the reconstructed tree, while on it, since the crown
#     all             every lineage since the start, extinct ones included
#     effective       tree, plus as losses the sites passed to lineages that left no species
#     lag             tree, from presences H/20 generations apart (H, height of the tree):
#                     without the short-lived populations that a rate per generation counts
# * Fits of damocles_fit(), root = "both": 10 sites drawn at random with shared rates and
#   sympatry = 0 (primary); the same with sympatry estimated; one site. The sites of a
#   metacommunity are not independent, so replicates, not sites, give all the summaries.
# * Positive control: simulate_damocles() on the same tree with the `tree` rates and 10
#   independent sites, fitted in the same way. It separates lack of information in the tree
#   from violation of the model.
# * damocles_test() on the single site (199 null communities, estimated rates).
#
# CRITERIA (per cell; estimates outside 1e-3 to 1e3 per tree height count as failures to
# recover, not as missing)
#   Q0 informative: in the control, the median of estimate / true rate is between 0.8 and 1.25
#      and at least 70% of the replicates are within a factor of 2. A rate that fails Q0 in
#      a cell is "not informative" there and does not enter Q1.
#   Q1 recovers the rate: the same two conditions in the metacommunities (`tree` rates).
#   Q2 recovers the balance: median absolute error of gamma / (gamma + mu) at most 0.10.
#   Q3 "bears some relationship to the real process": Spearman correlation between estimated
#      and true rates per tree height, all cells pooled, at least 0.8, for each rate.
#   Q4 95% profile intervals hold the true rate in at least 90% of replicates (one site and
#      ten sites), judged where the control reaches 90%.
#   Q5 the MPD and MNTD tests of damocles_test() reject at most 10% (two-sided, 5% nominal) in
#      the cells without competition or niche (base, space, point, geo).
#   ANSWER: "yes" if Q1 holds for both rates in at least 80% of the cells informative for that
#   rate; "only the balance" if not, but Q2 holds in at least 80% of the cells; otherwise
#   "no". With fewer than 5 informative cells for a rate, that rate is left undecided.
#   Secondary, without criteria: the other versions of the true rate, estimated sympatry
#   against the realised one, and differences between scenarios of the same turnover.
suppressMessages(devtools::load_all(".", quiet = TRUE))

# Settings ----
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "16"))
reps <- as.integer(Sys.getenv("REPS", if (pilot) "2" else "200"))
jobs_dir <- Sys.getenv("JOBS", if (pilot) "data-raw/q23_jobs_pilot" else "data-raw/q23_jobs")
seed0 <- if (pilot) 99e6 else 23e6  # the pilot never shares a seed with the study
n_sites <- 30
n_steps <- 500
n_fit <- 10
size_range <- c(30, 250)
max_draws <- 60
n_null <- 199
lag_share <- 1 / 20
levels_turnover <- data.frame(turnover = c("slow", "medium", "fast"),
                              dispersal = c(3e-4, 5e-4, 1.2e-3),
                              extirpation = c(0.002, 0.006, 0.02))
cells <- rbind(expand.grid(turnover = levels_turnover$turnover,
                           scenario = c("base", "space", "compet", "niche", "point"),
                           stringsAsFactors = FALSE),
               data.frame(turnover = "medium", scenario = c("geo", "full")))
cells <- cbind(cells, levels_turnover[match(cells$turnover, levels_turnover$turnover), -1])

# Simulation ----
simulate_cell <- function(cell) {
  spatial <- cell$scenario %in% c("space", "geo", "full")
  niche <- cell$scenario %in% c("niche", "full")
  env <- if (niche) stats::runif(n_sites, 0, 100) else rep(50, n_sites)
  land <- if (spatial) {
    landscape_points(cbind(stats::runif(n_sites), stats::runif(n_sites)), env = env,
                     disp_scale = 0.2)
  } else {
    landscape_implicit(n_sites)  # its random environment is the filter only with a niche
  }
  # a niche so wide that growth does not depend on the environment, unless there is a filter
  ancestor <- data.frame(optimum = 50, sigma = if (niche) 25 else 1e4, r_max = 5,
                         row.names = "sp1")
  speciation <- if (cell$scenario %in% c("geo", "full")) {
    speciation_control("geographic", threshold = 100, migration_min = 0.1 * cell$dispersal)
  } else if (cell$scenario == "point") {
    # about 0.01 per species per generation, with 72 individuals in each of 15 sites
    speciation_control("point", rate = 0.01 / (72 * 15))
  } else {
    speciation_control("fission", rate = 0.01, partition = if (spatial) "spatial" else "random")
  }
  simulate_evolving_metacommunity(
    land, ancestor, speciation,
    evolution = if (niche) evolution_control(genetic_var = 20, ne_ratio = 0.5),
    dispersal = cell$dispersal, extirpation = cell$extirpation, n_steps = n_steps,
    competition = if (cell$scenario %in% c("compet", "full")) "phylo" else "none",
    inter_max = 1, inter_min = 0.25, max_species = 1000)
}

# True rates ----
# probabilities of change over `span` generations as rates of a two-state process
as_rates <- function(colonised, absent, lost, present, span = 1) {
  p <- c(gamma = colonised / absent, mu = lost / present)
  total <- sum(p)
  if (!is.finite(total) || total >= 1) return(c(gamma = NA_real_, mu = NA_real_))
  if (total == 0) return(p)
  p * -log1p(-total) / total / span
}

true_rates <- function(sim) {
  sp <- sim$species
  end <- sim$generations
  height <- max(ape::node.depth.edgelength(sim$tree))
  crown <- round(end - height)
  # presence of each lineage by site (rows) and generation (columns, from 0)
  presence <- lapply(split(sim$ranges, factor(sim$ranges$lineage, sp$species)), function(r) {
    change <- matrix(0L, n_sites, end + 1)
    change[cbind(r$site, r$generation + 1)] <- ifelse(r$present, 1L, -1L)
    t(apply(change, 1, cumsum)) == 1
  })
  # last generation of each lineage on the reconstructed tree: the end if it is extant, or
  # the birth of its last daughter that is itself on the tree (daughters come after mothers)
  stop_at <- ifelse(sp$fate == "extant", end, -Inf)
  parent <- match(sp$parent, sp$species)
  for (i in rev(seq_len(nrow(sp)))) {
    if (!is.na(parent[i]) && stop_at[i] > -Inf) {
      stop_at[parent[i]] <- max(stop_at[parent[i]], sp$birth[i])
    }
  }
  lag <- max(1, round(height * lag_share))
  count <- function(i, from, to, on_tree) {
    out <- stats::setNames(numeric(9), c("col", "abs", "ext", "pre", "hidden",
                                         "l_col", "l_abs", "l_ext", "l_pre"))
    if (to <= from) return(out)
    x <- presence[[i]]
    was <- x[, (from + 1):to, drop = FALSE]
    now <- x[, (from + 2):(to + 1), drop = FALSE]
    given <- hidden <- matrix(FALSE, nrow(was), ncol(was))
    for (d in which(parent == i & sp$birth > from & sp$birth <= to)) {
      g <- sp$birth[d]
      sites <- presence[[d]][, g + 1] & !now[, g - from]
      given[sites, g - from] <- TRUE
      if (stop_at[d] == -Inf) hidden[sites & was[, g - from], g - from] <- TRUE
      # the mother leaves the tree here: what it kept is lost to the branch that goes on
    }
    if (on_tree && sp$fate[i] != "extant") {
      heirs <- which(parent == i & sp$birth == to & stop_at > -Inf)
      kept <- Reduce(`|`, lapply(heirs, function(d) presence[[d]][, to + 1]))
      hidden[, to - from] <- hidden[, to - from] | (was[, to - from] & now[, to - from] & !kept)
    }
    out[1:5] <- c(sum(now & !was), sum(!was & !given), sum(was & !now & !given), sum(was & !given),
                  sum(hidden))
    at <- seq(from, to, by = lag)
    if (length(at) > 1) {
      a <- x[, at[-length(at)] + 1, drop = FALSE]
      b <- x[, at[-1] + 1, drop = FALSE]
      out[6:9] <- c(sum(b & !a), sum(!a), sum(a & !b), sum(a))
    }
    out
  }
  idx <- seq_len(nrow(sp))
  tree <- rowSums(vapply(idx[stop_at > -Inf], function(i) {
    count(i, max(sp$birth[i], crown), stop_at[i], TRUE)
  }, numeric(9)))
  all <- rowSums(vapply(idx, function(i) count(i, sp$birth[i], sp$end[i], FALSE), numeric(9)))
  # speciations on the tree: of the sites of the mother, the share kept by mother and daughter
  born <- which(stop_at > -Inf & !is.na(parent) & sp$birth > crown)
  shared <- vapply(born, function(d) {
    g <- sp$birth[d]
    mother <- presence[[parent[d]]]
    c(sum(mother[, g + 1] & presence[[d]][, g + 1] & mother[, g]), sum(mother[, g]))
  }, numeric(2))
  one <- function(k, prefix) {
    stats::setNames(as_rates(k[["col"]], k[["abs"]], k[["ext"]], k[["pre"]]),
                    paste0(c("gamma_", "mu_"), prefix))
  }
  effective <- as_rates(tree[["col"]], tree[["abs"]], tree[["ext"]] + tree[["hidden"]],
                        tree[["pre"]] + tree[["hidden"]])
  lagged <- as_rates(tree[["l_col"]], tree[["l_abs"]], tree[["l_ext"]], tree[["l_pre"]], lag)
  list(rates = c(one(tree, "tree"), one(all, "all"),
                 gamma_effective = effective[["gamma"]], mu_effective = effective[["mu"]],
                 gamma_lag = lagged[["gamma"]], mu_lag = lagged[["mu"]],
                 sympatry_true = sum(shared[1, ]) / sum(shared[2, ])),
       counts = rbind(tree = tree, all = all), height = height, crown = crown)
}

# Fits ----
fit_one <- function(comm, tree, label, sympatry = 0, interval = TRUE) {
  fit <- damocles_fit(comm, tree, shared = nrow(comm) > 1, sympatry = sympatry)
  out <- data.frame(fit = label, gamma = fit$gamma[1], mu = fit$mu[1],
                    sympatry = fit$sympatry[1], convergence = fit$convergence[1],
                    gamma_low = NA_real_, gamma_high = NA_real_, mu_low = NA_real_,
                    mu_high = NA_real_)
  if (interval) {
    ci <- as.data.frame(confint(fit))
    for (p in c("gamma", "mu")) {
      out[paste0(p, c("_low", "_high"))] <- ci[ci$parameter == p, c("lower", "upper")]
    }
  }
  out
}

run_job <- function(cell_id, rep) {
  file <- file.path(jobs_dir, sprintf("c%02d_r%03d.rds", cell_id, rep))
  if (file.exists(file)) return(invisible("done"))
  cell <- cells[cell_id, ]
  set.seed(seed0 + 1000 * cell_id + rep)
  started <- proc.time()[["elapsed"]]
  out <- tryCatch({
    failed <- character(0)
    for (draw in seq_len(max_draws)) {
      # a run beyond `max_species` is a rejected draw; any other error stops the replicate
      sim <- tryCatch(simulate_cell(cell), error = function(e) {
        if (!grepl("max_species", conditionMessage(e))) stop(e)
        NULL
      })
      n <- if (is.null(sim)) Inf else ncol(sim$abundance)
      if (n >= size_range[1] && n <= size_range[2]) break
      sim <- NULL
    }
    if (is.null(sim)) stop("no accepted tree in ", max_draws, " draws")
    t_sim <- proc.time()[["elapsed"]] - started
    truth <- true_rates(sim)
    tree <- sim$tree
    tree$root.edge <- NULL  # the model starts at the crown, as for an empirical tree
    sites <- sample(n_sites, n_fit)
    comm <- (sim$abundance[sites, , drop = FALSE] > 0) * 1
    rownames(comm) <- paste0("s", sites)
    control <- simulate_damocles(tree, truth$rates[["gamma_tree"]], truth$rates[["mu_tree"]],
                                 n = n_fit)
    one <- comm[1, , drop = FALSE]
    fits <- rbind(fit_one(comm, tree, "ten"),
                  fit_one(comm, tree, "ten_sympatry", sympatry = NULL, interval = FALSE),
                  fit_one(one, tree, "one"),
                  fit_one(control, tree, "control_ten"),
                  fit_one(control[1, , drop = FALSE], tree, "control_one"))
    # the test needs two species in the site
    test <- if (sum(one) >= 2 && sum(one) < ncol(one)) {
      as.data.frame(damocles_test(one, tree, n_sim = n_null))
    }
    list(cell = cell, rep = rep, draws = draw, species = ncol(comm), truth = truth,
         richness = rowSums(comm), occupancy = colSums(sim$abundance > 0), fits = fits,
         test = test, seconds_sim = t_sim, error = NA_character_)
  }, error = function(e) list(cell = cell, rep = rep, error = conditionMessage(e)))
  out$seconds <- proc.time()[["elapsed"]] - started
  temp <- paste0(file, ".tmp")
  saveRDS(out, temp)
  file.rename(temp, file)
  invisible("run")
}

# Criteria ----
# the criteria of the header; `x` are the replicates without error
evaluate <- function(x) {
  long <- do.call(rbind, lapply(x, function(r) {
    h <- r$truth$height
    true <- r$truth$rates[c("gamma_tree", "mu_tree")] * h
    f <- r$fits
    data.frame(cell = paste(r$cell$scenario, r$cell$turnover), scenario = r$cell$scenario,
               rep = r$rep, fit = f$fit, gamma = f$gamma * h, mu = f$mu * h,
               gamma_true = true[[1]], mu_true = true[[2]],
               gamma_in = f$gamma_low * h <= true[[1]] & f$gamma_high * h >= true[[1]],
               mu_in = f$mu_low * h <= true[[2]] & f$mu_high * h >= true[[2]])
  }))
  by_cell <- function(d) {
    rate <- function(p) {
      ratio <- d[[p]] / d[[paste0(p, "_true")]]
      # estimates at the edges of the parameter space are failures to recover
      inside <- d[[p]] >= 1e-3 & d[[p]] <= 1e3
      out <- c(median = stats::median(ratio), within2 = mean(inside & abs(log2(ratio)) <= 1),
               coverage = mean(d[[paste0(p, "_in")]]))
      stats::setNames(out, paste0(p, "_", names(out)))
    }
    balance <- d$gamma / (d$gamma + d$mu) - d$gamma_true / (d$gamma_true + d$mu_true)
    data.frame(cell = d$cell[1], fit = d$fit[1], n = nrow(d), t(c(rate("gamma"), rate("mu"))),
               balance_error = stats::median(abs(balance)), balance_bias = stats::median(balance))
  }
  cells_out <- do.call(rbind, lapply(split(long, list(long$cell, long$fit)), by_cell))
  rownames(cells_out) <- NULL
  pick <- function(label) cells_out[cells_out$fit == label, ]
  recovered <- function(d, p) {
    m <- d[[paste0(p, "_median")]]
    m >= 0.8 & m <= 1.25 & d[[paste0(p, "_within2")]] >= 0.7
  }
  ten <- pick("ten")
  control <- pick("control_ten")
  stopifnot(identical(ten$cell, control$cell))
  q <- data.frame(cell = ten$cell,
                  q0_gamma = recovered(control, "gamma"), q0_mu = recovered(control, "mu"),
                  q1_gamma = recovered(ten, "gamma"), q1_mu = recovered(ten, "mu"),
                  q2 = ten$balance_error <= 0.10)
  for (k in c("one", "ten")) {
    for (p in c("gamma", "mu")) {
      v <- paste0(p, "_coverage")
      # NA where the control does not reach 90%
      q[[paste0("q4_", k, "_", p)]] <-
        ifelse(pick(paste0("control_", k))[[v]] >= 0.9, pick(k)[[v]] >= 0.9, NA)
    }
  }
  pooled <- long[long$fit == "ten", ]
  q3 <- c(gamma = stats::cor(pooled$gamma, pooled$gamma_true, method = "spearman"),
          mu = stats::cor(pooled$mu, pooled$mu_true, method = "spearman"))
  tests <- do.call(rbind, lapply(x, function(r) {
    if (is.null(r$test) || !r$cell$scenario %in% c("base", "space", "point", "geo")) return(NULL)
    two_sided <- function(p) pmin(1, 2 * pmin(p, 1 - p + 1 / (n_null + 1))) <= 0.05
    data.frame(cell = paste(r$cell$scenario, r$cell$turnover),
               mpd = two_sided(r$test$p_mpd_damocles), mntd = two_sided(r$test$p_mntd_damocles))
  }))
  q5 <- stats::aggregate(cbind(mpd, mntd) ~ cell, tests, mean)
  share <- c(gamma = mean(q$q1_gamma[q$q0_gamma]), mu = mean(q$q1_mu[q$q0_mu]))
  informative <- c(gamma = sum(q$q0_gamma), mu = sum(q$q0_mu))
  answer <- if (any(informative < 5)) {
    paste("undecided for", toString(names(informative)[informative < 5]))
  } else if (all(share >= 0.8)) {
    "yes"
  } else if (mean(q$q2) >= 0.8) {
    "only the balance"
  } else {
    "no"
  }
  list(cells = cells_out, criteria = q, q3 = q3, q5 = q5, informative = informative,
       share = share, answer = answer)
}

if (Sys.getenv("Q23_SOURCE_ONLY", "0") != "1") {
  # Run ----
  dir.create(jobs_dir, showWarnings = FALSE, recursive = TRUE)
  jobs <- expand.grid(cell = seq_len(nrow(cells)), rep = seq_len(reps))
  started <- Sys.time()
  invisible(parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    run_job(jobs$cell[j], jobs$rep[j])
  }, mc.cores = cores, mc.preschedule = FALSE))
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  results <- lapply(sort(list.files(jobs_dir, "\\.rds$", full.names = TRUE)), readRDS)
  errors <- Filter(function(r) !is.na(r$error), results)
  cat(length(results), "of", nrow(jobs), "replicates;", length(errors), "errors;",
      round(minutes, 1), "minutes\n")
  if (length(errors)) print(table(vapply(errors, `[[`, "", "error")))
  if (pilot) {
    # cost and failures only: the pilot does not show estimates or true rates
    ok <- Filter(function(r) is.na(r$error), results)
    cost <- data.frame(do.call(rbind, lapply(ok, `[[`, "cell"))[, c("scenario", "turnover")],
                       seconds = vapply(ok, `[[`, 0, "seconds"),
                       simulation = vapply(ok, `[[`, 0, "seconds_sim"),
                       draws = vapply(ok, `[[`, 0, "draws"),
                       species = vapply(ok, `[[`, 0, "species"),
                       not_converged = vapply(ok, function(r) sum(r$fits$convergence != 0), 0))
    print(stats::aggregate(. ~ turnover + scenario, cost, function(x) round(mean(x), 1)))
    cat("mean seconds per replicate:", round(mean(cost$seconds), 1), "\n")
    # the evaluation runs, but its values are not shown
    checked <- try(evaluate(ok), silent = TRUE)
    cat("evaluation code:", if (inherits(checked, "try-error")) checked else "runs", "\n")
  } else {
    evaluation <- evaluate(Filter(function(r) is.na(r$error), results))
    print(evaluation)
    saveRDS(list(evaluation = evaluation, results = results, cells = cells, reps = reps, minutes = minutes,
                 session = utils::sessionInfo()), "data-raw/q23_evolving_rates.rds")
  }
}
