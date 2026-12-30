# Question 23, POST HOC: why does DAMOCLES miss the rates of the metacommunities of
# data-raw/q23_evolving_rates.R? Not part of its criteria; written after seeing its results.
#
# The metacommunities of some cells are simulated again with the same seeds. On the tree of
# each one, the presences in 30 sites are then simulated as a two-state process by generation,
# with random fission (one heir per site, as DAMOCLES assumes), adding one departure at a time:
#   A constant  constant rates, from the occupancy at the crown
#   B survival  A + a lineage of the tree never loses its last site
#   C rescue    B + colonisation proportional to the number of sites occupied by the lineage
#   D age       C + extinction that depends on the age of the population (observed hazards)
# DAMOCLES is fitted to 10 sites of each, and compared with the rates realised in that same
# simulation. Output: data-raw/q23_causes.rds. CORES and REPS as environment variables.
Sys.setenv(Q23_SOURCE_ONLY = "1")
source("data-raw/q23_evolving_rates.R")
reps_post <- as.integer(Sys.getenv("REPS", "60"))
ages <- c(0, 5, 20, 60, Inf)
chosen <- which(cells$scenario == "base" |
                  (cells$scenario %in% c("space", "compet", "niche") & cells$turnover == "medium"))

# the accepted metacommunity of a replicate, by the same sequence of random numbers
redo <- function(cell_id, rep) {
  set.seed(seed0 + 1000 * cell_id + rep)
  for (draw in seq_len(max_draws)) {
    sim <- tryCatch(simulate_cell(cells[cell_id, ]), error = function(e) NULL)
    n <- if (is.null(sim)) Inf else ncol(sim$abundance)
    if (n >= size_range[1] && n <= size_range[2]) return(sim)
  }
}

# exposure and events by occupancy (colonisation) and by age of the population (extinction),
# all the lineages after the crown
hazards <- function(sim, crown) {
  end <- sim$generations
  sp <- sim$species
  occ <- matrix(0, n_sites + 1, 2)
  age <- matrix(0, length(ages) - 1, 2)
  at_crown <- numeric(0)
  runs <- split(sim$ranges, factor(sim$ranges$lineage, sp$species))
  born <- matrix(-Inf, nrow(sp), n_sites)  # start of the population now in each site
  for (i in seq_len(nrow(sp))) {  # mothers before daughters
    change <- matrix(0L, n_sites, end + 1)
    r <- runs[[i]]
    change[cbind(r$site, r$generation + 1)] <- ifelse(r$present, 1L, -1L)
    x <- t(apply(change, 1, cumsum)) == 1
    passed <- lapply(which(sp$parent == sp$species[i]), function(d) {
      rd <- runs[[d]]
      cbind(rd$site[rd$present & rd$generation == sp$birth[d]], sp$birth[d])
    })
    passed <- do.call(rbind, passed)
    if (sp$birth[i] <= crown && sp$end[i] > crown) at_crown <- c(at_crown, sum(x[, crown + 1]))
    begin <- ifelse(x[, sp$birth[i] + 1], sp$birth[i], NA)
    for (g in seq(sp$birth[i], length.out = max(0, sp$end[i] - sp$birth[i]))) {
      was <- x[, g + 1]
      now <- x[, g + 2]
      given <- if (is.null(passed)) integer(0) else passed[passed[, 2] == g + 1, 1]
      use <- !seq_len(n_sites) %in% given
      if (g >= crown) {
        k <- sum(was)
        occ[k + 1, ] <- occ[k + 1, ] + c(sum(!was & use), sum(!was & now & use))
        a <- findInterval(g - begin[was & use], ages)
        lost <- !now[was & use]
        age[, 1] <- age[, 1] + tabulate(a, nrow(age))
        age[, 2] <- age[, 2] + tabulate(a[lost], nrow(age))
      }
      begin[now & !was] <- g + 1
    }
  }
  list(occ = occ, age = age, start = max(at_crown, 2))
}

# presences by generation on the tree; returns the tips and the realised counts
two_state <- function(tree, start, p_col, p_ext, survival) {
  tree <- ape::reorder.phylo(tree, "cladewise")
  depth <- round(ape::node.depth.edgelength(tree))
  n_tip <- ape::Ntip(tree)
  state <- age <- matrix(0, n_sites, n_tip + tree$Nnode)
  state[sample.int(n_sites, min(n_sites, start)), n_tip + 1] <- 1
  age[, n_tip + 1] <- 100  # populations at the crown are taken as old
  heir <- matrix(stats::runif(n_sites * tree$Nnode) < 0.5, n_sites)
  counts <- c(col = 0, abs = 0, ext = 0, pre = 0)
  for (e in seq_len(nrow(tree$edge))) {
    from <- tree$edge[e, 1]
    to <- tree$edge[e, 2]
    first <- which(tree$edge[, 1] == from)[1] == e
    h <- heir[, from - n_tip]
    if (survival) {  # both daughters receive at least one site, when there are two
      on <- which(state[, from] == 1)
      if (length(on) > 1 && length(unique(h[on])) == 1) h[on[1]] <- !h[on[1]]
      if (length(on) == 1) h[on] <- first
    }
    x <- state[, from] == 1 & (if (first) h else !h)
    a <- age[, from]
    # a lineage left without a site (its mother had only one) starts from a random one
    if (survival && !any(x)) x[sample.int(n_sites, 1)] <- TRUE
    for (g in seq_len(depth[to] - depth[from])) {
      u <- stats::runif(n_sites)
      lose <- x & u < p_ext(a)
      gain <- !x & u < p_col(sum(x))
      if (survival && !any(gain) && all(lose[x])) lose[which(x)[1]] <- FALSE
      counts <- counts + c(sum(gain), sum(!x), sum(lose), sum(x))
      x <- (x & !lose) | gain
      a <- ifelse(gain, 0, a + 1)
    }
    state[, to] <- x
    age[, to] <- a
  }
  comm <- t(state[, seq_len(n_tip)])
  list(comm = t(comm), counts = counts, tree = tree)
}

run_cause <- function(cell_id, rep) {
  sim <- redo(cell_id, rep)
  main <- readRDS(file.path(jobs_dir, sprintf("c%02d_r%03d.rds", cell_id, rep)))
  stopifnot(ncol(sim$abundance) == main$species)  # the same metacommunity as in the study
  tree <- sim$tree
  tree$root.edge <- NULL
  k <- main$truth$counts["tree", ]
  hz <- hazards(sim, main$truth$crown)
  p <- k[["col"]] / k[["abs"]]
  q <- k[["ext"]] / k[["pre"]]
  slope <- sum(hz$occ[, 2]) / sum(hz$occ[, 1] * (0:n_sites))
  by_age <- hz$age[, 2] / pmax(hz$age[, 1], 1)
  steps <- list(
    A = list(function(n) p, function(a) q, FALSE),
    B = list(function(n) p, function(a) q, TRUE),
    C = list(function(n) slope * n, function(a) q, TRUE),
    D = list(function(n) slope * n, function(a) by_age[findInterval(a, ages)], TRUE)
  )
  h <- main$truth$height
  out <- do.call(rbind, lapply(names(steps), function(s) {
    y <- two_state(tree, hz$start, steps[[s]][[1]], steps[[s]][[2]], steps[[s]][[3]])
    true <- as_rates(y$counts[["col"]], y$counts[["abs"]], y$counts[["ext"]], y$counts[["pre"]])
    comm <- y$comm[sort(sample.int(n_sites, n_fit)), ]
    dimnames(comm) <- list(paste0("s", seq_len(n_fit)), y$tree$tip.label)
    fit <- damocles_fit(comm, y$tree, shared = TRUE)
    data.frame(step = s, gamma = fit$gamma[1] * h, mu = fit$mu[1] * h,
               gamma_true = true[["gamma"]] * h, mu_true = true[["mu"]] * h, occupancy = mean(y$comm))
  }))
  list(fits = cbind(cell = paste(cells$scenario[cell_id], cells$turnover[cell_id]), rep = rep, out),
       hazards = hz, cell = cell_id)
}

jobs <- expand.grid(rep = seq_len(reps_post), cell = chosen)
res <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  tryCatch(run_cause(jobs$cell[j], jobs$rep[j]), error = function(e) conditionMessage(e))
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, is.character, TRUE)
cat(sum(bad), "errors of", length(res), "\n")
if (any(bad)) print(table(unlist(res[bad])))
fits <- do.call(rbind, lapply(res[!bad], `[[`, "fits"))
saveRDS(list(fits = fits, results = res[!bad]), "data-raw/q23_causes.rds")
ratio <- transform(fits, gamma = gamma / gamma_true, mu = mu / mu_true)
print(stats::aggregate(cbind(gamma, mu, gamma_true, mu_true, occupancy) ~ step + cell, ratio, stats::median), digits = 2)
for (id in chosen) {
  mine <- Filter(function(r) r$cell == id, res[!bad])
  occ <- Reduce(`+`, lapply(mine, function(r) r$hazards$occ))
  age <- Reduce(`+`, lapply(mine, function(r) r$hazards$age))
  bins <- cut(0:n_sites, c(-1, 3, 8, 15, 22, 30))
  col <- rowsum(occ, bins)
  cat("\n", cells$scenario[id], cells$turnover[id], "\n colonisation per 1000 by occupancy (0-3, -8, -15, -22, -30):",
      round(1000 * col[, 2] / col[, 1], 2), "\n extinction per 1000 by age (<5, <20, <60, 60+):",
      round(1000 * age[, 2] / age[, 1], 2), "\n")
}
