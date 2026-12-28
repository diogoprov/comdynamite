# ⚙️ Bug hunt, lane 2 (plan in dev/estrategia-bugs.md): simulate_evolving_metacommunity()
# =================================================================================================
# Purpose: random combinations of the options of simulate_evolving_metacommunity() and
#   speciation_control(), checked against relations that must hold for any configuration. The
#   pattern is that of data-raw/bughunt_engine.R (lane 1).
# Inputs: none. SIMULATED INPUT: landscapes, traits, starting trees and abundances are drawn at
#   random because the simulator itself is the object of the test; no result here is about
#   nature.
# Output: a table in the console and data-raw/bughunt_evolving.rds (failures with their seed,
#   so that each one can be run again alone with check_config(seed)).
# Relations:
#   E1 values: abundances finite, whole, >= 0; the species table, the events, the richness,
#      the series and the ranges tell the same story; every extant species is a tip of the
#      tree; the trees are binary, with branch lengths >= 0, tips at the time their lineage
#      ended (the tree of the extant species is ultrametric) and nodes at the births of the
#      table; arrival is never before the birth of a lineage; no component twice; the last
#      record equals the final state
#   E2 the same seed gives identical results
#   E3 an option at the value that means "off" is identical to the option left out; without a
#      split the run is that of simulate_metacommunity() with the same seed (help)
#   E4 a run of T steps tells the story of the first T steps of a longer one
#   E5 which steps are recorded does not change the rest of the output
#   E6 print(), as_metacommunity(), persistence() and range_history() take the object
#   E7 `initial` given by name in another order gives the same run
# Relations that were asked at first and do not hold by design (see the comments beside them):
#   arrival before the birth of a lineage (a new species takes the history of its mother);
#   "no split = simulate_metacommunity()" in the point and fission modes (they draw at every
#   generation); groups on the same routes with multinomial immigration (another order of
#   draws). A species of the start without individuals at the start stays "extant" (E1_no_ghost,
#   a defect reported on 2026-12-28): richness, series and ranges are then not asked.
# Run from the root of the package:
#   OMP_NUM_THREADS=1 Rscript data-raw/bughunt_evolving.R [n] [cores] [first seed]
# To look at one configuration, source the file in an interactive session (the run of
# section 3 is then skipped) and call check_config(seed).

# ⚙️ Settings ----
args <- as.integer(commandArgs(TRUE))
n_config <- if (length(args) > 0) args[1] else 400L     # configurations
cores <- if (length(args) > 1) args[2] else 4L          # processes
first_seed <- if (length(args) > 2) args[3] else 1L     # configuration i uses first_seed + i - 1
extra <- 4L   # generations added in the longer run of E4
tol <- 1e-6   # times of the trees, written with 10 digits

suppressMessages(pkgload::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")

# 1. One random configuration ----
# =================================================================================================
draw_config <- function(seed) {
  set.seed(seed)
  yes <- function(p = 0.35) stats::runif(1) < p
  pick <- function(x) x[sample.int(length(x), 1)]
  kind <- pick(c("grid", "grid", "implicit", "matrix"))
  m <- if (kind == "grid") pick(c(4, 9)) else pick(c(2, 3, 6))
  land <- switch(kind, grid = landscape_grid(sqrt(m), disp_scale = pick(c(0.3, 1))),
                 implicit = landscape_implicit(m),
                 matrix = landscape_matrix(matrix(stats::runif(m^2), m, m),
                                           env = stats::runif(m, 0, 100)))
  land$env <- stats::runif(m, 20, 80)
  k0 <- pick(c(1, 1, 1, 2, 3))
  sp <- paste0("anc", sample(10:99, k0))
  several <- yes(0.25)
  per <- pick(c(1, 1, 2))                       # steps per generation
  n_steps <- per * pick(c(1, 2, 30, 30, 30))
  one_axis <- function() {
    data.frame(optimum = stats::runif(k0, 20, 80), sigma = pick(c(8, 25)),
               r_max = stats::runif(k0, 1.5, 6), row.names = sp)
  }
  traits <- one_axis()
  if (k0 > 1) {
    # several species at the start need an ultrametric tree, in generations
    tree <- ape::rcoal(k0, tip.label = sample(sp))
    tree$edge.length <- tree$edge.length * pick(c(5, 200))
    attr(traits, "tree") <- tree
  }
  a <- list(landscape = land, traits = traits, n_steps = n_steps,
            dispersal = pick(c(0, 0.002, 0.1, 1)), extirpation = pick(c(0, 0, 0, 0.05, 0.05, 1)),
            competition = pick(c("phylo", "phylo", "none")), inter_max = pick(c(1, 0.5)),
            inter_min = pick(c(0, 0.25)), scale = pick(c(0.05, 0.005)),
            distance_scale = pick(c(100, 5, Inf)), niche_overlap = yes(0.5),
            immigration = pick(c("poisson", "multinomial")),
            seed_mean = pick(c(0.5, 5, 5, 5, 5, 0)),
            max_species = pick(c(500, 500, 500, 500, 500, 4)))
  if (k0 > 1 && yes(0.3)) a$dispersal <- stats::runif(k0, 0, 0.2)
  if (k0 > 1 && yes(0.3)) a$extirpation <- stats::runif(k0, 0, 0.1)
  if (k0 > 1 && yes(0.3)) a$seed_mean <- stats::runif(k0, 0.5, 5)
  if (several) {
    a$traits <- list(ax1 = traits, ax2 = one_axis())
    if (yes(0.3)) a$traits <- niche_correlation(a$traits, matrix(c(1, 0.4, 0.4, 1), 2))
    a$env <- data.frame(ax1 = land$env, ax2 = stats::runif(m, 20, 80))
  }
  # evolution ----------------------------------------------------------------------------------
  g <- pick(c(0, 4, 20))
  if (yes(0.7)) {
    ev <- list(genetic_var = if (several) matrix(c(g, g / 2, g / 2, g), 2) else g,
               ne_ratio = pick(c(0.5, 1, Inf)), plasticity = pick(c(0, 0, 0.5)),
               env_var = if (several) diag(2) * pick(c(0, 1)) else pick(c(0, 1)),
               steps_per_generation = per, founder = yes(0.5),
               # the selection of immigrants needs explicit space and Poisson immigration
               immigrant_selection = kind != "implicit" && yes(0.3))
    if (ev$immigrant_selection) a$immigration <- "poisson"
    a$evolution <- do.call(evolution_control, ev)
  } else {
    a$n_steps <- n_steps <- n_steps / per  # without `evolution`, one step per generation
    per <- 1
  }
  varies <- !is.null(a$evolution) && g > 0
  # speciation ---------------------------------------------------------------------------------
  mode <- pick(c("geographic", "geographic", if (varies) "ecological", "point", "fission"))
  s <- switch(mode,
              geographic = list(threshold = pick(c(2, 8, Inf)),
                                divergence = pick(c("cluster", "gradual")),
                                migration_min = pick(c(0.005, 0.2, Inf)),
                                reset_generations = pick(c(1, 10)),
                                homogenization = pick(c(0, 1))),
              ecological = list(threshold = pick(c(0.5, 5, Inf)), min_generations = pick(c(1, 4)),
                                migration_max = pick(c(0.001, Inf))),
              point = list(rate = pick(c(0, 0.01, 0.01, 0.05, 1))),
              fission = list(rate = pick(c(0, 0.1, 0.1, 0.3, 5)),
                             partition = pick(c("spatial", "random"))))
  if (yes(0.3)) s$jump_var <- if (several && yes(0.5)) diag(2) * 4 else 4
  if (yes(0.3)) {
    s$completion <- pick(c(2, 10))
    s$completion_dist <- pick(c("fixed", "exponential"))
  }
  a$speciation <- do.call(speciation_control, c(list(mode = mode), s))
  # the start: by default Poisson(seed_mean); sometimes given, empty or with one individual ---
  if (yes(0.4)) {
    ini <- matrix(stats::rpois(m * k0, pick(c(0.3, 5))), m, k0, dimnames = list(NULL, sp))
    if (yes(0.15)) ini[] <- 0
    if (yes(0.15)) {
      ini[] <- 0
      ini[sample.int(m * k0, 1)] <- 1
    }
    a$initial <- ini
  }
  # habitat and routes in time ---------------------------------------------------------------
  by_step <- function(draw) matrix(draw(m * n_steps), m, n_steps)
  if (yes(0.3)) {
    a$disturbance <- switch(pick(c("low", "all", "time")), low = 0.1, all = 1,
                            time = by_step(function(n) stats::runif(n) < 0.1) * 1)
    if (yes(0.4)) {
      a$disturbance_sensitivity <- if (yes(0.5)) stats::runif(k0) else pick(c(0, 0.5))
    }
  }
  if (yes(0.25)) a$habitat_time <- by_step(function(n) stats::runif(n) > 0.15)
  if (yes(0.25)) a$dispersal_site <- by_step(function(n) stats::runif(n, 0, 3))
  if (yes(0.25)) {
    a$dispersal_time <- switch(pick(c("vector", "column", "species")),
                               vector = stats::runif(n_steps, 0, 3),
                               column = matrix(stats::runif(n_steps, 0, 0.3), n_steps, 1),
                               species = matrix(stats::runif(n_steps * k0, 0, 0.3), n_steps, k0))
  }
  if (kind != "implicit" && yes(0.3)) {
    route <- function() matrix(stats::runif(m^2) * (stats::runif(m^2) < 0.8), m, m) + 1e-3
    a$kernels <- list(wet = route(), dry = route())
    a$kernel_step <- sample(c("wet", "dry"), n_steps, replace = TRUE)
    if (yes(0.4)) {
      a$kernel_step <- cbind(far = a$kernel_step, near = sample(c("wet", "dry"), n_steps, TRUE))
      a$kernel_group <- sample(c("far", "near"), k0, replace = TRUE)
      if (yes(0.3)) a$kernel_group <- match(a$kernel_group, c("far", "near"))  # by index
    }
  }
  a$record_steps <- switch(pick(c("none", "all", "some", "first", "outside")), none = NULL,
                           all = seq_len(n_steps), some = c(3, 11, n_steps), first = 1,
                           outside = c(0, 2, n_steps, n_steps + 3))
  a
}

run <- function(a, seed) {
  set.seed(seed)
  suppressWarnings(do.call(simulate_evolving_metacommunity, a))
}

# the output without what the records of the steps add
core <- function(r) {
  r$evolution <- r$evolution[setdiff(names(r$evolution),
                                     c("history", "within_history", "environment_history",
                                       "since_change"))]
  unclass(r[setdiff(names(r), "history")])
}

# 2. The relations ----
# =================================================================================================
check_config <- function(seed) {
  a <- draw_config(seed)
  m <- length(a$landscape$env)
  n_steps <- a$n_steps
  per <- if (is.null(a$evolution)) 1 else a$evolution$steps_per_generation
  gens <- n_steps / per
  several <- !is.data.frame(a$traits)
  traits1 <- if (several) a$traits[[1]] else a$traits
  sp0 <- rownames(traits1)
  tree0 <- attr(traits1, "tree")
  label <- paste(c(a$speciation$mode,
                   sort(setdiff(names(a), c("landscape", "traits", "n_steps", "dispersal",
                                            "extirpation", "competition", "inter_max",
                                            "inter_min", "scale", "distance_scale",
                                            "niche_overlap", "immigration", "seed_mean",
                                            "max_species", "speciation", "record_steps"))),
                   if (several) "several", if (length(sp0) > 1) "tree0",
                   if (a$speciation$completion > 0) "protracted"), collapse = "+")
  out <- list(seed = seed, options = label, error = NA_character_)
  base <- tryCatch(run(a, seed), error = identity)
  if (inherits(base, "error")) {
    out$error <- conditionMessage(base)
    return(out)
  }
  try_run <- function(b) tryCatch(run(b, seed), error = identity)
  same <- function(b, with = base, part = core) {
    r <- try_run(b)
    if (inherits(r, "error")) return(paste("error:", conditionMessage(r)))
    isTRUE(all.equal(part(r), part(with), tolerance = 0))
  }
  # E1, on the run with every step recorded -----------------------------------------------------
  full <- a
  full$record_steps <- seq_len(n_steps)
  f <- try_run(full)
  if (inherits(f, "error")) {
    out$E1_full <- paste("error:", conditionMessage(f))
    return(out)
  }
  tab <- f$species
  ab <- f$abundance
  lin <- f$lineages
  extant <- tab$species[tab$fate == "extant"]
  good <- colnames(ab) %||% character(0)
  out$E1_values <- all(is.finite(ab)) && all(ab >= 0) && all(ab == round(ab)) &&
    all(lin >= 0) && all(lin == round(lin)) && nrow(ab) == m
  out$E1_components <- !anyDuplicated(names(f)) && !anyDuplicated(names(f$evolution)) &&
    !anyDuplicated(tab$species) && !anyDuplicated(good)
  # the lineages and the species they belong to
  owner <- f$lineage_species
  summed <- vapply(good, function(g) rowSums(lin[, owner == g, drop = FALSE]), numeric(m))
  out$E1_lineages <- identical(colnames(lin) %||% character(0), extant) &&
    identical(names(owner) %||% character(0), extant) &&
    all(owner %in% good) && all(good %in% owner) &&
    identical(as.numeric(summed), as.numeric(ab))
  # a lineage that is extant has individuals; one that never had any is a ghost, and the
  # relations on richness, series and ranges are then not asked (they fail with it)
  ghost <- any(colSums(lin) == 0)
  out$E1_no_ghost <- !ghost
  if (ghost) {
    # the ghosts found so far: species of the start that had no individual at the start
    # (no range at generation 0)
    ghosts <- extant[colSums(lin) == 0]
    started <- unique(f$ranges$lineage[f$ranges$generation == 0])
    out$E1_ghost_from_start <- all(ghosts %in% sp0) && !any(ghosts %in% started)
  }
  # the table of lineages
  parent <- match(tab$parent, tab$species)
  root <- is.na(tab$parent)
  out$E1_table <- identical(tab$species[root], sp0) && !anyNA(parent[!root]) &&
    all(tab$birth[!root] >= tab$birth[parent[!root]]) &&
    all(tab$birth[!root] <= tab$end[parent[!root]]) && all(tab$end >= tab$birth) &&
    all(tab$end[tab$fate == "extant"] == gens) && all(tab$end <= gens) &&
    all(tab$fate %in% c("extant", "extinct")) && all(tab$completion >= tab$birth) &&
    all(tab$birth == round(tab$birth)) && nrow(tab) <= a$max_species &&
    identical(tab$status, ifelse(tab$completion <= tab$end, "good", "incipient"))
  born <- unlist(strsplit(f$events$new, ","))
  out$E1_events <- setequal(born, tab$species[!root]) && !anyDuplicated(born) &&
    all(f$events$time == tab$birth[match(sub(",.*", "", f$events$new), tab$species)]) &&
    all(f$events$parent == tab$parent[match(sub(",.*", "", f$events$new), tab$species)])
  # richness: the lineages alive at the end of each generation
  alive_at <- vapply(seq_len(gens), function(g) {
    sum(tab$birth <= g & (tab$end > g | tab$fate == "extant"))
  }, numeric(1))
  good_at <- vapply(seq_len(gens), function(g) {
    sum(tab$birth <= g & (tab$end > g | tab$fate == "extant") & tab$completion <= g)
  }, numeric(1))
  if (!ghost) out$E1_richness <- length(f$richness) == gens && all(f$richness == alive_at) &&
    all(f$richness_good == good_at) &&
    f$richness[gens] == length(extant)
  # the series: one row per lineage alive in each generation, the one of its end included
  ser <- f$series
  rows <- as.numeric(table(factor(ser$generation, seq_len(gens))))
  # (with several steps per generation a lineage may end within one: `end` has a fraction)
  in_series <- vapply(seq_len(gens), function(g) sum(tab$birth <= g & ceiling(tab$end) >= g), 0)
  last <- ser[ser$generation == gens & ser$abundance > 0, ]
  ended <- ser$generation == ceiling(tab$end[match(ser$lineage, tab$species)]) &
    tab$fate[match(ser$lineage, tab$species)] == "extinct"
  if (!ghost) out$E1_series <- all(rows == in_series) && setequal(last$lineage, extant) &&
    all(last$abundance == colSums(lin)[last$lineage]) &&
    all(last$occupancy == colSums(lin > 0)[last$lineage]) &&
    all((ser$abundance > 0) == !ended) && all((ser$occupancy >= 1) == !ended) &&
    all(ser$occupancy <= m) && !anyDuplicated(ser[c("generation", "lineage")])
  # the ranges, replayed, give the presences of the end
  rg <- f$ranges
  final <- matrix(FALSE, m, nrow(tab), dimnames = list(NULL, tab$species))
  for (i in seq_len(nrow(rg))) final[rg$site[i], rg$lineage[i]] <- rg$present[i]
  switched <- vapply(split(rg, list(rg$lineage, rg$site), drop = TRUE), function(x) {
    all(x$present == rep_len(c(TRUE, FALSE), nrow(x))) && !is.unsorted(x$generation)
  }, NA)
  if (!ghost) out$E1_ranges <- identical(unname(final[, extant, drop = FALSE]), unname(lin > 0)) &&
    !any(final[, setdiff(tab$species, extant)]) && all(switched) &&
    all(rg$generation >= tab$birth[match(rg$lineage, tab$species)])
  # the trees
  h0 <- if (is.null(tree0)) 0 else max(ape::node.depth.edgelength(tree0))
  tf <- f$tree_full
  depth <- ape::node.depth.edgelength(tf) + if (is.null(tf$root.edge)) 0 else tf$root.edge
  tip_end <- depth[seq_along(tf$tip.label)] - h0
  out$E1_tree_full <- setequal(tf$tip.label, tab$species) && all(tf$edge.length >= 0) &&
    isTRUE(all.equal(unname(tip_end), tab$end[match(tf$tip.label, tab$species)],
                     tolerance = tol)) &&
    (length(tf$tip.label) < 2 || ape::is.binary(tf))
  if (nrow(tab) > 1 && any(!root)) {
    # a lineage and its mother separate at the birth of the lineage
    d <- ape::cophenetic.phylo(tf)
    kid <- which(!root)
    apart <- d[cbind(tab$species[kid], tab$parent[kid])]
    expected <- (tab$end[kid] - tab$birth[kid]) + (tab$end[parent[kid]] - tab$birth[kid])
    out$E1_tree_births <- isTRUE(all.equal(unname(apart), expected, tolerance = tol))
  }
  tr <- f$tree
  if (length(good) < 2) out$E1_tree <- is.null(tr) else {
    stem <- if (is.null(tr$root.edge)) 0 else tr$root.edge
    out$E1_tree <- setequal(tr$tip.label, good) && all(tr$edge.length >= 0) &&
      diff(range(ape::node.depth.edgelength(tr)[seq_along(tr$tip.label)])) < tol &&
      ape::is.binary(tr) &&
      (!is.null(tree0) ||
         isTRUE(all.equal(max(ape::node.depth.edgelength(tr)) + stem, gens, tolerance = tol)))
  }
  # the records by species
  out$E1_dims <- identical(colnames(f$arrival) %||% character(0), good) &&
    identical(rownames(if (several) f$traits[[1]] else f$traits), good) &&
    identical(rownames(f$alpha) %||% character(0), good) && length(f$dispersal) == length(good) &&
    identical(as.numeric(dim(f$history)), as.numeric(c(m, length(good), n_steps)))
  out$E1_last <- identical(as.numeric(f$history[, , n_steps]), as.numeric(ab))
  out$E1_absent_na <- if (several) {
    all(apply(is.na(f$genetic), 3, function(x) identical(as.logical(x), as.logical(lin == 0))))
  } else identical(as.logical(is.na(f$genetic)), as.logical(lin == 0))
  if (a$speciation$completion == 0) {
    # every lineage is a species. A new species takes the history of its mother in its sites,
    # so that arrival may be before its birth, except for point mutants, which arrive at birth
    born_step <- tab$birth[match(good, tab$species)] * per
    arr <- f$arrival
    out$E1_arrival <- all(is.na(arr) | (arr >= 1 & arr <= n_steps)) &&
      identical(as.logical(is.na(arr)), as.logical(ab == 0)) &&
      (a$speciation$mode != "point" || all(vapply(seq_along(good), function(j) {
        all(is.na(arr[, j]) | arr[, j] >= born_step[j])
      }, NA)))
  }
  if (!is.null(f$evolution) && !several) {
    e <- f$evolution
    out$E1_evolution <- identical(as.logical(is.na(e$genetic)), as.logical(ab == 0)) &&
      identical(as.numeric(e$history[, , n_steps]), as.numeric(e$genetic)) &&
      identical(dimnames(e$genetic), dimnames(ab))
  }
  if (!ghost && a$speciation$completion == 0 && length(good) > 0) {
    # the abundances recorded at the last step of each generation are those of the series
    at_end <- f$history[, , seq_len(gens) * per, drop = FALSE]
    from_series <- vapply(seq_len(gens), function(g) {
      x <- ser[ser$generation == g, ]
      n <- x$abundance[match(good, x$lineage)]
      ifelse(is.na(n), 0, n)
    }, numeric(length(good)))
    out$E1_history_series <- identical(as.numeric(apply(at_end, c(2, 3), sum)),
                                       as.numeric(from_series))
    # the optimum of the output is the mean genetic optimum over the populations
    if (!several) {
      out$E1_optimum <- isTRUE(all.equal(f$traits$optimum,
                                         unname(colMeans(f$genetic, na.rm = TRUE)),
                                         tolerance = 1e-12))
      w <- colSums(f$genetic * lin, na.rm = TRUE) / colSums(lin)
      last_rows <- ser[ser$generation == gens & ser$abundance > 0, ]
      out$E1_series_genetic <- isTRUE(all.equal(last_rows$genetic,
                                                unname(w[last_rows$lineage]),
                                                tolerance = 1e-10))
    }
  }
  if (!ghost && a$speciation$completion == 0 && length(good) > 1) {
    # competition at the end follows the patristic distances of the tree
    d <- ape::cophenetic.phylo(tr)[good, good]
    expected <- if (a$competition == "none") d * 0 else {
      a$inter_min + (a$inter_max - a$inter_min) * exp(-d / a$distance_scale)
    }
    diag(expected) <- 1
    out$E1_alpha <- isTRUE(all.equal(unname(f$alpha), unname(a$scale * expected),
                                     tolerance = 1e-8))
  }
  if (all(a$extirpation == 1)) out$E1_all_lost <- all(colSums(lin) == 0)
  if (!is.null(a$habitat_time)) {
    # where a site is not habitat at a step, its populations are gone at the end of the step
    gone <- apply(f$history, c(1, 3), sum)[!a$habitat_time]
    out$E1_habitat <- all(gone == 0)
  }
  # E2 ------------------------------------------------------------------------------------------
  out$E2_seed <- same(a, part = unclass)
  # E5 ------------------------------------------------------------------------------------------
  out$E5_record <- isTRUE(all.equal(core(f), core(base), tolerance = 0))
  none <- a
  none["record_steps"] <- list(NULL)
  out$E5_none <- same(none)
  # E7: `initial` given by name in another order --------------------------------------------
  if (!is.null(a$initial)) {
    b <- a
    rownames(b$initial) <- paste0("site", seq_len(m))
    b$initial <- b$initial[rev(seq_len(m)), rev(sp0), drop = FALSE]
    out$E7_names <- same(b)
  }
  # E3: off values ------------------------------------------------------------------------------
  ones <- matrix(1, m, n_steps)
  off <- list(disturbance = ones * 0, habitat_time = ones == 1, dispersal_site = ones,
              dispersal_time = rep(1, n_steps))
  for (o in names(off)) {
    without <- function(r) core(r)[setdiff(names(core(r)), o)]
    if (is.null(a[[o]])) {
      out[[paste0("E3_", o)]] <- same(utils::modifyList(a, off[o]), part = without)
    }
  }
  if (!is.null(a$habitat_time)) {
    # the same habitat as a function of the step
    b <- a
    habitat <- a$habitat_time
    b$habitat_time <- function(step) habitat[, step]
    out$E3_habitat_function <- same(b, part = function(r) {
      core(r)[setdiff(names(core(r)), "habitat_time")]
    })
  }
  explicit <- !is.null(a$landscape$dispersal)
  if (is.null(a$kernels) && explicit) {
    b <- a
    b$kernels <- list(a$landscape$dispersal)
    b$kernel_step <- rep(1, n_steps)
    drop_routes <- function(r) core(r)[setdiff(names(core(r)), c("kernels", "kernel_step"))]
    out$E3_kernels <- same(b, part = drop_routes)
  }
  if (!is.null(a$kernels) && is.null(a$kernel_group) && a$immigration == "poisson") {
    # every group on the same routes is one route for all (with multinomial immigration the
    # emigrants are placed group by group, so that species in the groups one, two, one are
    # drawn in another order: the same distribution, not the same run)
    b <- a
    b$kernel_step <- cbind(one = a$kernel_step, two = a$kernel_step)
    b$kernel_group <- rep_len(c("one", "two"), length(sp0))
    drop_groups <- function(r) {
      core(r)[setdiff(names(core(r)), c("kernel_step", "kernel_group"))]
    }
    out$E3_kernel_group <- same(b, part = drop_groups)
  }
  if (is.null(a$evolution)) {
    # NULL keeps the optimum fixed: genetic_var = 0
    b <- a
    b$evolution <- evolution_control(if (several) diag(2) * 0 else 0, ne_ratio = Inf)
    out$E3_evolution <- same(b, part = function(r) core(r)[setdiff(names(core(r)), "evolution")])
  }
  # (the point and fission modes draw at every generation, also when nothing splits)
  draws <- a$speciation$mode %in% c("point", "fission") && a$speciation$rate > 0
  if (nrow(f$events) == 0 && !draws && (length(sp0) == 1 || a$competition == "none")) {
    # without a split, the run of simulate_metacommunity() with the same evolution and seed
    k0 <- length(sp0)
    alpha <- diag(a$scale, k0)
    dimnames(alpha) <- list(sp0, sp0)
    shared <- intersect(names(a), c("landscape", "traits", "dispersal", "n_steps", "seed_mean",
                                    "record_steps", "extirpation", "initial", "immigration",
                                    "env", "evolution", "disturbance", "dispersal_time",
                                    "kernels", "kernel_step", "kernel_group", "dispersal_site",
                                    "disturbance_sensitivity", "habitat_time"))
    b <- c(a[shared], list(alpha = alpha, seed_steps = numeric(0)))
    if (is.null(b$evolution)) {
      b$evolution <- evolution_control(if (several) diag(2) * 0 else 0, ne_ratio = Inf)
    }
    set.seed(seed)
    r <- tryCatch(suppressWarnings(do.call(simulate_metacommunity, b)), error = identity)
    out$E3_no_split <- if (inherits(r, "error")) paste("error:", conditionMessage(r)) else {
      identical(as.numeric(r$abundance[, extant, drop = FALSE]), as.numeric(lin))
    }
  }
  # E4: the same draws, longer run --------------------------------------------------------------
  long <- a
  long$n_steps <- n_steps + extra * per
  rows_more <- function(x) rbind(x, x[rep(nrow(x), extra * per), , drop = FALSE])
  cols_more <- function(x) cbind(x, x[, rep(ncol(x), extra * per), drop = FALSE])
  for (o in c("disturbance", "habitat_time", "dispersal_site")) {
    if (is.matrix(a[[o]])) long[[o]] <- cols_more(a[[o]])
  }
  if (is.matrix(a$dispersal_time)) long$dispersal_time <- rows_more(a$dispersal_time)
  if (is.numeric(a$dispersal_time) && !is.matrix(a$dispersal_time)) {
    long$dispersal_time <- c(a$dispersal_time, rep(1, extra * per))
  }
  if (is.matrix(a$kernel_step)) long$kernel_step <- rows_more(a$kernel_step) else
    if (!is.null(a$kernel_step)) long$kernel_step <- c(a$kernel_step, rep("wet", extra * per))
  long$max_species <- 10000
  l <- try_run(long)
  out$E4_prefix <- if (inherits(l, "error")) {
    # a longer run may pass any limit of species: not a failure of the relation
    if (grepl("max_species", conditionMessage(l))) NULL else paste("error:", conditionMessage(l))
  } else {
    then <- l$species[l$species$birth <= gens, ]
    over <- then$end > gens | (then$fate == "extant")
    then$end[over] <- gens
    then$fate[over] <- "extant"
    cols <- c("species", "parent", "birth", "end", "fate", "order")
    ser_l <- l$series[l$series$generation <= gens, ]
    rownames(then) <- rownames(ser_l) <- NULL
    isTRUE(all.equal(then[cols], tab[cols], tolerance = 0, check.attributes = FALSE)) &&
      identical(l$richness[seq_len(gens)], f$richness) &&
      isTRUE(all.equal(ser_l, ser, tolerance = 0, check.attributes = FALSE))
  }
  # E6: readers ---------------------------------------------------------------------------------
  reader <- function(expr) {
    tryCatch({
      utils::capture.output(suppressWarnings(expr))
      TRUE
    }, error = function(e) paste("error:", conditionMessage(e)))
  }
  out$E6_print <- reader(print(f))
  out$E6_as_metacommunity <- reader(print(as_metacommunity(f)))
  out$E6_persistence <- reader(persistence(f))
  if (length(good) > 1) {
    out$E6_range_history <- reader(range_history(f, areas = rep_len(c("north", "south"), m)))
  }
  out
}

# 3. Run and report ----
# =================================================================================================
if (!interactive()) {
  cat(stamp(), "running", n_config, "configurations on", cores, "cores\n")
  seeds <- first_seed + seq_len(n_config) - 1L
  res <- parallel::mclapply(seeds, function(i) {
    tryCatch(check_config(i), error = function(e) {
      list(seed = i, options = NA, error = paste("SCRIPT:", conditionMessage(e)))
    })
  }, mc.cores = cores)

  relations <- unique(unlist(lapply(res, function(r) grep("^E[1-7]_", names(r), value = TRUE))))
  long <- do.call(rbind, lapply(res, function(r) {
    k <- intersect(relations, names(r))
    if (length(k) == 0) return(NULL)
    data.frame(seed = r$seed, options = r$options, relation = k,
               result = vapply(r[k], as.character, ""), row.names = NULL)
  }))
  cat("\nrefused or stopped before any relation:\n")
  errors <- vapply(res, function(r) as.character(r$error), "")
  print(sort(table(substr(errors[!is.na(errors)], 1, 150)), decreasing = TRUE))
  cat("\nconfigurations accepted:", sum(is.na(errors)), "of", n_config, "\n")
  cat("\nrelations (TRUE = holds):\n")
  print(table(long$relation, ifelse(long$result %in% c("TRUE", "FALSE"), long$result, "error")))
  failures <- long[long$result != "TRUE", ]
  failures$options <- substr(failures$options, 1, 60)
  failures$result <- substr(failures$result, 1, 110)
  print(utils::head(failures[order(failures$relation), ], 60), row.names = FALSE)
  saveRDS(list(date = stamp(), n_config = n_config, first_seed = first_seed,
               version = as.character(utils::packageVersion("comdynamite")),
               errors = errors[!is.na(errors)], failures = long[long$result != "TRUE", ],
               counts = table(long$relation, long$result == "TRUE")),
          "data-raw/bughunt_evolving.rds")
  cat(stamp(), "done\n")
}
