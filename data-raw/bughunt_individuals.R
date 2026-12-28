# ⚙️ Bug hunt, lane 2 (plan in dev/estrategia-bugs.md): simulate_individuals()
# =================================================================================================
# Purpose: random combinations of the options of simulate_individuals() and
#   individual_control(), checked against relations that must hold for any configuration. The
#   pattern is that of data-raw/bughunt_engine.R (lane 1).
# Inputs: none. SIMULATED INPUT: landscapes, traits and starting abundances are drawn at random
#   because the simulator itself is the object of the test; no result here is about nature.
# Output: a table in the console and data-raw/bughunt_individuals.rds (failures with their seed,
#   so that each one can be run again alone with check_config(seed)).
# Relations:
#   J1 values: abundances finite, whole, >= 0 and never above the microsites of the step;
#      allele frequencies in [0, 1]; NA exactly where a population is absent; no component
#      of the output twice; the last record equals the final state; demography and snapshots
#      agree with the recorded abundances and with each other
#   J2 the same seed gives identical results
#   J3 an option at the value that means "off" is identical to the option left out, where the
#      help says so (or where no draw can differ)
#   J4 a run of T steps equals the first T steps of a longer one
#   J5 which steps are recorded, and the snapshots, do not change the last step
#   J6 print() and the readers named in the help take the object
#   J7 `initial`, `pool_from` and the lists by axis, given by name in another order, give the
#      same run
# Relations that were asked at first and do not hold by design (see the comments beside them):
#   developmental = labile in a constant environment, with canalization by step or an adult
#   kernel; J4 when a later step has more microsites than any step of the short run (with
#   selection on survival the draws depend on the most microsites of a site over the run);
#   offspring >= recruits with `microsite_draw = "with_replacement"`.
# Run from the root of the package:
#   OMP_NUM_THREADS=1 Rscript data-raw/bughunt_individuals.R [n] [cores] [first seed]
# To look at one configuration, source the file in an interactive session (the run of
# section 3 is then skipped) and call check_config(seed).

# ⚙️ Settings ----
args <- as.integer(commandArgs(TRUE))
n_config <- if (length(args) > 0) args[1] else 400L     # configurations
cores <- if (length(args) > 1) args[2] else 4L          # processes
first_seed <- if (length(args) > 2) args[3] else 1L     # configuration i uses first_seed + i - 1
extra <- 6L   # steps added in the longer run of J4
tol <- 1e-10  # means of the snapshots against the recorded means: sums in another order

suppressMessages(pkgload::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")

# 1. One random configuration ----
# =================================================================================================
# Returns the arguments of simulate_individuals() with `control` still as a list of arguments
# of individual_control(), so that the relations can change one setting and build it again.
draw_config <- function(seed) {
  set.seed(seed)
  yes <- function(p = 0.35) stats::runif(1) < p
  pick <- function(x) x[sample.int(length(x), 1)]
  k <- pick(1:3)
  n_steps <- pick(c(1L, 2L, 20L, 20L, 20L))
  wide <- n_steps + if (yes(0.3)) 2L else 0L  # matrices by step may have columns to spare
  m <- pick(c(2, 2, 3, 5))
  sp <- paste0("sp", sample(10:99, k))  # names not in alphabetical order
  several <- yes(0.3)
  axes <- if (several) c("ax1", "ax2") else "ax1"
  q <- length(axes)
  land <- if (yes(0.5)) landscape_implicit(m) else {
    landscape_matrix(matrix(stats::runif(m^2), m, m), env = stats::runif(m, 0, 100))
  }
  land$env <- stats::runif(m, 20, 80)
  one_axis <- function() {
    data.frame(optimum = stats::runif(k, 20, 80), sigma = pick(c(8, 25, 200)),
               r_max = stats::runif(k, 1.5, 6), row.names = sp)
  }
  a <- list(landscape = land, traits = one_axis(), n_steps = n_steps,
            dispersal = pick(c(0, 0.01, 0.3, 1)))
  if (k > 1 && yes(0.25)) a$dispersal <- stats::runif(k, 0, 0.5)
  if (several) {
    a$traits <- list(ax1 = one_axis(), ax2 = one_axis())
    if (yes(0.3)) a$traits$ax2$sigma <- Inf  # an axis without selection
    if (yes(0.3)) a$traits <- niche_correlation(a$traits, matrix(c(1, 0.4, 0.4, 1), 2))
    a$env <- data.frame(ax1 = land$env, ax2 = stats::runif(m, 20, 80))
  }
  time_matrix <- function(draw) matrix(draw(m * wide), m, wide)
  per_axis <- function(draw) {
    if (!several || yes(0.4)) return(time_matrix(draw))
    x <- list(ax1 = time_matrix(draw), ax2 = time_matrix(draw))
    # the same as an array of sites x steps x axes
    if (yes(0.3)) x <- array(unlist(x), c(m, wide, 2), list(NULL, NULL, axes))
    x
  }
  # control ---------------------------------------------------------------------------------
  fec <- yes(0.5)
  ctl <- list(selection = if (fec) "fecundity" else "survival",
              inheritance = pick(c("sexual", "clonal")),
              plasticity = pick(c("developmental", "labile", "natal")),
              snapshots = yes(0.5))
  mic <- pick(c(3, 12, 40))
  ctl$microsites <- switch(pick(c("one", "one", "site", "time")), one = mic,
                           site = sample(c(2, mic, 2 * mic), m, replace = TRUE),
                           time = time_matrix(function(n) sample(c(1, mic, 2 * mic), n, TRUE)))
  if (fec) {
    ctl$recruitment <- pick(c("lottery", "viability", "soft_viability"))
    ctl$recruit_survival <- yes(0.3)
    ctl$recruit_mortality <- pick(c(0, 0, 0.3))
    ctl$fecundity_draw <- pick(c("poisson", "fixed"))
    if (ctl$recruitment == "soft_viability" && yes(0.5)) ctl$microsite_draw <- "with_replacement"
    if (yes(0.3)) {
      stochastic <- function() {
        x <- matrix(stats::runif(m^2) * (stats::runif(m^2) < 0.7), m, m) + diag(m) * 1e-3
        x / rowSums(x)
      }
      a$stage_kernels <- switch(pick(c("adult", "offspring", "both")),
                                adult = list(adult = stochastic()),
                                offspring = list(offspring = stochastic()),
                                both = list(adult = stochastic(), offspring = stochastic()))
    }
  } else {
    ctl$capacity <- switch(pick(c("one", "one", "inf", "site", "time")), one = pick(c(2, 25)),
                           inf = Inf, site = stats::runif(m, 1, 30),
                           time = time_matrix(function(n) stats::runif(n, 1, 30)))
    ctl$birth <- pick(c(0.5, 2, 6))
    ctl$mortality <- pick(c(0, 0.1, 0.9))
    ctl$microsite_sd <- pick(c(0, 0, 3))
  }
  if (!several && yes(0.2)) ctl$omega <- if (yes(0.5)) 15 else stats::runif(k, 5, 40)
  a$control <- ctl
  # evolution -------------------------------------------------------------------------------
  kind <- pick(c("none", "infinitesimal", "infinitesimal", "loci"))
  slope <- if (yes(0.4)) pick(c(0.5, -0.3)) else 0
  # one slope per species or, with several traits, per trait
  if (slope != 0 && yes(0.3)) slope <- if (several) c(slope, 0) else stats::runif(k, -0.5, 0.5)
  if (kind == "infinitesimal") {
    g <- pick(c(0, 4))
    e <- pick(c(0, 1))
    if (!several && k > 1 && yes(0.3)) g <- sample(c(0, 4), k, replace = TRUE)  # per species
    ev <- list(genetic_var = if (several) matrix(c(g, g / 2, g / 2, g), 2) else g,
               env_var = if (several && yes(0.5)) diag(c(e, 2 * e)) else e, plasticity = slope)
    if (!several && yes(0.3)) ev$mutation_var <- 0.2
    a$evolution <- do.call(evolution_control, ev)
  } else if (kind == "loci") {
    n_loci <- pick(c(1, 10))
    loci <- list(n = n_loci, effect = 50 / n_loci, mutation = pick(c(0, 0.01, 0.5)))
    if (yes(0.3)) loci <- utils::modifyList(loci, list(effect = 40 / n_loci, origin = 20))
    if (k > 1 && yes(0.2)) loci$mutation <- stats::runif(k, 0, 0.1)
    if (several) {
      loci$effect <- matrix(stats::rnorm(n_loci * q, 0, 3), n_loci, q)
      loci$frequency <- stats::runif(1)
    } else if (yes(0.4)) {
      loci$frequency <- if (yes(0.3)) stats::runif(n_loci) else pick(c(0, 0.5, 1))
    }
    a$evolution <- evolution_control(env_var = pick(c(0, 1)), plasticity = slope, loci = loci)
  }
  # habitat in time ---------------------------------------------------------------------------
  if (yes(0.3)) a$env_time <- per_axis(function(n) stats::runif(n, 20, 80))
  if (several && is.matrix(a$env_time)) a$env_time <- list(ax1 = a$env_time, ax2 = a$env_time)
  if (!several && yes(0.15)) {
    # the environment of one axis given as `env`, in place of that of the landscape
    a$env <- if (yes(0.5)) data.frame(ax1 = land$env) else matrix(land$env, m, 1)
  }
  if (yes(0.25)) a$omega_scale <- per_axis(function(n) stats::runif(n, 0.3, 3))
  if (yes(0.25)) a$env_var_scale <- time_matrix(function(n) stats::runif(n, 0.3, 3))
  if (yes(0.25)) a$canalization <- per_axis(function(n) stats::runif(n, 0, 0.95))
  if (yes(0.3)) {
    a$disturbance <- switch(pick(c("low", "all", "time")), low = 0.15, all = 1,
                            time = time_matrix(function(n) stats::runif(n) < 0.1) * 1)
  }
  # the start: often small, sometimes one individual, some sites empty ------------------------
  first <- if (is.matrix(ctl$microsites)) ctl$microsites[, 1] else rep_len(ctl$microsites, m)
  ini <- matrix(stats::rpois(m * k, pick(c(0.3, 2, 8))), m, k)
  if (yes(0.1)) ini[] <- 0
  if (sum(ini) == 0) ini[sample.int(m * k, 1)] <- 1  # the engine refuses an empty start
  for (i in seq_len(m)) {
    while (sum(ini[i, ]) > first[i]) {
      j <- which(ini[i, ] > 0)[1]
      ini[i, j] <- ini[i, j] - 1
    }
  }
  colnames(ini) <- sp
  a$initial <- if (yes(0.15)) as.data.frame(ini) else ini
  if (yes(0.2)) {
    open <- matrix(sample(c(1, 4, n_steps + 5), m * k, replace = TRUE), m, k)
    open[ini > 0] <- 1
    colnames(open) <- sp
    a$pool_from <- open
  }
  a$record_steps <- switch(pick(c("none", "all", "some", "first", "outside")), none = NULL,
                           all = seq_len(n_steps), some = c(3, 11, n_steps), first = 1,
                           outside = c(0, 2, n_steps, n_steps + 3))
  a
}

run <- function(a, seed) {
  a$control <- do.call(individual_control, a$control)
  set.seed(seed)
  suppressWarnings(do.call(simulate_individuals, a))
}

# what is compared between two runs: the populations and their genetic state at the last step
state <- function(r) {
  c(list(abundance = r$abundance),
    r$evolution[intersect(c("genetic", "genetic_variance", "phenotype", "plastic",
                            "allele_frequency"), names(r$evolution))])
}

# 2. The relations ----
# =================================================================================================
check_config <- function(seed) {
  a <- draw_config(seed)
  ctl <- a$control
  fec <- ctl$selection == "fecundity"
  several <- !is.data.frame(a$traits)
  drawn <- a
  a$initial <- as.matrix(a$initial)  # a data frame is taken as the matrix it holds (J2)
  rownames(a$initial) <- NULL
  m <- nrow(a$initial)
  k <- ncol(a$initial)
  n_steps <- a$n_steps
  sites <- paste0("site", seq_len(m))
  sp <- colnames(a$initial)
  label <- paste(c(sort(setdiff(names(a), c("landscape", "traits", "initial", "n_steps",
                                             "dispersal", "control", "record_steps"))),
                   ctl$selection, ctl$recruitment, if (several) "several",
                   if (!is.null(a$evolution$loci)) "loci"), collapse = "+")
  out <- list(seed = seed, options = label, error = NA_character_)
  base <- tryCatch(run(drawn, seed), error = identity)
  if (inherits(base, "error")) {
    out$error <- conditionMessage(base)
    return(out)
  }
  try_run <- function(b) tryCatch(run(b, seed), error = identity)
  same <- function(b, with = base) {
    r <- try_run(b)
    if (inherits(r, "error")) return(paste("error:", conditionMessage(r)))
    identical(state(r), state(with))
  }
  # J1, on the run with every step recorded and the snapshots kept ----------------------------
  full <- a
  full$record_steps <- seq_len(n_steps)
  full$control$snapshots <- TRUE
  f <- try_run(full)
  if (inherits(f, "error")) {
    out$J1_full <- paste("error:", conditionMessage(f))
    return(out)
  }
  ab <- f$abundance
  h <- f$history
  ev <- f$evolution
  d <- f$demography
  snaps <- f$individuals
  totals <- apply(h, c(1, 3), sum)
  mic <- if (is.matrix(ctl$microsites)) ctl$microsites[, seq_len(n_steps), drop = FALSE] else {
    matrix(rep_len(ctl$microsites, m), m, n_steps)
  }
  dist <- if (is.null(a$disturbance)) 0 else a$disturbance
  quiet <- all(dist == 0)
  still <- all(a$dispersal == 0) && is.null(a$stage_kernels)  # nobody changes site
  slope <- if (is.null(a$evolution)) 0 else a$evolution$plasticity
  loci <- a$evolution$loci
  by_cell <- function(s, x, fun) {
    as.numeric(tapply(x, list(factor(s$site, sites), factor(s$species, sp)), fun))
  }
  out$J1_values <- all(is.finite(h)) && all(h >= 0) && all(h == round(h)) &&
    identical(dimnames(ab), list(sites, sp))
  out$J1_microsites <- all(totals <= mic)
  out$J1_components <- !anyDuplicated(names(f)) && !anyDuplicated(names(ev))
  out$J1_last <- identical(as.numeric(h[, , n_steps]), as.numeric(ab)) &&
    identical(dim(ev$history)[length(dim(ev$history))], n_steps)
  absent <- ab == 0
  gen_na <- if (several) is.na(ev$genetic[, , 1]) else is.na(ev$genetic)
  out$J1_absent_na <- identical(as.logical(gen_na), as.logical(absent))
  if (!is.null(ev$allele_frequency)) {
    p <- ev$allele_frequency
    out$J1_frequency <- all(p[!is.na(p)] >= 0 & p[!is.na(p)] <= 1) &&
      identical(as.logical(is.na(p[, , 1])), as.logical(absent))
    if (!several) {
      # breeding values are the origin plus whole numbers of copies of allele 1
      copies <- unlist(lapply(snaps, function(s) (s$breeding_value - loci$origin) / loci$effect))
      mean_p <- loci$origin + 2 * loci$effect * apply(p, c(1, 2), sum)
      out$J1_loci <- all(abs(copies - round(copies)) < 1e-8) && all(copies > -1e-8) &&
        all(copies < 2 * loci$n + 1e-8) &&
        isTRUE(all.equal(as.numeric(mean_p), as.numeric(ev$genetic), tolerance = tol))
    }
  }
  last_mean <- if (several) ev$history[, , , n_steps] else ev$history[, , n_steps]
  out$J1_last_mean <- identical(as.numeric(last_mean), as.numeric(ev$genetic)) &&
    identical(as.numeric(if (several) ev$variance_history[, , , n_steps] else
      ev$variance_history[, , n_steps]), as.numeric(ev$genetic_variance))
  out$J1_demography <- all(d[, "individuals"] == colSums(totals)) &&
    all(d[, "occupied"] == colSums(totals > 0)) && all(d >= 0) && all(d[, "steps"] == 1) &&
    all(d[, "immigrants"] <= d[, "recruits"])
  counts <- vapply(snaps, function(s) by_cell(s, s$id, length), numeric(m * k))
  counts[is.na(counts)] <- 0
  ids <- unlist(lapply(snaps, function(s) s$id))
  out$J1_snapshot_counts <- identical(as.numeric(counts), as.numeric(h)) &&
    !any(vapply(snaps, function(s) anyDuplicated(s$id) > 0, NA)) &&
    (!fec || !anyDuplicated(ids))  # generations do not overlap with selection on fecundity
  bv <- if (several) paste0("breeding_value_", c("ax1", "ax2")) else "breeding_value"
  ph <- sub("breeding_value", "phenotype", bv)
  moments <- function(cols, fun) {
    vapply(snaps, function(s) unlist(lapply(cols, function(v) by_cell(s, s[[v]], fun))),
           numeric(m * k * length(cols)))
  }
  out$J1_snapshot_means <-
    isTRUE(all.equal(as.numeric(moments(bv, mean)), as.numeric(ev$history), tolerance = tol)) &&
    isTRUE(all.equal(as.numeric(moments(bv, stats::var)), as.numeric(ev$variance_history),
                     tolerance = 1e-6)) &&
    isTRUE(all.equal(as.numeric(moments(ph, mean)[, n_steps]), as.numeric(ev$phenotype),
                     tolerance = tol))
  plain <- all(slope == 0) && is.null(a$canalization) &&
    (is.null(a$evolution) || all(unlist(a$evolution$env_var) == 0))
  if (plain) {
    # nothing but the breeding value in the phenotype
    out$J1_phenotype <- all(vapply(snaps, function(s) {
      identical(unlist(s[bv], use.names = FALSE), unlist(s[ph], use.names = FALSE))
    }, NA))
  }
  # sites closed by `pool_from`, species absent at the start, sites nobody can reach
  closed <- array(FALSE, dim(h))
  if (!is.null(a$pool_from)) {
    for (t in seq_len(n_steps)) closed[, , t] <- a$pool_from > t
  }
  closed[, colSums(a$initial) == 0, ] <- TRUE
  if (still) closed[rep(a$initial == 0, n_steps)] <- TRUE
  out$J1_closed <- all(h[closed] == 0) && (!still || all(d[, "immigrants"] == 0))
  if (all(dist == 1)) out$J1_disturbed <- all(h == 0)
  if (is.matrix(dist) && fec) {
    # disturbance comes last in this life cycle
    out$J1_disturbed <- all(totals[dist[, seq_len(n_steps), drop = FALSE] == 1] == 0)
  }
  if (!several) {
    e_t <- if (is.null(a$env_time)) matrix(a$landscape$env, m, n_steps) else {
      a$env_time[, seq_len(n_steps), drop = FALSE]
    }
    out$J1_environment <- identical(as.numeric(ev$environment_history), as.numeric(e_t)) &&
      identical(as.numeric(ev$environment), as.numeric(e_t[, n_steps]))
    if (fec) {
      out$J1_site_env <- all(vapply(seq_len(n_steps), function(t) {
        identical(snaps[[t]]$microsite_env, e_t[match(snaps[[t]]$site, sites), t])
      }, NA))
    }
  }
  if (quiet && fec) {
    # the recruits of a snapshot are those of the next step; immigrants are born elsewhere
    born <- vapply(snaps, function(s) sum(s$recruits), 0)
    eggs <- vapply(snaps, function(s) sum(s$offspring), 0)
    moved <- vapply(snaps, function(s) sum(s$natal_site != s$site), 0)
    out$J1_flow <- all(born[-n_steps] == d[-1, "recruits"]) &&
      all(eggs[-n_steps] == d[-1, "offspring"]) && all(moved == d[, "immigrants"]) &&
      all(d[, "recruits"] == d[, "individuals"])
  }
  if (fec && n_steps > 1) {
    r_max <- if (several) Reduce(`*`, lapply(a$traits, function(x) x$r_max)) else a$traits$r_max
    out$J1_fecundity <- all(vapply(snaps[-n_steps], function(s) {
      r <- r_max[match(s$species, sp)]
      if (identical(ctl$fecundity_draw, "fixed") && ctl$recruitment != "lottery") {
        all(s$offspring == floor(r) | s$offspring == ceiling(r))
      } else if (identical(ctl$fecundity_draw, "fixed")) {
        all(s$offspring <= ceiling(r))
      } else identical(ctl$microsite_draw, "with_replacement") || all(s$offspring >= s$recruits)
    }, NA))
    if (still && quiet && ctl$recruitment != "viability" && !ctl$recruit_survival &&
          ctl$recruit_mortality == 0) {
      # a site recruits the smaller of its offspring and its microsites
      made <- vapply(snaps, function(s) as.numeric(tapply(s$offspring, factor(s$site, sites),
                                                           sum)), numeric(m))
      made[is.na(made)] <- 0
      out$J1_fill <- all(totals[, -1] == pmin(made[, -n_steps], mic[, -1]))
    }
  }
  fixed_phenotype <- ctl$plasticity != "labile" || (all(slope == 0) && is.null(a$canalization))
  if (fec && n_steps > 1 && !several && identical(ctl$fecundity_draw, "fixed") &&
        ctl$recruitment == "lottery" && is.null(a$stage_kernels$adult) && fixed_phenotype) {
    # fixed fecundity in the lottery: the whole part of w = r_max f(z, E) of the next step, or
    # one more, with the width of the species (or `omega`) times the factor of site and step
    width <- if (is.null(ctl$omega)) a$traits$sigma else rep_len(ctl$omega, k)
    out$J1_fixed_lottery <- all(vapply(seq_len(n_steps - 1), function(t) {
      s <- snaps[[t]]
      i <- match(s$site, sites)
      j <- match(s$species, sp)
      w_site <- if (is.null(a$omega_scale)) 1 else a$omega_scale[i, t + 1]
      w <- a$traits$r_max[j] *
        exp(-(s$phenotype - e_t[i, t + 1])^2 / (2 * (width[j] * w_site)^2))
      all(s$offspring >= floor(w - 1e-9) & s$offspring <= ceiling(w + 1e-9))
    }, NA))
  }
  if (!fec && n_steps > 1) {
    # an individual keeps its site, species and breeding value for life
    kept <- vapply(seq_len(n_steps - 1), function(t) {
      now <- snaps[[t]]
      nxt <- snaps[[t + 1]]
      i <- match(now$id, nxt$id)
      here <- !is.na(i)
      same_life <- identical(unname(as.list(now[here, c("site", "species", bv)])),
                             unname(as.list(nxt[i[here], c("site", "species", bv)])))
      # without disturbance and with as many microsites as before, the survivors stay
      same_life && (!quiet || any(mic[, t + 1] < mic[, t]) || identical(here, now$survived))
    }, NA)
    out$J1_lives <- all(kept)
  }
  if (quiet && !fec && !is.matrix(ctl$microsites)) {
    alive <- vapply(snaps, function(s) sum(s$survived), 0)
    born <- vapply(snaps, function(s) sum(s$offspring), 0)
    size <- colSums(totals)
    out$J1_flow <- all(alive[-n_steps] + d[-1, "recruits"] == size[-1]) &&
      all(born[-n_steps] == d[-1, "recruits"]) &&
      all(size[-n_steps] - alive[-n_steps] == d[-1, "deaths"])
  }
  # J2 ------------------------------------------------------------------------------------------
  out$J2_seed <- same(a)
  # J5: the records and the snapshots do not change the end ----------------------------------
  out$J5_record <- identical(state(f), state(base))
  none <- a
  none["record_steps"] <- list(NULL)
  none$control$snapshots <- FALSE
  out$J5_none <- same(none)
  # a run recorded at a few steps has the same records as the run recorded at every step
  rs <- sort(unique(c(1L, ceiling(n_steps / 2), n_steps)))
  few <- full
  few$record_steps <- rs
  w <- try_run(few)
  out$J5_few <- if (inherits(w, "error")) paste("error:", conditionMessage(w)) else {
    sums <- rowsum(d, findInterval(seq_len(n_steps) - 1, rs))
    at <- function(x) {
      if (is.null(x)) return(numeric(0))
      n <- length(dim(x))
      as.numeric(if (n == 3) x[, , rs] else if (n == 4) x[, , , rs] else x[, rs])
    }
    identical(as.numeric(w$history), at(h)) &&
      identical(as.numeric(w$evolution$history), at(ev$history)) &&
      identical(as.numeric(w$evolution$variance_history), at(ev$variance_history)) &&
      identical(as.numeric(w$evolution$plastic_history), at(ev$plastic_history)) &&
      identical(as.numeric(w$evolution$environment_history), at(ev$environment_history)) &&
      identical(unname(w$individuals), unname(snaps[rs])) &&
      identical(as.numeric(w$demography), as.numeric(sums)) &&
      identical(w$record_steps, rs)
  }
  # J7: the same input given by name in another order ----------------------------------------
  b <- a
  rownames(b$initial) <- sites
  b$initial <- b$initial[rev(sites), rev(sp), drop = FALSE]
  if (!is.null(a$pool_from)) {
    rownames(b$pool_from) <- sites
    b$pool_from <- b$pool_from[rev(sites), rev(sp), drop = FALSE]
  }
  for (o in c("env_time", "omega_scale", "canalization")) {
    if (is.list(a[[o]])) b[[o]] <- rev(a[[o]])
  }
  out$J7_names <- same(b)
  # J3: off values ------------------------------------------------------------------------------
  ones <- matrix(1, m, n_steps)
  off <- list(disturbance = ones * 0, omega_scale = ones, env_var_scale = ones,
              canalization = ones * 0)
  for (o in names(off)) {
    if (is.null(a[[o]])) out[[paste0("J3_", o)]] <- same(utils::modifyList(a, off[o]))
  }
  if (is.null(a$env_time)) {
    b <- a
    b$env_time <- if (several) {
      list(ax1 = ones * a$env$ax1, ax2 = ones * a$env$ax2)
    } else ones * a$landscape$env
    out$J3_env_time <- same(b)
    # in a constant environment developmental and labile plasticity are the same run
    # (not with canalization by step, which labile follows and developmental keeps)
    # (nor with an adult kernel: labile follows the site the adult reached)
    if (ctl$plasticity != "natal" && is.null(a$canalization) && is.null(a$stage_kernels$adult)) {
      b <- a
      b$control$plasticity <- setdiff(c("developmental", "labile"), ctl$plasticity)
      out$J3_labile <- same(b)
    }
  }
  if (all(a$dispersal == 0) && is.null(a$stage_kernels) && ctl$plasticity != "labile" &&
        (fec || ctl$microsite_sd == 0)) {
    # without dispersal nor differences among microsites, natal is developmental
    b <- a
    b$control$plasticity <- setdiff(c("developmental", "natal"), ctl$plasticity)
    out$J3_natal <- same(b)
  }
  if (length(ctl$microsites) == 1) {
    b <- a
    b$control$microsites <- rep(ctl$microsites, m)
    out$J3_microsites_site <- same(b)
    b$control$microsites <- ones * ctl$microsites
    out$J3_microsites_time <- same(b)
  }
  if (!fec && length(ctl$capacity) == 1) {
    b <- a
    b$control$capacity <- rep(ctl$capacity, m)
    out$J3_capacity_site <- same(b)
    b$control$capacity <- ones * ctl$capacity
    out$J3_capacity_time <- same(b)
  }
  if (length(a$dispersal) == 1) {
    out$J3_dispersal <- same(utils::modifyList(a, list(dispersal = rep(a$dispersal, k))))
  }
  if (is.null(a$evolution)) {
    b <- a
    b$evolution <- evolution_control(genetic_var = if (several) diag(2) * 0 else 0)
    out$J3_evolution <- same(b)
  }
  if (is.null(a$omega_scale)) {
    # a constant factor s is the run of sigma times s (or omega times s), to the last bit
    b <- a
    b$omega_scale <- ones * 2
    scaled <- a
    if (!is.null(ctl$omega)) scaled$control$omega <- ctl$omega * 2 else if (several) {
      cor <- attr(a$traits, "niche_cor")
      scaled$traits <- lapply(a$traits, function(x) transform(x, sigma = sigma * 2))
      if (!is.null(cor)) scaled$traits <- niche_correlation(scaled$traits, cor)
    } else scaled$traits$sigma <- a$traits$sigma * 2
    r <- try_run(scaled)
    out$J3_omega_constant <- if (inherits(r, "error")) {
      paste("error:", conditionMessage(r))
    } else same(b, with = r)
  }
  # columns beyond `n_steps` are not read
  trim <- function(x) {
    if (is.list(x)) return(lapply(x, trim))
    if (length(dim(x)) == 3) x[, seq_len(n_steps), , drop = FALSE] else {
      x[, seq_len(n_steps), drop = FALSE]
    }
  }
  b <- a
  for (o in c("env_time", "omega_scale", "env_var_scale", "canalization", "disturbance")) {
    if (length(dim(a[[o]])) > 1 || is.list(a[[o]])) b[[o]] <- trim(a[[o]])
  }
  for (o in c("microsites", "capacity")) {
    if (is.matrix(ctl[[o]])) b$control[[o]] <- trim(ctl[[o]])
  }
  out$J3_spare_columns <- same(b)
  # J4: the same draws, longer run, recorded at step T -----------------------------------------
  long <- a
  long$n_steps <- n_steps + extra
  pad <- function(x) {
    if (is.list(x)) return(lapply(x, pad))
    # the columns in use and the last of them again: with selection on survival the draws
    # depend on the most microsites a site has over the run, which must then stay the same
    cols <- c(seq_len(n_steps), rep(n_steps, extra))
    if (length(dim(x)) == 3) x[, cols, , drop = FALSE] else x[, cols, drop = FALSE]
  }
  for (o in c("env_time", "omega_scale", "env_var_scale", "canalization", "disturbance")) {
    if (length(dim(a[[o]])) > 1 || is.list(a[[o]])) long[[o]] <- pad(a[[o]])
  }
  for (o in c("microsites", "capacity")) {
    if (is.matrix(ctl[[o]])) long$control[[o]] <- pad(ctl[[o]])
  }
  long$record_steps <- n_steps
  l <- try_run(long)
  out$J4_prefix <- if (inherits(l, "error")) paste("error:", conditionMessage(l)) else {
    mean_at <- if (several) l$evolution$history[, , , 1] else l$evolution$history[, , 1]
    identical(as.numeric(l$history[, , 1]), as.numeric(base$abundance)) &&
      identical(as.numeric(mean_at), as.numeric(base$evolution$genetic))
  }
  # J6: readers ---------------------------------------------------------------------------------
  reader <- function(expr) {
    r <- tryCatch({
      utils::capture.output(suppressWarnings(expr))
      TRUE
    }, error = function(e) paste("error:", conditionMessage(e)))
    r
  }
  out$J6_print <- reader(print(f))
  out$J6_maladaptation <- reader(maladaptation(f))
  out$J6_sample <- reader(sample_individuals(f, n = 3, source = "snapshot"))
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

  relations <- unique(unlist(lapply(res, function(r) grep("^J[1-7]_", names(r), value = TRUE))))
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
          "data-raw/bughunt_individuals.rds")
  cat(stamp(), "done\n")
}
