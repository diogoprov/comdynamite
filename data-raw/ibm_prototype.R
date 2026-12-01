# Prototype of an individual-based engine, item (i) of block L of dev/ROADMAP.md: can a pure,
# vectorised R engine with individuals run the case of Leibold et al. (2019, PNAS 116:
# 2612-2617, doi:10.1073/pnas.1808615116) fast enough for the studies of block L, and with an
# output that fits the class `mc_sim`, or is it worth building on an existing MIT package?
#
# Candidates. `individual` (mrc-ide) was archived on CRAN on 2022-08-08, so it cannot go in
# Suggests and is left out. `IBMPopSim` 1.1.0 (CRAN, MIT) compiles each model in C++ on the
# machine of the user and imports dplyr, readr and ggplot2; it is run on the same case only to
# measure its cost.
#
# Design, fixed before running (2026-11-30). The case of data-raw/replication_leibold2019.R:
# a 10 x 10 grid with patch types 40 and 60 at random, half each; two species with optima 40
# and 60, each filling the patches of its type with 400 individuals at the start (40,000
# individuals); Gaussian niche of width sigma = 20 with r_max = 5, as in growth_rates();
# 400 microsites per patch, filled by lottery among the offspring present, so that K = 400
# pooled over species; dispersal of each offspring with probability 10 / 400 to another
# patch drawn from the kernel exp(-distance / 0.5); whole-patch extinction 0.01 per
# generation; non-overlapping generations. Each individual carries a breeding value; its
# phenotype adds a non-genetic deviation with variance 4. Two modes of inheritance:
# clonal (the offspring keeps the breeding value of its parent) and sexual (the mean of two
# parents of the same species and patch plus a segregation deviation with variance G / 2,
# G = 4). Fecundity is Poisson with mean equal to the growth rate of the phenotype of the
# individual. 1000 generations, one replicate per mode for the timing, on one core of the
# machine of the author (Apple silicon).
#
# Criteria fixed before running:
#   L-a the pure R engine takes at most 1 s per generation with 40,000 individuals in both
#       modes, so that 10,000 generations and 10 replicates take less than 30 h on 12 cores;
#   L-b its output has class `mc_sim`, with `history` (patches x species x recorded steps),
#       the mean and variance of breeding values per population in `evolution`, and
#       snapshots of individuals at `record_steps`, and summary_stats(), persistence() and
#       maladaptation() run on it without changes to those functions;
#   L-c an external package is adopted only if it is at least 5 times faster than the pure
#       R engine on the same case and needs neither a compiler on the machine of the user
#       nor new heavy dependencies (dplyr, readr); otherwise the engine stays in pure R.
# Not a criterion, but checked: without dispersal, extinction or evolution, every patch
# stays at 400 individuals and the species of each patch does not change.
#
# Result (2026-11-30, 1000 generations, one replicate per mode, one core of an Apple M5 Pro,
# R 4.6.1): L-a and L-b passed in both modes. The engine took 0.0084 s per generation in the
# clonal mode and 0.0114 s in the sexual mode, with about 39,000 adults and 190,000 offspring
# per generation, so 10,000 generations and 10 replicates would take about 2 min on 12 cores.
# summary_stats(), persistence() and maladaptation() ran on the output with no change to R/.
# The sanity check passed. Both species persisted in both modes; the mean genetic variance
# per population fell from 4 to 0.4 in the clonal mode, which has no mutation, and stayed near
# 4.1 in the sexual mode. L-c: IBMPopSim took 0.072 s per generation on its translation of the
# case (data-raw/ibm_prototype_ibmpopsim.R), about 6 to 9 times slower than the pure R engine,
# besides needing a compiler, so the engine stays in pure R. Post hoc profile (300
# generations): the order() of the lottery took 25% to 43% of the time.

# ---- prototype engine (provisional; lives here, not in R/) --------------------------------
#
# Choices where the design above is silent, fixed while writing the engine and before the
# timing run:
# * order of events in a generation: reproduction of the adults, dispersal of the offspring,
#   lottery for the microsites of each patch, death of all adults, whole-patch extinction,
#   record. Extinction comes at the end of the step, as the losses of mc_dynamics(), so a
#   patch that went extinct is recorded empty and is recolonised from the next generation on;
# * initial breeding values: the optimum of the species plus N(0, genetic_var), in both
#   modes. With genetic_var = 0 every individual has the optimum of its species and, since
#   the segregation variance is then 0 too, there is no evolution;
# * the non-genetic deviation N(0, env_var) is drawn once, when the individual takes its
#   microsite (at the start for the founders), and the phenotype it gives is the one used
#   for its fecundity;
# * sexual mode: hermaphrodites. The mother is the individual whose Poisson fecundity made
#   the offspring; the father is drawn among the adults of the same species in the patch of
#   the mother (before dispersal), with probability proportional to the growth rate of their
#   phenotypes, so that selection acts equally through both parents. Selfing is not excluded
#   (probability about 1 / 400 in a full patch, and the only option for a lone individual).
#   The segregation deviation has the constant variance genetic_var / 2;
# * clonal mode has no mutation, so its genetic variance can only fall;
# * the dispersal kernel is the matrix of the landscape (zero diagonal, rows summing to 1),
#   so a dispersing offspring always leaves its patch and none leaves the grid;
# * breeding values and phenotypes are assigned only to the offspring that win a microsite.
#   Offspring are exchangeable until the lottery, so this is the same model at less cost.
#
# Explicit loci (argument `loci`, added for data-raw/ibm_loci.R after the runs above; with
# `loci = NULL`, the default, the engine draws the same random numbers as before and gives
# the same output for the same seed):
# * `loci = list(n, effect, mutation, initial)`: `n` diploid loci with alleles 0 and 1, the
#   breeding value being `effect` times the number of 1 alleles among the 2 n copies (no
#   origin); `initial` is a matrix of species x loci with the allele (0 or 1) for which the
#   founders of each species are homozygous. Left out, the first optimum / (2 effect) loci
#   of each species are homozygous for allele 1, as loci_initial() of R/loci.R with origin 0;
# * only with inheritance = "sexual" (an error otherwise); `genetic_var` is not used: the
#   founders have no deviation and there is no segregation deviation, the variance coming
#   from the genotypes alone;
# * genotypes are an integer matrix of individuals x 2 n, the copy received from the mother
#   in the first n columns and that from the father in the last n. Mother and father are
#   chosen as in the sexual mode; each passes, for each locus independently, one of its two
#   copies with probability 1 / 2 (free recombination). The number of mutations of a
#   generation is binomial on all the copies passed to the winners of the lottery, with
#   probability `mutation`, at positions drawn without replacement; a mutation flips the
#   allele (0 to 1 or 1 to 0);
# * the frequency of allele 1 of each population at the end goes to
#   `evolution$allele_frequency` (sites x species x loci, NA where absent).

simulate_individuals_proto <- function(landscape, traits, initial, n_steps = 1000,
                                       record_steps = NULL, dispersal = 0.025,
                                       disturbance = 0.01, microsites = 400, env_var = 4,
                                       genetic_var = 4,
                                       inheritance = c("clonal", "sexual"), loci = NULL) {
  inheritance <- match.arg(inheritance)
  stopifnot(inherits(landscape, "mc_landscape"), is.matrix(initial),
            all(c("optimum", "sigma", "r_max") %in% names(traits)),
            nrow(initial) == length(landscape$env), ncol(initial) == nrow(traits))
  env <- landscape$env
  m <- length(env)
  k <- nrow(traits)
  sites <- paste0("site", seq_len(m))
  species <- rownames(traits)
  labels <- list(sites, species)
  r_max <- traits$r_max
  two_sigma2 <- 2 * traits$sigma^2
  cap <- rep_len(as.integer(microsites), m)
  sd_e <- sqrt(env_var)
  sd_seg <- sqrt(genetic_var / 2)
  record_steps <- record_steps %||% n_steps
  record_steps <- sort(unique(record_steps[record_steps >= 1 & record_steps <= n_steps]))
  n_rec <- length(record_steps)
  step_names <- paste0("step", format(record_steps, scientific = FALSE, trim = TRUE))
  with_loci <- !is.null(loci)
  if (with_loci) {
    if (inheritance != "sexual") {
      stop("`loci` need `inheritance = \"sexual\"`", call. = FALSE)
    }
    stopifnot(is.list(loci), all(c("n", "effect", "mutation") %in% names(loci)),
              loci$n >= 1, loci$effect > 0, loci$mutation >= 0, loci$mutation <= 0.5)
    n_loci <- as.integer(loci$n)
    if (is.null(loci$initial)) {
      full <- traits$optimum / (2 * loci$effect)
      stopifnot(abs(full - round(full)) < 1e-8, full >= 0, full <= n_loci)
      loci$initial <- outer(round(full), seq_len(n_loci), ">=") * 1L
    }
    stopifnot(is.matrix(loci$initial), identical(dim(loci$initial), c(k, n_loci)),
              all(loci$initial %in% 0:1))
    storage.mode(loci$initial) <- "integer"
    dimnames(loci$initial) <- list(species, paste0("locus", seq_len(n_loci)))
    locus_col <- seq_len(n_loci) - 1L
  }

  # cumulative dispersal probabilities of each source patch, laid end to end with source
  # i shifted by i - 1, so that one findInterval() draws the destinations of all dispersers
  kernel <- landscape$dispersal
  if (is.null(kernel)) {
    kernel <- matrix(1 / (m - 1), m, m)
    diag(kernel) <- 0
  }
  cum <- t(apply(kernel, 1, cumsum))
  cum[, m] <- 1
  cum_flat <- as.vector(t(cum)) + rep(seq_len(m) - 1, each = m)

  # founders: one row per individual, ordered by patch
  count0 <- as.vector(t(initial))
  patch <- rep.int(rep(seq_len(m), each = k), count0)
  sp <- rep.int(rep(seq_len(k), m), count0)
  if (with_loci) {
    geno <- loci$initial[sp, c(seq_len(n_loci), seq_len(n_loci)), drop = FALSE]
    dimnames(geno) <- NULL
    a <- loci$effect * rowSums(geno)
  } else {
    a <- traits$optimum[sp] + stats::rnorm(length(sp), 0, sqrt(genetic_var))
  }
  z <- a + stats::rnorm(length(sp), 0, sd_e)

  history <- array(0L, c(m, k, n_rec), dimnames = c(labels, list(step_names)))
  z_history <- v_history <- array(NA_real_, c(m, k, n_rec),
                                  dimnames = c(labels, list(step_names)))
  snapshots <- stats::setNames(vector("list", n_rec), step_names)
  # counts, means and variances (n - 1) of the breeding values of each population
  populations <- function() {
    g <- (sp - 1L) * m + patch
    n <- tabulate(g, m * k)
    s1 <- s2 <- numeric(m * k)
    if (length(g)) {
      r1 <- rowsum(a, g)
      at <- as.integer(rownames(r1))
      s1[at] <- r1
      s2[at] <- rowsum(a^2, g)
    }
    mean <- ifelse(n > 0, s1 / n, NA_real_)
    var <- ifelse(n > 1, pmax(s2 - n * mean^2, 0) / (n - 1), NA_real_)
    list(n = matrix(n, m, k, dimnames = labels), mean = matrix(mean, m, k, dimnames = labels),
         var = matrix(var, m, k, dimnames = labels))
  }
  adults <- offspring <- 0
  none <- integer(0)

  for (step in seq_len(n_steps)) {
    n <- length(patch)
    adults <- adults + n
    n_off <- 0L
    if (n > 0) {
      w <- r_max[sp] * exp(-(env[patch] - z)^2 / two_sigma2[sp])
      born <- stats::rpois(n, w)
      n_off <- sum(born)
    }
    if (n_off == 0L) {
      patch <- sp <- none
      a <- z <- numeric(0)
      if (with_loci) geno <- geno[none, , drop = FALSE]
    } else {
      offspring <- offspring + n_off
      parent <- rep.int(seq_len(n), born)
      dest <- patch[parent]
      # dispersal: each offspring leaves with probability `dispersal`
      n_move <- stats::rbinom(1, n_off, dispersal)
      if (n_move > 0) {
        mover <- sample.int(n_off, n_move)
        from <- dest[mover]
        to <- findInterval(stats::runif(n_move) + (from - 1L), cum_flat) - (from - 1L) * m + 1L
        dest[mover] <- pmin.int(pmax.int(to, 1L), m)
      }
      # lottery: the offspring of each patch in random order, the first `cap` take a microsite
      ord <- order(dest + stats::runif(n_off))
      present <- tabulate(dest, m)
      rank <- seq_len(n_off) - rep.int(cumsum(present) - present, present)
      winner <- ord[rank <= rep.int(cap, present)]
      mother <- parent[winner]
      n_new <- length(winner)
      new_a <- if (inheritance == "clonal") a[mother] else {
        # fathers: weighted draw within the population (patch and species) of the mother
        g <- (patch - 1L) * k + sp
        og <- order(g)
        cw <- cumsum(w[og])
        size <- tabulate(g, m * k)
        last <- cumsum(size)
        first <- last - size + 1L
        gm <- g[mother]
        before <- c(0, cw)[first[gm]]
        pos <- findInterval(before + stats::runif(n_new) * (cw[last[gm]] - before), cw) + 1L
        father <- og[pmin.int(pmax.int(pos, first[gm]), last[gm])]
        if (with_loci) {
          # gametes: for each locus, one of the two copies of the parent (column offset 0
          # or n_loci), read from the genotype matrix by linear index for all winners at once
          col <- rep(locus_col, each = n_new)
          draws <- n_new * n_loci
          egg <- geno[rep.int(mother, n_loci) +
                        (col + n_loci * (sample.int(2L, draws, replace = TRUE) - 1L)) * n]
          sperm <- geno[rep.int(father, n_loci) +
                          (col + n_loci * (sample.int(2L, draws, replace = TRUE) - 1L)) * n]
          new_geno <- matrix(c(egg, sperm), n_new, 2L * n_loci)
          n_mut <- stats::rbinom(1, 2L * draws, loci$mutation)
          if (n_mut > 0) {
            hit_copy <- sample.int(2L * draws, n_mut)
            new_geno[hit_copy] <- 1L - new_geno[hit_copy]
          }
          loci$effect * rowSums(new_geno)
        } else {
          (a[mother] + a[father]) / 2 + stats::rnorm(n_new, 0, sd_seg)
        }
      }
      new_sp <- sp[mother]
      new_patch <- dest[winner]
      new_z <- new_a + stats::rnorm(n_new, 0, sd_e)
      # whole-patch extinction at the end of the generation
      hit <- stats::runif(m) < disturbance
      if (any(hit)) {
        keep <- !hit[new_patch]
        new_patch <- new_patch[keep]
        new_sp <- new_sp[keep]
        new_a <- new_a[keep]
        new_z <- new_z[keep]
        if (with_loci) new_geno <- new_geno[keep, , drop = FALSE]
      }
      if (with_loci) geno <- new_geno
      patch <- new_patch
      sp <- new_sp
      a <- new_a
      z <- new_z
    }
    at <- match(step, record_steps)
    if (!is.na(at)) {
      pop <- populations()
      history[, , at] <- pop$n
      z_history[, , at] <- pop$mean
      v_history[, , at] <- pop$var
      snapshots[[at]] <- data.frame(site = sites[patch], species = species[sp],
                                    breeding_value = a, phenotype = z,
                                    stringsAsFactors = FALSE)
    }
  }

  pop <- populations()
  zero <- pop$mean * 0  # no plasticity: 0 where present, NA where absent
  settings <- list(genetic_var = stats::setNames(rep(genetic_var, k), species),
                   env_var = stats::setNames(rep(env_var, k), species),
                   inheritance = inheritance)
  evolution <- list(genetic = pop$mean, plastic = zero, phenotype = pop$mean,
                    history = z_history, environment = env,
                    environment_history = matrix(env, m, n_rec,
                                                 dimnames = list(sites, step_names)),
                    reference = env, genetic_variance = pop$var,
                    variance_history = v_history,
                    settings = structure(settings, class = "mc_evolution"))
  if (with_loci) {
    # frequency of allele 1 at each locus in each population (sites x species x loci)
    freq <- array(NA_real_, c(m, k, n_loci),
                  dimnames = c(labels, list(colnames(loci$initial))))
    if (length(patch)) {
      g <- (sp - 1L) * m + patch
      ones <- rowsum(geno[, seq_len(n_loci), drop = FALSE] +
                       geno[, n_loci + seq_len(n_loci), drop = FALSE], g)
      at <- as.integer(rownames(ones))
      freq[rep(at, n_loci) + rep(locus_col * (m * k), each = length(at))] <-
        ones / (2 * as.vector(pop$n)[at])
    }
    evolution$allele_frequency <- freq
    evolution$settings$loci <- loci
  }
  storage.mode(pop$n) <- "integer"
  structure(list(abundance = pop$n, history = history, record_steps = record_steps,
                 n_steps = n_steps, evolution = evolution, individuals = snapshots,
                 landscape = landscape, env = NULL, traits = traits, alpha = NULL,
                 dispersal = dispersal, extirpation = 0, disturbance = disturbance,
                 pool = NULL, tree = NULL, recruitment = "lottery", microsites = microsites,
                 mortality = 1, inheritance = inheritance,
                 effort = c(adults = adults / n_steps, offspring = offspring / n_steps)),
            class = "mc_sim")
}

# ---- main block: sanity check, timing and criteria L-a and L-b ------------------------------

if (sys.nframe() == 0) {
  suppressMessages(devtools::load_all(".", quiet = TRUE))
  options(comdynamite.cite = FALSE)

  side <- 10
  xy <- expand.grid(x = seq_len(side) - 1, y = seq_len(side) - 1)
  species <- c("sp1", "sp2")
  set.seed(1)
  env <- sample(rep(c(40, 60), side^2 / 2))
  ls <- landscape_points(xy, env, disp_scale = 0.5)
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = species)
  initial <- cbind(sp1 = (env == 40) * 400L, sp2 = (env == 60) * 400L)
  settings <- list(side = side, env = env, traits = traits, microsites = 400, nm = 10,
                   dispersal = 10 / 400, disp_scale = 0.5, disturbance = 0.01, env_var = 4,
                   genetic_var = 4, n_steps = 1000, record_every = 100, seed = 1,
                   r_version = R.version.string, machine = Sys.info()[["machine"]],
                   cpu = tryCatch(system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
                                  error = function(e) NA_character_))
  modes <- c("clonal", "sexual")

  # (a) sanity check: no dispersal, no extinction, no evolution
  sanity <- lapply(stats::setNames(modes, modes), function(mode) {
    set.seed(2)
    s <- simulate_individuals_proto(ls, traits, initial, n_steps = 50, record_steps = 1:50,
                                    dispersal = 0, disturbance = 0, microsites = 400,
                                    env_var = 4, genetic_var = 0, inheritance = mode)
    same <- all(vapply(seq_len(dim(s$history)[3]),
                       function(t) all(s$history[, , t] == initial), logical(1)))
    list(all_400 = all(apply(s$history, c(1, 3), sum) == 400), species_unchanged = same,
         breeding_fixed = all(abs(s$evolution$history - rep(initial > 0, 50) *
                                    rep(traits$optimum, each = side^2)) < 1e-12 |
                                rep(initial == 0, 50), na.rm = TRUE))
  })
  for (mode in modes) {
    cat(sprintf("sanity (%s): all patches at 400 = %s; species unchanged = %s; breeding values fixed = %s\n",
                mode, sanity[[mode]]$all_400, sanity[[mode]]$species_unchanged,
                sanity[[mode]]$breeding_fixed))
  }

  # (b) timing: 1000 generations, one replicate per mode, one core
  record <- seq(settings$record_every, settings$n_steps, settings$record_every)
  runs <- lapply(stats::setNames(modes, modes), function(mode) {
    set.seed(settings$seed)
    time <- system.time(
      sim <- simulate_individuals_proto(ls, traits, initial, n_steps = settings$n_steps,
                                        record_steps = record,
                                        dispersal = settings$dispersal,
                                        disturbance = settings$disturbance,
                                        microsites = settings$microsites,
                                        env_var = settings$env_var,
                                        genetic_var = settings$genetic_var, inheritance = mode)
    )
    list(sim = sim, time = time)
  })
  timing <- do.call(rbind, lapply(modes, function(mode) {
    r <- runs[[mode]]
    data.frame(inheritance = mode, generations = settings$n_steps,
               elapsed_s = unname(r$time["elapsed"]),
               s_per_generation = unname(r$time["elapsed"]) / settings$n_steps,
               individuals_start = sum(initial), individuals_end = sum(r$sim$abundance),
               adults_per_generation = unname(r$sim$effort["adults"]),
               offspring_per_generation = unname(r$sim$effort["offspring"]),
               both_species = all(colSums(r$sim$abundance) > 0),
               mean_genetic_variance = mean(r$sim$evolution$genetic_variance, na.rm = TRUE))
  }))
  print(timing, row.names = FALSE)

  # (c) criterion L-b: shape of the output and the three functions, unchanged
  attempt <- function(expr) {
    tryCatch({
      force(expr)
      list(pass = TRUE, error = NA_character_)
    }, error = function(e) list(pass = FALSE, error = conditionMessage(e)))
  }
  l_b <- lapply(stats::setNames(modes, modes), function(mode) {
    sim <- runs[[mode]]$sim
    shape <- as.integer(c(side^2, 2, length(record)))
    snap <- sim$individuals
    structure_ok <- c(
      class = inherits(sim, "mc_sim"),
      history = identical(unname(dim(sim$history)), unname(shape)),
      breeding_mean = identical(unname(dim(sim$evolution$history)), unname(shape)),
      breeding_variance = identical(dim(sim$evolution$genetic_variance), shape[1:2]) &&
        identical(unname(dim(sim$evolution$variance_history)), unname(shape)),
      snapshots = length(snap) == length(record) &&
        all(vapply(snap, function(d) {
          is.data.frame(d) &&
            all(c("site", "species", "breeding_value", "phenotype") %in% names(d))
        }, logical(1))) &&
        all(vapply(seq_along(snap), function(i) nrow(snap[[i]]) == sum(sim$history[, , i]),
                   logical(1)))
    )
    calls <- list(summary_stats = attempt(summary_stats(sim)),
                  persistence = attempt(persistence(sim)),
                  maladaptation = attempt(maladaptation(sim)),
                  maladaptation_step = attempt(maladaptation(sim, step = record[5])))
    list(structure = structure_ok, calls = calls,
         pass = all(structure_ok) && all(vapply(calls, `[[`, logical(1), "pass")))
  })
  for (mode in modes) {
    b <- l_b[[mode]]
    cat(sprintf("L-b (%s): %s\n", mode, if (b$pass) "pass" else "FAIL"))
    cat("  structure:", paste(names(b$structure), b$structure, sep = " = ", collapse = "; "),
        "\n")
    for (f in names(b$calls)) {
      cat(sprintf("  %s(): %s\n", f, if (b$calls[[f]]$pass) "ran" else
        paste("ERROR:", b$calls[[f]]$error)))
    }
  }

  # (d) criterion L-a: at most 1 s per generation in both modes
  l_a <- all(timing$s_per_generation <= 1)
  cat(sprintf("L-a (<= 1 s per generation in both modes): %s (%s)\n",
              if (l_a) "pass" else "FAIL",
              paste(sprintf("%s %.4f s", timing$inheritance, timing$s_per_generation),
                    collapse = ", ")))
  # 10,000 generations and 10 replicates per mode, on 12 cores, in hours
  projected_h <- stats::setNames(timing$s_per_generation * 1e4 * 10 / 12 / 3600, modes)

  # post hoc (after the main run, not part of the criteria): where the time goes
  profile <- lapply(stats::setNames(modes, modes), function(mode) {
    file <- tempfile()
    set.seed(3)
    Rprof(file, interval = 0.005)
    simulate_individuals_proto(ls, traits, initial, n_steps = 300, record_steps = 300,
                               dispersal = settings$dispersal,
                               disturbance = settings$disturbance, microsites = 400,
                               env_var = 4, genetic_var = 4, inheritance = mode)
    Rprof(NULL)
    self <- summaryRprof(file)$by.self
    unlink(file)
    utils::head(self[, c("self.time", "self.pct")], 8)
  })
  cat("post hoc profile (share of self time, 300 generations):\n")
  for (mode in modes) {
    cat(" ", mode, ":", paste(sprintf("%s %.0f%%", rownames(profile[[mode]]),
                                      profile[[mode]]$self.pct), collapse = ", "), "\n")
  }

  # (e) save
  saveRDS(list(settings = settings, sanity = sanity, timing = timing,
               criteria = list(l_a = l_a, l_b = vapply(l_b, `[[`, logical(1), "pass"),
                               l_b_detail = l_b, projected_hours_12_cores = projected_h),
               post_hoc_profile = profile,
               summaries = lapply(runs, function(r) {
                 list(history_totals = apply(r$sim$history, c(2, 3), sum),
                      mean_breeding = apply(r$sim$evolution$history, c(2, 3), mean,
                                            na.rm = TRUE),
                      mean_variance = apply(r$sim$evolution$variance_history, c(2, 3), mean,
                                            na.rm = TRUE))
               })),
          "data-raw/ibm_prototype.rds", compress = "xz")
}
