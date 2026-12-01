# Selection on survival with overlapping generations in the prototype individual-based engine
# (data-raw/ibm_prototype.R), block L of dev/ROADMAP.md: in the model of Leibold et al. (2019,
# PNAS 116: 2612-2617, doi:10.1073/pnas.1808615116) selection acts only on survival, at each
# time step, and the number of offspring of a patch depends only on its density (their SI
# Appendix, Table S2, as described in vignettes/articles/replication-leibold.Rmd, section
# "Stronger selection"). The population engine could only approximate this with narrower
# niches (data-raw/sigma_leibold2019.R), and the individual engine with selection on fecundity
# and the loci of their model gave no local dominance (data-raw/ibm_loci.R). Does selection on
# survival, carried by individuals, give it?
#
# Design, fixed before running (2026-11-30). Landscape as in data-raw/ibm_loci.R: 10 x 10
# grid, patch types 40 and 60 at random (seed 1000 + replicate, then sample(rep(c(40, 60),
# 50))), each species filling the patches of its type with 400 individuals at the start, 400
# microsites per patch, kernel exp(-distance / 0.5). Genetics as in data-raw/ibm_loci.R: 10
# diploid loci of additive effect 5, founders homozygous (allele 1 at 4 loci for the species of
# type 40 and at 6 for that of type 60), free recombination, mutation flipping each copy passed
# to an offspring with probability mu, phenotype = breeding value + N(0, 4). Demography, per
# time step:
#   1. each adult survives with probability (1 - d) exp(-(z - E)^2 / (2 omega^2)), d = 0.1,
#      omega = 20 (their width 0.2), z its phenotype and E the environment of its patch;
#   2. each adult alive at the start of the step produces a Poisson number of offspring with
#      mean 1, whatever its phenotype (our choice: their fecundity was not checked, and with
#      mean 1 offspring outnumber the vacancies of a patch by far); the father of each
#      offspring is drawn at random among the adults of the species of the mother in her
#      patch, since selection has already acted through survival;
#   3. each offspring disperses with probability Nm / 400 to a patch drawn from the kernel;
#   4. the microsites left vacant by the adults that died are filled by lottery among the
#      offspring present in each patch (local and immigrant); offspring that do not recruit
#      die;
#   5. whole-patch extinction with probability 1 - 0.99^(1/10) per step (0.01 per generation).
# One generation is 1 / d = 10 time steps. Settings: mu = 1e-4 (theirs) with Nm in {1, 10,
# 100}, and mu = 1e-3 with Nm = 10; 5000 generations (50,000 steps); 10 replicates per
# setting; patch classes at generation 5000 as in data-raw/replication_leibold2019.R
# (dominated by the pre-adapted species, switched, or shared, with dominance at 90% of the
# individuals of the patch).
#
# Hypotheses, judged with Nm = 10 and mu = 1e-4 on the runs that keep both species at
# generation 5000, with classes pooled over runs:
#   H-S1 local dominance: shared patches make up less than 10% of the occupied patches;
#   H-S2 evolution-mediated priority effects: switched patches make up at least 25% of the
#        occupied patches (the reading of data-raw/ibm_loci.R, H-M2);
#   H-S3 the share of switched patches is at least 5 percentage points higher than with
#        selection on fecundity and the same loci (data-raw/ibm_loci.R, individual engine,
#        mu = 1e-4, Nm = 10: 0%).
# The local dominance of their model requires H-S1 and H-S2 together. The other settings are
# descriptive. A hypothesis with fewer than three runs keeping both species is reported as not
# evaluable. Not a criterion, but checked: with survival independent of the phenotype (no
# selection, omega infinite), no dispersal and no extinction, every patch stays at 400
# individuals and the mean lifespan is close to 1 / d = 10 steps.
#
# Result (2026-11-30, 16.8 min on 12 cores): local dominance was not obtained. All 40 runs
# kept both species. With mu = 1e-4 and Nm = 10, 99.0% of the occupied patches were held by
# the pre-adapted species, 1.0% were shared and none switched, so H-S1 was supported and H-S2
# and H-S3 were not (0% switched, against 0% with selection on fecundity). The other settings
# gave the same species sorting: 98.4%, 98.5% and 98.3% of patches held by the pre-adapted
# species with Nm = 1 and 100 (mu = 1e-4) and with mu = 1e-3 (Nm = 10); switched patches
# appeared only with Nm = 1 (0.9%), and shared patches stayed below 2% even with Nm = 100. The
# genetic variance at the end was 0.28 to 0.36 with mu = 1e-4 and 3.0 with 1e-3, against 1.99
# and 24.3 with selection on fecundity (data-raw/ibm_loci.R). The sanity check passed (400
# individuals in every patch, mean lifespan 10.0 steps), and the engine took 0.003 s per step
# on one core. Selection on survival at each step seems to remove variance faster and to kill
# maladapted immigrants before they reproduce, so it pushes the outcome towards species
# sorting rather than towards the regional neutrality of their model (interpretation). Since
# every engine and mechanism tried converges on that outcome, the translation of their model
# (parameters from their Table S2 as cited in vignettes/articles/replication-leibold.Rmd, not
# checked again here) should be revisited before testing further mechanisms.

# ---- implementation ----------------------------------------------------------------------------
#
# Choices where the design above is silent, fixed while writing the script and before the main
# run:
# * the engine is simulate_individuals_survival() below, separate from
#   simulate_individuals_proto() (which is sourced unchanged through data-raw/ibm_loci.R). It
#   keeps one row per microsite (patches x 400 slots; species 0 = vacant), so a patch can never
#   hold more than 400 adults, and returns an object of class `mc_sim` with the same parts as
#   the prototype (history, evolution with genetic_variance and allele_frequency, snapshots);
# * order of events in a time step: survival draws of the adults (1), offspring of all the
#   adults alive at the start of the step, including those that die in it (2), dispersal (3),
#   lottery for the vacant microsites (4), whole-patch extinction (5), record. Extinction comes
#   last, as in the prototype, so a patch that went extinct is recorded empty;
# * the vacant microsites of a patch are all its microsites without an adult after the
#   survival draws: those of the adults that died in the step and those still empty from
#   before (after an extinction, or when fewer offspring than vacancies were present). With
#   only the former an extinct patch could never be recolonised. If the offspring present are
#   fewer than the vacancies, all of them recruit;
# * mother and father: the mother is the adult whose Poisson fecundity made the offspring; the
#   father is drawn uniformly among the adults of her species in her patch that were alive at
#   the start of the step (the same set that reproduces), before dispersal. Selfing is not
#   excluded, as in the prototype. Genotypes, gametes (free recombination) and mutation
#   (binomial number of flips over all the copies passed to the recruits, at positions drawn
#   without replacement) as in the `loci` code of data-raw/ibm_prototype.R;
# * the non-genetic deviation N(0, 4) is drawn once, when the individual takes its microsite
#   (at the start for the founders), so its phenotype and its survival probability
#   (1 - d) exp(-(z - E)^2 / (2 omega^2)) are constant through its life;
# * dispersal kernel: the matrix of the landscape (zero diagonal, rows summing to 1), so a
#   dispersing offspring always leaves its patch and none leaves the grid;
# * offspring are handled as counts until they recruit, which is the same model at less cost.
#   The argument: (i) fecundity does not depend on the phenotype, so the offspring of the
#   n adults of a class (source patch and species) are a sum of n independent Poisson(1), that
#   is, one Poisson(n) draw per class; (ii) each offspring disperses independently, so the
#   dispersers of a class are binomial on that count, and each gets its destination from the
#   kernel; (iii) the lottery of a patch draws its recruits uniformly without replacement
#   among the offspring present, which, on the counts, is a multivariate hypergeometric draw
#   over the local offspring of each species and the immigrants (sequential rhyper() over the
#   species, then the immigrant recruits drawn without replacement among the immigrants of
#   the patch, each of which keeps its class of origin); (iv) given the total of a class, the
#   offspring of independent Poisson mothers with the same mean are allocated to the mothers
#   as a multinomial with equal probabilities, so the mother of each offspring is an
#   independent uniform draw among the adults of the class, and dispersal and lottery do not
#   depend on who the mother is, so this holds for the recruits too; (v) the father, the
#   gametes, the mutations and the non-genetic deviation are independent of all the above
#   given the mother, so they are drawn for the recruits only;
# * replicate r uses seed 1000 + r in every setting: set.seed(seed), then the patch types by
#   sample(rep(c(40, 60), 50)), then the run (leibold_case() of data-raw/ibm_validation.R), so
#   a replicate has the layout it had in data-raw/ibm_loci.R;
# * abundances recorded every 500 generations (5000 steps), classes from generation 5000
#   (step 50,000) with patch_classes() of data-raw/ibm_validation.R (dominance at 90% of the
#   individuals of the patch). A run "keeps both species" when both have at least one
#   individual at generation 5000. Pooled share = sum of the patches of a class / sum of the
#   occupied patches over those runs. H-S1: shared share < 0.10; H-S2: switched share >= 0.25;
#   H-S3: switched share minus the switched share of the individual engine with mu = 1e-4 in
#   the table of data-raw/ibm_loci.rds >= 0.05. All three are evaluable with at least three
#   runs keeping both species at mu = 1e-4 and Nm = 10 (H-S3 also needs at least three in the
#   reference). "Local dominance" is supported when H-S1 and H-S2 are both supported;
# * mean genetic variance at the end: unweighted mean over the populations present at
#   generation 5000 of the variance (n - 1) of the breeding values of their individuals (NA
#   for a population of one individual), then the mean over the runs that keep both species
#   (the mean over all runs is saved too), as in data-raw/ibm_loci.R;
# * sanity check: layout of seed 1001, omega = Inf (survival 1 - d for all), dispersal 0,
#   extinction 0, mu = 1e-4, 1000 steps recorded at every step. It passes when every patch has
#   400 individuals of its starting species at every step and the mean lifespan is within 2%
#   of 10 steps. Mean lifespan = adult-steps at risk / deaths (each survival draw is one step
#   of life, so this is the mean number of steps lived, free of censoring); the mean age at
#   death of the individuals that died in the run is reported too (it leaves out those still
#   alive at the end);
# * timing: one run on one core before the main runs (seed 1001, mu = 1e-4, Nm = 10, 2000
#   steps, recorded once). If the projection for the whole design from it (seconds per step x
#   steps x runs / cores) is above 3 h, the script stops before the main runs;
# * the environment variables CORES (default 12), REPS (default 10), GENS (default 5000),
#   TIME_STEPS (default 2000) and SANITY_STEPS (default 1000) exist for smoke tests. The file
#   data-raw/ibm_survival.rds is written only with the registered settings; any other run goes
#   to a temporary file.

source("data-raw/ibm_loci.R")

simulate_individuals_survival <- function(landscape, traits, initial, n_steps = 1000,
                                          record_steps = NULL, dispersal = 0.025,
                                          disturbance = 1 - 0.99^(1 / 10), microsites = 400,
                                          env_var = 4, mortality = 0.1, omega = 20,
                                          fecundity = 1, loci, snapshots = TRUE) {
  stopifnot(inherits(landscape, "mc_landscape"), is.matrix(initial),
            nrow(initial) == length(landscape$env), ncol(initial) == nrow(traits),
            length(microsites) == 1, all(rowSums(initial) <= microsites),
            mortality > 0, mortality <= 1, omega > 0, fecundity > 0,
            is.list(loci), all(c("n", "effect", "mutation", "initial") %in% names(loci)),
            loci$n >= 1, loci$effect > 0, loci$mutation >= 0, loci$mutation <= 0.5)
  env <- landscape$env
  m <- length(env)
  k <- nrow(traits)
  mk <- m * k
  cap <- as.integer(microsites)
  n_slots <- m * cap
  sites <- paste0("site", seq_len(m))
  species <- rownames(traits)
  labels <- list(sites, species)
  sd_e <- sqrt(env_var)
  base <- 1 - mortality
  two_omega2 <- 2 * omega^2
  record_steps <- record_steps %||% n_steps
  record_steps <- sort(unique(record_steps[record_steps >= 1 & record_steps <= n_steps]))
  n_rec <- length(record_steps)
  step_names <- paste0("step", format(record_steps, scientific = FALSE, trim = TRUE))
  n_loci <- as.integer(loci$n)
  stopifnot(is.matrix(loci$initial), identical(dim(loci$initial), c(k, n_loci)),
            all(loci$initial %in% 0:1))
  storage.mode(loci$initial) <- "integer"
  dimnames(loci$initial) <- list(species, paste0("locus", seq_len(n_loci)))
  locus_col <- seq_len(n_loci) - 1L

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

  # one row per microsite, ordered by patch; species 0 marks a vacant microsite
  slot_patch <- rep(seq_len(m), each = cap)
  slot_env <- env[slot_patch]
  sp <- integer(n_slots)
  count0 <- as.vector(t(initial))
  f_patch <- rep.int(rep(seq_len(m), each = k), count0)
  f_rank <- sequence(tabulate(f_patch, m))
  f_slot <- (f_patch - 1L) * cap + f_rank
  sp[f_slot] <- rep.int(rep(seq_len(k), m), count0)
  geno <- matrix(0L, n_slots, 2L * n_loci)
  geno[f_slot, ] <- loci$initial[sp[f_slot], c(seq_len(n_loci), seq_len(n_loci)), drop = FALSE]
  a <- z <- surv <- numeric(n_slots)
  a[f_slot] <- loci$effect * rowSums(geno[f_slot, , drop = FALSE])
  z[f_slot] <- a[f_slot] + stats::rnorm(length(f_slot), 0, sd_e)
  surv[f_slot] <- base * exp(-(z[f_slot] - slot_env[f_slot])^2 / two_omega2)
  birth <- integer(n_slots)

  history <- array(0L, c(m, k, n_rec), dimnames = c(labels, list(step_names)))
  z_history <- v_history <- array(NA_real_, c(m, k, n_rec),
                                  dimnames = c(labels, list(step_names)))
  snaps <- stats::setNames(vector("list", n_rec), step_names)
  # counts, means and variances (n - 1) of the breeding values of each population
  populations <- function() {
    occ <- which(sp > 0L)
    g <- (sp[occ] - 1L) * m + slot_patch[occ]
    n <- tabulate(g, mk)
    s1 <- s2 <- numeric(mk)
    if (length(g)) {
      r1 <- rowsum(a[occ], g)
      at <- as.integer(rownames(r1))
      s1[at] <- r1
      s2[at] <- rowsum(a[occ]^2, g)
    }
    mean <- ifelse(n > 0, s1 / n, NA_real_)
    var <- ifelse(n > 1, pmax(s2 - n * mean^2, 0) / (n - 1), NA_real_)
    list(n = matrix(n, m, k, dimnames = labels), mean = matrix(mean, m, k, dimnames = labels),
         var = matrix(var, m, k, dimnames = labels))
  }
  adult_steps <- deaths <- age_sum <- offspring <- recruits <- extinct <- 0
  patches <- seq_len(m)
  classes <- seq_len(mk)

  for (step in seq_len(n_steps)) {
    occ <- which(sp > 0L)
    n <- length(occ)
    if (n > 0L) {
      adult_steps <- adult_steps + n
      # adults at the start of the step by class (patch and species): og lists their
      # microsites class by class, class c taking the positions first[c] + 1 ... + size[c]
      g <- (slot_patch[occ] - 1L) * k + sp[occ]
      size <- tabulate(g, mk)
      og <- occ[order(g)]
      first <- cumsum(size) - size
      # 1. survival
      die <- occ[stats::runif(n) >= surv[occ]]
      # 2. and 3. offspring of each class, and those that disperse
      born <- stats::rpois(mk, fecundity * size)
      offspring <- offspring + sum(born)
      move <- stats::rbinom(mk, born, dispersal)
      stay <- matrix(born - move, m, k, byrow = TRUE)
      n_move <- sum(move)
      if (n_move > 0L) {
        move_class <- rep.int(classes, move)
        from <- (move_class - 1L) %/% k + 1L
        to <- findInterval(stats::runif(n_move) + (from - 1L), cum_flat) - (from - 1L) * m + 1L
        to <- pmin.int(pmax.int(to, 1L), m)
        immigrants <- tabulate(to, m)
      } else {
        immigrants <- integer(m)
      }
      if (length(die)) {
        deaths <- deaths + length(die)
        age_sum <- age_sum + sum(step - birth[die])
        sp[die] <- 0L
        surv[die] <- 0
      }
      # 4. lottery: the recruits of each patch, drawn without replacement among the
      # offspring present, as counts of local offspring per species and of immigrants
      vacant <- which(sp == 0L)
      n_vacant <- tabulate(slot_patch[vacant], m)
      pool <- rowSums(stay) + immigrants
      n_recruit <- pmin.int(n_vacant, pool)
      left <- n_recruit
      dest <- cls <- vector("list", k + 1L)
      for (s in seq_len(k)) {
        pool <- pool - stay[, s]
        x <- stats::rhyper(m, stay[, s], pool, left)
        left <- left - x
        dest[[s]] <- rep.int(patches, x)
        cls[[s]] <- (dest[[s]] - 1L) * k + s
      }
      if (n_move > 0L && any(left > 0L)) {
        # immigrants of each patch in random order, the first left[patch] recruit
        ord <- order(to + stats::runif(n_move))
        rank <- seq_len(n_move) - rep.int(cumsum(immigrants) - immigrants, immigrants)
        winner <- ord[rank <= rep.int(left, immigrants)]
        dest[[k + 1L]] <- to[winner]
        cls[[k + 1L]] <- move_class[winner]
      }
      dest <- unlist(dest)
      cls <- unlist(cls)
      n_new <- length(dest)
      if (n_new > 0L) {
        recruits <- recruits + n_new
        # mother and father: uniform among the adults of the class at the start of the step
        mother <- og[first[cls] + as.integer(stats::runif(n_new) * size[cls]) + 1L]
        father <- og[first[cls] + as.integer(stats::runif(n_new) * size[cls]) + 1L]
        # gametes: for each locus, one of the two copies of the parent (column offset 0 or
        # n_loci), read from the genotype matrix by linear index for all recruits at once
        col <- rep(locus_col, each = n_new)
        draws <- n_new * n_loci
        egg <- geno[rep.int(mother, n_loci) +
                      (col + n_loci * (sample.int(2L, draws, replace = TRUE) - 1L)) * n_slots]
        sperm <- geno[rep.int(father, n_loci) +
                        (col + n_loci * (sample.int(2L, draws, replace = TRUE) - 1L)) * n_slots]
        new_geno <- matrix(c(egg, sperm), n_new, 2L * n_loci)
        n_mut <- stats::rbinom(1, 2L * draws, loci$mutation)
        if (n_mut > 0) {
          hit_copy <- sample.int(2L * draws, n_mut)
          new_geno[hit_copy] <- 1L - new_geno[hit_copy]
        }
        new_a <- loci$effect * rowSums(new_geno)
        new_z <- new_a + stats::rnorm(n_new, 0, sd_e)
        # the recruits of each patch take its first vacant microsites
        by_patch <- order(dest)
        rank <- seq_along(vacant) - rep.int(cumsum(n_vacant) - n_vacant, n_vacant)
        slot <- vacant[rank <= rep.int(n_recruit, n_vacant)]
        sp[slot] <- ((cls - 1L) %% k + 1L)[by_patch]
        geno[slot, ] <- new_geno[by_patch, , drop = FALSE]
        a[slot] <- new_a[by_patch]
        z[slot] <- new_z[by_patch]
        surv[slot] <- base * exp(-(z[slot] - slot_env[slot])^2 / two_omega2)
        birth[slot] <- step
      }
    }
    # 5. whole-patch extinction at the end of the step
    if (disturbance > 0) {
      hit <- stats::runif(m) < disturbance
      if (any(hit)) {
        gone <- which(hit[slot_patch] & sp > 0L)
        extinct <- extinct + length(gone)
        sp[gone] <- 0L
        surv[gone] <- 0
      }
    }
    at <- match(step, record_steps)
    if (!is.na(at)) {
      pop <- populations()
      history[, , at] <- pop$n
      z_history[, , at] <- pop$mean
      v_history[, , at] <- pop$var
      if (snapshots) {
        occ <- which(sp > 0L)
        snaps[[at]] <- data.frame(site = sites[slot_patch[occ]], species = species[sp[occ]],
                                  breeding_value = a[occ], phenotype = z[occ],
                                  stringsAsFactors = FALSE)
      }
    }
  }

  pop <- populations()
  zero <- pop$mean * 0  # no plasticity: 0 where present, NA where absent
  settings <- list(genetic_var = stats::setNames(rep(NA_real_, k), species),
                   env_var = stats::setNames(rep(env_var, k), species),
                   inheritance = "sexual", loci = loci)
  # frequency of allele 1 at each locus in each population (sites x species x loci)
  freq <- array(NA_real_, c(m, k, n_loci), dimnames = c(labels, list(colnames(loci$initial))))
  occ <- which(sp > 0L)
  if (length(occ)) {
    g <- (sp[occ] - 1L) * m + slot_patch[occ]
    ones <- rowsum(geno[occ, seq_len(n_loci), drop = FALSE] +
                     geno[occ, n_loci + seq_len(n_loci), drop = FALSE], g)
    at <- as.integer(rownames(ones))
    freq[rep(at, n_loci) + rep(locus_col * mk, each = length(at))] <-
      ones / (2 * as.vector(pop$n)[at])
  }
  evolution <- list(genetic = pop$mean, plastic = zero, phenotype = pop$mean,
                    history = z_history, environment = env,
                    environment_history = matrix(env, m, n_rec,
                                                 dimnames = list(sites, step_names)),
                    reference = env, genetic_variance = pop$var,
                    variance_history = v_history, allele_frequency = freq,
                    settings = structure(settings, class = "mc_evolution"))
  storage.mode(pop$n) <- "integer"
  structure(list(abundance = pop$n, history = history, record_steps = record_steps,
                 n_steps = n_steps, evolution = evolution,
                 individuals = if (snapshots) snaps, landscape = landscape, env = NULL,
                 traits = traits, alpha = NULL, dispersal = dispersal, extirpation = 0,
                 disturbance = disturbance, pool = NULL, tree = NULL, recruitment = "lottery",
                 microsites = microsites, mortality = mortality, inheritance = "sexual",
                 selection = c(omega = omega, fecundity = fecundity),
                 demography = c(adult_steps = adult_steps, deaths = deaths,
                                age_at_death_sum = age_sum, offspring = offspring,
                                recruits = recruits, extinction_deaths = extinct)),
            class = "mc_sim")
}

steps_per_generation <- 10
step_extinction <- 1 - 0.99^(1 / steps_per_generation)

run_survival <- function(seed, mu, nm, n_steps, record_steps, omega = 20,
                         disturbance = step_extinction) {
  case <- leibold_case(seed)
  sim <- simulate_individuals_survival(case$landscape, case$traits, case$initial,
                                       n_steps = n_steps, record_steps = record_steps,
                                       dispersal = nm / 400, disturbance = disturbance,
                                       microsites = 400, env_var = 4, mortality = 0.1,
                                       omega = omega, fecundity = 1,
                                       loci = list(n = loci_n, effect = loci_effect,
                                                   mutation = mu, initial = loci_start),
                                       snapshots = FALSE)
  list(case = case, history = sim$history,
       variance = mean(sim$evolution$genetic_variance, na.rm = TRUE),
       genetic = sim$evolution$genetic, allele_frequency = sim$evolution$allele_frequency,
       demography = sim$demography)
}

# one row per setting (mu and Nm): runs, runs with both species and, pooled over those, the
# occupied patches, the shares of the three classes and the mean genetic variance at the end
survival_summary <- function(runs) {
  keys <- unique(runs[, c("mu", "nm")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    sub <- runs[runs$mu == keys$mu[i] & runs$nm == keys$nm[i], ]
    both <- sub[sub$both, ]
    occ <- sum(both$occupied)
    share <- function(x) if (occ > 0) sum(x) / occ else NA_real_
    data.frame(mu = keys$mu[i], nm = keys$nm[i], runs = nrow(sub), runs_both = nrow(both),
               occupied = occ, preadapted = share(both$preadapted),
               switched = share(both$switched), shared = share(both$shared),
               variance = if (nrow(both)) mean(both$variance, na.rm = TRUE) else NA_real_,
               variance_all_runs = mean(sub$variance, na.rm = TRUE))
  }))
  out <- out[order(out$mu, out$nm), ]
  rownames(out) <- NULL
  out
}

# H-S1 to H-S3 from the row of mu = 1e-4 and Nm = 10 of survival_summary(); `reference` is the
# row of the individual engine with mu = 1e-4 of the table of data-raw/ibm_loci.rds
survival_hypotheses <- function(table, reference, min_runs = 3) {
  verdict <- function(ok, evaluable) if (!evaluable) "not evaluable" else
    if (isTRUE(ok)) "supported" else "not supported"
  row <- table[table$mu == 1e-4 & table$nm == 10, ]
  stopifnot(nrow(row) == 1, nrow(reference) == 1)
  e <- row$runs_both >= min_runs
  h1 <- verdict(row$shared < 0.1, e)
  h2 <- verdict(row$switched >= 0.25, e)
  data.frame(mu = row$mu, nm = row$nm, runs_both = row$runs_both, shared = row$shared,
             switched = row$switched, switched_fecundity = reference$switched,
             runs_both_fecundity = reference$runs_both,
             h_s1 = h1, h_s2 = h2,
             h_s3 = verdict(row$switched - reference$switched >= 0.05,
                            e && reference$runs_both >= min_runs),
             local_dominance = verdict(h1 == "supported" && h2 == "supported", e))
}

# ---- main block --------------------------------------------------------------------------------

if (sys.nframe() == 0) {
  suppressMessages(devtools::load_all(".", quiet = TRUE))
  options(comdynamite.cite = FALSE)
  env_int <- function(name, default) {
    v <- Sys.getenv(name, "")
    if (nzchar(v)) as.integer(v) else as.integer(default)
  }
  cores <- env_int("CORES", 12)
  reps <- env_int("REPS", 10)
  gens <- env_int("GENS", 5000)
  time_steps <- env_int("TIME_STEPS", 2000)
  sanity_steps <- env_int("SANITY_STEPS", 1000)
  registered <- reps == 10L && gens == 5000L && time_steps == 2000L && sanity_steps == 1000L
  n_steps <- gens * steps_per_generation
  cases <- data.frame(mu = c(1e-4, 1e-4, 1e-4, 1e-3), nm = c(1, 10, 100, 10))
  t0 <- Sys.time()

  # (a) sanity check: no selection, no dispersal, no extinction
  s <- run_survival(1001, mu = 1e-4, nm = 0, n_steps = sanity_steps,
                    record_steps = seq_len(sanity_steps), omega = Inf, disturbance = 0)
  demo <- s$demography
  lifespan <- demo[["adult_steps"]] / demo[["deaths"]]
  sanity <- list(
    all_400 = all(apply(s$history, c(1, 3), sum) == 400),
    species_unchanged = all(vapply(seq_len(sanity_steps), function(t) {
      all(s$history[, , t] == s$case$initial)
    }, logical(1))),
    mean_lifespan = lifespan,
    mean_age_at_death = demo[["age_at_death_sum"]] / demo[["deaths"]],
    deaths = demo[["deaths"]], steps = sanity_steps)
  sanity$pass <- sanity$all_400 && sanity$species_unchanged && abs(lifespan - 10) <= 0.2
  cat(sprintf("sanity (no selection, no dispersal, no extinction, %d steps): all patches at 400 = %s; species unchanged = %s; mean lifespan = %.3f steps (adult-steps / deaths, %.0f deaths; mean age at death %.3f); %s\n",
              sanity_steps, sanity$all_400, sanity$species_unchanged, lifespan,
              sanity$deaths, sanity$mean_age_at_death, if (sanity$pass) "pass" else "FAIL"))

  # (b) timing on one core, and the projection for the whole design
  time <- system.time(run_survival(1001, mu = 1e-4, nm = 10, n_steps = time_steps,
                                   record_steps = time_steps))
  n_jobs <- nrow(cases) * reps
  timing <- c(steps = time_steps, elapsed_s = unname(time["elapsed"]),
              s_per_step = unname(time["elapsed"]) / time_steps)
  timing[["projected_hours"]] <- timing[["s_per_step"]] * n_steps * n_jobs / cores / 3600
  cat(sprintf("one core: %.5f s per step (%d steps, mu = 1e-4, Nm = 10); projection for %d runs of %d steps on %d cores: %.2f h\n",
              timing[["s_per_step"]], time_steps, n_jobs, n_steps, cores,
              timing[["projected_hours"]]))
  if (timing[["projected_hours"]] > 3) {
    stop("the whole design is projected to take more than 3 h; not run", call. = FALSE)
  }

  # (c) the four settings
  record <- sort(unique(c(seq_len(gens %/% 500) * 500, gens))) * steps_per_generation
  design <- merge(data.frame(rep = seq_len(reps)), cases, by = NULL)
  results <- run_design(design, function(d) {
    seed <- 1000 + d$rep
    t1 <- Sys.time()
    run <- run_survival(seed, d$mu, d$nm, n_steps, record)
    seconds <- as.numeric(Sys.time() - t1, units = "secs")
    list(row = cbind(d, seed = seed, run_stats(run), seconds = seconds),
         env = run$case$env, totals = apply(run$history, c(2, 3), sum),
         final = run$history[, , dim(run$history)[3]], genetic = run$genetic,
         allele_frequency = run$allele_frequency, demography = run$demography)
  }, cores)
  runs <- do.call(rbind, lapply(results, `[[`, "row"))
  rownames(runs) <- NULL
  table <- survival_summary(runs)
  loci_table <- readRDS("data-raw/ibm_loci.rds")$table
  reference <- loci_table[loci_table$engine == "individual" & loci_table$mu == 1e-4, ]
  hypotheses <- survival_hypotheses(table, reference)
  job_time <- stats::aggregate(seconds ~ mu + nm, runs, mean)
  job_time$s_per_step <- job_time$seconds / n_steps

  cat(sprintf("\nSelection on survival, overlapping generations (%d generations of %d steps, %d replicates per setting; shares of occupied patches and mean genetic variance at the end, pooled over the runs with both species)\n",
              gens, steps_per_generation, reps))
  print(format(table[, c("mu", "nm", "runs", "runs_both", "occupied", "preadapted",
                         "switched", "shared", "variance")], digits = 3), row.names = FALSE)
  cat("\nHypotheses at mu = 1e-4 and Nm = 10 (H-S1: shared < 10%; H-S2: switched >= 25%; H-S3: switched at least 5 percentage points above selection on fecundity, data-raw/ibm_loci.rds)\n")
  print(format(hypotheses, digits = 3), row.names = FALSE)
  cat("\nmean seconds per job (jobs share the cores)\n")
  print(format(job_time, digits = 3), row.names = FALSE)

  elapsed <- difftime(Sys.time(), t0, units = "mins")
  cat(sprintf("\nrun time: %.1f min on %d cores\n", as.numeric(elapsed), cores))

  settings <- list(side = side, microsites = 400, mortality = 0.1, omega = 20, fecundity = 1,
                   steps_per_generation = steps_per_generation, disp_scale = 0.5,
                   disturbance_per_step = step_extinction, env_var = 4,
                   loci = list(n = loci_n, effect = loci_effect, initial = loci_start),
                   cases = cases, reps = reps, generations = gens, n_steps = n_steps,
                   record_steps = record, cores = cores, seeds = "1000 + rep",
                   sanity = c(seed = 1001, mu = 1e-4, dispersal = 0, disturbance = 0,
                              omega = Inf, steps = sanity_steps),
                   timing = c(seed = 1001, mu = 1e-4, nm = 10, steps = time_steps),
                   registered = registered, r_version = R.version.string,
                   machine = Sys.info()[["machine"]],
                   cpu = tryCatch(system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
                                  error = function(e) NA_character_))
  out <- list(settings = settings, sanity = sanity, timing = timing, job_time = job_time,
              runs = runs,
              replicates = lapply(results, function(r) {
                r[c("env", "totals", "final", "genetic", "allele_frequency", "demography")]
              }),
              table = table, hypotheses = hypotheses, reference = reference,
              run_time_min = as.numeric(elapsed))
  out_file <- if (registered) "data-raw/ibm_survival.rds" else
    file.path(tempdir(), "ibm_survival_pilot.rds")
  saveRDS(out, out_file, compress = "xz")
  cat("saved", out_file, "\n")
}
