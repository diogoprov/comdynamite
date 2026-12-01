# The demography and realised dispersal of Leibold et al. (2019, PNAS 116: 2612-2617,
# doi:10.1073/pnas.1808615116) in the prototype individual-based engine, block L of
# dev/ROADMAP.md.
#
# Why. Their SI Appendix and the Java code of their model (Zenodo, doi:10.5281/zenodo.2280982,
# GPL-3; read only, nothing copied) show that births are logistic per individual: each adult
# of patch j contributes (1 - N_j / K) (0 when N_j >= K), the offspring assigned to patch p
# number b sum_j N_j (1 - N_j / K) P(j -> p), rounded to an integer (a number below 1 becomes 1
# with that probability), with b = 2, P(p -> p) = 1 - m and the kernel rho exp(-rho distance)
# rescaled so that the arrivals into p from all other patches sum to m; they settle in the
# empty microsites of p (600 per patch, K = 400) up to the number available; mothers are drawn
# with replacement with probability proportional to their contribution and dispersal to p, and
# fathers among the adults of the species of the mother in her patch, all with equal weight
# there. Their "Nm = 10" is b K m / d with m = 1.25e-3, which assumes a contribution of 1 per
# adult; near the equilibrium of about 380 individuals per patch each adult contributes about
# 0.05, so a patch receives about 0.5 immigrants per generation (our calculation), whereas our
# translations (data-raw/replication_leibold2019.R and the prototypes of block L) used 10
# recruited immigrants per generation.
#
# Design, fixed before running (2026-11-30). simulate_individuals_survival() of
# data-raw/ibm_survival.R with their demography instead of the lottery of Poisson(1)
# offspring: survival (1 - d) f with d = 0.1 and f = exp(-(z - e)^2 / (2 omega^2)), omega = 20,
# where e is the environment of the microsite, drawn once at the start as the patch type plus
# N(0, 2^2) (their sigma_e = 0.02, times 100); births as above with b = 2, K = 400, 600
# microsites and m in the kernel exp(-2 distance) (rho = 2); the 10 diploid loci of effect 5
# with mu = 1e-4 per copy, founders homozygous as in data-raw/ibm_loci.R; phenotype = breeding
# value + N(0, 2^2) drawn at birth; whole-patch extinction with probability 1 - 0.99^(1/10) per
# step (0.01 per generation); 10 x 10 grid with patch types 40 and 60 at random (seed 1000 +
# replicate, then sample(rep(c(40, 60), 50))), each patch filled at the start with 400
# individuals of its pre-adapted species in microsites drawn at random; 100,000 time steps
# (10,000 generations); 10 replicates. Main setting m = 1.25e-3 (their Nm = 10); dispersal
# sweep, descriptive, with m = 1.25e-4 and 1.25e-2 (their Nm = 1 and 100). Patch classes at
# generation 5000 (step 50,000) and at generation 10,000, as in
# data-raw/replication_leibold2019.R (dominated by the pre-adapted species, switched, or
# shared, with dominance at 90% of the individuals of the patch).
#
# Hypotheses, judged with m = 1.25e-3 at generation 5000 on the runs that keep both species,
# with classes pooled over runs:
#   H-D1 local dominance: shared patches make up less than 10% of the occupied patches;
#   H-D2 evolution-mediated priority effects: switched patches make up at least 25% of the
#        occupied patches (the reading of data-raw/ibm_loci.R, H-M2).
# The local dominance of their model requires H-D1 and H-D2 together. A hypothesis with fewer
# than three runs keeping both species is reported as not evaluable. Checked, not criteria:
# the mean number of individuals per occupied patch over the last 1000 generations (expected
# near 380) and the mean number of immigrant recruits per patch and generation with m =
# 1.25e-3 (expected near 0.5).
#
# Result (2026-11-30, 30.7 min on 12 cores): H-D1 and H-D2 were supported, so the engine gave
# the local dominance of their model. With m = 1.25e-3, at generation 5000, 9 of 10 runs kept
# both species, and of their 875 occupied patches 50.5% were held by the pre-adapted species,
# 43.2% were switched and 6.3% were shared (switched patches 30 to 61 per run, shared 3 to 10);
# at generation 10,000 the shares were 47.8%, 45.2% and 6.9%. A patch received 0.58 immigrant
# recruits per generation, near the expected 0.5, and held 371 individuals after the survival
# draws (418 after settlement). Sweep: with m = 1.25e-4 (0.045 immigrants per generation)
# 51.3% of the patches were switched and 0.5% shared, but species were lost (6 of 10 runs kept
# both at generation 5000 and 1 at 10,000); with m = 1.25e-2 (5.8 immigrants per generation)
# 97.9% of the patches were held by the pre-adapted species, as in our earlier translations.
# The local dominance that none of our engines reproduced therefore seems to come from our
# translation of their dispersal (10 recruited immigrants per generation, against about 0.5 in
# their model) rather than from a missing mechanism (interpretation). This run changed several
# things at once (births, realised dispersal, 600 microsites, microsite variation and torus
# distances), so the role of each is not isolated, although the sweep points to dispersal.

# ---- implementation ----------------------------------------------------------------------------
#
# Choices where the design above is silent, fixed while writing the script and before the main
# run (2026-11-30). Those marked [Java: function] were settled by reading the named function of
# their code (EvolvingMetacommunity.java in the Zenodo archive cited above; read only, nothing
# copied, the R code below was written from the description):
# * the engine is simulate_individuals_leibold() below, a new function; data-raw/ibm_survival.R
#   is sourced unchanged (for leibold_case(), patch_classes(), run_design(), loci_start and
#   the constants). One row per microsite (patches x 600; species 0 = vacant), as in
#   simulate_individuals_survival(), with the genotypes, gametes (free recombination: for each
#   locus one of the two copies of each parent) and mutation (each copy passed to an offspring
#   flips with probability mu, drawn as a binomial number of flips at positions without
#   replacement) of that function, which is what they do [Java: inherit];
# * order of events in a time step: whole-patch extinction, survival, births and settlement,
#   record [Java: main]. Extinction therefore comes first, not last as in
#   data-raw/ibm_survival.R, and a patch that went extinct can receive recruits in the same
#   step;
# * N_j is the number of adults of patch j after the survival draws of the step, all species
#   together, and the contribution of each adult is 1 - N_j / K, or 0 when N_j >= K
#   [Java: mortality, ForkContribution.computeDirectly]. The parents of a step are these
#   survivors only: the recruits of a step do not reproduce in it;
# * number of offspring assigned to patch p: x_p = b sum_j N_j (1 - N_j / K) P(j -> p). If
#   x_p < 1 it becomes 1 with probability x_p and 0 otherwise; otherwise it is rounded to the
#   nearest integer as floor(x_p + 0.5). The number that settle is the smaller of this and the
#   number of empty microsites of p after the survival draws (600 - N_p), and they take empty
#   microsites of p drawn at random without replacement
#   [Java: ForkReproduction.computeDirectly]. A microsite has its own environment, so which
#   microsite a recruit takes matters;
# * dispersal matrix [Java: Comm.calcDistNeighbours, Comm.calcDispNeighbours,
#   ForkReproduction.probParents]: `arrival[p, j]` = P(j -> p), with row p the destination. Off
#   the diagonal the weights rho exp(-rho distance(p, j)) are divided by their sum over j in
#   row p and multiplied by m; the diagonal is 1 - m. So every patch draws a share m of its
#   parental weight from the other patches whatever its position, and the matrix is
#   normalised by destination, not by source. Distances are Euclidean between grid cells with
#   wrap-around in both directions (a torus: min(|dx|, 10 - |dx|)), as in their code. The
#   header does not mention the edges, and the earlier scripts of this block used the plain
#   grid of landscape_points(); the torus is taken here because this study is about their
#   realised dispersal. The layout of patch types of a replicate is still that of
#   leibold_case(seed);
# * mother of an offspring of patch p: drawn with replacement with probability proportional to
#   contribution x P(patch of the adult -> p) over all adults of the metacommunity
#   [Java: ForkReproduction.computeDirectly, probParents]. Since all adults of a patch have
#   the same weight, this is done in two steps that give the same distribution: the source
#   patch j with probability proportional to N_j (1 - N_j / K) P(j -> p), then the mother
#   uniformly among the adults of j (of either species). Father: uniformly among the adults of
#   the species of the mother in her patch, the mother included, so selfing is possible
#   [Java: ForkReproduction.settle; the weights there are equal within a patch];
# * the offspring takes the species of the mother; phenotype = 5 x number of alleles 1 +
#   N(0, 2^2), drawn once at birth (and once for each founder), and its survival probability
#   (1 - d) exp(-(z - e)^2 / (2 omega^2)) uses the environment e of its own microsite, so it is
#   constant through its life [Java: ForkReproduction.settle, Sites constructor];
# * start [Java: Sites constructor]: the environment of each microsite is the patch type plus
#   N(0, 2^2), drawn once; the 400 founders of a patch take microsites drawn at random without
#   replacement among its 600; founders homozygous for allele 1 at 4 (type 40) or 6 (type 60)
#   loci (loci_start of data-raw/ibm_loci.R);
# * random numbers: replicate r uses seed 1000 + r for every m: set.seed(seed), then the patch
#   types by sample(rep(c(40, 60), 50)) (leibold_case()), then the run, so a replicate has the
#   layout it had in the other scripts of block L;
# * abundances, mean breeding values and genetic variances recorded every 100 generations
#   (1000 steps), at the end of the step. Classes at generation 5000 (step 50,000) and 10,000
#   (step 100,000) with patch_classes() of data-raw/ibm_validation.R (dominance at 90% of the
#   individuals of the patch). At each of the two generations, a run "keeps both species" when
#   both have at least one individual then; pooled share = sum of the patches of a class / sum
#   of the occupied patches over those runs. H-D1: shared share < 0.10; H-D2: switched share
#   >= 0.25, both from the row of m = 1.25e-3 and generation 5000, evaluable with at least
#   three runs keeping both species there. "Local dominance" is supported when both are;
# * mean genetic variance: unweighted mean over the populations present at the generation of
#   the variance (n - 1) of the breeding values of their individuals (NA for a population of
#   one), then the mean over the runs that keep both species, as in data-raw/ibm_survival.R;
# * the two checks. Counted at every step and summed between records: individuals and
#   occupied patches at the end of the step (after settlement, which is when their code writes
#   its output), adults and patches with adults after the survival draws (the N_j of the
#   births), recruits, and immigrant recruits (recruits whose mother was in another patch).
#   Mean individuals per occupied patch = sum of individuals / sum of occupied patches over
#   the steps of the 1000 generations that end at the generation of the row (the check of the
#   header is the row of generation 10,000), given at both moments of the step: the header
#   does not say which, and they differ by the recruits of a step, about a tenth of the
#   patch. Immigrant recruits per patch and generation =
#   immigrant recruits in the same window / (100 patches x 1000 generations), all patches in
#   the denominator, occupied or not; the value over the whole run is saved too. Both are means
#   over all the runs of the setting;
# * timing: one run on one core before the main runs (seed 1001, m = 1.25e-3, 5000 steps). If
#   the projection for the whole design (seconds per step x steps x runs / cores) is above
#   4 h, the script stops before the main runs;
# * the environment variables CORES (default 12), REPS (default 10), STEPS (default 100,000),
#   RECORD_EVERY (default 1000) and TIME_STEPS (default 5000) exist for smoke tests; with
#   another STEPS the classes are taken at half the run and at its end and the window of the
#   checks is a tenth of the run. The file data-raw/ibm_demography.rds is written only with
#   the registered settings; any other run goes to a temporary file.

source("data-raw/ibm_survival.R")

# arrival[p, j] = P(j -> p) on a side x side torus: m shared among the other patches in
# proportion to rho exp(-rho distance), 1 - m on the diagonal
leibold_arrival <- function(coords, side, m_rate, rho = 2) {
  wrap <- function(v) {
    d <- abs(outer(v, v, "-"))
    pmin(d, side - d)
  }
  weight <- rho * exp(-rho * sqrt(wrap(coords$x)^2 + wrap(coords$y)^2))
  diag(weight) <- 0
  arrival <- m_rate * weight / rowSums(weight)
  diag(arrival) <- 1 - m_rate
  arrival
}

simulate_individuals_leibold <- function(env, arrival, initial, n_steps = 1000,
                                         record_steps = NULL,
                                         disturbance = 1 - 0.99^(1 / 10), microsites = 600,
                                         capacity = 400, birth = 2, mortality = 0.1,
                                         omega = 20, microsite_sd = 2, phenotype_sd = 2,
                                         loci) {
  m <- length(env)
  k <- ncol(initial)
  stopifnot(is.matrix(initial), nrow(initial) == m, is.matrix(arrival),
            identical(dim(arrival), c(m, m)), all(arrival >= 0),
            all(abs(rowSums(arrival) - 1) < 1e-12), length(microsites) == 1,
            all(rowSums(initial) <= microsites), capacity > 0, birth > 0,
            mortality > 0, mortality <= 1, omega > 0,
            is.list(loci), all(c("n", "effect", "mutation", "initial") %in% names(loci)),
            loci$n >= 1, loci$effect > 0, loci$mutation >= 0, loci$mutation <= 0.5)
  mk <- m * k
  cap <- as.integer(microsites)
  n_slots <- m * cap
  sites <- paste0("site", seq_len(m))
  species <- colnames(initial)
  labels <- list(sites, species)
  base <- 1 - mortality
  two_omega2 <- 2 * omega^2
  record_steps <- if (is.null(record_steps)) n_steps else record_steps
  record_steps <- sort(unique(record_steps[record_steps >= 1 & record_steps <= n_steps]))
  n_rec <- length(record_steps)
  step_names <- paste0("step", format(record_steps, scientific = FALSE, trim = TRUE))
  n_loci <- as.integer(loci$n)
  stopifnot(is.matrix(loci$initial), identical(dim(loci$initial), c(k, n_loci)),
            all(loci$initial %in% 0:1))
  storage.mode(loci$initial) <- "integer"
  locus_col <- seq_len(n_loci) - 1L
  patches <- seq_len(m)
  patch_first_class <- (patches - 1L) * k + 1L

  # one row per microsite, ordered by patch; species 0 marks a vacant microsite. The
  # environment of a microsite is drawn once
  slot_patch <- rep(patches, each = cap)
  slot_env <- env[slot_patch] + stats::rnorm(n_slots, 0, microsite_sd)
  sp <- integer(n_slots)
  # founders: the first rowSums(initial) microsites of each patch in a random order
  n0 <- as.integer(rowSums(initial))
  shuffled <- order(slot_patch + stats::runif(n_slots))
  f_slot <- shuffled[sequence(rep.int(cap, m)) <= rep.int(n0, rep.int(cap, m))]
  sp[f_slot] <- rep.int(rep(seq_len(k), m), as.vector(t(initial)))
  geno <- matrix(0L, n_slots, 2L * n_loci)
  geno[f_slot, ] <- loci$initial[sp[f_slot], c(seq_len(n_loci), seq_len(n_loci)), drop = FALSE]
  a <- z <- surv <- numeric(n_slots)
  a[f_slot] <- loci$effect * rowSums(geno[f_slot, , drop = FALSE])
  z[f_slot] <- a[f_slot] + stats::rnorm(length(f_slot), 0, phenotype_sd)
  surv[f_slot] <- base * exp(-(z[f_slot] - slot_env[f_slot])^2 / two_omega2)

  history <- array(0L, c(m, k, n_rec), dimnames = c(labels, list(step_names)))
  z_history <- v_history <- array(NA_real_, c(m, k, n_rec),
                                  dimnames = c(labels, list(step_names)))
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
  # sums over the steps between two records
  flow_names <- c("steps", "individuals", "occupied", "adults", "occupied_adults", "deaths",
                  "recruits", "immigrants", "extinctions")
  flow <- matrix(0, n_rec, length(flow_names), dimnames = list(step_names, flow_names))
  acc <- stats::setNames(numeric(length(flow_names)), flow_names)

  for (step in seq_len(n_steps)) {
    # 1. whole-patch extinction
    if (disturbance > 0) {
      hit <- stats::runif(m) <= disturbance
      if (any(hit)) {
        sp[hit[slot_patch]] <- 0L
        acc[["extinctions"]] <- acc[["extinctions"]] + sum(hit)
      }
    }
    # 2. survival
    occ <- which(sp > 0L)
    keep <- stats::runif(length(occ)) < surv[occ]
    sp[occ[!keep]] <- 0L
    alive <- occ[keep]
    n_alive <- length(alive)
    acc[["deaths"]] <- acc[["deaths"]] + length(occ) - n_alive
    n_ad <- tabulate(slot_patch[alive], m)
    n_in <- integer(m)
    if (n_alive > 0L) {
      # 3. offspring assigned to each patch: weight[p, j] = P(j -> p) x contribution of j
      contribution <- n_ad * pmax(1 - n_ad / capacity, 0)
      weight <- arrival * rep(contribution, each = m)
      expected <- birth * rowSums(weight)
      births <- floor(expected + 0.5)
      low <- expected < 1
      births[low] <- as.numeric(stats::runif(sum(low)) < expected[low])
      n_in <- as.integer(pmin(births, cap - n_ad))
      n_new <- sum(n_in)
      if (n_new > 0L) {
        dest <- rep.int(patches, n_in)
        # source patch of each offspring: cumulative weights of the sources of each
        # destination laid end to end, so that one findInterval() serves all offspring
        cum <- cumsum(t(weight))
        end <- cum[patches * m]
        start <- c(0, end[-m])
        u <- start[dest] + stats::runif(n_new) * (end[dest] - start[dest])
        src <- findInterval(u, cum) + 1L - (dest - 1L) * m
        src <- pmin.int(pmax.int(src, 1L), m)
        # adults by class (patch and species): `og` lists their microsites class by class,
        # class c at positions first[c] + 1 ... first[c] + size[c]; the adults of a patch
        # are contiguous in it
        g <- (slot_patch[alive] - 1L) * k + sp[alive]
        size <- tabulate(g, mk)
        og <- alive[order(g)]
        first <- cumsum(size) - size
        mother <- og[first[patch_first_class[src]] +
                       as.integer(stats::runif(n_new) * n_ad[src]) + 1L]
        cls <- (src - 1L) * k + sp[mother]
        father <- og[first[cls] + as.integer(stats::runif(n_new) * size[cls]) + 1L]
        # gametes: for each locus, one of the two copies of the parent (column offset 0 or
        # n_loci), read from the genotype matrix by linear index for all offspring at once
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
        new_sp <- sp[mother]
        # 4. settlement: the empty microsites of each patch in a random order, the first
        # n_in[patch] of them taken (dest is ordered by patch, and so are the slots)
        vacant <- which(sp == 0L)
        n_vacant <- cap - n_ad
        vacant <- vacant[order(slot_patch[vacant] + stats::runif(length(vacant)))]
        slot <- vacant[sequence(n_vacant) <= rep.int(n_in, n_vacant)]
        sp[slot] <- new_sp
        geno[slot, ] <- new_geno
        a[slot] <- new_a
        z[slot] <- new_a + stats::rnorm(n_new, 0, phenotype_sd)
        surv[slot] <- base * exp(-(z[slot] - slot_env[slot])^2 / two_omega2)
        acc[["recruits"]] <- acc[["recruits"]] + n_new
        acc[["immigrants"]] <- acc[["immigrants"]] + sum(src != dest)
      }
    }
    n_end <- n_ad + n_in
    acc[["steps"]] <- acc[["steps"]] + 1
    acc[["individuals"]] <- acc[["individuals"]] + sum(n_end)
    acc[["adults"]] <- acc[["adults"]] + n_alive
    acc[["occupied_adults"]] <- acc[["occupied_adults"]] + sum(n_ad > 0L)
    acc[["occupied"]] <- acc[["occupied"]] + sum(n_end > 0L)
    at <- match(step, record_steps)
    if (!is.na(at)) {
      pop <- populations()
      history[, , at] <- pop$n
      z_history[, , at] <- pop$mean
      v_history[, , at] <- pop$var
      flow[at, ] <- acc
      acc[] <- 0
    }
  }

  # frequency of allele 1 at each locus in each population at the end (sites x species x loci)
  pop <- populations()
  freq <- array(NA_real_, c(m, k, n_loci),
                dimnames = c(labels, list(paste0("locus", seq_len(n_loci)))))
  occ <- which(sp > 0L)
  if (length(occ)) {
    g <- (sp[occ] - 1L) * m + slot_patch[occ]
    ones <- rowsum(geno[occ, seq_len(n_loci), drop = FALSE] +
                     geno[occ, n_loci + seq_len(n_loci), drop = FALSE], g)
    at <- as.integer(rownames(ones))
    freq[rep(at, n_loci) + rep(locus_col * mk, each = length(at))] <-
      ones / (2 * as.vector(pop$n)[at])
  }
  list(history = history, genetic_history = z_history, variance_history = v_history,
       record_steps = record_steps, n_steps = n_steps, flow = flow, allele_frequency = freq,
       microsite_env_sd = stats::sd(slot_env - env[slot_patch]))
}

dispersal_rho <- 2

run_demography <- function(seed, m_rate, n_steps, record_steps, omega = 20,
                           disturbance = step_extinction) {
  case <- leibold_case(seed)
  sim <- simulate_individuals_leibold(case$env, leibold_arrival(xy, side, m_rate, dispersal_rho),
                                      case$initial, n_steps = n_steps,
                                      record_steps = record_steps, disturbance = disturbance,
                                      microsites = 600, capacity = 400, birth = 2,
                                      mortality = 0.1, omega = omega, microsite_sd = 2,
                                      phenotype_sd = 2,
                                      loci = list(n = loci_n, effect = loci_effect,
                                                  mutation = 1e-4, initial = loci_start))
  c(list(case = case), sim)
}

# statistics of one run at the record `step`: classes, genetic variance, and the two checks
# over the `window` steps that end there
demography_stats <- function(run, step, window) {
  at <- match(step, run$record_steps)
  stopifnot(!is.na(at))
  n <- run$history[, , at]
  cl <- patch_classes(n, run$case$preadapted)
  rows <- which(run$record_steps > step - window & run$record_steps <= step)
  f <- colSums(run$flow[rows, , drop = FALSE])
  stopifnot(f[["steps"]] == window)
  generations <- window / steps_per_generation
  data.frame(step = step, generation = step / steps_per_generation,
             both = all(colSums(n) > 0), preadapted = cl[["preadapted"]],
             switched = cl[["switched"]], shared = cl[["shared"]],
             occupied = cl[["occupied"]], n_sp1 = sum(n[, 1]), n_sp2 = sum(n[, 2]),
             variance = mean(run$variance_history[, , at], na.rm = TRUE),
             n_per_occupied = f[["individuals"]] / f[["occupied"]],
             adults_per_occupied = f[["adults"]] / f[["occupied_adults"]],
             immigrants = f[["immigrants"]] / (nrow(n) * generations),
             recruits = f[["recruits"]] / (nrow(n) * generations))
}

# one row per m and generation: runs, runs with both species and, pooled over those, the
# occupied patches, the shares of the three classes and the mean genetic variance; the two
# checks are means over all the runs
demography_summary <- function(runs) {
  keys <- unique(runs[, c("m", "generation")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    sub <- runs[runs$m == keys$m[i] & runs$generation == keys$generation[i], ]
    both <- sub[sub$both, ]
    occ <- sum(both$occupied)
    share <- function(x) if (occ > 0) sum(x) / occ else NA_real_
    data.frame(m = keys$m[i], generation = keys$generation[i], runs = nrow(sub),
               runs_both = nrow(both), occupied = occ, preadapted = share(both$preadapted),
               switched = share(both$switched), shared = share(both$shared),
               variance = if (nrow(both)) mean(both$variance, na.rm = TRUE) else NA_real_,
               variance_all_runs = mean(sub$variance, na.rm = TRUE),
               n_per_occupied = mean(sub$n_per_occupied),
               adults_per_occupied = mean(sub$adults_per_occupied),
               immigrants = mean(sub$immigrants))
  }))
  out <- out[order(out$m, out$generation), ]
  rownames(out) <- NULL
  out
}

# H-D1 and H-D2 from the row of `m_rate` and `generation` of demography_summary()
demography_hypotheses <- function(table, m_rate, generation, min_runs = 3) {
  verdict <- function(ok, evaluable) if (!evaluable) "not evaluable" else
    if (isTRUE(ok)) "supported" else "not supported"
  row <- table[table$m == m_rate & table$generation == generation, ]
  stopifnot(nrow(row) == 1)
  e <- row$runs_both >= min_runs
  h1 <- verdict(row$shared < 0.1, e)
  h2 <- verdict(row$switched >= 0.25, e)
  data.frame(m = row$m, generation = row$generation, runs_both = row$runs_both,
             shared = row$shared, switched = row$switched, h_d1 = h1, h_d2 = h2,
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
  n_steps <- env_int("STEPS", 100000)
  record_every <- env_int("RECORD_EVERY", 1000)
  time_steps <- env_int("TIME_STEPS", 5000)
  registered <- reps == 10L && n_steps == 100000L && record_every == 1000L &&
    time_steps == 5000L
  m_main <- 1.25e-3
  m_rates <- c(1.25e-4, m_main, 1.25e-2)
  class_steps <- c(n_steps %/% 2L, n_steps)
  window <- n_steps %/% 10L
  stopifnot(n_steps %% record_every == 0, class_steps[1] %% record_every == 0,
            window %% record_every == 0, window %% steps_per_generation == 0)
  record <- seq(record_every, n_steps, by = record_every)
  t0 <- Sys.time()

  # (a) timing on one core, and the projection for the whole design
  time <- system.time(run_demography(1001, m_main, time_steps, time_steps))
  n_jobs <- length(m_rates) * reps
  timing <- c(steps = time_steps, elapsed_s = unname(time["elapsed"]),
              s_per_step = unname(time["elapsed"]) / time_steps)
  timing[["projected_hours"]] <- timing[["s_per_step"]] * n_steps * n_jobs / cores / 3600
  cat(sprintf("one core: %.5f s per step (%d steps, m = %g); projection for %d runs of %d steps on %d cores: %.2f h\n",
              timing[["s_per_step"]], time_steps, m_main, n_jobs, n_steps, cores,
              timing[["projected_hours"]]))
  if (timing[["projected_hours"]] > 4) {
    stop("the whole design is projected to take more than 4 h; not run", call. = FALSE)
  }

  # (b) the three dispersal rates
  design <- merge(data.frame(rep = seq_len(reps)), data.frame(m = m_rates), by = NULL)
  results <- run_design(design, function(d) {
    seed <- 1000 + d$rep
    t1 <- Sys.time()
    run <- run_demography(seed, d$m, n_steps, record)
    seconds <- as.numeric(Sys.time() - t1, units = "secs")
    whole <- colSums(run$flow)
    stats <- do.call(rbind, lapply(class_steps, function(s) demography_stats(run, s, window)))
    list(rows = cbind(d, seed = seed, stats, seconds = seconds, row.names = NULL),
         env = run$case$env, totals = apply(run$history, c(2, 3), sum),
         classes = lapply(class_steps, function(s) run$history[, , match(s, record)]),
         genetic = lapply(class_steps, function(s) run$genetic_history[, , match(s, record)]),
         variance = apply(run$variance_history, 3, mean, na.rm = TRUE),
         allele_frequency = run$allele_frequency, flow = run$flow,
         immigrants_whole_run = whole[["immigrants"]] /
           (side^2 * n_steps / steps_per_generation),
         microsite_env_sd = run$microsite_env_sd)
  }, cores)
  runs <- do.call(rbind, lapply(results, `[[`, "rows"))
  rownames(runs) <- NULL
  table <- demography_summary(runs)
  hypotheses <- demography_hypotheses(table, m_main, class_steps[1] / steps_per_generation)
  whole_run <- stats::aggregate(immigrants_whole_run ~ m, data.frame(
    m = design$m, immigrants_whole_run = vapply(results, `[[`, numeric(1),
                                                "immigrants_whole_run")), mean)
  job_time <- stats::aggregate(seconds ~ m, runs[runs$step == n_steps, ], mean)
  job_time$s_per_step <- job_time$seconds / n_steps

  cat(sprintf("\nDemography and realised dispersal of Leibold et al. (2019) (%d steps = %d generations, %d replicates per m; shares of occupied patches and mean genetic variance pooled over the runs with both species; individuals per occupied patch at the end of the step and after survival, and immigrant recruits per patch and generation, over the %d generations before, all runs)\n",
              n_steps, n_steps %/% steps_per_generation, reps,
              window %/% steps_per_generation))
  print(format(table[, c("m", "generation", "runs_both", "occupied", "preadapted", "switched",
                         "shared", "variance", "n_per_occupied", "adults_per_occupied",
                         "immigrants")], digits = 3),
        row.names = FALSE)
  cat(sprintf("\nHypotheses at m = %g and generation %g (H-D1: shared < 10%%; H-D2: switched >= 25%%)\n",
              m_main, class_steps[1] / steps_per_generation))
  print(format(hypotheses, digits = 3), row.names = FALSE)
  cat("\nimmigrant recruits per patch and generation over the whole run\n")
  print(format(whole_run, digits = 3), row.names = FALSE)
  cat("\nmean seconds per job (jobs share the cores)\n")
  print(format(job_time, digits = 3), row.names = FALSE)

  elapsed <- difftime(Sys.time(), t0, units = "mins")
  cat(sprintf("\nrun time: %.1f min on %d cores\n", as.numeric(elapsed), cores))

  settings <- list(side = side, torus = TRUE, microsites = 600, capacity = 400, birth = 2,
                   mortality = 0.1, omega = 20, rho = dispersal_rho, microsite_sd = 2,
                   phenotype_sd = 2, steps_per_generation = steps_per_generation,
                   disturbance_per_step = step_extinction,
                   loci = list(n = loci_n, effect = loci_effect, mutation = 1e-4,
                               initial = loci_start),
                   m = m_rates, m_main = m_main, reps = reps, n_steps = n_steps,
                   record_steps = record, class_steps = class_steps, window_steps = window,
                   cores = cores, seeds = "1000 + rep",
                   timing = c(seed = 1001, m = m_main, steps = time_steps),
                   registered = registered, r_version = R.version.string,
                   machine = Sys.info()[["machine"]],
                   cpu = tryCatch(system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
                                  error = function(e) NA_character_))
  out <- list(settings = settings, timing = timing, job_time = job_time, runs = runs,
              replicates = lapply(results, function(r) {
                r[c("env", "totals", "classes", "genetic", "variance", "allele_frequency",
                    "flow", "immigrants_whole_run", "microsite_env_sd")]
              }),
              design = design, table = table, hypotheses = hypotheses, whole_run = whole_run,
              run_time_min = as.numeric(elapsed))
  out_file <- if (registered) "data-raw/ibm_demography.rds" else
    file.path(tempdir(), "ibm_demography_pilot.rds")
  saveRDS(out, out_file, compress = "xz")
  cat("saved", out_file, "\n")
}
