# Two extensions of question 10 (data-raw/q10_coexistence_evolution.R), one for each of its main
# limits. Stage 1: does evolution still destabilise coexistence when competition depends on the
# traits and selects them, so that character displacement can evolve? Stage 2: does it when
# there is drift and the genetic variance is dynamic?
#
# Inputs: none. Outputs: one file per community in JOBS (not versioned); analysis in
# data-raw/q10b_analysis.R. Run from the package root:
#   STAGE=1 PILOT=1 Rscript data-raw/q10b_run.R     # cost and validity only, other seeds
#   STAGE=1 CORES=16 Rscript data-raw/q10b_run.R    # the same with STAGE=2
#
# WHAT THE LITERATURE CHANGED IN THE DESIGN (read before the criteria were written)
# * Displacement depends on the width of the competition kernel against that of the
#   environmental selection: species converge and exclude each other in narrow environments and
#   coexist in broad ones (Pastore et al. 2021, doi:10.1038/s41559-020-01383-y; Fielding &
#   Pantel 2020, doi:10.3390/genes11121433). So omega is a factor (20, 10, 5, against a niche
#   breadth of 10), and the main question of stage 1 is asked for each omega, not over all.
# * The same model gives displacement or an evolutionary priority effect, according to when the
#   second species arrives (Morita & Yamamichi 2024, doi:10.1098/rspb.2024.2145). So the
#   community assembled at once is compared with invasion of adapted residents (D6).
# * An invader can converge to different traits according to where it starts (Patel et al.
#   2026, doi:10.1016/j.jtbi.2026.112443). So a second invader starts at the environment of
#   each site and not at the optimum of its species (D5).
# * Experiments do not agree with the classical expectation: evolution changed the hierarchy and
#   not the niche differences (Hart et al. 2019, doi:10.1073/pnas.1816298116) or did not change
#   mutual invasibility (Hausch et al. 2017, doi:10.1002/ece3.3003). Both signs are possible
#   answers, and unequal r_max stays in the design (fitness differences).
# * Drift is neglected in eco-evolutionary models (Yamamichi et al. 2023,
#   doi:10.1111/ele.14197). Values: Ne/N of 0.1, near the median of 0.14 of Palstra & Ruzzante
#   (2008, doi:10.1111/j.1365-294x.2008.03842.x), and 1 for contrast; Vm/VE from 1e-4 to
#   5e-2 (Lynch 1988, doi:10.1017/s0016672300024150), here Vm of 0.01 and 0.1 with VE from 10 to
#   20, that is, about 1e-3 and 1e-2.
#
# DESIGN
# * As in question 10: 25 sites, six species, each one invades the other five after 1500 steps;
#   200 steps to settle and a window of 300; phenotypic variance 20; the community is the
#   replicate and all settings are paired within it. Implicit landscape only. 24 cells:
#   dispersal 0.001, 0.01, 0.1; environment constant or fluctuating; r_max equal or uneven;
#   maximum competition between species 1 or 0.5 of that within. 50 communities per cell.
# * Stage 1: omega Inf, 20, 10, 5; competition only weakens with the distance or also selects;
#   h2 0, 0.1, 0.5.
# * Stage 2: Ne/N Inf, 1, 0.1; G constant (h2 0.1 or 0.5) or dynamic (from h2 0.5, Vm 0.01 or
#   0.1); omega Inf or 10 with selection by competition. The invader drifts at a total size of
#   10, 100 or 1000 (four copies of each, averaged) and has no effect on the residents.
#
# MEASURES as in question 10: S = mean IGR, I = SD, M = min, all invade = M > 0. A change counts
# if its bootstrap 95% CI excludes 0 and it is at least 10% of the reference. "In most cells"
# means at least 80% of the valid combinations of cell and genetic setting.
#
# CRITERIA, stage 1 (reference: h2 = 0 with the same omega)
#   D1 MAIN, for each omega, with selection by competition: evolution "stabilises" if S rises in
#      most cells, "destabilises" if it falls in most, else "it depends", with the factors.
#      The same for M and for all invade.
#   D2 what the selection by competition does: S with it against S with the kernel only.
#   D3 the change in S goes up from omega 20 to 10 to 5 in most cells (Pastore; Fielding).
#   D4 the manipulation works: with selection by competition, the distance between the species of
#      a site (community of six) is larger than with the kernel only, in most cells, for
#      omega 10 and 5. If not, D1 is not a test of displacement at that omega.
#   D5 the IGR does not depend on where the invader starts: difference in S below 10% in most.
#   D6 (no threshold) species that persist in the community of six with IGR < -0.005.
# CRITERIA, stage 2 (invader of size 100 unless said; reference: no evolution, same omega)
#   E1 MAIN: with Ne/N of 0.1 and dynamic G, evolution lowers S in most cells (omega Inf): the
#      answer of question 10 stands. If it rises in most, reversed; else it depends.
#   E2 drift weakens the effect: |change in S| with Ne/N 0.1 is smaller than with Inf by at
#      least 10% (CI excludes 0), in most cells.
#   E3 the same for dynamic against constant G (h2 0.5), without drift.
#   E4 the same for an invader of 10 against one of 1000, with Ne/N 0.1: change in its IGR.
#   E5 E1 with omega 10: whether the answer of D1 at omega 10 stands with drift.
# VALIDITY (a cell and setting that fail are reported and leave the criteria)
#   V1 the engine is the one of the package (q10b_validation.R) and gives the IGR of question 10
#      (q10b_against_q10.R).
#   V2 |mean log growth| of the residents below 0.01 per step in at least 95% of the invasions.
#   V4 at least 90% of the species with IGR > 0.005 persist in the community of six.
#   V5 (stage 2) SD of the IGR among copies of the invader; no threshold, reported.
# AMENDMENT after a pilot of 72 communities, of which only validity and cost were read, not the
# effects of evolution. (a) V2 failed where a resident was still being excluded, slowly, by the
# others: its decline entered the mean although it had almost no individuals. The residents of
# V2 and of the comparison of components are now those with at least 1% of all individuals.
# Combinations that still fail leave the criteria, and the answers are also given with them.
# LIMITS known in advance: abundances are deterministic (no demographic stochasticity: a rare
# invader does not die by chance); the traits stay normal in each population, so there is no
# branching and competition does not widen the genetic variance; one trait for the environment
# and for competition; competition is symmetric.
script <- readLines("data-raw/q10_coexistence_evolution.R")
eval(parse(text = script[seq_len(grep("^# Run ----", script) - 1)]))
source("data-raw/q10b_engine.R")

# Settings ----
stage <- as.integer(Sys.getenv("STAGE", "1"))
jobs_dir <- Sys.getenv("JOBS", sprintf("data-raw/q10_jobs/b%d%s", stage,
                                       if (pilot) "_pilot" else ""))
seed0 <- if (pilot) 98e6 else 20e6  # both stages see the same communities
n_settle <- 200
n_window <- 300
copies <- 4  # inert copies of an invader that drifts; its IGR is their mean
sizes <- c(10, 100, 1000)
cells <- expand.grid(dispersal = c(0.001, 0.01, 0.1), landscape = "implicit",
                     environment = c("constant", "fluctuating"), r_max = c("equal", "uneven"),
                     inter = c(1, 0.5), stringsAsFactors = FALSE)
settings <- if (stage == 1) {
  rbind(data.frame(omega = c(Inf, 20, 10, 5), selects = FALSE, h2 = 0),
        data.frame(omega = Inf, selects = FALSE, h2 = c(0.1, 0.5)),
        expand.grid(omega = c(20, 10, 5), selects = c(FALSE, TRUE), h2 = c(0.1, 0.5)))
} else {
  s <- expand.grid(nu = c(Inf, 1, 0.1), genetics = c("h0.1", "h0.5", "vm0.01", "vm0.1"),
                   omega = c(Inf, 10), stringsAsFactors = FALSE)
  s <- rbind(data.frame(nu = Inf, genetics = "none", omega = c(Inf, 10)), s)
  s$selects <- is.finite(s$omega)
  s$h2 <- c(none = 0, h0.1 = 0.1, h0.5 = 0.5, vm0.01 = 0.5, vm0.1 = 0.5)[s$genetics]
  s$vm <- c(none = NA, h0.1 = NA, h0.5 = NA, vm0.01 = 0.01, vm0.1 = 0.1)[s$genetics]
  s
}
if (is.null(settings$nu)) settings$nu <- Inf
if (is.null(settings$vm)) settings$vm <- NA_real_
settings$setting <- seq_len(nrow(settings))

# Invasions ----
go <- function(state, traits, alpha, com, cell, steps, s, size = NULL, record = NULL) {
  engine_cpp(state, traits, alpha, com$env_time, cell$dispersal, steps, var_p, omega = s$omega,
             selects = s$selects, nu = s$nu, vm = if (!is.na(s$vm)) rep(s$vm, nrow(traits)),
             size = size, record = record)
}
start_state <- function(traits, g) {
  k <- nrow(traits)
  list(n = matrix(1, n_sites, k), p = matrix(traits$optimum, n_sites, k, byrow = TRUE),
       g = matrix(g, n_sites, k))
}

invade_b <- function(com, cell, i, s) {
  residents <- com$traits[-i, ]
  k <- n_sp - 1
  alpha_of <- function(k) (matrix(cell$inter, k, k) + diag(1 - cell$inter, k)) * alpha_intra
  base <- go(start_state(residents, s$h2 * var_p), residents, alpha_of(k), com, cell,
             seq_len(n_resident), s)$state
  base$n[, colSums(base$n) < 1] <- 0  # species that the community of five lost
  kept <- which(colSums(base$n) >= 0.01 * sum(base$n))  # amendment (a)
  # kinds of invader: `own` evolves as the residents do and starts at the optimum of its species;
  # `fixed` does not evolve; `adapted` starts at the environment of each site
  drifts <- is.finite(s$nu)
  kinds <- if (s$h2 == 0) data.frame(kind = "own", size = 1) else if (!drifts)
    data.frame(kind = c("own", "fixed", "adapted"), size = 1) else
    data.frame(kind = "own", size = rep(sizes, each = copies))
  a <- nrow(kinds)
  new <- start_state(com$traits[rep(i, a), ], s$h2 * var_p)
  new$n <- matrix(kinds$size / n_sites, n_sites, a, byrow = TRUE)
  new$g[, kinds$kind == "fixed"] <- 0
  new$p[, kinds$kind == "adapted"] <- as.numeric(as.matrix(com$land$env))
  # with a dynamic variance, mutation would make the `fixed` invader evolve
  if (!is.na(s$vm) && any(kinds$kind == "fixed")) {
    keep <- kinds$kind != "fixed"
    kinds <- kinds[keep, ]
    new <- lapply(new, function(x) x[, keep, drop = FALSE])
    a <- nrow(kinds)
  }
  both <- Map(cbind, base, new)
  traits <- rbind(residents, com$traits[rep(i, a), ])
  alpha <- matrix(cell$inter * alpha_intra, k + a, k + a)
  alpha[1:k, 1:k] <- alpha_of(k)
  sim <- go(both, traits, alpha, com, cell, n_resident + seq_len(n_settle + n_window), s,
            size = c(rep(NA, k), kinds$size))
  w <- n_settle + seq_len(n_window)
  inv <- k + seq_len(a)
  igr <- rowMeans(sim$growth[, w, drop = FALSE])
  # growth above the mean of the sites: covariance of density and growth
  local <- rowMeans(sim$local[, w, drop = FALSE])
  dcov <- rowMeans(exp(sim$growth[, w, drop = FALSE]) - 1) - local
  out <- data.frame(species = i, kinds, igr = igr[inv], local = local[inv] - mean(local[kept]),
                    dcov = dcov[inv] - mean(dcov[kept]), resident_growth = mean(igr[kept]),
                    n_resident = length(kept), g_res = mean(both$g[, kept]),
                    g_inv = colMeans(sim$state$g[, inv, drop = FALSE]))
  spread <- stats::aggregate(igr ~ kind + size, out, function(x) if (length(x) > 1) sd(x) else 0)
  out <- stats::aggregate(cbind(igr, local, dcov, resident_growth, n_resident, g_res, g_inv) ~
                            species + kind + size, out, mean)
  merge(out, stats::setNames(spread, c("kind", "size", "sd_copies")))
}

# mean distance between the means of two individuals of different species in a site
distance <- function(n, p) {
  up <- upper.tri(diag(n_sp))
  mean(vapply(seq_len(n_sites), function(x) {
    w <- outer(n[x, ], n[x, ])[up]
    sum(w * abs(outer(p[x, ], p[x, ], "-"))[up]) / sum(w)
  }, 0), na.rm = TRUE)
}

one_community <- function(id, cell_id, rep) {
  started <- proc.time()[["elapsed"]]
  cell <- cells[cell_id, ]
  set.seed(seed0 + id)
  com <- make_community(cell)
  out <- lapply(seq_len(nrow(settings)), function(q) {
    s <- settings[q, ]
    inv <- do.call(rbind, lapply(seq_len(n_sp), function(i) invade_b(com, cell, i, s)))
    alpha <- (matrix(cell$inter, n_sp, n_sp) + diag(1 - cell$inter, n_sp)) * alpha_intra
    full <- go(start_state(com$traits, s$h2 * var_p), com$traits, alpha, com, cell,
               seq_len(n_full), s, record = n_full - 1000)
    n <- full$state$n
    list(inv = cbind(setting = q, inv),
         full = data.frame(setting = q, species = seq_len(n_sp), total = colSums(n),
                           late_growth = log(colSums(n) / colSums(full$kept[[1]]$n)) / 1000,
                           distance = distance(n, full$state$p)))
  })
  tag <- data.frame(cell = cell_id, rep = rep)
  list(invasions = cbind(tag, do.call(rbind, lapply(out, `[[`, "inv"))),
       full = cbind(tag, do.call(rbind, lapply(out, `[[`, "full"))),
       seconds = proc.time()[["elapsed"]] - started)
}

# Run ----
dir.create(jobs_dir, showWarnings = FALSE, recursive = TRUE)
jobs <- expand.grid(cell_id = seq_len(nrow(cells)), rep = seq_len(reps))
jobs$id <- seq_len(nrow(jobs))
files <- file.path(jobs_dir, sprintf("job_%05d.rds", jobs$id))
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
todo <- which(!file.exists(files))
cat(stamp(), "communities to run:", length(todo), "of", nrow(jobs), "\n")
done <- parallel::mclapply(todo, function(j) {
  out <- tryCatch(one_community(jobs$id[j], jobs$cell_id[j], jobs$rep[j]),
                  error = function(e) list(error = conditionMessage(e)))
  if (is.null(out$error)) {
    tmp <- paste0(files[j], ".tmp")
    saveRDS(out, tmp)
    file.rename(tmp, files[j])
  }
  if (j %% 100 == 0) cat(stamp(), "job", j, "of", nrow(jobs), "\n")
  out$error
}, mc.cores = cores, mc.preschedule = FALSE)
errors <- unlist(done)
cat(stamp(), "finished; errors:", length(errors), "\n")
if (length(errors)) print(table(errors))
