# Equivalence (R0) between simulate_individuals() and the published code of the stream-insect
# metacommunity model of Duraes et al. (2016), as archived with Valente-Neto et al.
# (Freshwater Biology, doi 10.1111/fwb.13050, Supporting Information S2,
# "simulation_function.r"). That file has no license: it is read and run from the user's
# disk, never copied into this repository. Everything this script takes from it (network,
# environment, optima, kernels, parameters) is read from the file at run time.
#
# Their code, per step: adults draw a destination from column `patch` of `Pda` (sample()
# normalises it), each lays `ninfas` = 10 larvae and dies, larvae draw a destination from
# `Pdl`, a site with more than J = 100 larvae fills its microsites by a multinomial draw of
# J recruits with probabilities proportional to larvae x Pn (with replacement), a site with J
# or fewer keeps all, and each recruit survives with probability Pn (1 - K). Ten "times"
# are nine steps from a random multinomial start of J adults per site.
#
# Our side: landscape_matrix() with their environment, traits with their optima and sigma,
# stage_kernels = list(adult = t(Pda), offspring = t(Pdl)) normalised by rows, and
# individual_control(selection = "fecundity", inheritance = "clonal", microsites = J,
# recruitment = "soft_viability", fecundity_draw = "fixed", r_max = 10,
# recruit_survival = TRUE, recruit_mortality = K). Known difference: our microsites are
# drawn without replacement among the arriving larvae, theirs with replacement by species.
#
# Design: their three assembly scenarios (stochastic: sigma = 1000, K = 0.8;
# niche-stochastic: sigma = 0.7, K = 0.8; niche: sigma = 0.7, K = 0) x their three adult
# dispersal levels (high, medium, low: phi, alpha, beta as in the comments of their file),
# with their 10 species and optima. 1000 replicates per cell and per implementation, seeds
# independent between implementations.
#
# Criteria, fixed and committed before running (2026-12-08):
#   R0a. Mean local richness at the last step: for each cell and site, |ours - theirs| <=
#        3 standard errors of the difference, in at least 95% of the 270 cell-sites, and in
#        no cell more than 3 of the 30 sites outside.
#   R0b. The same for mean total abundance per site.
#   R0c. Mean regional richness (species present anywhere) per cell within 3 standard errors
#        of the difference in all 9 cells.
# If a criterion fails, the cause is investigated and declared as post hoc. The larval
# kernel of their file sends almost no larvae downstream (exp(-10 d) downstream, exp(-d)
# upstream and to other branches, node 1 being the outlet); R0 uses it as it is, because R0
# tests the implementation, not their choice of kernel. This is reported separately.
#
# Post hoc (2026-12-08, after R0 failed): R0a and R0c failed and R0b nearly passed (94.4%):
# our richness was higher than theirs by 0.07 to 0.35 species in every cell, with the same
# abundance. The known difference in the lottery (without against with replacement) could
# explain it, since drawing without replacement among the larvae spreads the recruits more
# evenly among species. Test: their code with only the lottery line replaced, in memory, by
# a weighted draw of J larvae without replacement (sample.int with prob), compared with
# ours by the same criteria, both sides rerun with new streams (POSTHOC = TRUE).
#
# Post hoc 2 (2026-12-09, after the first post hoc passed R0a-c): individual_control()
# gained microsite_draw = "with_replacement", the lottery of their code. R0 is rerun with
# their code unchanged and ours with that draw (STRICT = TRUE), by the same criteria, with
# new streams. This is the equivalence of the published model.
#
# Results (1000 replicates per cell and implementation; criteria unchanged):
#   R0 (2026-12-08), ours without replacement: R0a failed (45.9% of cell-sites inside; up
#     to 29 of 30 sites outside in a cell), R0b failed narrowly (94.4%), R0c failed in 2 of
#     9 cells. Our local richness was higher by 0.07 to 0.35 species in every cell, with the
#     same abundance.
#   Post hoc 1 (their lottery without replacement): R0a 99.6%, R0b 99.6%, R0c 9 of 9; all
#     passed, so the draw explained the gap.
#   Post hoc 2, strict (2026-12-09; their code unchanged, ours with_replacement): R0a 100%,
#     R0b 99.6% (1 of 270 outside), R0c 9 of 9; all passed. Largest differences 0.13
#     species and 0.57 individuals, within 3 standard errors.
#
# Run from the root of the package: Rscript data-raw/equivalence_duraes2016.R
# Results are saved in data-raw/equivalence_duraes2016.rds.

# Settings ----
their_file <- Sys.getenv("DURAES_SCRIPT",
                         "~/Downloads/fwb13050-sup-0002-simulation_function.r")
posthoc <- identical(Sys.getenv("POSTHOC"), "TRUE")  # their lottery without replacement
strict <- identical(Sys.getenv("STRICT"), "TRUE")    # ours with their draw, theirs as is
stopifnot(!(posthoc && strict))
out_file <- if (posthoc) "data-raw/equivalence_duraes2016_norep.rds" else
  if (strict) "data-raw/equivalence_duraes2016_strict.rds" else
    "data-raw/equivalence_duraes2016.rds"
seed <- 20162   # one seed for the study; L'Ecuyer streams per cell and implementation
n_reps <- 1000  # replicates per cell and implementation (theirs: 1000)
workers <- 9    # one cell per worker

scenarios <- expand.grid(dispersal = c("high", "medium", "low"),
                         assembly = c("stochastic", "niche_stochastic", "niche"),
                         stringsAsFactors = FALSE)
assembly_par <- list(stochastic = c(sigma = 1000, K = 0.8),
                     niche_stochastic = c(sigma = 0.7, K = 0.8),
                     niche = c(sigma = 0.7, K = 0))
# phi cancels when sample() normalises; kept for the record
adult_par <- list(high = c(phi = 0.5, alpha = 0.01, beta = -0.01),
                  medium = c(phi = 0.6, alpha = 0.1, beta = -0.1),
                  low = c(phi = 0.8, alpha = 0.5, beta = -0.5))

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}

# 1. Their code, in its own environment ----
# Returns an environment with their objects for one cell, the last line (the run) removed.
their_env <- function(sc) {
  src <- readLines(path.expand(their_file), encoding = "latin1", warn = FALSE)
  src <- src[!grepl("^test\\s*=\\s*metacom", src)]
  if (posthoc) {
    # post hoc: their lottery (two lines) replaced by a weighted draw without replacement
    i <- grep("Col\\[,j\\] = apply\\(rmultinom", src)
    stopifnot(length(i) == 1, grepl("\\}\\}\\s*$", src[i + 1]))
    src[i] <- paste0("Col[,j] = tabulate(rep(seq_len(pool), Drift[,j])[sample.int(",
                     "sum(Drift[,j]), J, prob = rep(Pn[,j], Drift[,j]))], pool)}}")
    src <- src[-(i + 1)]
  }
  e <- new.env()
  suppressWarnings(suppressMessages(eval(parse(text = src), envir = e)))
  ap <- assembly_par[[sc$assembly]]
  dp <- adult_par[[sc$dispersal]]
  e$sigma <- ap[["sigma"]]
  e$K <- ap[["K"]]
  e$phi.a <- dp[["phi"]]
  e$alpha.a <- dp[["alpha"]]
  e$beta.a <- dp[["beta"]]
  # recompute the objects that depend on these parameters, with their own code
  blk <- function(from, to) {
    i <- grep(from, src)[1]
    j <- grep(to, src)[1] - 1
    src[i:j]
  }
  eval(parse(text = blk("^##Dispersal probability between patches", "^##Dispersion function")),
       envir = e)
  eval(parse(text = blk("^#Larval colonization probability", "^#metacom function")),
       envir = e)
  e
}

run_theirs <- function(sc, reps) {
  e <- their_env(sc)
  m <- e$metacom(e$pool, e$np, e$time, reps)
  last <- m[, , e$time, , drop = FALSE]
  list(richness = t(apply(last > 0, c(2, 4), sum)),            # reps x sites
       abundance = t(apply(last, c(2, 4), sum)),
       regional = apply(last, 4, function(x) sum(rowSums(x) > 0)))
}

# 2. Our implementation with their objects ----
run_ours <- function(sc, reps) {
  e <- their_env(sc)
  np <- e$np
  env <- e$env[seq_len(np)]  # their vector has one value more than sites; they use 1..np
  rows_norm <- function(k) k / rowSums(k)
  ka <- rows_norm(t(e$Pda))  # their column = source; our row = source
  kl <- rows_norm(t(e$Pdl))
  land <- landscape_matrix(ka, env = env, dist = e$d)
  sp <- paste0("sp", seq_len(e$pool))
  traits <- data.frame(optimum = e$pref, sigma = e$sigma, r_max = e$ninfas, row.names = sp)
  ctrl <- individual_control(selection = "fecundity", inheritance = "clonal",
                             microsites = e$J, recruitment = "soft_viability",
                             fecundity_draw = "fixed", recruit_survival = TRUE,
                             recruit_mortality = e$K, omega = e$sigma,
                             microsite_draw = if (strict) "with_replacement" else
                               "without_replacement")
  rich <- abund <- matrix(NA_real_, reps, np)
  regional <- numeric(reps)
  for (r in seq_len(reps)) {
    init <- t(stats::rmultinom(np, e$J, rep(1, e$pool)))
    dimnames(init) <- list(rownames(land$env), sp)
    sim <- simulate_individuals(land, traits, init, n_steps = e$time - 1,
                                stage_kernels = list(adult = ka, offspring = kl),
                                control = ctrl)
    rich[r, ] <- rowSums(sim$abundance > 0)
    abund[r, ] <- rowSums(sim$abundance)
    regional[r] <- sum(colSums(sim$abundance) > 0)
  }
  list(richness = rich, abundance = abund, regional = regional)
}

# 3. Criteria ----
compare <- function(a, b) {
  # a, b: reps x sites; returns per-site difference and its standard error
  d <- colMeans(a) - colMeans(b)
  se <- sqrt(apply(a, 2, stats::var) / nrow(a) + apply(b, 2, stats::var) / nrow(b))
  data.frame(site = seq_along(d), ours = colMeans(a), theirs = colMeans(b), diff = d,
             se = se, inside = abs(d) <= 3 * pmax(se, 1e-12))
}

judge <- function(res) {
  per <- function(what) {
    do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
      x <- compare(res[[i]]$ours[[what]], res[[i]]$theirs[[what]])
      cbind(scenarios[i, ], x, row.names = NULL)
    }))
  }
  crit <- function(tab) {
    by_cell <- tapply(!tab$inside, paste(tab$assembly, tab$dispersal), sum)
    list(share_inside = mean(tab$inside), worst_cell_outside = max(by_cell),
         pass = mean(tab$inside) >= 0.95 && max(by_cell) <= 3)
  }
  rich <- per("richness")
  abund <- per("abundance")
  reg <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
    a <- res[[i]]$ours$regional
    b <- res[[i]]$theirs$regional
    d <- mean(a) - mean(b)
    se <- sqrt(stats::var(a) / length(a) + stats::var(b) / length(b))
    cbind(scenarios[i, ], ours = mean(a), theirs = mean(b), diff = d, se = se,
          inside = abs(d) <= 3 * pmax(se, 1e-12), row.names = NULL)
  }))
  list(richness = rich, abundance = abund, regional = reg,
       R0a = crit(rich), R0b = crit(abund), R0c = list(pass = all(reg$inside)))
}

if (sys.nframe() == 0) {
  stopifnot(file.exists(path.expand(their_file)))
  devtools::load_all(quiet = TRUE)
  options(comdynamite.cite = FALSE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed + posthoc + 2 * strict)
  streams <- vector("list", 2 * nrow(scenarios))
  s <- .Random.seed
  for (k in seq_along(streams)) {
    streams[[k]] <- s
    s <- parallel::nextRNGStream(s)
  }
  stamp("running ", nrow(scenarios), " cells x 2 implementations x ", n_reps, " replicates")
  jobs <- expand.grid(cell = seq_len(nrow(scenarios)), side = c("ours", "theirs"),
                      stringsAsFactors = FALSE)
  out <- parallel::mclapply(seq_len(nrow(jobs)), function(k) {
    tools::psnice(value = 10)
    assign(".Random.seed", streams[[k]], envir = .GlobalEnv)
    sc <- scenarios[jobs$cell[k], ]
    tryCatch(if (jobs$side[k] == "ours") run_ours(sc, n_reps) else run_theirs(sc, n_reps),
             error = function(e) structure(list(msg = conditionMessage(e)), class = "failed"))
  }, mc.cores = workers, mc.preschedule = FALSE)
  bad <- vapply(out, inherits, logical(1), "failed")
  if (any(bad)) stop("failed jobs: ", toString(vapply(out[bad], `[[`, "", "msg")))
  res <- lapply(seq_len(nrow(scenarios)), function(i) {
    list(ours = out[[which(jobs$cell == i & jobs$side == "ours")]],
         theirs = out[[which(jobs$cell == i & jobs$side == "theirs")]])
  })
  r0 <- judge(res)
  stamp("R0a richness: ", round(100 * r0$R0a$share_inside, 1), "% inside, worst cell ",
        r0$R0a$worst_cell_outside, " outside, pass ", r0$R0a$pass)
  stamp("R0b abundance: ", round(100 * r0$R0b$share_inside, 1), "% inside, worst cell ",
        r0$R0b$worst_cell_outside, " outside, pass ", r0$R0b$pass)
  stamp("R0c regional richness: pass ", r0$R0c$pass)
  print(r0$regional)
  tmp <- paste0(out_file, ".tmp")
  saveRDS(list(r0 = r0, scenarios = scenarios, n_reps = n_reps, seed = seed,
               posthoc = posthoc, strict = strict, date = Sys.time()), tmp)
  file.rename(tmp, out_file)
  stamp("saved ", out_file)
}
