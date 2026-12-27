# Phase 3 of the plan for question 27 (dev/plano-pergunta-27.md): can the partition be seen in
# data? Each replicate of each cell of the factorial of phase 2 (data-raw/rescue_factorial.R) is
# run again as the factual world, with all four mechanisms on and the same seed, so that it is
# the run whose outcomes phase 2 recorded. Its steps from the onset to the end are surveyed as
# an ecologist would, in four designs, and the candidate estimators and statistics of each are
# kept. data-raw/rescue_observed_analysis.R compares them with the true phi of phase 2.
#
# Designs (all from the same world; detection draws differ):
#   census  true abundances, 30 individuals measured per population, 6 surveys
#   good    detection 0.5 per individual, availability 0.5, 3 visits; 10 individuals; 6 surveys
#   short   as good, but 2 surveys: the onset and the end
#   poor    detection 0.3, availability 0.3, 2 visits; 5 individuals; 2 surveys
# Individuals are measured only in populations recorded in that survey.
#
# Per world and design: the observed outcomes (populations, species and local richness recorded
# at the onset and still recorded later), the community partition of trait_change() (Govaert et
# al. 2016, means over sites), the partition of function_change() on the counts (Fox & Kerr
# 2012, sums over sites), and summary_stats() at the onset and the end.
#
# Run from the root of the package. CORES, CELLS, N_REP, CELL_DIR and OUTPUT change it; the
# defaults redo every replicate of data-raw/rescue_factorial.rds.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
source("data-raw/rescue_scenario.R")
cores <- as.integer(Sys.getenv("CORES", "6"))
cells_arg <- Sys.getenv("CELLS", "")
cell_dir <- Sys.getenv("CELL_DIR", "data-raw/rescue_observed_cells")
output <- Sys.getenv("OUTPUT", "data-raw/rescue_observed.rds")
f2 <- readRDS("data-raw/rescue_factorial.rds")
design <- f2$design
SEED <- f2$settings$seed
n_rep <- as.integer(Sys.getenv("N_REP", f2$settings$n_rep))
OBS_SEED <- 1e6 # added to the seed of a replicate for its surveys
SURVEYS <- seq(T0 - 1, N_STEPS, by = 10) # step 100 is the state at the start of the onset
FIRST <- SURVEYS[1]
LAST <- SURVEYS[length(SURVEYS)]
N_MEASURED <- 30

DESIGNS <- list(
  census = list(detection = NA, availability = NA, visits = NA, n = 30, surveys = SURVEYS),
  good = list(detection = 0.5, availability = 0.5, visits = 3, n = 10, surveys = SURVEYS),
  short = list(detection = 0.5, availability = 0.5, visits = 3, n = 10,
               surveys = c(FIRST, LAST)),
  poor = list(detection = 0.3, availability = 0.3, visits = 2, n = 5, surveys = c(FIRST, LAST))
)

factual <- function(d, r) {
  cell_seed(SEED + r - 1)
  cf <- counterfactual_control(T0, adaptation = TRUE, immigration = TRUE, gene_flow = TRUE,
                               colonisation = TRUE)
  ls <- make_landscape(d$topology)
  tr <- make_traits(d$n_species)
  simulate_metacommunity(ls, tr, competition_matrix(type = "trait", traits = tr,
                                                    inter_max = d$inter),
                         dispersal = d$dispersal, n_steps = N_STEPS, seed_steps = 1:10,
                         env_time = env_change(ls$env, RATE, d$change),
                         evolution = evolution_control(d$genetic_var), counterfactual = cf,
                         record_steps = SURVEYS)
}

# the observed outcomes, as rescue_builtin_outcomes() on the records
observed_outcomes <- function(series) {
  start <- series[, , 1] > 0
  out <- c(obs_population = NA, obs_species = NA, obs_community = NA)
  if (!any(start)) return(out)
  end <- series[, , dim(series)[3]]
  out[["obs_population"]] <- sum(end > 0 & start) / sum(start)
  out[["obs_species"]] <- mean(colSums(end > 0)[colSums(start) > 0] > 0)
  out[["obs_community"]] <- mean(rowSums(end > 0)) / mean(rowSums(start))
  # the populations of the onset still recorded at each later survey, when there are more
  later <- seq_len(dim(series)[3])[-c(1, dim(series)[3])]
  for (k in later) {
    out[[paste0("obs_persist_", k)]] <- sum(series[, , k] > 0 & start) / sum(start)
  }
  out
}

trait_stats <- function(ind, counts) {
  # the count recorded for each population, and only the populations recorded
  ab <- counts[cbind(ind$site, ind$species, paste0("step", ind$step))]
  ind$abundance <- ab
  ind <- ind[ab > 0, ]
  out <- c(tc_total = NA, tc_sorting = NA, tc_turnover = NA, tc_within = NA,
           tc_covariance = NA)
  if (length(unique(ind$step)) < 2) return(out)
  tc <- tryCatch(trait_change(ind[c("site", "species", "step", "abundance", "trait")],
                              steps = c(FIRST, LAST))$community, error = function(e) NULL)
  if (is.null(tc)) return(out)
  vapply(c("total", "sorting", "turnover", "within", "covariance"),
         function(v) mean(tc[[v]], na.rm = TRUE), numeric(1)) |>
    stats::setNames(names(out))
}

function_stats <- function(counts) {
  fc <- function_change(counts[, , c(1, dim(counts)[3])], baseline = "first")
  v <- c("total", "sre_loss", "sre_gain", "sce_loss", "sce_gain", "cde")
  stats::setNames(vapply(v, function(x) sum(fc[[x]], na.rm = TRUE), numeric(1)),
                  paste0("fc_", v))
}

community_stats <- function(sim, counts) {
  s <- function(m, prefix) {
    data <- mc_data(m, traits = sim$traits, env = data.frame(env = sim$landscape$env),
                    coords = sim$landscape$coords)
    x <- tryCatch(summary_stats(data, n_null = 9), error = function(e) NULL)
    if (is.null(x)) return(NULL)
    stats::setNames(x, paste0(prefix, names(x)))
  }
  c(s(counts[, , 1], "s0_"), s(counts[, , dim(counts)[3]], "s1_"))
}

survey <- function(sim, ind_all, des) {
  steps <- paste0("step", des$surveys)
  if (is.na(des$detection)) {
    counts <- sim$history[, , steps, drop = FALSE]
  } else {
    sub <- sim
    sub$history <- sim$history[, , steps, drop = FALSE]
    ob <- observe_detection(sub, detection = des$detection, visits = des$visits,
                            availability = des$availability)
    counts <- ob$series
  }
  ind <- ind_all[ind_all$individual <= des$n, ]
  recorded <- mean(counts > 0) / max(mean(sim$history[, , steps] > 0), 1e-12)
  c(obs_recorded = recorded, observed_outcomes(counts), trait_stats(ind, counts),
    function_stats(counts), community_stats(sim, counts))
}

one_world <- function(d, r) {
  sim <- factual(d, r)
  cell_seed(SEED + r - 1 + OBS_SEED)
  ind_all <- do.call(rbind, lapply(c(FIRST, LAST), function(s) {
    x <- sample_individuals(sim, n = N_MEASURED, source = "evolution", step = s)
    if (!nrow(x)) return(NULL)
    x$step <- s
    x
  }))
  rows <- lapply(names(DESIGNS), function(nm) {
    v <- survey(sim, ind_all, DESIGNS[[nm]])
    data.frame(cell = d$cell, replicate = r, design = nm, t(v), check.names = FALSE)
  })
  # the designs have different statistics (intermediate surveys): bind by name
  all_names <- unique(unlist(lapply(rows, names)))
  do.call(rbind, lapply(rows, function(x) {
    x[setdiff(all_names, names(x))] <- NA
    x[all_names]
  }))
}

todo <- if (nzchar(cells_arg)) eval(parse(text = cells_arg)) else design$cell
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cell_file <- function(i) file.path(cell_dir, sprintf("cell_%03d.rds", i))
started <- Sys.time()
for (i in todo) {
  if (file.exists(cell_file(i))) next
  d <- design[i, ]
  t0 <- Sys.time()
  worlds <- parallel::mclapply(seq_len(n_rep), function(r) one_world(d, r), mc.cores = cores)
  bad <- vapply(worlds, inherits, logical(1), "try-error")
  if (any(bad)) stop("cell ", i, ": ", as.character(worlds[[which(bad)[1]]]))
  all_names <- unique(unlist(lapply(worlds, names)))
  stats <- do.call(rbind, lapply(worlds, function(x) {
    x[setdiff(all_names, names(x))] <- NA
    x[all_names]
  }))
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(list(cell = d, stats = stats, seconds = secs), cell_file(i))
  cat(sprintf("cell %3d/%d (%s, dispersal %g, G %g, %s, %d species, inter %g): %.0f s\n",
              i, nrow(design), d$topology, d$dispersal, d$genetic_var, d$change, d$n_species,
              d$inter, secs))
}
hours <- as.numeric(difftime(Sys.time(), started, units = "hours"))

done <- design$cell[file.exists(cell_file(design$cell))]
parts <- lapply(done, function(i) readRDS(cell_file(i))$stats)
all_names <- unique(unlist(lapply(parts, names)))
stats <- do.call(rbind, lapply(parts, function(x) {
  x[setdiff(all_names, names(x))] <- NA
  x[all_names]
}))
seconds <- vapply(done, function(i) readRDS(cell_file(i))$seconds, numeric(1))
saveRDS(list(design = design, stats = stats, cells_done = done, seconds = seconds,
             settings = list(n_rep = n_rep, seed = SEED, obs_seed = OBS_SEED, cores = cores,
                             surveys = SURVEYS, designs = DESIGNS, n_measured = N_MEASURED),
             hours = hours, session = utils::sessionInfo()),
        output)
cat(length(done), "of", nrow(design), "cells in", output, "\n")
