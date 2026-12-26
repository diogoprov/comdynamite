# Phase 2 of the plan for question 27 (dev/plano-pergunta-27.md): the factorial experiment.
# Each cell runs rescue_partition() on the scenario of data-raw/rescue_scenario.R, with N_REP
# replicates. Every cell uses the same seed, so replicate r of a topology has the same landscape
# in every cell: the landscape is a random effect crossed with the other factors in
# data-raw/rescue_factorial_analysis.R, which fits the models and checks the hypotheses.
#
# Factors (360 cells):
#   topology     grid, points, river (25 sites, the same mean connectivity)
#   dispersal    0.001, 0.005, 0.02, 0.1, 0.3
#   genetic_var  2, 10
#   change       gradual (0.45 per step), abrupt (the same total shift at the onset)
#   n_species    5, 15, 30 (the pool; the richness at the onset is recorded)
#   inter        0.5, 1 (interspecific relative to intraspecific competition)
#
# Each cell is saved in CELL_DIR as soon as it is done, and cells already there are skipped,
# so an interrupted run goes on where it stopped. At the end, the cells are bound into OUTPUT:
# the outcome of every replicate and combination (`values`) with the factors of its cell.
#
# Run from the root of the package. CORES, N_REP, CELLS (e.g. "1:10", for a test), CELL_DIR
# and OUTPUT change it. The pilot (data-raw/rescue_pilot.R) projected about 15 CPU hours for
# 40 replicates.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
source("data-raw/rescue_scenario.R")
cores <- as.integer(Sys.getenv("CORES", "6"))
n_rep <- as.integer(Sys.getenv("N_REP", "40"))
cells_arg <- Sys.getenv("CELLS", "")
cell_dir <- Sys.getenv("CELL_DIR", "data-raw/rescue_factorial_cells")
output <- Sys.getenv("OUTPUT", "data-raw/rescue_factorial.rds")
SEED <- 2027

design <- expand.grid(topology = c("grid", "points", "river"),
                      dispersal = c(0.001, 0.005, 0.02, 0.1, 0.3),
                      genetic_var = c(2, 10), change = c("gradual", "abrupt"),
                      n_species = c(5, 15, 30), inter = c(0.5, 1),
                      stringsAsFactors = FALSE)
design$cell <- seq_len(nrow(design))
todo <- if (nzchar(cells_arg)) eval(parse(text = cells_arg)) else design$cell
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cell_file <- function(i) file.path(cell_dir, sprintf("cell_%03d.rds", i))

future::plan(future::multicore, workers = cores)
started <- Sys.time()
for (i in todo) {
  if (file.exists(cell_file(i))) next
  d <- design[i, ]
  t0 <- Sys.time()
  rp <- suppressWarnings(rescue_partition(
    scenario(d$topology, d$dispersal, d$genetic_var, d$change, d$n_species, d$inter),
    step = T0, horizon = HORIZON, n_rep = n_rep, outcome = OUTCOMES, seed = SEED, n_boot = 0))
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(list(cell = d, values = rp$replicates, n_rep = n_rep, seconds = secs), cell_file(i))
  cat(sprintf("cell %3d/%d (%s, dispersal %g, G %g, %s, %d species, inter %g): %.0f s\n",
              i, nrow(design), d$topology, d$dispersal, d$genetic_var, d$change, d$n_species,
              d$inter, secs))
}
future::plan(future::sequential)
hours <- as.numeric(difftime(Sys.time(), started, units = "hours"))

done <- design$cell[file.exists(cell_file(design$cell))]
values <- do.call(rbind, lapply(done, function(i) {
  x <- readRDS(cell_file(i))
  cbind(x$cell[rep(1, nrow(x$values)), ], x$values, row.names = NULL)
}))
seconds <- vapply(done, function(i) readRDS(cell_file(i))$seconds, numeric(1))
saveRDS(list(design = design, values = values, cells_done = done, seconds = seconds,
             settings = list(n_rep = n_rep, seed = SEED, cores = cores, rate = RATE, t0 = T0,
                             horizon = HORIZON, n_sites = N_SITES,
                             connectivity = CONNECTIVITY),
             hours = hours, session = utils::sessionInfo()),
        output)
cat(length(done), "of", nrow(design), "cells in", output, "\n")
