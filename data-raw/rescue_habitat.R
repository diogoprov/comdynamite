# The H4 block of question 27 (dev/plano-pergunta-27.md): habitat loss before the change. Each
# cell runs rescue_partition() on the scenario of data-raw/rescue_habitat_scenario.R, with N_REP
# replicates and the seed of phase 2, so replicate r of a topology has the same landscape in
# every cell and a cell with loss 0 is the cell of phase 2 with the same factors.
#
# Factors (120 cells), with gradual change, a pool of 15 species and inter 0.5 fixed:
#   topology     grid, points, river
#   dispersal    0.001, 0.005, 0.02, 0.1, 0.3
#   genetic_var  2, 10
#   loss         0, 0.2, 0.4, 0.6 (share of the 25 sites lost at step T_LOSS = 61)
#
# data-raw/rescue_habitat_analysis.R tests H4. Run from the root of the package. CORES, N_REP,
# CELLS (a subset, for a test), CELL_DIR and OUTPUT change it; cells already saved are skipped,
# so an interrupted run resumes.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
source("data-raw/rescue_habitat_scenario.R")
cores <- as.integer(Sys.getenv("CORES", "6"))
n_rep <- as.integer(Sys.getenv("N_REP", "40"))
cells_arg <- Sys.getenv("CELLS", "")
cell_dir <- Sys.getenv("CELL_DIR", "data-raw/rescue_habitat_cells")
output <- Sys.getenv("OUTPUT", "data-raw/rescue_habitat.rds")
SEED <- 2027

design <- expand.grid(topology = c("grid", "points", "river"),
                      dispersal = c(0.001, 0.005, 0.02, 0.1, 0.3),
                      genetic_var = c(2, 10), loss = c(0, 0.2, 0.4, 0.6),
                      stringsAsFactors = FALSE)
design$n_species <- 15
design$inter <- 0.5
design$change <- "gradual"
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
    habitat_scenario(d$topology, d$dispersal, d$genetic_var, d$loss),
    step = T0, horizon = HORIZON, n_rep = n_rep, outcome = OUTCOMES, seed = SEED, n_boot = 0))
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(list(cell = d, values = rp$replicates, n_rep = n_rep, seconds = secs), cell_file(i))
  cat(sprintf("cell %3d/%d (%s, dispersal %g, G %g, loss %g): %.0f s\n", i, nrow(design),
              d$topology, d$dispersal, d$genetic_var, d$loss, secs))
}
future::plan(future::sequential)
hours <- as.numeric(difftime(Sys.time(), started, units = "hours"))

done <- design$cell[file.exists(cell_file(design$cell))]
values <- do.call(rbind, lapply(done, function(i) {
  x <- readRDS(cell_file(i))
  cbind(x$cell[rep(1, nrow(x$values)), ], x$values, row.names = NULL)
}))
seconds <- vapply(done, function(i) readRDS(cell_file(i))$seconds, numeric(1))
saveRDS(list(design = design, values = values, done = done, seconds = seconds,
             settings = list(n_rep = n_rep, seed = SEED, cores = cores, t_loss = T_LOSS,
                             t0 = T0, horizon = HORIZON),
             hours = hours, session = utils::sessionInfo()),
        output)
cat(length(done), "of", nrow(design), "cells; saved to", output, "\n")
